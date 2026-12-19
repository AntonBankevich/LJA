#include "timeline.hpp"
#include "http_server.hpp"

#include <algorithm>
#include <deque>
#include <experimental/filesystem>
#include <iostream>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <unordered_map>

namespace fs = std::experimental::filesystem;

namespace dot_viewer {
    TimelineDocument::TimelineDocument(const std::vector<std::string> &log_dirs) : dirs(log_dirs), ix(log_dirs) {
        std::cerr << ix.stats();
//        Annotations: .bed files next to the log and in the directories above it (stage, run output, run).
        if (!dirs.empty()) {
            fs::path d = fs::path(dirs.front());
            for (int level = 0; level < 4 && !d.empty(); level++, d = d.parent_path()) {
                std::error_code ec;
                if (!fs::is_directory(d, ec))
                    continue;
                for (fs::directory_iterator it(d, ec), end; !ec && it != end; it.increment(ec))
                    if (fs::is_regular_file(it->status()) && it->path().extension() == ".bed")
                        annotation_files.push_back(it->path().string());
            }
        }
//        The vertices and edges with reference fragments and the contigs' lengths, in parallel blocks (a CHM13 --paths
//        log has 32 GB of tooltips).
        const uint32_t last = uint32_t(ix.parts().size() - 1);
        const size_t n = ix.vertices().size(), m = ix.edges().size();
        const size_t threads = std::max<size_t>(1, std::min<size_t>(32, std::thread::hardware_concurrency()));
        struct Block {
            std::vector<Idx> vertices, edges;
            std::map<std::string, size_t> lengths;
        };
        std::vector<Block> blocks(threads);
        auto scan = [&](size_t b) {
            Block &block = blocks[b];
            auto count = [&](const std::string &tooltip) {
                for (const Fragment &h : Fragments(UnescapeLogText(tooltip))) {
                    size_t &l = block.lengths[h.contig];
                    l = std::max(l, h.length_known ? h.length : h.to);
                }
            };
            for (Idx v = Idx(n * b / threads); v < Idx(n * (b + 1) / threads); v++) {
                const OperationIndex::VertexText t = ix.vertexText(v, last);
                if (t.tooltip.find("]->") == std::string::npos)
                    continue;
                block.vertices.push_back(v);
                count(t.tooltip);
            }
            for (Idx e = Idx(m * b / threads); e < Idx(m * (b + 1) / threads); e++) {
                const OperationIndex::EdgeText t = ix.edgeText(e, last);
                if (t.tooltip.find("]->") == std::string::npos)
                    continue;
                block.edges.push_back(e);
                count(t.tooltip);
            }
        };
        std::vector<std::thread> workers;
        for (size_t b = 0; b < threads; b++)
            workers.emplace_back(scan, b);
        for (std::thread &w : workers)
            w.join();
        std::map<std::string, size_t> lengths;
        for (const Block &block : blocks) {
            with_fragments.insert(with_fragments.end(), block.vertices.begin(), block.vertices.end());
            edges_with_fragments.insert(edges_with_fragments.end(), block.edges.begin(), block.edges.end());
            for (const auto &l : block.lengths)
                lengths[l.first] = std::max(lengths[l.first], l.second);
        }
        contigs.assign(lengths.begin(), lengths.end());
    }

    std::vector<std::pair<Idx, size_t>> TimelineDocument::windowVertices(const TimelineState &state,
                                                                         const std::string &contig, size_t lo,
                                                                         size_t hi) const {
        const uint32_t part = state.currentPart();
        constexpr size_t NONE = size_t(-1);
//        The first position of [lo, hi] the tooltip's fragments of contig cover, NONE if they miss the window.
        auto firstCovered = [&](const std::string &tooltip) {
            size_t first = NONE;
            for (const Fragment &h : Fragments(UnescapeLogText(tooltip)))
                if (FragmentOverlaps(h, contig, lo, hi)) {
                    const size_t from = h.rc ? h.length - h.to : h.from;
                    first = std::min(first, std::max(from, lo));
                }
            return first;
        };
        std::unordered_map<Idx, size_t> first_pos;
        auto note = [&](Idx v, size_t pos) {
            auto it = first_pos.emplace(v, pos).first;
            it->second = std::min(it->second, pos);
        };
        for (Idx v : with_fragments)
            if (state.vertexAlive(v)) {
                const size_t pos = firstCovered(ix.vertexText(v, part).tooltip);
                if (pos != NONE)
                    note(v, pos);
            }
        for (Idx e : edges_with_fragments)
            if (state.edgeAlive(e)) {
                const size_t pos = firstCovered(ix.edgeText(e, part).tooltip);
                if (pos != NONE) {
                    note(ix.edges()[e].start, pos);
                    note(ix.edges()[e].finish, pos);
                }
            }
        std::vector<std::pair<Idx, size_t>> res(first_pos.begin(), first_pos.end());
        std::sort(res.begin(), res.end(), [](const std::pair<Idx, size_t> &a, const std::pair<Idx, size_t> &b) {
            return a.second != b.second ? a.second < b.second : a.first < b.first;
        });
        return res;
    }

    std::string TimelineDocument::infoJson() const {
        std::ostringstream os;
        os << "{\"ok\":true,\"parts\":[";
        for (size_t i = 0; i < ix.parts().size(); i++) {
            const LogPart &p = ix.parts()[i];
            os << (i ? "," : "") << "{\"name\":\"" << jsonEscape(p.name) << "\",\"stage\":\"" << jsonEscape(p.stage)
               << "\",\"events\":" << p.user_events << ",\"vertices\":" << p.dump_vertices << "}";
        }
        os << "],\"contigs\":[";
        for (size_t i = 0; i < contigs.size(); i++)
            os << (i ? "," : "") << "[\"" << jsonEscape(contigs[i].first) << "\"," << contigs[i].second << "]";
        os << "],\"vertices\":" << ix.vertices().size() << ",\"events\":" << ix.events().size()
           << ",\"stats\":\"" << jsonEscape(ix.stats()) << "\"}";
        return os.str();
    }

    size_t TimelineDocument::startSession(uint32_t part, const std::string &query, size_t radius, size_t limit) {
        if (part >= ix.parts().size())
            throw std::runtime_error("Unknown part " + std::to_string(part));
        TimelineState state(ix, part);
        std::vector<Idx> seeds;
        std::vector<Idx> path_vertices; // the vertices of windows: drawn with all their neighbours
        std::string effective, note; // the query after narrowing windows, and the message about it
        std::istringstream is(query);
        std::string token;
        const std::regex number(R"(-?\d+)");
        while (is >> token) {
            for (std::string t : {token}) {
                while (!t.empty() && (t.back() == ',' || t.back() == ';'))
                    t.pop_back();
                if (t.empty())
                    continue;
                if (std::regex_match(t, number)) {
                    const Idx v = ix.findVertex(int32_t(std::stoll(t)));
                    if (v == NO_EVENT)
                        throw std::runtime_error("No vertex " + t + " in the log");
                    if (!state.vertexAlive(v))
                        throw std::runtime_error("Vertex " + t + " does not exist at the start of " +
                                                 PartTitle(ix.parts()[part]));
                    seeds.push_back(v);
                    effective += (effective.empty() ? "" : " ") + t;
                    continue;
                }
                const size_t colon = t.rfind(':'), dash = t.rfind('-');
                if (colon == std::string::npos || dash == std::string::npos || dash < colon)
                    throw std::runtime_error("Not a vertex id or a window <contig>:<from>-<to>: " + t);
                const std::string name = t.substr(0, colon);
                const size_t lo = std::stoull(t.substr(colon + 1, dash - colon - 1)), hi = std::stoull(t.substr(dash + 1));
                std::vector<std::pair<Idx, size_t>> found = windowVertices(state, name, lo, hi);
                if (found.empty())
                    throw std::runtime_error("No vertex at the start of " + PartTitle(ix.parts()[part]) +
                                             " carries a fragment of " + t);
//                Too many vertices: the window shrinks to its first limit vertices along the path.
                if (found.size() > limit) {
                    const size_t new_hi = std::max(lo, found[limit].second - (found[limit].second > lo ? 1 : 0));
                    size_t keep = 0;
                    while (keep < found.size() && found[keep].second <= new_hi)
                        keep++;
                    note += "The window " + t + " has " + std::to_string(found.size()) +
                            " vertices, more than the limit " + std::to_string(limit) + ": narrowed to " + name +
                            ":" + std::to_string(lo) + "-" + std::to_string(new_hi) +
                            " (edit the query to move or widen it).";
                    found.resize(keep);
                    t = name + ":" + std::to_string(lo) + "-" + std::to_string(new_hi);
                }
                for (const auto &vp : found) {
                    seeds.push_back(vp.first);
                    path_vertices.push_back(vp.first);
                }
                effective += (effective.empty() ? "" : " ") + t;
                continue;
            }
        }
        if (seeds.empty())
            throw std::runtime_error("Give vertex ids or a window <contig>:<from>-<to>");
//        The neighbourhood of the given radius, breadth first.
        std::vector<Idx> picture;
        std::unordered_set<Idx> taken;
        std::deque<std::pair<Idx, size_t>> queue;
        for (Idx v : seeds)
            if (taken.insert(v).second) {
                picture.push_back(v);
                queue.emplace_back(v, 0);
            }
        while (!queue.empty() && picture.size() < limit) {
            const auto [v, d] = queue.front();
            queue.pop_front();
            if (d >= radius)
                continue;
            for (Idx w : state.neighbours(v)) {
                if (picture.size() >= limit)
                    break;
                if (taken.insert(w).second) {
                    picture.push_back(w);
                    queue.emplace_back(w, d + 1);
                }
            }
        }
//        A path is drawn with every neighbour of its vertices, beyond the limit (which already capped the path
//        vertices), so no path vertex has hidden neighbours (yellow).
        for (Idx v : path_vertices)
            for (Idx w : state.neighbours(v))
                if (taken.insert(w).second)
                    picture.push_back(w);
        std::lock_guard<std::mutex> guard(mutex);
        const size_t id = next_session++;
        sessions[id] = std::make_unique<TimelineSession>(ix, part, picture, effective, note);
        while (sessions.size() > 50)
            sessions.erase(sessions.begin());
        return id;
    }

    TimelineSession *TimelineDocument::session(size_t id) {
        auto it = sessions.find(id);
        return it == sessions.end() ? nullptr : it->second.get();
    }

    std::string TimelineDocument::referenceJson(size_t session_id) {
        std::vector<ReferenceTrack::Node> nodes;
        std::vector<ReferenceTrack::Edge> edges;
        {
            std::lock_guard<std::mutex> guard(mutex);
            const TimelineSession *s = session(session_id);
            if (s == nullptr)
                return "{\"ok\":false,\"message\":\"Unknown session\"}";
//            The panel shows the final graph (the vertices and edges never removed: the final contigs) and the picture
//            (its vertices and the alive edges at them). All vertices alive at the moment would be millions of
//            stretches on a CHM13 --paths run.
            const uint32_t part = s->currentPart();
            const uint32_t last = uint32_t(ix.parts().size() - 1);
            auto final = [&](Idx created, Idx removed) {return created != NEVER && removed == NO_EVENT;};
            std::unordered_set<Idx> named;
//            A vertex with its tooltip (if it has fragments) and its twin; vertices without fragments of their own
//            still need names and lengths as twins and edge ends. Texts of picture items are the current part's, of
//            final ones the last part's.
            auto node = [&](Idx v, bool with_tooltip, bool in_picture) {
                if (!named.insert(v).second)
                    return;
                const Idx rc = ix.rcVertex(v);
                const bool rc_shown = rc != NO_EVENT && (in_picture ? s->vertexAlive(rc) :
                                                         final(ix.vertices()[rc].created, ix.vertices()[rc].removed));
                nodes.push_back({v, std::to_string(ix.vertices()[v].id), double(ix.vertices()[v].size),
                                 rc_shown ? (long long) rc : -1,
                                 with_tooltip ? UnescapeLogText(ix.vertexText(v, in_picture ? part : last).tooltip)
                                              : std::string()});
            };
            std::unordered_set<Idx> edges_added;
            auto edge = [&](Idx e, bool in_picture) {
                if (!edges_added.insert(e).second)
                    return;
                const OperationIndex::EdgeText t = ix.edgeText(e, in_picture ? part : last);
                if (t.tooltip.find("]->") == std::string::npos)
                    return;
                const size_t space = t.label.find(' ');
                const double trunc = space == std::string::npos ? -1 :
                                     double(std::strtoull(t.label.c_str() + space + 1, nullptr, 10));
                edges.push_back({ix.edges()[e].start, ix.edges()[e].finish, trunc, UnescapeLogText(t.tooltip)});
                node(ix.edges()[e].start, false, in_picture);
                node(ix.edges()[e].finish, false, in_picture);
            };
            for (Idx v : s->picture())
                node(v, true, true);
            for (Idx v : s->picture())
                for (const Idx *it = ix.incidentBegin(v); it != ix.incidentEnd(v); ++it)
                    if (s->edgeAlive(*it))
                        edge(*it, true);
            for (Idx v : with_fragments)
                if (final(ix.vertices()[v].created, ix.vertices()[v].removed))
                    node(v, true, false);
            for (Idx e : edges_with_fragments)
                if (final(ix.edges()[e].created, ix.edges()[e].removed))
                    edge(e, false);
            const size_t n = nodes.size();
            for (size_t i = 0; i < n; i++)
                if (nodes[i].twin >= 0)
                    node(Idx(nodes[i].twin), false, s->vertexAlive(Idx(nodes[i].twin)));
        }
        ReferenceTrack track(nodes, edges);
        if (!track.contigs().empty())
            track.addAnnotations(annotation_files);
        return track.json();
    }

    std::vector<std::string> ChainedLogDirs(const std::string &log_dir) {
        fs::path dir = fs::path(log_dir);
        if (dir.filename() == "index.tsv")
            dir = dir.parent_path();
        std::error_code ec;
        const fs::path canonical = fs::canonical(dir, ec);
        if (!ec)
            dir = canonical;
        std::vector<std::string> res = {dir.string()};
        const fs::path stage = dir.parent_path(), run = stage.parent_path();
        const std::string stage_name = stage.filename().string();
        const std::regex numbered(R"((\d+)_.*)");
        std::smatch m;
        if (dir.filename() != "operation_log" || !std::regex_match(stage_name, m, numbered))
            return res;
        const long number = std::stol(m[1].str());
        std::vector<std::pair<long, std::string>> later;
        for (fs::directory_iterator it(run, ec), end; !ec && it != end; it.increment(ec)) {
            const std::string name = it->path().filename().string();
            std::smatch mm;
            if (!std::regex_match(name, mm, numbered) || std::stol(mm[1].str()) <= number)
                continue;
            const fs::path log = it->path() / "operation_log";
            if (fs::exists(log / "index.tsv"))
                later.emplace_back(std::stol(mm[1].str()), log.string());
        }
        std::sort(later.begin(), later.end());
        for (const auto &p : later)
            res.push_back(p.second);
        return res;
    }
}
