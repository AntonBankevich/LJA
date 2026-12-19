#include "reference_track.hpp"
#include "http_server.hpp"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <map>
#include <regex>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

namespace dot_viewer {
    namespace {
        bool extractNumber(const std::regex &re, const std::string &text, double &value) {
            std::smatch m;
            if (!std::regex_search(text, m, re) || m.size() < 2)
                return false;
            try {
                value = std::stod(m[1].str());
            } catch (const std::exception &) {
                return false;
            }
            return true;
        }

//        "<->contig[a:b]-><id>[x,y]" or "<->contig[a:L-b]-><id>.<code>[x,y]"
        const std::regex FRAGMENT_RE(R"((-?)([^\s\[\]]+)\[(\d+):(\d+)(?:-(\d+))?\]->(-?\d+)((?:\.[0-9A-Za-z]+)?)\[(\d+),(\d+)\])");

        struct Fragment {
            std::string contig;
            bool rc;
            size_t left;
            size_t right_or_length;
            bool from_end;          // right = right_or_length - from_end_value
            size_t from_end_value;
            size_t x, y;            // in the vertex or edge
            bool on_edge;
            size_t source;          // dot vertex or edge index
        };

        void collect(const std::string &text, bool on_edge, size_t source, std::vector<Fragment> &res) {
            for (std::sregex_iterator it(text.begin(), text.end(), FRAGMENT_RE), end; it != end; ++it) {
                const std::smatch &m = *it;
                Fragment f;
                f.rc = m[1].length() > 0;
                f.contig = m[2].str();
                f.left = std::stoull(m[3].str());
                f.right_or_length = std::stoull(m[4].str());
                f.from_end = m[5].matched;
                f.from_end_value = f.from_end ? std::stoull(m[5].str()) : 0;
                f.x = std::stoull(m[8].str());
                f.y = std::stoull(m[9].str());
                f.on_edge = on_edge;
                f.source = source;
                if (on_edge != (m[7].length() > 0))
                    continue;  // an edge fragment in a vertex tooltip or the other way round: not ours
                res.push_back(f);
            }
        }
    }

    ReferenceTrack::ReferenceTrack(const DotGraph &graph, const FoldParams &params) {
        std::regex len_re(params.length_regex), trunc_re(params.trunc_regex);
        const size_t n = graph.nodeCount();
        std::vector<Node> nodes(n);
        std::unordered_map<std::string, size_t> by_name;
        for (size_t v = 0; v < n; ++v) {
            by_name[graph.node(v).name] = v;
            nodes[v].index = v;
            nodes[v].name = graph.node(v).name;
            const DotAttr *label = findAttr(graph.node(v).attrs, "label");
            double len = 0;
            nodes[v].length = label && extractNumber(len_re, label->value, len) ? len : -1;
            const DotAttr *tip = findAttr(graph.node(v).attrs, "tooltip");
            if (tip)
                nodes[v].tooltip = tip->value;
        }
        for (size_t v = 0; v < n; ++v) {
            const std::string &name = graph.node(v).name;
            std::string other = !name.empty() && name[0] == '-' ? name.substr(1) : "-" + name;
            auto it = by_name.find(other);
            nodes[v].twin = it != by_name.end() ? (long long) it->second : -1;
        }
        std::vector<Edge> edges(graph.edgeCount());
        for (size_t e = 0; e < graph.edgeCount(); ++e) {
            edges[e].from = graph.edge(e).from;
            edges[e].to = graph.edge(e).to;
            const DotAttr *label = findAttr(graph.edge(e).attrs, "label");
            double t = 0;
            edges[e].trunc = label && extractNumber(trunc_re, label->value, t) ? t : -1;
            const DotAttr *tip = findAttr(graph.edge(e).attrs, "labeltooltip");
            if (tip)
                edges[e].tooltip = tip->value;
        }
        build(nodes, edges);
    }

    ReferenceTrack::ReferenceTrack(const std::vector<Node> &nodes, const std::vector<Edge> &edges) {
        build(nodes, edges);
    }

    double ReferenceTrack::nodeLength(size_t node) const {
        auto it = info.find(node);
        return it == info.end() ? -1 : it->second.length;
    }

    long long ReferenceTrack::twinOf(size_t node) const {
        auto it = info.find(node);
        return it == info.end() ? -1 : it->second.twin;
    }

    void ReferenceTrack::build(const std::vector<Node> &nodes, const std::vector<Edge> &edges) {
        for (const Node &node : nodes)
            info[node.index] = {node.name, node.length, node.twin};
        std::vector<Fragment> fragments;
        for (const Node &node : nodes)
            if (!node.tooltip.empty())
                collect(node.tooltip, false, node.index, fragments);
        for (size_t e = 0; e < edges.size(); ++e)
            if (!edges[e].tooltip.empty())
                collect(edges[e].tooltip, true, e, fragments);

//        Contigs: lengths from "[a:L-b]", forward ones first in order of appearance.
        std::map<std::string, size_t> contig_index;
        std::unordered_set<std::string> forward;
        std::vector<std::string> order;
        std::unordered_map<std::string, std::pair<size_t, bool>> length;  // (length, exact)
        for (const Fragment &f : fragments) {
            if (!f.rc)
                forward.insert(f.contig);
            if (!length.count(f.contig))
                order.push_back(f.contig);
            auto &l = length[f.contig];
            if (f.from_end) {
                l = {f.right_or_length, true};
            } else if (!l.second) {
                l.first = std::max(l.first, f.right_or_length);
            }
        }
        std::stable_partition(order.begin(), order.end(), [&](const std::string &c) {return forward.count(c) > 0;});
        for (const std::string &c : order) {
            if (!forward.count(c) && !length[c].second)
                continue;  // only reverse complement fragments and no way to flip them
            contig_index[c] = contigs_.size();
            contigs_.push_back({c, length[c].first, length[c].second});
        }

        std::vector<ReferenceMark> raw;
        for (const Fragment &f : fragments) {
            if (f.rc && forward.count(f.contig))
                continue;  // the forward fragments already cover it
            auto ci = contig_index.find(f.contig);
            if (ci == contig_index.end())
                continue;
            const ReferenceContig &contig = contigs_[ci->second];
            size_t left = f.left;
            size_t right = f.from_end ? f.right_or_length - std::min(f.right_or_length, f.from_end_value)
                                      : f.right_or_length;
            if (right <= left || f.y <= f.x)
                continue;
//            Parts (in the fragment's own contig coordinates) on dot vertices, with their coordinates in the vertex.
            struct Part {size_t a, b, v, x, y;};
            std::vector<Part> parts;
            if (!f.on_edge) {
                parts.push_back({left, right, f.source, f.x, f.y});
            } else {
                const Edge &edge = edges[f.source];
                double s = nodeLength(edge.from), fin = nodeLength(edge.to), t = edge.trunc;
                auto ref = [&](double pos) {return std::min<double>(right, left + std::max(0.0, pos - double(f.x)));};
                if (s > 0 && double(f.x) < s) {
                    const double to = std::min<double>(f.y, s);
                    parts.push_back({left, size_t(ref(to)), edge.from, f.x, size_t(to)});
                }
                if (s > 0 && fin > 0 && t >= 0) {
                    double finish_start = s + t - fin;
                    if (double(f.y) > finish_start) {
                        const double from = std::max<double>(f.x, finish_start);
                        parts.push_back({size_t(ref(from)), right, edge.to, size_t(from - finish_start),
                                         size_t(double(f.y) - finish_start)});
                    }
                }
            }
            for (Part p : parts) {
                if (p.b <= p.a)
                    continue;
                if (f.rc) {
                    size_t len = contig.length;
                    if (p.b > len)
                        continue;
                    size_t na = len - p.b, nb = len - p.a;
                    p.a = na;
                    p.b = nb;
//                    The reverse complement contig reads the vertex where the contig reads its twin.
                    const double vlen = nodeLength(p.v);
                    if (vlen > 0 && double(p.y) <= vlen) {
                        size_t nx = size_t(vlen) - p.y, ny = size_t(vlen) - p.x;
                        p.x = nx;
                        p.y = ny;
                    }
                    if (twinOf(p.v) >= 0)
                        p.v = size_t(twinOf(p.v));
                }
                raw.push_back({ci->second, p.a, p.b, p.v, p.x, p.y, {}});
            }
        }

//        Merge parts nested in another part of the same vertex on the same contig.
        std::sort(raw.begin(), raw.end(), [](const ReferenceMark &x, const ReferenceMark &y) {
            if (x.contig != y.contig) return x.contig < y.contig;
            if (x.node != y.node) return x.node < y.node;
            if (x.start != y.start) return x.start < y.start;
            return x.end > y.end;
        });
//        Then join the parts of one traversal: the next part starts in the vertex no earlier than the last one did, and
//        both the reference gap and the vertex gap between them (negative: overlap) are at most MAX_JOIN_DIFF. A gap
//        of more than one base on either side is a difference from the reference; the stretch keeps its pieces.
        const long long max_diff = (long long) MAX_JOIN_DIFF;
        for (size_t i = 0; i < raw.size();) {
            size_t j = i;
            size_t max_end = 0;
            size_t first = marks_.size();
            for (; j < raw.size() && raw[j].contig == raw[i].contig && raw[j].node == raw[i].node; ++j) {
                if (j > i && raw[j].end <= max_end)
                    continue;
                max_end = std::max(max_end, raw[j].end);
                const ReferencePiece piece{raw[j].start, raw[j].end, raw[j].x, raw[j].y};
                if (marks_.size() > first) {
                    ReferenceMark &last = marks_.back();
                    const long long ref_gap = (long long) raw[j].start - (long long) last.end;
                    const long long vertex_gap = (long long) raw[j].x - (long long) last.y;
                    if (raw[j].x >= last.pieces.back().x && std::abs(ref_gap) <= max_diff &&
                        std::abs(vertex_gap) <= max_diff) {
                        last.end = std::max(last.end, raw[j].end);
                        last.y = std::max(last.y, raw[j].y);
                        last.pieces.push_back(piece);
                        continue;
                    }
                }
                marks_.push_back(raw[j]);
                marks_.back().pieces = {piece};
            }
            i = j;
        }
        for (ReferenceMark &m : marks_)
            if (m.pieces.size() == 1)
                m.pieces.clear();
        std::sort(marks_.begin(), marks_.end(), [](const ReferenceMark &x, const ReferenceMark &y) {
            if (x.contig != y.contig) return x.contig < y.contig;
            if (x.start != y.start) return x.start < y.start;
            return x.end < y.end;
        });
    }

    size_t ReferenceTrack::addAnnotations(const std::vector<std::string> &bed_files) {
        std::unordered_map<std::string, size_t> index;
        for (size_t i = 0; i < contigs_.size(); ++i)
            index[contigs_[i].name] = i;
        size_t added = 0;
        for (const std::string &path : bed_files) {
            std::ifstream in(path);
            std::string line;
            std::string track;
            const std::regex track_name_re(R"re(\bname=(?:"([^"]*)"|(\S+)))re");
            while (std::getline(in, line)) {
                if (line.compare(0, 5, "track") == 0) {
                    std::smatch m;
                    track = std::regex_search(line, m, track_name_re) ? (m[1].matched ? m[1].str() : m[2].str()) : "";
                    continue;
                }
                if (line.empty() || line[0] == '#' || line.compare(0, 7, "browser") == 0)
                    continue;
                std::vector<std::string> f;
                std::istringstream ls(line);
                for (std::string field; std::getline(ls, field, '\t');)
                    f.push_back(field);
                if (f.size() < 3)
                    continue;
                auto it = index.find(f[0]);
                if (it == index.end())
                    continue;
                try {
                    const char strand = f.size() > 5 && (f[5] == "+" || f[5] == "-") ? f[5][0] : '.';
                    ReferenceAnnotation a{it->second, std::stoll(f[1]), std::stoll(f[2]), f.size() > 3 ? f[3] : "",
                                          f.size() > 8 ? f[8] : "", strand, track};
                    if (a.end < a.start)
                        continue;
                    annotations_.push_back(std::move(a));
                    ++added;
                } catch (const std::exception &) {
                }
            }
        }
        return added;
    }

    std::string ReferenceTrack::json() const {
        std::ostringstream os;
        os << "{\"ok\":true,\"contigs\":[";
        for (size_t i = 0; i < contigs_.size(); ++i)
            os << (i ? "," : "") << "{\"name\":\"" << jsonEscape(contigs_[i].name) << "\",\"length\":"
               << contigs_[i].length << ",\"exact\":" << (contigs_[i].exact_length ? "true" : "false") << "}";
        os << "],\"marks\":[";
        for (size_t i = 0; i < marks_.size(); ++i) {
            const ReferenceMark &m = marks_[i];
            os << (i ? "," : "") << "[" << m.contig << "," << m.start << "," << m.end << "," << m.node << ","
               << twinOf(m.node) << "," << (long long) std::max(0.0, nodeLength(m.node)) << "," << m.x << "," << m.y
               << ",[";
            for (size_t k = 0; k < m.pieces.size(); ++k)
                os << (k ? "," : "") << "[" << m.pieces[k].start << "," << m.pieces[k].end << "," << m.pieces[k].x
                   << "," << m.pieces[k].y << "]";
            os << "]]";
        }
        os << "],\"names\":[";
//        Names of all vertices that have marks, by index, so the page can label them without the whole graph.
        std::vector<size_t> named;
        for (const ReferenceMark &m : marks_)
            named.push_back(m.node);
        std::sort(named.begin(), named.end());
        named.erase(std::unique(named.begin(), named.end()), named.end());
        for (size_t i = 0; i < named.size(); ++i) {
            auto it = info.find(named[i]);
            const std::string name = it == info.end() ? "#" + std::to_string(named[i]) : it->second.name;
            os << (i ? "," : "") << "[" << named[i] << ",\"" << jsonEscape(name) << "\"]";
        }
        os << "],\"annotations\":[";
        for (size_t i = 0; i < annotations_.size(); ++i) {
            const ReferenceAnnotation &a = annotations_[i];
            os << (i ? "," : "") << "[" << a.contig << "," << a.start << "," << a.end << ",\"" << jsonEscape(a.name)
               << "\",\"" << jsonEscape(a.color) << "\",\"" << a.strand << "\",\"" << jsonEscape(a.track) << "\"]";
        }
        os << "]}";
        return os.str();
    }
}
