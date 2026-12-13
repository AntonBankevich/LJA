#include "path_polishing.hpp"

#include "assembly_graph/assembly_graph.hpp"
#include <common/id_index.hpp>
#include <common/string_utils.hpp>
#include <fstream>
#include <set>
#include <sstream>
#include <unordered_map>

using namespace ag;

polishing::ContigPath polishing::ContigPath::RC() const {
    ContigPath res;
    res.name = name;
    for (auto it = vertices.rbegin(); it != vertices.rend(); ++it)
        res.vertices.emplace_back((*it)->rc().getId());
    for (auto it = edges.rbegin(); it != edges.rend(); ++it)
        res.edges.emplace_back((*it)->rc().getId());
    return res;
}

bool polishing::ContigPath::isSelfRC() const {
    ContigPath rc = RC();
    return rc.vertices == vertices && rc.edges == edges;
}

Sequence polishing::ContigPath::seq() const {
    SequenceBuilder sb;
    sb.append(vertices.front()->getSeq());
    for (const EdgeId &edge : edges)
        sb.append(edge->truncSeq());
    return sb.BuildSequence();
}

std::vector<size_t> polishing::ContigPath::vertexStarts() const {
    std::vector<size_t> res = {0};
    size_t end = vertices.front()->size();
    for (size_t i = 0; i < edges.size(); i++) {
        end += edges[i]->truncSize();
        res.emplace_back(end - vertices[i + 1]->size());
    }
    return res;
}

namespace {
//    Whether every successor of v has v as its only predecessor.
    bool SuccessorsOnlyFromHere(Vertex &v) {
        for (Edge &edge : v) {
            if (edge.getFinish().inDeg() != 1)
                return false;
        }
        return true;
    }

    size_t SuccessorsLength(Vertex &v) {
        size_t res = 0;
        for (Edge &edge : v)
            res += edge.getFinish().size();
        return res;
    }
}

int polishing::AbsorptionSide(Vertex &r, size_t max_absorbed) {
    if (r.inDeg() < 2 || r.outDeg() < 2 || r.size() >= max_absorbed || &r.rc() == &r)
        return 0;
    int preferred;
    if (r.outDeg() != r.inDeg())
        preferred = r.outDeg() > r.inDeg() ? 1 : -1;
    else if (SuccessorsLength(r) != SuccessorsLength(r.rc()))
        preferred = SuccessorsLength(r) > SuccessorsLength(r.rc()) ? 1 : -1;
    else
        preferred = r.isCanonical() ? 1 : -1;
    bool can_out = SuccessorsOnlyFromHere(r);
    bool can_in = SuccessorsOnlyFromHere(r.rc());
    if (preferred == 1)
        return can_out ? 1 : (can_in ? -1 : 0);
    return can_in ? -1 : (can_out ? 1 : 0);
}

std::vector<polishing::ContigPath>
polishing::LayoutContigPaths(logging::Logger &logger, AssemblyGraph &graph, size_t max_absorbed) {
    std::unordered_map<VertexId, int> side;
    size_t absorbed = 0;
    for (Vertex &v : graph.vertices()) {
        int s = AbsorptionSide(v, max_absorbed);
        side[v.getId()] = s;
        if (s != 0 && v.isCanonical())
            absorbed++;
    }
    std::vector<ContigPath> res;
    size_t extended = 0;
    for (Vertex &v : graph.verticesUnique()) {
        if (side.at(v.getId()) != 0)
            continue;
        ContigPath contig;
        contig.name = itos(v.getInnerId());
        contig.vertices.emplace_back(v.getId());
        if (v.inDeg() == 1) {
            Edge &edge = v.incFront();
            if (side.at(edge.getStart().getId()) == 1) {
                contig.vertices.insert(contig.vertices.begin(), edge.getStart().getId());
                contig.edges.insert(contig.edges.begin(), edge.getId());
            }
        }
        if (v.outDeg() == 1) {
            Edge &edge = v.front();
            if (side.at(edge.getFinish().getId()) == -1) {
                contig.vertices.emplace_back(edge.getFinish().getId());
                contig.edges.emplace_back(edge.getId());
            }
        }
        if (contig.vertices.size() > 1)
            extended++;
        res.emplace_back(std::move(contig));
    }
    logger.info() << "Laid out " << res.size() << " contig paths; " << absorbed
                  << " repeat junctions are absorbed into " << extended << " of them" << std::endl;
    return res;
}

namespace {
    struct OrientedContig {
        std::string name;
        polishing::ContigPath path;
        std::vector<size_t> starts;
        size_t len;
    };

    struct Occurrence {
        size_t contig;
        size_t index;
    };

    typedef std::unordered_map<VertexId, std::vector<Occurrence>> OccurrenceIndex;

//    The alignments of one line of the read path file, as lines of the alignment file. bad is set if the line names
//    a vertex or an edge the graph does not have.
    std::string AlignRead(const std::string &line, const std::vector<OrientedContig> &oriented,
                          const OccurrenceIndex &index,
                          const IdIndex<Vertex> &vertex_by_id, bool &bad) {
        std::istringstream is(line);
        std::string read_id;
        std::string type;
        is >> read_id >> type;
        std::stringstream os;
        std::set<std::pair<size_t, long long>> seen;
        auto print = [&](const OrientedContig &contig, size_t read_from, size_t read_to, size_t contig_from) {
            os << read_id << " " << read_from << " " << read_to << " " << contig.name << " " << contig_from << " "
               << contig_from + read_to - read_from << "\n";
        };
        auto vertex = [&](Vertex::id_type id) -> VertexId {
            if (!vertex_by_id.containsId(id)) {
                bad = true;
                return {};
            }
            return vertex_by_id.getById(id).getId();
        };
        if (type == "I") {
            Vertex::id_type id;
            size_t from;
            size_t to;
            while (is >> id >> from >> to) {
                VertexId vid = vertex(id);
                if (bad)
                    return "";
                auto it = index.find(vid);
                if (it == index.end())
                    continue;
                for (const Occurrence &occ : it->second) {
                    const OrientedContig &contig = oriented[occ.contig];
                    size_t contig_from = contig.starts[occ.index] + from;
                    if (seen.emplace(occ.contig, contig_from).second)
                        print(contig, 0, to - from, contig_from);
                }
            }
            return os.str();
        }
        VERIFY(type == "P");
        size_t left_cut;
        size_t right_cut;
        Vertex::id_type id;
        is >> left_cut >> right_cut >> id;
        std::vector<VertexId> vertices = {vertex(id)};
        std::vector<EdgeId> edges;
        size_t trunc;
        while (!bad && is >> trunc >> id) {
            VertexId next = vertex(id);
            if (bad)
                break;
            Edge *found = nullptr;
            for (Edge &edge : *vertices.back()) {
                if (edge.getFinish().getId() == next && edge.truncSize() == trunc) {
                    found = &edge;
                    break;
                }
            }
            if (found == nullptr) {
                bad = true;
                break;
            }
            edges.emplace_back(found->getId());
            vertices.emplace_back(next);
        }
        if (bad)
            return "";
        polishing::ContigPath read_path;
        read_path.vertices = vertices;
        read_path.edges = edges;
        std::vector<size_t> read_starts = read_path.vertexStarts();
        size_t label_len = read_starts.back() + vertices.back()->size();
        VERIFY(left_cut + right_cut <= label_len);
        const long long read_from = left_cut;
        const long long read_to = label_len - right_cut;
        const long long n = vertices.size();
        for (long long j = 0; j < n; j++) {
            auto it = index.find(vertices[j]);
            if (it == index.end())
                continue;
            for (const Occurrence &occ : it->second) {
                const OrientedContig &contig = oriented[occ.contig];
                const long long m = contig.path.vertices.size();
                const long long d = (long long) occ.index - j;
                if (!seen.emplace(occ.contig, d).second)
                    continue;
                const long long lo = std::max<long long>(0, -d);
                const long long hi = std::min<long long>(n, m - d);
                bool agree = true;
                for (long long t = lo; t < hi && agree; t++) {
                    agree = vertices[t] == contig.path.vertices[t + d] &&
                            (t == lo || edges[t - 1] == contig.path.edges[t + d - 1]);
                }
                if (!agree)
                    continue;
//                Label position x of the read path is position x + delta of the contig.
                const long long delta = (long long) contig.starts[lo + d] - (long long) read_starts[lo];
                const long long from = std::max<long long>(read_from + delta, 0);
                const long long to = std::min<long long>(read_to + delta, contig.len);
                if (from < to)
                    print(contig, from - delta - read_from, to - delta - read_from, from);
            }
        }
        return os.str();
    }
}

void polishing::PrintPathAlignments(logging::Logger &logger, size_t threads, AssemblyGraph &graph,
                                    const std::vector<ContigPath> &contigs,
                                    const std::experimental::filesystem::path &read_paths,
                                    const std::experimental::filesystem::path &alignments) {
    logger.info() << "Aligning reads to contig paths using read paths from " << read_paths << std::endl;
    std::vector<OrientedContig> oriented;
    for (const ContigPath &contig : contigs) {
        std::vector<size_t> starts = contig.vertexStarts();
        const size_t len = starts.back() + contig.vertices.back()->size();
        oriented.push_back({contig.name, contig, std::move(starts), len});
        if (!contig.isSelfRC()) {
            ContigPath rc = contig.RC();
            oriented.push_back({"-" + contig.name, rc, rc.vertexStarts(), len});
        }
    }
    OccurrenceIndex index;
    for (size_t c = 0; c < oriented.size(); c++) {
        for (size_t i = 0; i < oriented[c].path.vertices.size(); i++)
            index[oriented[c].path.vertices[i]].push_back({c, i});
    }
    IdIndex<Vertex> vertex_by_id(graph.vertices().begin(), graph.vertices().end());

    std::ifstream is(read_paths);
    std::ofstream os(alignments);
    const size_t batch_size = 100000;
    std::vector<std::string> lines;
    std::vector<std::string> results;
    size_t reads = 0;
    size_t aligned = 0;
    size_t bad = 0;
    auto flush = [&]() {
        results.assign(lines.size(), "");
        size_t batch_bad = 0;
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads) reduction(+:batch_bad)
        for (size_t i = 0; i < lines.size(); i++) {
            bool line_bad = false;
            results[i] = AlignRead(lines[i], oriented, index, vertex_by_id, line_bad);
            if (line_bad)
                batch_bad++;
        }
        bad += batch_bad;
        for (const std::string &res : results) {
            if (!res.empty())
                aligned++;
            os << res;
        }
        reads += lines.size();
        lines.clear();
    };
    std::string line;
    while (std::getline(is, line)) {
        if (line.empty())
            continue;
        lines.emplace_back(std::move(line));
        if (lines.size() == batch_size)
            flush();
    }
    flush();
    os.close();
    VERIFY_MSG(bad == 0, bad << " read paths name vertices or edges missing from the graph");
    logger.info() << aligned << " of " << reads << " reads were aligned to contig paths" << std::endl;
}
