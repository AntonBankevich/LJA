#include "operation_log.hpp"
#include "assembly_graph.hpp"
#include "common/dir_utils.hpp"
#include "common/string_utils.hpp"
#include "sequences/stream.hpp"
#include <omp.h>
#include <algorithm>
#include <fstream>
#include <unordered_map>

using namespace ag;

//    Complex event payloads (lists are comma-separated, "-" when empty):
//      OP seq replace  old_vids old_eids new_vids new_eids dominant_index old_positions
//                      (old_positions: where each old vertex starts in the new path's sequence)
//      OP seq resolve  core_vid new_vertices new_edges hanging
//                      new_vertices: vid:in_eid:out_eid:support:shift (shift: where core starts in the vertex)
//                      new_edges: eid:in_eid:out_eid:support; hanging: vid:end(0/1)
//      OP seq cut      old_vid new_vid start_cut end_cut
//      OP seq supre    eid start_vid finish_vid new_vid
//      OP seq mergeToEdge  vids eids new_eid
//      OP seq tips     new_eid left_eid right_eid
//      OP seq split    eid vids eids
//    Mirrored events are logged as fired (forward, then rc unless self-rc).
namespace {
    std::string Escape(const std::string &s) {
        std::string res;
        res.reserve(s.size());
        for (char c : s) {
            if (c == '\n')
                res += "\\n";
            else if (c == '\t')
                res += ' ';
            else
                res += c;
        }
        return res;
    }

    std::string EdgeType(const Edge &e) {
        std::string res = e.isPrefix() ? "P" : e.isSuffix() ? "S" : "-";
        res += VirtualTypeTag(e.getVirtualType());
        return res;
    }

    std::string List(const std::vector<std::string> &items) {
        return items.empty() ? "-" : join(",", items);
    }

    std::string PathVertices(const RAGraphPath &path) {
        std::vector<std::string> res;
        for (Vertex &v : path.vertices())
            res.push_back(itos(v.getInnerId()));
        return List(res);
    }

    std::string PathEdges(const RAGraphPath &path) {
        std::vector<std::string> res;
        for (Edge &e : path.edges())
            res.push_back(e.getInnerId().str());
        return List(res);
    }

//    Every thread's buffer for every log, by the log's unique number (an address could be reused by a later log).
    std::atomic<size_t> next_log_number{0};
    thread_local std::unordered_map<size_t, void *> thread_buffers;
}

OperationLog::OperationLog(AssemblyGraph &graph, std::experimental::filesystem::path dir, Printer printer) :
        ResolutionListener(graph, "OperationLog"), number(next_log_number++), dir(std::move(dir)),
        printer(std::move(printer)) {
    ensure_dir_existance(this->dir);
    std::ofstream(this->dir / "index.tsv") << "part\tdump_vertices\tops\n";
}

OperationLog::~OperationLog() {
    finish();
}

OperationLog::Buffer &OperationLog::buffer() {
    auto it = thread_buffers.find(number);
    if (it != thread_buffers.end())
        return *static_cast<Buffer *>(it->second);
    std::lock_guard<std::mutex> guard(ops_lock);
    buffers.emplace_back(std::make_unique<Buffer>());
    thread_buffers[number] = buffers.back().get();
    return *buffers.back();
}

std::string OperationLog::vertexLine(Vertex &v) const {
    const DotAttributes a = printer.vertexAttributes(v);
    return "V\t" + itos(v.getInnerId()) + "\t" + itos(v.size()) + "\t" + Escape(a.label) + "\t" + Escape(a.color) +
           "\t" + Escape(a.tooltip) + "\n";
}

std::string OperationLog::edgeLine(Edge &e) const {
    const DotAttributes a = printer.edgeAttributes(e);
    return "E\t" + e.getInnerId().str() + "\t" + e.rc().getInnerId().str() + "\t" + itos(e.getStart().getInnerId()) +
           "\t" + itos(e.getFinish().getInnerId()) + "\t" + EdgeType(e) + "\t" + Escape(a.label) + "\t" +
           Escape(a.color) + "\t" + Escape(a.tooltip) + "\n";
}

void OperationLog::takeAdds(Buffer &buf) const {
    for (VertexId v : buf.added_vertices)
        buf.lines += vertexLine(*v);
    for (EdgeId e : buf.added_edges)
        buf.lines += edgeLine(*e);
    buf.added_vertices.clear();
    buf.added_edges.clear();
}

void OperationLog::flush(Buffer &buf) {
    takeAdds(buf);
    std::lock_guard<std::mutex> guard(ops_lock);
    if (ops)
        *ops << buf.lines;
    buf.lines.clear();
}

void OperationLog::flushAll() {
    VERIFY(!omp_in_parallel());
    for (std::unique_ptr<Buffer> &buf : buffers)
        flush(*buf);
}

void OperationLog::complexEvent(const std::string &record) {
    Buffer &buf = buffer();
    takeAdds(buf);
    buf.lines += "OP\t" + itos(op_count++) + "\t" + record + "\n";
    flush(buf);
}

void OperationLog::startPart(const std::string &name) {
    finish();
    const std::string base = itos(part_count, 2) + "_" + name;
    part_count++;
    size_t dumped = 0;
    {
        gzstream::ogzstream dump((dir / (base + ".dump.gz")).c_str());
        AssemblyGraph &graph = getGraph();
        for (Vertex &v : graph.vertices()) {
            if (v.marked())
                continue;
            dump << vertexLine(v);
            dumped++;
        }
        for (Vertex &v : graph.vertices()) {
            if (v.marked())
                continue;
            for (Edge &e : v)
                dump << edgeLine(e);
        }
    }
    op_count = 0;
    std::lock_guard<std::mutex> guard(ops_lock);
    ops = std::make_unique<gzstream::ogzstream>((dir / (base + ".ops.gz")).c_str());
    std::ofstream(dir / "index.tsv", std::ios::app) << base << "\t" << dumped << "\t";
}

void OperationLog::finish() {
    if (!ops)
        return;
    flushAll();
    std::lock_guard<std::mutex> guard(ops_lock);
    ops.reset();
    std::ofstream(dir / "index.tsv", std::ios::app) << op_count << "\n";
}

void OperationLog::fireAddVertex(Vertex &v) {
    buffer().added_vertices.push_back(v.getId());
}

void OperationLog::fireAddEdge(Edge &e) {
    buffer().added_edges.push_back(e.getId());
}

//    Deleted vertices go in removeMarked, a serial point: everything pending is written before.
void OperationLog::fireDeleteVertex(Vertex &v) {
    if (!omp_in_parallel())
        flushAll();
    buffer().lines += "DV\t" + itos(v.getInnerId()) + "\n";
}

void OperationLog::fireDeleteEdge(Edge &e) {
    Buffer &buf = buffer();
//    An edge added and deleted before any flush would otherwise be written after its deletion.
    for (size_t i = 0; i < buf.added_edges.size(); i++)
        if (buf.added_edges[i] == e.getId()) {
            buf.lines += edgeLine(e);
            buf.added_edges.erase(buf.added_edges.begin() + i);
            break;
        }
    buf.lines += "DE\t" + e.getInnerId().str() + "\n";
}

void OperationLog::fireEdgeToSupreVertex(Vertex &v, Edge &e) {
    complexEvent("supre\t" + e.getInnerId().str() + "\t" + itos(e.getStart().getInnerId()) + "\t" +
                 itos(e.getFinish().getInnerId()) + "\t" + itos(v.getInnerId()));
}

void OperationLog::fireReplacePath(const PathReplacement &rep) {
    const RAGraphPath &old_path = rep.oldPath();
    const RAGraphPath &new_path = rep.newPath();
    size_t dominant_index = 0;
    while (new_path.getVertex(dominant_index) != rep.getDominant())
        dominant_index++;
    std::vector<std::string> positions;
    for (size_t i = 0; i <= old_path.size(); i++)
        positions.push_back(itos(rep.oldPosition(i)));
    complexEvent("replace\t" + PathVertices(old_path) + "\t" + PathEdges(old_path) + "\t" + PathVertices(new_path) +
                 "\t" + PathEdges(new_path) + "\t" + itos(dominant_index) + "\t" + List(positions));
}

void OperationLog::fireCutVertex(const VertexCut &cut) {
    complexEvent("cut\t" + itos(cut.oldVertex().getInnerId()) + "\t" + itos(cut.newVertex().getInnerId()) + "\t" +
                 itos(cut.startCut()) + "\t" + itos(cut.endCut()));
}

void OperationLog::fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) {
    std::vector<std::string> vertices;
    for (const auto &p : resolution) {
        Vertex &v = *p.first;
        vertices.push_back(itos(v.getInnerId()) + ":" + p.second.incomingId().innerId().str() + ":" +
                           p.second.outgoingId().innerId().str() + ":" + itos(p.second.getSupport()) + ":" +
                           itos((v.size() - core.size()) / 2));
    }
    std::sort(vertices.begin(), vertices.end());
    std::vector<std::string> edges;
    for (const auto &p : resolution.newEdges())
        edges.push_back(p.first.innerId().str() + ":" + p.second.incomingId().innerId().str() + ":" +
                        p.second.outgoingId().innerId().str() + ":" + itos(p.second.getSupport()));
    std::vector<std::string> hanging;
    for (const auto &p : resolution.hangingVertices())
        hanging.push_back(itos(p.first.innerId()) + ":" + (p.second ? "1" : "0"));
    complexEvent("resolve\t" + itos(core.getInnerId()) + "\t" + List(vertices) + "\t" + List(edges) + "\t" +
                 List(hanging));
}

void OperationLog::fireMergePathToEdge(const RAGraphPath &path, Edge &new_edge) {
    complexEvent("mergeToEdge\t" + PathVertices(path) + "\t" + PathEdges(path) + "\t" + new_edge.getInnerId().str());
}

void OperationLog::fireMergeTipsToEdge(Edge &new_edge, Edge &left, Edge &right, const AlignmentForm &,
                                       const AlignmentForm &) {
    complexEvent("tips\t" + new_edge.getInnerId().str() + "\t" + left.getInnerId().str() + "\t" +
                 right.getInnerId().str());
}

void OperationLog::fireSplitEdge(Edge &edge, const RAGraphPath &split) {
    complexEvent("split\t" + edge.getInnerId().str() + "\t" + PathVertices(split) + "\t" + PathEdges(split));
}
