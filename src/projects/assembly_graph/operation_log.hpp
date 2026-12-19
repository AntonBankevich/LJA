#pragma once

#include "graph_listeners.hpp"
#include "visualization.hpp"
#include <experimental/filesystem>
#include <atomic>
#include <memory>
#include <mutex>
#include <ostream>
#include <string>
#include <vector>

namespace ag {

//    Debug aid: a log of every graph edit, from which the history of any place can be drawn afterwards
//    (scripts/operation_history). The log is split into parts; each part starts with a dump of the whole graph and
//    lists the edits until the next part, one record per line (tab-separated, gzip):
//      V  vid size label color tooltip            vertex added (each strand as fired)
//      E  eid rc_eid start finish type label color tooltip  edge added; type: P(refix)/S(uffix)/-, then virtual
//                                                 u/s/p/m
//      DV vid / DE eid                            deleted
//      OP seq kind ...                            a complex event (see operation_log.cpp for the payloads)
//    Dumps contain V and E records only. Add records are written when the thread's next complex event reaches the log
//    (or at the next serial point), so their labels already include what the other listeners attached to the new
//    vertices and edges: the log must be the last listener of the graph. Labels come from the given printer; edge
//    tooltips are what the reference alignments put there (debug runs with --paths: most alignment fragments of a
//    tracked path lie on edges). Bulk label changes (estimates, coverage after read correction) appear in the next dump
//    only.
//    Thread-safe for edits run in parallel: each operation's records stay together in its thread's buffer, which is
//    appended under a lock. Observes only, so the graph evolves the same with or without the log.
    class OperationLog : public ResolutionListener {
    public:
        OperationLog(AssemblyGraph &graph, std::experimental::filesystem::path dir, Printer printer);
        ~OperationLog() override;

//        Ends the current part and starts a new one named name: writes NN_name.dump.gz (the graph now) and opens
//        NN_name.ops.gz for the edits that follow. Must be called outside parallel regions.
        void startPart(const std::string &name);
//        Ends the current part (also done by the destructor).
        void finish();

        void fireAddVertex(Vertex &v) override;
        void fireAddEdge(Edge &e) override;
        void fireDeleteVertex(Vertex &v) override;
        void fireDeleteEdge(Edge &e) override;
        void fireEdgeToSupreVertex(Vertex &v, Edge &e) override;
        void fireReplacePath(const PathReplacement &replacement) override;
        void fireCutVertex(const VertexCut &cut) override;
        void fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) override;
        void fireMergePathToEdge(const RAGraphPath &path, Edge &new_edge) override;
        void fireMergeTipsToEdge(Edge &new_edge, Edge &left, Edge &right,
                                 const AlignmentForm &left_al, const AlignmentForm &right_al) override;
        void fireSplitEdge(Edge &edge, const RAGraphPath &split) override;

    private:
//        One thread's records since its last flush: finished lines plus the vertices and edges added since, whose
//        lines are written (with labels) at the flush.
        struct Buffer {
            std::string lines;
            std::vector<VertexId> added_vertices;
            std::vector<EdgeId> added_edges;
        };

        Buffer &buffer();
        std::string vertexLine(Vertex &v) const;
        std::string edgeLine(Edge &e) const;
//        Moves the pending adds, as lines with their current labels, behind the buffer's lines.
        void takeAdds(Buffer &buf) const;
//        Appends the thread's pending adds and then record to its lines, and writes them to the part.
        void complexEvent(const std::string &record);
        void flush(Buffer &buf);
        void flushAll();

//        Unique among all logs: the key of this log's buffer in every thread.
        const size_t number;
        std::experimental::filesystem::path dir;
        Printer printer;
        std::vector<std::unique_ptr<Buffer>> buffers;
        std::unique_ptr<std::ostream> ops;
        std::mutex ops_lock;
        std::atomic<size_t> op_count{0};
        size_t part_count = 0;
    };
}
