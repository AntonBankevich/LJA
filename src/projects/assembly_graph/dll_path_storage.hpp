#pragma once
#include "alignment_chain.hpp"
#include "dll_path.hpp"
#include "common/dir_utils.hpp"
#include "libcuckoo/cuckoohash_map.hh"
#include <atomic>
#include <list>
#include <memory>
#include <mutex>

namespace ag {
//    One element of a tracked path: a node or a connector. A node is an alignment of a contig segment to a vertex (in a
//    DBG, before the conversion to a supregraph, also to an edge). A connector stands between two consecutive nodes and
//    tells whether they are connected: the contig runs from the first node's vertex along the edge into the second
//    node's vertex. A node always has connectors on both sides. Connectors may follow one another where a node was
//    removed (a gap); there should not be many such runs.
//    Ownership in parallel operations: the thread that changes a vertex owns the nodes on it, the next field of each
//    such node's previous connector and the prev field of its next connector. connected may be cleared from either
//    side, so it is atomic. A connected connector always has nodes on both sides (removing a node clears both its
//    connectors), so connectedness is read from the flag alone; the node across a connector (the far link) is read
//    only by a thread that owns its vertex.
    struct PathElement {
        PathElement *prev = nullptr;
        PathElement *next = nullptr;
//        Invalid for connectors.
        AlignmentFragment fragment;
//        Connectors only.
        std::atomic<bool> connected{false};

        PathElement() = default;
        explicit PathElement(const AlignmentFragment &fragment) : fragment(fragment) {}
        bool isNode() const {return fragment.valid();}
//        Two nodes are connected iff exactly one connector lies between them and it is connected.
        bool connectedToNext() const {return next->connected.load();}
        bool connectedToPrev() const {return prev->connected.load();}
        PathElement &nextNode() const {return *next->next;}
        PathElement &prevNode() const {return *prev->prev;}
    };

//    The path of one contig strand: head, node, connector, node, ..., node, tail, with head and tail connectors.
//    Elements are allocated by the path and freed by whoever removes them (or by the path's destructor).
    class TrackedPath {
    private:
        Contig *contig;
        bool drawn;
        PathElement head;
        PathElement tail;
    public:
        TrackedPath(Contig &contig, bool drawn);
        TrackedPath(const TrackedPath &) = delete;
        TrackedPath &operator=(const TrackedPath &) = delete;
        ~TrackedPath();

        Contig &getContig() const {return *contig;}
//        Drawn paths (places of interest) get DrawPathsAtCheckpoint pictures. The others are the reference (the whole
//        genome): they label pictures and give the true multiplicities (see vertexTraversals).
        bool isDrawn() const {return drawn;}
        bool isReference() const {return !drawn;}
        PathElement &first() {return *head.next;}
        PathElement &getTail() {return tail;}
        bool isEnd(const PathElement &element) const {return &element == &tail;}
//        Appends a node, preceded by a connector with the given flag (ignored before the first node). Serial use only.
        PathElement &pushBack(const AlignmentFragment &fragment, bool connected);
//        Appends a disconnected connector (a gap). Serial use only.
        void pushGap();
//        The nodes in path order. Not for parallel regions.
        std::vector<PathElement *> nodes();
    };

    class DLLAlignmentStorage : public ResolutionListener {
    private:
        typedef std::vector<PathElement *> NodeRecord;
//        contigs and paths only change in addContig and load, which are not concurrent. The indices are concurrent
//        maps (records behind unique_ptrs keep their addresses); the record of a vertex (an edge, in a DBG) is changed
//        only by the thread that owns the vertex.
        std::list<Contig> contigs;
        std::unordered_map<std::string, std::unique_ptr<TrackedPath>> paths;
        libcuckoo::cuckoohash_map<ConstVertexId, std::unique_ptr<NodeRecord>> vertex_map;
        libcuckoo::cuckoohash_map<ConstEdgeId, std::unique_ptr<NodeRecord>> edge_map;

        std::ostream *log_stream = nullptr;
//        Serializes writes to log_stream from threads changing different paths.
        std::unique_ptr<std::mutex> log_lock = std::make_unique<std::mutex>();

        TrackedPath &addPath(Contig &contig, bool drawn);
        void indexNode(PathElement &node);
        void unindexNode(PathElement &node);
        NodeRecord *findRecord(ConstVertexId vid) const;
        NodeRecord *findRecord(ConstEdgeId eid) const;
//        A copy of the vertex's (edge's) record: handlers change records while going through them.
        NodeRecord nodesOn(const Vertex &vertex) const;
        NodeRecord nodesOn(const Edge &edge) const;

//        Replaces the run of nodes from first to last (with the connectors between them) by nodes on fragments, with
//        connectors between consecutive ones connected as in inner_connected. The connectors before first and after last
//        stay. An empty fragments removes the run and leaves its outer connectors next to each other, disconnected.
//        The caller owns every vertex of the run and of fragments.
        void replaceRun(PathElement &first, PathElement &last, const std::vector<AlignmentFragment> &fragments,
                        const std::vector<bool> &inner_connected, const std::string &source);
        void replaceNode(PathElement &node, const AlignmentFragment &fragment, const std::string &source) {
            replaceRun(node, node, {fragment}, {}, source);
        }
//        Removes the node, leaving a gap. A segment-less node next to it (an in-between, kept only while connected on
//        both sides) goes too; it is on a graph neighbour of the node's vertex, which the caller owns.
        void removeNode(PathElement &node, const std::string &source);
//        Clears the connector; a segment-less node next to it goes, as in removeNode.
        void disconnect(PathElement &connector, const std::string &source);
//        Removes element if it is a segment-less node (no further cascade).
        void dropInBetween(PathElement &element, const std::string &source);
        void logChange(const std::string &source, const std::vector<AlignmentFragment> &old_fragments,
                       const std::vector<AlignmentFragment> &new_fragments);

//        Whether a node on fragment would be in the normal form: it contains a sample segment of its vertex, or its
//        vertex has none (an in-between, kept only where the caller connects it).
        bool keepsNode(const AlignmentFragment &fragment) const;
//        Builds a supregraph path in normal form from fragments in contig order, which may be edge segments of the
//        supregraph (paths saved in the old format): edge segments are split into the parts on their two vertices,
//        consecutive parts of one vertex occurrence are joined, consecutive occurrences connected where the contig runs
//        along the edge between them, and nodes the normal form does not have are dropped.
        void appendNormalized(TrackedPath &path, const std::vector<AlignmentFragment> &fragments);

    public:
        DLLAlignmentStorage(ResolutionFire &fire) : ResolutionListener(fire, "DLLAlignmentStorage") {}

//        Debug aid: while logging is on, every change of a path is printed (old and new nodes) to out.
        void startLogging(std::ostream &out) {log_stream = &out;}

//        Registers a contig and its rc with their alignment to the DBG the storage is attached to (edge segments).
//        Consecutive alignments are connected if they are linked through a vertex. drawn: see TrackedPath::isDrawn.
        //TODO: change interface to avoid direct usage of dbg related AlignmentChain objects
        void addContig(Contig new_contig, std::vector<AlignmentChain<Contig, Edge>> &als, bool drawn = true);
//        Names of the tracked contigs without their rc copies ("-name"), sorted; with drawn_only, only drawn paths.
        std::vector<std::string> forwardContigNames(bool drawn_only = false) const;
//        The path of a contig strand ("name" or "-name").
        TrackedPath &getPath(const std::string &contig_name) {return *paths.at(contig_name);}
//        The vertices contig's current path visits, in path order without repeats. Not for parallel regions.
        std::vector<VertexId> pathVertices(const std::string &contig_name);
//        Writes every contig (forward copy, with its sequence and whether it is drawn) and the current paths of both its
//        strands, element by element. load restores them into an empty storage attached to the graph loaded with the
//        same vertex ids; it also reads the format before 2026-12-19 (fragments only, possibly on supregraph edges) and
//        normalizes such paths. Logging is not saved.
        void save(const std::experimental::filesystem::path &file);
        void load(const std::experimental::filesystem::path &file);

        void fireDeleteVertex(Vertex &v) override;
        void fireDeleteEdge(Edge &e) override;
        void fireEdgeToSupreVertex(Vertex &v, Edge &e) override;
        void fireReplacePath(const PathReplacement &replacement) override;
        void fireCutVertex(const VertexCut &cut) override;
        void fireMergeLoop(const ag::GraphPath &path, Vertex &new_vertex) override {VERIFY(false);}
//        DBG edits: tracked paths support no DBG edits after their alignment, only the conversion to a supregraph.
        void fireMergePathToEdge(const RAGraphPath &path, Edge &new_edge) override;
        void fireMergeTipsToEdge(Edge &new_edge, Edge &left, Edge &right,
                                 const AlignmentForm &left_al, const AlignmentForm &right_al) override;
        void fireSplitEdge(Edge &edge, const RAGraphPath &split) override;
        void fireResetEdgeCodes(logging::Logger &logger, size_t threads, AssemblyGraph &graph,
                                const EdgeCodeFunction &new_code) override {}
        void fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) override;

//        One visit of a contig strand ("name" or "-name") to a vertex: a node. covered is how much of the vertex the
//        contig spells there; at_end is set if the node is the first or last of the path.
        struct VertexTraversal {
            const Contig *contig;
            size_t covered;
            bool at_end;
        };
//        Whether some contig path has a node on the vertex.
        bool isOnPath(const Vertex &vertex) const;
//        All visits of all vertices by the reference paths (by all paths if no reference is tracked: runs that pass the
//        reference as drawn paths). Each genome copy of a vertex is visited once over both strands (by the vertex in
//        one strand or by its rc in the other), so the number of visits is the true multiplicity.
        std::unordered_map<ConstVertexId, std::vector<VertexTraversal>> vertexTraversals();

//        Invariants (see tools/claude/2026-12-19_dll_upgrade/design.md):
//        1. Every node spells its contig segment, is on a live vertex (or, in a DBG, edge) and is indexed under it;
//           every index entry is such a node. Nodes have connectors on both sides.
//        2. Nodes run along the contig: segment ends are non-decreasing.
//        3. The rc contig's path mirrors the contig's path, node by node and connector by connector.
//        4. In a supregraph (no edge nodes): every node contains a sample segment of its vertex, or its vertex has none
//           and it is connected on both sides; every occurrence of a live vertex with sample segments as a proper infix
//           of the contig is a node.
//        5. A connected connector joins nodes on the two ends of an edge: the first ends at its vertex's end, the
//           second starts at its vertex's start, where the edge puts it.
        bool checkConsistency(std::ostream &os) override;

        std::function<std::string(const Vertex &)> getVertexTooltipper() const;
        std::function<std::string(const Edge &)> getEdgeTooltipper() const;
        std::function<std::string(const Edge &)> getEdgeColorer() const;
        std::function<std::string(const Vertex &)> getVertexColorer() const;
        VertexInfo getVertexInfo() const;
        EdgeInfo getEdgeInfo() const;
        Printer getPrinter() const;

        void print(std::ostream &out);
    };
}
