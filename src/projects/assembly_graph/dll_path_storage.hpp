#pragma once
#include "alignment_chain.hpp"
#include "dll_path.hpp"
#include "common/dir_utils.hpp"
#include "libcuckoo/cuckoohash_map.hh"
#include <memory>
#include <mutex>

namespace ag {
    class DLLAlignmentPath : public ds::DoublyLinkedList<AlignmentFragment>{
    public:
        DLLAlignmentPath() = default;
        DLLAlignmentPath(const std::vector<AlignmentChain<Contig, Edge>> &als);
        DLLAlignmentPath(Contig &contig, const GraphPath &path);
    };

//    Pure drawing backend for DLLAlignmentStorage: owns no graph-editing logic and never decides on
//    its own when to draw. DLLAlignmentStorage calls draw() directly from its own fire* handlers, once
//    per touched path, passing exactly the vertices where that path was touched during the operation
//    (a single multi-source neighbourhood per path, not one snapshot per touch point).
    class PathDrawer {
    private:
//        Keeps track of the files already written for one tracked path: its output directory and the
//        monotonic counter used to number the next snapshot. Printing itself stays in PathDrawer; this
//        struct only ever hands out where the next file should go.
        struct PathFigures {
            std::experimental::filesystem::path dir;
            size_t cnt = 0;

            explicit PathFigures(std::experimental::filesystem::path dir) : dir(std::move(dir)) {
                ensure_dir_existance(this->dir);
            }

            std::experimental::filesystem::path nextFile(const std::string &event_tag) {
                std::experimental::filesystem::path fname = dir / (itos(cnt, 4) + "_" + event_tag + ".dot");
                cnt++;
                return fname;
            }
        };

        AssemblyGraph *graph;
        Printer printer;
        std::experimental::filesystem::path dir;
        size_t radius;
        size_t max_size;
//        Longer contigs (a reference chromosome) are touched by almost every operation and are not drawn.
        size_t max_contig_length;
        std::unordered_map<std::string, PathFigures> paths;

        PathFigures &figuresFor(const std::string &contig_name) {
            auto it = paths.find(contig_name);
            if (it != paths.end())
                return it->second;
            return paths.emplace(contig_name, PathFigures(dir / contig_name)).first->second;
        }

    public:
        PathDrawer(AssemblyGraph &graph, Printer printer, std::experimental::filesystem::path dir,
                   size_t radius = 10000, size_t max_size = 100, size_t max_contig_length = 1000000) :
                graph(&graph), printer(std::move(printer)), dir(std::move(dir)), radius(radius), max_size(max_size),
                max_contig_length(max_contig_length) {
            recreate_dir(this->dir);
        }

//        Draws one neighbourhood of the graph, rooted simultaneously at every vertex in vertices
//        (multi-source component, all of them highlighted), into contig's own output directory, tagged
//        with event_tag. No-op if vertices is empty or contig is an RC-oriented duplicate (name
//        starting with "-") -- only the forward copy gets drawn -- or longer than max_contig_length. Also a
//        no-op inside a parallel region (e.g. MergeAllSPG's buckets): other threads edit the neighbourhood.
        void draw(Contig &contig, const std::vector<VertexId> &vertices, const std::string &event_tag);
    };

    class DLLAlignmentStorage : public ResolutionListener {
    public:
        typedef DLLAlignmentPath::iterator DLLPathPosition;
    private:
        typedef std::vector<DLLPathPosition> PositionRecord;
//        Graph operations may run in parallel on disjoint parts of the graph (e.g. isolating vertices), so the indices
//        are concurrent maps (records behind unique_ptrs keep their addresses), and every change to a contig's path is
//        made under that contig's lock: neighbouring fragments of one path may belong to edges handled by different
//        threads. contigs, alignments and path_locks only change in addContig, which is not concurrent.
        std::list<Contig> contigs;
        std::unordered_map<std::string, DLLAlignmentPath> alignments;
        std::unordered_map<const Contig *, std::unique_ptr<std::mutex>> path_locks;
        libcuckoo::cuckoohash_map<ConstVertexId, std::unique_ptr<PositionRecord>> vertex_map;
        libcuckoo::cuckoohash_map<ConstEdgeId, std::unique_ptr<PositionRecord>> edge_map;

        void addContig(Contig & contig, DLLAlignmentPath && p);
        std::mutex &pathLock(const Contig &contig) const {return *path_locks.at(&contig);}
//        The record of an indexed vertex/edge (VERIFYs that there is one).
        PositionRecord &getRecords(ConstVertexId vid) const;
        PositionRecord &getRecords(ConstEdgeId eid) const;

        DLLPathPosition insertBefore(Edge &edge, DLLPathPosition pos, AlignmentFragment fragment);
        DLLPathPosition insertAfter(Edge &edge, DLLPathPosition pos, AlignmentFragment fragment);
        DLLPathPosition insertBefore(Vertex &vertex, DLLPathPosition pos, AlignmentFragment fragment);
        DLLPathPosition insertAfter(Vertex &vertex, DLLPathPosition pos, AlignmentFragment fragment);
//        The cases of fireReplacePath: a path merged into a single vertex (mergePath, flip), and extendVertex.
        void mergeIntoDominant(const PathReplacement &replacement);
//        extendVertex replaces x by v = x + t (P = x -> w, Q = v -> w, t the tail of x -> w; fired also as its rc,
//        P = w -> x, Q = w -> v, v = t + x) or, for a self-rc x, by v = rc(t) + x + t (P = u -> x -> w,
//        Q = u -> v -> w). Unlike a merge, v has bases that were in no old vertex, spelled only by the edges of P.
//        Fragments on x move to v at x's position in v; fragments on the edges at x move to their replacements, which are
//        as long or longer by the new bases at the end (into v) or at the start (out of v). A contig gets the new bases
//        only where it ran through them: a fragment entering x that was linked to the next one is extended towards v's
//        end, a fragment leaving x that was linked from the previous one back towards v's start, each by as many new
//        bases as that neighbour covers (the contig may end or leave the graph inside them). Where the neighbour covers
//        them all, linked fragments stay linked.
        void extendFragments(const PathReplacement &replacement);

//        When the edge of the fragment at pos is deleted, its uncut start (finish) vertex stays in the path as an inner
//        fragment, unless the neighbouring fragment already covers it.
        void keepStart(DLLPathPosition pos);
        void keepFinish(DLLPathPosition pos);

        bool hasRecords(const Vertex &vertex) const {return vertex_map.contains(vertex.getId());}
        bool hasRecords(const Edge &edge) const {return edge_map.contains(edge.getId());}

        std::ostream *log_stream = nullptr;
        bool log_all_changes = false;
//        Serializes writes to log_stream from threads changing different contigs' paths.
        std::unique_ptr<std::mutex> log_lock = std::make_unique<std::mutex>();
        std::unique_ptr<PathDrawer> drawer;
//        Records that fragment's contig was touched at fragment's vertex/edge endpoints. touched is a
//        local variable owned by whichever fire* call is running -- never a member -- since fire*
//        handlers can run concurrently on disjoint parts of the graph; each call collects into its own
//        map and consumes it (logPath/draw, once per contig) at the very end, after the operation has
//        reached its final, consistent state.
        static void recordTouch(std::unordered_map<Contig *, std::unordered_set<VertexId>> &touched,
                                 const AlignmentFragment &fragment);
//        Prints contig's current full path to the log stream tagged with source (which fire* call
//        triggered it), if logging is on.
        void logPath(Contig &contig, const std::string &source);
//        Prints, if logging is on, only the part of contig's path around a change: its fragments on the touched vertices
//        and on their incident edges, each with its neighbours in the path, in contig order. Whole paths are too long
//        to print on every change for long contigs (a reference chromosome).
//        owned, if given, are the vertices the calling operation owns (with their rcs): only touched vertices among
//        them are looked at. An operation running in parallel (a merge of one bucket) passes its paths' vertices, since
//        other threads edit the edge lists and records of the rest, e.g. of the far ends of edges around its ends.
        void logChange(Contig &contig, const std::unordered_set<VertexId> &touched, const std::string &source,
                       const std::unordered_set<VertexId> *owned = nullptr);
//        The printing part of logChange, for positions of contig's path collected by the caller, which holds the
//        contig's path lock. fireDeleteEdge collects the neighbours of the deleted fragments itself: it runs in parallel
//        merges and has no owned vertices, while the ends of the deleted edge may be outer junctions whose other edges
//        and records other threads change.
        void logPositions(Contig &contig, DLLAlignmentPath &path, std::vector<DLLPathPosition> positions,
                          const std::string &source);
//        The vertices of the paths and their rcs, for logChange's owned.
        static std::unordered_set<VertexId> OwnedVertices(std::initializer_list<const RAGraphPath *> paths);

    public:
        DLLAlignmentStorage(ResolutionFire &fire) : ResolutionListener(fire, "DLLAlignmentStorage"){}

//        Debug aid: while logging is on, path changes that look wrong (consecutive edge fragments through a common
//        vertex that are not linked) are printed with the changed part of the path. With all_changes, the current path
//        of every tracked contig is printed first (the baseline to diff against) and every path change after it, which
//        on long contigs is tens of GB. No-op (detach()'d storages never receive fire* calls) unless attached.
        void startLogging(std::ostream &out, bool all_changes = false) {
            log_stream = &out;
            log_all_changes = all_changes;
            if (all_changes)
                for (Contig &contig : contigs)
                    logPath(contig, "initial");
        }
        void stopLogging() {log_stream = nullptr;}

//        Debug aid: creates the PathDrawer that backs draw() calls from the fire* handlers below.
        void startDrawing(std::experimental::filesystem::path dir, Printer printer = Printer(),
                           size_t radius = 10000, size_t max_size = 100, size_t max_contig_length = 1000000) {
            drawer = std::make_unique<PathDrawer>(getFire<AssemblyGraph>(), std::move(printer), std::move(dir), radius,
                                                  max_size, max_contig_length);
        }
        void stopDrawing() {drawer.reset();}

        //TODO: change interface to avoid direct usage of dbg related AlignmentChain objects
        DLLAlignmentPath &addContig(Contig new_contig, std::vector<AlignmentChain<Contig, Edge>> &als);
        DLLAlignmentPath &getPath(const std::string &contig_name) {return alignments.at(contig_name);}
//        Names of the tracked contigs without their rc copies ("-name"), sorted.
        std::vector<std::string> forwardContigNames() const;
//        The vertices contig's current path runs through, in path order without repeats: the vertex of every inner
//        fragment and both ends of every edge segment. Not for parallel regions: other threads may change the path.
        std::vector<VertexId> pathVertices(const std::string &contig_name);
//        Writes every contig (forward copy, with its sequence) and the current paths of both its strands, fragment by
//        fragment: contig segment, vertex or edge id, cuts. load restores them into an empty storage attached to the
//        graph loaded with the same vertex and edge ids. Logging and drawing are not saved: start them again.
        void save(const std::experimental::filesystem::path &file);
        void load(const std::experimental::filesystem::path &file);
        void fireDeleteVertex(Vertex &v) override;
        void fireDeleteEdge(Edge &e) override;
        void fireEdgeToSupreVertex(Vertex &v, Edge &e) override;
//        Dispatched by the shape of the new path: a single vertex (mergePath, flip) or one edge (extendVertex).
        void fireReplacePath(const PathReplacement &replacement) override;
//        Fragments on the old vertex and on the edges entering and leaving it move to their replacements. A contig may run
//        through the cut letters (unlike reads, contigs are not bound by the cut's contract): its fragment loses that part,
//        or goes if nothing else is left of it.
        void fireCutVertex(const VertexCut &cut) override;
        void fireMergeLoop(const ag::GraphPath &path, Vertex &new_vertex) {VERIFY(false);}
        void fireMergePathToEdge(const RAGraphPath &path, Edge &new_edge) override;
        void fireMergeTipsToEdge(Edge &new_edge, Edge &left, Edge &right,
                                 const AlignmentForm &left_al, const AlignmentForm &right_al) override;
        void fireSplitEdge(Edge &edge, const RAGraphPath &split) override;
        void fireResetEdgeCodes(logging::Logger &logger, size_t threads, AssemblyGraph &graph,
                                const EdgeCodeFunction &new_code) override {}
        void fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) override;

//        Names (contig ids, still RC-oriented e.g. "-name") of all contigs with a fragment
//        anchored at vertex as an inner fragment, deduplicated. Empty if vertex is untracked.
        std::vector<std::string> passingContigs(const Vertex &vertex) const;
        std::vector<std::string> passingForwardContigs(const Vertex &vertex) const;

//        One pass of a contig strand ("name" or "-name") through a vertex. covered is how much of the vertex the path
//        spells there; at_end is set if the pass includes the first or last fragment of the path.
        struct VertexTraversal {
            const Contig *contig;
            size_t covered;
            bool at_end;
        };
//        All traversals of all vertices by all contig strands. Every fragment gives pieces of vertices in vertex
//        coordinates: an inner fragment one of its vertex; an edge segment u -> v the part of u (the prefix of the
//        edge's full sequence) and then the part of v (the suffix) that it spells. Going along a path, the pieces of a
//        vertex form one traversal while they reach further into the vertex (or overlap the previous piece at the same
//        contig position); any other piece starts a new traversal (e.g. a loop through the vertex). Graph and
//        reference may differ, so a traversal may consist of
//        pieces with gaps between them and need not cover the vertex. Each genome copy of a vertex is traversed once
//        over both strands (by the vertex in one strand or by its rc in the other), so the number of traversals is the
//        true multiplicity.
//        Whether some contig path covers part of the vertex: an inner fragment on it, or a fragment of an incoming
//        (outgoing) edge that reaches into the vertex, i.e. into the suffix (prefix) of the edge's full sequence.
        bool isOnPath(const Vertex &vertex) const;
//        Not const only because paths can not be iterated through a const reference.
        std::unordered_map<ConstVertexId, std::vector<VertexTraversal>> vertexTraversals();

//        Invariants (the path may be fragmented where edges were deleted):
//        1. Every fragment spells its contig segment, is on a live edge/vertex and is indexed under it; every live
//           index entry is such a fragment.
//        2. Fragments run along the contig: segment ends are non-decreasing.
//        3. The rc contig's path mirrors the contig's path fragment by fragment.
//        4. Every occurrence of a live vertex that is a proper infix of the contig is in the path: an inner fragment
//           on it, or an edge segment starting/ending at it without a cut on that side. Since graphs are
//           non-redundant, this holds for any correct path given; operations must not lose such vertices. Only
//           vertices with sample segments are checked: a segment-less vertex need not be unique by its label (e.g. the
//           copies of core that resolveVertex makes for 1-to-1 pairs).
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
