#pragma once

#include "abstract_decision_rule.hpp"
#include "supregraph.hpp"
#include <assembly_graph/data_structures/read_alignment_storage.hpp>
#include <common/logging.hpp>
#include <vector>

namespace spg {

//    Parallel version of Multiplexer. Works in batches, alternating two kinds of rounds until neither has work:
//    - multiplexing: all core candidates that are forks of size at most max_core_length are judged in parallel, and
//      those the rule resolves are resolved in two parallel steps: first their neighbours are extended (every edge into
//      a core becomes a suffix edge), then the cores are resolved by resolveCoreVertex. Rejected cores are dropped; they
//      come back only if merging produces them again. The new vertices and their neighbours become merge candidates.
//    - merging: the unbranching paths through the merge candidates are merged (MergeUnbranchingPaths); the merged
//      vertices and the junctions among the candidates become core candidates.
//    Unlike Multiplexer, cores are not taken in order of size; the order is left to the thresholds. Candidates are
//    collected in parallel and sorted before use. Each parallel step splits its operations into buckets of operations
//    touching disjoint vertices (up to rc) and runs the buckets one after another. Vertex ids are reserved for a whole
//    step, the maximum each operation may need, and the operations are numbered before the parallel section, so the
//    result depends only on the input.
//    The rule's judge must be safe to call in parallel for different vertices and must not change the graph.
//    The graph's listeners must tolerate parallel graph operations on disjoint vertices (and the closed neighbourhoods
//    the buckets reserve).
    class ParallelMultiplexer {
    public:
//        A pair of a resolution plan, by the first nucleotides of the codes of its edges on the core's side: of the
//        incoming edge's rc (an outgoing edge of core.rc()) and of the outgoing edge, as Vertex::getOutgoing finds them.
//        A core has in- and out-degree above 1, so these identify its edges, and extending its neighbours keeps them
//        (the extended edges only grow on the far side).
        struct PlanPair {
            unsigned char in;
            unsigned char out;
            size_t support;
        };
//        A core the rule resolves, with its plan. Ordered by core (for ParallelRecordCollector::collectUnique).
        struct CoreTask {
            ag::VertexId core;
            std::vector<PlanPair> pairs;
            bool operator<(const CoreTask &other) const {return core < other.core;}
            bool operator==(const CoreTask &other) const {return core == other.core;}
        };
//        One vertex to extend: x replaced by itself extended to the end of the core x enters (forward) and/or to the
//        start of the core x leaves (backward, the extension of x.rc()). Both are done in one operation, since both
//        replace x. Ordered by vertex.
        struct ExtensionTask {
            ag::VertexId vertex;
            bool forward;
            bool backward;
            bool operator<(const ExtensionTask &other) const {return vertex < other.vertex;}
            bool operator==(const ExtensionTask &other) const {return vertex == other.vertex;}
        };

        ParallelMultiplexer(Supregraph &graph, ag::AlignedReadStorage &reads, DecisionRule &rule, size_t max_core_length);
        ParallelMultiplexer(ParallelMultiplexer &&) = delete;
        ParallelMultiplexer(ParallelMultiplexer &) = delete;

//        Forgets all candidates; the next fullMultiplex starts from the whole graph: non-junction vertices are merge
//        candidates, junctions core candidates. Needed after the graph was changed outside (e.g. by removeMarked).
        void reset();

//        Single-threaded additions of candidates.
        void pushToMerge(ag::Vertex &vertex);
        void pushToMultiplex(ag::Vertex &vertex);

        void setMaxCoreLength(size_t new_max_core_length) {max_core_length = new_max_core_length;}
        size_t getMaxCoreLength() const {return max_core_length;}
        bool hasPendingMerge() const {return !merge_candidates.empty();}
        bool finished() const {return !from_graph && core_candidates.empty() && waiting_cores.empty() &&
                                      merge_candidates.empty();}

//        Runs rounds until there is nothing to merge and no core of size at most max_core_length, then removes the
//        marked vertices. Cores are not taken in order of size: every round takes all candidates under the threshold.
//        Larger cores wait for a later call with a larger threshold.
        void fullMultiplex(logging::Logger &logger, size_t threads);

    private:
        Supregraph &graph;
//        TODO: remove reads parameter
        ag::AlignedReadStorage &reads;
        DecisionRule &rule;
        size_t max_core_length;
//        Whether the candidates are still to be taken from the whole graph (see reset).
        bool from_graph = true;
//        Canonical vertices, possibly repeated, marked or no longer forks: filtered when taken.
        std::vector<ag::VertexId> core_candidates;
//        Forks above the threshold of the current fullMultiplex: their size does not change, so they are only looked at
//        again by the next fullMultiplex.
        std::vector<ag::VertexId> waiting_cores;
        std::vector<ag::VertexId> merge_candidates;

        void fillFromGraph(logging::Logger &logger, size_t threads);
//        Splits the core candidates into ready forks (returned, in increasing id order) and waiting ones.
        std::vector<ag::VertexId> takeReadyCores(size_t threads);
        std::vector<CoreTask> judge(logging::Logger &logger, size_t threads, const std::vector<ag::VertexId> &cores);
        void extendNeighbours(logging::Logger &logger, size_t threads, const std::vector<CoreTask> &tasks);
//        Returns the vertices to merge, canonical, in increasing id order.
        std::vector<ag::VertexId> resolveCores(logging::Logger &logger, size_t threads, const std::vector<CoreTask> &tasks);
//        Cuts the vertices the resolutions of a round left hanging (both sides of a vertex at once, see
//        CollectHangingCuts) as the rule judges, in parallel over independent buckets. Returns the cut vertices.
        std::vector<ag::VertexId> cutHanging(logging::Logger &logger, size_t threads,
                                             const std::vector<std::pair<ag::VertexId, bool>> &hanging);
//        Returns the number of resolved cores.
        size_t multiplexRound(logging::Logger &logger, size_t threads, const std::vector<ag::VertexId> &cores);
        void mergeRound(logging::Logger &logger, size_t threads);
    };

//    The extensions the resolution of the cores needs (every edge into a core, on both strands, that is not a suffix
//    edge), one task per extended vertex, in increasing order of canonical vertex id. Exposed for tests.
    std::vector<ParallelMultiplexer::ExtensionTask>
    CollectExtensions(logging::Logger &logger, size_t threads, const std::vector<ParallelMultiplexer::CoreTask> &tasks);
}
