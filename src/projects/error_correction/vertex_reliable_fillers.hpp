#pragma once

#include "assembly_graph/assembly_graph.hpp"
#include "assembly_graph/short_vertex_multiplicity.hpp"

namespace ag {
//    Coverage-threshold analogue of dbg's CoverageReliableFiller (see reliable_fillers.hpp), but for
//    the vertex-level VertexReliability marker consumed by AbstractReliableVertexSplittingCorrectionAlgorithm
//    (see reliable_vertex_correction.hpp). Coverage below threshold only means "not enough evidence
//    yet" (VertexReliability::unknown), not "known bad" (VertexReliability::unreliable), so this
//    filler only ever produces the reliable mark, same as the edge filler it mirrors.
    class VertexCoverageReliableFiller {
    private:
        double threshold;

    public:
        explicit VertexCoverageReliableFiller(double threshold) : threshold(threshold) {}
//        A suffix of a reliable vertex (the finish of a suffix edge from it) is made reliable too. Returns how many
//        vertices it marked.
        size_t normalizeReliability(AssemblyGraph &graph) const;

//        Marks vertices with coverage >= threshold as reliable; leaves everything else untouched.
        size_t fill(AssemblyGraph &graph) const;

//        Resets every vertex to VertexReliability::unknown first, then fills -- use this between
//        passes of an iterative pipeline where coverage estimates keep changing.
        size_t refill(AssemblyGraph &graph) const;
        size_t loggedRefill(logging::Logger &logger, AssemblyGraph &graph) const;
    };

//    Reliability from the min-cost-flow multiplicities. Every vertex first gets the coverage filler's mark. Then a short
//    vertex whose multiplicity is trusted (ShortVertexMultiplicities::trustedVertices with delta: on no cycle once the
//    graph is split at long and unique vertices, or both change costs at least delta) becomes reliable with at least
//    one copy and unreliable with none, and every long vertex with copies is reliable. Finally a suffix of a reliable
//    vertex is made reliable, as the coverage filler does. The estimates must belong to the graph's current state.
//    With believe_all every estimate is believed, trusted or not (cycles included): a short vertex is reliable with at
//    least one copy and unreliable with none, and a long vertex without copies is unreliable too.
    class MultiplicityReliableFiller {
    private:
        const VertexCoverageReliableFiller &coverage_filler;
        const LongVertexMultiplicities &longs;
        const ShortVertexMultiplicities &shorts;
        double delta;
        bool believe_all;
    public:
        MultiplicityReliableFiller(const VertexCoverageReliableFiller &coverage_filler,
                                   const LongVertexMultiplicities &longs, const ShortVertexMultiplicities &shorts,
                                   double delta, bool believe_all = false) :
                coverage_filler(coverage_filler), longs(longs), shorts(shorts), delta(delta),
                believe_all(believe_all) {}
        size_t loggedRefill(logging::Logger &logger, AssemblyGraph &graph) const;
    };
}
