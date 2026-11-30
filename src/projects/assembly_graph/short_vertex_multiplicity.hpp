#pragma once

#include "long_vertex_multiplicity.hpp"
#include <experimental/filesystem>
#include <unordered_map>

namespace ag {

    struct ShortVertexEstimate {
        size_t multiplicity = 0;
//        Minimal increase of total cost (nats) of a solution where the vertex has one copy more, and where it has no
//        copies (from 1 or 2 copies; infinite otherwise), everything else free to adjust. Infinite also above the cap.
        double add_cost = 0;
        double remove_cost = 0;
        bool has_coverage = false;
//        Short vertices in its component.
        size_t component_size = 0;
    };

    enum class ShortVertexMark { correct, incorrect, unknown };

//    Multiplicities of short vertices, given the multiplicities of long ones (LongVertexMultiplicities).
//
//    Each component of short vertices (weakly connected, also through the halves of long vertices: all short
//    out-neighbours of a long vertex are in one component, and so are its short in-neighbours) is solved as a
//    min-cost circulation without contraction: every short vertex is an arc carrying its multiplicity, which may be 0
//    (an erroneous vertex) or more, priced by its coverage weighted by the span of its measurements (see
//    MultiplicityParams::short_observation_length). The out-half of
//    an adjacent long vertex injects exactly its multiplicity, the in-half takes it (at most that much when the half
//    also has long neighbours outside the component). The genome may end (start) at any short vertex: at the end cost
//    of its length if it is a dead end of the graph, at the break cost elsewhere.
//    Components that are not their own reverse complement are solved once and mirrored.
    class ShortVertexMultiplicities {
    public:
//        Add/remove costs above this are reported as infinite: only their comparison with small thresholds matters.
        static constexpr double COST_CAP = 30;

        static ShortVertexMultiplicities Estimate(logging::Logger &logger, size_t threads, const AssemblyGraph &graph,
                                                  const LongVertexMultiplicities &longs,
                                                  const MultiplicityParams &params);

        const ShortVertexEstimate *get(const Vertex &vertex) const;
//        correct: multiplicity >= 3, or 1-2 and removing all copies costs more than tau; incorrect: multiplicity 0 and
//        adding a copy costs more than tau; unknown otherwise.
        static ShortVertexMark Mark(const ShortVertexEstimate &estimate, double tau);

//        One tab-separated line per short vertex (both strands); with reference columns if one is given.
        void printReport(const std::experimental::filesystem::path &path,
                         const LongVertexMultiplicities::ReferenceCounter &reference = {}) const;
//        For a range of thresholds tau, logs how the marks of canonical short vertices with coverage agree with the
//        reference: correct-marked vertices the reference does not traverse, incorrect-marked ones it does traverse,
//        and how many stay unknown.
        void compareWithReference(logging::Logger &logger,
                                  const LongVertexMultiplicities::ReferenceCounter &reference) const;

    private:
        std::unordered_map<const Vertex *, ShortVertexEstimate> estimates;
    };
}
