#pragma once

#include "long_vertex_multiplicity.hpp"
#include <experimental/filesystem>
#include <unordered_map>
#include <unordered_set>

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
//        Coverage evidence as the flow saw it: the vertex's influence area (bp, InfluenceArea) and the coverage cost of
//        multiplicities 0, 1, ... (nats).
        double area = 0;
        std::vector<double> coverage_costs;
//        Genome copies the solution starts at the vertex / ends after it at the break cost (not at a dead end).
        size_t break_starts = 0;
        size_t break_ends = 0;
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
//        Short vertices (both strands) with multiplicity 1 that can be trusted to be unique. A vertex is unique if both
//        adding a copy and removing it (multiplicity 0) cost at least delta, or if it lies on no cycle of the graph of short vertices not yet unique (split at
//        long vertices and at unique ones). New unique vertices break further cycles, so this repeats until nothing
//        changes.
        std::vector<const Vertex *> uniqueVertices(double delta) const;
//        Short vertices (both strands) whose multiplicity, whatever it is, can be trusted: by the same rule as
//        uniqueVertices (both change costs at least delta, or on no cycle once split at long and unique vertices).
        std::unordered_set<const Vertex *> trustedVertices(double delta) const;

//        One tab-separated line per short vertex (both strands); with reference columns if one is given.
        void printReport(const std::experimental::filesystem::path &path,
                         const LongVertexMultiplicities::ReferenceCounter &reference = {}) const;
//        For a range of thresholds tau, logs how the marks of canonical short vertices with coverage agree with the
//        reference: correct-marked vertices the reference does not traverse, incorrect-marked ones it does traverse,
//        and how many stay unknown.
        void compareWithReference(logging::Logger &logger,
                                  const LongVertexMultiplicities::ReferenceCounter &reference) const;

//        For Printer: short vertices are filled by their mark at tau (green correct, pink incorrect, grey unknown) and
//        labelled "m=<multiplicity> (+<add cost>/-<remove cost>)", with "ref <traversals>" (with those touching a
//        reference end) if a reference is given.
        VertexInfo vertexInfo(double tau, const LongVertexMultiplicities::ReferenceCounter &reference = {}) const;
//        Only the fill colours of vertexInfo.
        VertexInfo markColorer(double tau) const;
//        Places of interest for dot_viewer (see DotPlaces), largest first, each of at most max_place_size vertices:
//        - C<i>: the unresolved regions, i.e. the weakly connected components of at least two short vertices (through
//          edges between short vertices; one of each rc pair) with their long neighbours; a larger one is cut into
//          connected pieces C<i>.<j> covering it;
//        - P<i>, only with a reference: clusters of short vertices whose mark at tau disagrees with it (correct but not
//          traversed, incorrect but traversed), within 3 steps of each other, with up to 2 steps of context.
        DotPlaces places(const AssemblyGraph &graph, double tau,
                         const LongVertexMultiplicities::ReferenceCounter &reference = {},
                         size_t max_place_size = 50) const;

    private:
        std::unordered_map<const Vertex *, ShortVertexEstimate> estimates;
        size_t min_long = 0;
    };
}
