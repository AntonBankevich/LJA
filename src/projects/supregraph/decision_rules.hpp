#pragma once

#include <assembly_graph/data_structures/suffix_tracker.hpp>
#include "abstract_decision_rule.hpp"
#include "read_storage.hpp"

namespace spg {
//    class ChainRule : public DecisionRule {
//    private:
//        PathIndex *storage;
//        size_t k;
//
//        size_t getDiveSize(Edge &edge);
//    public:
//        ChainRule(const ChainRule &other) = delete;
//        ChainRule(PathIndex &storage, size_t k) : storage(&storage), k(k) {}
//
//        VertexResolutionPlan judgeNontrivial(Vertex &v) override;
//    };

    class AndreyRule: public DecisionRule {
    protected:
        ag::SuffixTracker * suffixes;
        UniqueVertexStorage const * unique_storage;
//        An edge of the core no read pairs may stay unpaired (detached: its far vertex is left hanging, see
//        VertexResolutionResult::hangingVertices) if that vertex is bad, i.e. has coverage below detach_coverage. 0: no
//        edge is ever detached.
        double detach_coverage;
        bool multiplicity_unique = false;
        ag::EdgeId getUniqueDisconnectedInc(const VertexResolutionPlan &plan);
        bool detachable(const ag::Vertex &far) const;
        bool isUnique(const ag::Vertex &v) const;
    public:
        AndreyRule(const AndreyRule &other) = delete;
        explicit AndreyRule(ag::SuffixTracker &suffixes, const spg::UniqueVertexStorage &unique_storage,
                            double detach_coverage = 0) :
                suffixes(&suffixes), unique_storage(&unique_storage), detach_coverage(detach_coverage) {}

        void loopHeuristic(VertexResolutionPlan &res) const;
//        If every connected in-edge of the plan starts at a unique vertex and exactly one in-edge is unconnected, and the
//        same holds for the out-edges, the two unconnected edges are paired. Unique: in UniqueVertexStorage or, with
//        useMultiplicityUnique, with a multiplicity record (MultiplicityTracker) of one copy and no conflict; then the
//        far vertices of the unconnected edges must not have a record of no copies.
        void uniqueHeuristic(VertexResolutionPlan &res);
//        Lets uniqueHeuristic believe the multiplicity estimates (see there); off by default.
        void useMultiplicityUnique(bool use) {multiplicity_unique = use;}
        void noChoiceHeuristic(VertexResolutionPlan &res);

        VertexResolutionPlan judgeNontrivial(ag::Vertex &v) override;
        bool judgeFlip(ag::GraphPath path) override;

        void check() override {
        }
    };

    class ObviousRule: public DecisionRule {
    private:
        ag::SuffixTracker * suffixes;
        size_t complex_support = 4;
        size_t simple_support = 2;
        size_t max_complex_length = 4000;
        size_t max_simple_length = 7000;
    public:
        ObviousRule(const AndreyRule &other) = delete;
        explicit ObviousRule(ag::SuffixTracker &suffixes) :
                suffixes(&suffixes) {}

        VertexResolutionPlan judgeNontrivial(ag::Vertex &v) override;
        bool judgeFlip(ag::GraphPath path) override;


        void check() override {
        }
    };
}