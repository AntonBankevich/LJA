#include "gtest/gtest.h"
#include "random_graph_utils.hpp"
#include "assembly_graph/multiplicity_tracker.hpp"
#include "supregraph/supregraph.hpp"

// ag::MultiplicityTracker: records carried through merges (agreeing -> inherited, differing -> conflict listing the
// parts), cleared by vertex resolution, rc-consistent throughout.

using namespace ag_test;

namespace {
    constexpr size_t K = 5;

    void SetRecord(ag::Vertex &v, size_t m) {
        auto rec = std::make_shared<ag::MultiplicityRecord>();
        rec->multiplicity = m;
        rec->expected = double(m);
        rec->is_long = true;
        v.multiplicity = rec;
        v.rc().multiplicity = rec;
    }

    spg::Supregraph RandomSupregraph(uint32_t seed) {
        RandomDBG rdbg(RandomGenome(300, seed), K);
        ag::MergeAllToEdges(QuietLogger(), 1, rdbg.dbg);
        rdbg.dbg.disableHashing();
        spg::Supregraph spg = spg::Supregraph::FromDBG(QuietLogger(), 1, std::move(rdbg.dbg));
        ResolveMatching(spg, K); // leaves unbranching paths for MergeAllSPG to merge
        return spg;
    }

    size_t VertexCount(ag::AssemblyGraph &graph) {
        size_t res = 0;
        for ([[maybe_unused]] ag::Vertex &v : graph.vertices())
            res++;
        return res;
    }
}

TEST(MultiplicityTracker, AgreeingRecordsAreInherited) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        spg::Supregraph spg = RandomSupregraph(seed);
        for (ag::Vertex &v : spg.verticesUnique())
            SetRecord(v, 1);
        const size_t before = VertexCount(spg);
        spg::MergeAllSPG(QuietLogger(), 1, spg);
        EXPECT_LT(VertexCount(spg), before) << "seed=" << seed << ": nothing was merged";
        ASSERT_TRUE(spg.getMultiplicities().checkConsistency(std::cerr)) << "seed=" << seed;
        EXPECT_EQ(spg.getMultiplicities().conflictCount(), 0u) << "seed=" << seed;
        for (ag::Vertex &v : spg.vertices()) {
            const ag::MultiplicityRecord *rec = ag::GetMultiplicity(v);
            ASSERT_NE(rec, nullptr) << "seed=" << seed << " vertex " << v.getInnerId();
            EXPECT_FALSE(rec->conflicted());
            EXPECT_EQ(rec->multiplicity, 1u);
            EXPECT_DOUBLE_EQ(rec->expected, 1.0);
        }
    }
}

TEST(MultiplicityTracker, DifferingRecordsConflict) {
    size_t conflicts = 0;
    for (uint32_t seed = 1; seed <= 5; seed++) {
        spg::Supregraph spg = RandomSupregraph(seed);
        for (ag::Vertex &v : spg.verticesUnique())
            SetRecord(v, size_t(std::abs(v.getInnerId())) % 2 + 1);
        spg::MergeAllSPG(QuietLogger(), 1, spg);
        ASSERT_TRUE(spg.getMultiplicities().checkConsistency(std::cerr)) << "seed=" << seed;
        size_t conflicted = 0;
        for (ag::Vertex &v : spg.verticesUnique()) {
            const ag::MultiplicityRecord *rec = ag::GetMultiplicity(v);
            ASSERT_NE(rec, nullptr);
            if (!rec->conflicted())
                continue;
            conflicted++;
            std::set<size_t> ms;
            for (const ag::MultiplicityPart &part : rec->conflict)
                ms.insert(part.multiplicity);
            EXPECT_EQ(ms, (std::set<size_t>{1, 2})) << "seed=" << seed;
            EXPECT_NE(ag::MultiplicityLabel(v).find("CONFLICT"), std::string::npos);
        }
        EXPECT_LE(conflicted, spg.getMultiplicities().conflictCount()) << "seed=" << seed;
        conflicts += conflicted;
    }
    EXPECT_GT(conflicts, 0u);
}

TEST(MultiplicityTracker, ResolutionClearsRecords) {
    SeqDBG g({"CACGTAC", "GACGTAG"}, 5); // shared 5-mer ACGTA is the only junction
    ag::GraphPath p1 = g.align("CACGTAC");
    ag::GraphPath p2 = g.align("GACGTAG");
    ag::Vertex &core = p1.frontEdge().getFinish();
    ASSERT_EQ(&core, &p2.frontEdge().getFinish());
    for (ag::Vertex &v : g.dbg.verticesUnique())
        SetRecord(v, 2);
    ag::VertexResolutionPlan plan(core);
    plan.add(p1.frontEdge(), p1.backEdge());
    plan.add(p2.frontEdge(), p2.backEdge());
    g.dbg.disableHashing();
    ag::VertexResolutionResult res = g.dbg.resolveVertex(core, plan);
    size_t new_vertices = 0;
    for (ag::Vertex &v : res.newVertices()) {
        EXPECT_EQ(ag::GetMultiplicity(v), nullptr);
        EXPECT_EQ(ag::GetMultiplicity(v.rc()), nullptr);
        new_vertices++;
    }
    EXPECT_EQ(new_vertices, 2u);
    g.dbg.removeMarked();
    EXPECT_TRUE(g.dbg.getMultiplicities().checkConsistency(std::cerr));
}
