#include "gtest/gtest.h"
#include "random_graph_utils.hpp"
#include "graph_test_utils.hpp"
#include "supregraph/abstract_decision_rule.hpp"
#include "supregraph/supregraph.hpp"

using namespace ag_test;

namespace {
//    Uses only the default judgeCuts.
    class CutOnlyRule : public spg::DecisionRule {
    public:
        ag::VertexResolutionPlan judgeNontrivial(ag::Vertex &v) override {return {v};}
        bool judgeFlip(ag::GraphPath path) override {return false;}
    };
}

// A 2-in / 2-out junction (core ACGTA, k = 5) is resolved by a plan that pairs only CACGT -> ACGTA -> CGTAC (read r1).
// The other entrance GACGT and exit CGTAG are in no pair: after the resolution, GACGT extended to the end of the core
// (GACGTA) hangs at its end and CGTAG extended to the start of the core (ACGTAG) at its start. Reads r3 = GACGT and
// r4 = CGTAG cover each but the core letter, so the default judge cuts one letter off each and the reads keep their
// sequences, now spelled by the cut vertices.
TEST(HangingCut, UnpairedEntranceAndExitAreCut) {
    SeqDBG g({"CACGTAC", "GACGTAG"}, 5);
    ag::GraphPath p1 = g.align("CACGTAC");
//    A k-mer read is no alignment for the aligner: its path is the k-mer vertex itself.
    ag::GraphPath p3(g.align("GACGTA").getStart());
    ag::GraphPath p4(g.align("ACGTAG").getFinish());
    ASSERT_EQ(p3.Seq().str(), "GACGT");
    ASSERT_EQ(p4.Seq().str(), "CGTAG");
    ASSERT_EQ(EdgeCount(p1), 2u);
    ag::Vertex &core = p1.frontEdge().getFinish();
    ASSERT_EQ(core.inDeg(), 2u);
    ASSERT_EQ(core.outDeg(), 2u);
    std::vector<ag::AlignedRead> reads;
    reads.emplace_back("r1", p1);
    reads.emplace_back("r3", p3);
    reads.emplace_back("r4", p4);
    ag::AlignedReadStorage storage(g.dbg, std::move(reads));
    ASSERT_TRUE(storage.checkConsistency());
    std::map<std::string, std::string> before = ReadSeqSnapshot(storage);

    ag::VertexResolutionPlan plan(core);
    plan.add(storage[0].getPath().frontEdge(), storage[0].getPath().backEdge());
    g.dbg.disableHashing();
    ag::VertexResolutionResult result = g.dbg.resolveVertex(core, plan);
    const std::vector<spg::HangingCutTask> tasks = spg::CollectHangingCuts(result.hangingVertices());
    ASSERT_EQ(tasks.size(), 2u);

    CutOnlyRule rule;
    std::vector<std::string> cut_seqs;
    for (const spg::HangingCutTask &task : tasks) {
        ag::Vertex &v = *task.vertex;
        const std::pair<size_t, size_t> cuts = rule.judgeCuts(storage, v, task.start, task.end);
        EXPECT_EQ(cuts.first + cuts.second, 1u) << "hanging vertex " << v.getSeq().str();
        ag::Vertex &cut = g.dbg.cutHangingVertex(v, cuts.first, cuts.second);
        EXPECT_EQ(cut.size(), 5u);
        cut_seqs.push_back(cut.getCanonical().getSeq().str());
    }
    g.dbg.removeMarked();

    for (ag::Vertex &v : g.dbg.vertices())
        v.checkConsistency();
    std::string err;
    EXPECT_TRUE(ReadSeqsUnchanged(before, storage, err)) << err;
    EXPECT_TRUE(storage.checkConsistency());
//    The cut vertices are the 5-mers the reads cover (up to rc).
    for (const std::string &s : cut_seqs) {
        const std::string rc = Sequence(s).rc().str();
        EXPECT_TRUE(s == "GACGT" || rc == "GACGT" || s == "CGTAG" || rc == "CGTAG") << s;
    }
}

// The cut's contract: no read may lie in the cut letters. As above, but the read on the unpaired entrance is GACGTA, the
// whole hanging vertex: the default judge does not cut it, and forcing a cut of one letter is caught when the read's
// path is moved (its cut can not cover the cut letter).
TEST(HangingCutDeathTest, ReadInCutLettersIsRejected) {
    SeqDBG g({"CACGTAC", "GACGTAG"}, 5);
    ag::GraphPath p1 = g.align("CACGTAC");
    ag::GraphPath p3 = g.align("GACGTA");
    ag::Vertex &core = p1.frontEdge().getFinish();
    std::vector<ag::AlignedRead> reads;
    reads.emplace_back("r1", p1);
    reads.emplace_back("r3", p3);
    ag::AlignedReadStorage storage(g.dbg, std::move(reads));
    ag::VertexResolutionPlan plan(core);
    plan.add(storage[0].getPath().frontEdge(), storage[0].getPath().backEdge());
    g.dbg.disableHashing();
    ag::VertexResolutionResult result = g.dbg.resolveVertex(core, plan);
    ag::Vertex *entrance = nullptr;
    for (const auto &it : result.hangingVertices())
        if (it.second)
            entrance = &*it.first;
    ASSERT_NE(entrance, nullptr);
    ASSERT_EQ(entrance->getSeq().str(), "GACGTA");
    CutOnlyRule rule;
    EXPECT_EQ(rule.judgeCuts(storage, *entrance, false, true), std::make_pair(size_t(0), size_t(0)));
    EXPECT_DEATH(g.dbg.cutHangingVertex(*entrance, 0, 1), "cut_(left|right) >= d");
}
