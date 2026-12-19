// IndependentPathBuckets: every unbranching path in exactly one bucket, no two paths of a bucket sharing a vertex up to
// rc, and the same split whatever the number of threads.

#include "gtest/gtest.h"
#include "random_graph_utils.hpp"
#include "assembly_graph/ag_algorithms.hpp"
#include "supregraph/supregraph.hpp"
#include <set>
#include <sstream>

using namespace ag_test;

TEST(PathBuckets, BucketsAreIndependentAndThreadIndependent) {
    size_t multi_bucket_graphs = 0;
    for (uint32_t seed = 1; seed <= 10; seed++) {
        RandomDBG rdbg(RandomGenome(500, seed), 5);
        rdbg.dbg.disableHashing();
        spg::Supregraph spg = spg::Supregraph::FromDBG(QuietLogger(), 1, std::move(rdbg.dbg));
        std::vector<ag::GraphPath> paths = ag::AllUnbranchingPaths(QuietLogger(), 1, spg);
        ASSERT_FALSE(paths.empty()) << "seed=" << seed;
        std::vector<std::vector<size_t>> buckets = ag::IndependentPathBuckets(QuietLogger(), 1, paths);
        EXPECT_EQ(ag::IndependentPathBuckets(QuietLogger(), 8, paths), buckets) << "seed=" << seed;
        std::vector<size_t> seen(paths.size(), 0);
        for (const std::vector<size_t> &bucket : buckets) {
            EXPECT_FALSE(bucket.empty()) << "seed=" << seed;
            std::set<ag::ConstVertexId> used;
            for (size_t i : bucket) {
                seen[i]++;
                std::set<ag::ConstVertexId> own;
                for (const ag::Vertex &v : paths[i].vertices())
                    own.insert(v.isCanonical() ? v.getId() : v.rc().getId());
                for (ag::ConstVertexId vid : own)
                    EXPECT_TRUE(used.insert(vid).second) << "seed=" << seed << " path " << i;
            }
        }
        for (size_t i = 0; i < paths.size(); i++)
            EXPECT_EQ(seen[i], 1u) << "seed=" << seed << " path " << i;
        multi_bucket_graphs += buckets.size() > 1;
    }
    EXPECT_GT(multi_bucket_graphs, 0u);
}

// A hairpin J X S X' J' (X' the rc of X, S a self-rc k-mer) read from an anchor inside X: the forward walk turns at S
// and stops at the anchor's rc, so the mirror of the backward walk must be appended. Missing it once made the merge
// remove the rc of a vertex still in use (VERIFY(edge.corporeal) crash on HG002 ONT at k=31).
TEST(PathBuckets, UnbranchingPathThroughHairpin) {
//    Odd k: the hairpin turns at a self-rc (k+1)-mer, which FromDBG makes a self-rc supre-vertex. X has no repeated
//    k-mer up to rc, so the only branching is at J.
    const size_t k = 7;
    std::string x;
    for (uint32_t seed = 1; x.empty(); seed++) {
        std::string cand = RandomGenome(30, seed);
        std::set<std::string> kmers;
        bool repeat = false;
        for (size_t i = 0; i + (k + 1) / 2 <= cand.size() && !repeat; i++) {
            std::string kmer = (cand + Sequence(cand).rc().str()).substr(i, k);
            repeat = !kmers.insert(std::min(kmer, Sequence(kmer).rc().str())).second;
        }
        if (!repeat)
            x = cand;
    }
    std::string xrc = Sequence(x).rc().str();
    SeqDBG sdbg({"A" + x + xrc, "C" + x}, k);
    sdbg.dbg.disableHashing();
    spg::Supregraph spg = spg::Supregraph::FromDBG(QuietLogger(), 1, std::move(sdbg.dbg));
    {
        std::stringstream ss0;
        EXPECT_TRUE(spg.checkConsistency(ss0)) << "before merge: " << ss0.str();
    }
    Sequence anchor_seq(x.substr(12, k));
    ag::Vertex *anchor = nullptr;
    for (ag::Vertex &v : spg.verticesUnique()) {
        if (v.getSeq() == anchor_seq)
            anchor = &v;
        else if (v.rc().getSeq() == anchor_seq)
            anchor = &v.rc();
    }
    ASSERT_NE(anchor, nullptr);
    ASSERT_FALSE(anchor->isJunction());
    ag::GraphPath path = spg::UnbranchingPathThrough(*anchor);
    EXPECT_TRUE(path.getStart().isJunction());
    EXPECT_TRUE(path.getFinish().isJunction());
    EXPECT_EQ(path.getFinish(), path.getStart().rc());
    EXPECT_TRUE(path == path.RC());
    size_t anchor_hits = 0;
    for (const ag::Vertex &v : path.vertices())
        anchor_hits += v == *anchor || v == anchor->rc();
    EXPECT_EQ(anchor_hits, 2u);
    spg::MergeUnbranching(QuietLogger(), spg, *anchor);
    spg.removeMarked();
    std::stringstream ss;
    EXPECT_TRUE(spg.checkConsistency(ss)) << ss.str();
}
