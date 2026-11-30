// ParallelMultiplexer on supregraphs built from random genomes with aligned reads, resolved by the reads' own pairs:
// graph, read storage and suffix tracker stay consistent, repeats get resolved, and the result is the same on every run.

#include "gtest/gtest.h"
#include "random_graph_utils.hpp"
#include "dbg/dbg_read_alignment_storage.hpp"
#include "supregraph/supregraph.hpp"
#include "supregraph/parallel_multiplexer.hpp"
#include "supregraph/decision_rules.hpp"
#include "supregraph/unique_vertex_storage.hpp"
#include "supregraph/multiplexer.hpp"
#include <memory>
#include <sstream>

using namespace ag_test;

namespace {
    constexpr size_t K = 11;
//    Core-length thresholds STEP, 2 * STEP, ..., MAX_THRESHOLD, as the stages raise them.
    constexpr size_t STEP = 20;
    constexpr size_t MAX_THRESHOLD = 100;

//    A random genome with planted repeats: units of 30..60 nucleotides, each inserted 2..4 times between random
//    stretches, so that the graph has real repeat cores rather than only short random coincidences.
    std::string RepeatGenome(size_t stretches, uint32_t seed) {
        std::mt19937 rng(seed);
        std::vector<std::string> units;
        for (size_t i = 0; i < std::max<size_t>(6, stretches / 5); i++)
            units.push_back(RandomGenome(30 + rng() % 31, seed * 100 + i));
        std::vector<size_t> remaining;
        for (size_t i = 0; i < units.size(); i++)
            remaining.push_back(2 + rng() % 3);
        std::string res = RandomGenome(100, seed * 100 + 50);
        for (size_t s = 0; s < stretches; s++) {
            const size_t u = rng() % units.size();
            if (remaining[u] > 0) {
                res += units[u];
                remaining[u]--;
            }
            res += RandomGenome(60 + rng() % 80, seed * 100 + 60 + s);
        }
        return res;
    }

//    A supregraph built from a genome, with reads whose suffixes are tracked.
//    spg is declared before storage, so that storage is destroyed (and detached) before the graph.
    struct MultiplexFixture {
        RandomDBG rdbg;
        std::unique_ptr<spg::Supregraph> spg;
        dbg::DBGAlignedReadStorage storage;

        MultiplexFixture(std::string genome, size_t k, size_t read_cnt, size_t read_len, uint32_t seed) :
                rdbg(std::move(genome), k),
                storage(QuietLogger(), 1, rdbg.dbg, ExtractAndAlignReads(rdbg, read_cnt, read_len, 1, seed + 50)) {
            ag::MergeAllToEdges(QuietLogger(), 1, rdbg.dbg);
            rdbg.dbg.disableHashing();
            spg.reset(new spg::Supregraph(spg::Supregraph::FromDBG(QuietLogger(), 1, std::move(rdbg.dbg))));
            storage.trackSuffixes(QuietLogger(), 1, *spg, 0, 10000000);
        }
        explicit MultiplexFixture(uint32_t seed) : MultiplexFixture(RepeatGenome(150, seed), K, 2000, 150, seed) {}
    };

    void CheckAll(MultiplexFixture &f, const std::string &ctx) {
        std::stringstream gs, rs;
        EXPECT_TRUE(f.spg->checkConsistency(gs)) << ctx << "\n" << gs.str();
        EXPECT_TRUE(f.storage.getReads().checkConsistency(rs)) << ctx << "\n" << rs.str();
        ag::SuffixTracker fresh(f.storage.getReads(), *f.spg, 0, 10000000);
        fresh.fillFromStorage(QuietLogger(), 1);
        std::string err;
        EXPECT_TRUE(SuffixContentEqual(f.storage.getSuffixes(), fresh, *f.spg, err)) << ctx << "\n" << err;
    }

//    Resolves a core by exactly the (incoming, outgoing) pairs the reads pass through, if they connect every edge of the
//    core; so by construction no read is broken. Read-only, so safe to judge in parallel.
    class ReadPairRule : public spg::DecisionRule {
        ag::AlignedReadStorage &reads;
    public:
        explicit ReadPairRule(ag::AlignedReadStorage &reads) : reads(reads) {}
        spg::VertexResolutionPlan judgeNontrivial(ag::Vertex &core) override {
            spg::VertexResolutionPlan plan(core);
            for (ag::AlignedRead &read : reads) {
                if (!read.valid() || read.getPath().empty())
                    continue;
                std::vector<ag::Edge *> edges;
                for (ag::Edge &e : read.getPath().edges())
                    edges.push_back(&e);
                for (size_t i = 0; i + 1 < edges.size(); i++)
                    if (edges[i]->getFinish() == core)
                        plan.add(*edges[i], *edges[i + 1], 1);
                    else if (edges[i]->getFinish() == core.rc())
                        plan.add(edges[i + 1]->rc(), edges[i]->rc(), 1);
            }
            if (plan.allConnected())
                return plan;
            return {core};
        }
        bool judgeFlip(ag::GraphPath path) override {return false;}
    };

//    Every vertex (id, sequence) and edge (ids of its ends, its own id, its sequence), in graph order.
    std::string Fingerprint(ag::AssemblyGraph &graph) {
        std::stringstream ss;
        for (ag::Vertex &v : graph.vertices()) {
            ss << v.getInnerId() << " " << v.getSeq() << "\n";
            for (ag::Edge &e : v)
                ss << "  " << e.getInnerId() << " -> " << e.getFinish().getInnerId() << " " << e.truncSeq() << "\n";
        }
        return ss.str();
    }

    size_t ForkCount(ag::AssemblyGraph &graph, size_t max_size) {
        size_t res = 0;
        for (ag::Vertex &v : graph.verticesUnique())
            if (v.inDeg() > 1 && v.outDeg() > 1 && v.size() <= max_size)
                res++;
        return res;
    }

//    Runs the parallel multiplexer with thresholds STEP, 2 * STEP, ... up to MAX_THRESHOLD. Returns the final
//    fingerprint.
    std::string RunMultiplexer(MultiplexFixture &f, spg::DecisionRule &rule, size_t threads, const std::string &ctx) {
        spg::ParallelMultiplexer multiplexer(*f.spg, f.storage.getReads(), rule, STEP);
        for (size_t threshold = STEP; threshold <= MAX_THRESHOLD; threshold += STEP) {
            multiplexer.setMaxCoreLength(threshold);
            multiplexer.fullMultiplex(QuietLogger(), threads);
            EXPECT_FALSE(multiplexer.hasPendingMerge()) << ctx;
            CheckAll(f, ctx + " threshold=" + std::to_string(threshold));
        }
        return Fingerprint(*f.spg);
    }
}

// Most forks up to the threshold get resolved (the graphs have 70-90 of them, so every round has many tasks).
TEST(ParallelMultiplexer, ConsistentAndResolvesRepeats) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        MultiplexFixture f(seed);
        CheckAll(f, "seed=" + std::to_string(seed) + " initial");
        const size_t forks_before = ForkCount(*f.spg, MAX_THRESHOLD);
        ReadPairRule rule(f.storage.getReads());
        RunMultiplexer(f, rule, 4, "seed=" + std::to_string(seed));
        const size_t forks_after = ForkCount(*f.spg, MAX_THRESHOLD);
        EXPECT_GT(forks_before, 50u) << "seed=" << seed;
        EXPECT_LT(forks_after * 5, forks_before) << "seed=" << seed;
    }
}

// The production rule.
TEST(ParallelMultiplexer, ConsistentWithAndreyRule) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        MultiplexFixture f(seed);
        spg::UniqueVertexStorage unique_storage(*f.spg, 300);
        spg::AndreyRule rule(f.storage.getSuffixes(), unique_storage);
        const size_t forks_before = ForkCount(*f.spg, MAX_THRESHOLD);
        RunMultiplexer(f, rule, 4, "AndreyRule seed=" + std::to_string(seed));
        EXPECT_LT(ForkCount(*f.spg, MAX_THRESHOLD), forks_before) << "seed=" << seed;
    }
}

// The same input gives the same graph, run after run (with several threads, so a dependence on scheduling would show).
TEST(ParallelMultiplexer, Reproducible) {
    for (uint32_t seed = 1; seed <= 3; seed++) {
        std::string reference;
        for (size_t run = 0; run < 3; run++) {
            MultiplexFixture f(seed);
            ReadPairRule rule(f.storage.getReads());
            std::string fp = RunMultiplexer(f, rule, 8, "seed=" + std::to_string(seed) + " run=" + std::to_string(run));
            if (run == 0)
                reference = fp;
            else
                EXPECT_EQ(fp, reference) << "seed=" << seed << " run=" << run;
        }
    }
}

// Not required by the design, but expected from it: the buckets and the id distribution do not depend on the number of
// threads.
TEST(ParallelMultiplexer, ThreadCountIndependent) {
    for (uint32_t seed = 1; seed <= 3; seed++) {
        MultiplexFixture f1(seed);
        ReadPairRule rule1(f1.storage.getReads());
        const std::string fp1 = RunMultiplexer(f1, rule1, 1, "seed=" + std::to_string(seed) + " threads=1");
        MultiplexFixture f8(seed);
        ReadPairRule rule8(f8.storage.getReads());
        const std::string fp8 = RunMultiplexer(f8, rule8, 8, "seed=" + std::to_string(seed) + " threads=8");
        EXPECT_EQ(fp1, fp8) << "seed=" << seed;
    }
}

// Every edge into a core that is not a suffix edge is extended exactly once, and a vertex between two cores gets one
// task for both of its extensions.
TEST(ParallelMultiplexer, ExtensionsCoverEveryNonSuffixEdge) {
    size_t both_ways = 0;
    for (uint32_t seed = 1; seed <= 5; seed++) {
        MultiplexFixture f(seed);
        std::vector<spg::ParallelMultiplexer::CoreTask> tasks;
        for (ag::Vertex &v : f.spg->verticesUnique())
            if (v.inDeg() > 1 && v.outDeg() > 1)
                tasks.push_back({v.getId(), {}});
        std::vector<spg::ParallelMultiplexer::ExtensionTask> ext = spg::CollectExtensions(QuietLogger(), 4, tasks);
        std::set<std::pair<ag::ConstVertexId, bool>> expected;
        for (const auto &task : tasks)
            for (ag::Vertex &core : ThisAndRC(*task.core))
                for (ag::Edge &inc : core.incoming())
                    if (!inc.isSuffix())
                        expected.emplace(inc.getStart().getCanonical().getId(), inc.getStart().isCanonical());
        std::set<std::pair<ag::ConstVertexId, bool>> got;
        for (size_t i = 0; i < ext.size(); i++) {
            EXPECT_TRUE(ext[i].vertex->isCanonical()) << "seed=" << seed;
            if (i > 0)
                EXPECT_LT(ext[i - 1].vertex, ext[i].vertex) << "seed=" << seed;
            if (ext[i].forward)
                got.emplace(ext[i].vertex, true);
            if (ext[i].backward)
                got.emplace(ext[i].vertex, false);
            both_ways += ext[i].forward && ext[i].backward;
        }
        EXPECT_EQ(got, expected) << "seed=" << seed;
    }
    EXPECT_GT(both_ways, 0u);
}

namespace {
//    The sequential Multiplexer with the same thresholds, driven as in RunMultiplexingAndCorrection.
    void RunSequential(MultiplexFixture &f, spg::DecisionRule &rule, const std::string &ctx) {
        spg::Multiplexer multiplexer(*f.spg, f.storage.getReads(), rule, STEP);
        for (size_t threshold = STEP; threshold <= MAX_THRESHOLD; threshold += STEP) {
            multiplexer.setMaxCoreLength(threshold);
            while (multiplexer.hasReadyCore() || multiplexer.hasPendingMerge())
                multiplexer.process(QuietLogger(), 1);
            f.spg->removeMarked();
            CheckAll(f, ctx + " threshold=" + std::to_string(threshold));
            multiplexer.reset();
        }
    }
}

// Baseline: the sequential Multiplexer stays consistent on the same fixture with the same rule.
TEST(ParallelMultiplexer, SequentialBaseline) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        MultiplexFixture f(seed);
        ReadPairRule rule(f.storage.getReads());
        RunSequential(f, rule, "sequential seed=" + std::to_string(seed));
    }
}

// Baseline with the production rule.
TEST(ParallelMultiplexer, SequentialAndreyRule) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        MultiplexFixture f(seed);
        spg::UniqueVertexStorage unique_storage(*f.spg, 300);
        spg::AndreyRule rule(f.storage.getSuffixes(), unique_storage);
        RunSequential(f, rule, "sequential AndreyRule seed=" + std::to_string(seed));
    }
}

// Regression, k = 5 random genome, seed 1: resolveVertex on the self-rc core ACATGT (in-degree 3) with 1-to-1 pairs
// (a -> b.rc(), b -> a.rc() by direct edges, c -> c.rc() by a self-rc copy of the core). connectionsUnique used to drop
// the pair that is its own rc, so the copy was never made and 13 reads could not be followed out of c (GACATGT).
TEST(ParallelMultiplexer, SelfRCCoreKeepsReads) {
    MultiplexFixture f(RandomGenome(1500, 1), 5, 300, 60, 1);
    spg::UniqueVertexStorage unique_storage(*f.spg, 100);
    spg::AndreyRule rule(f.storage.getSuffixes(), unique_storage);
    RunSequential(f, rule, "sequential AndreyRule k=5");
}
