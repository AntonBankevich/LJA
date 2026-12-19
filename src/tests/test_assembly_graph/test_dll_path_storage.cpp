// DLLAlignmentStorage: contig paths must stay consistent (DLLAlignmentStorage::checkConsistency) through the
// conversion of the DBG to a supregraph and every supregraph operation. Paths are aligned to the condensed DBG, as
// PrepareDLLPathTracker does; DBG edits after the alignment are not supported.

#include "gtest/gtest.h"
#include "random_graph_utils.hpp"
#include "assembly_graph/dll_path_storage.hpp"
#include "supregraph/supregraph.hpp"
#include "supregraph/coverage_tracker.hpp"

using namespace ag_test;

namespace {
//    The genome's own path, registered while the graph is still a hashed DBG (as PrepareDLLPathTracker does).
    void AddGenome(ag::DLLAlignmentStorage &dll, RandomDBG &rdbg, bool drawn = true) {
        dbg::KmerIndex index(rdbg.dbg);
        index.fillAnchors(QuietLogger(), 1, rdbg.dbg, 2);
        Contig genome(Sequence(rdbg.genome), "genome");
        std::vector<ag::AlignmentChain<Contig, ag::Edge>> al = index.carefulAlign(genome);
        ASSERT_FALSE(al.empty());
        dll.addContig(genome, al, drawn);
    }

//    Short pieces of the genome at random positions as further contigs ("piece<i>"): their paths end anywhere, also
//    inside sequence that later operations add to vertices.
    void AddPieces(ag::DLLAlignmentStorage &dll, RandomDBG &rdbg, size_t count, uint32_t seed) {
        dbg::KmerIndex index(rdbg.dbg);
        index.fillAnchors(QuietLogger(), 1, rdbg.dbg, 2);
        std::mt19937 rng(seed);
        for (size_t i = 0; i < count; i++) {
            size_t len = 30 + rng() % 51;
            size_t pos = rng() % (rdbg.genome.size() - len);
            Contig piece(Sequence(rdbg.genome.substr(pos, len)), "piece" + std::to_string(i));
            std::vector<ag::AlignmentChain<Contig, ag::Edge>> al = index.carefulAlign(piece);
            if (!al.empty())
                dll.addContig(piece, al);
        }
    }

//    Condenses the DBG, aligns the genome (and pieces) and converts the DBG into a supregraph.
    std::unique_ptr<spg::Supregraph> Convert(RandomDBG &rdbg, ag::DLLAlignmentStorage &dll, size_t pieces = 0,
                                             uint32_t seed = 0) {
        ag::MergeAllToEdges(QuietLogger(), 1, rdbg.dbg);
        AddGenome(dll, rdbg);
        if (pieces > 0)
            AddPieces(dll, rdbg, pieces, seed);
        rdbg.dbg.disableHashing();
        return std::make_unique<spg::Supregraph>(spg::Supregraph::FromDBG(QuietLogger(), 1, std::move(rdbg.dbg)));
    }

//    Breaks between consecutive nodes (not connected) and the number of contig positions the path covers.
    std::pair<size_t, size_t> PathShape(ag::TrackedPath &path) {
        size_t gaps = 0, covered = 0, reach = 0;
        std::vector<ag::PathElement *> nodes = path.nodes();
        for (size_t i = 0; i < nodes.size(); i++) {
            const ag::AlignmentFragment &f = nodes[i]->fragment;
            if (i > 0 && !(nodes[i]->connectedToPrev() && &nodes[i]->prevNode() == nodes[i - 1]))
                gaps++;
            size_t from = std::max<size_t>(reach, f.seg.left);
            if (f.seg.right > from)
                covered += f.seg.right - from;
            reach = std::max<size_t>(reach, f.seg.right);
        }
        return {gaps, covered};
    }

    size_t Gaps(ag::TrackedPath &path) {
        return PathShape(path).first;
    }

//    Resolves every 2-in/2-out k-mer junction the genome passes by exactly the pairs the genome uses there.
    size_t ResolveByGenome(ag::AssemblyGraph &graph, ag::TrackedPath &path, size_t k) {
        std::vector<std::pair<ag::EdgeId, ag::EdgeId>> used;
        std::vector<ag::PathElement *> nodes = path.nodes();
        for (size_t i = 1; i + 1 < nodes.size(); i++) {
            ag::Vertex &core = *nodes[i]->fragment.vertex;
            if (!nodes[i]->connectedToPrev() || !nodes[i]->connectedToNext() || core.size() != k ||
                    core.inDeg() != 2 || core.outDeg() != 2)
                continue;
            ag::Edge *in = nullptr, *out = nullptr;
            for (ag::Edge &e : core.incoming())
                if (e.getStart() == *nodes[i - 1]->fragment.vertex)
                    in = &e;
            for (ag::Edge &e : core)
                if (e.getFinish() == *nodes[i + 1]->fragment.vertex)
                    out = &e;
            if (in != nullptr && out != nullptr)
                used.emplace_back(in->getId(), out->getId());
        }
//        Resolving a core resolves its rc too, so the pairs used at core.rc() go into core's plan as their rc.
        std::unordered_map<ag::VertexId, std::vector<std::pair<ag::EdgeId, ag::EdgeId>>> by_core;
        for (const auto &p : used) {
            ag::Vertex &core = p.first->getFinish();
            if (core.isCanonical())
                by_core[core.getId()].push_back(p);
            else
                by_core[core.rc().getId()].emplace_back(p.second->rc().getId(), p.first->rc().getId());
        }
        size_t resolved = 0;
        for (auto &c : by_core)
            if (!c.first->marked()) {
                ag::VertexResolutionPlan plan(*c.first);
                std::set<std::pair<ag::EdgeId, ag::EdgeId>> added;
                for (const auto &p : c.second)
                    if (added.insert(p).second)
                        plan.add(*p.first, *p.second);
                graph.resolveVertex(*c.first, plan);
                resolved++;
            }
        graph.removeMarked();
        return resolved;
    }
}

// Resolving by the genome's own pairs, merging and flipping must not lose any part of the genome's path, and the
// path stays connected throughout.
TEST(DLLPathStorage, SupregraphPipelineLossless) {
    size_t resolved = 0;
    for (uint32_t seed = 1; seed <= 5; seed++) {
        RandomDBG rdbg(RandomGenome(300, seed), 5);
        std::unique_ptr<spg::Supregraph> spg_holder;  // must outlive the storage attached to it
        ag::DLLAlignmentStorage dll(rdbg.dbg);
        spg_holder = Convert(rdbg, dll);
        spg::Supregraph &spg = *spg_holder;
        std::stringstream ss;
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after conversion\n" << ss.str();
        std::pair<size_t, size_t> before = PathShape(dll.getPath("genome"));
        EXPECT_EQ(before.first, 0u) << "seed=" << seed;
        resolved += ResolveByGenome(spg, dll.getPath("genome"), 5);
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after resolution\n" << ss.str();
        EXPECT_EQ(PathShape(dll.getPath("genome")), before) << "seed=" << seed << " after resolution";
        spg::MergeAllSPG(QuietLogger(), 1, spg);
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after MergeAllSPG\n" << ss.str();
        EXPECT_EQ(PathShape(dll.getPath("genome")), before) << "seed=" << seed << " after MergeAllSPG";
        FlipAll(spg);
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after flips\n" << ss.str();
        EXPECT_EQ(PathShape(dll.getPath("genome")), before) << "seed=" << seed << " after flips";
    }
    EXPECT_GT(resolved, 0u);
}

// The genome's path through the whole supregraph pipeline: conversion, resolution, MergeAllSPG, flips.
TEST(DLLPathStorage, SupregraphPipeline) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        RandomDBG rdbg(RandomGenome(300, seed), 5);
        std::unique_ptr<spg::Supregraph> spg_holder;  // must outlive the storage attached to it
        ag::DLLAlignmentStorage dll(rdbg.dbg);
        spg_holder = Convert(rdbg, dll, 20, seed);
        spg::Supregraph &spg = *spg_holder;
        std::stringstream ss;
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after conversion\n" << ss.str();
        ResolveMatching(spg, 5);
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after resolution\n" << ss.str();
        spg::MergeAllSPG(QuietLogger(), 1, spg);
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after MergeAllSPG\n" << ss.str();
        FlipAll(spg);
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << " after flips\n" << ss.str();
    }
}

// MergeAllSPG with several threads: paths are changed lock-free from different threads.
TEST(DLLPathStorage, ParallelMerge) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        RandomDBG rdbg(RandomGenome(2000, seed), 7);
        std::unique_ptr<spg::Supregraph> spg_holder;  // must outlive the storage attached to it
        ag::DLLAlignmentStorage dll(rdbg.dbg);
        spg_holder = Convert(rdbg, dll, 50, seed);
        spg::Supregraph &spg = *spg_holder;
        std::pair<size_t, size_t> before = PathShape(dll.getPath("genome"));
        spg::MergeAllSPG(QuietLogger(), 8, spg);
        std::stringstream ss;
        ASSERT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << "\n" << ss.str();
        EXPECT_EQ(PathShape(dll.getPath("genome")), before) << "seed=" << seed;
    }
}

// SimpleRemoveUncovered isolates unsupported outer vertices in parallel (locked isolateAndMark) and then merges with
// several threads. Reads cover only the first half of the genome, so much of the graph goes; the genome's path, the
// reads and the coverage all stay consistent.
TEST(DLLPathStorage, ParallelSimpleRemoveUncovered) {
    size_t removed = 0;
    for (uint32_t seed = 1; seed <= 3; seed++) {
        RandomDBG rdbg(RandomGenome(600, seed), 5);
        std::unique_ptr<spg::Supregraph> spg_holder;  // must outlive the storages attached to it
        ag::DLLAlignmentStorage dll(rdbg.dbg);
        std::vector<ag::AlignedRead> reads;
        {
            dbg::KmerIndex index(rdbg.dbg);
            index.fillAnchors(QuietLogger(), 1, rdbg.dbg, 1);
            for (size_t start = 0; start + 40 <= 300; start += 5) {
                std::string name = "r" + std::to_string(start);
                reads.emplace_back(name, index.align(Sequence(rdbg.genome.substr(start, 40)), name));
            }
        }
        ag::AlignedReadStorage storage(rdbg.dbg, std::move(reads));
        spg_holder = Convert(rdbg, dll);
        spg::Supregraph &spg = *spg_holder;
        spg::CoverageTracker cov(spg, storage, QuietLogger(), 1);
        size_t before = spg.size();
        removed += spg::SimpleRemoveUncovered(QuietLogger(), 4, spg);
        spg.removeMarked();
        EXPECT_LT(spg.size(), before) << "seed=" << seed;
        std::stringstream ss;
        EXPECT_TRUE(spg.checkConsistency(ss)) << "seed=" << seed << "\n" << ss.str();
        EXPECT_TRUE(storage.checkConsistency(ss)) << "seed=" << seed << "\n" << ss.str();
        EXPECT_TRUE(dll.checkConsistency(ss)) << "seed=" << seed << "\n" << ss.str();
    }
    EXPECT_GT(removed, 0u);
}

namespace {
//    Positions of all (possibly overlapping) occurrences of pattern in text.
    std::vector<size_t> FindAll(const std::string &text, const std::string &pattern) {
        std::vector<size_t> res;
        for (size_t pos = text.find(pattern); pos != std::string::npos; pos = text.find(pattern, pos + 1))
            res.push_back(pos);
        return res;
    }

//    When the graph spells the genome exactly, every vertex with sample segments is traversed once per occurrence of
//    its label in the genome or its rc (besides partial traversals where the genome starts or ends inside it), and
//    every traversal away from the path ends spells the whole vertex. Vertices occurring at a genome end are skipped:
//    only proper-infix occurrences are guaranteed to stay in the path.
    void CheckTraversals(ag::AssemblyGraph &graph, ag::DLLAlignmentStorage &dll, const std::string &genome,
                         const std::string &stage) {
        const std::string rc_genome = Sequence(genome).rc().str();
        auto traversals = dll.vertexTraversals();
        size_t checked = 0;
        for (ag::Vertex &v : graph.vertices()) {
            if (v.coverage_info.empty())
                continue;
            const std::string label = v.getSeq().str();
            std::vector<size_t> occurrences = FindAll(genome, label);
            for (size_t pos : FindAll(rc_genome, label))
                occurrences.push_back(pos);
            bool at_genome_end = std::any_of(occurrences.begin(), occurrences.end(), [&](size_t pos) {
                return pos == 0 || pos + label.size() == genome.size();
            });
            if (at_genome_end)
                continue;
            checked++;
//            Only the genome's own paths (other contigs, such as pieces, add traversals of their own).
            std::vector<ag::DLLAlignmentStorage::VertexTraversal> genome_traversals;
            auto it = traversals.find(v.getId());
            if (it != traversals.end())
                for (const ag::DLLAlignmentStorage::VertexTraversal &t : it->second)
                    if (t.contig->getInnerId() == "genome" || t.contig->getInnerId() == "-genome")
                        genome_traversals.push_back(t);
//            A traversal cut by a path end may be a partial copy of the vertex at a genome end, which FindAll does not see.
            size_t found = std::count_if(genome_traversals.begin(), genome_traversals.end(),
                    [&](const ag::DLLAlignmentStorage::VertexTraversal &t) {return !t.at_end || t.covered == label.size();});
            std::stringstream details;
            for (const ag::DLLAlignmentStorage::VertexTraversal &t : genome_traversals)
                details << " (" << t.contig->getInnerId() << ", covered " << t.covered << ", at end " << t.at_end << ")";
            EXPECT_EQ(found, occurrences.size()) << stage << " vertex " << v.getId() << " of length " << label.size()
                                                 << ":" << details.str();
            for (const ag::DLLAlignmentStorage::VertexTraversal &t : genome_traversals)
                if (!t.at_end)
                    EXPECT_EQ(t.covered, label.size()) << stage << " vertex " << v.getId();
        }
        EXPECT_GT(checked, 0u) << stage;
    }
}

// Traversals of the tracked genome path give the true multiplicity of every vertex: right after conversion to a
// supregraph and after resolution by the genome's pairs, merges and flips.
TEST(DLLPathStorage, TraversalsAreTrueMultiplicity) {
    for (uint32_t seed = 1; seed <= 5; seed++) {
        RandomDBG rdbg(RandomGenome(300, seed), 5);
        const std::string genome = rdbg.genome;
        std::unique_ptr<spg::Supregraph> spg_holder;  // must outlive the storage attached to it
        ag::DLLAlignmentStorage dll(rdbg.dbg);
        spg_holder = Convert(rdbg, dll);
        spg::Supregraph &spg = *spg_holder;
        CheckTraversals(spg, dll, genome, "seed=" + std::to_string(seed) + " after conversion");
        ResolveByGenome(spg, dll.getPath("genome"), 5);
        spg::MergeAllSPG(QuietLogger(), 1, spg);
        FlipAll(spg);
        CheckTraversals(spg, dll, genome, "seed=" + std::to_string(seed) + " after resolution, merges and flips");
    }
}

// extendVertex adds bases that were in no old vertex. The genome path must take them exactly where it ran through
// them: after extending the starts of all edges into every core (ExtendAdjacent, as resolveVertex does first), the
// path stays consistent, connected throughout, and still traverses every vertex once per occurrence.
TEST(DLLPathStorage, ExtendAdjacentKeepsPathConnected) {
    size_t extended = 0;
    for (uint32_t seed = 1; seed <= 10; seed++) {
        RandomDBG rdbg(RandomGenome(400, seed), 5);
        const std::string genome = rdbg.genome;
        std::unique_ptr<spg::Supregraph> spg_holder;  // must outlive the storage attached to it
        ag::DLLAlignmentStorage dll(rdbg.dbg);
        spg_holder = Convert(rdbg, dll, 30, seed);
        spg::Supregraph &spg = *spg_holder;
        ResolveByGenome(spg, dll.getPath("genome"), 5);
        spg::MergeAllSPG(QuietLogger(), 1, spg);
        const std::string stage = "seed=" + std::to_string(seed);
        ASSERT_EQ(Gaps(dll.getPath("genome")), 0u) << stage << " before extension";
        std::vector<ag::VertexId> cores;
        for (ag::Vertex &v : spg.vertices())
            if (v.isCanonical() && v != v.rc() && v.isCore() && v.inDeg() > 1 && v.outDeg() > 1)
                cores.push_back(v.getId());
        for (ag::VertexId core : cores) {
            if (core->marked() || !core->isCore() || core->inDeg() < 2 || core->outDeg() < 2)
                continue;
            bool all_suffix = true;
            for (ag::Vertex &side : {std::ref(*core), std::ref(core->rc())})
                for (ag::Edge &e : side.incoming())
                    all_suffix = all_suffix && e.isSuffix();
            if (all_suffix)
                continue;
            spg.ExtendAdjacent(*core);
            extended++;
        }
        spg.removeMarked();
        std::stringstream ss;
        ASSERT_TRUE(dll.checkConsistency(ss)) << stage << " after extension\n" << ss.str();
        EXPECT_EQ(Gaps(dll.getPath("genome")), 0u) << stage << " after extension";
        EXPECT_EQ(Gaps(dll.getPath("-genome")), 0u) << stage << " after extension, rc";
        CheckTraversals(spg, dll, genome, stage + " after extension");
    }
    EXPECT_GT(extended, 0u);
}

// Save and load: the reloaded storage, attached to the same graph state, has the same paths.
TEST(DLLPathStorage, SaveLoad) {
    RandomDBG rdbg(RandomGenome(400, 3), 5);
    std::unique_ptr<spg::Supregraph> spg_holder;  // must outlive the storages attached to it
    ag::DLLAlignmentStorage dll(rdbg.dbg);
    spg_holder = Convert(rdbg, dll, 20, 3);
    spg::Supregraph &spg = *spg_holder;
    ResolveMatching(spg, 5);
    spg::MergeAllSPG(QuietLogger(), 1, spg);
    std::experimental::filesystem::path file = std::experimental::filesystem::temp_directory_path() /
                                               "dll_path_storage_save_load.txt";
    dll.save(file);
    ag::DLLAlignmentStorage loaded(spg);
    loaded.load(file);
    std::stringstream ss;
    ASSERT_TRUE(loaded.checkConsistency(ss)) << ss.str();
    std::stringstream a, b;
    dll.print(a);
    loaded.print(b);
    EXPECT_EQ(a.str(), b.str());
    std::experimental::filesystem::remove(file);
}
