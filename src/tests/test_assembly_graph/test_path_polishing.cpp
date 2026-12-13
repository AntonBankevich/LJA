#include "polishing/path_polishing.hpp"
#include "polishing/homopolish.hpp"
#include "graph_test_utils.hpp"
#include "random_graph_utils.hpp"
#include <gtest/gtest.h>
#include <fstream>
#include <random>
#include <set>

using namespace ag_test;

namespace {
    namespace fs = std::experimental::filesystem;

    fs::path TempFile(const std::string &name) {
        return fs::temp_directory_path() / ("lja_path_polishing_test_" + name);
    }

    std::set<std::string> ReadLines(const fs::path &path) {
        std::set<std::string> res;
        std::ifstream is(path);
        std::string line;
        while (std::getline(is, line))
            if (!line.empty())
                res.insert(line);
        return res;
    }

//    a1, a2 -> R -> b1, b2, b3: R has more successors, so it is prepended to the contigs of b1, b2 and b3.
    struct RepeatGraph {
        GraphBuilder builder;
        ag::Vertex *a1, *a2, *r, *b1, *b2, *b3;

        RepeatGraph() : builder(20) {
            a1 = &builder.newVertex();
            a2 = &builder.newVertex();
            r = &builder.newVertex();
            b1 = &builder.newVertex();
            b2 = &builder.newVertex();
            b3 = &builder.newVertex();
            for (ag::Vertex *a : {a1, a2})
                builder.connect(*a, *r);
            for (ag::Vertex *b : {b1, b2, b3})
                builder.connect(*r, *b);
        }
    };

    std::string Id(const ag::Vertex &v) {return std::to_string(v.getInnerId());}
}

TEST(PathPolishing, RepeatAbsorbedOnLargerSide) {
    RepeatGraph g;
    EXPECT_EQ(polishing::AbsorptionSide(*g.r, 1000), 1);
    EXPECT_EQ(polishing::AbsorptionSide(g.r->rc(), 1000), -1);
    EXPECT_EQ(polishing::AbsorptionSide(*g.r, 20), 0);
    EXPECT_EQ(polishing::AbsorptionSide(*g.b1, 1000), 0);

    std::vector<polishing::ContigPath> contigs = polishing::LayoutContigPaths(QuietLogger(), g.builder.graph, 1000);
    ASSERT_EQ(contigs.size(), 5u);
    std::map<std::string, std::vector<ag::VertexId>> by_name;
    for (const polishing::ContigPath &contig : contigs)
        by_name[contig.name] = contig.vertices;
    for (ag::Vertex *a : {g.a1, g.a2}) {
        ASSERT_TRUE(a->isCanonical());
        EXPECT_EQ(by_name.at(Id(*a)), std::vector<ag::VertexId>({a->getId()}));
    }
    for (ag::Vertex *b : {g.b1, g.b2, g.b3}) {
        ASSERT_TRUE(b->isCanonical());
        EXPECT_EQ(by_name.at(Id(*b)), std::vector<ag::VertexId>({g.r->getId(), b->getId()}));
    }
    EXPECT_EQ(by_name.count(Id(*g.r)), 0u);
}

TEST(PathPolishing, ReadsGoToAgreeingContigs) {
    RepeatGraph g;
    std::vector<polishing::ContigPath> contigs = polishing::LayoutContigPaths(QuietLogger(), g.builder.graph, 1000);
    fs::path read_paths = TempFile("read_paths.txt");
    {
        std::ofstream os(read_paths);
//        Vertices have size 20 and the edges do not overlap: the path label is 60 long, the read is [5, 57) of it.
        os << "r1 P 5 3 " << Id(*g.a1) << " 20 " << Id(*g.r) << " 20 " << Id(*g.b1) << "\n";
        os << "r2 I " << Id(*g.r) << " 2 18\n";
//        The same path backwards.
        os << "r3 P 0 0 " << Id(g.b2->rc()) << " 20 " << Id(g.r->rc()) << "\n";
    }
    fs::path alignments = TempFile("alignments.txt");
    polishing::PrintPathAlignments(QuietLogger(), 2, g.builder.graph, contigs, read_paths, alignments);
    std::set<std::string> expected = {
            "r1 0 15 " + Id(*g.a1) + " 5 20",
            "r1 15 52 " + Id(*g.b1) + " 0 37",
            "r2 0 16 " + Id(*g.b1) + " 2 18",
            "r2 0 16 " + Id(*g.b2) + " 2 18",
            "r2 0 16 " + Id(*g.b3) + " 2 18",
            "r3 0 40 -" + Id(*g.b2) + " 0 40",
    };
    EXPECT_EQ(ReadLines(alignments), expected);
}

namespace {
//    A compressed sequence without equal neighbours, and its expansion with run lengths runs.
    struct Expansion {
        std::string compressed;
        std::vector<size_t> runs;
        std::string uncompressed() const {
            std::string res;
            for (size_t i = 0; i < compressed.size(); i++)
                res += std::string(runs[i], compressed[i]);
            return res;
        }
        size_t uncompressedPos(size_t pos) const {
            return std::accumulate(runs.begin(), runs.begin() + pos, size_t(0));
        }
    };

    Expansion RandomExpansion(size_t len, uint32_t seed) {
        std::mt19937 rng(seed);
        Expansion res;
        const std::string bases = "ACGT";
        while (res.compressed.size() < len) {
            char c = bases[rng() % 4];
//            No equal neighbours and no dinucleotide repeats.
            size_t n = res.compressed.size();
            if ((n > 0 && res.compressed[n - 1] == c) || (n > 1 && res.compressed[n - 2] == c))
                continue;
            res.compressed += c;
            res.runs.push_back(1 + rng() % 3);
        }
        return res;
    }

    std::vector<Contig> PolishWithCuts(const Expansion &exp, const std::vector<CompressedCut> &cuts,
                                       std::vector<size_t> &uncompressed_cuts) {
        fs::path reads = TempFile("reads.fasta");
        fs::path alignments = TempFile("cut_alignments.txt");
        std::string seq = exp.uncompressed();
        {
            std::ofstream os(reads);
            std::ofstream os_aln(alignments);
            for (size_t i = 0; i < 6; i++) {
                os << ">r" << i << "\n" << seq << "\n";
                os_aln << "r" << i << " 0 " << exp.compressed.size() << " c 0 " << exp.compressed.size() << "\n";
            }
        }
        std::unordered_map<std::string, std::vector<size_t>> res_cuts;
        std::vector<Contig> res = Polish(QuietLogger(), 1, {Contig(Sequence(exp.compressed), "c")}, alignments,
                                         {reads}, 1000000, {{"c", cuts}}, res_cuts);
        uncompressed_cuts = res_cuts.at("c");
        return res;
    }
}

//    A vertex boundary between two homopolymer runs is cut exactly between them, both when the boundary starts a
//    vertex and when it ends one.
TEST(PathPolishing, CutsBetweenHomopolymerRuns) {
    Expansion exp = RandomExpansion(300, 7);
    exp.runs[149] = 5;
    exp.runs[150] = 4;
    std::vector<size_t> cuts;
    std::vector<Contig> polished = PolishWithCuts(exp, {{150, false}, {150, true}, {0, false}, {300, true}}, cuts);
    ASSERT_EQ(polished.size(), 1u);
    ASSERT_EQ(polished[0].getSeq().str(), exp.uncompressed());
    EXPECT_EQ(cuts, std::vector<size_t>({exp.uncompressedPos(150), exp.uncompressedPos(150), 0,
                                         exp.uncompressed().size()}));
    Sequence left = polished[0].getSeq().Subseq(0, cuts[1]);
    Sequence right = polished[0].getSeq().Subseq(cuts[0]);
    EXPECT_EQ(left.str().back(), exp.compressed[149]);
    EXPECT_EQ(left.str().substr(left.size() - 5), std::string(5, exp.compressed[149]));
    EXPECT_EQ(right.str().substr(0, 5), std::string(4, exp.compressed[150]) + exp.compressed[151]);
}

//    Polishing replaces a dinucleotide region as a whole, so a cut inside it goes to its start or its end.
TEST(PathPolishing, CutsInsideDinucleotideRegionSnap) {
    Expansion exp = RandomExpansion(300, 11);
    for (size_t i = 150; i < 180; i++) {
        exp.compressed[i] = "AC"[i % 2];
        exp.runs[i] = 1;
    }
//    The region is flanked by letters other than its own and their neighbours.
    exp.compressed[149] = exp.compressed[148] == 'G' ? 'T' : 'G';
    exp.compressed[180] = exp.compressed[181] == 'G' ? 'T' : 'G';
    std::vector<size_t> cuts;
    std::vector<Contig> polished = PolishWithCuts(exp, {{165, false}, {165, true}, {100, false}, {250, true}}, cuts);
    ASSERT_EQ(polished.size(), 1u);
    ASSERT_EQ(polished[0].getSeq().str(), exp.uncompressed());
    EXPECT_LE(cuts[0], exp.uncompressedPos(150));
    EXPECT_GE(cuts[1], exp.uncompressedPos(180));
    EXPECT_EQ(cuts[2], exp.uncompressedPos(100));
    EXPECT_EQ(cuts[3], exp.uncompressedPos(250));
}
