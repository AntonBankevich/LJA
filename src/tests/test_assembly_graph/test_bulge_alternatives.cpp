// FindAlignedBulgeAlternatives on supregraph bulges whose start overlaps the finish along a route.

#include "gtest/gtest.h"
#include "assembly_graph/assembly_graph.hpp"
#include "error_correction/path_alternatives.hpp"

namespace {
    std::string Repeat(const std::string &unit, size_t times) {
        std::string res;
        for (size_t i = 0; i < times; i++)
            res += unit;
        return res;
    }
}

// A bulge in a tandem repeat: S = P + (ATAG)^5, F = (ATAG)^5 + R. Along branch B1 (the read's) S overlaps F by all 20
// repeat letters, so the read spells P + (ATAG)^5 + R; along B2 the overlap is 16 letters and the route spells one more
// ATAG. The read's overlap (20) exceeds the limit (10), which rules out every alternative that does not overlap F, but
// not B2: both routes spell suffixes of F, 4 letters apart.
TEST(BulgeAlternatives, OverlapLongerThanLimitKeepsOverlappingRoutes) {
    const std::string P = "CCGTTCAGGCATTCGGACTT";
    const std::string R = "GGCTCACTTGCCAGTTCCAG";
    const std::string Q5 = Repeat("ATAG", 5);
    const std::string Q6 = Repeat("ATAG", 6);
    const std::string p_tail = P.substr(P.size() - 3), r_head = R.substr(0, 3);
    ag::AssemblyGraph graph(5);
    ag::Vertex &S = graph.addVertex(Sequence(P + Q5));
    ag::Vertex &F = graph.addVertex(Sequence(Q5 + R));
    ag::Vertex &B1 = graph.addVertex(Sequence(p_tail + Q5 + r_head));
    ag::Vertex &B2 = graph.addVertex(Sequence(p_tail + Q6 + r_head));
    ag::Edge &s_b1 = graph.addEdge(S, B1, Sequence(P + Q5 + r_head));
    ag::Edge &b1_f = graph.addEdge(B1, F, Sequence(p_tail + Q5 + R));
    graph.addEdge(S, B2, Sequence(P + Q6 + r_head));
    graph.addEdge(B2, F, Sequence(p_tail + Q6 + R));

    ag::GraphPath read(S);
    read += s_b1;
    read += b1_f;
    ASSERT_EQ(read.Seq().str(), P + Q5 + R);
    ASSERT_EQ(F.size() - read.truncLen(), 20u);

    ag::AlignedSearchParams params;
    params.divergence = {10, 0};
    bool gave_up = true;
    const std::vector<ag::AlignedAlternative> alternatives = ag::FindAlignedBulgeAlternatives(
            read, 10, [](const ag::Edge &) { return true; }, params, &gave_up);
    EXPECT_FALSE(gave_up);
    ASSERT_EQ(alternatives.size(), 1u);
    EXPECT_EQ(alternatives[0].cost, 4u);
    EXPECT_EQ(alternatives[0].path.Seq().str(), P + Q6 + R);
    EXPECT_TRUE(&alternatives[0].path.getStart() == &S);
    EXPECT_TRUE(&alternatives[0].path.getFinish() == &F);
}
