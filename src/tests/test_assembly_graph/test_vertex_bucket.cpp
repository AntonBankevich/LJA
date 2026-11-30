// VertexBucket: vertices created through subbuckets in any order end up in the graph sorted by id, with the ids of
// their subbuckets; while a bucket is taken the graph accepts no other new vertices and removes no marked ones.

#include "gtest/gtest.h"
#include "random_graph_utils.hpp"
#include "assembly_graph/assembly_graph.hpp"
#include <omp.h>
#include <sstream>

using namespace ag_test;

namespace {
//    A sequence of length len from the number x, different for different x.
    Sequence NumberedSequence(size_t x, size_t len) {
        std::string s(len, 'A');
        for (size_t i = 0; i < len && x > 0; i++, x /= 4)
            s[i] = "ACGT"[x % 4];
        return Sequence(s);
    }
}

TEST(VertexBucket, ParallelCreationKeepsGraphSorted) {
    ag::AssemblyGraph graph(5);
    graph.addVertex(NumberedSequence(1000000, 15));
    const size_t subbuckets = 500;
    const size_t subbucket_size = 3;
    ag::VertexBucket bucket = graph.takeVertexBucket(subbuckets, subbucket_size);
    std::vector<std::vector<ag::VertexId>> created(subbuckets);
    omp_set_num_threads(8);
//    Subbuckets filled in reverse order, each by one thread, with 0 to 3 vertices.
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t r = 0; r < subbuckets; r++) {
        const size_t i = subbuckets - 1 - r;
        for (size_t j = 0; j < i % (subbucket_size + 1); j++)
            created[i].push_back(graph.addVertex(NumberedSequence(i * 10 + j, 15), {}, bucket[i]).getId());
    }
    bucket.release(8);
    EXPECT_EQ(bucket.size(), 0u);
    std::stringstream ss;
    EXPECT_TRUE(graph.checkConsistency(ss)) << ss.str();
    const ag::Vertex::id_type first = 2;
    for (size_t i = 0; i < subbuckets; i++)
        for (size_t j = 0; j < created[i].size(); j++)
            EXPECT_EQ(std::abs(created[i][j].innerId()), first + ag::Vertex::id_type(i * subbucket_size + j));
//    After the release, vertices are added to the graph as usual, after the whole bucket.
    ag::Vertex &after = graph.addVertex(NumberedSequence(2000000, 15));
    EXPECT_EQ(std::abs(after.getInnerId()), first + ag::Vertex::id_type(subbuckets * subbucket_size));
    EXPECT_TRUE(graph.checkConsistency(ss)) << ss.str();
}

TEST(VertexBucketDeathTest, NoOtherChangesWhileTaken) {
    ag::AssemblyGraph graph(5);
    ag::VertexBucket bucket = graph.takeVertexBucket(2, 1);
    EXPECT_DEATH(graph.addVertex(NumberedSequence(1, 15)), "");
    EXPECT_DEATH(graph.removeMarked(), "");
    EXPECT_DEATH(graph.takeVertexBucket(1, 1), "");
    graph.addVertex(NumberedSequence(2, 15), {}, bucket[0]);
    EXPECT_DEATH(graph.addVertex(NumberedSequence(3, 15), {}, bucket[0]), "");
    bucket.release(1);
}
