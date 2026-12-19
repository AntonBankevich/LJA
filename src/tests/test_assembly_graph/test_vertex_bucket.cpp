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
    ag::IdVertexBucket bucket(subbuckets, subbucket_size);
    graph.fillBucket(bucket);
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

//    Two buckets filled at once and released in the opposite order: the later ids arrive first and the earlier ones are
//    merged in front of them.
TEST(VertexBucket, OverlappingBucketsReleasedOutOfOrder) {
    ag::AssemblyGraph graph(5);
    graph.addVertex(NumberedSequence(1000000, 15));
    ag::IdVertexBucket first(3, 2);
    graph.fillBucket(first);
    ag::IdVertexBucket second(2, 2);
    graph.fillBucket(second);
    for (size_t i = 0; i < 3; i++)
        graph.addVertex(NumberedSequence(i, 15), {}, first[i]);
    for (size_t i = 0; i < 2; i++)
        graph.addVertex(NumberedSequence(100 + i, 15), {}, second[i]);
    second.release(2);
    EXPECT_DEATH(graph.addVertex(NumberedSequence(7, 15)), "");
    first.release(2);
    std::stringstream ss;
    EXPECT_TRUE(graph.checkConsistency(ss)) << ss.str();
    EXPECT_EQ(graph.size(), 12u);
    ag::Vertex &after = graph.addVertex(NumberedSequence(2000000, 15));
    EXPECT_EQ(std::abs(after.getInnerId()), 12);
}

//    Saved ids in any order, from several threads: the graph ends up sorted with exactly the saved ids.
TEST(VertexBucket, LoadingKeepsSavedIdsSorted) {
    ag::AssemblyGraph graph(5);
    const size_t n = 2000;
    ag::LoadingVertexBucket bucket(8);
    graph.fillBucket(bucket);
    std::vector<ag::Vertex::id_type> ids(n);
    for (size_t i = 0; i < n; i++)
        ids[i] = ag::Vertex::id_type((i * 7919) % n + 1);
    omp_set_num_threads(8);
#pragma omp parallel for schedule(dynamic, 7)
    for (size_t i = 0; i < n; i++) {
        Sequence seq = NumberedSequence(i, 15);
        if (!seq.isCanonical())
            seq = !seq;
        ag::VertexBucket::Subbucket sub = bucket.single(ids[i]);
        ag::Vertex &v = graph.addVertex(seq, {}, sub);
        EXPECT_EQ(v.getInnerId(), ids[i]);
    }
    bucket.release(8);
    std::stringstream ss;
    EXPECT_TRUE(graph.checkConsistency(ss)) << ss.str();
    ag::Vertex &after = graph.addVertex(NumberedSequence(2000000, 15));
    EXPECT_EQ(std::abs(after.getInnerId()), ag::Vertex::id_type(n + 1));
}

TEST(VertexBucketDeathTest, NoOtherChangesWhileFilled) {
    ag::AssemblyGraph graph(5);
    ag::IdVertexBucket bucket(2, 1);
    graph.fillBucket(bucket);
    EXPECT_DEATH(graph.addVertex(NumberedSequence(1, 15)), "");
    EXPECT_DEATH(graph.removeMarked(), "");
    EXPECT_DEATH(graph.fillBucket(bucket), "");
    graph.addVertex(NumberedSequence(2, 15), {}, bucket[0]);
    EXPECT_DEATH(graph.addVertex(NumberedSequence(3, 15), {}, bucket[0]), "");
    bucket.release(1);
}
