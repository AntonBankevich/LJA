// Sequence::operator+ copies words instead of going through strings, and operator== compares words: the results must
// be the same as for the strings, for forward and reverse-complement views at any offset, including word-aligned ones
// (memcpy).

#include "gtest/gtest.h"
#include "random_graph_utils.hpp"
#include "sequences/sequence.hpp"
#include <random>

using namespace ag_test;

namespace {
//    A random view of buf: a subsequence of random bounds, reverse complemented half of the time.
    Sequence RandomView(const Sequence &buf, std::mt19937 &rng, bool aligned) {
        const size_t len = rng() % 150;
        size_t from = rng() % (buf.size() - len + 1);
        if (aligned)
            from -= from % 32;
        Sequence res = buf.Subseq(from, from + len);
        return rng() % 2 ? !res : res;
    }
}

TEST(SequenceConcat, MatchesStringConcatenation) {
    std::mt19937 rng(7);
    for (size_t trial = 0; trial < 20000; trial++) {
        const Sequence a_buf(RandomGenome(400, 2 * trial + 1));
        const Sequence b_buf(RandomGenome(400, 2 * trial + 2));
        const bool aligned = trial % 3 == 0;
        const Sequence a = RandomView(a_buf, rng, aligned);
        const Sequence b = RandomView(b_buf, rng, aligned);
        const Sequence sum = a + b;
        ASSERT_EQ(sum.str(), a.str() + b.str()) << "trial " << trial;
        ASSERT_EQ(sum, Sequence(a.str() + b.str())) << "trial " << trial;
        ASSERT_EQ((!sum).str(), (!b).str() + (!a).str()) << "trial " << trial;
    }
}

// Equal contents in different buffers, orientations and offsets compare equal; anything else as the strings do.
TEST(SequenceEquality, MatchesStringEquality) {
    std::mt19937 rng(11);
    for (size_t trial = 0; trial < 20000; trial++) {
        const Sequence buf(RandomGenome(400, trial + 1));
        const Sequence a = RandomView(buf, rng, trial % 3 == 0);
//        The same contents in a fresh buffer, inside a longer one at a random offset, and as the rc of its rc.
        const std::string s = a.str();
        const size_t pad = rng() % 70;
        const Sequence padded(RandomGenome(pad, trial + 7).substr(0, pad) + s + "ACGT");
        const Sequence copies[] = {Sequence(s), padded.Subseq(pad, pad + s.size()), !Sequence((!a).str())};
        for (const Sequence &c : copies) {
            ASSERT_TRUE(a == c) << "trial " << trial;
            ASSERT_TRUE(c == a) << "trial " << trial;
        }
        const Sequence b = RandomView(buf, rng, trial % 3 == 1);
        ASSERT_EQ(a == b, s == b.str()) << "trial " << trial;
//        One nucleotide changed at a random position.
        if (!s.empty()) {
            std::string t = s;
            const size_t pos = rng() % t.size();
            t[pos] = t[pos] == 'A' ? 'C' : 'A';
            ASSERT_FALSE(a == Sequence(t)) << "trial " << trial << " pos " << pos;
            ASSERT_FALSE(!a == !Sequence(t)) << "trial " << trial << " pos " << pos;
        }
    }
}
