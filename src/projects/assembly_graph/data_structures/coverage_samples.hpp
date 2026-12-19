#pragma once
#include "common/double_linked_list.hpp"
#include "common/iterator_utils.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <istream>
#include <ostream>

namespace ag {

//    A sum of real numbers that does not depend on the order of the additions: every added value is rounded once to a
//    multiple of 2^-UNIT_BITS and the multiples are summed as integers (exact up to about 8.8e12). Concurrent and
//    reordered additions, as in reads replayed by several threads, give the same bits. The value converts to double
//    exactly while below 2^33, and a double written with max_digits10 reads back to the same sum.
    class ExactSum {
    public:
        static constexpr int UNIT_BITS = 20;
        ExactSum() = default;
        ExactSum(double value) : units(ToUnits(value)) {} // NOLINT(google-explicit-constructor)
        operator double() const {return double(units) / double(int64_t(1) << UNIT_BITS);} // NOLINT(google-explicit-constructor)
        ExactSum &operator+=(double value) {units += ToUnits(value); return *this;}
        ExactSum &operator+=(const ExactSum &other) {units += other.units; return *this;}
//        For concurrent additions to the same sum.
        void atomicAdd(double value) {__atomic_fetch_add(&units, ToUnits(value), __ATOMIC_RELAXED);}
    private:
        static int64_t ToUnits(double value) {return std::llround(std::ldexp(value, UNIT_BITS));}
        int64_t units = 0;
    };

    inline std::istream &operator>>(std::istream &is, ExactSum &sum) {
        double value;
        if (is >> value)
            sum = ExactSum(value);
        return is;
    }

//    Doubly linked list of records that represent coverage reports for substrings of a vertex.
//    Also stores accumulated weight and average of measurements,
    struct CoverageSamples {
//        Most records are about the substrings of the same size k+1, originating from initial
//        DBG coverage records. Such records are stored in segments of multiple k+1-mers. This
//        type of record is called kpomer. During multiplexing information about individual requests
//        for repeat bridging reads is recorded as resolution type of record..
        enum class SampleType { kpomer, resolution };

//        Sample is a record that stores the coverage of one (resolution) or multiple (kpomer) substrings
//        of a string. To support O(1) unio of lists from different vertices enter and exit shifts are added.
//        True coordinates of samples are derived by iterators.
        struct Sample {
            size_t start = 0;
            size_t finish = 0;
            size_t raw_support = 0;
            __int64_t enter_shift = 0;
            __int64_t exit_shift = 0;
            SampleType type = SampleType::kpomer;
            Sample() = default;
            Sample(size_t start, size_t finish, size_t raw_support, SampleType type)
                : start(start),
                  finish(finish),
                  raw_support(raw_support),
                  type(type) {
            }
        };
        ds::DoublyLinkedList<Sample> samples = {};
        double weight = 0;
//      This integral support value takes into account the bias introduced by difference in segment lengths. An exact
//      sum, so that reads replayed concurrently give the same value whatever their order.
        ExactSum support;
//      This integral support value is a direct sum of all support of all substrings. Useful because if there are
//      n reads passing through the entire vertex, the average support will be exactly n.
        size_t raw_support = 0;

        // Temporary objects created by iterators that store true coordinates of substrings.
        struct SampleView {
            Sample &sample;
            __int64_t shift;
            size_t size() const;
            size_t start() const;
            size_t finish() const;
        };

        bool empty() const {return samples.empty();}
        SampleView front() {return *SampleIterator(samples.forward().begin());}
        SampleView back() {return *SampleIterator(samples.backward().begin());}

//        Bidirectional iterator over list of records and computes true coordinates of substrings.
        class SampleIterator {
        private:
            ds::ListPosition<Sample> pos;
            __int64_t acc = 0;
            void enter();
            void leave();
        public:
            using iterator_category = std::forward_iterator_tag;
            using value_type        = SampleView;
            using difference_type   = std::ptrdiff_t;
            using pointer           = Sample*;
            using reference         = SampleView;

            explicit SampleIterator(ds::ListPosition<Sample> position);

            bool operator==(const SampleIterator &other) const;
            bool operator!=(const SampleIterator &other) const;
            SampleIterator &operator++();
            SampleIterator operator++(int);
            reference operator->() const {return **this;}

            SampleView operator*() const;
        };

        IterableStorage<SampleIterator> getSamples();
        IterableStorage<SampleIterator> getRSamples();
//        Whether some sample lies within [lo, hi). A kpomer chunk stands for each of its (k+1)-mers, so it has one within
//        [lo, hi) iff their overlap with the chunk is at least k + 1 long; a resolution sample must be contained.
        bool hasSampleWithin(__int64_t lo, __int64_t hi, size_t k);

        void addKpomerChunk(size_t start, size_t finish, size_t chunk_support, size_t k, double multiplier);
        void addResolutionSample(size_t start, size_t finish, size_t sample_support, double multiplier);

//        Shift coordinates of all substrings by delta.
        CoverageSamples &shift(__int64_t delta);
        CoverageSamples &operator+=(CoverageSamples &&other);
        CoverageSamples &insertFront(CoverageSamples &&other);
    };
}
