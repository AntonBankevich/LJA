#pragma once

#include "error_correction.hpp"
#include <atomic>

namespace ag {
//    Replaces every read's path with its longest sub-path (by sequence length) whose vertices all have raw coverage
//    (Vertex::getRawSPGCoverage, reads per sample segment) above min_coverage. Vertices without sample segments neither
//    break such a sub-path nor end it: a sub-path starts and ends at vertices with coverage. A sub-path that reaches an
//    end of the read keeps the read's cut there; elsewhere it starts (ends) with the whole vertex, as the read spells
//    it. Reads without any such vertex are invalidated; reads that are a single vertex are left alone (the engine skips
//    them). finish() logs how many reads were trimmed, how much sequence they lost and how many were invalidated.
    class CoveredSubpathCorrector : public AbstractCorrectionAlgorithm {
    public:
        explicit CoveredSubpathCorrector(double min_coverage = 1) :
                AbstractCorrectionAlgorithm("CoveredSubpathCorrector"), min_coverage(min_coverage) {}

//        Sets read_path to the sub-path and returns "trimmed", or sets it to an invalid path and returns "invalidated",
//        or returns "" if the whole path qualifies.
        std::string correctRead(const std::string &name, GraphPath &read_path) override;
        void finish(logging::Logger &logger) override;

    private:
        double min_coverage;
        std::atomic<size_t> trimmed{0};
        std::atomic<size_t> invalidated{0};
        std::atomic<size_t> removed_length{0};
        std::atomic<size_t> total_length{0};
    };
}
