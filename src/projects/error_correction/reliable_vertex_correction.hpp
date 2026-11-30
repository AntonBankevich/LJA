#pragma once

#include "error_correction.hpp"
#include <array>
#include <atomic>
#include <experimental/filesystem>
#include <fstream>
#include <mutex>

namespace ag {
//    What became of a tip or a bulge of a read (see AbstractReliableVertexSplittingCorrectionAlgorithm).
    enum class PartOutcome {
        no_sequence,     // tip with no sequence of the read after its anchor: nothing to correct
        no_alternative,  // the search finished and found nothing within the divergence limit
        search_gave_up,  // the search gave up after its step limit: too many paths to explore
        too_divergent,   // alternatives were found, but even the closest is too far for the tournament
        ambiguous,       // several alternatives, none of them closest by a clear margin
        single,          // corrected: the only alternative
        tournament,      // corrected: the tournament winner among several
        size
    };
    const char *PartOutcomeName(PartOutcome outcome);

//    A correction of a tip or a bulge: the new path (the original if not corrected), the message for the read log (empty
//    if not corrected), the outcome, the number of alternatives found and the two lowest alignment costs among them
//    (size_t(-1) if missing), and the divergence limit of the search.
    struct PartCorrection {
        GraphPath path;
        std::string message;
        PartOutcome outcome;
        size_t alternatives = 0;
        size_t best_cost = size_t(-1);
        size_t second_cost = size_t(-1);
        size_t max_cost = size_t(-1);
    };

//    Splits a read's path into tips and internal segments delimited by vertices marked
//    VertexReliability::reliable (see Vertex::isReliable()), then reassembles the read from
//    per-part corrections returned by the pure virtual methods below. Some other algorithm is
//    expected to have already marked reliable vertices on the graph before this one runs -- this
//    class only consumes the marker, it never inspects DBG- or Supregraph-specific state, so it
//    works unchanged on either graph type.
//
//    Only stretches of the read containing an unreliable vertex are corrected (with the unknown vertices around them up
//    to the nearest reliable ones). It counts, over all reads, the outcome of every tip and bulge, the reads without any
//    reliable vertex (left as they are), and the stretches between reliable vertices that have only unknown vertices
//    (never examined); finish() logs the counts. With setReport, it also writes one line per tip and bulge.
    class AbstractReliableVertexSplittingCorrectionAlgorithm : public ag::AbstractCorrectionAlgorithm {
    public:
        using ag::AbstractCorrectionAlgorithm::AbstractCorrectionAlgorithm;

        std::string correctRead(const std::string &name, ag::GraphPath &read_path) final;
        void finish(logging::Logger &logger) override;

//        Tab-separated: read, part (tip_in, tip_out or bulge), length of the part, outcome, number of alternatives,
//        best and second best alternative cost, divergence limit, first and last vertex of the part, number of
//        unreliable vertices in it.
        void setReport(const std::experimental::filesystem::path &path);

    protected:
//        segment.getStart() and segment.getFinish() are both reliable vertices (possibly the same
//        vertex, if two reliable vertices are adjacent). The returned path must start and finish at
//        exactly the same two vertices as segment.
        virtual PartCorrection correctSegment(const ag::GraphPath &segment) = 0;

//        tip.getStart() is a reliable vertex; tip extends away from it towards a read end that has
//        no further reliable vertex before it. Incoming tips (at the very start of the read) are
//        passed in RC'd form, so tip.getStart() is always the reliable anchor and the tip always
//        extends "forward" from it, regardless of which end of the read it originally came from.
//        The returned path must start at tip.getStart().
        virtual PartCorrection correctTip(const ag::GraphPath &tip) = 0;

    private:
        enum Part { tip_in, tip_out, bulge, parts };
        std::array<std::array<std::atomic<size_t>, size_t(PartOutcome::size)>, parts> outcome_count{};
        std::array<std::array<std::atomic<size_t>, size_t(PartOutcome::size)>, parts> outcome_length{};
        std::atomic<size_t> reads_without_reliable{0};
        std::atomic<size_t> unexamined_stretches{0};
        std::atomic<size_t> reads_with_unexamined{0};
        std::ofstream report;
        std::mutex report_lock;

        void record(const std::string &name, Part part, const GraphPath &original, const PartCorrection &correction);
    };
}
