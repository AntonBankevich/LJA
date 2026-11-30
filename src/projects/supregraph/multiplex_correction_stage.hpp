#pragma once

#include "parallel_multiplexer.hpp"
#include "multiplexing_stage.hpp"
#include "read_storage.hpp"
#include "decision_rules.hpp"
#include <common/pipeline_tools.hpp>
#include <dbg/dbg_read_alignment_storage.hpp>
#include <error_correction/reliable_path_correction.hpp>
#include <error_correction/vertex_reliable_fillers.hpp>
#include <vector>

namespace spg {

//    Combines multiplexing and ReliablePathCorrector-based error correction on a Supregraph: cores
//    are multiplexed in parallel (ParallelMultiplexer; within a pass in no particular size order)
//    under a progressively loosened size threshold, with a correction pass run between
//    threshold steps. Multiplexing untangles reads so later correction passes see better sample
//    coverage statistics, and correction cleans reads so later, larger cores get
//    better-supported resolution judgements.
//    Before each correction pass, VertexCoverageReliableFiller re-derives the VertexReliability
//    marker from each vertex's current SPG coverage (see spg::CoverageTracker), since both the
//    graph topology and the coverage estimates keep changing as multiplexing proceeds.
//    Threshold schedule: initial_core_length, +step, +step, ... up to (and including) max_core_length,
//    followed by one final unrestricted pass.
//    Divergence schedule: correction pass i of n accepts alternatives within divergence_base + rate_i * L
//    of a read part of length L, rate_i going geometrically from initial_divergence_rate (first pass) to
//    final_divergence_rate (last pass): reads of low quality are only corrected late, when the graph
//    offers fewer branches to choose from.
//    Finally estimates multiplicities of long vertices (ag::LongVertexMultiplicities): dir/multiplicities.tsv and Mult
//    labels in supregraph_final.dot.
//    watch_sequences ("none" or a FASTA file), debug only: logs when the reference path loses a vertex inside one of
//    these sequences (see DLLCoverageWatch).
    std::unordered_map<std::string, std::experimental::filesystem::path>
    RunMultiplexingAndCorrection(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                    size_t k, size_t w, const io::Library &graph_gfa, const io::Library &reads_files,
                    const io::Library &extra_reads_files, const io::Library &paths,
                    size_t initial_core_length, size_t max_core_length, size_t core_length_step,
                    double vertex_coverage_threshold, size_t divergence_base, double initial_divergence_rate,
                    double final_divergence_rate, const ag::MultiplicityParams &multiplicity_params,
                    const std::string &watch_sequences, bool debug);

    class MultiplexAndCorrectionPhase : public Stage {
    public:
        MultiplexAndCorrectionPhase();

    protected:
        std::unordered_map<std::string, std::experimental::filesystem::path>
        innerRun(logging::Logger &logger, size_t threads,
                 const std::experimental::filesystem::path &dir, bool debug,
                 const AlgorithmParameterValues &parameterValues,
                 const std::unordered_map<std::string, io::Library> &input) override;
    };
}
