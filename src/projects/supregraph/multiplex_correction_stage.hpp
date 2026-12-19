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

//    Multiplexing and ReliablePathCorrector-based error correction on a Supregraph, in two stages: the iterative passes
//    (IterativeCorrectionPhase, ending with the supregraph state saved, see SaveSupregraphState) and what follows them
//    (FinalCorrectionPhase, starting from that state). Restarting the pipeline from the second stage resumes right after
//    the passes. Cores are multiplexed in parallel (ParallelMultiplexer; within a pass in no particular size order)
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
//    That ends the first stage. The second one trims what the passes left uncorrected off the reads and multiplexes
//    once more, then runs a correction pass with reliability from multiplicities. After it, short vertices the flow gives one copy are marked
//    unique if adding a copy and removing it both cost at least unique_delta nats or they lie on no cycle of short vertices once the graph
//    is split at long and unique vertices (ShortVertexMultiplicities::uniqueVertices), and multiplexing runs once more: a read pairing one side of a repeat then resolves the other side by elimination
//    (AndreyRule::uniqueHeuristic). After the final merge, simple loops are unrolled by coverage (spg::ResolveLoops).
//    Finally estimates multiplicities of long vertices (ag::LongVertexMultiplicities): dir/multiplicities.tsv and Mult
//    labels in supregraph_final.dot.
//    watch_sequences ("none" or a FASTA file), debug only: logs when the reference path loses a vertex inside one of
//    these sequences (see DLLCoverageWatch).
//    Debug with paths: dir/path_pictures/<path>/ of each stage has the graph along every path of paths at each of its
//    checkpoints (DrawPathsAtCheckpoint). reference (the whole genome) is tracked the same way, labels pictures and
//    gives the true multiplicities; nothing is drawn for it.
//    fingerprints: log ag::StateFingerprint at every checkpoint, for checking that runs with different thread counts or
//    restarts are identical up to ids (tools/claude/2026-12-11_determinism/det_compare.py compares the logs). Separate
//    from debug because debug output is much slower. Costs seconds per checkpoint on whole genomes.
//    operation_log: write dir/operation_log (ag::OperationLog), every graph edit with vertex and edge labels, in parts
//    starting at every checkpoint and between multiplexing, read correction and cleaning, for drawing the history of
//    any place afterwards (scripts/operation_history). Independent of debug.

//    The first stage. Edge codes are reset whenever a pass leaves the graph at most a quarter of its size at the last
//    reset. Returns the saved state ("state", dir/state/graph.gfa: stage outputs are files, the state is its directory) and the median read path length the correction settings
//    derive from ("median_read_path", a file with the number): it can not be recomputed once reads are corrected.
    std::unordered_map<std::string, std::experimental::filesystem::path>
    RunIterativeCorrection(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                           size_t k, size_t w, const io::Library &graph_gfa, const io::Library &reads_files,
                           const io::Library &extra_reads_files, const io::Library &paths,
                           const io::Library &reference,
                           size_t initial_core_length, size_t max_core_length, size_t core_length_step,
                           double vertex_coverage_threshold, size_t divergence_base, double initial_divergence_rate,
                           double final_divergence_rate, const std::string &watch_sequences,
                           bool fingerprints, bool operation_log, bool debug);

//    The second stage, from the outputs of the first. k, vertex_coverage_threshold, divergence_base and
//    final_divergence_rate must be those of the first stage.
//    loop_consistency_check, debug only: check the read storage and its trackers after loop resolution and warn on
//    failure. Single-threaded and very slow on whole genomes (over 14 hours on CHM13), so it can be turned off.
    std::unordered_map<std::string, std::experimental::filesystem::path>
    RunFinalCorrection(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                       size_t k, const std::experimental::filesystem::path &state,
                       const std::experimental::filesystem::path &median_file, double vertex_coverage_threshold,
                       size_t divergence_base, double final_divergence_rate,
                       ag::MultiplicityParams multiplicity_params, double unique_delta,
                       const std::string &watch_sequences, bool loop_consistency_check,
                       bool fingerprints, bool operation_log, bool debug);

    class IterativeCorrectionPhase : public Stage {
    public:
        IterativeCorrectionPhase();

    protected:
        std::unordered_map<std::string, std::experimental::filesystem::path>
        innerRun(logging::Logger &logger, size_t threads,
                 const std::experimental::filesystem::path &dir, bool debug,
                 const AlgorithmParameterValues &parameterValues,
                 const std::unordered_map<std::string, io::Library> &input) override;
    };

    class FinalCorrectionPhase : public Stage {
    public:
        FinalCorrectionPhase();

    protected:
        std::unordered_map<std::string, std::experimental::filesystem::path>
        innerRun(logging::Logger &logger, size_t threads,
                 const std::experimental::filesystem::path &dir, bool debug,
                 const AlgorithmParameterValues &parameterValues,
                 const std::unordered_map<std::string, io::Library> &input) override;
    };
}
