#pragma once

#include "supregraph.hpp"
#include "multiplexing_stage.hpp"
#include "unique_vertex_storage.hpp"
#include "coverage_tracker.hpp"
#include "path_spy.hpp"
#include "dbg/dbg_read_alignment_storage.hpp"
#include "assembly_graph/dll_path_storage.hpp"
#include "common/logging.hpp"
#include <experimental/filesystem>

namespace spg {
//    Saving and restoring the supregraph with everything that listens to it, at any moment of repeat resolution between
//    graph operations. A state is a directory with one file per structure:
//      graph.gfa            the graph with vertex/edge ids and edge virtual types (Printer::printDirectGFA)
//      sample_segments.txt  every vertex's sample segments and support (SampleSegmentTracker::save)
//      influence.txt        the set influence markers (InfluenceTracker::save); states without it load with centres
//      reads.aln            read paths, legacy ones included (AlignedReadStorage::Save)
//      unique_vertices.txt  UniqueVertexStorage::save
//      coverage_tracker.txt CoverageTracker::save
//      paths.txt            the tracked contig paths (DLLAlignmentStorage::save), empty if none are tracked
//      old_vertices.txt     the deleted vertices reads lying inside a single vertex still start in, with the living
//                           vertices containing them (OldVertexTracker::save), for the final read alignments
//    Not saved: k and the SuffixTracker parameters (given again on load), edge codes (reset before saving and on load),
//    the SuffixTracker (rebuilt from the reads by trackSuffixes), loggers and path drawing (attach new ones).
    namespace state_files {
        const std::string graph = "graph.gfa";
        const std::string sample_segments = "sample_segments.txt";
        const std::string influence = "influence.txt";
        const std::string reads = "reads.aln";
        const std::string unique_vertices = "unique_vertices.txt";
        const std::string coverage_tracker = "coverage_tracker.txt";
        const std::string paths = "paths.txt";
        const std::string old_vertices = "old_vertices.txt";
    }

//    Resets the edge codes (through every listener, so reads and suffix records follow) and writes the state to dir.
//    Only between graph operations: no pending read corrections and no vertices marked for deletion.
    void SaveSupregraphState(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                             Supregraph &spg, dbg::DBGAlignedReadStorage &storage, ag::DLLAlignmentStorage &paths,
                             UniqueVertexStorage &unique_storage, const CoverageTracker &coverage,
                             const OldVertexTracker &vertex_tracker);

//    Loads the graph (with its sample segments and reset edge codes), the reads and the contig paths of a saved state.
//    The path storage is detached if the state tracks no paths. The rest of the contract is the caller's, in this
//    order: UniqueVertexStorage(spg, dir / state_files::unique_vertices, threshold), an OldVertexTracker attached to
//    spg followed by its load(dir / state_files::old_vertices), CoverageTracker(spg, storage,
//    dir / state_files::coverage_tracker), then storage.trackSuffixes(...).
    SupregraphFromRawInput
    LoadSupregraphState(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                        size_t k);
}
