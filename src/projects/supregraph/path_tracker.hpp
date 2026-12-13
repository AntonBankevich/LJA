#pragma once

#include "unique_vertex_storage.hpp"
#include "assembly_graph/dll_path_storage.hpp"
#include <dbg/dbg_read_alignment_storage.hpp>

namespace spg {

//    Reads sequences from paths, aligns them to spg and registers them with path_tracker
//    (an ag::DLLAlignmentStorage already attached to spg as a listener). Drawing snapshots of
//    the tracked paths as the graph changes is ag::DLLAlignmentStorage's own job now (see
//    startLogging/startDrawing and ag::PathDrawer in dll_path_storage.hpp) -- there is no
//    separate listener class here anymore.
    void PrepareDLLPathTracker(logging::Logger &logger, size_t threads, dbg::SparseDBG &spg, size_t w,
                const io::Library &paths, ag::DLLAlignmentStorage &path_tracker);

//    Debug aid for --paths: at a checkpoint of the pipeline, draws for every tracked path the graph along it into
//    dir/<path name>/<index>_<checkpoint>.dot -- the vertices the path runs through (orange, both strands) and the rest
//    of the graph within radius bp of them, at most max_extra vertices besides the path's own. Unlike ag::PathDrawer,
//    which draws a path at every operation touching it and only paths up to 1 Mb, this draws whole paths of any length,
//    once per checkpoint, so the pictures of one path show how its region changes from step to step.
//    Not for parallel regions.
    void DrawPathsAtCheckpoint(const ag::Printer &printer, ag::AssemblyGraph &graph, ag::DLLAlignmentStorage &paths,
                               const std::experimental::filesystem::path &dir, size_t index,
                               const std::string &checkpoint, size_t radius = 20000, size_t max_extra = 300);
}
