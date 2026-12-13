#pragma once

#include "assembly_graph/assembly_graph_base.hpp"
#include "common/logging.hpp"
#include <experimental/filesystem>
#include <string>
#include <vector>

//    Contigs as paths of the final graph, and the assignment of reads to them from their graph paths.
namespace polishing {
//    A path of the graph polished as one contig. Its compressed sequence is the label of the path.
    struct ContigPath {
        std::string name;
        std::vector<ag::VertexId> vertices;
//        edges[i] goes from vertices[i] to vertices[i + 1].
        std::vector<ag::EdgeId> edges;

        ContigPath RC() const;
        bool isSelfRC() const;
        Sequence seq() const;
//        The position in seq() of the start of every vertex.
        std::vector<size_t> vertexStarts() const;
    };

//    Where a repeat junction R goes in the layout: +1 if it is prepended to the contigs of its successors, -1 if it
//    is appended to the contigs of its predecessors, 0 if it is not absorbed and gets a contig of its own.
//    R is absorbed if it has in- and out-degree at least 2, is shorter than max_absorbed and is not self-rc. The side
//    with more neighbours wins, then the one with longer neighbours in total, then the successors if R is canonical.
//    A side is only taken if each of its neighbours connects to R alone (the neighbours of R.rc on the same side have
//    the other degree 1), which the supregraph guarantees anyway. The choice for R.rc is always the opposite of R's.
    int AbsorptionSide(ag::Vertex &r, size_t max_absorbed);

//    One contig per pair {v, v.rc} of vertices that are not absorbed (see AbsorptionSide), on the canonical one:
//    v with the absorbed repeats right before and after it, if any. Two repeat junctions are never adjacent, so these
//    are all contigs and every vertex lies on one. A contig is named by the inner id of its v.
    std::vector<ContigPath> LayoutContigPaths(logging::Logger &logger, ag::AssemblyGraph &graph, size_t max_absorbed);

//    Translates the read paths of read_paths (format of spg::PrintReadPaths) into read alignments to contigs in the
//    format polishing reads ("read_id read_from read_to contig contig_from contig_to" per line, half-open, reads in
//    the order of read_paths; contig "-name" stands for the reverse complement with coordinates on it). A read with
//    a path is aligned to a contig wherever one of its vertices lies on the contig (in either orientation) and the
//    read path and the contig path agree on all vertices and edges they share at that offset; it covers the part of
//    the contig its path label overlaps. A read inside a vertex is aligned to every occurrence of every vertex
//    containing it. Read coordinates are on the read's compressed sequence.
    void PrintPathAlignments(logging::Logger &logger, size_t threads, ag::AssemblyGraph &graph,
                             const std::vector<ContigPath> &contigs,
                             const std::experimental::filesystem::path &read_paths,
                             const std::experimental::filesystem::path &alignments);
}
