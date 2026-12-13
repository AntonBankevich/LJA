#pragma once

#include <common/logging.hpp>
#include "dbg/multi_graph.hpp"
#include "sequences/seqio.hpp"
#include "path_polishing.hpp"

//    Finds homopolymer lengths of the graph. Either every vertex is polished on its own, with corrected reads realigned
//    to the vertices (ReduceAndUncompress, then printAssembly), or contig paths are polished with reads assigned by their
//    graph paths and the vertex sequences are cut out of them (PolishContigPaths, then contigAssembly).
class DecompressingManager {
private:
    ag::AssemblyGraph *g;
    std::experimental::filesystem::path dir;
    size_t min_overlap;
    size_t max_repeat;
    bool debug;
    std::unordered_map<ag::ConstVertexId, Segment<ag::Vertex>> segs;
    std::unordered_map<ag::VertexId, Sequence> uncompressed;
    std::unordered_map<ag::EdgeId, AlignmentForm> overlap_alignment;
    std::vector<polishing::ContigPath> contig_paths;
    std::vector<Sequence> contig_seqs;
public:
    DecompressingManager(ag::AssemblyGraph &assemblyGraph, std::experimental::filesystem::path dir,
                         size_t min_overlap, size_t max_repeat, bool debug) :
        g(&assemblyGraph), dir(dir), min_overlap(min_overlap), max_repeat(max_repeat), debug(debug) {}

    ag::AssemblyGraph &graph() const {return *g;}

    void ReduceAndUncompress(logging::Logger &logger, size_t threads, const io::Library &corrected_reads,
                             const io::Library &reads);

//    Lays out contig paths (polishing::LayoutContigPaths), aligns reads to them through read_paths (format of
//    spg::PrintReadPaths) and polishes every contig path once. A vertex gets the polished sequence of its part of a
//    contig: of its own contig, and for an absorbed repeat junction of the one, among the contigs containing it, with
//    the smallest name.
    void PolishContigPaths(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &read_paths,
                           const io::Library &reads, size_t max_absorbed);

    void printReduction(std::experimental::filesystem::path path) const;

    void calculateOverlaps(logging::Logger &logger, size_t threads);

    void printUncompressedGraph(logging::Logger &logger, size_t threads, std::experimental::filesystem::path path);
//    The assembly, longest contig first; both need calculateOverlaps. A contig starting right after a branching vertex
//    loses its overlap with it, and symmetrically at its end. Contigs not longer than these cuts plus 5000 are dropped,
//    as are single core vertices of size min_overlap. printAssembly gives the vertices of ReduceAndUncompress,
//    contigAssembly the contig paths of PolishContigPaths.
    std::vector<Contig> printAssembly() const;
    std::vector<Contig> contigAssembly() const;

private:
//    A polished sequence spelling a path from first to last.
    struct AssemblyPiece {
        Sequence seq;
        std::string name;
        const ag::Vertex *first;
        const ag::Vertex *last;
    };
    std::vector<Contig> trimmedAssembly(const std::vector<AssemblyPiece> &pieces) const;
};

// void printUncompressedResults(logging::Logger &logger, size_t threads, multigraph::MultiGraph &graph,
//                               const std::unordered_map<ag::VertexId, Segment<ag::Vertex>> &segs,
//                               const std::unordered_map<ag::VertexId , Sequence> &uncompressed_results,
//                               const std::experimental::filesystem::path &out_dir, bool debug);