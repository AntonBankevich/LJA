#pragma once

#include <sequences/seqio.hpp>
#include <unordered_map>
#include "common/logging.hpp"

//    A cut between positions pos - 1 and pos of a compressed contig. Polishing replaces dinucleotide regions as a whole,
//    so a cut strictly inside one goes to the region's start, or to its end with snap_right.
struct CompressedCut {
    size_t pos;
    bool snap_right;
};

std::vector<Contig> Polish(logging::Logger &logger, size_t threads,
                                           const std::vector<Contig> &contigs_file,
                                           const std::experimental::filesystem::path &alignments,
                                           const io::Library &reads, size_t dicompress);

//    As above; in addition, for every contig named in cuts, uncompressed_cuts gets the positions of its cuts on the
//    polished sequence, in the same order.
std::vector<Contig> Polish(logging::Logger &logger, size_t threads, const std::vector<Contig> &contigs,
                           const std::experimental::filesystem::path &alignments, const io::Library &reads,
                           size_t dicompress, const std::unordered_map<std::string, std::vector<CompressedCut>> &cuts,
                           std::unordered_map<std::string, std::vector<size_t>> &uncompressed_cuts);
