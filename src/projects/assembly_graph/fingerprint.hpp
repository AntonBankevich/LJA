#pragma once

#include "assembly_graph.hpp"
#include "data_structures/read_alignment_storage.hpp"
#include <common/logging.hpp>
#include <cstdint>
#include <string>

namespace ag {
//    Debug aid for reproducibility: hashes of a graph and its reads that two runs on the same input must share.
//    content: vertex labels and flags, edges by the labels of their ends and their own sequence and type; independent
//    of ids, addresses and every order. coverage: the exact bits of every vertex's coverage sums, its influence span and
//    its reliability mark, by label. reads: every read by its id, by the labels of its first and last vertex, its length and its cuts.
//    order: the vertex list (ids and labels) and every vertex's outgoing edges in their stored order; it may differ
//    between runs with equal content, and then everything that breaks ties by that order may decide differently.
//    read_records: every vertex's record of outgoing reads as a set, by label. The order inside a record is unspecified
//    (parallel phases append in thread order) and nothing depends on it, so it is not hashed.
    struct StateFingerprint {
        uint64_t content = 0;
        uint64_t coverage = 0;
        uint64_t reads = 0;
        uint64_t order = 0;
        uint64_t read_records = 0;
        size_t vertices = 0;
        size_t edges = 0;
        size_t valid_reads = 0;
        std::string str() const;
    };

    StateFingerprint Fingerprint(size_t threads, const AssemblyGraph &graph, const AlignedReadStorage *reads);

//    Logs the fingerprint at info level as "Fingerprint <where>: ...", for runs to be compared line by line.
    void LogFingerprint(logging::Logger &logger, size_t threads, const std::string &where, const AssemblyGraph &graph,
                        const AlignedReadStorage *reads);
}
