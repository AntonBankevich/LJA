#pragma once

#include "assembly_graph/assembly_graph.hpp"
#include "assembly_graph/data_structures/read_alignment_storage.hpp"

namespace ag {
//    Invalidates every read whose path lies completely within vertices marked unreliable: all its vertices with sample
//    segments are unreliable (segment-less in-between vertices are ignored), and there is at least one such vertex.
//    These are the reads correction leaves as they are because they touch no reliable vertex to anchor a correction
//    on, e.g. a read inside one branch of a bulge whose other branch was chosen. Unlike ErrorCorrectionEngine, this
//    also handles reads that are a single vertex. Runs its own read correction session; returns the number of
//    invalidated reads.
    size_t InvalidateReadsInsideUnreliable(logging::Logger &logger, size_t threads, AlignedReadStorage &reads);
}
