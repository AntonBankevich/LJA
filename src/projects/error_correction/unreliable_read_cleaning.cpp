#include "unreliable_read_cleaning.hpp"

namespace ag {
    namespace {
        bool insideUnreliable(const GraphPath &path) {
            bool any = false;
            for (PathPosition pos = path.firstPosition(); pos != path.endPosition(); ++pos) {
                const Vertex &v = pos.getVertex();
                if (!v.hasCoverageInfo())
                    continue;
                if (v.reliability != VertexReliability::unreliable)
                    return false;
                any = true;
            }
            return any;
        }
    }

    size_t InvalidateReadsInsideUnreliable(logging::Logger &logger, size_t threads, AlignedReadStorage &reads) {
        omp_set_num_threads(threads);
        ParallelCounter cnt(threads);
        reads.startReadCorrection();
#pragma omp parallel for default(none) schedule(dynamic, 100) shared(reads, cnt)
        for (size_t i = 0; i < reads.size(); i++) {
            AlignedRead &read = reads[i];
//            A legacy path is a read inside a vertex that was deleted: it lies in no live vertex.
            if (!read.valid() || read.getPath().isLegacy())
                continue;
            if (insideUnreliable(read.getPath())) {
                reads.delayedInvalidateRead(read, "InsideUnreliable");
                cnt += 1;
            }
        }
        reads.applyCorrections(logger, threads);
        logger.info() << "Invalidated " << cnt.get() << " reads lying completely within unreliable vertices"
                      << std::endl;
        return cnt.get();
    }
}
