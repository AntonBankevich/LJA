#include "covered_subpath_correction.hpp"

namespace ag {
    std::string CoveredSubpathCorrector::correctRead(const std::string &name, GraphPath &read_path) {
        const size_t length = read_path.len();
        total_length += length;
        bool found = false;
        size_t best_length = 0;
        PathPosition best_from = read_path.firstPosition();
        PathPosition best_to = read_path.firstPosition();
        bool in_run = false;
        PathPosition run_from = read_path.firstPosition();
        PathPosition run_to = read_path.firstPosition();
        auto closeRun = [&]() {
            if (!in_run)
                return;
            const size_t run_length = read_path.subPath(run_from, run_to).len();
            if (!found || run_length > best_length) {
                found = true;
                best_length = run_length;
                best_from = run_from;
                best_to = run_to;
            }
            in_run = false;
        };
        for (PathPosition pos = read_path.firstPosition(); pos != read_path.endPosition(); ++pos) {
            const Vertex &v = pos.getVertex();
            if (!v.hasCoverageInfo())
                continue;
            if (v.getRawSPGCoverage() > min_coverage) {
                if (!in_run)
                    run_from = pos;
                in_run = true;
                run_to = pos;
            } else {
                closeRun();
            }
        }
        closeRun();
        if (!found) {
            invalidated += 1;
            removed_length += length;
            read_path = GraphPath();
            return "invalidated";
        }
        if (best_from == read_path.firstPosition() && best_to == read_path.lastPosition())
            return "";
        trimmed += 1;
        removed_length += length - best_length;
        read_path = read_path.subPath(best_from, best_to);
        return "trimmed";
    }

    void CoveredSubpathCorrector::finish(logging::Logger &logger) {
        logger.info() << getName() << ": " << trimmed << " reads trimmed to their longest sub-path of coverage above "
                      << min_coverage << ", " << invalidated << " reads without such a vertex invalidated; "
                      << removed_length / 1000 << " kb of " << total_length / 1000 << " kb of read paths removed"
                      << std::endl;
    }
}
