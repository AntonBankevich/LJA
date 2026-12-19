#include "vertex_reliable_fillers.hpp"

namespace ag {
    size_t VertexCoverageReliableFiller::normalizeReliability(AssemblyGraph &graph) const {
        size_t res = 0;
        std::vector<ag::EdgeId> eids = oneline::map(graph.edgesUnique().begin(), graph.edgesUnique().end(), IdTransformer<Edge>());
        for (EdgeId &eid : eids) {if (eid->isPrefix()) eid=eid->rc().getId();}
        std::sort(eids.begin(), eids.end(), [](EdgeId a, EdgeId b) { return a->fullSize() > b->fullSize(); });
        for (EdgeId &eid : eids) {
            if (eid->isSuffix() && eid->getStart().reliability == VertexReliability::reliable) {
                if (eid->getFinish().reliability != VertexReliability::reliable)
                    res++;
                eid->getFinish().reliability = eid->getFinish().rc().reliability =  VertexReliability::reliable;
            }
        }
        return res;
    }

    size_t VertexCoverageReliableFiller::fill(AssemblyGraph &graph) const {
        size_t cnt = 0;
        for (Vertex &v: graph.vertices()) {
            if (!v.hasCoverageInfo())
                v.reliability = VertexReliability::unknown;
            else if (v.getSPGCoverage() < threshold)
                v.reliability = VertexReliability::unreliable;
            else {
                v.reliability = VertexReliability::reliable;
                if (v.isCanonical())
                    ++cnt;
            }
        }
        cnt += normalizeReliability(graph);
        return cnt;
    }

    size_t VertexCoverageReliableFiller::refill(AssemblyGraph &graph) const {
        for (Vertex &v: graph.vertices())
            v.reliability = VertexReliability::unknown;
        return fill(graph);
    }

    size_t MultiplicityReliableFiller::loggedRefill(logging::Logger &logger, AssemblyGraph &graph) const {
        logger.info() << "Filling reliable vertices from multiplicities" << std::endl;
        coverage_filler.refill(graph);
        const std::unordered_set<const Vertex *> trusted = shorts.trustedVertices(delta);
        size_t long_reliable = 0, long_unreliable = 0, short_reliable = 0, short_unreliable = 0, cyclic = 0;
        for (Vertex &v : graph.vertices()) {
            if (const MultiplicityEstimate *est = longs.get(v)) {
                if (est->multiplicity > 0) {
                    v.reliability = VertexReliability::reliable;
                    long_reliable += v.isCanonical();
                } else if (believe_all) {
                    v.reliability = VertexReliability::unreliable;
                    long_unreliable += v.isCanonical();
                }
                continue;
            }
            const ShortVertexEstimate *est = shorts.get(v);
            if (est == nullptr)
                continue;
            if (!believe_all && trusted.count(&v) == 0) {
                cyclic += v.isCanonical();
                continue;
            }
            v.reliability = est->multiplicity > 0 ? VertexReliability::reliable : VertexReliability::unreliable;
            (est->multiplicity > 0 ? short_reliable : short_unreliable) += v.isCanonical();
        }
        const size_t normalized = coverage_filler.normalizeReliability(graph);
        size_t reliable = 0;
        for (Vertex &v : graph.vertices())
            reliable += v.isCanonical() && v.reliability == VertexReliability::reliable;
        logger.info() << "Marked from multiplicities: " << long_reliable << " long vertices reliable and "
                      << long_unreliable << " unreliable, "
                      << short_reliable << " trusted short vertices reliable and " << short_unreliable
                      << " unreliable; " << cyclic << " untrusted short vertices (on cycles) keep their coverage marks; "
                      << normalized << " suffixes of reliable vertices made reliable; " << reliable
                      << " reliable vertices in total" << std::endl;
        return reliable;
    }

    size_t VertexCoverageReliableFiller::loggedRefill(logging::Logger &logger, AssemblyGraph &graph) const {
        logger.info() << "Running VertexCoverageReliableFiller" << std::endl;
        size_t res = refill(graph);
        logger.info() << "Marked " << res << " vertices as reliable" << std::endl;
        return res;
    }
}
