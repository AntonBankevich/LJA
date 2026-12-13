#pragma once

#include "assembly_graph/vertex_resolution.hpp"
#include "assembly_graph/data_structures/read_alignment_storage.hpp"
#include <utility>
#include <vector>
#include <assembly_graph/visualization.hpp>

namespace spg {
    using ag::VertexResolutionPlan;

//    TODO: enforce the multiplexing contract here, for every rule: reads stored in AlignedReadStorages attached to the
//     graph are never broken by multiplexing, i.e. a plan must contain every (incoming, outgoing) pair some stored read
//     passes through. AlignedReadStorageMaintenance::fireResolveVertex relies on it and does not handle missing pairs.
    class DecisionRule {
        bool checkForkForward(ag::Vertex &v) {
            return v.outDeg() == 1 && v.inDeg() > 1 && (v.frontVertex().outDeg() != 1 ||
                (v.frontVertex().front().isSuffix() && v.frontVertex().frontVertex().outDeg() != 1));
        }
    public:
        DecisionRule() {}
        virtual VertexResolutionPlan judgeNontrivial(ag::Vertex & vertex) = 0;
        virtual VertexResolutionPlan judge(ag::Vertex &v);
        virtual bool judgeFlip(ag::GraphPath path) = 0;
//        How many letters to cut off v's start and end (AssemblyGraph::cutHangingVertex) when a resolution left them
//        hanging (start, end say which). The default cuts each hanging side up to the last read end there: the smallest
//        left (right) cut of the reads starting (ending) in v, nothing if no read touches that side. The cuts are kept
//        within what cutHangingVertex allows: none for a self-rc v or one with an edge to itself or its rc, below the
//        tail of every replaced edge, and leaving at least k letters. Must be safe to call in parallel and must not
//        change the graph.
        virtual std::pair<size_t, size_t> judgeCuts(const ag::AlignedReadStorage &reads, ag::Vertex &v, bool start,
                                                    bool end) const;

        virtual void check() {};// I do not remember what this method is for and there are no implementations. Depricated.

        virtual ~DecisionRule() = default;
    };

}