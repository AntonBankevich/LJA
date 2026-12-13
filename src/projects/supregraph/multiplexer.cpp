#include <assembly_graph/ag_algorithms.hpp>
#include "multiplexer.hpp"

#include "spoa/include/spoa/graph.hpp"

using namespace spg;


Multiplexer::Multiplexer(Supregraph &graph, ag::AlignedReadStorage &reads, DecisionRule &rule, size_t max_core_length) :
                            graph(graph), reads(reads), rule(rule), max_core_length(max_core_length) {
    reset();
}
// std::vector<VertexId> Multiplexer::flipRepeat(logging::Logger &logger, size_t threads, Vertex &vertex) {
//     VERIFY(vertex.isOuter());
//     if (vertex.incFrontVertex().outDeg() == 1 && vertex.frontVertex().inDeg() == 1 &&
//         vertex.incFrontVertex().inDeg() != 1 && vertex.frontVertex().outDeg() != 1) {
//         if (rule.judgeFlip(vertex)) {
//             std::vector<VertexId> res;
//             ag::VertexResolutionResult res1 = graph.resolveVertex(vertex, VertexResolutionPlan::SimplePlan(vertex.incFrontVertex()));
//             for (Vertex &new_vertex: res1.newVertices()) {res.emplace_back(new_vertex.getId());}
//             if (vertex != vertex.rc()) {
//                 ag::VertexResolutionResult res2 = graph.resolveVertex(vertex, VertexResolutionPlan::SimplePlan(vertex.frontVertex()));
//                 for (Vertex &new_vertex: res2.newVertices()) {res.emplace_back(new_vertex.getId());}
//             }
//             pushCore(vertex);
//             return res;
//         }
//     } else {
//         pushCore(vertex.incFrontVertex());
//         pushCore(vertex.frontVertex());
//     }
//     return {};
// }

std::vector<VertexId> Multiplexer::multiplex(logging::Logger &logger, size_t threads, Vertex &vertex) {
//            VERIFY(vertex.inDeg() > 1 && vertex.outDeg() > 1);
    if (vertex.marked())
        return {};
    logger.trace() << "Premultiplexing " << vertex.getId() << " " << vertex.inDeg() << " " << vertex.outDeg() << " " << vertex.isCore() << std::endl;
    if(!vertex.isCore()) {
        if (vertex.isOuter()) {
            ag::GraphPath path = vertex;
            path.push_front(vertex.incFront());
            path += vertex.front();
            if (path.getStart().inDeg() > 1 && path.getStart().outDeg() == 1 && path.getFinish().outDeg() > 1 && path.getFinish().inDeg() == 1) {
                if (rule.judgeFlip(path)) {
                    graph.resolveVertex(path.getStart(), VertexResolutionPlan::SimplePlan(path.getStart()));
                    if (vertex != vertex.rc())
                        graph.resolveVertex(path.getFinish(), VertexResolutionPlan::SimplePlan(path.getFinish()));
                }
            }
        }
    }
//    Any many-in-many-out vertex is judged, whatever its edges' prefix/suffix structure (resolveVertex extends them).
    if (vertex.inDeg() < 2 || vertex.outDeg() < 2)
        return {};
    logger.trace() << "Multiplexing vertex " << vertex.getId() << std::endl;
    VertexResolutionPlan rr = rule.judge(vertex);
    logger.trace() << "Judgement: " << rr << std::endl;
    if (vertex.inDeg() + vertex.outDeg() == 1 || !rr.empty()) {
        logger.trace() << "Starting to resolve" << std::endl;
        for (auto it: rr.connectionsUnique()) {
            logger.trace() << it.incoming().getId() << " " << it.outgoing().getId() << std::endl;
        }
        ag::VertexResolutionResult vrres = graph.resolveVertex(vertex, rr);
        std::vector<VertexId> candidates;
        std::vector<VertexId> res;
//        Vertices whose edge into (out of) the core was in no pair hang there now: they are cut as the rule judges.
        for (const HangingCutTask &task : CollectHangingCuts(vrres.hangingVertices())) {
            Vertex &v = *task.vertex;
            const std::pair<size_t, size_t> cuts = rule.judgeCuts(reads, v, task.start, task.end);
            Vertex &cut = graph.cutHangingVertex(v, cuts.first, cuts.second);
            logger.trace() << "Cut hanging vertex " << v.getId() << " by " << cuts.first << " and " << cuts.second
                           << " into " << cut.getId() << std::endl;
            pushToMerge(cut);
        }
        for (Vertex &new_vertex: vrres.newVertices()) {
            res.emplace_back(new_vertex.getId());
            logger.trace() << "Push merge " << new_vertex.getId() << std::endl;
            pushToMerge(new_vertex);
        }
//        The core's neighbours got new edges (direct edges, edges to the new vertices); merging them pushes the result
//        for multiplexing, since a neighbour may have become a fork.
        for (const auto &it : vrres.newEdges()) {
            pushToMerge(it.first->getStart());
            pushToMerge(it.first->getFinish());
        }
        for (Vertex &new_vertex: vrres.newVertices()) {
            pushToMerge(new_vertex.incFrontVertex());
            pushToMerge(new_vertex.frontVertex());
        }
        logger.trace() << "Result: " << res << std::endl;
        return std::move(res);
    } else {
        logger.trace() << "Could not resolve" << std::endl;
        return {};
    }
}

std::vector<VertexId> Multiplexer::merge(logging::Logger &logger, size_t threads, Vertex &vertex) {
//            VERIFY(vertex.inDeg() > 1 && vertex.outDeg() > 1);
    if(vertex.marked())
        return {};
    logger.trace() << "Processing vertex " << vertex.getId() << std::endl;
    Vertex &res = MergeUnbranching(logger, graph, vertex);
    logger.trace() << "Push core" << res << std::endl;
    pushToMultiplex(res);
    // Vertex &res = path.getStart().isJunction() ? graph.mergePath(path) : graph.mergeLoop(path);
    return {res.getId()};
}

std::vector<VertexId> Multiplexer::process(logging::Logger &logger, size_t threads) {
    if (!merge_queue.empty()) {
        Vertex &next = *merge_queue.back();
        merge_queue.pop_back();
        return merge(logger, threads, next);
    }
    if (!core_queue.empty()) {
        return multiplex(logger, threads, popCore());
    }
    VERIFY(false);
    return {};
}

void Multiplexer::fullMultiplex(logging::Logger &logger, size_t threads) {
    while(!finished()) {
        process(logger, threads);
    }
    graph.removeMarked();
}

Vertex &Multiplexer::popCore() {
    Vertex &res = *core_queue.begin()->second;
    core_queue.erase(core_queue.begin());
    return res;
}

void Multiplexer::reset() {
    core_queue.clear();
    merge_queue.clear();
    for(Vertex &v : graph.verticesUnique()) {
        VERIFY(v.isCanonical());
        if (!v.isJunction())
            pushToMerge(v);
        else
            pushToMultiplex(v);
    }
}

void Multiplexer::pushToMerge(Vertex &vertex) {merge_queue.emplace_back(vertex.getId());}

void Multiplexer::pushToMultiplex(Vertex &vertex) {
    if (vertex.inDeg() > 1 && vertex.outDeg() > 1)
        core_queue.emplace(vertex.size(), vertex.getCanonical().getId());
}
