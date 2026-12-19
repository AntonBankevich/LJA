#include "parallel_multiplexer.hpp"
#include <assembly_graph/ag_algorithms.hpp>
#include <common/omp_utils.hpp>
#include <functional>

using namespace spg;
using ag::Vertex;
using ag::VertexId;
using ag::ConstVertexId;
using ag::Edge;

namespace {
//    The first nucleotide of the code of an edge leaving a fork (see ParallelMultiplexer::PlanPair), by which
//    Vertex::getOutgoing finds it again. Edges leaving a fork have non-empty codes.
    unsigned char FirstCodeNucleotide(const Edge &edge) {
        VERIFY(!edge.isCodeEmpty());
        return edge.getCode()[0];
    }

//    The vertex and all its neighbours, on both strands.
    std::vector<ConstVertexId> ClosedNeighbourhood(Vertex &vertex) {
        std::vector<ConstVertexId> res = {vertex.getId()};
        for (Vertex &dir : ThisAndRC(vertex))
            for (Edge &edge : dir)
                res.emplace_back(edge.getFinish().getId());
        return res;
    }

//    The size of a resolved core's vertex subbucket: resolveCoreVertex creates at most one vertex per pair of the plan,
//    and vertex degrees are at most 4 (see AssemblyGraph::edges), so a plan has at most 4 * 4 pairs.
    constexpr size_t MAX_RESOLUTION_IDS = 16;

    void Append(std::vector<VertexId> &to, const std::vector<VertexId> &from) {
        to.insert(to.end(), from.begin(), from.end());
    }
}

ParallelMultiplexer::ParallelMultiplexer(Supregraph &graph, ag::AlignedReadStorage &reads, DecisionRule &rule,
                                         size_t max_core_length) :
        graph(graph), reads(reads), rule(rule), max_core_length(max_core_length) {
}

void ParallelMultiplexer::reset() {
    from_graph = true;
    core_candidates.clear();
    waiting_cores.clear();
    merge_candidates.clear();
}

void ParallelMultiplexer::pushToMerge(Vertex &vertex) {merge_candidates.emplace_back(vertex.getCanonical().getId());}

void ParallelMultiplexer::pushToMultiplex(Vertex &vertex) {core_candidates.emplace_back(vertex.getCanonical().getId());}

void ParallelMultiplexer::fillFromGraph(logging::Logger &logger, size_t threads) {
    ParallelRecordCollector<VertexId> merge(threads);
    ParallelRecordCollector<VertexId> cores(threads);
    std::function<void(size_t, Vertex &)> task = [&merge, &cores](size_t, Vertex &v) {
        if (!v.isCanonical())
            return;
        if (v.isJunction())
            cores.add(v.getId());
        else
            merge.add(v.getId());
    };
    processObjects(graph.vertices().begin(), graph.vertices().end(), logger, threads, task);
    Append(merge_candidates, merge.collectUnique());
    Append(core_candidates, cores.collectUnique());
    from_graph = false;
}

std::vector<VertexId> ParallelMultiplexer::takeReadyCores(size_t threads) {
    ParallelRecordCollector<VertexId> ready(threads);
    ParallelRecordCollector<VertexId> waiting(threads);
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < core_candidates.size(); i++) {
        Vertex &v = *core_candidates[i];
        if (v.marked() || v.inDeg() < 2 || v.outDeg() < 2)
            continue;
        if (v.size() <= max_core_length)
            ready.add(core_candidates[i]);
        else
            waiting.add(core_candidates[i]);
    }
    core_candidates.clear();
    Append(waiting_cores, waiting.collectUnique());
    return ready.collectUnique();
}

std::vector<ParallelMultiplexer::CoreTask>
ParallelMultiplexer::judge(logging::Logger &logger, size_t threads, const std::vector<VertexId> &cores) {
    ParallelRecordCollector<CoreTask> judged(threads);
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(dynamic, 10)
    for (size_t i = 0; i < cores.size(); i++) {
        Vertex &core = *cores[i];
        VertexResolutionPlan plan = rule.judge(core);
        if (plan.empty())
            continue;
        CoreTask task = {core.getId(), {}};
        for (const ag::InOutEdgePair &p : plan.connectionsUnique())
            task.pairs.push_back({FirstCodeNucleotide(p.incoming().rc()), FirstCodeNucleotide(p.outgoing()),
                                  p.getSupport()});
        judged.emplace_back(std::move(task));
    }
    std::vector<CoreTask> res = judged.collectUnique();
    logger.trace() << "Rule resolves " << res.size() << " of " << cores.size() << " cores" << std::endl;
    return res;
}

std::vector<ParallelMultiplexer::ExtensionTask>
spg::CollectExtensions(logging::Logger &logger, size_t threads, const std::vector<ParallelMultiplexer::CoreTask> &tasks) {
//    (canonical vertex, forward) for every edge x -> core that is not a suffix edge: x's only outgoing edge, since core
//    has several incoming ones. forward: the extension of the canonical vertex itself, otherwise of its rc. A self-rc x
//    is extended both ways by one extendVertex, so it is always forward.
    omp_set_num_threads(threads);
    ParallelRecordCollector<std::pair<VertexId, bool>> collector(threads);
#pragma omp parallel for schedule(dynamic, 10)
    for (size_t i = 0; i < tasks.size(); i++) {
        for (Vertex &core : ThisAndRC(*tasks[i].core))
            for (Edge &inc : core.incoming()) {
                if (inc.isSuffix())
                    continue;
                Vertex &x = inc.getStart();
                VERIFY(x.outDeg() == 1);
                collector.emplace_back(x.getCanonical().getId(), x.isCanonical());
            }
    }
//    Sorted, so the records of one vertex are adjacent, (x, false) before (x, true); the first record of each vertex
//    makes its task.
    const std::vector<std::pair<VertexId, bool>> all = collector.collectUnique();
    ParallelRecordCollector<ParallelMultiplexer::ExtensionTask> task_collector(threads);
#pragma omp parallel for schedule(static)
    for (size_t j = 0; j < all.size(); j++) {
        if (j > 0 && all[j - 1].first == all[j].first)
            continue;
        ParallelMultiplexer::ExtensionTask task = {all[j].first, false, false};
        for (size_t l = j; l < all.size() && all[l].first == all[j].first; l++)
            (all[l].second ? task.forward : task.backward) = true;
        task_collector.add(task);
    }
    std::vector<ParallelMultiplexer::ExtensionTask> res = task_collector.collectUnique();
    logger.trace() << "Collected " << res.size() << " vertices to extend" << std::endl;
    return res;
}

//    An extension replaces x by v and redirects the edges between x and its neighbours to v, so it touches x and its
//    neighbours. A backward extension after a forward one extends v.rc(): v.rc()'s only outgoing edge is the rc of
//    x's only incoming edge (x has in-degree 1 when it needs a backward extension), so it leaves to the same core.
void ParallelMultiplexer::extendNeighbours(logging::Logger &logger, size_t threads, const std::vector<CoreTask> &tasks) {
    const std::vector<ExtensionTask> extensions = CollectExtensions(logger, threads, tasks);
    if (extensions.empty())
        return;
    std::vector<std::vector<ConstVertexId>> touched(extensions.size());
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(dynamic, 100)
    for (size_t i = 0; i < extensions.size(); i++)
        touched[i] = ClosedNeighbourhood(*extensions[i].vertex);
    const std::vector<std::vector<size_t>> buckets = ag::IndependentTaskBuckets(logger, threads, touched);
//    Each extension creates at most two vertices, through its own subbucket.
    ag::IdVertexBucket vertex_bucket(extensions.size(), 2);
    graph.fillBucket(vertex_bucket);
    logger.trace() << "Extending " << extensions.size() << " vertices in " << buckets.size() << " buckets" << std::endl;
    for (const std::vector<size_t> &bucket : buckets) {
#pragma omp parallel for schedule(dynamic, 10)
        for (size_t b = 0; b < bucket.size(); b++) {
            const size_t i = bucket[b];
            const ExtensionTask &task = extensions[i];
            Vertex *x = &*task.vertex;
            VERIFY(!x->marked());
            if (task.forward) {
                VERIFY(x->outDeg() == 1 && !x->front().isSuffix());
                x = &graph.extendVertexLockFree(x->front(), &vertex_bucket[i]);
            }
            if (task.backward) {
                Vertex &x_rc = x->rc();
                VERIFY(x_rc.outDeg() == 1);
                if (!x_rc.front().isSuffix())
                    graph.extendVertexLockFree(x_rc.front(), &vertex_bucket[i]);
            }
        }
    }
    vertex_bucket.release(threads);
}

std::vector<VertexId>
ParallelMultiplexer::resolveCores(logging::Logger &logger, size_t threads, const std::vector<CoreTask> &tasks) {
    std::vector<std::vector<ConstVertexId>> touched(tasks.size());
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(dynamic, 100)
    for (size_t i = 0; i < tasks.size(); i++) {
        VERIFY(tasks[i].pairs.size() <= MAX_RESOLUTION_IDS);
        touched[i] = ClosedNeighbourhood(*tasks[i].core);
    }
    const std::vector<std::vector<size_t>> buckets = ag::IndependentTaskBuckets(logger, threads, touched);
    ag::IdVertexBucket vertex_bucket(tasks.size(), MAX_RESOLUTION_IDS);
    graph.fillBucket(vertex_bucket);
    logger.trace() << "Resolving " << tasks.size() << " cores in " << buckets.size() << " buckets" << std::endl;
    ParallelRecordCollector<VertexId> to_merge(threads);
    ParallelRecordCollector<std::pair<VertexId, bool>> hanging(threads);
    for (const std::vector<size_t> &bucket : buckets) {
#pragma omp parallel for schedule(dynamic, 10)
        for (size_t b = 0; b < bucket.size(); b++) {
            const size_t i = bucket[b];
            Vertex &core = *tasks[i].core;
            VertexResolutionPlan plan(core);
            for (const PlanPair &p : tasks[i].pairs)
                plan.add(core.rc().getOutgoing(p.in).rc(), core.getOutgoing(p.out), p.support);
            ag::VertexResolutionResult result = graph.resolveCoreVertex(core, plan, &vertex_bucket[i]);
//            The core's neighbours got new edges, and a neighbour may have become a fork once merged.
            for (Vertex &new_vertex : result.newVertices()) {
                to_merge.add(new_vertex.getCanonical().getId());
                to_merge.add(new_vertex.incFrontVertex().getCanonical().getId());
                to_merge.add(new_vertex.frontVertex().getCanonical().getId());
            }
            for (const auto &it : result.newEdges()) {
                to_merge.add(it.first->getStart().getCanonical().getId());
                to_merge.add(it.first->getFinish().getCanonical().getId());
            }
            for (const auto &it : result.hangingVertices())
                hanging.add(it);
        }
    }
    vertex_bucket.release(threads);
    for (VertexId vid : cutHanging(logger, threads, hanging.collect()))
        to_merge.add(vid);
    return to_merge.collectUnique();
}

std::vector<VertexId> ParallelMultiplexer::cutHanging(logging::Logger &logger, size_t threads,
                                                      const std::vector<std::pair<VertexId, bool>> &hanging) {
    const std::vector<HangingCutTask> tasks = CollectHangingCuts(hanging);
    if (tasks.empty())
        return {};
    std::vector<std::pair<size_t, size_t>> cuts(tasks.size());
    std::vector<std::vector<ConstVertexId>> touched(tasks.size());
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(dynamic, 100)
    for (size_t i = 0; i < tasks.size(); i++) {
        Vertex &v = *tasks[i].vertex;
        cuts[i] = rule.judgeCuts(reads, v, tasks[i].start, tasks[i].end);
        touched[i] = ClosedNeighbourhood(v);
    }
    const std::vector<std::vector<size_t>> buckets = ag::IndependentTaskBuckets(logger, threads, touched);
//    Each cut creates one vertex, through its own subbucket.
    ag::IdVertexBucket vertex_bucket(tasks.size(), 1);
    graph.fillBucket(vertex_bucket);
    logger.trace() << "Cutting " << tasks.size() << " hanging vertices in " << buckets.size() << " buckets" << std::endl;
    std::vector<VertexId> res(tasks.size());
    for (const std::vector<size_t> &bucket : buckets) {
#pragma omp parallel for schedule(dynamic, 10)
        for (size_t b = 0; b < bucket.size(); b++) {
            const size_t i = bucket[b];
            Vertex &cut = graph.cutHangingVertexLockFree(*tasks[i].vertex, cuts[i].first, cuts[i].second,
                                                         &vertex_bucket[i]);
            res[i] = cut.getCanonical().getId();
        }
    }
    vertex_bucket.release(threads);
    return res;
}

size_t ParallelMultiplexer::multiplexRound(logging::Logger &logger, size_t threads, const std::vector<VertexId> &cores) {
    const std::vector<CoreTask> tasks = judge(logger, threads, cores);
    if (tasks.empty())
        return 0;
    extendNeighbours(logger, threads, tasks);
    Append(merge_candidates, resolveCores(logger, threads, tasks));
    return tasks.size();
}

void ParallelMultiplexer::mergeRound(logging::Logger &logger, size_t threads) {
//    A junction lies on no unbranching path: it goes on to multiplexing as it is.
    ParallelRecordCollector<VertexId> starts_collector(threads);
    ParallelRecordCollector<VertexId> cores(threads);
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < merge_candidates.size(); i++) {
        Vertex &v = merge_candidates[i]->getCanonical();
        if (v.marked())
            continue;
        if (v.isJunction())
            cores.add(v.getId());
        else
            starts_collector.add(v.getId());
    }
    merge_candidates.clear();
    const std::vector<VertexId> starts = starts_collector.collectUnique();
    const std::vector<ag::GraphPath> paths = UnbranchingPathsThrough(logger, threads, starts);
    const std::vector<VertexId> merged = MergeUnbranchingPaths(logger, threads, graph, paths);
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < merged.size(); i++)
        cores.add(merged[i]->getCanonical().getId());
    Append(core_candidates, cores.collectUnique());
}

void ParallelMultiplexer::fullMultiplex(logging::Logger &logger, size_t threads) {
    if (from_graph)
        fillFromGraph(logger, threads);
    Append(core_candidates, waiting_cores);
    waiting_cores.clear();
    size_t merge_rounds = 0;
    size_t multiplex_rounds = 0;
    size_t judged = 0;
    size_t resolved = 0;
    while (true) {
        if (!merge_candidates.empty()) {
            mergeRound(logger, threads);
            merge_rounds++;
            continue;
        }
        const std::vector<VertexId> ready = takeReadyCores(threads);
        if (ready.empty())
            break;
        judged += ready.size();
        resolved += multiplexRound(logger, threads, ready);
        multiplex_rounds++;
    }
    logger.info() << "Resolved " << resolved << " of " << judged << " judged cores in " << multiplex_rounds
                  << " multiplexing and " << merge_rounds << " merging rounds" << std::endl;
//    Waiting cores removed meanwhile would dangle after removeMarked.
    ParallelRecordCollector<VertexId> alive(threads);
    omp_set_num_threads(threads);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < waiting_cores.size(); i++)
        if (!waiting_cores[i]->marked())
            alive.add(waiting_cores[i]);
    waiting_cores = alive.collectUnique();
    graph.removeMarked();
}
