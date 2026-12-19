#include "multiplicity_network.hpp"
#include "common/verify.hpp"
#include <lemon/smart_graph.h>
#include <lemon/network_simplex.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <unordered_map>

using namespace ag;

namespace {
//    Values of the lower convex hull of points (i, values[i]) at every i.
    std::vector<double> LowerConvexHull(const std::vector<double> &values) {
        std::vector<size_t> hull;
        for (size_t i = 0; i < values.size(); i++) {
            while (hull.size() >= 2) {
                size_t a = hull[hull.size() - 2];
                size_t b = hull.back();
//                b is above segment a-i (or on it): drop it
                double cross = (values[b] - values[a]) * double(i - a) - (values[i] - values[a]) * double(b - a);
                if (cross < 0)
                    break;
                hull.pop_back();
            }
            hull.push_back(i);
        }
        std::vector<double> res(values.size());
        for (size_t j = 0; j + 1 < hull.size(); j++) {
            size_t a = hull[j];
            size_t b = hull[j + 1];
            for (size_t i = a; i <= b; i++)
                res[i] = values[a] + (values[b] - values[a]) * double(i - a) / double(b - a);
        }
        res[hull.back()] = values[hull.back()];
        return res;
    }
}

size_t MultiplicityNetwork::addNode() {
    VERIFY(!solved);
    return node_count++;
}

int64_t MultiplicityNetwork::scaled(double cost) const {
    VERIFY(std::isfinite(cost));
    return int64_t(std::llround(cost * cost_scale));
}

size_t MultiplicityNetwork::addArc(size_t from, size_t to, int64_t lower, int64_t upper, int64_t cost, size_t owner) {
    VERIFY(!solved);
    VERIFY(from < node_count && to < node_count);
    arcs.push_back({from, to, lower, upper, cost, owner});
    return arcs.size() - 1;
}

size_t MultiplicityNetwork::addLongArc(size_t from, size_t to, const std::vector<double> &costs,
                                       size_t min_multiplicity) {
    VERIFY(!costs.empty());
    VERIFY(min_multiplicity <= 1);
    std::vector<double> hull = LowerConvexHull(costs);
    size_t id = long_arcs.size();
    LongArc long_arc{from, to, NO_ARC, min_multiplicity, {}};
    std::vector<int64_t> rounded;
    for (double c : hull)
        rounded.push_back(scaled(c));
//    With minimum 0 the cost of multiplicity 0 is a constant left out of the network.
    if (min_multiplicity == 1)
        long_arc.base = addArc(from, to, 1, 1, rounded[0], id);
    for (size_t i = 1; i < rounded.size(); i++)
        long_arc.increments.push_back(addArc(from, to, 0, 1, rounded[i] - rounded[i - 1], id));
    long_arcs.push_back(std::move(long_arc));
    return id;
}

size_t MultiplicityNetwork::addFreeArc(size_t from, size_t to) {
    return addArc(from, to, 0, -1, 0, NO_OWNER);
}

size_t MultiplicityNetwork::addStart(size_t node, double cost) {
    return addArc(S, node, 0, -1, scaled(cost), NO_OWNER);
}

size_t MultiplicityNetwork::addEnd(size_t node, double cost) {
    return addArc(node, T, 0, -1, scaled(cost), NO_OWNER);
}

void MultiplicityNetwork::addFixedStart(size_t node, size_t amount) {
    addArc(S, node, int64_t(amount), int64_t(amount), 0, NO_OWNER);
}

void MultiplicityNetwork::addFixedEnd(size_t node, size_t amount) {
    addArc(node, T, int64_t(amount), int64_t(amount), 0, NO_OWNER);
}

void MultiplicityNetwork::addBoundedStart(size_t node, size_t max_amount) {
    addArc(S, node, 0, int64_t(max_amount), 0, NO_OWNER);
}

void MultiplicityNetwork::addBoundedEnd(size_t node, size_t max_amount) {
    addArc(node, T, 0, int64_t(max_amount), 0, NO_OWNER);
}

bool MultiplicityNetwork::solve() {
    VERIFY(!solved);
//    Every cycle with negative cost passes through a bounded unit arc, so no optimal circulation needs more flow on an
//    arc than all bounded capacities together.
    int64_t big = 1;
    for (const Arc &arc : arcs)
        if (arc.upper >= 0)
            big += arc.upper;
    addArc(T, S, 0, big, 0, NO_OWNER);
    for (Arc &arc : arcs)
        if (arc.upper < 0)
            arc.upper = big;
    solved = true;

    lemon::SmartDigraph g;
    g.reserveNode(int(node_count));
    g.reserveArc(int(arcs.size()));
    std::vector<lemon::SmartDigraph::Node> nodes;
    for (size_t i = 0; i < node_count; i++)
        nodes.push_back(g.addNode());
    std::vector<lemon::SmartDigraph::Arc> lemon_arcs;
    for (const Arc &arc : arcs)
        lemon_arcs.push_back(g.addArc(nodes[arc.from], nodes[arc.to]));
    lemon::SmartDigraph::ArcMap<int64_t> lower(g), upper(g), cost(g);
    for (size_t i = 0; i < arcs.size(); i++) {
        lower[lemon_arcs[i]] = arcs[i].lower;
        upper[lemon_arcs[i]] = arcs[i].upper;
        cost[lemon_arcs[i]] = arcs[i].cost;
    }
    lemon::NetworkSimplex<lemon::SmartDigraph, int64_t, int64_t> simplex(g);
    simplex.lowerMap(lower).upperMap(upper).costMap(cost);
    auto status = simplex.run();
    if (status != lemon::NetworkSimplex<lemon::SmartDigraph, int64_t, int64_t>::OPTIMAL)
        return false;
    flows.clear();
    for (const lemon::SmartDigraph::Arc &arc : lemon_arcs)
        flows.push_back(simplex.flow(arc));
    potentials.clear();
    for (const lemon::SmartDigraph::Node &node : nodes)
        potentials.push_back(simplex.potential(node));
    adjacency.assign(node_count, {});
    for (size_t i = 0; i < arcs.size(); i++) {
        adjacency[arcs[i].from].emplace_back(i, true);
        adjacency[arcs[i].to].emplace_back(i, false);
    }
    return true;
}

size_t MultiplicityNetwork::multiplicity(size_t long_arc) const {
    VERIFY(solved && !flows.empty());
    const LongArc &la = long_arcs[long_arc];
    int64_t res = la.base == NO_ARC ? 0 : flows[la.base];
    for (size_t arc : la.increments)
        res += flows[arc];
    return size_t(res);
}

size_t MultiplicityNetwork::flow(size_t arc) const {
    VERIFY(solved && !flows.empty());
    return size_t(flows[arc]);
}

double MultiplicityNetwork::totalCost() const {
    VERIFY(solved && !flows.empty());
    int64_t res = 0;
    for (size_t i = 0; i < arcs.size(); i++)
        res += arcs[i].cost * flows[i];
    return double(res) / cost_scale;
}

double MultiplicityNetwork::changeCost(size_t long_arc, int units, double max_cost) const {
    VERIFY(solved && !flows.empty());
    VERIFY(units != 0);
    const LongArc &la = long_arcs[long_arc];
    const bool increase = units > 0;
//    The circulation as changed by the cycles found so far: changed flows and potentials only.
    std::unordered_map<size_t, int64_t> flow_delta;
    std::unordered_map<size_t, int64_t> potential_delta;
    auto flowOf = [&](size_t a) {
        auto it = flow_delta.find(a);
        return flows[a] + (it == flow_delta.end() ? 0 : it->second);
    };
    auto potentialOf = [&](size_t v) {
        auto it = potential_delta.find(v);
        return potentials[v] + (it == potential_delta.end() ? 0 : it->second);
    };
    auto reduced = [&](size_t a) {return arcs[a].cost + potentialOf(arcs[a].from) - potentialOf(arcs[a].to);};
    const int64_t limit = scaled(max_cost);
    int64_t total = 0;
    for (int step = 0; step < std::abs(units); step++) {
//        The cheapest unit of the arc to add (remove). All units share their endpoints, so the cheapest by reduced
//        cost is the cheapest by cost.
        size_t unit = NO_ARC;
        for (size_t a : la.increments) {
            bool usable = increase ? flowOf(a) == 0 : flowOf(a) == 1;
            if (usable && (unit == NO_ARC || (increase ? reduced(a) < reduced(unit) : reduced(a) > reduced(unit))))
                unit = a;
        }
        if (unit == NO_ARC)
            return INF;
        const int64_t unit_cost = increase ? reduced(unit) : -reduced(unit);
//        The unit moves one unit of excess to (from) the arc's end: return it along the cheapest residual path, not
//        using the arc's own units. Dijkstra on reduced costs, which are non-negative on residual arcs.
        const size_t source = increase ? la.to : la.from;
        const size_t target = increase ? la.from : la.to;
        std::unordered_map<size_t, int64_t> dist;
        std::unordered_map<size_t, std::pair<size_t, bool>> pred;  // node -> (arc, forward) it was reached by
        std::unordered_map<size_t, int64_t> settled;
        typedef std::pair<int64_t, size_t> Entry;
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
        dist[source] = 0;
        queue.emplace(0, source);
        int64_t target_dist = -1;
        while (!queue.empty()) {
            auto [d, node] = queue.top();
            queue.pop();
            if (settled.count(node) || d != dist[node])
                continue;
            settled[node] = d;
            if (node == target) {
                target_dist = d;
                break;
            }
            for (const std::pair<size_t, bool> &move : adjacency[node]) {
                const size_t a = move.first;
                const Arc &arc = arcs[a];
                if (arc.owner == long_arc)
                    continue;
                bool residual = move.second ? flowOf(a) < arc.upper : flowOf(a) > arc.lower;
                if (!residual)
                    continue;
                int64_t step_cost = move.second ? reduced(a) : -reduced(a);
                VERIFY(step_cost >= 0);
                size_t next = move.second ? arc.to : arc.from;
                int64_t nd = d + step_cost;
                if (total + unit_cost + nd > limit)
                    continue;
                auto it = dist.find(next);
                if (it == dist.end() || nd < it->second) {
                    dist[next] = nd;
                    pred[next] = move;
                    queue.emplace(nd, next);
                }
            }
        }
        if (target_dist < 0)
            return INF;
//        A cycle's reduced cost equals its cost: potentials cancel around it.
        total += unit_cost + target_dist;
        if (step + 1 == std::abs(units))
            break;
//        Apply the cycle and shift potentials so that reduced costs stay non-negative on the new residual graph.
        flow_delta[unit] += increase ? 1 : -1;
        for (size_t node = target; node != source;) {
            auto [a, forward] = pred.at(node);
            flow_delta[a] += forward ? 1 : -1;
            node = forward ? arcs[a].from : arcs[a].to;
        }
        for (const auto &[node, d] : settled)
            potential_delta[node] += d - target_dist;
    }
    return double(total) / cost_scale;
}

double MultiplicityNetwork::increaseCost(size_t long_arc, double max_cost) const {
    return changeCost(long_arc, 1, max_cost);
}

double MultiplicityNetwork::decreaseCost(size_t long_arc, double max_cost) const {
    return changeCost(long_arc, -1, max_cost);
}

int64_t MultiplicityNetwork::reducedCost(size_t arc) const {
    return arcs[arc].cost + potentials[arcs[arc].from] - potentials[arcs[arc].to];
}

size_t MultiplicityNetwork::changeUnit(size_t long_arc, bool increase) const {
    size_t unit = NO_ARC;
    for (size_t a : long_arcs[long_arc].increments) {
        bool usable = increase ? flows[a] == 0 : flows[a] == 1;
        if (usable && (unit == NO_ARC ||
                       (increase ? reducedCost(a) < reducedCost(unit) : reducedCost(a) > reducedCost(unit))))
            unit = a;
    }
    return unit;
}

//    Dijkstra on reduced costs, which are non-negative on residual arcs. Towards the hub it runs on reversed arcs: a
//    residual arc x -> y is the forward arc x -> y below its upper bound or the backward arc y -> x above its lower one.
MultiplicityNetwork::HubPaths MultiplicityNetwork::hubPaths(size_t hub, bool towards) const {
    HubPaths res{std::vector<int64_t>(node_count, FAR), std::vector<size_t>(node_count, NO_ARC)};
    typedef std::pair<int64_t, size_t> Entry;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
    res.dist[hub] = 0;
    queue.emplace(0, hub);
    while (!queue.empty()) {
        auto [d, node] = queue.top();
        queue.pop();
        if (d != res.dist[node])
            continue;
        for (const std::pair<size_t, bool> &move : adjacency[node]) {
            const size_t a = move.first;
            const Arc &arc = arcs[a];
//            Leaving node along the arc's direction uses the forward residual arc, against it the backward one; towards
//            the hub the step is taken in reverse, so the roles swap.
            const bool along = move.second != towards;
            const bool residual = along ? flows[a] < arc.upper : flows[a] > arc.lower;
            if (!residual)
                continue;
            const int64_t step = along ? reducedCost(a) : -reducedCost(a);
            VERIFY(step >= 0);
            const size_t next = move.second ? arc.to : arc.from;
            if (d + step < res.dist[next]) {
                res.dist[next] = d + step;
                res.arc[next] = a;
                queue.emplace(d + step, next);
            }
        }
    }
//    Preorder intervals of the tree: the parent of x is the other end of arc[x].
    std::vector<std::vector<size_t>> children(node_count);
    for (size_t node = 0; node < node_count; node++)
        if (res.arc[node] != NO_ARC) {
            const Arc &arc = arcs[res.arc[node]];
            children[arc.from == node ? arc.to : arc.from].push_back(node);
        }
    res.enter.assign(node_count, 0);
    res.leave.assign(node_count, 0);
    size_t timer = 0;
    std::vector<std::pair<size_t, size_t>> stack = {{hub, 0}};
    res.enter[hub] = timer++;
    while (!stack.empty()) {
        auto &[node, next] = stack.back();
        if (next < children[node].size()) {
            const size_t child = children[node][next++];
            res.enter[child] = timer++;
            stack.emplace_back(child, 0);
        } else {
            res.leave[node] = timer;
            stack.pop_back();
        }
    }
    return res;
}

//    A path between node and the hub avoiding node except at its end avoids the long arc's units if node is one of
//    the arc's ends (every unit touches node). Through a neighbour y whose tree path does not pass node, the tree path
//    is such a path; through a neighbour in node's subtree, the tree distance only bounds it from below.
MultiplicityNetwork::EndDistance MultiplicityNetwork::endDistance(const HubPaths &paths, bool towards, size_t node,
                                                                  size_t long_arc) const {
    const size_t first = paths.arc[node];
    if (paths.dist[node] >= FAR || first == NO_ARC || arcs[first].owner != long_arc)
        return {paths.dist[node], paths.dist[node]};
    EndDistance res{FAR, FAR};
    for (const std::pair<size_t, bool> &move : adjacency[node]) {
        const size_t a = move.first;
        const Arc &arc = arcs[a];
        const size_t other = move.second ? arc.to : arc.from;
        if (arc.owner == long_arc || other == node || paths.dist[other] >= FAR)
            continue;
//        Towards the hub the path leaves node; from the hub it enters node.
        const bool along = move.second == towards;
        const bool residual = along ? flows[a] < arc.upper : flows[a] > arc.lower;
        if (!residual)
            continue;
        const int64_t cost = (along ? reducedCost(a) : -reducedCost(a)) + paths.dist[other];
        if (paths.inSubtree(other, node))
            res.lower = std::min(res.lower, cost);
        else
            res.achievable = std::min(res.achievable, cost);
    }
    res.lower = std::min(res.lower, res.achievable);
    return res;
}

void MultiplicityNetwork::indexChangeCosts() {
    VERIFY(solved && !flows.empty());
    for (size_t h = 0; h < 2; h++) {
        to_hub[h] = hubPaths(h, true);
        from_hub[h] = hubPaths(h, false);
    }
//    The path from hub a to hub b, walked back from b along the last arcs of from_hub[a].
    for (size_t a = 0; a < 2; a++)
        for (size_t b = 0; b < 2; b++) {
            between_owners[a][b].clear();
            if (a == b) {
                between[a][b] = 0;
                continue;
            }
            between[a][b] = from_hub[a].dist[b];
            if (between[a][b] >= FAR)
                continue;
            for (size_t node = b; node != a;) {
                const size_t arc = from_hub[a].arc[node];
                if (arcs[arc].owner != NO_OWNER)
                    between_owners[a][b].push_back(arcs[arc].owner);
                node = arcs[arc].to == node ? arcs[arc].from : arcs[arc].to;
            }
            std::sort(between_owners[a][b].begin(), between_owners[a][b].end());
        }
//    Bridges of the undirected network without S and T, the units of a long arc being one edge, by an iterative
//    Tarjan search: the edge to a child is a bridge iff nothing below the child reaches above it.
    const size_t edge_count = arcs.size() + long_arcs.size();
    auto edgeOf = [&](size_t a) {return arcs[a].owner == NO_OWNER ? a : arcs.size() + arcs[a].owner;};
    std::vector<std::vector<std::pair<size_t, size_t>>> neighbours(node_count);  // (node, edge)
    for (size_t a = 0; a < arcs.size(); a++) {
        const Arc &arc = arcs[a];
        if (arc.from == S || arc.from == T || arc.to == S || arc.to == T || arc.from == arc.to)
            continue;
        neighbours[arc.from].emplace_back(arc.to, edgeOf(a));
        neighbours[arc.to].emplace_back(arc.from, edgeOf(a));
    }
    const size_t UNSEEN = size_t(-1);
    std::vector<size_t> order(node_count, UNSEEN), low(node_count, 0);
    std::vector<bool> bridge_edge(edge_count, false);
    struct Frame {
        size_t node;
        size_t parent_edge;
        size_t next;
    };
    size_t timer = 0;
    for (size_t root = 2; root < node_count; root++) {
        if (order[root] != UNSEEN)
            continue;
        order[root] = low[root] = timer++;
        std::vector<Frame> stack = {{root, NO_ARC, 0}};
        while (!stack.empty()) {
            Frame &frame = stack.back();
            if (frame.next < neighbours[frame.node].size()) {
                auto [w, e] = neighbours[frame.node][frame.next++];
                if (e == frame.parent_edge)
                    continue;
                if (order[w] == UNSEEN) {
                    order[w] = low[w] = timer++;
                    stack.push_back({w, e, 0});
                } else {
                    low[frame.node] = std::min(low[frame.node], order[w]);
                }
                continue;
            }
            const Frame done = frame;
            stack.pop_back();
            if (!stack.empty()) {
                const size_t parent = stack.back().node;
                low[parent] = std::min(low[parent], low[done.node]);
                if (low[done.node] > order[parent])
                    bridge_edge[done.parent_edge] = true;
            }
        }
    }
    block.assign(node_count, NO_BLOCK);
    largest_block = 0;
    size_t blocks = 0;
    for (size_t root = 2; root < node_count; root++) {
        if (block[root] != NO_BLOCK)
            continue;
        size_t size = 0;
        std::vector<size_t> stack = {root};
        block[root] = blocks;
        while (!stack.empty()) {
            const size_t node = stack.back();
            stack.pop_back();
            size++;
            for (const auto &[w, e] : neighbours[node])
                if (!bridge_edge[e] && block[w] == NO_BLOCK) {
                    block[w] = blocks;
                    stack.push_back(w);
                }
        }
        largest_block = std::max(largest_block, size);
        blocks++;
    }
    bridge.assign(long_arcs.size(), false);
    for (size_t i = 0; i < long_arcs.size(); i++)
        bridge[i] = bridge_edge[arcs.size() + i];
    indexed = true;
}

int64_t MultiplicityNetwork::blockDistance(size_t long_arc, size_t source, size_t target, int64_t max_dist) const {
    const size_t home = block[source];
    std::unordered_map<size_t, int64_t> dist;
    typedef std::pair<int64_t, size_t> Entry;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
    dist[source] = 0;
    queue.emplace(0, source);
    while (!queue.empty()) {
        auto [d, node] = queue.top();
        queue.pop();
        if (d != dist[node])
            continue;
        if (node == target)
            return d;
        for (const std::pair<size_t, bool> &move : adjacency[node]) {
            const size_t a = move.first;
            const Arc &arc = arcs[a];
            if (arc.owner == long_arc)
                continue;
            const size_t next = move.second ? arc.to : arc.from;
            if (block[next] != home)
                continue;
            const bool residual = move.second ? flows[a] < arc.upper : flows[a] > arc.lower;
            if (!residual)
                continue;
            const int64_t step = move.second ? reducedCost(a) : -reducedCost(a);
            VERIFY(step >= 0);
            const int64_t nd = d + step;
            if (nd > max_dist)
                continue;
            auto it = dist.find(next);
            if (it == dist.end() || nd < it->second) {
                dist[next] = nd;
                queue.emplace(nd, next);
            }
        }
    }
    return FAR;
}

//    A residual cycle through the unit runs from source (the end the unit moves excess to) back to target. Through
//    hubs, with h1 the first and h2 the last, it costs at least the restricted distance from source to h1 plus
//    between[h1][h2] (unrestricted, so a lower bound) plus the restricted distance from h2 into target; and the three
//    paths found for these distances, if the middle one avoids the arc's units, close into a walk whose cycle through
//    the unit costs no more. Hence lower and achievable bounds on the cheapest such cycle; the answer is exact when
//    the best cycle found (through hubs or inside the block) is no costlier than the lower bound, or both exceed the
//    limit.
double MultiplicityNetwork::unitChangeCost(size_t long_arc, bool increase, double max_cost, CostRoute *route) const {
    VERIFY(indexed);
    if (route != nullptr)
        *route = CostRoute::hub;
    const LongArc &la = long_arcs[long_arc];
    const size_t unit = changeUnit(long_arc, increase);
    if (unit == NO_ARC)
        return INF;
    const int64_t unit_cost = increase ? reducedCost(unit) : -reducedCost(unit);
    const size_t source = increase ? la.to : la.from;
    const size_t target = increase ? la.from : la.to;
    const int64_t limit = scaled(max_cost);
    const EndDistance first[2] = {endDistance(to_hub[0], true, source, long_arc),
                                  endDistance(to_hub[1], true, source, long_arc)};
    const EndDistance last[2] = {endDistance(from_hub[0], false, target, long_arc),
                                 endDistance(from_hub[1], false, target, long_arc)};
    int64_t hub_achievable = FAR;
    int64_t hub_lower = FAR;
    for (size_t h1 = 0; h1 < 2; h1++)
        for (size_t h2 = 0; h2 < 2; h2++) {
            const int64_t mid = between[h1][h2];
            if (first[h1].lower >= FAR || mid >= FAR || last[h2].lower >= FAR)
                continue;
            hub_lower = std::min(hub_lower, first[h1].lower + mid + last[h2].lower);
            const bool mid_valid = !std::binary_search(between_owners[h1][h2].begin(),
                                                       between_owners[h1][h2].end(), long_arc);
            if (mid_valid && first[h1].achievable < FAR && last[h2].achievable < FAR)
                hub_achievable = std::min(hub_achievable, first[h1].achievable + mid + last[h2].achievable);
        }
    int64_t best = hub_achievable;
    if (!bridge[long_arc] && block[source] == block[target]) {
        const int64_t max_dist = std::min(hub_achievable - 1, limit - unit_cost);
        if (max_dist >= 0) {
            const int64_t inside = blockDistance(long_arc, source, target, max_dist);
            if (inside < best) {
                best = inside;
                if (route != nullptr)
                    *route = CostRoute::block;
            }
        }
    }
//    Exact if nothing cheaper than best can hide behind the lower bound, counting everything above the limit as one.
    if (std::min(best, limit - unit_cost + 1) > hub_lower) {
        if (route != nullptr)
            *route = CostRoute::fallback;
        return changeCost(long_arc, increase ? 1 : -1, max_cost);
    }
    if (best >= FAR || unit_cost + best > limit)
        return INF;
    return double(unit_cost + best) / cost_scale;
}
