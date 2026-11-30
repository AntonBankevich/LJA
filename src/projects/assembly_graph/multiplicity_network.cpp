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
