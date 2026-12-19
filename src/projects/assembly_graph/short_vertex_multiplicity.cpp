#include "short_vertex_multiplicity.hpp"
#include "multiplicity_network.hpp"
#include "common/verify.hpp"
#include "common/strongly_connected.hpp"
#include "common/string_utils.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <unordered_set>

using namespace ag;

namespace {
    std::string CostStr(double cost) {
        if (std::isinf(cost))
            return "inf";
        std::ostringstream os;
        os << std::fixed << std::setprecision(2) << cost;
        return os.str();
    }

//    Cost of multiplicities of a short vertex from its coverage: the vertex counts as
//    area / observation_length observations of its mean coverage, and the cost of a multiplicity is that many times
//    -log density(coverage | multiplicity), all densities per unit of coverage. area is the vertex's influence area
//    (InfluenceArea): the stretch between the boundaries its influence markers draw with its neighbours' ones, at least
//    1. observation_length is about a read length: measurements within it are made by mostly the same reads. Influence
//    areas are additive along unbranching paths, so the cost of a path of vertices of equal coverage is that of the
//    merged vertex, and there are no per-vertex terms.
//
//    Two families, in copies x = coverage / U (U = unit coverage):
//    - correct, m >= 1: around m with an almost flat middle of half-width h * sqrt(m) (params.short_plateau) and
//      tails of scale s * sqrt(m) (params.short_tail): -log g(d = x - m) = (d / (2 h_m))^2 / 2 +
//      (max(0, |d| - h_m) / s_m)^2 / 2, normalized over x >= 0;
//    - incorrect, m = 0: a mixture of the bulk of erroneous vertices around the error coverage E (the same shape on
//      log(coverage + 1), half-width params.short_error_plateau, tails params.short_error_tail) and, with weight
//      params.short_error_flat, a flat density over [0, U] falling off above U with scale s: recurring errors make an
//      incorrect vertex of any coverage up to a copy about equally plausible.
    class SampleCost {
    public:
        SampleCost(const LongVertexMultiplicities &longs, const MultiplicityParams &params, size_t k) :
                unit(longs.getModel().unit_coverage), error(longs.getErrorModel().unit_coverage), k(k),
                observation_length(params.short_observation_length), h(params.short_plateau), s(params.short_tail),
                error_h(params.short_error_plateau), error_s(params.short_error_tail),
                flat_weight(params.short_error_flat), max_multiplicity(params.max_multiplicity) {
            VERIFY(observation_length > 0);
            error_log_norm = std::log(Integral([this](double y) {return std::exp(-errorShape(y));}, 0,
                                               std::log(error + 1) + error_h + 12 * error_s));
            flat_norm = 1 + s * std::sqrt(M_PI / 2);
            log_norm.push_back(0);
            for (size_t m = 1; m <= max_multiplicity; m++) {
                const double hm = h * std::sqrt(double(m)), sm = s * std::sqrt(double(m));
                log_norm.push_back(std::log(Integral([this, m](double x) {return std::exp(-copyShape(x, m));}, 0,
                                                     double(m) + hm + 12 * sm)));
            }
        }

//        Costs of multiplicities 0, 1, ... up to a bit above what the mean coverage suggests. Without coverage
//        information every multiplicity up to 10 costs the same.
        std::vector<double> costs(const Vertex &v) const {
            if (!v.hasCoverageInfo())
                return std::vector<double>(11, 0.0);
            double coverage = v.getSPGCoverage();
            size_t top = std::min(max_multiplicity, size_t(std::ceil(1.5 * coverage / unit)) + 3);
            double observations = area(v) / observation_length;
            std::vector<double> res;
            for (size_t m = 0; m <= top; m++)
                res.push_back(observations * minusLogDensity(coverage, m));
            return res;
        }

//        The stretch v's coverage evidence covers (InfluenceArea, see above).
        double area(const Vertex &v) const {
            return InfluenceArea(v);
        }

    private:
        double unit;
        double error;
        size_t k;
        double observation_length;
        double h;
        double s;
        double error_h;
        double error_s;
        double flat_weight;
        size_t max_multiplicity;
        double error_log_norm = 0;
        double flat_norm = 1;
        std::vector<double> log_norm;  // by multiplicity; [0] unused

//        Almost flat within h, falling with scale s beyond it.
        static double PlateauShape(double d, double h, double s) {
            double inner = d / (2 * h);
            double outer = std::max(0.0, std::abs(d) - h) / s;
            return (inner * inner + outer * outer) / 2;
        }

//        Trapezoid rule; the integrands are negligible beyond the upper limits used.
        template<class F>
        static double Integral(F f, double lo, double hi) {
            const double step = 0.0005;
            double sum = 0;
            for (double y = lo; y < hi; y += step)
                sum += (f(y) + f(y + step)) / 2 * step;
            return sum;
        }

        double copyShape(double x, size_t m) const {
            const double scale = std::sqrt(double(m));
            return PlateauShape(x - double(m), h * scale, s * scale);
        }

        double errorShape(double y) const {return PlateauShape(y - std::log(error + 1), error_h, error_s);}

//        -log density per unit of coverage.
        double minusLogDensity(double coverage, size_t m) const {
            const double x = coverage / unit;
            if (m > 0)
                return copyShape(x, m) + log_norm[m] + std::log(unit);
            const double bulk = std::exp(-errorShape(std::log(coverage + 1)) - error_log_norm) / (coverage + 1);
            const double over = std::max(0.0, x - 1) / s;
            const double flat = std::exp(-over * over / 2) / flat_norm / unit;
            return -std::log(std::max((1 - flat_weight) * bulk + flat_weight * flat, 1e-300));
        }
    };

//    Components with at least this many short vertices are solved one at a time, with their cost loop parallel and
//    their steps timed in the log.
    const size_t LARGE_COMPONENT = 10000;

//    How the change costs of a component were found: one-unit changes by route, and two-unit removals.
    struct RouteCounts {
        size_t hub = 0;
        size_t block = 0;
        size_t fallback = 0;
        size_t two_unit = 0;

        void add(MultiplicityNetwork::CostRoute route) {
            (route == MultiplicityNetwork::CostRoute::hub ? hub :
             route == MultiplicityNetwork::CostRoute::block ? block : fallback)++;
        }

        RouteCounts &operator+=(const RouteCounts &other) {
            hub += other.hub;
            block += other.block;
            fallback += other.fallback;
            two_unit += other.two_unit;
            return *this;
        }
    };

    std::ostream &operator<<(std::ostream &os, const RouteCounts &counts) {
        return os << "one-unit changes by hubs " << counts.hub << ", in blocks " << counts.block << ", by fallback "
                  << counts.fallback << "; two-unit removals " << counts.two_unit;
    }

//    The change costs of different vertices only read the solved network, so they are computed in parallel with
//    threads threads. With a logger, the time of the flow solve and of the cost loop is reported.
    std::vector<std::pair<const Vertex *, ShortVertexEstimate>>
    SolveComponent(const std::vector<const Vertex *> &shorts, const LongVertexMultiplicities &longs,
                   const SampleCost &sample_cost, const MultiplicityParams &params, size_t threads,
                   logging::Logger *logger, RouteCounts &counts) {
        const auto start_time = std::chrono::steady_clock::now();
        auto seconds = [&]() {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
        };
        std::unordered_map<const Vertex *, size_t> index;
        for (size_t i = 0; i < shorts.size(); i++)
            index[shorts[i]] = i;
        MultiplicityNetwork network;
        std::vector<size_t> in(shorts.size()), out(shorts.size()), arc(shorts.size());
        std::vector<std::vector<double>> costs(shorts.size());
        for (size_t i = 0; i < shorts.size(); i++) {
            in[i] = network.addNode();
            out[i] = network.addNode();
            costs[i] = sample_cost.costs(*shorts[i]);
            arc[i] = network.addLongArc(in[i], out[i], costs[i], 0);
        }
//        Halves of adjacent long vertices: the out-half of a long vertex feeds the component, the in-half drains it.
//        Listed in the order they are first met, so that the network is built in the same order in every run (the
//        solver may break ties by it); the maps only find them.
        std::unordered_map<const Vertex *, size_t> port_out, port_in;
        std::vector<std::pair<const Vertex *, size_t>> port_out_list, port_in_list;
        auto portNode = [&](std::unordered_map<const Vertex *, size_t> &ports,
                            std::vector<std::pair<const Vertex *, size_t>> &list, const Vertex &v) {
            VERIFY(v.size() >= params.min_long);
            auto it = ports.find(&v);
            if (it != ports.end())
                return it->second;
            size_t node = network.addNode();
            ports[&v] = node;
            list.emplace_back(&v, node);
            return node;
        };
        for (size_t i = 0; i < shorts.size(); i++) {
            for (const Edge &e : *shorts[i]) {
                const Vertex &w = e.getFinish();
                auto it = index.find(&w);
                network.addFreeArc(out[i], it != index.end() ? in[it->second] : portNode(port_in, port_in_list, w));
            }
            for (const Edge &e : shorts[i]->incoming()) {
                const Vertex &x = e.getStart();
                if (index.find(&x) == index.end())
                    network.addFreeArc(portNode(port_out, port_out_list, x), in[i]);
            }
        }
        auto multiplicityOf = [&](const Vertex &v) {
            const MultiplicityEstimate *est = longs.get(v);
            VERIFY_MSG(est != nullptr, "Long vertex next to a short component has no multiplicity");
            return est->multiplicity;
        };
//        A half also connected to long vertices directly sends only part of its copies into the component.
        for (const auto &[v, node] : port_out_list) {
            bool only_short = std::all_of(v->begin(), v->end(),
                                          [&](const Edge &e) {return e.getFinish().size() < params.min_long;});
            if (only_short)
                network.addFixedStart(node, multiplicityOf(*v));
            else
                network.addBoundedStart(node, multiplicityOf(*v));
        }
        for (const auto &[v, node] : port_in_list) {
            bool only_short = true;
            for (const Edge &e : v->incoming())
                only_short = only_short && e.getStart().size() < params.min_long;
            if (only_short)
                network.addFixedEnd(node, multiplicityOf(*v));
            else
                network.addBoundedEnd(node, multiplicityOf(*v));
        }
        std::vector<size_t> end_arc(shorts.size()), start_arc(shorts.size());
        for (size_t i = 0; i < shorts.size(); i++) {
            const Vertex &u = *shorts[i];
            double end = longs.endCost(double(u.size()));
            double brk = params.break_cost;
            end_arc[i] = network.addEnd(out[i], u.outDeg() == 0 ? end : brk);
            start_arc[i] = network.addStart(in[i], u.inDeg() == 0 ? end : brk);
        }
        if (logger != nullptr)
            logger->info() << "Large short component: " << shorts.size() << " short vertices, "
                           << port_out_list.size() + port_in_list.size() << " long vertex halves; network built in "
                           << seconds() << " s" << std::endl;
        bool solved = network.solve();
        VERIFY_MSG(solved, "Short vertex flow problem has no solution");
        const double solve_time = seconds();
        if (logger != nullptr)
            logger->info() << "Large short component: flow solved at " << solve_time << " s" << std::endl;
        network.indexChangeCosts();
        const double index_time = seconds();
        if (logger != nullptr)
            logger->info() << "Large short component: change costs indexed at " << index_time
                           << " s, largest block of " << network.largestBlock() << " nodes" << std::endl;
        typedef MultiplicityNetwork::CostRoute Route;
        std::vector<std::pair<const Vertex *, ShortVertexEstimate>> res(shorts.size());
        std::vector<std::pair<Route, Route>> routes(shorts.size(), {Route::hub, Route::hub});
#pragma omp parallel for schedule(dynamic, 16) num_threads(threads)
        for (size_t i = 0; i < shorts.size(); i++) {
            ShortVertexEstimate est;
            est.multiplicity = network.multiplicity(arc[i]);
            est.add_cost = network.unitChangeCost(arc[i], true, ShortVertexMultiplicities::COST_CAP, &routes[i].first);
            if (est.multiplicity == 1)
                est.remove_cost = network.unitChangeCost(arc[i], false, ShortVertexMultiplicities::COST_CAP,
                                                         &routes[i].second);
            else if (est.multiplicity == 2)
                est.remove_cost = network.changeCost(arc[i], -2, ShortVertexMultiplicities::COST_CAP);
            else
                est.remove_cost = MultiplicityNetwork::INF;
            est.has_coverage = shorts[i]->hasCoverageInfo();
            est.component_size = shorts.size();
            est.area = shorts[i]->hasCoverageInfo() ? sample_cost.area(*shorts[i]) : 0;
            est.coverage_costs = std::move(costs[i]);
            if (shorts[i]->inDeg() > 0)
                est.break_starts = network.flow(start_arc[i]);
            if (shorts[i]->outDeg() > 0)
                est.break_ends = network.flow(end_arc[i]);
            res[i] = {shorts[i], std::move(est)};
        }
        counts = RouteCounts();
        for (size_t i = 0; i < shorts.size(); i++) {
            counts.add(routes[i].first);
            if (res[i].second.multiplicity == 1)
                counts.add(routes[i].second);
            else if (res[i].second.multiplicity == 2)
                counts.two_unit++;
        }
        if (logger != nullptr) {
            logger->info() << "Large short component: change costs computed in " << seconds() - index_time
                           << " s; " << counts << std::endl;
//            Check a sample of the indexed one-unit costs against the search they replace.
            const double check_start = seconds();
            const size_t step = std::max<size_t>(1, shorts.size() / 2000);
            size_t checked = 0, mismatches = 0;
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) reduction(+: checked, mismatches)
            for (size_t i = 0; i < shorts.size(); i += step) {
                const ShortVertexEstimate &est = res[i].second;
                const double add = network.changeCost(arc[i], 1, ShortVertexMultiplicities::COST_CAP);
                checked++;
                if (!(add == est.add_cost || std::abs(add - est.add_cost) < 1e-6))
                    mismatches++;
                if (est.multiplicity == 1) {
                    const double remove = network.changeCost(arc[i], -1, ShortVertexMultiplicities::COST_CAP);
                    checked++;
                    if (!(remove == est.remove_cost || std::abs(remove - est.remove_cost) < 1e-6))
                        mismatches++;
                }
            }
            logger->info() << "Large short component: " << checked << " sampled one-unit costs checked against the "
                           << "search in " << seconds() - check_start << " s, " << mismatches << " differ" << std::endl;
        }
        return res;
    }
}

ShortVertexMultiplicities ShortVertexMultiplicities::Estimate(logging::Logger &logger, size_t threads,
                                                              const AssemblyGraph &graph,
                                                              const LongVertexMultiplicities &longs,
                                                              const MultiplicityParams &params) {
    ShortVertexMultiplicities res;
    res.min_long = params.min_long;
    if (longs.getBreakRate() <= 0) {
        logger.info() << "No long vertex multiplicities. Skipping short vertex multiplicities." << std::endl;
        return res;
    }
//    Components: short vertices joined by edges between them and through the halves of long vertices.
    std::vector<const Vertex *> shorts;
    std::unordered_map<const Vertex *, size_t> index;
    for (const Vertex &v : graph.vertices())
        if (v.size() < params.min_long) {
            index[&v] = shorts.size();
            shorts.push_back(&v);
        }
    std::vector<size_t> parent(shorts.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](size_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    auto unite = [&](size_t a, size_t b) {parent[find(a)] = find(b);};
    for (size_t i = 0; i < shorts.size(); i++)
        for (const Edge &e : *shorts[i]) {
            auto it = index.find(&e.getFinish());
            if (it != index.end())
                unite(i, it->second);
        }
    for (const Vertex &v : graph.vertices()) {
        if (v.size() < params.min_long)
            continue;
        size_t first_out = size_t(-1), first_in = size_t(-1);
        for (const Edge &e : v) {
            auto it = index.find(&e.getFinish());
            if (it == index.end())
                continue;
            if (first_out == size_t(-1))
                first_out = it->second;
            else
                unite(first_out, it->second);
        }
        for (const Edge &e : v.incoming()) {
            auto it = index.find(&e.getStart());
            if (it == index.end())
                continue;
            if (first_in == size_t(-1))
                first_in = it->second;
            else
                unite(first_in, it->second);
        }
    }
    std::unordered_map<size_t, size_t> component_of_root;
    std::vector<std::vector<const Vertex *>> components;
    std::vector<size_t> component(shorts.size());
    for (size_t i = 0; i < shorts.size(); i++) {
        size_t root = find(i);
        auto it = component_of_root.find(root);
        if (it == component_of_root.end()) {
            it = component_of_root.emplace(root, components.size()).first;
            components.emplace_back();
        }
        component[i] = it->second;
        components[it->second].push_back(shorts[i]);
    }
//    One component per rc pair, unless it is its own rc.
    std::vector<size_t> to_solve;
    std::vector<bool> mirrored;
    std::vector<bool> skip(components.size(), false);
    for (size_t c = 0; c < components.size(); c++) {
        if (skip[c])
            continue;
        size_t rc = component[index.at(&components[c].front()->rc())];
        to_solve.push_back(c);
        mirrored.push_back(rc != c);
        if (rc != c)
            skip[rc] = true;
    }
    const SampleCost sample_cost(longs, params, graph.getK());
    std::vector<std::vector<std::pair<const Vertex *, ShortVertexEstimate>>> results(to_solve.size());
    std::vector<size_t> small, large;
    for (size_t i = 0; i < to_solve.size(); i++)
        (components[to_solve[i]].size() >= LARGE_COMPONENT ? large : small).push_back(i);
    std::vector<size_t> large_sizes;
    for (size_t i : large)
        large_sizes.push_back(components[to_solve[i]].size());
    std::sort(large_sizes.rbegin(), large_sizes.rend());
    logger.info() << "Short vertex components: " << small.size() << " with fewer than " << LARGE_COMPONENT
                  << " short vertices, " << large.size() << " large ones: " << join(", ", large_sizes.begin(), large_sizes.end())
                  << std::endl;
    std::vector<RouteCounts> route_counts(to_solve.size());
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t j = 0; j < small.size(); j++)
        results[small[j]] = SolveComponent(components[to_solve[small[j]]], longs, sample_cost, params, 1, nullptr,
                                           route_counts[small[j]]);
    for (size_t i : large)
        results[i] = SolveComponent(components[to_solve[i]], longs, sample_cost, params, threads, &logger,
                                    route_counts[i]);
    RouteCounts total_counts;
    for (const RouteCounts &counts : route_counts)
        total_counts += counts;
    logger.info() << "Short vertex change costs: " << total_counts << std::endl;
    size_t largest = 0;
    for (size_t i = 0; i < to_solve.size(); i++) {
        largest = std::max(largest, components[to_solve[i]].size());
        for (const auto &[v, est] : results[i]) {
            res.estimates[v] = est;
            if (mirrored[i]) {
                ShortVertexEstimate rc_est = est;
                std::swap(rc_est.break_starts, rc_est.break_ends);
                res.estimates[&v->rc()] = std::move(rc_est);
            }
        }
    }
    std::vector<size_t> histogram(4, 0);  // multiplicity 0, 1, 2, >= 3
    for (const auto &[v, est] : res.estimates)
        if (v->isCanonical())
            histogram[std::min<size_t>(est.multiplicity, 3)]++;
    logger.info() << "Short vertex multiplicities: " << to_solve.size() << " flow problems, largest "
                  << largest << " short vertices; multiplicity 0: " << histogram[0] << ", 1: " << histogram[1]
                  << ", 2: " << histogram[2] << ", >= 3: " << histogram[3] << " (canonical vertices)" << std::endl;
    return res;
}

const ShortVertexEstimate *ShortVertexMultiplicities::get(const Vertex &vertex) const {
    auto it = estimates.find(&vertex);
    return it == estimates.end() ? nullptr : &it->second;
}

std::vector<const Vertex *> ShortVertexMultiplicities::uniqueVertices(double delta) const {
    std::vector<const Vertex *> res;
    for (const Vertex *v : trustedVertices(delta))
        if (estimates.at(v).multiplicity == 1)
            res.push_back(v);
    return res;
}

std::unordered_set<const Vertex *> ShortVertexMultiplicities::trustedVertices(double delta) const {
    std::unordered_set<const Vertex *> trusted;
    std::unordered_set<const Vertex *> unique;
    for (const auto &it : estimates) {
        if (it.second.add_cost >= delta && it.second.remove_cost >= delta) {
            trusted.insert(it.first);
            if (it.second.multiplicity == 1)
                unique.insert(it.first);
        }
    }
    auto isFree = [&](const Vertex &v) {return estimates.find(&v) != estimates.end() && unique.count(&v) == 0;};
    bool changed = true;
    while (changed) {
        changed = false;
//        A free vertex is on a cycle of free vertices iff its strongly connected component has more than one vertex
//        or it has a loop.
        std::vector<const Vertex *> free;
        std::unordered_map<const Vertex *, size_t> index;
        for (const auto &it : estimates) {
            if (isFree(*it.first)) {
                index[it.first] = free.size();
                free.push_back(it.first);
            }
        }
        std::vector<std::vector<size_t>> succ(free.size());
        std::vector<bool> loop(free.size(), false);
        for (size_t i = 0; i < free.size(); i++) {
            for (const Edge &e : *free[i]) {
                auto next = index.find(&e.getFinish());
                if (next == index.end())
                    continue;
                succ[i].push_back(next->second);
                if (next->second == i)
                    loop[i] = true;
            }
        }
        size_t count = 0;
        std::vector<size_t> comp = StronglyConnected(succ, count);
        std::vector<size_t> comp_size(count, 0);
        for (size_t c : comp)
            comp_size[c]++;
        for (size_t i = 0; i < free.size(); i++) {
            if (comp_size[comp[i]] > 1 || loop[i])
                continue;
            trusted.insert(free[i]);
            if (estimates.at(free[i]).multiplicity == 1) {
                unique.insert(free[i]);
                changed = true;
            }
        }
    }
    return trusted;
}

ShortVertexMark ShortVertexMultiplicities::Mark(const ShortVertexEstimate &estimate, double tau) {
    if (estimate.multiplicity >= 3)
        return ShortVertexMark::correct;
    if (estimate.multiplicity >= 1)
        return estimate.remove_cost > tau ? ShortVertexMark::correct : ShortVertexMark::unknown;
    return estimate.add_cost > tau ? ShortVertexMark::incorrect : ShortVertexMark::unknown;
}

void ShortVertexMultiplicities::printReport(const std::experimental::filesystem::path &path,
                                            const LongVertexMultiplicities::ReferenceCounter &reference) const {
    std::vector<const Vertex *> vertices;
    for (const auto &[v, est] : estimates)
        vertices.push_back(v);
    std::sort(vertices.begin(), vertices.end(), [](const Vertex *a, const Vertex *b) {return *a < *b;});
    std::ofstream os(path);
    os << "vertex\tlength\tsamples\tcoverage\tmultiplicity\tadd_cost\tremove_cost\tcomponent_size\tarea\tcoverage_costs";
    if (reference)
        os << "\ttrue_multiplicity\ttraversals_at_reference_ends\tmin_covered_fraction";
    os << "\n";
    for (const Vertex *v : vertices) {
        const ShortVertexEstimate &est = estimates.at(v);
        std::ostringstream costs;
        costs << std::fixed << std::setprecision(2);
        for (size_t m = 0; m < est.coverage_costs.size() && m < 6; m++)
            costs << (m == 0 ? "" : ",") << est.coverage_costs[m];
        os << v->getInnerId() << "\t" << v->size() << "\t" << v->coverage_info.samples.calculateSize() << "\t"
           << (v->hasCoverageInfo() ? std::to_string(v->getSPGCoverage()) : "-") << "\t" << est.multiplicity << "\t"
           << CostStr(est.add_cost) << "\t" << CostStr(est.remove_cost) << "\t" << est.component_size << "\t"
           << size_t(est.area) << "\t" << costs.str();
        if (reference) {
            LongVertexMultiplicities::ReferenceCount count = reference(*v);
            os << "\t" << count.traversals << "\t" << count.at_ends << "\t" << count.min_covered;
        }
        os << "\n";
    }
}

void ShortVertexMultiplicities::compareWithReference(logging::Logger &logger,
                                                     const LongVertexMultiplicities::ReferenceCounter &reference) const {
    for (double tau : {0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0}) {
        size_t correct = 0, false_correct = 0, incorrect = 0, false_incorrect = 0, unknown = 0, unknown_real = 0;
        for (const auto &[v, est] : estimates) {
            if (!v->isCanonical() || !est.has_coverage)
                continue;
            bool real = reference(*v).total() > 0;
            switch (Mark(est, tau)) {
                case ShortVertexMark::correct:
                    correct++;
                    false_correct += real ? 0 : 1;
                    break;
                case ShortVertexMark::incorrect:
                    incorrect++;
                    false_incorrect += real ? 1 : 0;
                    break;
                case ShortVertexMark::unknown:
                    unknown++;
                    unknown_real += real ? 1 : 0;
                    break;
            }
        }
        logger.info() << "Short vertex marks, tau " << tau << ": correct " << correct << " (not in reference "
                      << false_correct << "), incorrect " << incorrect << " (in reference " << false_incorrect
                      << "), unknown " << unknown << " (in reference " << unknown_real << ")" << std::endl;
    }
}

namespace {
    const char *MarkColour(ShortVertexMark mark) {
        return mark == ShortVertexMark::correct ? "#b7e4b0" : mark == ShortVertexMark::incorrect ? "#f6b8c1" : "#d9d9d9";
    }

//    The vertices joined to v by an edge in either direction.
    std::vector<const Vertex *> Neighbours(const Vertex &v) {
        std::vector<const Vertex *> res;
        for (const Edge &e : v)
            res.push_back(&e.getFinish());
        for (const Edge &e : v.incoming())
            res.push_back(&e.getStart());
        return res;
    }

//    The vertices within radius steps of the seeds (through edges in either direction), seeds first.
    std::vector<const Vertex *> Ball(const std::vector<const Vertex *> &seeds, size_t radius) {
        std::vector<const Vertex *> res(seeds.begin(), seeds.end());
        std::unordered_set<const Vertex *> seen(seeds.begin(), seeds.end());
        size_t layer_start = 0;
        for (size_t r = 0; r < radius; r++) {
            const size_t layer_end = res.size();
            for (size_t i = layer_start; i < layer_end; i++)
                for (const Vertex *w : Neighbours(*res[i]))
                    if (seen.insert(w).second)
                        res.push_back(w);
            layer_start = layer_end;
        }
        return res;
    }

//    Connected pieces of at most max_size vertices covering the vertex set, grown by BFS (from the vertices of highest
//    degree first) through steps of at most `step` edges.
    std::vector<std::vector<const Vertex *>> Pieces(const std::vector<const Vertex *> &vertices, size_t max_size,
                                                    size_t step) {
        std::unordered_set<const Vertex *> left(vertices.begin(), vertices.end());
        std::vector<const Vertex *> order(vertices);
        std::sort(order.begin(), order.end(), [](const Vertex *a, const Vertex *b) {
            return a->inDeg() + a->outDeg() > b->inDeg() + b->outDeg() || (a->inDeg() + a->outDeg() ==
                   b->inDeg() + b->outDeg() && *a < *b);
        });
        std::vector<std::vector<const Vertex *>> res;
        for (const Vertex *v : order) {
            if (left.erase(v) == 0)
                continue;
            std::vector<const Vertex *> piece;
            std::deque<const Vertex *> queue = {v};
            while (!queue.empty() && piece.size() < max_size) {
                const Vertex *x = queue.front();
                queue.pop_front();
                piece.push_back(x);
                for (const Vertex *y : Ball({x}, step))
                    if (left.erase(y) > 0)
                        queue.push_back(y);
            }
//            Not taken: they start later pieces.
            left.insert(queue.begin(), queue.end());
            res.push_back(std::move(piece));
        }
        return res;
    }

    std::string Kb(size_t len) {
        std::ostringstream os;
        os << std::fixed << std::setprecision(1) << double(len) / 1000 << " kb";
        return os.str();
    }
}

VertexInfo ShortVertexMultiplicities::vertexInfo(double tau,
                                                 const LongVertexMultiplicities::ReferenceCounter &reference) const {
    std::function<std::string(const Vertex &)> label = [this, reference](const Vertex &v) -> std::string {
        const ShortVertexEstimate *est = get(v);
        if (est == nullptr)
            return "";
        std::string res = "m=" + std::to_string(est->multiplicity) + " (+" + CostStr(est->add_cost) + "/-" +
                          CostStr(est->remove_cost) + ")";
        return res + LongVertexMultiplicities::ReferenceLabel(reference, v);
    };
    return VertexInfo::Labeler(label) + markColorer(tau);
}

VertexInfo ShortVertexMultiplicities::markColorer(double tau) const {
    return VertexInfo::Colorer([this, tau](const Vertex &v) -> std::string {
        const ShortVertexEstimate *est = get(v);
        return est == nullptr ? "" : MarkColour(Mark(*est, tau));
    });
}

DotPlaces ShortVertexMultiplicities::places(const AssemblyGraph &graph, double tau,
                                            const LongVertexMultiplicities::ReferenceCounter &reference,
                                            size_t max_place_size) const {
    DotPlaces res;
    auto is_short = [this](const Vertex &v) {return v.size() < min_long;};
    auto mark_summary = [&](const std::vector<const Vertex *> &vertices) {
        size_t counts[4] = {0, 0, 0, 0};  // correct, incorrect, unknown, no estimate
        for (const Vertex *v : vertices) {
            const ShortVertexEstimate *est = get(*v);
            counts[est == nullptr ? 3 : size_t(Mark(*est, tau))]++;
        }
        const char *names[4] = {"correct", "incorrect", "unknown", "no estimate"};
        std::vector<std::string> parts;
        for (size_t i = 0; i < 4; i++)
            if (counts[i] > 0)
                parts.push_back(std::to_string(counts[i]) + " " + names[i]);
        return join(", ", parts);
    };
    auto ids = [](const std::vector<const Vertex *> &vertices) {
        std::vector<ConstVertexId> res;
        for (const Vertex *v : vertices)
            res.push_back(v->getId());
        return res;
    };
    auto long_neighbours = [&](const std::vector<const Vertex *> &vertices) {
        std::vector<const Vertex *> res;
        std::unordered_set<const Vertex *> seen;
        for (const Vertex *v : vertices)
            for (const Vertex *w : Neighbours(*v))
                if (!is_short(*w) && seen.insert(w).second)
                    res.push_back(w);
        return res;
    };
//    Unresolved regions: components of short vertices, one of each rc pair (the one whose vertex of smallest |id| is
//    canonical; a self-rc component contains both), largest first.
    std::vector<std::vector<const Vertex *>> components;
    std::unordered_set<const Vertex *> visited;
    for (const Vertex &start : graph.vertices()) {
        if (!is_short(start) || visited.count(&start) > 0)
            continue;
        std::vector<const Vertex *> comp = {&start};
        visited.insert(&start);
        for (size_t i = 0; i < comp.size(); i++)
            for (const Vertex *w : Neighbours(*comp[i]))
                if (is_short(*w) && visited.insert(w).second)
                    comp.push_back(w);
        if (comp.size() < 2)
            continue;
        const Vertex *smallest = *std::min_element(comp.begin(), comp.end(), [](const Vertex *a, const Vertex *b) {
            return std::abs(a->getInnerId()) < std::abs(b->getInnerId());
        });
        if (smallest->isCanonical() || std::find(comp.begin(), comp.end(), &smallest->rc()) != comp.end())
            components.push_back(std::move(comp));
    }
    auto total_length = [](const std::vector<const Vertex *> &vertices) {
        size_t res = 0;
        for (const Vertex *v : vertices)
            res += v->size();
        return res;
    };
    std::sort(components.begin(), components.end(), [&](const std::vector<const Vertex *> &a,
                                                         const std::vector<const Vertex *> &b) {
        return total_length(a) > total_length(b);
    });
    for (size_t i = 0; i < components.size(); i++) {
        const std::vector<const Vertex *> &comp = components[i];
        const std::string base = "C" + std::to_string(i + 1);
        const std::vector<const Vertex *> longs = long_neighbours(comp);
        const std::string description = std::to_string(comp.size()) + " short vertices (" + Kb(total_length(comp));
        if (comp.size() + longs.size() <= max_place_size) {
            std::vector<const Vertex *> members(comp);
            members.insert(members.end(), longs.begin(), longs.end());
            res.add(base, base + ": " + description + "; " + mark_summary(comp) + "), " + std::to_string(longs.size()) +
                          " long neighbours", ids(members));
            continue;
        }
        const std::vector<std::vector<const Vertex *>> pieces = Pieces(comp, max_place_size, 1);
        for (size_t j = 0; j < pieces.size(); j++) {
            const std::vector<const Vertex *> piece_longs = long_neighbours(pieces[j]);
            std::vector<const Vertex *> members(pieces[j]);
            members.insert(members.end(), piece_longs.begin(), piece_longs.end());
            const std::string id = base + "." + std::to_string(j + 1);
            res.add(id, id + ": piece " + std::to_string(j + 1) + "/" + std::to_string(pieces.size()) + " of " +
                        description + "); this piece " + std::to_string(pieces[j].size()) + " short (" +
                        Kb(total_length(pieces[j])) + "; " + mark_summary(pieces[j]) + "), " +
                        std::to_string(piece_longs.size()) + " long neighbours", ids(members));
        }
    }
    if (!reference)
        return res;
//    Disagreements with the reference, both strands, clustered within 3 steps.
    std::vector<const Vertex *> wrong;
    std::unordered_map<const Vertex *, bool> absent;  // marked correct but not traversed (else incorrect but traversed)
    for (const auto &it : estimates) {
        const ShortVertexEstimate &est = it.second;
        if (!est.has_coverage)
            continue;
        const ShortVertexMark mark = Mark(est, tau);
        const bool traversed = reference(*it.first).total() > 0;
        if ((mark == ShortVertexMark::correct && !traversed) || (mark == ShortVertexMark::incorrect && traversed)) {
            wrong.push_back(it.first);
            absent[it.first] = !traversed;
        }
    }
    std::sort(wrong.begin(), wrong.end(), [](const Vertex *a, const Vertex *b) {return *a < *b;});
    std::unordered_set<const Vertex *> wrong_set(wrong.begin(), wrong.end());
    std::unordered_set<const Vertex *> assigned;
    std::vector<std::vector<const Vertex *>> clusters;
    for (const Vertex *v : wrong) {
        if (!assigned.insert(v).second)
            continue;
        std::vector<const Vertex *> cluster = {v};
        for (size_t i = 0; i < cluster.size(); i++)
            for (const Vertex *w : Ball({cluster[i]}, 3))
                if (wrong_set.count(w) > 0 && assigned.insert(w).second)
                    cluster.push_back(w);
        for (std::vector<const Vertex *> &piece : Pieces(cluster, max_place_size, 3))
            clusters.push_back(std::move(piece));
    }
    std::stable_sort(clusters.begin(), clusters.end(), [](const std::vector<const Vertex *> &a,
                                                          const std::vector<const Vertex *> &b) {
        return a.size() > b.size();
    });
    for (size_t i = 0; i < clusters.size(); i++) {
        const std::vector<const Vertex *> &cluster = clusters[i];
        std::vector<const Vertex *> members = cluster;
        for (size_t r = 1; r <= 2; r++) {
            std::vector<const Vertex *> ball = Ball(cluster, r);
            if (ball.size() > max_place_size)
                break;
            members = std::move(ball);
        }
        size_t n_absent = 0;
        for (const Vertex *v : cluster)
            n_absent += absent.at(v);
        const Vertex *around = *std::min_element(cluster.begin(), cluster.end(), [](const Vertex *a, const Vertex *b) {
            return std::abs(a->getInnerId()) < std::abs(b->getInnerId());
        });
        const std::string id = "P" + std::to_string(i + 1);
        res.add(id, id + ": " + std::to_string(n_absent) + " marked correct but absent, " +
                    std::to_string(cluster.size() - n_absent) + " marked incorrect but present (around " +
                    std::to_string(around->getInnerId()) + "; " + std::to_string(members.size()) + " vertices)",
                ids(members));
    }
    return res;
}
