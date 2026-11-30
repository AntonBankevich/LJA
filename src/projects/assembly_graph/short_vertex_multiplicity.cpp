#include "short_vertex_multiplicity.hpp"
#include "multiplicity_network.hpp"
#include "common/verify.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>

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
//    span / observation_length observations of its mean coverage, and the cost of a multiplicity is that many times
//    -log density(coverage | multiplicity). Every (k+1)-mer of a kpomer chunk and every resolution sample is one
//    measurement, centred in the middle of its window; span is the distance from the centre of the first measurement
//    of the vertex to the centre of its last one (n - 1 for a single chunk of n (k+1)-mers, 0 for a single resolution
//    sample). Dividing by observation_length accounts for measurements within a read length being made by mostly the
//    same reads.
//
//    The density is that of y = log(coverage + 1) around log(expected + 1), expected = m * unit coverage for m >= 1
//    and the mean coverage of erroneous vertices for m = 0: -log density(d = y - centre) is
//        (d / (2 h))^2 / 2 + (max(0, |d| - h) / s)^2 / 2 + log Z(centre),
//    almost flat within h (params.short_plateau) and falling with scale s (params.short_tail) beyond it; Z normalizes
//    it over y >= 0.
    class SampleCost {
    public:
        SampleCost(const LongVertexMultiplicities &longs, const MultiplicityParams &params, size_t k) :
                unit(longs.getModel().unit_coverage), error(longs.getErrorModel().unit_coverage), k(k),
                observation_length(params.short_observation_length), h(params.short_plateau), s(params.short_tail),
                max_multiplicity(params.max_multiplicity) {
            for (size_t m = 0; m <= max_multiplicity; m++)
                log_norm.push_back(std::log(normalization(centre(m))));
        }

//        Costs of multiplicities 0, 1, ... up to a bit above what the mean coverage suggests. Without coverage
//        information every multiplicity up to 10 costs the same.
        std::vector<double> costs(const Vertex &v) const {
            if (!v.hasCoverageInfo())
                return std::vector<double>(11, 0.0);
            double coverage = v.getSPGCoverage();
            size_t top = std::min(max_multiplicity, size_t(std::ceil(1.5 * coverage / unit)) + 3);
            double observations = span(v) / observation_length;
            double y = std::log(coverage + 1);
            std::vector<double> res;
            for (size_t m = 0; m <= top; m++)
                res.push_back(observations * (shape(y - centre(m)) + log_norm[m]));
            return res;
        }

//        Distance from the centre of the first measurement of v to the centre of its last one (see above).
        double span(const Vertex &v) const {
//            front() and back() only read the samples; CoverageSamples has no const access to them.
            CoverageSamples &samples = const_cast<CoverageSamples &>(v.coverage_info);
            if (samples.empty())
                return 0;
            auto kpomer = [](const CoverageSamples::SampleView &s) {
                return s.sample.type == CoverageSamples::SampleType::kpomer;
            };
            CoverageSamples::SampleView first = samples.front();
            CoverageSamples::SampleView last = samples.back();
            double half = double(k + 1) / 2;
            double first_centre = kpomer(first) ? double(first.start()) + half : double(first.start() + first.finish()) / 2;
            double last_centre = kpomer(last) ? double(last.finish()) - half : double(last.start() + last.finish()) / 2;
            return std::max(0.0, last_centre - first_centre);
        }

    private:
        double unit;
        double error;
        size_t k;
        double observation_length;
        double h;
        double s;
        size_t max_multiplicity;
        std::vector<double> log_norm;

        double centre(size_t m) const {return std::log((m == 0 ? error : double(m) * unit) + 1);}

        double shape(double d) const {
            double inner = d / (2 * h);
            double outer = std::max(0.0, std::abs(d) - h) / s;
            return (inner * inner + outer * outer) / 2;
        }

//        Integral of exp(-shape(y - c)) over y >= 0 (trapezoid rule; the integrand is negligible beyond 12 s past h).
        double normalization(double c) const {
            const double step = 0.001;
            double hi = c + h + 12 * s;
            double sum = 0;
            for (double y = 0; y < hi; y += step)
                sum += (std::exp(-shape(y - c)) + std::exp(-shape(y + step - c))) / 2 * step;
            return sum;
        }
    };

    std::vector<std::pair<const Vertex *, ShortVertexEstimate>>
    SolveComponent(const std::vector<const Vertex *> &shorts, const LongVertexMultiplicities &longs,
                   const SampleCost &sample_cost, const MultiplicityParams &params) {
        std::unordered_map<const Vertex *, size_t> index;
        for (size_t i = 0; i < shorts.size(); i++)
            index[shorts[i]] = i;
        MultiplicityNetwork network;
        std::vector<size_t> in(shorts.size()), out(shorts.size()), arc(shorts.size());
        for (size_t i = 0; i < shorts.size(); i++) {
            in[i] = network.addNode();
            out[i] = network.addNode();
            arc[i] = network.addLongArc(in[i], out[i], sample_cost.costs(*shorts[i]), 0);
        }
//        Halves of adjacent long vertices: the out-half of a long vertex feeds the component, the in-half drains it.
        std::unordered_map<const Vertex *, size_t> port_out, port_in;
        auto portNode = [&](std::unordered_map<const Vertex *, size_t> &ports, const Vertex &v) {
            VERIFY(v.size() >= params.min_long);
            auto it = ports.find(&v);
            if (it != ports.end())
                return it->second;
            size_t node = network.addNode();
            ports[&v] = node;
            return node;
        };
        for (size_t i = 0; i < shorts.size(); i++) {
            for (const Edge &e : *shorts[i]) {
                const Vertex &w = e.getFinish();
                auto it = index.find(&w);
                network.addFreeArc(out[i], it != index.end() ? in[it->second] : portNode(port_in, w));
            }
            for (const Edge &e : shorts[i]->incoming()) {
                const Vertex &x = e.getStart();
                if (index.find(&x) == index.end())
                    network.addFreeArc(portNode(port_out, x), in[i]);
            }
        }
        auto multiplicityOf = [&](const Vertex &v) {
            const MultiplicityEstimate *est = longs.get(v);
            VERIFY_MSG(est != nullptr, "Long vertex next to a short component has no multiplicity");
            return est->multiplicity;
        };
//        A half also connected to long vertices directly sends only part of its copies into the component.
        for (const auto &[v, node] : port_out) {
            bool only_short = std::all_of(v->begin(), v->end(),
                                          [&](const Edge &e) {return e.getFinish().size() < params.min_long;});
            if (only_short)
                network.addFixedStart(node, multiplicityOf(*v));
            else
                network.addBoundedStart(node, multiplicityOf(*v));
        }
        for (const auto &[v, node] : port_in) {
            bool only_short = true;
            for (const Edge &e : v->incoming())
                only_short = only_short && e.getStart().size() < params.min_long;
            if (only_short)
                network.addFixedEnd(node, multiplicityOf(*v));
            else
                network.addBoundedEnd(node, multiplicityOf(*v));
        }
        for (size_t i = 0; i < shorts.size(); i++) {
            const Vertex &u = *shorts[i];
            double end = longs.endCost(double(u.size()));
            double brk = params.break_cost_factor * end;
            network.addEnd(out[i], u.outDeg() == 0 ? end : brk);
            network.addStart(in[i], u.inDeg() == 0 ? end : brk);
        }
        bool solved = network.solve();
        VERIFY_MSG(solved, "Short vertex flow problem has no solution");
        std::vector<std::pair<const Vertex *, ShortVertexEstimate>> res;
        for (size_t i = 0; i < shorts.size(); i++) {
            ShortVertexEstimate est;
            est.multiplicity = network.multiplicity(arc[i]);
            est.add_cost = network.changeCost(arc[i], 1, ShortVertexMultiplicities::COST_CAP);
            est.remove_cost = est.multiplicity == 0 || est.multiplicity > 2 ? MultiplicityNetwork::INF :
                              network.changeCost(arc[i], -int(est.multiplicity), ShortVertexMultiplicities::COST_CAP);
            est.has_coverage = shorts[i]->hasCoverageInfo();
            est.component_size = shorts.size();
            res.emplace_back(shorts[i], est);
        }
        return res;
    }
}

ShortVertexMultiplicities ShortVertexMultiplicities::Estimate(logging::Logger &logger, size_t threads,
                                                              const AssemblyGraph &graph,
                                                              const LongVertexMultiplicities &longs,
                                                              const MultiplicityParams &params) {
    ShortVertexMultiplicities res;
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
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (size_t i = 0; i < to_solve.size(); i++)
        results[i] = SolveComponent(components[to_solve[i]], longs, sample_cost, params);
    size_t largest = 0;
    for (size_t i = 0; i < to_solve.size(); i++) {
        largest = std::max(largest, components[to_solve[i]].size());
        for (const auto &[v, est] : results[i]) {
            res.estimates[v] = est;
            if (mirrored[i])
                res.estimates[&v->rc()] = est;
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
    os << "vertex\tlength\tsamples\tcoverage\tmultiplicity\tadd_cost\tremove_cost\tcomponent_size";
    if (reference)
        os << "\ttrue_multiplicity\ttraversals_at_reference_ends\tmin_covered_fraction";
    os << "\n";
    for (const Vertex *v : vertices) {
        const ShortVertexEstimate &est = estimates.at(v);
        os << v->getInnerId() << "\t" << v->size() << "\t" << v->coverage_info.samples.calculateSize() << "\t"
           << (v->hasCoverageInfo() ? std::to_string(v->getSPGCoverage()) : "-") << "\t" << est.multiplicity << "\t"
           << CostStr(est.add_cost) << "\t" << CostStr(est.remove_cost) << "\t" << est.component_size;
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
            LongVertexMultiplicities::ReferenceCount count = reference(*v);
            bool real = count.traversals + count.at_ends > 0;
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
