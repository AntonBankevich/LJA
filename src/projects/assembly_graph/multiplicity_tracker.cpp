#include "multiplicity_tracker.hpp"
#include "assembly_graph.hpp"
#include "long_vertex_multiplicity.hpp"
#include "short_vertex_multiplicity.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

using namespace ag;

namespace {
    std::string Fixed(double x, int precision) {
        if (std::isinf(x))
            return "inf";
        std::ostringstream os;
        os << std::fixed << std::setprecision(precision) << x;
        return os.str();
    }

    void AddParts(std::vector<MultiplicityPart> &parts, const Vertex &v, const MultiplicityRecord &rec) {
        if (rec.conflicted())
            parts.insert(parts.end(), rec.conflict.begin(), rec.conflict.end());
        else
            parts.push_back({v.getInnerId(), v.size(), rec.multiplicity, rec.expected});
    }

//    The record of a vertex made from these vertices (see MultiplicityTracker::fireReplacePath); null if none of them
//    has a record.
    std::shared_ptr<const MultiplicityRecord> Combine(const std::vector<const Vertex *> &vertices) {
        const Vertex *longest = nullptr;
        bool conflict = false;
        double weighted = 0;
        double weight = 0;
        for (const Vertex *v : vertices) {
            const MultiplicityRecord *rec = GetMultiplicity(*v);
            if (rec == nullptr)
                continue;
            if (longest != nullptr && GetMultiplicity(*longest)->multiplicity != rec->multiplicity)
                conflict = true;
            conflict |= rec->conflicted();
            if (rec->expected >= 0) {
                weighted += rec->expected * double(v->size());
                weight += double(v->size());
            }
//            Ties go to the smaller |id|, so that the rc-mirrored merge picks the same part.
            if (longest == nullptr || v->size() > longest->size() ||
                (v->size() == longest->size() && std::abs(v->getInnerId()) < std::abs(longest->getInnerId())))
                longest = v;
        }
        if (longest == nullptr)
            return nullptr;
        auto res = std::make_shared<MultiplicityRecord>(*GetMultiplicity(*longest));
        res->inherited = true;
        res->expected = weight > 0 ? weighted / weight : -1;
        if (conflict) {
            res->conflict.clear();
            for (const Vertex *v : vertices) {
                const MultiplicityRecord *rec = GetMultiplicity(*v);
                if (rec != nullptr)
                    AddParts(res->conflict, *v, *rec);
            }
        }
        return res;
    }
}

const MultiplicityRecord *ag::GetMultiplicity(const Vertex &v) {
    return v.multiplicity.get();
}

std::string ag::MultiplicityLabel(const Vertex &v) {
    const MultiplicityRecord *rec = GetMultiplicity(v);
    if (rec == nullptr)
        return "";
    const std::string tag = rec->tag ? " [" + *rec->tag + "]" : "";
    if (rec->conflicted()) {
        std::string ms;
        std::string exps;
        for (const MultiplicityPart &part : rec->conflict) {
            ms += (ms.empty() ? "" : "|") + std::to_string(part.multiplicity);
            exps += (exps.empty() ? "" : "|") + (part.expected < 0 ? std::string("?") : Fixed(part.expected, 2));
        }
        return "m CONFLICT " + ms + " (exp " + exps + ")" + tag;
    }
    return "m=" + std::to_string(rec->multiplicity) + (rec->inherited ? "*" : "") + " exp " +
           (rec->expected < 0 ? std::string("?") : Fixed(rec->expected, 2)) + " (+" + Fixed(rec->increase_cost, 1) +
           (rec->is_long ? "/-" : "/0:") + Fixed(rec->decrease_cost, 1) + ")" + tag;
}

void MultiplicityTracker::record(logging::Logger &logger, const LongVertexMultiplicities &longs,
                                 const ShortVertexMultiplicities *shorts, const std::string &estimate_tag) {
    if (tag)
        logger.info() << conflicts->count << " merges joined vertices with different multiplicities since estimate \""
                      << *tag << "\"" << std::endl;
    conflicts->count = 0;
    tag = std::make_shared<const std::string>(estimate_tag);
    const double unit = longs.getModel().unit_coverage;
    size_t recorded = 0;
    for (Vertex &v : getGraph().verticesUnique()) {
        std::shared_ptr<MultiplicityRecord> rec;
        if (const MultiplicityEstimate *est = longs.get(v)) {
            rec = std::make_shared<MultiplicityRecord>();
            rec->multiplicity = est->multiplicity;
            rec->expected = est->expected;
            rec->increase_cost = est->increase_cost;
            rec->decrease_cost = est->decrease_cost;
            rec->is_long = true;
        } else if (const ShortVertexEstimate *est = shorts == nullptr ? nullptr : shorts->get(v)) {
            rec = std::make_shared<MultiplicityRecord>();
            rec->multiplicity = est->multiplicity;
            rec->expected = est->has_coverage && unit > 0 ? v.getSPGCoverage() / unit : -1;
            rec->increase_cost = est->add_cost;
            rec->decrease_cost = est->remove_cost;
        }
        if (rec) {
            rec->tag = tag;
            recorded++;
        }
        v.multiplicity = rec;
        v.rc().multiplicity = rec;
    }
    logger.info() << "Recorded multiplicity estimate \"" << estimate_tag << "\" on " << recorded
                  << " vertices (rc pairs)" << std::endl;
}

void MultiplicityTracker::startConflictLog(const std::experimental::filesystem::path &file) {
    std::lock_guard<std::mutex> guard(conflicts->mutex);
    conflicts->file = std::make_unique<std::ofstream>(file);
}

void MultiplicityTracker::logConflict(const Vertex &v, const MultiplicityRecord &rec) {
    if (!v.isCanonical())
        return;
    conflicts->count++;
    std::lock_guard<std::mutex> guard(conflicts->mutex);
    if (conflicts->file == nullptr)
        return;
    std::ostream &os = *conflicts->file;
    os << (rec.tag ? *rec.tag : "-") << "\t" << v.getInnerId() << "\t" << v.size();
    for (const MultiplicityPart &part : rec.conflict)
        os << "\t" << part.id << ":" << part.length << ":" << part.multiplicity << ":" << Fixed(part.expected, 2);
    os << "\n";
}

void MultiplicityTracker::fireEdgeToSupreVertex(Vertex &v, Edge &e) {
    v.multiplicity = Combine({&e.getStart(), &e.getFinish()});
    if (v.multiplicity && v.multiplicity->conflicted())
        logConflict(v, *v.multiplicity);
}

void MultiplicityTracker::fireReplacePath(const PathReplacement &rep) {
    const RAGraphPath &old_path = rep.oldPath();
    std::vector<const Vertex *> merged;
    for (size_t i = 0; i <= old_path.size(); i++) {
        if (rep.survives(i) && i != rep.dominantOldIndex())
            continue;
        merged.push_back(&old_path.getVertex(i));
    }
    Vertex &dominant = rep.getDominant();
    dominant.multiplicity = Combine(merged);
//    A conflict is logged when this merge joins records; one that is only carried along was logged before.
    const size_t joined = std::count_if(merged.begin(), merged.end(),
                                        [](const Vertex *v) {return GetMultiplicity(*v) != nullptr;});
    if (dominant.multiplicity && dominant.multiplicity->conflicted() && joined >= 2)
        logConflict(dominant, *dominant.multiplicity);
}

void MultiplicityTracker::fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) {
    for (const auto &rec : resolution)
        rec.first->multiplicity = nullptr;
}

void MultiplicityTracker::fireCutVertex(const VertexCut &cut) {
    const MultiplicityRecord *rec = GetMultiplicity(cut.oldVertex());
    if (rec == nullptr) {
        cut.newVertex().multiplicity = nullptr;
        return;
    }
    auto res = std::make_shared<MultiplicityRecord>(*rec);
    res->inherited = true;
    cut.newVertex().multiplicity = res;
}

bool MultiplicityTracker::checkConsistency(std::ostream &os) {
    size_t errors = 0;
    for (Vertex &v : getGraph().vertices()) {
        const MultiplicityRecord *a = GetMultiplicity(v);
        const MultiplicityRecord *b = GetMultiplicity(v.rc());
        if ((a == nullptr) != (b == nullptr) || (a != nullptr && a->multiplicity != b->multiplicity)) {
            errors++;
            os << "Multiplicity records of vertex " << v.getInnerId() << " and its rc differ\n";
        }
    }
    if (errors > 0)
        os << "Multiplicity record inconsistency: " << errors << " violation(s) found" << std::endl;
    return errors == 0;
}
