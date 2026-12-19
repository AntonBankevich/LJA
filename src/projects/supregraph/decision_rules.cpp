#include <assembly_graph/ag_algorithms.hpp>
#include <assembly_graph/multiplicity_tracker.hpp>
#include "decision_rules.hpp"

//size_t spg::ChainRule::getDiveSize(spg::Edge &edge) {
//    size_t res = 0;
//    VERIFY(storage->getReadPositions(edge).size() == storage->getReadPositions(edge.rc()).size());
//    for(auto it : storage->getReadPositions(edge)) {
//        ReadDirection dir = it.first;
//        PathIterator pos = it.second;
//        if(pos == dir.begin() && dir.cutLeft() <= edge.getStart().size())
//            res = std::max(res, edge.getStart().size() - dir.cutLeft());
//    }
//    return res;
//}
//
//spg::VertexResolutionPlan spg::ChainRule::judgeNontrivial(spg::Vertex &v) {
//    VertexResolutionPlan res(v);
//    bool has_covering = false;
//    for(auto it : storage->getPassing(v)) {
//        res.add(*it.edges.first, *it.edges.second);
//        has_covering = true;
//    }
//    std::vector<Segment<Vertex>> segs = storage->getInnerReads(v);
//    std::cout << segs << std::endl;
//    std::sort(segs.begin(), segs.end());
//    bool has_unpassable = false;
//    for(Edge &inc : v.incoming()) {
//        size_t max = getDiveSize(inc.rc());
//        std::cout << "incoming " << inc.rc().getId() << std::endl;
//        for(auto it : storage->getReadPositions(inc.rc()))
//            std::cout << it.second.str() << std::endl;
//        for(Segment<Vertex> &p : segs) {
//            if(max >= p.left + k) {
//                max = std::max(max, p.right);
//            }
//        }
//        bool all_unpassable = true;
//        for(Edge &out : v) {
//            std::cout << "outgoing " << out.getId() << std::endl;
//            for(auto it : storage->getReadPositions(out))
//                std::cout << it.second.str() << std::endl;
//            size_t min = getDiveSize(out);
//            std::cout << min << std::endl;
//            min = v.size() - min;
//            std::cout <<min << std::endl;
//            if(min + k <= max) {
//                res.add(inc, out);
//                all_unpassable = false;
//            } else {
//                has_unpassable = true;
//            }
//        }
//        VERIFY(!all_unpassable || res.incConnected(inc));
//    }
//    if(has_covering || has_unpassable)
//        return std::move(res);
//    else
//        return {v};
//}

void spg::AndreyRule::loopHeuristic(spg::VertexResolutionPlan &res) const {
    Vertex &core = res.getCore();
    size_t loop_cnt = 0;
    ag::EdgeId loop_start;
    ag::EdgeId loop_end;
    for(Edge &eout : core)
        for(Edge &einc : core.incoming())
            if(eout.getFinish() == einc.getStart()) {
                loop_start = eout.getId();
                loop_end = einc.getId();
                break;
            }
    if(loop_start.valid() && loop_end.valid() && unique_storage->isUnique(loop_start->getFinish())) {
        if(core.inDeg() == 2)
            for(Edge &e : core.incoming())
                if(e != *loop_end)
                    res.add(e, *loop_start);
        if(core.outDeg() == 2)
            for(Edge &e : core)
                if(e != *loop_start)
                    res.add(*loop_end, e);
    }
}

bool spg::AndreyRule::isUnique(const ag::Vertex &v) const {
    if (unique_storage->isUnique(v))
        return true;
    if (!multiplicity_unique)
        return false;
    const ag::MultiplicityRecord *record = ag::GetMultiplicity(v);
    return record != nullptr && !record->conflicted() && record->multiplicity == 1;
}

//This method checks whether all but one incoming edges are connected in the plan and unique
ag::EdgeId spg::AndreyRule::getUniqueDisconnectedInc(const spg::VertexResolutionPlan &plan) {
    Vertex &v = plan.getCore();
    ag::EdgeId res;
    for(Edge &e: v.incoming()) {
        if(plan.incConnected(e)) {
            if (!isUnique(e.getStart()))
                return {};
        } else {
            if(res.valid())
                return {};
            else
                res = e.getId();
        }
    }
    if (res.valid() && multiplicity_unique) {
        const ag::MultiplicityRecord *record = ag::GetMultiplicity(res->getStart());
        if (record != nullptr && !record->conflicted() && record->multiplicity == 0)
            return {};
    }
    return res;
}

void spg::AndreyRule::uniqueHeuristic(spg::VertexResolutionPlan &res) {
    ag::EdgeId disconnected_inc = getUniqueDisconnectedInc(res);
    ag::EdgeId disconnected_out = getUniqueDisconnectedInc(res.RC());
    if(disconnected_inc.valid() && disconnected_out.valid()) {
        res.add(*disconnected_inc, disconnected_out->rc());
    }
}

bool checkForwardLoop(ag::Vertex &v) {
    if(v.outDeg() != 1)
        return false;
    ag::Vertex &next = v.frontVertex();
    if(next.isJunction())
        return false;
    return next.frontVertex() == v;
}
void spg::AndreyRule::noChoiceHeuristic(spg::VertexResolutionPlan &res) {
    Vertex &core = res.getCore();
    // if(core.inDeg() == 1 && core.size() < 40000 && !checkForwardLoop(core.rc())) {
    if(core.inDeg() == 1 && !checkForwardLoop(core.rc())) {
        for(Edge &edge : core) {
            res.add(*core.incoming().begin(), edge);
        }
    }
    // if(core.outDeg() == 1 && core.size() < 40000 && !checkForwardLoop(core)) {
    if(core.outDeg() == 1 && !checkForwardLoop(core)) {
        for(Edge &edge : core.incoming()) {
            res.add(edge, core.front());
        }
    }
}

spg::VertexResolutionPlan spg::AndreyRule::judgeNontrivial(spg::Vertex &v) {
    VertexResolutionPlan res(v);
    for(Edge &edge : v.incoming()) {
        const ag::SuffixRecord &rec = suffixes->getSuffixRecord(edge);
        for(Edge &out : v) {
            size_t support = rec.countStartsWith(ag::GraphPath(out));
            if(support) {
                res.add(edge, out, support);
            }
        }
    }
    if (!res.allConnected()) loopHeuristic(res);
    if (!res.allConnected()) uniqueHeuristic(res);
    // if (!res.allConnected()) noChoiceHeuristic(res);
    if(res.allConnected())
        return std::move(res);
//    Edges still unpaired are detached if their far vertices are bad. No read pairs them, so no read leaves the core by
//    another edge after entering by one of them: cutting their hanging vertices breaks no read.
    if (res.empty())
        return {v};
    for (Edge &edge : v.incoming())
        if (!res.incConnected(edge) && !detachable(edge.getStart()))
            return {v};
    for (Edge &edge : v)
        if (!res.outConnected(edge) && !detachable(edge.getFinish()))
            return {v};
    return std::move(res);
}

bool spg::AndreyRule::detachable(const ag::Vertex &far) const {
    return far.hasCoverageInfo() && far.getSPGCoverage() < detach_coverage;
}

bool spg::AndreyRule::judgeFlip(ag::GraphPath path) {
    VERIFY(path.valid() && path.startClosed() && path.endClosed());
    VERIFY(path.getStart().inDeg() > 1);
    VERIFY(path.getFinish().outDeg() > 2);
    VERIFY(path.empty() || path.getStart().outDeg() == 1);
    VERIFY(path.empty() || path.getFinish().inDeg() == 1);
    for (Edge &edge : path.getStart().incoming()) {
        const ag::SuffixRecord &rec = suffixes->getSuffixRecord(edge);
        for (auto &suffix_rec : rec) {
            if (suffix_rec.second > 0 && suffix_rec.first.size() > path.getFSplits().size())
                return true;
        }
    }
    return false;
}


ag::VertexResolutionPlan spg::ObviousRule::judgeNontrivial(Vertex &v) {
    VertexResolutionPlan res(v);
    size_t min_support = -1;
    bool simmple = true;
    for(Edge &edge : v.incoming()) {
        const ag::SuffixRecord &rec = suffixes->getSuffixRecord(edge);
        size_t connections = 0;
        for(Edge &out : v) {
            size_t support = rec.countStartsWith(ag::GraphPath(out));
            if (support > 0) {
                res.add(edge, out, support);
                min_support = std::min(min_support, support);
                connections++;
            }
        }
        if (connections == 0) return {v};
        if (connections != 1) simmple = false;
    }
    if (simmple && min_support >= simple_support && v.size() <= max_simple_length) return res;
    if (!simmple && min_support >= complex_support && v.size() <= max_complex_length) return res;
    return {v};
}

bool spg::ObviousRule::judgeFlip(ag::GraphPath path) {
    VERIFY(path.valid() && path.startClosed() && path.endClosed());
    VERIFY(path.getStart().inDeg() > 1);
    VERIFY(path.getFinish().outDeg() > 2);
    VERIFY(path.empty() || path.getStart().outDeg() == 1);
    VERIFY(path.empty() || path.getFinish().inDeg() == 1);
    for (Edge &edge : path.getStart().incoming()) {
        const ag::SuffixRecord &rec = suffixes->getSuffixRecord(edge);
        for (auto &suffix_rec : rec) {
            if (suffix_rec.second > 0 && suffix_rec.first.size() > path.getFSplits().size())
                return true;
        }
    }
    return false;
}
