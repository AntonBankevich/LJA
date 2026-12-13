#include "abstract_decision_rule.hpp"
#include <algorithm>

namespace {
//    The smallest left cut of the reads starting in v (non-empty paths and subreads): how far v's start can be cut.
    size_t SmallestLeftCut(const ag::AlignedReadStorage &reads, ag::Vertex &v) {
        size_t res = v.size();
        for (const ag::AlignedReadDirection &dir : reads.getOutgoingReads(v))
            res = std::min(res, dir.leftCut());
        for (const ag::AlignedReadDirection &dir : reads.getSubstringReads(v.getId()))
            res = std::min(res, dir.leftCut());
        return res == v.size() ? 0 : res;
    }
}

std::pair<size_t, size_t> spg::DecisionRule::judgeCuts(const ag::AlignedReadStorage &reads, ag::Vertex &v, bool start,
                                                       bool end) const {
    if (v == v.rc())
        return {0, 0};
    for (ag::Edge &e : v)
        if (e.getFinish() == v || e.getFinish() == v.rc())
            return {0, 0};
    for (ag::Edge &e : v.incoming())
        if (e.getStart() == v || e.getStart() == v.rc())
            return {0, 0};
    size_t start_cut = start && v.inDeg() == 0 ? SmallestLeftCut(reads, v) : 0;
    size_t end_cut = end && v.outDeg() == 0 ? SmallestLeftCut(reads, v.rc()) : 0;
    for (ag::Edge &e : v)
        start_cut = std::min(start_cut, e.rc().truncSize() == 0 ? 0 : e.rc().truncSize() - 1);
    for (ag::Edge &e : v.incoming())
        end_cut = std::min(end_cut, e.truncSize() == 0 ? 0 : e.truncSize() - 1);
    const size_t k = v.size() >= reads.getK() ? reads.getK() : v.size();
    const size_t room = v.size() - k;
    if (start_cut + end_cut > room) {
        start_cut = std::min(start_cut, room);
        end_cut = room - start_cut;
    }
    return {start_cut, end_cut};
}

//TODO: move filling from read set here.
//TODO: add edge detachment to resolution plan and move final check here.
ag::VertexResolutionPlan spg::DecisionRule::judge(ag::Vertex &v) {
    // if (v.outDeg() == 1 && !checkForkForward(v))
    //     return {v};
    // if (v.rc().outDeg() == 1 && !checkForkForward(v.rc()))
    //     return {v};
//    These two VERIFYs used to assume judge() is only ever called with both sides branching -- not true
//    at small scale (e.g. n-in-1-out/1-in-n-out core vertices), so removed for now; the dispatch below
//    already handles every degree combination without them.
    // if (v.inDeg() == 1 && v.outDeg() > 1) {
    //     if (judgeFlip(v.incFrontVertex()))
    //         return VertexResolutionPlan::SimplePlan(v);
    //     else
    //         return {v};
    // }
    // if (v.inDeg() > 1 && v.outDeg() == 1) {
    //     if (judgeFlip(v.frontVertex()))
    //         return VertexResolutionPlan::SimplePlan(v);
    //     else
    //         return {v};
    // }
    if (v.inDeg() <= 1 && v.outDeg() <= 1)
        return VertexResolutionPlan::SimplePlan(v);
    if (v.inDeg() == 0 || v.outDeg() == 0 && v.inDeg() + v.outDeg() > 1)
        return {v};
    return judgeNontrivial(v);
}