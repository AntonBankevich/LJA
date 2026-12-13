#pragma once

#include "supregraph.hpp"
#include "assembly_graph/data_structures/suffix_tracker.hpp"
#include "common/logging.hpp"
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace spg {
//    A simple loop: a fork core (in- and out-degree 2) with a loop core -l_out-> body -l_in-> core through a body
//    with in- and out-degree 1, entered from outside by e_in and left by e_out. The walk through it is
//    e_in (l_out l_in)^n e_out for some number n >= 1 of body copies.
    struct SimpleLoop {
        ag::VertexId core;
        ag::VertexId body;
        ag::EdgeId e_in;
        ag::EdgeId l_out;
        ag::EdgeId l_in;
        ag::EdgeId e_out;
    };

//    The simple loop at core, if core has one. No vertex of the loop, nor its entrance start or exit finish, may coincide
//    with another or with another's rc, and the entrance and exit must lead to different vertices.
    std::optional<SimpleLoop> DetectSimpleLoop(ag::Vertex &core);

//    Number of body copies the coverage suggests, as a real number: the entrance start and exit finish give the
//    coverage of one copy; the body is traversed n times and the core n + 1 times, so both give an estimate of n, and
//    they are averaged with their lengths as weights. Negative if the neighbours have no coverage.
    double EstimateLoopCopies(const SimpleLoop &loop);

//    What ResolveLoops did with one candidate loop (in the order the candidates were found).
    struct LoopOutcome {
        ag::Vertex::id_type core = 0;
        ag::Vertex::id_type body = 0;
        size_t core_size = 0;
        size_t body_size = 0;
//        Coverage of the core, the body, the entrance start and the exit finish (-1 without coverage).
        double core_cov = -1;
        double body_cov = -1;
        double in_cov = -1;
        double out_cov = -1;
        double estimate = -1;
        size_t copies = 0;
//        Resolution steps made; the loop is unrolled into made copies if unrolled.
        size_t made = 0;
//        gone (an earlier unrolling removed it), out_of_range, no_read_record, bypassed, too_many_copies, lost_shape or
//        unrolled.
        std::string outcome;
//        Ids of the vertices of the loop's neighbourhood right after it was processed (they may disappear later).
        std::vector<ag::Vertex::id_type> after;
    };

//    Called with a picture name (loop_<i>_before / loop_<i>_after) and the vertices to draw around.
    using LoopDrawer = std::function<void(const std::string &, const std::vector<ag::VertexId> &)>;

//    Unrolls every simple loop of the graph into the number of body copies estimated from coverage, at least one (loops
//    estimated at more than max_copies are left alone). Each copy but the last is one resolveVertex that keeps
//    the loop pair (in a fresh core and body), the last one resolves the loop pair away. Plans never break a read: a
//    loop is left (possibly partly unrolled) when some read bypasses it, when the read support of the core is unknown,
//    or when the loop does not return to the simple shape after a step; reads going around more often than the
//    coverage says get the extra copies. Run on a merged graph (MergeAllSPG), single-threaded; leaves unmerged paths
//    behind. Returns the number of loops fully unrolled. If given, outcomes receives one entry per candidate, and draw
//    is called before and after each loop that still exists.
    size_t ResolveLoops(logging::Logger &logger, Supregraph &spg, ag::SuffixTracker &suffixes, size_t max_copies,
                        std::vector<LoopOutcome> *outcomes = nullptr, const LoopDrawer &draw = {});

//    The vertex with this inner id, invalid if there is none (linear in the graph size).
    ag::VertexId FindVertexById(Supregraph &spg, ag::Vertex::id_type id);
}
