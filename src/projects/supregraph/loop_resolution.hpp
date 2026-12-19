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

//    A component loop: a fork core v (in- and out-degree 2, not its own rc) whose removal leaves a small component S
//    attached only to v and rc(v): v -l_out-> S -l_in-> v, entered from outside by e_in and left by e_out, the edges of
//    S to the rest of the graph being only l_out, l_in and, if S is its own rc, their rc. S has no tips. A simple
//    loop is the case of S being one vertex; a hairpin inside S (S its own rc) makes the walk through S ambiguous, but
//    the genome still goes e_in, through S, back into v and e_out if v has two copies.
    struct ComponentLoop {
//        loop.body is the vertex of S that l_out leads into.
        SimpleLoop loop;
//        Both strands of S if S is its own rc.
        std::vector<ag::VertexId> component;
//        Vertices and total length of S counted up to rc.
        size_t vertices = 0;
        size_t length = 0;
    };

//    The component loop at core with S of at most max_vertices vertices and max_length bp (both up to rc), if core has
//    one. The entrance start and the exit finish must be distinct from each other and from core, up to rc.
    std::optional<ComponentLoop> DetectComponentLoop(ag::Vertex &core, size_t max_vertices, size_t max_length);

//    Multiplicity of a vertex as the min-cost flow estimates it; nullopt if there is no estimate.
    struct FlowMultiplicity {
        size_t multiplicity = 0;
//        Long vertex with an estimate or a short vertex ShortVertexMultiplicities::trustedVertices trusts.
        bool reliable = false;
//        The solution starts or ends genome copies at the vertex at the break cost.
        bool breaks = false;
    };
    using FlowMultiplicityLookup = std::function<std::optional<FlowMultiplicity>(const ag::Vertex &)>;

//    What ResolveLoops / ResolveComponentLoops did with one candidate loop (in the order the candidates were found).
    struct LoopOutcome {
//        simple or component
        std::string kind = "simple";
        ag::Vertex::id_type core = 0;
//        For a component loop, the vertex of S the loop enters, its size the total length of S.
        ag::Vertex::id_type body = 0;
        size_t core_size = 0;
        size_t body_size = 0;
//        Vertices of S up to rc (1 for a simple loop).
        size_t component_vertices = 1;
//        Coverage of the core, the body, the entrance start and the exit finish (-1 without coverage).
        double core_cov = -1;
        double body_cov = -1;
        double in_cov = -1;
        double out_cov = -1;
        double estimate = -1;
        size_t copies = 0;
//        Resolution steps made; the loop is unrolled into made copies if unrolled.
        size_t made = 0;
//        Simple: gone (an earlier unrolling removed it), out_of_range, no_read_record, bypassed, too_many_copies,
//        lost_shape or unrolled. Component: gone, no_estimate, core_not_2, neighbour_not_unique, breaks_inside,
//        no_read_record, bypassed, reads_around or resolved.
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

//    Resolves every component loop (that is not a simple loop) whose core has multiplicity 2 (no reliability needed),
//    whose entrance start and exit finish are reliably unique, and none of whose S vertices has a break, by one
//    resolveVertex: e_in -> l_out and l_in -> e_out. Plans never break a read: a loop is left when a read bypasses
//    the core (e_in -> e_out) or goes around (l_in -> l_out), or when the read support is unknown. multiplicities must
//    describe the current graph; resolving a loop changes only its own core, so the estimates of the other candidates
//    stay valid. Same run conditions, outcomes and pictures (cloop_<i>_before/after) as ResolveLoops. Returns the
//    number of loops resolved.
    size_t ResolveComponentLoops(logging::Logger &logger, Supregraph &spg, ag::SuffixTracker &suffixes,
                                 const FlowMultiplicityLookup &multiplicities, size_t max_vertices, size_t max_length,
                                 std::vector<LoopOutcome> *outcomes = nullptr, const LoopDrawer &draw = {});

//    The vertex with this inner id, invalid if there is none (linear in the graph size).
    ag::VertexId FindVertexById(Supregraph &spg, ag::Vertex::id_type id);
}
