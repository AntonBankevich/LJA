#include "reliable_path_correction.hpp"
#include "path_alternatives.hpp"
#include "sequences/edit_distance.hpp"

namespace ag {
    namespace {
//        The only thing this predicate consults is the vertex-level reliability marker: edges into a
//        vertex explicitly marked unreliable are off-limits, edges into a reliable or still-unknown
//        vertex are fair game (unknown is the normal state of a bulge/tip interior).
        bool isTraversable(const Edge &edge) {
            return edge.getFinish().reliability != VertexReliability::unreliable && edge.getStart().reliability != VertexReliability::unreliable;
        }

//        Picks the single alternative if there is only one, otherwise disambiguates by sequence
//        similarity to the original (same rule tournament_correction.cpp uses for coverage-based
//        alternatives, on the distances the search computed); keeps the original if the search found
//        nothing or the tournament is inconclusive.
        PartCorrection chooseAlternative(const GraphPath &original, std::vector<AlignedAlternative> &alternatives,
                                         bool gave_up, size_t max_cost, const Tournament &tournament) {
            PartCorrection res{original, "", PartOutcome::no_alternative};
            res.max_cost = max_cost;
            res.alternatives = alternatives.size();
            for (const AlignedAlternative &a: alternatives) {
                if (a.cost < res.best_cost) {
                    res.second_cost = res.best_cost;
                    res.best_cost = a.cost;
                } else if (a.cost < res.second_cost) {
                    res.second_cost = a.cost;
                }
            }
            if (gave_up) {
                res.outcome = PartOutcome::search_gave_up;
                return res;
            }
            if (alternatives.empty())
                return res;
            size_t winner = 0;
            res.outcome = PartOutcome::single;
            res.message = "s";
            if (alternatives.size() > 1) {
                winner = tournament.tournament(original.truncLen(), alternatives);
                if (winner == size_t(-1)) {
                    res.outcome = res.best_cost >= tournament.maxDist(original.truncLen()) ?
                                  PartOutcome::too_divergent : PartOutcome::ambiguous;
                    res.message = "";
                    return res;
                }
                res.outcome = PartOutcome::tournament;
                res.message = "m";
            }
            res.path = std::move(alternatives[winner].path);
            return res;
        }
    }

    PartCorrection ReliablePathCorrector::correctSegment(const GraphPath &segment) {
        VERIFY(segment.startClosed());
        VERIFY(segment.endClosed());
        const size_t inner_len = std::max(segment.truncLen(), segment.getFinish().size()) - segment.getFinish().size();
        const size_t max_cost = search_params.divergence.at(inner_len);
        bool gave_up = false;
        std::vector<AlignedAlternative> alternatives = FindAlignedBulgeAlternatives(
                segment, max_cost, isTraversable, search_params, &gave_up);
        return chooseAlternative(segment, alternatives, gave_up, max_cost, tournament);
    }

    PartCorrection ReliablePathCorrector::correctTip(const GraphPath &tip) {
        const size_t max_cost = search_params.divergence.at(tip.truncLen());
        bool gave_up = false;
        std::vector<AlignedAlternative> alternatives = FindAlignedTipAlternatives(
                tip, max_cost, isTraversable, search_params, &gave_up);
        return chooseAlternative(tip, alternatives, gave_up, max_cost, tournament);
    }
}
