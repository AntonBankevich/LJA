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
//        nothing or the tournament is inconclusive. original_size is the length the divergence limit was taken for;
//        candidates are compared without their last common_suffix letters.
        PartCorrection chooseAlternative(const GraphPath &original, std::vector<AlignedAlternative> &alternatives,
                                         bool gave_up, size_t max_cost, const Tournament &tournament,
                                         size_t original_size, size_t common_suffix) {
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
                const Sequence seq = original.truncSeq();
                VERIFY(seq.size() >= common_suffix);
                winner = tournament.tournament(original_size, seq.Subseq(0, seq.size() - common_suffix), alternatives,
                                               common_suffix);
                if (winner == size_t(-1)) {
                    res.outcome = res.best_cost >= tournament.maxDist(original_size) ?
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
//        The segment and every alternative spell I + F or a suffix of F, so they share the last common_suffix letters
//        of F; the tournament compares what is left, and measures divergence on the same length as the search.
        size_t common_suffix = std::min(segment.getFinish().size(), segment.truncLen());
        for (const AlignedAlternative &a: alternatives)
            common_suffix = std::min(common_suffix, a.path.truncLen());
        return chooseAlternative(segment, alternatives, gave_up, max_cost, tournament, inner_len, common_suffix);
    }

    PartCorrection ReliablePathCorrector::correctTip(const GraphPath &tip) {
        const size_t max_cost = search_params.divergence.at(tip.truncLen());
        bool gave_up = false;
        std::vector<AlignedAlternative> alternatives = FindAlignedTipAlternatives(
                tip, max_cost, isTraversable, search_params, &gave_up);
        PartCorrection res = chooseAlternative(tip, alternatives, gave_up, max_cost, tournament, tip.truncLen(), 0);
        if (trimsDissimilarTips() &&
            (res.outcome == PartOutcome::no_alternative || res.outcome == PartOutcome::too_divergent))
            res.long_alternative = dissimilarWithLongAlternative(tip);
        return res;
    }

    bool ReliablePathCorrector::dissimilarWithLongAlternative(const GraphPath &tip) const {
        if (dissimilarity && dissimilarity->at(tip.truncLen()) > search_params.divergence.at(tip.truncLen())) {
            AlignedSearchParams loose = search_params;
            loose.divergence = *dissimilarity;
            bool gave_up = false;
            const std::vector<AlignedAlternative> similar = FindAlignedTipAlternatives(
                    tip, dissimilarity->at(tip.truncLen()), isTraversable, loose, &gave_up);
            if (gave_up || !similar.empty())
                return false;
        }
        return HasLongAlternativeTip(tip, tip.truncLen(), isTraversable, search_params.max_steps);
    }
}
