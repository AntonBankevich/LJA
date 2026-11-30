#include "reliable_vertex_correction.hpp"
#include "common/string_utils.hpp"
#include <iomanip>
#include <sstream>

namespace ag {
    namespace {
        std::vector<std::pair<PathPosition, PathPosition>> findUnreliableRegions(const GraphPath &read_path) {
            std::vector<std::pair<PathPosition, PathPosition>> res;
            PathPosition pos = read_path.firstPosition();
            while(pos != read_path.endPosition()) {
                if (pos.getVertex().reliability == VertexReliability::unreliable) {
                    PathPosition left = pos;
                    PathPosition right = pos;
                    while(left != read_path.firstPosition() && (left-1).getVertex().reliability != VertexReliability::reliable) {
                        --left;
                    }
                    while(right != read_path.lastPosition() && (right+1).getVertex().reliability != VertexReliability::reliable) {
                        ++right;
                    }
                    res.emplace_back(left, right);
                    pos = right;
                }
                ++pos;
            }
            return res;
        }

//        Maximal stretches of the read without reliable vertices that contain no unreliable vertex either (only
//        unknown ones): they are never corrected.
        size_t countUnexaminedStretches(const GraphPath &read_path) {
            size_t res = 0;
            bool in_stretch = false;
            bool has_unreliable = false;
            for (PathPosition pos = read_path.firstPosition(); pos != read_path.endPosition(); ++pos) {
                VertexReliability r = pos.getVertex().reliability;
                if (r == VertexReliability::reliable) {
                    if (in_stretch && !has_unreliable)
                        res++;
                    in_stretch = false;
                    has_unreliable = false;
                } else {
                    in_stretch = true;
                    has_unreliable = has_unreliable || r == VertexReliability::unreliable;
                }
            }
            if (in_stretch && !has_unreliable)
                res++;
            return res;
        }

        bool hasReliable(const GraphPath &read_path) {
            for (PathPosition pos = read_path.firstPosition(); pos != read_path.endPosition(); ++pos)
                if (pos.getVertex().reliability == VertexReliability::reliable)
                    return true;
            return false;
        }

        size_t countUnreliable(const GraphPath &path) {
            size_t res = 0;
            for (PathPosition pos = path.firstPosition(); pos != path.endPosition(); ++pos)
                if (pos.getVertex().reliability == VertexReliability::unreliable)
                    res++;
            return res;
        }

        std::string CostStr(size_t cost) {
            return cost == size_t(-1) ? "-" : std::to_string(cost);
        }

//        A tip is its anchor (the reliable vertex it starts at) and the read's sequence after the anchor. path runs from
//        the anchor to the read's end; the result is the minimal path from the anchor covering that sequence, with no
//        cut at the anchor (sample segments are not considered). Empty if no sequence remains after the anchor.
        GraphPath TipAfterAnchor(GraphPath path) {
            path.setCutLeft(0);
            size_t cut = path.rightCut();
            path.setCutRight(0);
            while (!path.empty() && path.backEdge().truncSize() <= cut) {
                cut -= path.backEdge().truncSize();
                path.pop_back();
            }
            path.setCutRight(cut);
            return path;
        }
    }

    const char *PartOutcomeName(PartOutcome outcome) {
        switch (outcome) {
            case PartOutcome::no_sequence: return "no_sequence";
            case PartOutcome::no_alternative: return "no_alternative";
            case PartOutcome::search_gave_up: return "search_gave_up";
            case PartOutcome::too_divergent: return "too_divergent";
            case PartOutcome::ambiguous: return "ambiguous";
            case PartOutcome::single: return "single";
            case PartOutcome::tournament: return "tournament";
            default: return "?";
        }
    }

    void AbstractReliableVertexSplittingCorrectionAlgorithm::setReport(const std::experimental::filesystem::path &path) {
        report.open(path);
        report << "read\tpart\tlength\toutcome\talternatives\tbest_cost\tsecond_cost\tmax_cost\tfirst_vertex"
                  "\tlast_vertex\tunreliable_vertices\n";
    }

    void AbstractReliableVertexSplittingCorrectionAlgorithm::record(const std::string &name, Part part,
                                                                     const GraphPath &original,
                                                                     const PartCorrection &correction) {
        size_t o = size_t(correction.outcome);
        outcome_count[part][o] += 1;
        outcome_length[part][o] += original.truncLen();
        if (!report.is_open())
            return;
        static const char *part_names[] = {"tip_in", "tip_out", "bulge"};
        std::ostringstream line;
        line << name << "\t" << part_names[part] << "\t" << original.truncLen() << "\t"
             << PartOutcomeName(correction.outcome) << "\t" << correction.alternatives << "\t"
             << CostStr(correction.best_cost) << "\t" << CostStr(correction.second_cost) << "\t"
             << CostStr(correction.max_cost) << "\t" << original.getStart().getInnerId() << "\t"
             << original.getFinish().getInnerId() << "\t" << countUnreliable(original) << "\n";
        std::lock_guard<std::mutex> guard(report_lock);
        report << line.str();
    }

    void AbstractReliableVertexSplittingCorrectionAlgorithm::finish(logging::Logger &logger) {
        if (report.is_open())
            report.close();
        logger.info() << "Correction outcomes of " << getName() << ": " << reads_without_reliable
                      << " reads without reliable vertices left as they are; " << unexamined_stretches
                      << " stretches with only unknown vertices (in " << reads_with_unexamined
                      << " reads) not examined" << std::endl;
        logger.info() << "outcome            tips_in  (length)   tips_out  (length)     bulges  (length)" << std::endl;
        for (size_t o = 0; o < size_t(PartOutcome::size); o++) {
            std::ostringstream line;
            line << std::left << std::setw(16) << PartOutcomeName(PartOutcome(o)) << std::right;
            for (size_t p = 0; p < parts; p++)
                line << std::setw(11) << outcome_count[p][o].load() << std::setw(10)
                     << ("(" + std::to_string(outcome_length[p][o].load() / 1000) + "kb)");
            logger.info() << line.str() << std::endl;
        }
    }

    std::string AbstractReliableVertexSplittingCorrectionAlgorithm::correctRead(const std::string &name,
                                                                                 ag::GraphPath &read_path) {
        const size_t unexamined = countUnexaminedStretches(read_path);
        if (unexamined > 0) {
            unexamined_stretches += unexamined;
            reads_with_unexamined += 1;
        }
        if (!hasReliable(read_path)) {
            reads_without_reliable += 1;
            return "";
        }
        std::vector<std::pair<PathPosition, PathPosition>> unreliable_regions = findUnreliableRegions(read_path);
        std::vector<std::string> messages;
        GraphPath corrected;
        if (unreliable_regions.empty())
            return "";
        PathPosition prev_pos = read_path.firstPosition();
        for (std::pair<PathPosition, PathPosition> region : unreliable_regions) {
            if (region.first != read_path.firstPosition() && region.first - 1 != prev_pos) {
                corrected += read_path.subPath(prev_pos, region.first - 1);
            }
            prev_pos = region.second + 1;
            if (region.first == read_path.firstPosition()) {
                VERIFY(!corrected.valid());
                GraphPath tip = TipAfterAnchor(read_path.subPath(region.first, region.second + 1).RC());
                if (tip.empty()) {
//                    Nothing of the read before the anchor: kept as it is. The read's right cut, if the anchor is its last
//                    vertex, comes back with that vertex after the loop.
                    record(name, tip_in, tip, {tip, "", PartOutcome::no_sequence});
                    GraphPath kept = read_path.subPath(region.first, region.second + 1);
                    kept.setCutRight(0);
                    corrected += kept;
                } else {
                    PartCorrection tc = correctTip(tip);
                    record(name, tip_in, tip, tc);
                    VERIFY(tc.path.getStart() == tip.getStart());
                    if(!tc.message.empty()) {
                        messages.emplace_back("i" + tc.message);
                        VERIFY(tip != tc.path);
                    }
                    corrected += tc.path.RC();
                }
            } else if (region.second == read_path.lastPosition()) {
                GraphPath tail = read_path.subPath(region.first - 1, region.second);
                GraphPath tip = TipAfterAnchor(tail);
                if (tip.empty()) {
//                    Nothing of the read after the anchor: kept as it is.
                    record(name, tip_out, tip, {tip, "", PartOutcome::no_sequence});
                    corrected += tail;
                } else {
                    PartCorrection tc = correctTip(tip);
                    record(name, tip_out, tip, tc);
                    VERIFY(tc.path.getStart() == tip.getStart());
                    if(!tc.message.empty()) {
                        messages.emplace_back("o" + tc.message);
                        VERIFY(tip != tc.path);
                    }
//                    If the anchor is the read's first vertex, the read's left cut lies in it.
                    tc.path.setCutLeft(tail.leftCut());
                    corrected += tc.path;
                }
            } else {
                GraphPath segment = read_path.subPath(region.first - 1, region.second + 1);
                VERIFY(segment.getStart().reliability == VertexReliability::reliable);
                VERIFY(segment.getFinish().reliability == VertexReliability::reliable);
//                In a supregraph a read may start or end inside a reliable vertex, so a segment reaching the read's end
//                inherits its cut. The segment is corrected closed (it keeps its end vertices); the left cut is put back,
//                the right one comes back with the read's last vertex, appended after the loop.
                GraphPath closed = segment;
                closed.setCutLeft(0);
                closed.setCutRight(0);
                PartCorrection sc = correctSegment(closed);
                record(name, bulge, closed, sc);
                VERIFY(sc.path.getStart() == segment.getStart() && sc.path.getFinish() == segment.getFinish());
                if(!sc.message.empty()) {
                    messages.emplace_back("b" + sc.message);
                    VERIFY(closed != sc.path);
                }
                sc.path.setCutLeft(segment.leftCut());
                corrected += sc.path;
            }
        }
        if (prev_pos != read_path.endPosition()) {
            corrected += read_path.subPath(prev_pos, read_path.lastPosition());
        }
        if(messages.empty())
            return "";
        read_path = std::move(corrected);
        return join("_", messages);
    }
}
