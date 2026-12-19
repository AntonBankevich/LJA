// History of a place from an operation log (ag::OperationLog, written with --operation-log true).
//
// operation_history --log <stage dir>/operation_log --at <part> (--vertices v1,v2,... | --window name:from-to)
//                   --out <dir> [--from <part>] [--to <part>] [--long 40000] [--max-vertices 400]
//
// The place is given at the start of part <at> (its dump): vertex ids, or the vertices whose tooltip carries a fragment
// of the tracked window <name> (debug runs with --paths) overlapping [from, to] in window coordinates, with the ends of
// such edges. It is extended to its lineage: every vertex the place's vertices were made from (ancestors) or became
// (descendants) between <from> and <to>, both strands. The history is replayed with dot_viewer's OperationIndex (an
// operation and its rc mirror are one event); every event touching the lineage gets a picture before and after it, and
// a part start where labels of the lineage changed gets one picture. A picture is the neighbourhood of the event's
// vertices (or of the lineage, at part starts) explored without regard to direction and cut only at long vertices
// (size >= --long, kept as double boxes) or at --max-vertices. Outlines: lineage red, the event's removed vertices
// blue, its new vertices green. Writes NNNN_<part>_<what>.dot and events.tsv to <out>.
#include <operation_index.hpp>
#include <common/cl_parser.hpp>
#include <common/string_utils.hpp>
#include <common/verify.hpp>
#include <experimental/filesystem>
#include <algorithm>
#include <deque>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <unordered_set>
#include <vector>

namespace fs = std::experimental::filesystem;
using dot_viewer::DotEscape;
using dot_viewer::Idx;
using dot_viewer::OperationIndex;
using dot_viewer::TimelineState;

namespace {
    struct Settings {
        size_t long_size;
        size_t max_vertices;
    };

    size_t PartIndex(const OperationIndex &ix, const std::string &name) {
        for (size_t i = 0; i < ix.parts().size(); i++) {
            const std::string &p = ix.parts()[i].name;
            if (p == name || p.substr(p.find('_') + 1) == name)
                return i;
        }
        VERIFY_MSG(false, "No part " + name + " in the operation log");
        return 0;
    }

    std::string Ids(const OperationIndex &ix, const std::vector<Idx> &vs) {
        std::string res;
        for (Idx v : vs)
            res += (res.empty() ? "" : ",") + std::to_string(ix.vertices()[v].id);
        return res.empty() ? "-" : res;
    }

//    The neighbourhood of the alive seeds, explored without regard to direction, not beyond long vertices.
    std::set<Idx> Neighbourhood(const OperationIndex &ix, const TimelineState &st, const std::vector<Idx> &seeds,
                                const Settings &settings, bool &capped) {
        std::set<Idx> kept;
        std::deque<Idx> queue;
        for (Idx s : seeds)
            if (st.vertexAlive(s) && kept.insert(s).second)
                queue.push_back(s);
        capped = false;
        while (!queue.empty() && !capped) {
            const Idx v = queue.front();
            queue.pop_front();
            if (ix.vertices()[v].size >= settings.long_size)
                continue;
            for (Idx w : st.neighbours(v)) {
                if (kept.count(w))
                    continue;
                if (kept.size() >= settings.max_vertices) {
                    capped = true;
                    break;
                }
                kept.insert(w);
                queue.push_back(w);
            }
        }
        return kept;
    }

    void Draw(const fs::path &file, const std::string &title, const OperationIndex &ix, const TimelineState &st,
              const std::vector<Idx> &seeds, const std::unordered_set<Idx> &lineage, const std::set<Idx> &old_ops,
              const std::set<Idx> &new_ops, const Settings &settings) {
        bool capped = false;
        const std::set<Idx> kept = Neighbourhood(ix, st, seeds, settings, capped);
        const uint32_t part = st.currentPart();
        std::ofstream os(file);
        os << "digraph {\nnodesep = 0.5;\nlabelloc=t;\nlabel=\"" << DotEscape(title) << " (" << kept.size()
           << " vertices" << (capped ? ", capped" : "") << ")\";\n";
        for (Idx v : kept) {
            const OperationIndex::VertexText t = ix.vertexText(v, part);
            os << "\"" << ix.vertices()[v].id << "\" [label=\"" << DotEscape(t.label) << "\" tooltip=\""
               << DotEscape(t.tooltip) << "\" style=filled fillcolor=\""
               << (t.color.empty() ? "lightgrey" : DotEscape(t.color)) << "\"";
            if (new_ops.count(v))
                os << " color=\"green\" penwidth=5";
            else if (old_ops.count(v))
                os << " color=\"blue\" penwidth=5";
            else if (lineage.count(v))
                os << " color=\"red\" penwidth=3";
            if (ix.vertices()[v].size >= settings.long_size)
                os << " shape=box peripheries=2";
            os << "]\n";
        }
        for (Idx v : kept)
            for (const Idx *it = ix.incidentBegin(v); it != ix.incidentEnd(v); ++it) {
                const dot_viewer::EdgeRec &e = ix.edges()[*it];
                if (e.start != v || !kept.count(e.finish) || !st.edgeAlive(*it))
                    continue;
                const OperationIndex::EdgeText t = ix.edgeText(*it, part);
                os << "\"" << ix.vertices()[e.start].id << "\" -> \"" << ix.vertices()[e.finish].id << "\" [label=\""
                   << DotEscape(t.label) << "\"";
                if (!t.color.empty())
                    os << " color=\"" << DotEscape(t.color) << "\"";
                if (!t.tooltip.empty())
                    os << " labeltooltip=\"" << DotEscape(t.tooltip) << "\"";
                os << "]\n";
            }
        os << "}\n";
    }

//    The alive vertices of the state whose tooltip has a fragment of the window overlapping it, and the ends of such
//    alive edges.
    std::vector<Idx> WindowVertices(const OperationIndex &ix, const TimelineState &st, const std::string &spec) {
        const size_t colon = spec.rfind(':'), dash = spec.rfind('-');
        VERIFY_MSG(colon != std::string::npos && dash != std::string::npos && dash > colon,
                   "window must be name:from-to");
        const std::string name = spec.substr(0, colon);
        const size_t lo = std::stoull(spec.substr(colon + 1, dash - colon - 1)), hi = std::stoull(spec.substr(dash + 1));
        auto overlaps = [&](const std::string &tooltip) {
            for (const dot_viewer::Fragment &f : dot_viewer::Fragments(dot_viewer::UnescapeLogText(tooltip)))
                if (dot_viewer::FragmentOverlaps(f, name, lo, hi))
                    return true;
            return false;
        };
        const uint32_t part = st.currentPart();
        std::vector<Idx> res;
        for (Idx v = 0; v < ix.vertices().size(); v++)
            if (st.vertexAlive(v) && overlaps(ix.vertexText(v, part).tooltip))
                res.push_back(v);
        for (Idx e = 0; e < ix.edges().size(); e++)
            if (st.edgeAlive(e) && overlaps(ix.edgeText(e, part).tooltip)) {
                res.push_back(ix.edges()[e].start);
                res.push_back(ix.edges()[e].finish);
            }
        std::sort(res.begin(), res.end());
        res.erase(std::unique(res.begin(), res.end()), res.end());
        return res;
    }
}

int main(int argc, char **argv) {
    AlgorithmParameters parameters({"log=", "at=", "out=", "vertices=none", "window=none", "from=none", "to=none",
                                    "long=40000", "max-vertices=400"}, {}, "");
    CLParser parser(parameters, {});
    AlgorithmParameterValues values = parser.parseCL(argc, argv);
    if (!values.checkMissingValues().empty()) {
        std::cout << values.checkMissingValues() << "\n" << values.helpMessage() << std::endl;
        return 1;
    }
    const fs::path out = values.getValue("out");
    fs::create_directories(out);
    const Settings settings = {std::stoull(values.getValue("long")), std::stoull(values.getValue("max-vertices"))};
    const OperationIndex ix({values.getValue("log")});
    const size_t at = PartIndex(ix, values.getValue("at"));
    const size_t from = values.getValue("from") == "none" ? 0 : PartIndex(ix, values.getValue("from"));
    const size_t to = values.getValue("to") == "none" ? ix.parts().size() - 1 : PartIndex(ix, values.getValue("to"));
    VERIFY_MSG(from <= at && at <= to, "Need from <= at <= to");

    std::vector<Idx> targets;
    const TimelineState at_start(ix, uint32_t(at));
    if (values.getValue("vertices") != "none")
        for (const std::string &id : split(values.getValue("vertices"), ",")) {
            const Idx v = ix.findVertex(std::stoi(id));
            VERIFY_MSG(v != dot_viewer::NO_EVENT && at_start.vertexAlive(v),
                       "Vertex " + id + " does not exist at the start of " + ix.parts()[at].name);
            targets.push_back(v);
        }
    if (values.getValue("window") != "none") {
        const std::vector<Idx> w = WindowVertices(ix, at_start, values.getValue("window"));
        targets.insert(targets.end(), w.begin(), w.end());
    }
    VERIFY_MSG(!targets.empty(), "The place has no vertices");
    std::cout << "Place: " << targets.size() << " vertices at " << ix.parts()[at].name << std::endl;

//    Lineage: ancestors through creation events, descendants through removal events, of parts [from, to].
    auto inRange = [&](Idx e) {
        return dot_viewer::isEvent(e) && ix.events()[e].part >= from && ix.events()[e].part <= to;
    };
    std::unordered_set<Idx> lineage;
    for (bool up : {true, false}) {
        std::deque<Idx> queue;
        std::unordered_set<Idx> seen;
        for (Idx t : targets)
            for (Idx v : {t, ix.rcVertex(t)})
                if (v != dot_viewer::NO_EVENT && seen.insert(v).second) {
                    lineage.insert(v);
                    queue.push_back(v);
                }
        while (!queue.empty()) {
            const Idx v = queue.front();
            queue.pop_front();
            const Idx e = up ? ix.vertices()[v].created : ix.vertices()[v].removed;
            if (!inRange(e))
                continue;
            for (Idx w : up ? ix.removedBy(e) : ix.createdVerticesOf(e))
                if (seen.insert(w).second) {
                    lineage.insert(w);
                    queue.push_back(w);
                }
        }
    }
    std::cout << "Lineage: " << lineage.size() << " vertices (both strands)" << std::endl;

    std::ofstream events(out / "events.tsv");
    events << "n\tpart\tseq\tkind\tfile\trecord\n";
    size_t n = 0;
    auto picture = [&](const std::string &part, const std::string &what, const std::string &title,
                       const TimelineState &st, const std::vector<Idx> &seeds, const std::set<Idx> &old_ops,
                       const std::set<Idx> &new_ops) {
        const std::string name = itos(n, 4) + "_" + part + "_" + what + ".dot";
        Draw(out / name, title, ix, st, seeds, lineage, old_ops, new_ops, settings);
        return name;
    };
    auto lineageLabels = [&](const TimelineState &st, std::vector<Idx> &alive) {
        std::map<Idx, std::string> res;
        alive.clear();
        for (Idx v : lineage)
            if (st.vertexAlive(v)) {
                alive.push_back(v);
                const OperationIndex::VertexText t = ix.vertexText(v, st.currentPart());
                res[v] = t.label + "|" + t.color;
            }
        std::sort(alive.begin(), alive.end());
        return res;
    };

    std::map<Idx, std::string> last_labels;
    for (size_t i = from; i <= to; i++) {
        const dot_viewer::LogPart &lp = ix.parts()[i];
        TimelineState st(ix, uint32_t(i));
        std::vector<Idx> alive;
        std::map<Idx, std::string> labels = lineageLabels(st, alive);
        if (!labels.empty() && labels != last_labels) {
            const std::string file = picture(lp.name, "start", lp.name + ": start of part", st, alive, {}, {});
            events << n++ << "\t" << lp.name << "\t-\tpart_start\t" << file << "\t-\n";
        }
        last_labels = labels;
        for (Idx e = lp.first_event; e < lp.end_event; e++) {
            const dot_viewer::EventRec &r = ix.events()[e];
            const std::vector<Idx> removed = ix.removedBy(e), created = ix.createdVerticesOf(e);
//            It touches the lineage if it removes or creates a lineage vertex or an edge of one (a kept end of a
//            merged path).
            bool touches = false;
            for (const std::vector<Idx> *vs : {&removed, &created})
                for (Idx v : *vs)
                    touches = touches || lineage.count(v);
            for (size_t j = 0; j < removed.size() && !touches; j++)
                for (const Idx *it = ix.incidentBegin(removed[j]); it != ix.incidentEnd(removed[j]); ++it)
                    if (ix.edges()[*it].removed == e)
                        touches = touches || lineage.count(ix.edges()[*it].start) || lineage.count(ix.edges()[*it].finish);
            if (!touches)
                for (Idx ed : ix.createdEdgesOf(e))
                    touches = touches || lineage.count(ix.edges()[ed].start) || lineage.count(ix.edges()[ed].finish);
            if (r.kind == dot_viewer::EventKind::Auto || !touches) {
                st.apply(e);
                continue;
            }
            const std::string kind = dot_viewer::eventKindName(r.kind);
            const std::string seq = std::to_string(r.seq);
            const std::string record = "removed " + Ids(ix, removed) + " created " + Ids(ix, created);
            const std::string title = lp.name + " op " + seq + " " + kind;
            const std::set<Idx> old_ops(removed.begin(), removed.end()), new_ops(created.begin(), created.end());
            const std::string before = picture(lp.name, "op" + seq + "_" + kind + "_before", title + ": before", st,
                                               removed, old_ops, {});
            events << n++ << "\t" << lp.name << "\t" << seq << "\t" << kind << "\t" << before << "\t" << record << "\n";
            st.apply(e);
//            After: the new vertices, or the neighbours the removed ones left (deletions).
            std::vector<Idx> after_seeds = created;
            if (after_seeds.empty())
                for (Idx x : removed)
                    for (const Idx *it = ix.incidentBegin(x); it != ix.incidentEnd(x); ++it)
                        if (ix.edges()[*it].removed == e)
                            for (Idx w : {ix.edges()[*it].start, ix.edges()[*it].finish})
                                if (st.vertexAlive(w))
                                    after_seeds.push_back(w);
            const std::string after = picture(lp.name, "op" + seq + "_" + kind + "_after", title + ": after", st,
                                              after_seeds, old_ops, new_ops);
            events << n++ << "\t" << lp.name << "\t" << seq << "\t" << kind << "\t" << after << "\t" << record << "\n";
        }
    }
    const std::string stats = ix.stats();
    std::cout << "Index: " << stats;
    std::cout << "Wrote " << n << " pictures to " << out << std::endl;
    return 0;
}
