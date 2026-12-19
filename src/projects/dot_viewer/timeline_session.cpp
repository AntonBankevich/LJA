#include "timeline.hpp"
#include "http_server.hpp"
#include "dot_graph.hpp"

#include <algorithm>
#include <sstream>

namespace dot_viewer {
    namespace {
        void WriteIndices(std::ostringstream &os, const std::vector<Idx> &v) {
            os << "[";
            for (size_t i = 0; i < v.size(); i++)
                os << (i ? "," : "") << v[i];
            os << "]";
        }

//        Whether the vertex was created / removed by the given record of its event (0: the operation, 1: its mirror).
        bool CreatedOnSide(const VertexRec &r, int side) {
            return ((r.sides & CREATED_BY_MIRROR) != 0) == (side == 1);
        }

        bool RemovedOnSide(const VertexRec &r, int side) {
            return ((r.sides & REMOVED_BY_MIRROR) != 0) == (side == 1);
        }

//        A step whose check would visit more events than this is assumed possible (huge parts, far-away pictures).
        constexpr size_t STEP_CHECK_CAP = 2000000;
    }

    TimelineSession::TimelineSession(const OperationIndex &ix, uint32_t part, const std::vector<Idx> &picture,
                                     const std::string &query, const std::string &note) :
            ix(ix), start_query(query), current{part, {}, {}, {}, {}, ""} {
        for (Idx v : picture)
            if (current.members.insert(v).second)
                current.picture.push_back(v);
        current.message = "Start of part " + PartTitle(ix.parts()[part]) + "." + (note.empty() ? "" : " " + note);
    }

    void TimelineSession::changed() {
        derived = false;
        applied_cache.clear();
    }

    void TimelineSession::derive() const {
        if (derived)
            return;
        targets.clear();
        picture_removals.clear();
        max_target = 0;
        min_picture_removal = NO_EVENT;
        auto inPart = [&](Idx e) {return isEvent(e) && ix.events()[e].part == current.part;};
        for (Idx v : current.picture) {
            const VertexRec &r = ix.vertices()[v];
            if (inPart(r.created)) {
                targets.insert(r.created);
                max_target = std::max(max_target, r.created);
            }
            if (inPart(r.removed)) {
                picture_removals.insert(r.removed);
                min_picture_removal = std::min(min_picture_removal, r.removed);
            }
        }
        for (Idx s : current.steps) {
            targets.insert(s);
            max_target = std::max(max_target, s);
        }
        derived = true;
    }

    bool TimelineSession::applied(Idx e) const {
        if (e == INITIAL)
            return true;
        if (!isEvent(e))
            return false;
        const EventRec &r = ix.events()[e];
        if (r.part != current.part)
            return r.part < current.part;
        if (r.kind == EventKind::Auto)
            return false;
        derive();
        if (targets.count(e))
            return true;
        if (targets.empty() || e > max_target || picture_removals.count(e))
            return false;
        auto cached = applied_cache.find(e);
        if (cached != applied_cache.end())
            return cached->second;
//        Does a target depend on e? Forward along the dependencies, no further than the last target. The removal of
//        a picture vertex is not applied, so nothing applied lies beyond it.
        std::vector<Idx> stack = {e};
        std::unordered_set<Idx> seen = {e};
        bool found = false;
        while (!stack.empty() && !found) {
            const Idx x = stack.back();
            stack.pop_back();
            for (Idx s : ix.successors(x)) {
                if (s > max_target)
                    continue;
                if (targets.count(s)) {
                    found = true;
                    break;
                }
                auto it = applied_cache.find(s);
                if (it != applied_cache.end()) {
                    if (it->second) {
                        found = true;
                        break;
                    }
                    continue;
                }
                if (!picture_removals.count(s) && seen.insert(s).second)
                    stack.push_back(s);
            }
        }
        if (found)
            applied_cache[e] = true;
        else
            for (Idx x : seen)
                applied_cache[x] = false;
        return found;
    }

    bool TimelineSession::vertexAlive(Idx v) const {
        const VertexRec &r = ix.vertices()[v];
        return applied(r.created) && !applied(r.removed);
    }

    bool TimelineSession::edgeAlive(Idx e) const {
        const EdgeRec &r = ix.edges()[e];
        return applied(r.created) && !applied(r.removed);
    }

    std::vector<Idx> TimelineSession::neighbours(Idx v) const {
        std::vector<Idx> res;
        for (const Idx *it = ix.incidentBegin(v); it != ix.incidentEnd(v); ++it) {
            if (!edgeAlive(*it))
                continue;
            const EdgeRec &e = ix.edges()[*it];
            const Idx other = e.start == v ? e.finish : e.start;
            if (other != v)
                res.push_back(other);
        }
        std::sort(res.begin(), res.end());
        res.erase(std::unique(res.begin(), res.end()), res.end());
        return res;
    }

    bool TimelineSession::inPicture(Idx v) const {
        return current.members.count(v) > 0;
    }

    void TimelineSession::addToPicture(Idx v) {
        if (current.members.insert(v).second) {
            current.picture.push_back(v);
            changed();
        }
    }

    void TimelineSession::removeFromPicture(const std::vector<Idx> &vertices) {
        bool any = false;
        for (Idx v : vertices)
            any |= current.members.erase(v) > 0;
        if (!any)
            return;
        std::vector<Idx> kept;
        for (Idx v : current.picture)
            if (current.members.count(v))
                kept.push_back(v);
        current.picture.swap(kept);
        changed();
    }

    bool TimelineSession::inner(Idx v) const {
        for (Idx w : neighbours(v))
            if (!inPicture(w))
                return false;
        return true;
    }

    std::vector<Idx> TimelineSession::frontier() const {
        std::vector<Idx> res;
        for (Idx v : current.picture)
            if (!inner(v))
                res.push_back(v);
        return res;
    }

    void TimelineSession::save() {
        history.push_back(current);
        if (history.size() > 500)
            history.erase(history.begin());
    }

    std::vector<Idx> TimelineSession::stepAt(Idx v) const {
        const Idx r = ix.vertices()[v].removed;
        if (!isEvent(r) || ix.events()[r].part != current.part)
            return {};
        return ix.groupOf(r);
    }

    bool TimelineSession::canTake(const std::vector<Idx> &group, Idx *blocker) const {
        derive();
        const std::unordered_set<Idx> members(group.begin(), group.end());
        bool removes = false;
        for (Idx e : group)
            for (Idx x : ix.removedBy(e))
                removes |= inPicture(x);
        if (!removes || min_picture_removal == NO_EVENT)
            return removes;
//        Back along the dependencies, only as far back as the earliest removal of a picture vertex.
        const Idx lower = std::max(min_picture_removal, ix.parts()[current.part].first_event);
        std::vector<Idx> stack(group.begin(), group.end());
        std::unordered_set<Idx> seen;
        while (!stack.empty()) {
            const Idx x = stack.back();
            stack.pop_back();
            for (Idx p : ix.predecessors(x)) {
                if (p < lower || members.count(p))
                    continue;
                if (picture_removals.count(p)) {
                    if (blocker != nullptr)
                        *blocker = p;
                    return false;
                }
                if (seen.insert(p).second) {
                    if (seen.size() > STEP_CHECK_CAP)
                        return true;
                    stack.push_back(p);
                }
            }
        }
        return true;
    }

    std::vector<Idx> TimelineSession::take(const std::vector<Idx> &group) {
//        Which picture vertices the step touches were inner before it.
        std::unordered_set<Idx> touched, inner_before;
        for (Idx e : group)
            for (Idx x : ix.removedBy(e)) {
                if (inPicture(x))
                    touched.insert(x);
                for (Idx w : neighbours(x))
                    if (inPicture(w))
                        touched.insert(w);
            }
        for (Idx u : touched)
            if (inner(u))
                inner_before.insert(u);
        current.steps.insert(current.steps.end(), group.begin(), group.end());
        changed();
//        Record by record (an operation, then its mirror), in log order.
        std::vector<Idx> shown;
        std::unordered_set<Idx> extend;
        for (Idx e : group)
            for (int side = 0; side < 2; side++) {
                std::vector<Idx> visible;
                bool from_inner = false;
                for (Idx x : ix.removedBy(e))
                    if (RemovedOnSide(ix.vertices()[x], side) && inPicture(x)) {
                        visible.push_back(x);
                        from_inner |= inner_before.count(x) > 0 || extend.count(x) > 0;
                    }
                if (visible.empty())
                    continue;
                removeFromPicture(visible);
                for (Idx c : ix.createdVerticesOf(e)) {
                    if (!CreatedOnSide(ix.vertices()[c], side))
                        continue;
                    bool show = from_inner;
                    for (Idx w : neighbours(c))
                        if (!show && inPicture(w) && inner_before.count(w))
                            show = true;
                    if (!show)
                        continue;
                    addToPicture(c);
                    shown.push_back(c);
                    if (from_inner)
                        extend.insert(c);
                }
            }
//        Vertices created and removed within the step leave again; the new vertices of inner ones get their
//        neighbours.
        std::vector<Idx> gone;
        for (Idx v : current.picture)
            if (!vertexAlive(v))
                gone.push_back(v);
        removeFromPicture(gone);
        std::vector<Idx> res;
        for (Idx c : shown)
            if (inPicture(c))
                res.push_back(c);
        for (Idx c : res)
            if (extend.count(c))
                for (Idx w : neighbours(c))
                    addToPicture(w);
//        A yellow vertex whose last visible neighbour the step removed (a cleaning deletion) leaves the picture: every
//        yellow vertex stays adjacent to the drawn part. Not if the picture would become empty.
        std::vector<Idx> orphans;
        for (Idx u : touched) {
            if (!inPicture(u))
                continue;
            const std::vector<Idx> nb = neighbours(u);
            if (!nb.empty() && std::none_of(nb.begin(), nb.end(), [&](Idx w) {return inPicture(w);}))
                orphans.push_back(u);
        }
        if (orphans.size() < current.picture.size())
            removeFromPicture(orphans);
        return res;
    }

    bool TimelineSession::advance(Idx e) {
        if (!isEvent(e) || ix.events()[e].part != current.part)
            return false;
        const std::vector<Idx> group = ix.groupOf(e);
        bool removes = false;
        for (Idx g : group)
            for (Idx x : ix.removedBy(g))
                removes |= inPicture(x);
        if (!removes)
            return false;
        save();
        std::vector<Idx> created;
        const size_t steps = takeWithPrerequisites(group, created);
        current.created.clear();
        for (Idx v : created)
            if (inPicture(v))
                current.created.push_back(v);
        current.message = "Applied " + describe(e) +
                          (steps > 1 ? ", after " + std::to_string(steps - 1) +
                                       " steps of picture vertices it must follow" : std::string()) + ".";
        return true;
    }

    size_t TimelineSession::takeWithPrerequisites(const std::vector<Idx> &group, std::vector<Idx> &created,
                                                  size_t depth) {
        size_t steps = 0;
//        Every prerequisite removes a picture vertex, which then leaves: the loop ends. The depth bound only guards
//        against a broken index.
        for (size_t round = 0; depth < 10000 && round < 10000; round++) {
            Idx blocker = NO_EVENT;
            if (canTake(group, &blocker))
                break;
//            Not blocked but not possible: the prerequisites took the step's picture vertices out of the picture
//            (an orphaned yellow vertex dropped), so it has nothing left to show.
            if (blocker == NO_EVENT)
                return steps;
            steps += takeWithPrerequisites(ix.groupOf(blocker), created, depth + 1);
        }
        for (Idx v : take(group))
            created.push_back(v);
        return steps + 1;
    }

    void TimelineSession::advanceAll(size_t max_steps) {
        save();
        std::unordered_set<Idx> tracked(current.picture.begin(), current.picture.end());
        std::vector<Idx> created;
        size_t count = 0;
        bool progress = true;
        while (progress && count < max_steps) {
            progress = false;
//            The steps at tracked picture vertices, in log order.
            std::vector<std::pair<Idx, Idx>> candidates;
            for (Idx v : current.picture)
                if (tracked.count(v) && !stepAt(v).empty())
                    candidates.emplace_back(ix.events()[ix.vertices()[v].removed].group, v);
            std::sort(candidates.begin(), candidates.end());
            Idx last = NO_EVENT;
            for (const auto &c : candidates) {
                if (count >= max_steps)
                    break;
                if (c.first == last || !inPicture(c.second))
                    continue;
                last = c.first;
                std::vector<Idx> added;
                count += takeWithPrerequisites(ix.groupOf(c.first), added);
                for (Idx n : added) {
                    tracked.insert(n);
                    created.push_back(n);
                }
                progress = true;
            }
        }
        if (count == 0) {
            history.pop_back();
            current.message = "No step can be taken at the vertices of the picture: add neighbours (yellow vertices) "
                              "or finish the part.";
            return;
        }
        current.created.clear();
        for (Idx v : created)
            if (inPicture(v))
                current.created.push_back(v);
        current.message = "Took " + std::to_string(count) + " steps at the vertices of the picture" +
                          (count >= max_steps ? " (stopped at the limit)." : ".");
    }

    bool TimelineSession::nextPart() {
        const uint32_t part = current.part;
        if (part + 1 >= ix.parts().size())
            return false;
        save();
        const LogPart &lp = ix.parts()[part];
//        The whole rest of the part in log order: picture vertices are replaced, record by record, by what they become.
        std::vector<Idx> created;
        size_t touching = 0;
        for (Idx e = lp.first_event; e < lp.end_event; e++) {
            bool touches = false;
            const std::vector<Idx> removed = ix.removedBy(e);
            for (int side = 0; side < 2; side++) {
                bool visible = false;
                for (Idx x : removed)
                    if (RemovedOnSide(ix.vertices()[x], side) && current.members.erase(x))
                        visible = true;
                if (!visible)
                    continue;
                touches = true;
                for (Idx c : ix.createdVerticesOf(e))
                    if (CreatedOnSide(ix.vertices()[c], side) && current.members.insert(c).second)
                        created.push_back(c);
            }
            touching += touches;
        }
        current.part = part + 1;
        current.steps.clear();
        std::vector<Idx> kept;
        for (Idx v : current.picture)
            if (current.members.count(v))
                kept.push_back(v);
        for (Idx c : created)
            kept.push_back(c);
        current.picture.swap(kept);
        changed();
        std::vector<Idx> gone;
        for (Idx v : current.picture)
            if (!vertexAlive(v))
                gone.push_back(v);
        removeFromPicture(gone);
        current.created.clear();
        for (Idx c : created)
            if (inPicture(c))
                current.created.push_back(c);
        for (Idx c : std::vector<Idx>(current.created))
            for (Idx w : neighbours(c))
                addToPicture(w);
        current.message = "Moved to " + PartTitle(ix.parts()[current.part]) + ": applied the rest of " +
                          PartTitle(lp) + ", " + std::to_string(touching) + " events at vertices of the picture.";
        return true;
    }

    bool TimelineSession::undo() {
        if (history.empty())
            return false;
        current = history.back();
        history.pop_back();
        changed();
        current.message = "Undone. " + current.message;
        return true;
    }

    void TimelineSession::expand(Idx v) {
        if (!inPicture(v) && !vertexAlive(v))
            return;
        save();
        addToPicture(v);
        for (Idx w : neighbours(v))
            addToPicture(w);
        current.created.clear();
        current.message = "Added the neighbours of " + std::to_string(ix.vertices()[v].id) + ".";
    }

    void TimelineSession::add(Idx v) {
        if (inPicture(v))
            return;
        if (!vertexAlive(v)) {
            const VertexRec &r = ix.vertices()[v];
            const bool later = !applied(r.created);
            current.message = "Vertex " + std::to_string(r.id) + (later ? " is created later in the run" :
                                                                         " was already removed") +
                              ": it is not in the graph at this moment.";
            return;
        }
        save();
        addToPicture(v);
        current.created.clear();
        current.message = "Added " + std::to_string(ix.vertices()[v].id) + ".";
    }

    std::string TimelineSession::describe(Idx e) const {
        const std::vector<Idx> group = ix.groupOf(e);
        auto ids = [&](const std::vector<Idx> &vs) {
            std::string res;
            for (size_t i = 0; i < vs.size() && i < 6; i++)
                res += (i ? ", " : "") + std::to_string(ix.vertices()[vs[i]].id);
            if (vs.size() > 6)
                res += ", ...";
            return res;
        };
        const Idx leader = ix.events()[e].group;
        const EventRec &r = ix.events()[leader];
        std::string res;
        if (group.size() > 1) {
//            Cores multiplexed together form one group: name the cores (the operations' own strands).
            size_t extensions = 0, cuts = 0, copies = 0;
            std::vector<Idx> cores;
            for (Idx g : group) {
                const EventKind kind = ix.events()[g].kind;
                extensions += kind == EventKind::Replace;
                cuts += kind == EventKind::Cut;
                if (kind != EventKind::Resolve)
                    continue;
                for (Idx x : ix.removedBy(g))
                    if (!(ix.vertices()[x].sides & REMOVED_BY_MIRROR))
                        cores.push_back(x);
                copies += ix.createdVerticesOf(g).size();
            }
            res = "multiplexing of " + ids(cores) + " (with rc): " + std::to_string(extensions) +
                  " neighbour extensions, resolve into " + std::to_string(copies) + " copies" +
                  (cuts ? ", " + std::to_string(cuts) + " cuts" : std::string());
        } else {
            const std::vector<Idx> removed = ix.removedBy(e), created = ix.createdVerticesOf(e);
            res = eventKindName(r.kind);
            if (!removed.empty())
                res += " " + ids(removed);
            if (!created.empty())
                res += " → " + std::to_string(created.size()) + " new: " + ids(created);
        }
        res += " (event " + std::to_string(leader);
        if (r.seq >= 0)
            res += ", op " + std::to_string(r.seq);
        res += " of " + ix.parts()[r.part].name + ")";
        return res;
    }

    void TimelineSession::affected(const std::vector<Idx> &group, std::vector<Idx> &removed,
                                   std::vector<Idx> &neighbours_out) const {
        std::unordered_set<Idx> rs, cs, nb;
        for (Idx e : group) {
            for (Idx x : ix.removedBy(e))
                rs.insert(x);
            for (Idx c : ix.createdVerticesOf(e))
                cs.insert(c);
        }
        for (Idx x : rs) {
            if (inPicture(x))
                removed.push_back(x);
            for (Idx w : neighbours(x))
                if (!rs.count(w))
                    nb.insert(w);
        }
        for (Idx e : group)
            for (Idx ed : ix.createdEdgesOf(e))
                for (Idx end : {ix.edges()[ed].start, ix.edges()[ed].finish})
                    if (!cs.count(end) && !rs.count(end))
                        nb.insert(end);
        for (Idx w : nb)
            if (inPicture(w))
                neighbours_out.push_back(w);
        std::sort(removed.begin(), removed.end());
        std::sort(neighbours_out.begin(), neighbours_out.end());
    }

    std::string TimelineSession::dot() const {
        const uint32_t part = current.part;
        const std::vector<Idx> open = frontier();
        const std::unordered_set<Idx> open_set(open.begin(), open.end());
        const std::unordered_set<Idx> created(current.created.begin(), current.created.end());
        std::ostringstream os;
        os << "digraph {\nnodesep = 0.5;\n";
        for (Idx v : current.picture) {
            const OperationIndex::VertexText t = ix.vertexText(v, part);
//            The reference stretches sit on the edges: the vertex tooltip lists those of all its alive edges.
            std::vector<std::string> edge_tips;
            for (const Idx *it = ix.incidentBegin(v); it != ix.incidentEnd(v); ++it)
                if (edgeAlive(*it)) {
                    const OperationIndex::EdgeText et = ix.edgeText(*it, part);
                    if (!et.tooltip.empty())
                        edge_tips.push_back(et.tooltip);
                }
            os << "\"" << ix.vertices()[v].id << "\" [id=\"v" << v << "\" label=\"" << DotEscape(t.label)
               << "\" tooltip=\"" << DotEscape(VertexTooltipWithEdges(t.tooltip, edge_tips))
               << "\" style=filled fillcolor=\""
               << (open_set.count(v) ? "yellow" : t.color.empty() ? "lightgrey" : DotEscape(t.color)) << "\"";
            if (created.count(v))
                os << " color=\"#1a9850\" penwidth=4";
            os << "]\n";
        }
        for (Idx v : current.picture)
            for (const Idx *it = ix.incidentBegin(v); it != ix.incidentEnd(v); ++it) {
                const EdgeRec &e = ix.edges()[*it];
                if (e.start != v || !inPicture(e.finish) || !edgeAlive(*it))
                    continue;
                const OperationIndex::EdgeText t = ix.edgeText(*it, part);
                os << "\"" << ix.vertices()[e.start].id << "\" -> \"" << ix.vertices()[e.finish].id << "\" [";
                if (!t.label.empty())
                    os << "label=\"" << DotEscape(t.label) << "\" ";
                if (!t.color.empty())
                    os << "color=\"" << DotEscape(t.color) << "\" ";
                if (!t.tooltip.empty()) // over the label and over the edge line
                    os << "labeltooltip=\"" << DotEscape(t.tooltip) << "\" tooltip=\"" << DotEscape(t.tooltip) << "\"";
                os << "]\n";
            }
        os << "}\n";
        return os.str();
    }

    std::string TimelineSession::controlsJson() const {
        const uint32_t part = current.part;
        std::ostringstream os;
        os << "\"buttons\":[";
        bool first = true;
        size_t pending_in_picture = 0;
        std::unordered_map<Idx, Idx> blocked_by;   // group leader -> first step it must follow, NO_EVENT if none
        for (Idx v : current.picture) {
            const std::vector<Idx> group = stepAt(v);
            if (group.empty())
                continue;
            pending_in_picture++;
            const Idx leader = ix.events()[ix.vertices()[v].removed].group;
            auto it = blocked_by.find(leader);
            if (it == blocked_by.end()) {
                Idx blocker = NO_EVENT;
                canTake(group, &blocker);
                it = blocked_by.emplace(leader, blocker).first;
            }
            std::vector<Idx> removed, neighbours, waits;
            affected(group, removed, neighbours);
            std::string title = describe(leader);
//            A step that must follow steps of other picture vertices takes them first (the first one is named; it may
//            need more).
            if (it->second != NO_EVENT) {
                for (Idx x : ix.removedBy(it->second))
                    if (inPicture(x))
                        waits.push_back(x);
                title += "; first takes: " + describe(it->second);
            }
            os << (first ? "" : ",") << "{\"v\":" << v << ",\"e\":" << leader << ",\"r\":";
            WriteIndices(os, removed);
            os << ",\"nb\":";
            WriteIndices(os, neighbours);
            os << ",\"w\":";
            WriteIndices(os, waits);
            os << ",\"title\":\"" << jsonEscape(title) << "\"}";
            first = false;
        }
        const LogPart &lp = ix.parts()[part];
        os << "],\"part\":{\"index\":" << part << ",\"name\":\"" << jsonEscape(lp.name) << "\",\"stage\":\""
           << jsonEscape(lp.stage) << "\",\"count\":" << ix.parts().size() << ",\"next\":\"";
        if (part + 1 < ix.parts().size())
            os << jsonEscape(PartTitle(ix.parts()[part + 1]));
        os << "\",\"events\":" << lp.user_events << ",\"steps\":" << current.steps.size()
           << ",\"pendingInPicture\":" << pending_in_picture << "},\"undo\":" << history.size() << ",\"created\":";
        WriteIndices(os, current.created);
        return os.str();
    }
}
