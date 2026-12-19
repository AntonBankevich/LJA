#include "dll_path_storage.hpp"

#include "dll_path.hpp"
#include "sequences/contigs.hpp"
#include "common/id_index.hpp"
#include "common/rolling_hash.hpp"
#include <fstream>
#include <algorithm>
#include <sstream>
#include <unordered_set>
#include <set>

namespace {
    void Link(ag::PathElement &a, ag::PathElement &b) {
        a.next = &b;
        b.prev = &a;
    }

//    Where the vertex of a vertex fragment starts in the contig (may be negative).
    int64_t Placement(const ag::AlignmentFragment &f) {
        return int64_t(f.seg.left) - int64_t(f.cut_left);
    }

    ag::AlignmentFragment VertexFragment(const Segment<Contig> &seg, ag::Vertex &vertex, size_t cut_left) {
        VERIFY(cut_left + seg.size() <= vertex.size());
        return ag::AlignmentFragment::InnerFragment(seg, vertex, cut_left);
    }

    ag::PathElement *NewConnector(bool connected) {
        auto *connector = new ag::PathElement();
        connector->connected = connected;
        return connector;
    }

    ag::Edge *EdgeBetween(ag::Vertex &u, ag::Vertex &w) {
        for (ag::Edge &e : u)
            if (e.getFinish() == w)
                return &e;
        return nullptr;
    }

//    The vertex fragment f extended to its vertex's start (end), as far as the contig goes.
    ag::AlignmentFragment ExtendLeft(const ag::AlignmentFragment &f, size_t limit) {
        const size_t ext = std::min({f.cut_left, f.seg.left, limit});
        return {Segment<Contig>(f.seg.contig(), f.seg.left - ext, f.seg.right), f.vertex, {}, f.cut_left - ext,
                f.cut_right};
    }

    ag::AlignmentFragment ExtendRight(const ag::AlignmentFragment &f, size_t limit) {
        const size_t ext = std::min({f.cut_right, f.seg.contig().truncSize() - f.seg.right, limit});
        return {Segment<Contig>(f.seg.contig(), f.seg.left, f.seg.right + ext), f.vertex, {}, f.cut_left,
                f.cut_right - ext};
    }

//    Whether a node on a (vertex u) followed by a node on b (vertex w) may be connected: the contig runs from u along
//    the edge u -> w into w.
    bool Joins(const ag::AlignmentFragment &a, const ag::AlignmentFragment &b) {
        if (!a.isInnerFragment() || !b.isInnerFragment() || a.cut_right != 0 || b.cut_left != 0 ||
                &a.seg.contig() != &b.seg.contig())
            return false;
        const ag::Edge *e = EdgeBetween(*a.vertex, *b.vertex);
        return e != nullptr && Placement(b) == Placement(a) + int64_t(e->fullSize() - b.vertex->size());
    }

//    The parts of an edge segment (of a supregraph edge u -> w, given as edge coordinates) on u and on w; invalid where
//    the segment has nothing of that vertex.
    std::pair<ag::AlignmentFragment, ag::AlignmentFragment> SplitEdgeSegment(const ag::AlignmentFragment &f) {
        ag::Edge &e = *f.edge;
        ag::Vertex &u = e.getStart();
        ag::Vertex &w = e.getFinish();
        const size_t from = f.cut_left;
        const size_t to = e.fullSize() - f.cut_right;
        const size_t w_start = e.fullSize() - w.size();
        ag::AlignmentFragment left, right;
        if (from < u.size()) {
            const size_t end = std::min(to, u.size());
            left = VertexFragment(Segment<Contig>(f.seg.contig(), f.seg.left, f.seg.left + end - from), u, from);
        }
        if (to > w_start) {
            const size_t begin = std::max(from, w_start);
            right = VertexFragment(Segment<Contig>(f.seg.contig(), f.seg.left + begin - from, f.seg.right), w,
                                   begin - w_start);
        }
        return {left, right};
    }
}

ag::TrackedPath::TrackedPath(Contig &contig, bool drawn) : contig(&contig), drawn(drawn) {
    Link(head, tail);
}

ag::TrackedPath::~TrackedPath() {
    PathElement *e = head.next;
    while (e != &tail) {
        PathElement *next = e->next;
        delete e;
        e = next;
    }
}

ag::PathElement &ag::TrackedPath::pushBack(const AlignmentFragment &fragment, bool connected) {
    PathElement *last = tail.prev;
    if (last->isNode()) {
        PathElement *connector = NewConnector(connected);
        Link(*last, *connector);
        last = connector;
    }
    PathElement *node = new PathElement(fragment);
    Link(*last, *node);
    Link(*node, tail);
    return *node;
}

void ag::TrackedPath::pushGap() {
    PathElement *connector = NewConnector(false);
    Link(*tail.prev, *connector);
    Link(*connector, tail);
}

std::vector<ag::PathElement *> ag::TrackedPath::nodes() {
    std::vector<PathElement *> res;
    for (PathElement *e = head.next; e != &tail; e = e->next)
        if (e->isNode())
            res.push_back(e);
    return res;
}

ag::DLLAlignmentStorage::NodeRecord *ag::DLLAlignmentStorage::findRecord(ConstVertexId vid) const {
    NodeRecord *res = nullptr;
    vertex_map.find_fn(vid, [&res](const std::unique_ptr<NodeRecord> &ptr) {res = ptr.get();});
    return res;
}

ag::DLLAlignmentStorage::NodeRecord *ag::DLLAlignmentStorage::findRecord(ConstEdgeId eid) const {
    NodeRecord *res = nullptr;
    edge_map.find_fn(eid, [&res](const std::unique_ptr<NodeRecord> &ptr) {res = ptr.get();});
    return res;
}

ag::DLLAlignmentStorage::NodeRecord ag::DLLAlignmentStorage::nodesOn(const Vertex &vertex) const {
    NodeRecord *rec = findRecord(vertex.getId());
    return rec == nullptr ? NodeRecord() : *rec;
}

ag::DLLAlignmentStorage::NodeRecord ag::DLLAlignmentStorage::nodesOn(const Edge &edge) const {
    NodeRecord *rec = findRecord(edge.getId());
    return rec == nullptr ? NodeRecord() : *rec;
}

void ag::DLLAlignmentStorage::indexNode(PathElement &node) {
    PathElement *ptr = &node;
    if (node.fragment.isInnerFragment())
        vertex_map.upsert(node.fragment.vertex, [ptr](std::unique_ptr<NodeRecord> &rec) {rec->push_back(ptr);},
                          std::make_unique<NodeRecord>(1, ptr));
    else
        edge_map.upsert(node.fragment.edge, [ptr](std::unique_ptr<NodeRecord> &rec) {rec->push_back(ptr);},
                        std::make_unique<NodeRecord>(1, ptr));
}

void ag::DLLAlignmentStorage::unindexNode(PathElement &node) {
    NodeRecord *rec = node.fragment.isInnerFragment() ? findRecord(node.fragment.vertex) :
                      findRecord(node.fragment.edge);
    VERIFY(rec != nullptr);
    auto it = std::find(rec->begin(), rec->end(), &node);
    VERIFY(it != rec->end());
    *it = rec->back();
    rec->pop_back();
//    The record stays (possibly empty) while its vertex lives: other threads may hold no references to it, but erasing
//    from the map here would race with lookups of the same key by the owner's own later calls.
}

void ag::DLLAlignmentStorage::logChange(const std::string &source, const std::vector<AlignmentFragment> &old_fragments,
                                        const std::vector<AlignmentFragment> &new_fragments) {
    if (log_stream == nullptr)
        return;
    std::ostringstream message;
    message << "Path change during " << source << ":";
    for (const AlignmentFragment &f : old_fragments)
        message << " " << f;
    message << " ->";
    for (const AlignmentFragment &f : new_fragments)
        message << " " << f;
    message << "\n";
    std::lock_guard<std::mutex> guard(*log_lock);
    *log_stream << message.str() << std::flush;
}

void ag::DLLAlignmentStorage::replaceRun(PathElement &first, PathElement &last,
                                         const std::vector<AlignmentFragment> &fragments,
                                         const std::vector<bool> &inner_connected, const std::string &source) {
    VERIFY(first.isNode() && last.isNode());
    VERIFY(fragments.empty() || inner_connected.size() + 1 == fragments.size());
    PathElement &before = *first.prev;
    PathElement &after = *last.next;
    std::vector<AlignmentFragment> old_fragments;
    PathElement *e = &first;
    while (true) {
        PathElement *next = e->next;
        const bool is_last = e == &last;
        if (e->isNode()) {
            if (log_stream != nullptr)
                old_fragments.push_back(e->fragment);
            unindexNode(*e);
        }
        delete e;
        if (is_last)
            break;
        e = next;
    }
    if (fragments.empty()) {
        before.connected = false;
        after.connected = false;
        Link(before, after);
    } else {
        PathElement *prev = &before;
        for (size_t i = 0; i < fragments.size(); i++) {
            if (i > 0) {
                PathElement *connector = NewConnector(inner_connected[i - 1]);
                Link(*prev, *connector);
                prev = connector;
            }
            PathElement *node = new PathElement(fragments[i]);
            Link(*prev, *node);
            indexNode(*node);
            prev = node;
        }
        Link(*prev, after);
    }
    logChange(source, old_fragments, fragments);
}

void ag::DLLAlignmentStorage::dropInBetween(PathElement &element, const std::string &source) {
    if (element.isNode() && element.fragment.isInnerFragment() && element.fragment.vertex->coverage_info.empty())
        replaceRun(element, element, {}, {}, source);
}

//    Only across connected sides: the node there is on a graph neighbour, owned by the caller.
void ag::DLLAlignmentStorage::removeNode(PathElement &node, const std::string &source) {
    PathElement &before = *node.prev;
    PathElement &after = *node.next;
    const bool left = before.connected.load();
    const bool right = after.connected.load();
    replaceRun(node, node, {}, {}, source);
    if (left)
        dropInBetween(*before.prev, source);
    if (right)
        dropInBetween(*after.next, source);
}

void ag::DLLAlignmentStorage::disconnect(PathElement &connector, const std::string &source) {
    if (!connector.connected.load())
        return;
    connector.connected = false;
    if (connector.prev->isNode() && connector.next->isNode())
        logChange(source + " (disconnect)", {connector.prev->fragment, connector.next->fragment}, {});
    dropInBetween(*connector.prev, source);
    dropInBetween(*connector.next, source);
}

bool ag::DLLAlignmentStorage::keepsNode(const AlignmentFragment &fragment) const {
    Vertex &v = *fragment.vertex;
    const size_t k = const_cast<DLLAlignmentStorage *>(this)->getGraph().getK();
    return v.coverage_info.empty() ||
           v.coverage_info.hasSampleWithin(fragment.cut_left, __int64_t(v.size() - fragment.cut_right), k);
}

ag::TrackedPath &ag::DLLAlignmentStorage::addPath(Contig &contig, bool drawn) {
    auto res = paths.emplace(contig.getInnerId(), std::make_unique<TrackedPath>(contig, drawn));
    VERIFY_MSG(res.second, "Path " + contig.getInnerId() + " is tracked twice");
    return *res.first->second;
}

void ag::DLLAlignmentStorage::addContig(Contig new_contig, std::vector<AlignmentChain<Contig, Edge>> &als, bool drawn) {
    contigs.push_back(std::move(new_contig));
    Contig &contig = contigs.back();
    contigs.push_back(contig.RC());
    Contig &rc_contig = contigs.back();
    std::vector<AlignmentFragment> forward, backward;
    for (AlignmentChain<Contig, Edge> &chain : als) {
        Edge &edge = chain.seg_to.contig();
        const size_t k = edge.getStart().size();
        forward.push_back(AlignmentFragment::EdgeSegment(Segment<Contig>(contig, chain.seg_from.left,
                                                                         chain.seg_from.right + k),
                                                         edge, chain.seg_to.left));
        backward.push_back(AlignmentFragment::EdgeSegment(
                Segment<Contig>(rc_contig, rc_contig.fullSize() - chain.seg_from.right - k,
                                rc_contig.fullSize() - chain.seg_from.left),
                edge.rc(), edge.truncSize() - chain.seg_to.right));
    }
    std::reverse(backward.begin(), backward.end());
    for (auto [strand, fragments] : {std::make_pair(&contig, &forward), std::make_pair(&rc_contig, &backward)}) {
        TrackedPath &path = addPath(*strand, drawn);
        for (size_t i = 0; i < fragments->size(); i++) {
            const bool linked = i > 0 && (*fragments)[i - 1].isLinked((*fragments)[i]);
            indexNode(path.pushBack((*fragments)[i], linked));
        }
    }
}

void ag::DLLAlignmentStorage::appendNormalized(TrackedPath &path, const std::vector<AlignmentFragment> &fragments) {
//    Vertex pieces in contig order, consecutive pieces of one vertex occurrence joined.
    std::vector<AlignmentFragment> pieces;
    auto add = [&pieces](const AlignmentFragment &piece) {
        if (!piece.valid())
            return;
        if (!pieces.empty() && pieces.back().vertex == piece.vertex && Placement(pieces.back()) == Placement(piece) &&
                pieces.back().seg.right >= piece.seg.left) {
            pieces.back() = pieces.back().merge(piece);
            return;
        }
        pieces.push_back(piece);
    };
    for (const AlignmentFragment &f : fragments) {
        if (f.isInnerFragment()) {
            add(f);
        } else {
            auto [left, right] = SplitEdgeSegment(f);
            add(left);
            add(right);
        }
    }
    std::vector<bool> joined(pieces.size() + 1, false);  // joined[i]: pieces[i - 1] and pieces[i]
    for (size_t i = 1; i < pieces.size(); i++)
        joined[i] = Joins(pieces[i - 1], pieces[i]);
//    Segment-less pieces stay only as in-betweens; dropping one may leave its neighbour without a connection.
    std::vector<bool> keep(pieces.size());
    for (size_t i = 0; i < pieces.size(); i++)
        keep[i] = keepsNode(pieces[i]);
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < pieces.size(); i++) {
            if (!keep[i] || !pieces[i].vertex->coverage_info.empty())
                continue;
            const bool left = i > 0 && keep[i - 1] && joined[i];
            const bool right = i + 1 < pieces.size() && keep[i + 1] && joined[i + 1];
            if (!left || !right) {
                keep[i] = false;
                changed = true;
            }
        }
    }
    bool previous_kept = false;
    for (size_t i = 0; i < pieces.size(); i++) {
        if (!keep[i]) {
            previous_kept = false;
            continue;
        }
        if (!previous_kept && i > 0 && path.getTail().prev->isNode())
            path.pushGap();
        indexNode(path.pushBack(pieces[i], previous_kept && joined[i]));
        previous_kept = true;
    }
}

//    Per forward contig: ">name drawn", its sequence, then for the contig and its rc the number of elements and a line
//    per element: "V vid left right cut_left cut_right" (a node on a vertex), "E vid eid left right cut_left cut_right"
//    (a node on an edge, DBG only) or "C 0|1" (a connector). The format before 2026-12-19 had no drawn flag and no
//    connectors.
void ag::DLLAlignmentStorage::save(const std::experimental::filesystem::path &file) {
    std::ofstream os(file);
    for (Contig &contig : contigs) {
        if (contig.getInnerId()[0] == '-')
            continue;
        os << ">" << contig.getInnerId() << " " << (paths.at(contig.getInnerId())->isDrawn() ? 1 : 0) << "\n"
           << contig.getSeq() << "\n";
        for (const std::string &name : {contig.getInnerId(), "-" + contig.getInnerId()}) {
            TrackedPath &path = *paths.at(name);
            std::vector<PathElement *> elements;
            for (PathElement *e = &path.first(); !path.isEnd(*e); e = e->next)
                elements.push_back(e);
            os << elements.size() << "\n";
            for (PathElement *e : elements) {
                if (!e->isNode()) {
                    os << "C " << (e->connected.load() ? 1 : 0) << "\n";
                    continue;
                }
                const AlignmentFragment &fragment = e->fragment;
                if (fragment.isInnerFragment())
                    os << "V " << fragment.vertex.innerId();
                else
                    os << "E " << fragment.edge.innerId().vid << " " << fragment.edge.innerId().eid;
                os << " " << fragment.seg.left << " " << fragment.seg.right << " " << fragment.cut_left << " "
                   << fragment.cut_right << "\n";
            }
        }
    }
}

void ag::DLLAlignmentStorage::load(const std::experimental::filesystem::path &file) {
    VERIFY(contigs.empty());
    AssemblyGraph &graph = getGraph();
    IdIndex<Vertex> index(graph.vertices().begin(), graph.vertices().end());
    std::ifstream is(file);
    VERIFY_MSG(is.good(), "Can not open path file " + file.string());
    std::string line;
    while (std::getline(is, line)) {
        if (line.empty())
            continue;
        VERIFY_MSG(line[0] == '>', "Malformed path file " + file.string());
        std::istringstream header(line.substr(1));
        std::string name;
        int drawn = 1;
        header >> name;
        const bool new_format = bool(header >> drawn);
        std::string seq;
        std::getline(is, seq);
        contigs.emplace_back(Sequence(seq), name);
        Contig &contig = contigs.back();
        contigs.push_back(contig.RC());
        for (Contig *strand : {&contig, &contigs.back()}) {
            TrackedPath &path = addPath(*strand, drawn != 0);
            size_t n;
            is >> n;
            std::vector<AlignmentFragment> legacy;
//            New format: the elements between head and tail as saved.
            auto append = [&path](PathElement *element) {
                Link(*path.getTail().prev, *element);
                Link(*element, path.getTail());
            };
            for (size_t i = 0; i < n; i++) {
                std::string type;
                is >> type;
                if (type == "C") {
                    int flag;
                    is >> flag;
                    PathElement *connector = new PathElement();
                    connector->connected = flag != 0;
                    append(connector);
                    continue;
                }
                Vertex::id_type vid;
                is >> vid;
                VertexId vertex;
                EdgeId edge;
                if (type == "V") {
                    vertex = index.getById(vid).getId();
                } else {
                    VERIFY(type == "E");
                    int eid;
                    is >> eid;
                    for (Edge &e : index.getById(vid))
                        if (e.getInnerId() == EdgeIdType(vid, eid))
                            edge = e.getId();
                    VERIFY(edge.valid());
                }
                size_t left, right, cut_left, cut_right;
                is >> left >> right >> cut_left >> cut_right;
                AlignmentFragment fragment(Segment<Contig>(*strand, left, right), vertex, edge, cut_left, cut_right);
                if (new_format) {
                    PathElement *node = new PathElement(fragment);
                    append(node);
                    indexNode(*node);
                } else {
                    legacy.push_back(fragment);
                }
            }
            std::getline(is, line);  // rest of the last element line
            if (!new_format)
                appendNormalized(path, legacy);
        }
    }
}

void ag::DLLAlignmentStorage::fireDeleteVertex(Vertex &v) {
//    One at a time from the record itself: a removal may drop another node on v (an in-between next to it).
    NodeRecord *rec = findRecord(v.getId());
    while (rec != nullptr && !rec->empty())
        removeNode(*rec->back(), "fireDeleteVertex");
    vertex_map.erase(v.getId());
}

void ag::DLLAlignmentStorage::fireDeleteEdge(Edge &e) {
//    DBG: a node on the edge goes. Supregraph: a connection along the edge breaks.
    for (PathElement *node : nodesOn(e))
        removeNode(*node, "fireDeleteEdge");
    edge_map.erase(e.getId());
//    A connector along e is the next connector of a node on its start and the previous connector of a node on its
//    finish: matched by identity, so that only links of the two owned vertices are read. Found first, then broken: a
//    break may drop the nodes next to it.
    std::unordered_map<PathElement *, PathElement *> outgoing;  // connected next connector -> node on the start
    for (PathElement *node : nodesOn(e.getStart()))
        if (node->connectedToNext())
            outgoing.emplace(node->next, node);
    std::vector<PathElement *> broken;
    if (!outgoing.empty()) {
        for (PathElement *node : nodesOn(e.getFinish())) {
            auto it = outgoing.find(node->prev);
            if (it != outgoing.end() && Placement(node->fragment) ==
                    Placement(it->second->fragment) + int64_t(e.fullSize() - e.getFinish().size()))
                broken.push_back(node->prev);
        }
    }
    for (PathElement *connector : broken)
        disconnect(*connector, "fireDeleteEdge");
}

//    Serial (Supregraph::FromDBG). An edge-segment node on e becomes a node on v; where it was connected through e's
//    start (finish) k-mer, a node on that k-mer is inserted unless the neighbour already is one.
void ag::DLLAlignmentStorage::fireEdgeToSupreVertex(Vertex &v, Edge &e) {
    Vertex &start = e.getStart();
    Vertex &finish = e.getFinish();
    VERIFY(v.size() == e.fullSize());
    for (PathElement *old_node : nodesOn(e)) {
        const AlignmentFragment f = old_node->fragment;
        PathElement &first = *old_node->prev;  // the connector before, which stays
        const AlignmentFragment g(f.seg, v.getId(), {}, f.cut_left, f.cut_right);
//        A path end with no sample segment of v is not in the normal form (connected on both sides, it spans v).
        if (!keepsNode(g) || (v.coverage_info.empty() && !(old_node->connectedToPrev() && old_node->connectedToNext()))) {
            removeNode(*old_node, "fireEdgeToSupreVertex");
            continue;
        }
        replaceNode(*old_node, g, "fireEdgeToSupreVertex");
        PathElement &node = *first.next;
        if (node.connectedToPrev()) {
            const AlignmentFragment &prev = node.prevNode().fragment;
            if (!(prev.isInnerFragment() && prev.vertex == start.getId())) {
                VERIFY(node.fragment.cut_left == 0);
                PathElement *kmer = new PathElement(VertexFragment(
                        Segment<Contig>(f.seg.contig(), f.seg.left, f.seg.left + start.size()), start, 0));
                PathElement *connector = new PathElement();
                connector->connected = true;
                Link(*node.prev, *kmer);
                Link(*kmer, *connector);
                Link(*connector, node);
                indexNode(*kmer);
            }
        }
        if (node.connectedToNext()) {
            const AlignmentFragment &next = node.nextNode().fragment;
            if (!(next.isInnerFragment() && next.vertex == finish.getId())) {
                VERIFY(node.fragment.cut_right == 0);
                PathElement *kmer = new PathElement(VertexFragment(
                        Segment<Contig>(f.seg.contig(), f.seg.right - finish.size(), f.seg.right), finish, 0));
                PathElement *connector = new PathElement();
                connector->connected = true;
                Link(*connector, *kmer);
                Link(*kmer, *node.next);
                Link(node, *connector);
                indexNode(*kmer);
            }
        }
    }
    edge_map.erase(e.getId());
}

//    Every node on a vertex of P that does not survive moves to D (and nodes on D, if D was in P, join them). A run of
//    connected moved nodes is replaced at once: consecutive nodes with the same placement in D merge, and a node
//    connected on a side reaches D's end on that side, as far as its neighbour there goes (the contig runs on through
//    it). P is unbranching inside, so a run ends at a survivor of P or at a node outside P only where D ends at the
//    run's vertex (no extension, so the outer node is not read).
void ag::DLLAlignmentStorage::fireReplacePath(const PathReplacement &rep) {
    const RAGraphPath &old_path = rep.oldPath();
    Vertex &dominant = rep.getDominant();
    const int64_t dpos = int64_t(rep.dominantPosition());
    std::unordered_map<ConstVertexId, std::vector<size_t>> moving;
    for (size_t i = 0; i <= old_path.size(); i++)
        if (!rep.survives(i))
            moving[old_path.getVertex(i).getId()].push_back(i);
    const bool dominant_in_path = rep.dominantOldIndex() != size_t(-1);
    std::vector<PathElement *> nodes;
    std::unordered_set<ConstVertexId> seen;
    for (size_t i = 0; i <= old_path.size(); i++) {
        Vertex &v = old_path.getVertex(i);
        if ((moving.count(v.getId()) || (dominant_in_path && v == dominant)) && seen.insert(v.getId()).second)
            for (PathElement *node : nodesOn(v))
                nodes.push_back(node);
    }
    if (nodes.empty())
        return;
//    Moved nodes next to each other are found by their shared connector, so that no link beyond the moved nodes is
//    read (the node across a connector may be on a vertex another thread owns).
    std::unordered_set<PathElement *> todo(nodes.begin(), nodes.end());
    std::unordered_map<PathElement *, PathElement *> left_of;   // connector -> moved node before it
    std::unordered_map<PathElement *, PathElement *> right_of;  // connector -> moved node after it
    for (PathElement *node : nodes) {
        left_of.emplace(node->next, node);
        right_of.emplace(node->prev, node);
    }
    for (PathElement *start : nodes) {
        if (!todo.count(start))
            continue;
        PathElement *first = start;
        for (auto it = left_of.find(first->prev); first->connectedToPrev() && it != left_of.end();
                it = left_of.find(first->prev))
            first = it->second;
        std::vector<PathElement *> run = {first};
        for (auto it = right_of.find(run.back()->next); run.back()->connectedToNext() && it != right_of.end();
                it = right_of.find(run.back()->next))
            run.push_back(it->second);
        for (PathElement *node : run)
            todo.erase(node);
//        The nodes of the run on D, merged where they are one occurrence of D.
        std::vector<AlignmentFragment> mapped;
        std::vector<bool> inner_connected;
        for (PathElement *node : run) {
            const AlignmentFragment &f = node->fragment;
            AlignmentFragment g = f;
            auto it = moving.find(f.vertex);
            if (it != moving.end()) {
//                A vertex occurring several times in P: the occurrence continuing the previous node's placement.
                int64_t offset = int64_t(rep.oldPosition(it->second.front())) - dpos;
                for (size_t i : it->second) {
                    const int64_t candidate = int64_t(rep.oldPosition(i)) - dpos;
                    if (!mapped.empty() && Placement(mapped.back()) == Placement(f) - candidate)
                        offset = candidate;
                }
                VERIFY(offset >= 0);
                g = VertexFragment(f.seg, dominant, size_t(offset) + f.cut_left);
            }
            if (!mapped.empty() && Placement(mapped.back()) == Placement(g)) {
                mapped.back() = mapped.back().merge(g);
            } else {
                if (!mapped.empty())
                    inner_connected.push_back(true);
                mapped.push_back(g);
            }
        }
//        Connected sides reach D's ends.
        for (size_t j = 0; j < mapped.size(); j++) {
            const bool left = j > 0 || first->connectedToPrev();
            const bool right = j + 1 < mapped.size() || run.back()->connectedToNext();
            if (left && mapped[j].cut_left > 0) {
                const size_t limit = j > 0 ? mapped[j].seg.left - mapped[j - 1].seg.left :
                                     mapped[j].seg.left - first->prevNode().fragment.seg.left;
                mapped[j] = ExtendLeft(mapped[j], limit);
            }
            if (right && mapped[j].cut_right > 0) {
                const size_t limit = j + 1 < mapped.size() ? mapped[j + 1].seg.right - mapped[j].seg.right :
                                     run.back()->nextNode().fragment.seg.right - mapped[j].seg.right;
                mapped[j] = ExtendRight(mapped[j], limit);
            }
        }
        PathElement &before = *first->prev;
        PathElement &after = *run.back()->next;
        const bool left_open = mapped.front().cut_left > 0;
        const bool right_open = mapped.back().cut_right > 0;
        replaceRun(*first, *run.back(), mapped, inner_connected, "fireReplacePath");
//        A side that could not reach D's end is no longer connected (the outer node is not read: reaching D's end at
//        the node's own placement is what the edge to the outer vertex needs).
        if (left_open)
            before.connected = false;
        if (right_open)
            after.connected = false;
        for (PathElement *c = before.next->next; c != &after; c = c->next->next)
            if (c->connected.load() && !Joins(c->prev->fragment, c->next->fragment))
                c->connected = false;
    }
}

//    The closed neighbourhood of core is owned, so the nodes next to a node on core can be read.
void ag::DLLAlignmentStorage::fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) {
    for (PathElement *node : nodesOn(core)) {
        const bool left = node->connectedToPrev();
        const bool right = node->connectedToNext();
        Edge *in = left ? EdgeBetween(*node->prevNode().fragment.vertex, core) : nullptr;
        Edge *out = right ? EdgeBetween(core, *node->nextNode().fragment.vertex) : nullptr;
        VERIFY((in != nullptr) == left && (out != nullptr) == right);
        const AlignmentFragment f = node->fragment;
        if (left && right) {
            bool direct = false;
            for (const auto &p : resolution.newEdges())
                direct = direct || (p.second.incoming() == *in && p.second.outgoing() == *out);
            if (direct) {
//                u -> w spells u, core and w here: the node goes, the connector between u and w stays connected.
                PathElement &before = *node->prev;
                PathElement &after = *node->next;
                PathElement &w_node = *after.next;
                unindexNode(*node);
                delete node;
                delete &after;
                Link(before, w_node);
                logChange("fireResolveVertex", {f}, {});
            } else if (resolution.contains(*in, *out)) {
                Vertex &newv = resolution.get(*in, *out);
                const size_t d = newv.size() == core.size() ? 0 : 1;
                replaceNode(*node, VertexFragment(Segment<Contig>(f.seg.contig(), f.seg.left - d, f.seg.right + d),
                                                  newv, 0), "fireResolveVertex");
            } else {
                removeNode(*node, "fireResolveVertex");
            }
            continue;
        }
//        A contig end in core (or a gap next to it) keeps the node only if exactly one new vertex continues its
//        connected side, and only if the node contains a sample segment of that vertex.
        Vertex *target = nullptr;
        size_t candidates = 0;
        if (left || right) {
            for (Vertex &newv : resolution.newVertices()) {
                const InOutEdgePair &pair = resolution.get(newv);
                if ((left && pair.incoming() == *in) || (right && pair.outgoing() == *out)) {
                    target = &newv;
                    candidates++;
                }
            }
            for (const auto &p : resolution.newEdges())
                if ((left && p.second.incoming() == *in) || (right && p.second.outgoing() == *out))
                    candidates++;
        }
        if (candidates != 1 || target == nullptr || target->size() == core.size()) {
            removeNode(*node, "fireResolveVertex");
            continue;
        }
        AlignmentFragment g = VertexFragment(f.seg, *target, f.cut_left + 1);
        if (left)
            g = ExtendLeft(g, 1);
        if (right)
            g = ExtendRight(g, 1);
        if (keepsNode(g))
            replaceNode(*node, g, "fireResolveVertex");
        else
            removeNode(*node, "fireResolveVertex");
    }
}

//    Nodes are clipped to the new vertex; a clipped side (and a cut side: the cut vertex has no edges there) loses its
//    connection, and a node left without a sample segment goes.
void ag::DLLAlignmentStorage::fireCutVertex(const VertexCut &cut) {
    Vertex &old_vertex = cut.oldVertex();
    Vertex &new_vertex = cut.newVertex();
    const size_t lo = cut.startCut();
    const size_t hi = cut.endCut();
    for (PathElement *node : nodesOn(old_vertex)) {
        const AlignmentFragment f = node->fragment;
        const size_t trim_left = f.cut_left >= lo ? 0 : lo - f.cut_left;
        const size_t trim_right = f.cut_right >= hi ? 0 : hi - f.cut_right;
        if (trim_left + trim_right >= f.seg.size()) {
            removeNode(*node, "fireCutVertex");
            continue;
        }
        Segment<Contig> seg(f.seg.contig(), f.seg.left + trim_left, f.seg.right - trim_right);
        AlignmentFragment g(seg, new_vertex.getId(), {}, f.cut_left + trim_left - lo, f.cut_right + trim_right - hi);
        const bool left = node->connectedToPrev() && lo == 0;
        const bool right = node->connectedToNext() && hi == 0;
        const bool kept = new_vertex.coverage_info.empty() ? left && right : keepsNode(g);
        if (!kept) {
            removeNode(*node, "fireCutVertex");
            continue;
        }
        PathElement &before = *node->prev;
        PathElement &after = *node->next;
        replaceNode(*node, g, "fireCutVertex");
        if (!left)
            disconnect(before, "fireCutVertex");
        if (!right)
            disconnect(after, "fireCutVertex");
    }
    vertex_map.erase(old_vertex.getId());
}

void ag::DLLAlignmentStorage::fireMergePathToEdge(const RAGraphPath &path, Edge &new_edge) {
    for (Edge &e : path.edges())
        VERIFY_MSG(nodesOn(e).empty(), "Tracked paths support no DBG edits after their alignment");
    for (Vertex &v : path.innerVertices())
        VERIFY_MSG(nodesOn(v).empty(), "Tracked paths support no DBG edits after their alignment");
}

void ag::DLLAlignmentStorage::fireMergeTipsToEdge(Edge &new_edge, Edge &left, Edge &right, const AlignmentForm &left_al,
                                                  const AlignmentForm &right_al) {
    VERIFY_MSG(nodesOn(left).empty() && nodesOn(left.rc()).empty() && nodesOn(right).empty() &&
               nodesOn(right.rc()).empty(), "Tracked paths support no DBG edits after their alignment");
}

void ag::DLLAlignmentStorage::fireSplitEdge(Edge &edge, const RAGraphPath &split) {
    VERIFY_MSG(nodesOn(edge).empty(), "Tracked paths support no DBG edits after their alignment");
}

std::vector<std::string> ag::DLLAlignmentStorage::forwardContigNames(bool drawn_only) const {
    std::vector<std::string> res;
    for (const auto &it : paths)
        if (!startsWith(it.first, "-") && (!drawn_only || it.second->isDrawn()))
            res.push_back(it.first);
    std::sort(res.begin(), res.end());
    return res;
}

std::vector<ag::VertexId> ag::DLLAlignmentStorage::pathVertices(const std::string &contig_name) {
    std::vector<VertexId> res;
    std::unordered_set<VertexId> seen;
    auto add = [&res, &seen](Vertex &v) {
        if (seen.insert(v.getId()).second)
            res.push_back(v.getId());
    };
    for (PathElement *node : paths.at(contig_name)->nodes()) {
        if (node->fragment.isInnerFragment()) {
            add(*node->fragment.vertex);
        } else {
            add(node->fragment.edge->getStart());
            add(node->fragment.edge->getFinish());
        }
    }
    return res;
}

bool ag::DLLAlignmentStorage::isOnPath(const Vertex &vertex) const {
    NodeRecord *rec = findRecord(vertex.getId());
    return rec != nullptr && !rec->empty();
}

std::unordered_map<ag::ConstVertexId, std::vector<ag::DLLAlignmentStorage::VertexTraversal>>
ag::DLLAlignmentStorage::vertexTraversals() {
    std::unordered_map<ConstVertexId, std::vector<VertexTraversal>> res;
    const bool has_reference = std::any_of(paths.begin(), paths.end(), [](const auto &p) {
        return p.second->isReference();
    });
    for (auto &[name, path] : paths) {
        if (has_reference && !path->isReference())
            continue;
        std::vector<PathElement *> nodes = path->nodes();
        for (size_t i = 0; i < nodes.size(); i++) {
            const AlignmentFragment &f = nodes[i]->fragment;
            if (!f.isInnerFragment())
                continue;
            res[f.vertex].push_back({&path->getContig(), f.seg.size(), i == 0 || i + 1 == nodes.size()});
        }
    }
    return res;
}

std::function<std::string(const ag::Vertex &)> ag::DLLAlignmentStorage::getVertexTooltipper() const {
    return [this](const Vertex &v) -> std::string {
        std::stringstream ss;
        for (const PathElement *node : nodesOn(v))
            ss << node->fragment << "\n";
        return ss.str();
    };
}

//    Only DBG edges carry nodes; supregraph edges have no fragments of their own.
std::function<std::string(const ag::Edge &)> ag::DLLAlignmentStorage::getEdgeTooltipper() const {
    return [this](const Edge &e) -> std::string {
        std::stringstream ss;
        for (const PathElement *node : nodesOn(e))
            ss << node->fragment << "\n";
        return ss.str();
    };
}

//    A DBG edge with a node, or a supregraph edge some path runs along.
std::function<std::string(const ag::Edge &)> ag::DLLAlignmentStorage::getEdgeColorer() const {
    return [this](const Edge &e) -> std::string {
        if (!nodesOn(e).empty())
            return "blue";
        for (const PathElement *node : nodesOn(e.getStart()))
            if (node->connectedToNext() && node->nextNode().fragment.isInnerFragment() &&
                    node->nextNode().fragment.vertex == e.getFinish().getId())
                return "blue";
        return "";
    };
}

std::function<std::string(const ag::Vertex &)> ag::DLLAlignmentStorage::getVertexColorer() const {
    return [this](const Vertex &v) -> std::string {
        if (isOnPath(v))
            return "blue";
        for (const Edge &e : v.incoming())
            for (const PathElement *node : nodesOn(e))
                if (node->fragment.cut_right == 0)
                    return "blue";
        for (const Edge &e : v)
            for (const PathElement *node : nodesOn(e))
                if (node->fragment.cut_left == 0)
                    return "blue";
        return "";
    };
}

ag::VertexInfo ag::DLLAlignmentStorage::getVertexInfo() const {
    return VertexInfo::Colorer(getVertexColorer()) + VertexInfo::Tooltiper(getVertexTooltipper());
}

ag::EdgeInfo ag::DLLAlignmentStorage::getEdgeInfo() const {
    return EdgeInfo::Colorer(getEdgeColorer()) + EdgeInfo::Tooltiper(getEdgeTooltipper());
}

ag::Printer ag::DLLAlignmentStorage::getPrinter() const {
    return Printer(getVertexInfo(), getEdgeInfo());
}

void ag::DLLAlignmentStorage::print(std::ostream &out) {
    out << "Contigs" << std::endl;
    for (Contig &c : contigs) {
        out << c.getInnerId() << std::endl;
        TrackedPath &path = *paths.at(c.getInnerId());
        for (PathElement *e = &path.first(); !path.isEnd(*e); e = e->next) {
            if (e->isNode())
                out << e->fragment << std::endl;
            else
                out << (e->connected.load() ? "connected" : "gap") << std::endl;
        }
    }
}

namespace {
//    g (a node of the rc contig's path) is the mirror of f (a node of the contig's path).
    bool IsMirror(const ag::AlignmentFragment &f, const ag::AlignmentFragment &g, size_t contig_size) {
        bool same_object = f.isEdgeSegment() ? g.isEdgeSegment() && g.edge == f.edge->rc().getId()
                                             : g.isInnerFragment() && g.vertex == f.vertex->rc().getId();
        return same_object && g.cut_left == f.cut_right && g.cut_right == f.cut_left &&
               g.seg.left == contig_size - f.seg.right && g.seg.right == contig_size - f.seg.left;
    }
}

bool ag::DLLAlignmentStorage::checkConsistency(std::ostream &os) {
    AssemblyGraph &graph = getGraph();
    bool ok = true;
    std::unordered_set<ConstEdgeId> live_edges;
    std::unordered_set<ConstVertexId> live_vertices;
    for (Edge &e : graph.edges())
        live_edges.insert(e.getId());
    size_t min_size = size_t(-1);
    for (Vertex &v : graph.vertices()) {
        live_vertices.insert(v.getId());
        if (!v.getSeq().empty())
            min_size = std::min(min_size, v.size());
    }
//    1. Index side.
    size_t indexed = 0;
    bool dbg = false;
    for (auto &p : edge_map.lock_table())
        for (const PathElement *node : *p.second) {
            indexed++;
            dbg = true;
            if (!node->fragment.isEdgeSegment() || node->fragment.edge != p.first) {
                os << "DLLAlignmentStorage: entry of edge " << p.first << " points to " << node->fragment << std::endl;
                ok = false;
            }
        }
    for (auto &p : vertex_map.lock_table())
        for (const PathElement *node : *p.second) {
            indexed++;
            if (!node->fragment.isInnerFragment() || node->fragment.vertex != p.first) {
                os << "DLLAlignmentStorage: entry of vertex " << p.first << " points to " << node->fragment << std::endl;
                ok = false;
            }
        }
//    Vertex index for 4: each vertex with sample segments under the hash of its first min_size nucleotides.
    std::unordered_map<hashing::htype, std::vector<Vertex *>, hashing::alt_hasher<hashing::htype>> by_prefix;
    const hashing::RollingHash window_hash(min_size == size_t(-1) ? 1 : min_size);
    if (!dbg && min_size != size_t(-1))
        for (Vertex &v : graph.vertices())
            if (!v.getSeq().empty() && !v.coverage_info.empty())
                by_prefix[window_hash.hash(v.getSeq(), 0)].push_back(&v);
    size_t nodes_count = 0;
    for (Contig &contig : contigs) {
        TrackedPath &path = *paths.at(contig.getInnerId());
        std::set<std::pair<const Vertex *, int64_t>> present;
        const AlignmentFragment *prev = nullptr;
        for (PathElement *e = &path.first(); !path.isEnd(*e); e = e->next) {
            if (e->next->prev != e) {
                os << "DLLAlignmentStorage: broken links in the path of " << contig.getInnerId() << std::endl;
                ok = false;
                break;
            }
            if (!e->isNode()) {
//                5.
                if (e->connected.load() && (!e->prev->isNode() || !e->next->isNode() ||
                        (e->prev->fragment.isInnerFragment() && e->next->fragment.isInnerFragment() &&
                         !Joins(e->prev->fragment, e->next->fragment)))) {
                    os << "DLLAlignmentStorage: a connected connector of " << contig.getInnerId()
                       << " does not join its nodes" << std::endl;
                    ok = false;
                }
                continue;
            }
            nodes_count++;
            const AlignmentFragment &f = e->fragment;
            if (e->prev->isNode() || e->next->isNode()) {
                os << "DLLAlignmentStorage: node " << f << " is not between connectors" << std::endl;
                ok = false;
            }
//            1. Path side.
            const bool live = f.isEdgeSegment() ? live_edges.count(f.edge) > 0 :
                              f.isInnerFragment() && live_vertices.count(f.vertex) > 0;
            if (!f.valid() || !live || &f.seg.contig() != &contig) {
                os << "DLLAlignmentStorage: contig " << contig.getInnerId() << " has a dead or foreign node" << std::endl;
                ok = false;
                continue;
            }
            if (!f.checkSeqMatch()) {
                os << "DLLAlignmentStorage: node " << f << " does not spell its contig segment" << std::endl;
                ok = false;
            }
//            2.
            if (prev != nullptr && (f.seg.left < prev->seg.left || f.seg.right < prev->seg.right)) {
                os << "DLLAlignmentStorage: nodes " << *prev << " and " << f << " are out of order" << std::endl;
                ok = false;
            }
            prev = &f;
//            4.
            if (!dbg && f.isInnerFragment()) {
                present.emplace(&*f.vertex, Placement(f));
                if (f.vertex->coverage_info.empty() ? !(e->connectedToPrev() && e->connectedToNext()) : !keepsNode(f)) {
                    os << "DLLAlignmentStorage: node " << f << " of " << contig.getInnerId()
                       << " is not in the normal form" << std::endl;
                    ok = false;
                }
            }
        }
        if (!dbg && min_size != size_t(-1) && contig.getSeq().size() > min_size + 1) {
            const Sequence &s = contig.getSeq();
            hashing::htype h = window_hash.hash(s, 1);
            for (size_t p = 1; p + min_size < s.size(); p++) {
                auto cand = by_prefix.find(h);
                if (cand != by_prefix.end())
                    for (Vertex *v : cand->second)
                        if (p + v->size() < s.size() && s.Subseq(p, p + v->size()) == v->getSeq() &&
                                present.count({v, int64_t(p)}) == 0) {
                            os << "DLLAlignmentStorage: vertex " << v->getId() << " occurs inside contig "
                               << contig.getInnerId() << " at " << p << " but is not in its path" << std::endl;
                            ok = false;
                        }
                h = window_hash.next(s, p, h);
            }
        }
    }
//    3. addContig stores contigs in pairs: the contig, then its rc.
    for (auto it = contigs.begin(); it != contigs.end(); std::advance(it, 2)) {
        Contig &contig = *it;
        Contig &rc_contig = *std::next(it);
        std::vector<const PathElement *> fw, bw;
        TrackedPath &fpath = *paths.at(contig.getInnerId());
        TrackedPath &bpath = *paths.at(rc_contig.getInnerId());
        for (PathElement *e = &fpath.first(); !fpath.isEnd(*e); e = e->next) fw.push_back(e);
        for (PathElement *e = &bpath.first(); !bpath.isEnd(*e); e = e->next) bw.push_back(e);
        bool mirrored = fw.size() == bw.size();
        for (size_t i = 0; mirrored && i < fw.size(); i++) {
            const PathElement &f = *fw[i];
            const PathElement &g = *bw[bw.size() - 1 - i];
            mirrored = f.isNode() == g.isNode() &&
                       (f.isNode() ? IsMirror(f.fragment, g.fragment, contig.fullSize())
                                   : f.connected.load() == g.connected.load());
        }
        if (!mirrored) {
            os << "DLLAlignmentStorage: path of " << rc_contig.getInnerId() << " does not mirror the path of "
               << contig.getInnerId() << std::endl;
            ok = false;
        }
    }
    if (nodes_count != indexed) {
        os << "DLLAlignmentStorage: " << nodes_count << " nodes in paths but " << indexed << " index entries" << std::endl;
        ok = false;
    }
    return ok;
}
