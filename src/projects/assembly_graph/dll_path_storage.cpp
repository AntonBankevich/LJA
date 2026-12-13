#include "dll_path_storage.hpp"

#include "dll_path.hpp"
#include "sequences/contigs.hpp"
#include "common/id_index.hpp"
#include <omp.h>
#include <fstream>
#include <algorithm>
#include <map>
#include <sstream>
#include <unordered_set>
#include <set>

namespace ag {
    class Edge;
}

void ag::PathDrawer::draw(Contig &contig, const std::vector<VertexId> &vertices, const std::string &event_tag) {
    if (vertices.empty() || omp_in_parallel())
        return;
    const std::string &contig_name = contig.getInnerId();
    if (startsWith(contig_name, "-") || contig.truncSize() > max_contig_length)
        return;
    std::unordered_set<ConstVertexId> vertex_set(vertices.begin(), vertices.end());
    std::function<std::string(const Vertex &)> colorer = [vertex_set](const Vertex &v) -> std::string {
        return vertex_set.count(v.getId()) ? "orange" : "";
    };
    Printer p = printer + VertexInfo::Colorer(colorer);
    std::experimental::filesystem::path fname = figuresFor(contig_name).nextFile(event_tag);
    p.printDot(fname, Component::neighbourhood(*graph, vertices, radius, max_size));
}

ag::DLLAlignmentStorage::PositionRecord &ag::DLLAlignmentStorage::getRecords(ConstVertexId vid) const {
    PositionRecord *res = nullptr;
    vertex_map.find_fn(vid, [&res](const std::unique_ptr<PositionRecord> &ptr) {res = ptr.get();});
    VERIFY(res != nullptr);
    return *res;
}

ag::DLLAlignmentStorage::PositionRecord &ag::DLLAlignmentStorage::getRecords(ConstEdgeId eid) const {
    PositionRecord *res = nullptr;
    edge_map.find_fn(eid, [&res](const std::unique_ptr<PositionRecord> &ptr) {res = ptr.get();});
    VERIFY(res != nullptr);
    return *res;
}

void ag::DLLAlignmentStorage::logPath(Contig &contig, const std::string &source) {
    if (!log_stream)
        return;
    std::lock_guard<std::mutex> guard(pathLock(contig));
    *log_stream << "Change in observed path during " << source << ": " << contig.getInnerId() << ":";
    for (AlignmentFragment &f : alignments.at(contig.getInnerId()))
        *log_stream << " " << f;
    *log_stream << std::endl;
}

std::unordered_set<ag::VertexId>
ag::DLLAlignmentStorage::OwnedVertices(std::initializer_list<const RAGraphPath *> paths) {
    std::unordered_set<VertexId> res;
    for (const RAGraphPath *path : paths)
        for (Vertex &v : path->vertices()) {
            res.insert(v.getId());
            res.insert(v.rc().getId());
        }
    return res;
}

void ag::DLLAlignmentStorage::logChange(Contig &contig, const std::unordered_set<VertexId> &touched,
                                        const std::string &source, const std::unordered_set<VertexId> *owned) {
    if (!log_stream)
        return;
    std::lock_guard<std::mutex> guard(pathLock(contig));
    DLLAlignmentPath &path = alignments.at(contig.getInnerId());
    std::vector<DLLPathPosition> positions;
    auto collect = [&](const PositionRecord &record) {
        for (const DLLPathPosition &pos : record) {
            if (!pos.valid() || pos.extracted() || &pos->seg.contig() != &contig)
                continue;
            positions.push_back(pos);
            if (pos != path.begin())
                positions.push_back(pos.prev());
            if (pos.next() != path.end())
                positions.push_back(pos.next());
        }
    };
    for (VertexId v : touched) {
        if (owned != nullptr && owned->count(v) == 0)
            continue;
        if (hasRecords(*v))
            collect(getRecords(v));
        for (Edge &e : *v)
            if (hasRecords(e))
                collect(getRecords(e.getId()));
        for (Edge &e : v->incoming())
            if (hasRecords(e))
                collect(getRecords(e.getId()));
    }
    logPositions(contig, path, std::move(positions), source);
}

void ag::DLLAlignmentStorage::logPositions(Contig &contig, DLLAlignmentPath &path,
                                           std::vector<DLLPathPosition> positions, const std::string &source) {
    std::sort(positions.begin(), positions.end(), [](const DLLPathPosition &a, const DLLPathPosition &b) {
        return std::make_tuple(a->seg.left, a->seg.right, &*a) < std::make_tuple(b->seg.left, b->seg.right, &*b);
    });
    positions.erase(std::unique(positions.begin(), positions.end(),
                                [](const DLLPathPosition &a, const DLLPathPosition &b) {return &*a == &*b;}),
                    positions.end());
//    Debug check: consecutive edge fragments through a common vertex should be linked (the contig runs on through the
//    vertex); a pair that is not usually means a misplaced fragment.
    std::ostringstream anomalies;
    for (const DLLPathPosition &pos : positions) {
        DLLPathPosition next = pos.next();
        if (next == path.end() || !pos->isEdgeSegment() || !next->isEdgeSegment())
            continue;
        if (pos->edge->getFinish() != next->edge->getStart() || pos->isLinked(*next))
            continue;
        anomalies << "Unlinked edge fragments through vertex " << pos->edge->getFinish().getId() << " of size "
                  << pos->edge->getFinish().size() << " after " << source << ": " << *pos << " (full size "
                  << pos->edge->fullSize() << ") then " << *next << " (full size " << next->edge->fullSize() << ")\n";
    }
    if (!log_all_changes && anomalies.tellp() == 0)
        return;
    std::ostringstream message;
    message << "Change in observed path during " << source << ": " << contig.getInnerId() << ":";
    for (const DLLPathPosition &pos : positions)
        message << " " << *pos;
    message << "\n" << anomalies.str();
    std::lock_guard<std::mutex> log_guard(*log_lock);
    *log_stream << message.str() << std::flush;
}

void ag::DLLAlignmentStorage::recordTouch(std::unordered_map<Contig *, std::unordered_set<VertexId>> &touched,
                                           const AlignmentFragment &fragment) {
    Contig &contig = fragment.seg.contig();
    std::unordered_set<VertexId> &verts = touched[&contig];
    if (fragment.isInnerFragment()) {
        verts.insert(fragment.vertex);
    } else if (fragment.isEdgeSegment()) {
        verts.insert(fragment.edge->getStart().getId());
        verts.insert(fragment.edge->getFinish().getId());
    }
}

void ag::DLLAlignmentStorage::addContig(Contig &contig, DLLAlignmentPath &&p) {
    path_locks.emplace(&contig, std::make_unique<std::mutex>());
    DLLAlignmentPath &path = (alignments[contig.getInnerId()] = std::move(p));
    for (DLLPathPosition pos = path.begin(); pos != path.end(); ++pos) {
        if (pos->isEdgeSegment()) {
            edge_map.upsert(pos->edge, [&](std::unique_ptr<PositionRecord> &rec) {rec->emplace_back(pos);},
            std::make_unique<PositionRecord>(1, pos));
        } else if (pos->isInnerFragment()) {
            vertex_map.upsert((*pos).vertex, [&](std::unique_ptr<PositionRecord> &rec) {rec->emplace_back(pos);},
            std::make_unique<PositionRecord>(1, pos));
        } else {
            VERIFY(false);
        }
    }
}

//    Per forward contig: ">name", its sequence, then for the contig and its rc a line with the number of fragments and a
//    line per fragment: "V vid" or "E vid eid", then the contig segment [left, right) and the cuts.
void ag::DLLAlignmentStorage::save(const std::experimental::filesystem::path &file) {
    std::ofstream os(file);
    for (Contig &contig : contigs) {
        if (contig.getInnerId()[0] == '-')
            continue;
        os << ">" << contig.getInnerId() << "\n" << contig.getSeq() << "\n";
        for (const std::string &name : {contig.getInnerId(), "-" + contig.getInnerId()}) {
            DLLAlignmentPath &path = alignments.at(name);
            os << path.calculateSize() << "\n";
            for (AlignmentFragment &fragment : path) {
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
    std::string name;
    while (is >> name) {
        VERIFY(name[0] == '>');
        std::string seq;
        is >> seq;
        contigs.emplace_back(Sequence(seq), name.substr(1));
        Contig &contig = contigs.back();
        contigs.push_back(contig.RC());
        for (Contig *strand : {&contig, &contigs.back()}) {
            size_t n;
            is >> n;
            DLLAlignmentPath path;
            for (size_t i = 0; i < n; i++) {
                std::string type;
                Vertex::id_type vid;
                is >> type >> vid;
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
                path.push_back(AlignmentFragment(Segment<Contig>(*strand, left, right), vertex, edge, cut_left,
                                                 cut_right));
            }
            addContig(*strand, std::move(path));
        }
    }
    VERIFY_MSG(is.eof(), "Malformed path file " + file.string());
}

ag::DLLAlignmentStorage::DLLPathPosition ag::DLLAlignmentStorage::insertBefore(Edge &edge, DLLPathPosition pos,
    AlignmentFragment fragment) {
    VERIFY(fragment.checkSeqMatch());
    VERIFY(fragment.edge== edge.getId());
    DLLPathPosition new_pos = pos.insertBefore(fragment);
    edge_map.upsert(edge.getId(), [&](std::unique_ptr<PositionRecord> &rec) {rec->emplace_back(new_pos);},
            std::make_unique<PositionRecord>(1, new_pos));
    return new_pos;
}

ag::DLLAlignmentStorage::DLLPathPosition ag::DLLAlignmentStorage::insertAfter(Edge &edge, DLLPathPosition pos,
    AlignmentFragment fragment) {
    VERIFY(fragment.checkSeqMatch());
    VERIFY(fragment.edge== edge.getId());
    DLLPathPosition new_pos = pos.insertAfter(fragment);
    edge_map.upsert(edge.getId(), [&](std::unique_ptr<PositionRecord> &rec) {rec->emplace_back(new_pos);},
            std::make_unique<PositionRecord>(1, new_pos));
    return new_pos;
}

ag::DLLAlignmentStorage::DLLPathPosition ag::DLLAlignmentStorage::insertBefore(Vertex &vertex, DLLPathPosition pos,
    AlignmentFragment fragment) {
    VERIFY(fragment.checkSeqMatch());
    VERIFY(fragment.vertex== vertex.getId());
    DLLPathPosition new_pos = pos.insertBefore(fragment);
    vertex_map.upsert(vertex.getId(), [&](std::unique_ptr<PositionRecord> &rec) {rec->emplace_back(new_pos);},
            std::make_unique<PositionRecord>(1, new_pos));
    return new_pos;
}

ag::DLLAlignmentStorage::DLLPathPosition ag::DLLAlignmentStorage::insertAfter(Vertex &vertex, DLLPathPosition pos,
    AlignmentFragment fragment) {
    VERIFY(fragment.checkSeqMatch());
    VERIFY(fragment.vertex== vertex.getId());
    DLLPathPosition new_pos = pos.insertAfter(fragment);
    vertex_map.upsert(vertex.getId(), [&](std::unique_ptr<PositionRecord> &rec) {rec->emplace_back(new_pos);},
            std::make_unique<PositionRecord>(1, new_pos));
    return new_pos;
}

ag::DLLAlignmentPath & ag::DLLAlignmentStorage::addContig(Contig new_contig,
                                                          std::vector<AlignmentChain<Contig, Edge>> &als) {
    contigs.push_back(std::move(new_contig));
    Contig &contig = contigs.back();
    contigs.push_back(contig.RC());
    Contig &rc_contig = contigs.back();
    std::vector<AlignmentChain<Contig, Edge>> forward;
    std::vector<AlignmentChain<Contig, Edge>> backward;
    for (AlignmentChain<Contig, Edge> &chain : als) {
        size_t k = chain.seg_to.contig().getStart().size();
        forward.emplace_back(contig, chain.seg_to.contig(), chain.seg_from.left, chain.seg_to.left, chain.seg_from.size());
        backward.emplace_back(rc_contig, chain.seg_to.contig().rc(), rc_contig.fullSize() - chain.seg_from.right - k, chain.seg_to.contig().truncSize() - chain.seg_to.right, chain.seg_from.size());
    }
    backward = {backward.rbegin(), backward.rend()};
    addContig(contig, std::move(forward));
    addContig(rc_contig, std::move(backward));
    return alignments[contig.getInnerId()];
}

void ag::DLLAlignmentStorage::fireDeleteVertex(Vertex &v) {
    if (!hasRecords(v))
        return;
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    for (DLLPathPosition &pos : getRecords(v.getId())) {
        VERIFY(pos.valid());
        VERIFY(pos->isInnerFragment());
        recordTouch(touched, *pos);
        pos.erase();
    }
    vertex_map.erase(v.getId());
    for (auto &p : touched)
        logChange(*p.first, p.second, "fireDeleteVertex");
}

//    A fragment that starts inside the edge's start (cut_left > 0) does not contain it, and its start segment may not even
//    fit in the contig.
void ag::DLLAlignmentStorage::keepStart(DLLPathPosition pos) {
    if (pos->cut_left != 0)
        return;
    Vertex &start = pos->edge->getStart();
    Segment<Contig> start_seg(pos->seg.contig(), pos->seg.left, pos->seg.left + start.size());
    DLLPathPosition prev = pos.prev();
    bool covered = prev->isLinked(*pos) || (prev->isInnerFragment() && prev->vertex == start.getId() && prev->seg == start_seg);
    if (!covered)
        insertBefore(start, pos, AlignmentFragment::InnerFragment(start_seg, start, 0));
}

void ag::DLLAlignmentStorage::keepFinish(DLLPathPosition pos) {
    if (pos->cut_right != 0)
        return;
    Vertex &finish = pos->edge->getFinish();
    Segment<Contig> finish_seg(pos->seg.contig(), pos->seg.right - finish.size(), pos->seg.right);
    DLLPathPosition next = pos.next();
    bool covered = pos->isLinked(*next) || (next->isInnerFragment() && next->vertex == finish.getId() && next->seg == finish_seg);
    if (!covered)
        insertAfter(finish, pos, AlignmentFragment::InnerFragment(finish_seg, finish, 0));
}

void ag::DLLAlignmentStorage::fireDeleteEdge(Edge &e) {
    if (!hasRecords(e))
        return;
    for (DLLPathPosition &pos : getRecords(e.getId())) {
        if (!pos.valid()) continue;
        Contig &contig = pos->seg.contig();
//        Neighbouring fragments may be changed by threads deleting other edges of the same path.
        std::lock_guard<std::mutex> guard(pathLock(contig));
        const bool in_path = !pos.extracted();
        if (in_path) {
//            A suffix (prefix) edge spells its start (finish), so the fragment becomes an inner fragment there unless
//            the linked neighbour already ends (starts) at it. Only this fragment goes: the vertices of a linked run
//            of suffix (prefix) edges before (after) it are live proper infixes of the contig and stay in the path.
            if (pos->edge->isSuffix()) {
                keepFinish(pos);
                if (!pos.prev()->isLinked(*pos))
                    insertBefore(pos->edge->getStart(), pos,
                        AlignmentFragment::InnerFragment(pos->seg, pos->edge->getStart(), pos->cut_left));
            } else if (pos->edge->isPrefix()) {
                keepStart(pos);
                if (!pos->isLinked(*pos.next()))
                    insertAfter(pos->edge->getFinish(), pos,
                        AlignmentFragment::InnerFragment(pos->seg, pos->edge->getFinish(), pos->cut_left));
            } else {
                keepStart(pos);
                keepFinish(pos);
            }
        }
//        The changed part of the path: two fragments on each side of the deleted one (the inner fragments just inserted
//        and the fragments they meet). Logged before the lock is released: erased fragments are freed, so positions
//        cannot be kept past it.
        std::vector<DLLPathPosition> around;
        DLLAlignmentPath *path = nullptr;
        if (log_stream && in_path) {
            path = &alignments.at(contig.getInnerId());
            DLLPathPosition p = pos;
            for (size_t i = 0; i < 2 && p != path->begin(); i++) {
                p = p.prev();
                around.push_back(p);
            }
            p = pos;
            for (size_t i = 0; i < 2 && p.next() != path->end(); i++) {
                p = p.next();
                around.push_back(p);
            }
        }
        pos.erase();
        if (!around.empty())
            logPositions(contig, *path, std::move(around), "fireDeleteEdge");
    }
    edge_map.erase(e.getId());
}

void ag::DLLAlignmentStorage::fireEdgeToSupreVertex(Vertex &v, Edge &e) {
    if (!hasRecords(e)) return;
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    for (DLLPathPosition &pos : getRecords(e.getId())) {
        recordTouch(touched, *pos);
        bool link_left = pos.prev()->isLinked(*pos);
        bool link_right = pos->isLinked(*pos.next());
        if (!link_left && !link_right) {
            insertBefore(v, pos, AlignmentFragment::InnerFragment(pos->seg, v, pos->cut_left));
        } else {
            if (link_left) {
                insertBefore(v.incFront(), pos, AlignmentFragment::EdgeSegment(pos->seg, v.incFront(), pos->cut_left));
            }
            if (link_right) {
                insertAfter(v.front(), pos, AlignmentFragment::EdgeSegment(pos->seg, v.front(), pos->cut_left));
            }
        }
        pos.extract();
    }
    for (auto &p : touched) {
        logChange(*p.first, p.second, "fireEdgeToSupreVertex");
        if (drawer)
            drawer->draw(*p.first, {p.second.begin(), p.second.end()}, "fireEdgeToSupreVertex");
    }
}

//    A cut vertex has incoming edges only if its start is not cut and outgoing edges only if its end is not, so a fragment
//    on the vertex may lose letters at both ends, one on an entering edge only at its end and one on a leaving edge only
//    at its start. Each strand's call handles its old vertex and the edges entering and leaving it; across the two calls
//    every edge is handled once (the other strand's edges carry the rc contigs).
void ag::DLLAlignmentStorage::fireCutVertex(const VertexCut &cut) {
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    Vertex &old_vertex = cut.oldVertex();
    Vertex &new_vertex = cut.newVertex();
//    The fragment at pos without the parts in the first lo and last hi letters of its vertex or edge, or an invalid
//    fragment if nothing is left.
    auto clip = [](const AlignmentFragment &f, size_t lo, size_t hi, VertexId vertex, EdgeId edge) {
        const size_t trim_left = f.cut_left >= lo ? 0 : lo - f.cut_left;
        const size_t trim_right = f.cut_right >= hi ? 0 : hi - f.cut_right;
        if (trim_left + trim_right >= f.seg.size())
            return AlignmentFragment();
        Segment<Contig> seg(f.seg.contig(), f.seg.left + trim_left, f.seg.right - trim_right);
        return AlignmentFragment(seg, vertex, edge, f.cut_left + trim_left - lo, f.cut_right + trim_right - hi);
    };
    auto moveFragments = [&](PositionRecord &record, size_t lo, size_t hi, Vertex *to_vertex, Edge *to_edge) {
        for (DLLPathPosition &pos : record) {
            if (!pos.valid())
                continue;
            std::lock_guard<std::mutex> guard(pathLock(pos->seg.contig()));
            recordTouch(touched, *pos);
            if (!pos.extracted()) {
                AlignmentFragment f = clip(*pos, lo, hi, to_vertex ? to_vertex->getId() : VertexId(),
                                           to_edge ? to_edge->getId() : EdgeId());
                if (f.valid()) {
                    if (to_vertex)
                        insertBefore(*to_vertex, pos, f);
                    else
                        insertBefore(*to_edge, pos, f);
                }
            }
            pos.erase();
        }
    };
    if (hasRecords(old_vertex)) {
        moveFragments(getRecords(old_vertex.getId()), cut.startCut(), cut.endCut(), &new_vertex, nullptr);
        vertex_map.erase(old_vertex.getId());
    }
    for (Edge &in : old_vertex.incoming()) {
        if (!hasRecords(in))
            continue;
        moveFragments(getRecords(in.getId()), 0, cut.endCut(), nullptr, &cut.replacement(in));
        edge_map.erase(in.getId());
    }
    for (Edge &out : old_vertex) {
        if (!hasRecords(out))
            continue;
        moveFragments(getRecords(out.getId()), cut.startCut(), 0, nullptr, &cut.replacement(out));
        edge_map.erase(out.getId());
    }
    for (auto &p : touched)
        logChange(*p.first, p.second, "fireCutVertex");
}

void ag::DLLAlignmentStorage::fireReplacePath(const PathReplacement &rep) {
    if (rep.newPath().size() == 0)
        mergeIntoDominant(rep);
    else
        extendFragments(rep);
}

//    Q = [D]. A run of linked fragments over the edges into P's start, P's edges and the edges out of P's finish is
//    rewritten run-wise, so that it stays linked: P's part joins the fragment on the edge entering D before it (that
//    edge spells all of D), else the fragment on the edge leaving D after it (extended back to where the run entered D),
//    else becomes an inner fragment of D. Positions in D are positions in P (D spells P); an edge out of P's finish
//    starts at the finish's position in D.
void ag::DLLAlignmentStorage::mergeIntoDominant(const PathReplacement &rep) {
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    const RAGraphPath &old_path = rep.oldPath();
    Vertex &dominant = rep.getDominant();
    Vertex &start = old_path.getStart();
    Vertex &finish = old_path.getFinish();
    const size_t finish_position = rep.oldPosition(old_path.size());
    std::unordered_map<ConstEdgeId, size_t> index;
    for (size_t i = 0; i < old_path.size(); i++)
        index[old_path.getEdge(i).getId()] = i;
    auto on_path = [&](const Edge &e) {return index.find(e.getId()) != index.end();};
    auto is_outer = [&](const Edge &e) {return !on_path(e) && (e.getFinish() == start || e.getStart() == finish);};
    auto involved = [&](const AlignmentFragment &f) {return f.isEdgeSegment() && (on_path(*f.edge) || is_outer(*f.edge));};
    auto target = [&](Edge &e) -> Edge & {
        return (e.getFinish() == start && rep.startReplaced()) || (e.getStart() == finish && rep.endReplaced()) ?
               rep.replacement(e) : e;
    };
    std::vector<DLLPathPosition> candidates;
    auto collect = [&](const Edge &e) {
        if (hasRecords(e))
            for (DLLPathPosition &pos : getRecords(e.getId()))
                candidates.push_back(pos);
    };
    for (Edge &e : old_path.edges())
        collect(e);
    for (Edge &e : start.incoming())
        collect(e);
    for (Edge &e : finish)
        collect(e);
    for (DLLPathPosition pos : candidates) {
        if (!pos.valid() || pos.extracted() || !involved(*pos))
            continue;
//        Neighbouring fragments of the contig may be changed by threads merging other paths.
        std::lock_guard<std::mutex> guard(pathLock(pos->seg.contig()));
        DLLPathPosition head = pos;
        while (head.prev()->isLinked(*head) && involved(*head.prev()))
            head = head.prev();
        std::vector<DLLPathPosition> run = {head};
        while (run.back()->isLinked(*run.back().next()) && involved(*run.back().next()))
            run.push_back(run.back().next());
        std::vector<AlignmentFragment> result;
//        A visit of D: absorbed into result.back() if the run entered D along an edge, else collected in visit_seg from
//        visit_from in D.
        bool in_dominant = false;
        bool absorbed = false;
        size_t visit_from = 0;
        Segment<Contig> visit_seg;
        for (DLLPathPosition &p : run) {
            recordTouch(touched, *p);
            const AlignmentFragment &f = *p;
            Edge &e = *f.edge;
            if (on_path(e)) {
                if (!in_dominant) {
                    in_dominant = true;
                    absorbed = !result.empty();
                    visit_from = rep.oldPosition(index[e.getId()]) + f.cut_left;
                    visit_seg = f.seg;
                }
                if (absorbed)
                    result.back() = AlignmentFragment::EdgeSegment(result.back().seg.unite(f.seg), *result.back().edge,
                                                                   result.back().cut_left);
                else
                    visit_seg = visit_seg.unite(f.seg);
            } else if (in_dominant) {
//                Leaving D along an edge out of the finish, which now starts at D's start.
                in_dominant = false;
                if (absorbed)
                    result.push_back(AlignmentFragment::EdgeSegment(
                            Segment<Contig>(f.seg.contig(), f.seg.left - finish_position, f.seg.right), target(e), 0));
                else
                    result.push_back(AlignmentFragment::EdgeSegment(visit_seg.unite(f.seg), target(e), visit_from));
            } else {
                const size_t shift = e.getStart() == finish ? finish_position : 0;
                result.push_back(AlignmentFragment::EdgeSegment(f.seg, target(e), shift + f.cut_left));
            }
        }
        if (in_dominant && !absorbed)
            result.push_back(AlignmentFragment::InnerFragment(visit_seg, dominant, visit_from));
        for (const AlignmentFragment &f : result) {
            if (f.isEdgeSegment())
                insertBefore(*f.edge, head, f);
            else
                insertBefore(dominant, head, f);
        }
        for (DLLPathPosition &p : run)
            p.extract();
    }
    for (size_t i = 0; i <= old_path.size(); i++) {
        Vertex &v = old_path.getVertex(i);
        if (!rep.survives(i) && hasRecords(v))
            for (DLLPathPosition &pos : getRecords(v.getId()))
                if (pos.valid() && !pos.extracted()) {
                    std::lock_guard<std::mutex> guard(pathLock(pos->seg.contig()));
                    recordTouch(touched, *pos);
                    insertBefore(dominant, pos, AlignmentFragment::InnerFragment(pos->seg, dominant, rep.oldPosition(i) + pos->cut_left));
                    pos.extract();
                }
    }
    const std::unordered_set<VertexId> owned = OwnedVertices({&old_path, &rep.newPath()});
    for (auto &p : touched) {
        logChange(*p.first, p.second, "fireReplacePath", &owned);
        if (drawer)
            drawer->draw(*p.first, {p.second.begin(), p.second.end()}, "fireReplacePath");
    }
}

void ag::DLLAlignmentStorage::fireMergePathToEdge(const RAGraphPath &path, Edge &new_edge) {
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    size_t shift = 0;
    for (Edge &edge: path.edges()) {
        if (hasRecords(edge)) {
            for (DLLPathPosition &pos : getRecords(edge.getId())) {
                if (!pos.valid() || pos.extracted())
                    continue;
                recordTouch(touched, *pos);
                size_t extra_shift = 0;
                AlignmentFragment new_fragment = AlignmentFragment::EdgeSegment(pos->seg, new_edge, shift + pos->cut_left);
                DLLPathPosition last_pos = pos.next();
                for (; last_pos.prev()->isLinked(*last_pos) && last_pos->edge->getStart() != path.getFinish(); last_pos = last_pos.next()) {
                    extra_shift += last_pos.prev()->edge->rc().truncSize();
                    AlignmentFragment edge_fragment = AlignmentFragment::EdgeSegment(last_pos->seg, new_edge, shift + extra_shift + last_pos->cut_left);
                    new_fragment = new_fragment.merge(edge_fragment);
                    last_pos.prev().extract();
                }
                last_pos.prev().extract();
                insertBefore(new_edge, last_pos, new_fragment);
            }
        }
        shift += edge.rc().truncSize();
    }
//    An inner fragment on an interior vertex (at shift in new_edge) goes to new_edge itself. If new_edge is a prefix
//    (suffix) edge it spells its finish (start), so the fragment goes into that vertex at the same position.
    shift = 0;
    for (Vertex &v : path.innerVertices()) {
        shift += v.rc().front().truncSize();
        if (hasRecords(v))
            for (DLLPathPosition &pos : getRecords(v.getId()))
                if (pos.valid() && !pos.extracted()) {
                    recordTouch(touched, *pos);
                    if (new_edge.isPrefix() || new_edge.isSuffix()) {
                        Vertex &spelled = new_edge.isPrefix() ? new_edge.getFinish() : new_edge.getStart();
                        insertBefore(spelled, pos, AlignmentFragment::InnerFragment(pos->seg, spelled, shift + pos->cut_left));
                    } else {
                        insertBefore(new_edge, pos, AlignmentFragment::EdgeSegment(pos->seg, new_edge, shift + pos->cut_left));
                    }
                    pos.extract();
                }
    }
    const std::unordered_set<VertexId> owned = OwnedVertices({&path});
    for (auto &p : touched) {
        logChange(*p.first, p.second, "fireMergePathToEdge", &owned);
        if (drawer)
            drawer->draw(*p.first, {p.second.begin(), p.second.end()}, "fireMergePathToEdge");
    }
}

void ag::DLLAlignmentStorage::fireMergeTipsToEdge(Edge &new_edge, Edge &left, Edge &right, const AlignmentForm &left_al,
    const AlignmentForm &right_al) {
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    if (hasRecords(left)) {
        size_t match_size = 0;
        size_t start_pos = left.truncSize() - left_al.queryLength();
        auto col = left_al.columns().begin();
        for (auto col = left_al.columns().begin(); col != left_al.columns().end() &&
                                                   match_size < left_al.queryLength() && (*col).event == CigarEvent::M &&
                                                   left.truncSeq()[start_pos + match_size]==new_edge.truncSeq()[start_pos + match_size]; ++col) {
            match_size++;
        }
        size_t min_right_cut = left_al.queryLength() - match_size;
        for (DLLPathPosition &pos : getRecords(left.getId())) {
            if (!pos.valid()) continue;
            VERIFY(!pos.extracted());
            recordTouch(touched, *pos);
            if (left.truncSize() > pos->cut_left + min_right_cut) {
                size_t extra_cut = std::max(min_right_cut, pos->cut_right) - pos->cut_right;
                AlignmentFragment new_fragment = AlignmentFragment::EdgeSegment(pos->seg.shrinkRightBy(extra_cut), new_edge, pos->cut_left);
                insertBefore(new_edge, pos, new_fragment);
            }
            pos.extract();
        }
        for (DLLPathPosition &pos : getRecords(left.rc().getId())) {
            if (!pos.valid()) continue;
            VERIFY(!pos.extracted());
            recordTouch(touched, *pos);
            if (left.rc().truncSize() > pos->cut_right + min_right_cut) {
                size_t extra_cut = std::max(min_right_cut, pos->cut_left) - pos->cut_left;
                AlignmentFragment new_fragment = AlignmentFragment::EdgeSegment(pos->seg.shrinkLeftBy(extra_cut),
                    new_edge.rc(), new_edge.fullSize() - pos->cut_left - pos->seg.size() + extra_cut);
                insertAfter(new_edge.rc(), pos, new_fragment);
            }
            pos.extract();
        }
    }
    for (auto &p : touched) {
        logChange(*p.first, p.second, "fireMergeTipsToEdge");
        if (drawer)
            drawer->draw(*p.first, {p.second.begin(), p.second.end()}, "fireMergeTipsToEdge");
    }
}

void ag::DLLAlignmentStorage::fireSplitEdge(Edge &edge, const RAGraphPath &split) {
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    if (hasRecords(edge)) {
        for (DLLPathPosition &pos : getRecords(edge.getId())) {
            recordTouch(touched, *pos);
            size_t e_left_cut = 0;
            size_t e_right_cut = edge.truncSize();
            for (Edge &e : split.edges()) {
                e_right_cut -= e.truncSize();
                if (pos->cut_left < edge.fullSize() - e_right_cut - e.getFinish().size() &&
                    pos->cut_right < edge.fullSize() - e_left_cut - e.getStart().size()) {
                    size_t sub_left_cut = std::max(e_left_cut, pos->cut_left);
                    size_t sub_right_cut = std::max(e_right_cut, pos->cut_right);
                    size_t len = edge.fullSize() - sub_left_cut - sub_right_cut;
                    Segment<Contig> subseg(pos->seg.contig(), pos->seg.left + sub_left_cut - pos->cut_left,
                                           pos->seg.left + sub_left_cut - pos->cut_left + len);
                    insertBefore(e, pos, AlignmentFragment::EdgeSegment(subseg, e, sub_left_cut - e_left_cut));
                    }
                e_left_cut += e.rc().truncSize();
            }
            pos.extract();
        }
        edge_map.erase(edge.getId());
    }
    for (auto &p : touched) {
        logChange(*p.first, p.second, "fireSplitEdge");
        if (drawer)
            drawer->draw(*p.first, {p.second.begin(), p.second.end()}, "fireSplitEdge");
    }
}

void ag::DLLAlignmentStorage::fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) {
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    std::unordered_map<EdgeId, std::unordered_map<EdgeId, EdgeId>> direct;
    for (const std::pair<EdgeId, InOutEdgePair> &p : resolution.newEdges())
        direct[p.second.incomingId()][p.second.outgoingId()] = p.first;
//    Only a linked pair in -> out of a resolved connection is rerouted. Everything else stays on the old edges and is
//    handled by fireDeleteEdge: the contig keeps u and w but loses core.
    for (Edge &inc: core.incoming())
        if (hasRecords(inc))
            for (DLLPathPosition &left : getRecords(inc.getId())) {
                DLLPathPosition right = left.next();
                bool paired = left.valid() && !left.extracted() && left->isLinked(*right) && right->edge->getStart() == core;
//                Debug: the contig enters core and leaves it by the next fragment, but the two are not linked, so the
//                connection is not rerouted and the contig loses core.
                if (!paired && log_stream && left.valid() && !left.extracted() && right.valid() && !right.extracted() &&
                        right->isEdgeSegment() && right->edge->getStart() == core) {
                    std::lock_guard<std::mutex> log_guard(*log_lock);
                    *log_stream << "fireResolveVertex: unlinked pass through core " << core.getId() << " of size "
                                << core.size() << ": " << *left << " (full size " << inc.fullSize() << ") then "
                                << *right << " (full size " << right->edge->fullSize() << ")\n" << std::flush;
                }
                if (paired) {
                    Edge &out = *right->edge;
                    Contig &contig = left->seg.contig();
//                    The contig covers [L, R); core occurs at [c0, c1).
                    size_t L = left->seg.left, R = right->seg.right;
                    size_t c0 = right->seg.left, c1 = left->seg.right;
                    Segment<Contig> whole = left->seg.unite(right->seg);
                    auto dit = direct.find(inc.getId());
                    bool rerouted = true;
                    if (dit != direct.end() && dit->second.find(out.getId()) != dit->second.end()) {
//                        Direct edge u -> w spells u + out.truncSeq().
                        Edge &edge = *dit->second.at(out.getId());
                        touched[&contig].insert(edge.getStart().getId());
                        insertBefore(edge, left, AlignmentFragment::EdgeSegment(whole, edge, left->cut_left));
                    } else if (resolution.contains(inc, out)) {
//                        newv = a + core + b at [c0 - 1, c1 + 1): u -> newv spells u + b, newv -> w spells a + w. A copy
//                        of core (d = 0) is at [c0, c1).
                        Vertex &newv = resolution.get(inc, out);
                        const size_t d = newv.size() == core.size() ? 0 : 1;
                        touched[&contig].insert(newv.getId());
                        size_t nl = std::max(L, c0 - d), nr = std::min(R, c1 + d);
//                        A side gets its edge if the contig reaches beyond newv there, or covers u from its start
//                        (w to its end): that keeps u (w) in the path and linked to its neighbour.
                        bool to_u = L + d < c0 || left->cut_left == 0;
                        bool to_w = R > c1 + d || right->cut_right == 0;
                        if (to_u)
                            insertBefore(newv.incFront(), left, AlignmentFragment::EdgeSegment(
                                    Segment<Contig>(contig, L, nr), newv.incFront(), left->cut_left));
                        if (to_w)
                            insertBefore(newv.front(), left, AlignmentFragment::EdgeSegment(
                                    Segment<Contig>(contig, nl, R), newv.front(), nl - (c0 - d)));
                        if (!to_u && !to_w)
                            insertBefore(newv, left, AlignmentFragment::InnerFragment(
                                    Segment<Contig>(contig, nl, nr), newv, nl - (c0 - d)));
                    } else {
                        rerouted = false;
                    }
                    if (rerouted) {
                        right.extract();
                        left.extract();
                    }
                }
            }
    for (auto &p : touched) {
        logChange(*p.first, p.second, "fireResolveVertex");
        if (drawer)
            drawer->draw(*p.first, {p.second.begin(), p.second.end()}, "fireResolveVertex");
    }
}

void ag::DLLAlignmentStorage::extendFragments(const PathReplacement &rep) {
    std::unordered_map<Contig *, std::unordered_set<VertexId>> touched;
    const RAGraphPath &old_path = rep.oldPath();
    const RAGraphPath &new_path = rep.newPath();
//    Three shapes (fireReplacePath also fires the rc of the ordinary one):
//      start replaced: P = x -> w, Q = v -> w, v = x + t;
//      end replaced (rc of the above): P = w -> x, Q = w -> v, v = t + x;
//      self-rc x: P = u -> x -> w, Q = u -> v -> w, v = t' + x + t with |t'| = |t|.
    const bool start_replaced = rep.startReplaced();
    const bool end_replaced = rep.endReplaced();
    const bool self_rc = !start_replaced && !end_replaced;
    VERIFY(old_path.size() == new_path.size() && old_path.size() == (self_rc ? 2 : 1));
    VERIFY(!(start_replaced && end_replaced));
    Vertex &x = self_rc ? old_path.getVertex(1) : start_replaced ? old_path.getStart() : old_path.getFinish();
    Vertex &v = rep.getDominant();
    VERIFY(v == (self_rc ? new_path.getVertex(1) : start_replaced ? new_path.getStart() : new_path.getFinish()));
    const size_t t = self_rc ? (v.size() - x.size()) / 2 : v.size() - x.size();
    const size_t offset = start_replaced ? 0 : t;  // where x starts in v
//    Edges at x and their replacements at v: those that grow by t at their end (they enter v, which goes on past x's
//    end), those that grow by t at their start (they leave v, which starts before x), and those of the same length.
    std::vector<std::pair<Edge *, Edge *>> grow_end, grow_start, same;
    if (self_rc) {
        grow_end.emplace_back(&old_path.getEdge(0), &new_path.getEdge(0));
        grow_start.emplace_back(&old_path.getEdge(1), &new_path.getEdge(1));
    } else if (start_replaced) {
        for (Edge &in : x.incoming())
            grow_end.emplace_back(&in, &rep.replacement(in));
        same.emplace_back(&old_path.getEdge(0), &new_path.getEdge(0));
    } else {
        for (Edge &out : x)
            grow_start.emplace_back(&out, &rep.replacement(out));
        same.emplace_back(&old_path.getEdge(0), &new_path.getEdge(0));
    }
    auto live = [](const DLLPathPosition &pos) {return pos.valid() && !pos.extracted();};
//    Decided before anything moves: a contig spells new bases at v's end only if its fragment entering x is linked to
//    the next fragment, and new bases at v's start only if its fragment leaving x is linked from the previous one; and
//    then only as many as that neighbouring fragment covers (the contig may end, or leave the graph, inside them).
    struct Move {
        DLLPathPosition pos;
        Edge *target;
        size_t extend;  // new bases the fragment gains
        bool at_start;  // the target grows at its start
    };
    std::vector<Move> moves;
    auto collect = [&](const std::vector<std::pair<Edge *, Edge *>> &edges, bool at_start, bool may_extend) {
        for (const auto &[old_edge, new_edge] : edges) {
            if (!hasRecords(*old_edge))
                continue;
            for (DLLPathPosition &pos : getRecords(old_edge->getId())) {
                if (!live(pos))
                    continue;
                int64_t extend = 0;
                if (may_extend && !at_start) {
//                    The next fragment starts at x's start; what it covers past x's end is new.
                    DLLPathPosition next = pos.next();
                    if (pos->isLinked(*next))
                        extend = int64_t(next->seg.right) - int64_t(next->seg.left + x.size());
                } else if (may_extend) {
//                    The previous fragment ends at x's end; what it covers before x's start is new.
                    DLLAlignmentPath &path = alignments.at(pos->seg.contig().getInnerId());
                    if (pos != path.begin() && pos.prev()->isLinked(*pos))
                        extend = int64_t(pos->seg.left) - int64_t(pos.prev()->seg.left);
                }
                extend = std::max<int64_t>(0, std::min<int64_t>(extend, int64_t(t)));                moves.push_back({pos, new_edge, size_t(extend), at_start});
            }
        }
    };
    collect(grow_end, false, true);
    collect(grow_start, true, true);
    collect(same, false, false);
    auto replace = [&](DLLPathPosition &pos, auto &target, const AlignmentFragment &fragment) {
        recordTouch(touched, *pos);
        DLLPathPosition new_pos = insertBefore(target, pos, fragment);
        recordTouch(touched, *new_pos);
        pos.extract();
    };
    if (hasRecords(x))
        for (DLLPathPosition &pos : getRecords(x.getId()))
            if (live(pos))
                replace(pos, v, AlignmentFragment::InnerFragment(pos->seg, v, pos->cut_left + offset));
    for (Move &m : moves) {
        const Segment<Contig> &seg = m.pos->seg;
        size_t from = m.pos->cut_left + (m.at_start ? t : 0);
        Segment<Contig> new_seg = seg;
        if (m.at_start) {
            new_seg = Segment<Contig>(seg.contig(), seg.left - m.extend, seg.right);
            from -= m.extend;
        } else {
            new_seg = Segment<Contig>(seg.contig(), seg.left, seg.right + m.extend);
        }
        replace(m.pos, *m.target, AlignmentFragment::EdgeSegment(new_seg, *m.target, from));
    }
    const std::unordered_set<VertexId> owned = OwnedVertices({&old_path, &new_path});
    for (auto &p : touched) {
        logChange(*p.first, p.second, "fireReplacePath", &owned);
        if (drawer)
            drawer->draw(*p.first, {p.second.begin(), p.second.end()}, "fireReplacePath");
    }
}

std::vector<std::string> ag::DLLAlignmentStorage::passingContigs(const Vertex &vertex) const {
    std::vector<std::string> res;
    if (!hasRecords(vertex))
        return res;
    std::unordered_set<std::string> seen;
    for (const DLLPathPosition &pos : getRecords(vertex.getId())) {
        VERIFY(pos->isInnerFragment());
        const std::string &name = pos->seg.contig().getInnerId();
        if (seen.insert(name).second)
            res.push_back(name);
    }
    return res;
}

std::vector<std::string> ag::DLLAlignmentStorage::passingForwardContigs(const Vertex &vertex) const {
    std::vector<std::string> res;
    if (!hasRecords(vertex))
        return res;
    std::unordered_set<std::string> seen;
    for (const DLLPathPosition &pos : getRecords(vertex.getId())) {
        VERIFY(pos->isInnerFragment());
        const std::string &name = pos->seg.contig().getInnerId();
        if (!startsWith(name, "-") && seen.insert(name).second)
            res.push_back(name);
    }
    return res;
}

std::vector<std::string> ag::DLLAlignmentStorage::forwardContigNames() const {
    std::vector<std::string> res;
    for (const auto &it : alignments)
        if (!startsWith(it.first, "-"))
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
    for (AlignmentFragment &f : alignments.at(contig_name)) {
        if (f.isInnerFragment()) {
            add(*f.vertex);
        } else if (f.isEdgeSegment()) {
            add(f.edge->getStart());
            add(f.edge->getFinish());
        }
    }
    return res;
}

bool ag::DLLAlignmentStorage::isOnPath(const Vertex &vertex) const {
    auto live = [](const DLLPathPosition &pos) {return pos.valid() && !pos.extracted();};
    if (hasRecords(vertex))
        for (const DLLPathPosition &pos : getRecords(vertex.getId()))
            if (live(pos))
                return true;
    for (const Edge &e : vertex.incoming())
        if (hasRecords(e))
            for (const DLLPathPosition &pos : getRecords(e.getId()))
                if (live(pos) && pos->cut_right < vertex.size())
                    return true;
    for (const Edge &e : vertex)
        if (hasRecords(e))
            for (const DLLPathPosition &pos : getRecords(e.getId()))
                if (live(pos) && pos->cut_left < vertex.size())
                    return true;
    return false;
}

std::unordered_map<ag::ConstVertexId, std::vector<ag::DLLAlignmentStorage::VertexTraversal>>
ag::DLLAlignmentStorage::vertexTraversals() {
    std::unordered_map<ConstVertexId, std::vector<VertexTraversal>> res;
//    The traversal of a vertex the path is currently in: its index in res, how far its pieces reach in the vertex, and
//    the contig position where the vertex starts according to its last piece.
    struct Open {
        size_t index;
        size_t reach;
        int64_t start_in_contig;
    };
    for (auto &[name, path] : alignments) {
        std::vector<const AlignmentFragment *> fragments;
        for (const AlignmentFragment &f : path)
            fragments.push_back(&f);
        std::unordered_map<ConstVertexId, Open> open;
        for (size_t i = 0; i < fragments.size(); i++) {
            const AlignmentFragment &f = *fragments[i];
            const bool at_end = i == 0 || i + 1 == fragments.size();
//            Pieces in path order: vertex, [from, to) in vertex coordinates, and the contig position where the vertex
//            starts according to the piece. In the full sequence of an edge u -> v, u is the prefix and v the suffix.
            struct Piece {
                const Vertex *vertex;
                size_t from;
                size_t to;
                int64_t start_in_contig;
            };
            std::vector<Piece> pieces;
            const int64_t fragment_start = int64_t(f.seg.left) - int64_t(f.cut_left);  // contig position of offset 0
            if (f.isInnerFragment()) {
                pieces.push_back({&*f.vertex, f.cut_left, f.vertex->size() - f.cut_right, fragment_start});
            } else {
                const Edge &e = *f.edge;
                const size_t from = f.cut_left;
                const size_t to = e.fullSize() - f.cut_right;
                const Vertex &u = e.getStart();
                const Vertex &v = e.getFinish();
                if (from < u.size())
                    pieces.push_back({&u, from, std::min(to, u.size()), fragment_start});
                const size_t v_start = e.fullSize() - v.size();
                if (to > v_start)
                    pieces.push_back({&v, std::max(from, v_start) - v_start, to - v_start,
                                      fragment_start + int64_t(v_start)});
            }
//            A piece continues the open traversal if it reaches further into the vertex, or if it places the vertex at
//            the same contig position (an overlapping piece of the same copy). Otherwise the path entered the vertex
//            again: a new traversal.
            for (const Piece &piece : pieces) {
                std::vector<VertexTraversal> &traversals = res[piece.vertex->getId()];
                auto it = open.find(piece.vertex->getId());
                if (it == open.end() ||
                        (piece.to <= it->second.reach && piece.start_in_contig != it->second.start_in_contig)) {
                    traversals.push_back({&f.seg.contig(), 0, false});
                    it = open.insert_or_assign(piece.vertex->getId(),
                                               Open{traversals.size() - 1, piece.from, piece.start_in_contig}).first;
                }
                Open &o = it->second;
                VertexTraversal &t = traversals[o.index];
                if (piece.to > std::max(piece.from, o.reach))
                    t.covered += piece.to - std::max(piece.from, o.reach);
                o.reach = std::max(o.reach, piece.to);
                o.start_in_contig = piece.start_in_contig;
                t.at_end = t.at_end || at_end;
            }
        }
    }
    return res;
}

std::function<std::string(const ag::Vertex &)> ag::DLLAlignmentStorage::getVertexTooltipper() const {
    std::function<std::string(const Vertex &)> res = [this](const Vertex &v)->std::string {
        if (!hasRecords(v)) return "";
        std::stringstream ss;
        for (DLLPathPosition pos : getRecords(v.getId())) {
            AlignmentFragment f = *pos;
            ss << f << "\n";
        }
        return ss.str();
    };
    return res;
}

std::function<std::string(const ag::Edge &)> ag::DLLAlignmentStorage::getEdgeTooltipper() const {
    std::function<std::string(const Edge &)> res = [this](const Edge &e)->std::string {
        if (!hasRecords(e)) return "";
        std::stringstream ss;
        for (DLLPathPosition pos : getRecords(e.getId())) {
            AlignmentFragment f = *pos;
            ss << f << "\n";
        }
        return ss.str();
    };
    return res;
}

std::function<std::string(const ag::Edge &)> ag::DLLAlignmentStorage::getEdgeColorer() const {
    std::function<std::string(const Edge &)> res = [this](const Edge &e)->std::string {
        if (!hasRecords(e)) return "";
        return "blue";
    };
    return res;
}

std::function<std::string(const ag::Vertex &)> ag::DLLAlignmentStorage::getVertexColorer() const {
//    Besides vertices with inner fragments, vertices the path passes through between edge fragments: an edge fragment
//    without a cut on a side spells the whole vertex on that side.
    std::function<std::string(const Vertex &)> res = [this](const Vertex &v)->std::string {
        if (hasRecords(v)) return "blue";
        for (const Edge &e : v.incoming())
            if (hasRecords(e))
                for (const DLLPathPosition &pos : getRecords(e.getId()))
                    if (pos.valid() && !pos.extracted() && pos->cut_right == 0)
                        return "blue";
        for (const Edge &e : v)
            if (hasRecords(e))
                for (const DLLPathPosition &pos : getRecords(e.getId()))
                    if (pos.valid() && !pos.extracted() && pos->cut_left == 0)
                        return "blue";
        return "";
    };
    return res;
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
    for (Contig &c: contigs) {
        out << c.getInnerId() << std::endl;
        DLLAlignmentPath &path = alignments.at(c.getInnerId());
        for (AlignmentFragment f: path) {
            out << f << std::endl;
        }
    }
    out << "Vertices" << std::endl;
    for (auto &p: vertex_map.lock_table()) {
        out << p.first << std::endl;
        for (DLLPathPosition pos: *p.second) {
            out << *pos << std::endl;
        }
    }
    out << "Edges" << std::endl;
    for (auto &p: edge_map.lock_table()) {
        out << p.first << std::endl;
        for (DLLPathPosition pos: *p.second) {
            out << *pos << std::endl;
        }
    }
}

namespace {
//    g (a fragment of the rc contig's path) is the mirror of f (a fragment of the contig's path).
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
//    1. Index side: every live entry is a fragment on its key; count them to compare with the paths.
    size_t indexed = 0;
    for (auto &p : edge_map.lock_table())
        for (const DLLPathPosition &pos : *p.second)
            if (pos.valid() && !pos.extracted()) {
                indexed++;
                if (!pos->isEdgeSegment() || pos->edge != p.first) {
                    os << "DLLAlignmentStorage: entry of edge " << p.first << " points to fragment " << *pos << std::endl;
                    ok = false;
                }
            }
    for (auto &p : vertex_map.lock_table())
        for (const DLLPathPosition &pos : *p.second)
            if (pos.valid() && !pos.extracted()) {
                indexed++;
                if (!pos->isInnerFragment() || pos->vertex != p.first) {
                    os << "DLLAlignmentStorage: entry of vertex " << p.first << " points to fragment " << *pos << std::endl;
                    ok = false;
                }
            }
//    Vertex index for 4: each vertex with sample segments under its first min_size nucleotides.
    std::unordered_map<std::string, std::vector<std::pair<Vertex *, std::string>>> by_prefix;
    if (min_size != size_t(-1))
        for (Vertex &v : graph.vertices())
            if (!v.getSeq().empty() && !v.coverage_info.empty()) {
                std::string s = v.getSeq().str();
                by_prefix[s.substr(0, min_size)].emplace_back(&v, std::move(s));
            }
    size_t fragments = 0;
    for (Contig &contig : contigs) {
        DLLAlignmentPath &path = alignments.at(contig.getInnerId());
        std::set<std::pair<const Vertex *, size_t>> present;
        const AlignmentFragment *prev = nullptr;
        for (const AlignmentFragment &f : path) {
            fragments++;
//            1. Path side.
            bool live = f.isEdgeSegment() ? live_edges.count(f.edge) > 0 : f.isInnerFragment() && live_vertices.count(f.vertex) > 0;
            if (!f.valid() || !live || &f.seg.contig() != &contig) {
                os << "DLLAlignmentStorage: contig " << contig.getInnerId() << " has a dead or foreign fragment" << std::endl;
                ok = false;
            } else {
                if (!f.checkSeqMatch()) {
                    os << "DLLAlignmentStorage: fragment " << f << " does not spell its contig segment" << std::endl;
                    ok = false;
                }
//                2.
                if (prev != nullptr && (f.seg.left < prev->seg.left || f.seg.right < prev->seg.right)) {
                    os << "DLLAlignmentStorage: fragments " << *prev << " and " << f << " are out of order" << std::endl;
                    ok = false;
                }
                if (f.isInnerFragment()) {
                    if (f.cut_left <= f.seg.left)
                        present.emplace(&*f.vertex, f.seg.left - f.cut_left);
                } else {
                    if (f.cut_left == 0)
                        present.emplace(&f.edge->getStart(), f.seg.left);
                    if (f.cut_right == 0)
                        present.emplace(&f.edge->getFinish(), f.seg.right - f.edge->getFinish().size());
                }
            }
            prev = &f;
        }
//        4.
        if (min_size != size_t(-1)) {
            std::string s = contig.getSeq().str();
            for (size_t p = 1; p + min_size < s.size(); p++) {
                auto cand = by_prefix.find(s.substr(p, min_size));
                if (cand != by_prefix.end())
                    for (const std::pair<Vertex *, std::string> &v : cand->second)
                        if (p + v.second.size() < s.size() && s.compare(p, v.second.size(), v.second) == 0 &&
                                present.count({v.first, p}) == 0) {
                            os << "DLLAlignmentStorage: vertex " << v.first->getId() << " occurs inside contig "
                               << contig.getInnerId() << " at " << p << " but is not in its path" << std::endl;
                            ok = false;
                        }
            }
        }
    }
//    3. addContig stores contigs in pairs: the contig, then its rc.
    for (auto it = contigs.begin(); it != contigs.end(); std::advance(it, 2)) {
        Contig &contig = *it;
        Contig &rc_contig = *std::next(it);
        std::vector<const AlignmentFragment *> fw, bw;
        for (const AlignmentFragment &f : alignments.at(contig.getInnerId())) fw.push_back(&f);
        for (const AlignmentFragment &f : alignments.at(rc_contig.getInnerId())) bw.push_back(&f);
        bool mirrored = fw.size() == bw.size();
        for (size_t i = 0; mirrored && i < fw.size(); i++)
            mirrored = IsMirror(*fw[i], *bw[bw.size() - 1 - i], contig.fullSize());
        if (!mirrored) {
            os << "DLLAlignmentStorage: path of " << rc_contig.getInnerId() << " does not mirror the path of "
               << contig.getInnerId() << std::endl;
            ok = false;
        }
    }
    if (fragments != indexed) {
        os << "DLLAlignmentStorage: " << fragments << " fragments in paths but " << indexed << " live index entries" << std::endl;
        ok = false;
    }
    return ok;
}
