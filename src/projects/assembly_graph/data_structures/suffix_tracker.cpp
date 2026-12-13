#include "suffix_tracker.hpp"
#include <algorithm>
using namespace ag;

size_t SuffixRecord::getNumberOfPaths() const {
    size_t res = 0;
    for(const auto &p : paths)
        res += p.second;
    return res;
}

size_t SuffixRecord::countStartsWith(const GraphPath &path) const {
    VERIFY(path.empty() || path.getStart() == eid->getFinish());
    if(path.empty()) return countStartsWith(Sequence());
    return countStartsWith(Sequence(path.getFSplits().begin(), path.getFSplits().end() - path.backEdge().getCode().size() + 1));
}

bool SuffixRecord::empty() const {
    return paths.empty() && (building == nullptr || building->empty());
}

void SuffixRecord::startBuilding() {
    VERIFY(building == nullptr);
    building = std::make_unique<BuildStorage>();
    for (auto &p : paths)
        (*building)[std::move(p.first)] += p.second;
    paths.clear();
}

void SuffixRecord::finishBuilding() {
    VERIFY(building != nullptr);
    paths.clear();
    paths.reserve(building->size());
    for (auto &p : *building)
        paths.emplace_back(p.first, p.second);
    building.reset();
}

size_t SuffixRecord::countStartsWith(const Sequence &seq) const {
//        lock();
    int cnt = 0;
    for (const auto &rec: paths) {
        if (rec.first.startsWith(seq)) {
            cnt += rec.second;
        }
    }
//        unlock();
    VERIFY(cnt >= 0);
    return cnt;
}

std::string SuffixRecord::str() const {
    std::stringstream ss;
    for (const auto &path: paths) {
        ss << path.first << " " << path.second << std::endl;
    }
    return ss.str();
}

void SuffixRecord::lockFreeChangePathCnt(const Sequence &seq, int diff) {
    if (seq.empty() || diff == 0)
        return;
    if (building != nullptr) {
        auto it = building->find(seq);
        if (it == building->end()) {
            VERIFY_MSG(diff > 0, "Attempting to remove path that is not present in the record.");
            building->emplace(seq, diff);
            return;
        }
        VERIFY_MSG(it->second + diff >= 0, "Attempting to remove path that is not present in the record.");
        it->second += diff;
        if (it->second == 0)
            building->erase(it);
        return;
    }
    if (diff > 0) {
        addPath(seq, diff);
        return;
    }
    auto it = std::find_if(paths.begin(), paths.end(),
                           [&seq](const std::pair<Sequence, int> &rec) { return rec.first == seq; });
    VERIFY_MSG(it != paths.end() && it->second + diff >= 0,
               "Attempting to remove path that is not present in the record.");
    it->second += diff;
//    Order does not matter: the last entry takes the erased one's place.
    if (it->second == 0) {
        if (it + 1 != paths.end())
            *it = std::move(paths.back());
        paths.pop_back();
    }
}

void SuffixRecord::changePathCnt(const Sequence &seq, int diff) {
    lock();
    lockFreeChangePathCnt(seq, diff);
    unlock();
}

void SuffixRecord::addPath(const Sequence &seq, int diff) {
    VERIFY(diff > 0);
    VERIFY(!seq.empty());
    for (auto &path : paths) {
        if (seq == path.first) {
            path.second += diff;
            return;
        }
    }
    paths.emplace_back(seq, diff);
}

void SuffixRecord::directAddPath(const Sequence &seq, size_t cnt) {
    if (!seq.empty() && cnt > 0) {
        paths.emplace_back(seq, int(cnt));
    }
}

void SuffixRecord::clear() {
    paths.clear();
}

std::function<std::string(const Edge & )> SuffixTracker::labeler() const {
    return [this](const Edge &edge) {
        if (!hasSuffixRecord(edge))
            return std::string();
        const SuffixRecord &rec = getSuffixRecord(edge);
        std::stringstream ss;
        size_t cnt = 0;
        for (const auto &ext: rec) {
            if (ext.second > 0) {
                if (cnt < 30)
                    ss << "\\n" << ext.first << "(" << ext.second << ")";
                cnt++;
            }
        }
        if (cnt > 30) {
            ss << "\\n" << "and another " << (cnt - 30) << " records";
        }
        return ss.str();
    };
}

void SuffixTracker::processPath(PathPosition left, PathPosition right, NuclDeck::IteratorInfo cut, int diff) {
    VERIFY_MSG(cut.getCur() <= right.getFPos().getDeck().end().getCur(), "Codes were removed past a read's suffix cut");
    while (right != left && right.prevEdge().getCode().empty()) {
        --right;
    }
    //A path with no edge with a code (e.g. a read that is just res->end after a merge) visits no edge
    //that has an edge with a code after it, so it contributes to no suffix record.
    if (right == left)
        return;
    PathPosition from_pos = left;
    PathPosition to_pos = from_pos + 1;
    size_t clen = left.nextEdge().truncSize();
    VERIFY(to_pos <= right);
    Sequence read_seq(left.getFPos(), right.getFPos());
    while (from_pos != right) {
        Edge &edge = from_pos.nextEdge();
        clen -= edge.truncSize();
        ++from_pos;
        SuffixRecord *erec = findRecord(edge);
        const size_t need = erec == nullptr ? 0 : erec->getMaxSuffixLength();
//        An edge without a record stores nothing, but to_pos must stay ahead of from_pos for the edges after it. A
//        stored suffix never ends with an edge without a code.
        while (to_pos < right && (clen < need || (erec == nullptr && to_pos == from_pos) ||
                                  (to_pos != from_pos && to_pos.prevEdge().getCode().empty()))) {
            Edge &new_edge = to_pos.nextEdge();
            clen += new_edge.truncSize();
            to_pos += new_edge;
        }
        VERIFY(to_pos <= right);
        VERIFY(to_pos == from_pos || !to_pos.prevEdge().getCode().empty());
        const int begin = from_pos.getFPos().getCur();
        const int end = std::min(to_pos.getFPos().getCur(), cut.getCur());
        if (erec != nullptr && clen >= min_len && end > begin) {
            const int offset = left.getFPos().getCur();
            erec->changePathCnt(read_seq.Subseq(begin - offset, end - offset), diff);
        }
    }
}

//    The same walk as processPath(left, right, cut, diff), over the edges of one direction of a path, with the codes
//    new_code gives instead of the edges' current ones, and the cut at the end of the path (where the read's suffix ends
//    are put when its path is reset).
void SuffixTracker::processNewCodes(const std::vector<Edge *> &edges, const EdgeCodeFunction &new_code) {
    std::vector<Sequence> codes;
    codes.reserve(edges.size());
    std::vector<size_t> pos(edges.size() + 1, 0);
    for (size_t i = 0; i < edges.size(); i++) {
        codes.push_back(new_code(*edges[i]));
        pos[i + 1] = pos[i] + codes.back().size();
    }
    size_t right = edges.size();
    while (right > 0 && codes[right - 1].empty())
        right--;
    if (right == 0)
        return;
    NuclDeck deck;
    for (size_t i = 0; i < right; i++)
        deck.push_back(codes[i]);
    const Sequence read_seq(deck.begin(), deck.end());
    size_t from = 0;
    size_t to = 1;
    size_t clen = edges[0]->truncSize();
    while (from != right) {
        Edge &edge = *edges[from];
        clen -= edge.truncSize();
        ++from;
        SuffixRecord *erec = findRecord(edge);
        const size_t need = erec == nullptr ? 0 : erec->getMaxSuffixLength();
        while (to < right && (clen < need || (erec == nullptr && to == from) || (to != from && codes[to - 1].empty()))) {
            clen += edges[to]->truncSize();
            to++;
        }
        VERIFY(to == from || !codes[to - 1].empty());
        const size_t begin = pos[from];
        const size_t end = pos[to];
        if (erec != nullptr && clen >= min_len && end > begin)
            erec->changePathCnt(read_seq.Subseq(begin, end), 1);
    }
}

void SuffixTracker::processNewCodes(const GraphPath &path, const EdgeCodeFunction &new_code) {
    if (!path.valid() || path.isLegacy())
        return;
    std::vector<Edge *> forward;
    for (Edge &edge : path.edges())
        forward.push_back(&edge);
    std::vector<Edge *> backward;
    backward.reserve(forward.size());
    for (auto it = forward.rbegin(); it != forward.rend(); ++it)
        backward.push_back(&(*it)->rc());
    processNewCodes(forward, new_code);
    processNewCodes(backward, new_code);
}

std::vector<SuffixRecord *> SuffixTracker::allRecords() {
    std::vector<SuffixRecord *> records;
    auto lt = edge_data.lock_table();
    for (auto &p : lt)
        records.push_back(p.second.get());
    return records;
}

void SuffixTracker::build(size_t threads, const std::function<void(const AlignedRead &)> &add) {
    std::vector<SuffixRecord *> records = allRecords();
    omp_set_num_threads(threads);
#pragma omp parallel for default(none) shared(records) schedule(dynamic, 1000)
    for (size_t i = 0; i < records.size(); i++)
        records[i]->startBuilding();
#pragma omp parallel for default(none) shared(storage, add) schedule(dynamic, 100)
    for (size_t i = 0; i < storage->size(); i++) {
        if(!(*storage)[i].getPath().empty())
            add((*storage)[i]);
    }
#pragma omp parallel for default(none) shared(records) schedule(dynamic, 1000)
    for (size_t i = 0; i < records.size(); i++)
        records[i]->finishBuilding();
}

void SuffixTracker::fillFromStorage(logging::Logger &logger, size_t threads) {
    logger.info() << "Collecting and storing read suffixes" << std::endl;
    build(threads, [this](const AlignedRead &read) {fireAddRead(read);});
    logger.info() << "Finished collecting and storing read suffixes" << std::endl;
}

void SuffixTracker::fireBeforeReadCodesReset(logging::Logger &logger, size_t threads, const EdgeCodeFunction &new_code) {
    logger.info() << "Refilling read suffixes in the reset codes" << std::endl;
    std::vector<SuffixRecord *> records = allRecords();
    omp_set_num_threads(threads);
#pragma omp parallel for default(none) shared(records) schedule(dynamic, 1000)
    for (size_t i = 0; i < records.size(); i++) {
        records[i]->clear();
        records[i]->max_suffix_len = max_len;
    }
    build(threads, [this, &new_code](const AlignedRead &read) {processNewCodes(read.getPath(), new_code);});
    logger.info() << "Finished refilling read suffixes" << std::endl;
}

//    Legacy paths (subreads of deleted vertices) are empty, so they hold no suffixes; their vertex is gone, so they must
//    not be walked.
void SuffixTracker::processPath(const GraphPath &path, NuclDeck::IteratorInfo fend, NuclDeck::IteratorInfo rend,
                                int diff) {
    if (path.valid() && !path.isLegacy()) {
        processPath(path.firstPosition(), path.lastPosition(), fend, diff);
        processPath(path.lastPosition().RC(), path.firstPosition().RC(), rend, diff);
    }
}

void SuffixTracker::fireAddRead(const AlignedRead &read) {
    processRead(read, 1);
}

//    The corrected path becomes the read's path as it is now (no graph operation can come in between), and its suffix
//    ends then are its current ends (AlignedRead::setPath).
void SuffixTracker::fireRerouteRead(AlignedRead &read) {
    processRead(read, -1);
    const GraphPath &corrected = read.getCorrected();
    processPath(corrected, corrected.getFSplits().end(), corrected.getRSplits().end(), 1);
}

void SuffixTracker::fireInvalidateRead(AlignedRead &read) {
    processRead(read, -1);
}

SuffixTracker::SuffixTracker(AlignedReadStorage &storage, AssemblyGraph &graph,
                             size_t _min_len, size_t _max_len) :
        AlignedReadStorageListener(storage, "SuffixTracker"), ResolutionListener(graph, "SuffixTracker"), storage(&storage),
        min_len(_min_len), max_len(_max_len) {
    for(Edge &e : graph.edges()) {
        if (holdsRecord(e))
            edge_data.insert(e.getId(), std::make_unique<SuffixRecord>(e, max_len));
    }
}

void SuffixTracker::transferRecord(const Edge &from, Edge &to, bool copy, const Sequence &cut, size_t cut_len) {
    SuffixRecord &src = getSuffixRecord(from);
    size_t max_len = src.getMaxSuffixLength();
    max_len -= std::min(max_len, cut_len);
    std::unique_ptr<SuffixRecord> rec = std::make_unique<SuffixRecord>(to, max_len);
    if (cut.empty()) {
        rec->paths = copy ? src.paths : std::move(src.paths);
    } else {
//        Only the first letter is compared: the paths are continuations of reads in the graph, and those starting with
//        cut's first letter take the edge that cut spells. They all spell cut fully, so they stay distinct after it.
        for (const auto &p : src)
            if (p.first.size() > cut.size() && p.first[0] == cut[0])
                rec->directAddPath(p.first.Subseq(cut.size()), p.second);
    }
    edge_data.insert_or_assign(to.getId(), std::move(rec));
}

void SuffixTracker::moveRecord(const Edge &from, Edge &to, const Edge *through) {
    transferRecord(from, to, false, through == nullptr ? Sequence() : through->getCode(),
                   through == nullptr ? 0 : through->truncSize());
}

void SuffixTracker::copyRecord(const Edge &from, Edge &to, const Edge *through) {
    transferRecord(from, to, true, through == nullptr ? Sequence() : through->getCode(),
                   through == nullptr ? 0 : through->truncSize());
}

//    Each strand's call moves the records of the edges leaving its old vertex and of their rc.
void SuffixTracker::fireCutVertex(const VertexCut &cut) {
    for (Edge &out : cut.oldVertex())
        for (Edge *e : {&out, &out.rc()})
            if (hasSuffixRecord(*e))
                moveRecord(*e, cut.replacement(*e));
}

//    The new edge takes over from the path's last edge, after which reads continue the same way.
void SuffixTracker::fireMergePathToEdge(const RAGraphPath &path, Edge &new_edge) {
    moveRecord(path.backEdge(), new_edge);
}

//    Reads continue after Q's last edge as after P's last edge, and after a replacement as after the edge it replaces,
//    except that P's codes are cut off when they moved into the replacements of the edges into P's start.
void SuffixTracker::fireReplacePath(const PathReplacement &rep) {
    const RAGraphPath &old_path = rep.oldPath();
    if (rep.newPath().size() > 0 && holdsRecord(rep.newPath().backEdge()))
        moveRecord(old_path.backEdge(), rep.newPath().backEdge());
    if (rep.startReplaced()) {
        const bool cut = rep.codesToReplacedStart();
        const Sequence codes = cut ? rep.oldCodes() : Sequence();
        const size_t cut_len = cut ? old_path.truncLen() : 0;
        for (Edge &in : old_path.getStart().incoming())
            if (holdsRecord(rep.replacement(in)))
                transferRecord(in, rep.replacement(in), false, codes, cut_len);
    }
    if (rep.endReplaced())
        for (Edge &out : old_path.getFinish())
            if (!rep.closesLoop(out) && holdsRecord(rep.replacement(out)))
                moveRecord(out, rep.replacement(out));
}

void
SuffixTracker::fireMergeTipsToEdge(Edge &new_edge, Edge &left, Edge &right, const AlignmentForm &,
                                   const AlignmentForm &) {
    moveRecord(right, new_edge);
}

//    No read crosses a split vertex (the split contract), so the pieces before the last have empty records. A self-rc
//    edge fires only once.
void SuffixTracker::fireSplitEdge(Edge &edge, const RAGraphPath &split) {
    for (Edge &piece : split.edges())
        if (piece != split.backEdge())
            edge_data.insert_or_assign(piece.getId(), std::make_unique<SuffixRecord>(piece, max_len));
    moveRecord(edge, split.backEdge());
}

bool SuffixTracker::fireCheckConsistency(std::ostream &os) {
//        Single-threaded only; lock_table() is just libcuckoo's only full-table iteration API.
    bool ok = true;
    for(AlignedRead &read : *storage)
        processRead(read, -1);
    {
        auto lt = edge_data.lock_table();
        for (auto &p : lt) {
            SuffixRecord &rec = *p.second;
            if(!rec.empty()) {
                os << "SuffixTracker: record of edge " << p.first << " keeps suffixes not given by the stored reads:\n"
                   << rec.str();
                ok = false;
            }
        }
    }
    for(AlignedRead &read : *storage)
        processRead(read, 1);
    return ok;
}

//e = u -> w becomes u -> v -> w; reads continue after v -> w as they did after e. A self-rc e fires only once.
void SuffixTracker::fireEdgeToSupreVertex(Vertex &v, Edge &e) {
    VERIFY_MSG(e.getVirtualType() != VirtualType::unset,
               "A DBG can not be converted to a supregraph with a SuffixTracker attached: attach it after conversion");
    if (holdsRecord(v.front()))
        moveRecord(e, v.front());
}

void SuffixTracker::fireDeleteEdge(Edge &edge) {
    edge_data.erase(edge.getId());
}

//The pair in -> out is replaced by an edge into out's finish w (new_vertex -> w or a direct edge), after which reads
//continue as they did after the path in -> out: in's suffixes continuing through out, out's code cut off. in always has
//a record (it is virtually suffix: core has several incoming edges); new_vertex -> w always needs one, a direct edge
//only if virtually suffix. A copy of core (1-to-1 pair) stands for core itself: u -> copy, virtually suffix, takes in's
//whole record (all of in's reads continue through out); copy -> w is a prefix edge and holds none.
void SuffixTracker::fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) {
    for (const auto &rec : resolution) {
        if (rec.first->size() == core.size())
            copyRecord(rec.second.incoming(), rec.first->incFront());
        else
            copyRecord(rec.second.incoming(), rec.first->front(), &rec.second.outgoing());
    }
    for (const auto &rec : resolution.newEdges())
        if (holdsRecord(*rec.first))
            copyRecord(rec.second.incoming(), *rec.first, &rec.second.outgoing());
}

bool SuffixTracker::checkConsistency(std::ostream &os) {
    size_t errors = 0;
    for (Edge &e : getGraph().edges()) {
        if (holdsRecord(e) && findRecord(e) == nullptr) {
            os << "Suffix tracker inconsistency: edge " << e.getInnerId() << " " << e.getStart().getInnerId() << " -> "
               << e.getFinish().getInnerId() << " must hold a record but has none\n";
            errors++;
        }
    }
    return errors == 0;
}
