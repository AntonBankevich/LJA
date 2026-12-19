#include "dll_path.hpp"

#include "dll_path_storage.hpp"

ag::AlignmentFragment ag::AlignmentFragment::InnerFragment(Segment<Contig> seg, Vertex &vertex, size_t from) {
    return {seg, vertex.getId(), {}, from, vertex.size() - from - seg.size()};
}

ag::AlignmentFragment ag::AlignmentFragment::EdgeSegment(Segment<Contig> seg, Edge &edge, size_t from) {
    VERIFY(edge.fullSize() >= from + seg.size());
    return {seg, {}, edge.getId(), from, edge.fullSize() - from - seg.size()};
}

bool ag::AlignmentFragment::isLinked(const AlignmentFragment &other) const {
    if (!valid() || !other.valid() || isInnerFragment() || other.isInnerFragment()) return false;
    VERIFY(isEdgeSegment());
    VERIFY(other.isEdgeSegment());
    return edge->getFinish() == other.edge->getStart() && cut_right == 0 && other.cut_left == 0 &&
           seg.contig() == other.seg.contig() && seg.right == other.seg.left + edge->getFinish().size();
}

bool ag::AlignmentFragment::checkOverlap(const AlignmentFragment &other) const {
    return seg.inter(other.seg) && vertex == other.vertex && edge == other.edge && cut_left - seg.left == other.cut_left - other.seg.left;;
}

bool ag::AlignmentFragment::checkSeqMatch() const {
    if (isEdgeSegment())
        return seg.contig().getSeq().Subseq(seg.left, seg.right) == edge->fullSeq().Subseq(cut_left, edge->fullSize() - cut_right);
    else if (isInnerFragment()) {
        return seg.contig().getSeq().Subseq(seg.left, seg.right) == vertex->getSeq().Subseq(cut_left, vertex->size() - cut_right);
    } else {
        VERIFY(false);
    }
    return true;
}

ag::AlignmentFragment ag::AlignmentFragment::merge(const AlignmentFragment &other) const {
    return {seg.unite(other.seg), vertex, edge, std::min(cut_left, other.cut_left), std::min(cut_right, other.cut_right)};
}


