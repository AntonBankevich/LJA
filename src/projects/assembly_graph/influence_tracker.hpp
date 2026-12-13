#pragma once

#include "graph_listeners.hpp"
#include <experimental/filesystem>
#include <utility>

namespace ag {
//    Influence markers are positions in a vertex that delimit the stretch of sequence whose coverage evidence the vertex
//    owns. They are kept apart from sample segments. Every DBG k-mer starts with one marker at its centre, which is
//    also what an unset VertexData::influence means. Operations carry markers into the vertices they create, so that
//    the influence area (InfluenceArea) is additive along unbranching paths: merging a path gives a vertex whose area
//    is the sum of the areas of the merged vertices.
//    Positions are in half letters (InfluenceSpan). Only the first and last marker of a vertex matter, so only they are
//    stored. A member of every AssemblyGraph, after SampleSegmentTracker.
    class InfluenceTracker : public ResolutionListener {
    public:
        explicit InfluenceTracker(ResolutionFire &graph) : ResolutionListener(graph, "InfluenceTracker") {}

//        v spells e: e's start is a prefix of v and e's finish a suffix, so v gets the first marker of the start and the
//        last marker of the finish.
        void fireEdgeToSupreVertex(Vertex &v, Edge &e) override;
//        The dominant vertex gets the outermost markers of itself (if it was on the old path) and of the removed vertices,
//        at their offsets in it. Surviving vertices keep theirs.
        void fireReplacePath(const PathReplacement &replacement) override;
//        Every new vertex gets the core's markers at the core's offset in it: 0 for an exact copy, 1 for a + core + b.
        void fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) override;
//        The markers move with the kept part, clamped into it.
        void fireCutVertex(const VertexCut &cut) override;
//        Markers lie within their vertex (first <= last), and v.rc() holds the mirror of v's markers.
        bool checkConsistency(std::ostream &os) override;

//        One line per vertex with set markers: id first2 last2. load expects the graph loaded with the same vertex ids and
//        leaves vertices missing from the file (or every vertex, if there is no file) with the centre marker.
        void save(const std::experimental::filesystem::path &file);
        void load(const std::experimental::filesystem::path &file);
    };

//    The first and last influence marker of v, in half letters from its start (the centre if unset).
    std::pair<__int64_t, __int64_t> InfluenceMarkers(const Vertex &v);

//    The length of the stretch v's coverage evidence covers, in letters. The boundary across an edge v -> w is the middle
//    between v's last marker and w's first; v's right boundary is the mean over its outgoing edges (its last marker if it
//    has none), the left boundary is the mirror of the rc's right one. The area is right - left, but at least 1: a
//    k-mer, or a vertex that inherited a k-mer's single marker, would otherwise have none.
    double InfluenceArea(const Vertex &v);
}
