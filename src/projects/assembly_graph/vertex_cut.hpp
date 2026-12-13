#pragma once
#include "assembly_graph_base.hpp"
#include <unordered_map>

namespace ag {
//    A vertex v trimmed at its hanging ends by AssemblyGraph::cutHangingVertex: start_cut letters off its start, which
//    has no incoming edges if start_cut > 0, and end_cut letters off its end, which has no outgoing edges if end_cut > 0.
//    The new vertex spells v[start_cut, |v| - end_cut): position p of v is position p - start_cut of the new vertex.
//    Every edge of v and of v.rc() is replaced by an edge of the new vertex (of its rc) with the same code and virtual
//    type, spelling the old edge without the cut letters; replacement() maps the old edges to the new ones on both
//    strands. Fired as is and as RC(): v.rc() loses end_cut letters at its start and start_cut letters at its end.
    class VertexCut {
    private:
        Vertex &old_vertex;
        Vertex &new_vertex;
        size_t start_cut;
        size_t end_cut;
        const std::unordered_map<EdgeId, EdgeId> &edges;
    public:
        VertexCut(Vertex &old_vertex, Vertex &new_vertex, size_t start_cut, size_t end_cut,
                  const std::unordered_map<EdgeId, EdgeId> &edges) :
                old_vertex(old_vertex), new_vertex(new_vertex), start_cut(start_cut), end_cut(end_cut), edges(edges) {}
        Vertex &oldVertex() const {return old_vertex;}
        Vertex &newVertex() const {return new_vertex;}
        size_t startCut() const {return start_cut;}
        size_t endCut() const {return end_cut;}
        Edge &replacement(Edge &old_edge) const {return *edges.at(old_edge.getId());}
        VertexCut RC() const {return {old_vertex.rc(), new_vertex.rc(), end_cut, start_cut, edges};}
    };
}
