#include "visualization.hpp"

namespace ag {
    void DotPlaces::add(const std::string &id, const std::string &title, const std::vector<ConstVertexId> &vertices) {
        titles.emplace_back(id, title);
        for (ConstVertexId vid : vertices)
            membership[vid].push_back(id);
    }

    std::string DotPlaces::placesOf(const Vertex &v) const {
        auto it = membership.find(v.getId());
        return it == membership.end() ? std::string() : join(",", it->second);
    }

    DotAttributes Printer::vertexAttributes(Vertex &v) const {
        return {v.size() < 10 ? v.getSeq().str() : join("\\n", vertexInfo.get_label_info(v)),
                join(":", vertexInfo.get_color_info(v)), join(" : ", vertexInfo.get_tooltip_info(v))};
    }

    DotAttributes Printer::edgeAttributes(Edge &edge) const {
        return {join(" : ", edgeInfo.get_label_info(edge)), join(":", edgeInfo.get_color_info(edge)),
                join(" : ", edgeInfo.get_tooltip_info(edge))};
    }
}
