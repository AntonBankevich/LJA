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
}
