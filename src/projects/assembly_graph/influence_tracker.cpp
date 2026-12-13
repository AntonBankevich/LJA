#include "influence_tracker.hpp"
#include "assembly_graph.hpp"
#include "common/id_index.hpp"
#include <algorithm>
#include <fstream>
#include <limits>

using namespace ag;

namespace {
    void SetMarkers(Vertex &v, __int64_t first2, __int64_t last2) {
        v.influence.first2 = first2;
        v.influence.last2 = last2;
    }

//    The middle between v's last marker and w's first one, w starting at offset v.size() + e.truncSize() - w.size() in v.
    double Boundary2(const Edge &e) {
        const Vertex &v = e.getStart();
        const Vertex &w = e.getFinish();
        const __int64_t offset = __int64_t(v.size()) + __int64_t(e.truncSize()) - __int64_t(w.size());
        return double(InfluenceMarkers(v).second + 2 * offset + InfluenceMarkers(w).first) / 2;
    }

    double Right2(const Vertex &v) {
        double sum = 0;
        size_t n = 0;
        for (const Edge &e : v) {
            sum += Boundary2(e);
            n++;
        }
        return n == 0 ? double(InfluenceMarkers(v).second) : sum / double(n);
    }
}

std::pair<__int64_t, __int64_t> ag::InfluenceMarkers(const Vertex &v) {
    if (v.influence.isSet())
        return {v.influence.first2, v.influence.last2};
    return {__int64_t(v.size()), __int64_t(v.size())};
}

double ag::InfluenceArea(const Vertex &v) {
    const double right2 = Right2(v);
    const double left2 = 2 * double(v.size()) - Right2(v.rc());
    return std::max(1.0, (right2 - left2) / 2);
}

void InfluenceTracker::fireEdgeToSupreVertex(Vertex &v, Edge &e) {
    Vertex &w = e.getFinish();
    const __int64_t w_offset = __int64_t(v.size()) - __int64_t(w.size());
    SetMarkers(v, InfluenceMarkers(e.getStart()).first, InfluenceMarkers(w).second + 2 * w_offset);
}

void InfluenceTracker::fireReplacePath(const PathReplacement &rep) {
    const RAGraphPath &old_path = rep.oldPath();
    Vertex &dominant = rep.getDominant();
    __int64_t first2 = std::numeric_limits<__int64_t>::max();
    __int64_t last2 = std::numeric_limits<__int64_t>::min();
    auto take = [&](const Vertex &v, __int64_t offset) {
        const std::pair<__int64_t, __int64_t> markers = InfluenceMarkers(v);
        first2 = std::min(first2, markers.first + 2 * offset);
        last2 = std::max(last2, markers.second + 2 * offset);
    };
    for (size_t i = 0; i <= old_path.size(); i++) {
        if (rep.survives(i) && i != rep.dominantOldIndex())
            continue;
        VERIFY(rep.oldPosition(i) >= rep.dominantPosition());
        take(old_path.getVertex(i), __int64_t(rep.oldPosition(i) - rep.dominantPosition()));
    }
    if (first2 > last2)
        return;
    SetMarkers(dominant, std::max<__int64_t>(first2, 0), std::min<__int64_t>(last2, 2 * __int64_t(dominant.size())));
}

void InfluenceTracker::fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) {
    const std::pair<__int64_t, __int64_t> markers = InfluenceMarkers(core);
    for (const auto &rec : resolution) {
        Vertex &new_vertex = *rec.first;
        const __int64_t offset = new_vertex.size() == core.size() ? 0 : 1;
        VERIFY(new_vertex.size() == core.size() + 2 * offset);
        SetMarkers(new_vertex, markers.first + 2 * offset, markers.second + 2 * offset);
    }
}

void InfluenceTracker::fireCutVertex(const VertexCut &cut) {
    const std::pair<__int64_t, __int64_t> markers = InfluenceMarkers(cut.oldVertex());
    const __int64_t shift = 2 * __int64_t(cut.startCut());
    const __int64_t size2 = 2 * __int64_t(cut.newVertex().size());
    auto clamp = [size2](__int64_t x) {return std::min(std::max<__int64_t>(x, 0), size2);};
    SetMarkers(cut.newVertex(), clamp(markers.first - shift), clamp(markers.second - shift));
}

bool InfluenceTracker::checkConsistency(std::ostream &os) {
    size_t errors = 0;
    for (Vertex &v : getGraph().vertices()) {
        const std::pair<__int64_t, __int64_t> m = InfluenceMarkers(v);
        const __int64_t size2 = 2 * __int64_t(v.size());
        if (m.first < 0 || m.first > m.second || m.second > size2) {
            errors++;
            os << "Influence markers of vertex " << v.getInnerId() << " [" << m.first << ", " << m.second
               << "] do not fit into " << size2 << " half letters\n";
        }
        const std::pair<__int64_t, __int64_t> rc = InfluenceMarkers(v.rc());
        if (rc.first != size2 - m.second || rc.second != size2 - m.first) {
            errors++;
            os << "Influence markers of vertex " << v.getInnerId() << " are not the mirror of its rc's\n";
        }
    }
    if (errors > 0)
        os << "Influence marker inconsistency: " << errors << " violation(s) found" << std::endl;
    return errors == 0;
}

void InfluenceTracker::save(const std::experimental::filesystem::path &file) {
    std::ofstream os(file);
    for (Vertex &v : getGraph().vertices())
        if (v.influence.isSet())
            os << v.getInnerId() << " " << v.influence.first2 << " " << v.influence.last2 << "\n";
    os.close();
}

void InfluenceTracker::load(const std::experimental::filesystem::path &file) {
    std::ifstream is(file);
    if (!is.good())
        return;
    AssemblyGraph &graph = getGraph();
    IdIndex<Vertex> index(graph.vertices().begin(), graph.vertices().end());
    Vertex::id_type id;
    while (is >> id) {
        __int64_t first2, last2;
        is >> first2 >> last2;
        SetMarkers(index.getById(id), first2, last2);
    }
    VERIFY_MSG(is.eof(), "Malformed influence marker file " + file.string());
    is.close();
}
