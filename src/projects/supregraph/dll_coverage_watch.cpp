#include "dll_coverage_watch.hpp"
#include <fstream>

using namespace spg;

DLLCoverageWatch::DLLCoverageWatch(ag::ResolutionFire &fire, const ag::DLLAlignmentStorage &paths,
                                   std::vector<std::string> targets) :
        ag::ResolutionListener(fire, "DLLCoverageWatch"), paths(paths), targets(std::move(targets)) {
    for (ag::Vertex &v : getGraph().vertices())
        consider(v);
}

void DLLCoverageWatch::consider(ag::Vertex &v) {
    std::string label = v.getSeq().str();
    for (size_t t = 0; t < targets.size(); t++) {
        size_t pos = targets[t].find(label);
        if (pos != std::string::npos) {
            std::lock_guard<std::mutex> lock(mutex);
            watched[&v] = {t, pos};
            return;
        }
    }
}

void DLLCoverageWatch::fireAddVertex(ag::Vertex &v) {
    consider(v);
}

void DLLCoverageWatch::fireDeleteVertex(ag::Vertex &v) {
    std::lock_guard<std::mutex> lock(mutex);
    watched.erase(&v);
}

size_t DLLCoverageWatch::check(logging::Logger &logger, const std::string &checkpoint) {
    std::lock_guard<std::mutex> lock(mutex);
    size_t missing = 0;
    for (auto &[v, w] : watched) {
//        Sample segments can arrive after the vertex is added (fireAddVertex runs first): re-check them here.
//        Marked vertices are deleted already, only not yet removed from the graph.
        if (v->marked() || v->coverage_info.empty() || paths.isOnPath(*v))
            continue;
        missing++;
        if (!reported.insert(v->getInnerId()).second)
            continue;
        logger.info() << "DLL watch, " << checkpoint << ": vertex " << v->getInnerId() << " of length " << v->size()
                      << " (target " << w.target << " at " << w.position << ", in " << v->inDeg() << ", out "
                      << v->outDeg() << ") is not on the reference path" << std::endl;
    }
    return missing;
}

std::vector<std::string> spg::ReadWatchTargets(const std::experimental::filesystem::path &fasta) {
    std::vector<std::string> res;
    std::ifstream is(fasta);
    std::string line;
    while (std::getline(is, line)) {
        if (line.empty())
            continue;
        if (line[0] == '>')
            res.emplace_back();
        else if (!res.empty())
            res.back() += line;
    }
    return res;
}
