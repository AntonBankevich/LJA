#pragma once

#include "assembly_graph/assembly_graph.hpp"
#include "assembly_graph/dll_path_storage.hpp"
#include <mutex>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace spg {

//    Debug aid: finds the moment the tracked reference path loses a vertex it must contain.
//    Watched vertices are the live vertices whose label is a substring of one of the target sequences (e.g. final
//    vertices that occur in the reference but are not on its path) and that have sample segments. Each of them occurs
//    in the reference wherever its target does, so DLLAlignmentStorage must keep it on the path (its invariant 4).
//    check() is called at checkpoints between graph operations and logs every watched vertex that is not on the path,
//    once per vertex, with the checkpoint, so the first report names the operation that dropped it.
    class DLLCoverageWatch : public ag::ResolutionListener {
    public:
        DLLCoverageWatch(ag::ResolutionFire &fire, const ag::DLLAlignmentStorage &paths,
                         std::vector<std::string> targets);

        void fireAddVertex(ag::Vertex &v) override;
        void fireDeleteVertex(ag::Vertex &v) override;

//        Logs the watched vertices that are not on the path and were not reported before. Returns their number.
        size_t check(logging::Logger &logger, const std::string &checkpoint);
        size_t watchedCount() const {return watched.size();}

    private:
        struct Watched {
            size_t target;
            size_t position;
        };
        void consider(ag::Vertex &v);

        const ag::DLLAlignmentStorage &paths;
        std::vector<std::string> targets;
//        Vertices are added and deleted by parallel merges.
        std::mutex mutex;
        std::unordered_map<ag::Vertex *, Watched> watched;
        std::unordered_set<int> reported;
    };

//    Sequences of a FASTA file, as they are written there (graph labels are compressed already).
    std::vector<std::string> ReadWatchTargets(const std::experimental::filesystem::path &fasta);
}
