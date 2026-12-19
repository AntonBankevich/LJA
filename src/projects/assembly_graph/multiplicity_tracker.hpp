#pragma once

#include "graph_listeners.hpp"
#include "common/logging.hpp"
#include <atomic>
#include <experimental/filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace ag {
    class LongVertexMultiplicities;
    class ShortVertexMultiplicities;

//    One vertex as it entered a conflicting merge.
    struct MultiplicityPart {
        long long id = 0;
        size_t length = 0;
        size_t multiplicity = 0;
        double expected = -1;
    };

//    The last multiplicity estimate of a vertex (VertexData::multiplicity), immutable and shared by both strands.
//    expected is coverage / unit coverage (-1 without coverage). Long vertices have the costs of one copy more / less
//    (MultiplicityEstimate), short ones of one copy more / no copy (ShortVertexEstimate). inherited: the vertex was made
//    from estimated vertices by a merge or a cut after the estimate. conflict: the merged vertices had different
//    multiplicities, which is an error of the graph or of the estimate; then multiplicity, expected and the costs are
//    those of the longest part.
    struct MultiplicityRecord {
        size_t multiplicity = 0;
        double expected = -1;
        double increase_cost = 0;
        double decrease_cost = 0;
        bool is_long = false;
        bool inherited = false;
        std::shared_ptr<const std::string> tag;
        std::vector<MultiplicityPart> conflict;
        bool conflicted() const {return !conflict.empty();}
    };

//    Carries the multiplicity estimates of vertices (MultiplicityRecord) through the graph operations that follow the
//    estimate: a merged vertex inherits the records of the vertices it absorbed (a conflict if their multiplicities
//    differ), a cut vertex keeps its record, and vertices made by multiplexing get none. A member of every
//    AssemblyGraph, after InfluenceTracker. Records are not saved with the graph.
    class MultiplicityTracker : public ResolutionListener {
//        Behind a pointer so that the tracker, like the graph, stays movable.
        struct ConflictLog {
            std::atomic<size_t> count{0};
            std::unique_ptr<std::ofstream> file;
            std::mutex mutex;
        };
        std::shared_ptr<const std::string> tag;
        std::unique_ptr<ConflictLog> conflicts = std::make_unique<ConflictLog>();
        void logConflict(const Vertex &v, const MultiplicityRecord &record);
    public:
        explicit MultiplicityTracker(ResolutionFire &graph) : ResolutionListener(graph, "MultiplicityTracker") {}

//        Replaces every record by the given estimates (shorts may be null); vertices without an estimate lose theirs.
//        Logs how many conflicting merges happened since the previous estimate.
        void record(logging::Logger &logger, const LongVertexMultiplicities &longs,
                    const ShortVertexMultiplicities *shorts, const std::string &estimate_tag);
//        Every conflicting merge from now on appends a line to file: tag, merged vertex id and length, then
//        id:length:multiplicity:expected per part.
        void startConflictLog(const std::experimental::filesystem::path &file);
        size_t conflictCount() const {return conflicts->count;}

        void fireEdgeToSupreVertex(Vertex &v, Edge &e) override;
//        The dominant vertex gets the combination of the records of the removed vertices and of itself (if it was on the
//        old path): their multiplicity if they agree, with the length-weighted expected multiplicity and the costs of
//        the longest; a conflict listing every part otherwise. Vertices without a record do not take part.
        void fireReplacePath(const PathReplacement &replacement) override;
        void fireResolveVertex(Vertex &core, const VertexResolutionResult &resolution) override;
        void fireCutVertex(const VertexCut &cut) override;
//        A vertex and its rc both have a record or both have none, with the same multiplicity.
        bool checkConsistency(std::ostream &os) override;
    };

//    The record of v, or null.
    const MultiplicityRecord *GetMultiplicity(const Vertex &v);
//    "m=2 exp 1.60 (+3.1/-27.8) [final]" ("*" after m when inherited, "/0:" for the no-copy cost of short vertices),
//    or "m CONFLICT 1|2 (exp 1.02|1.61) [final]"; empty without a record.
    std::string MultiplicityLabel(const Vertex &v);
}
