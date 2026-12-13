#include "supregraph_state.hpp"
#include "assembly_graph/ag_algorithms.hpp"
#include "assembly_graph/visualization.hpp"
#include "common/dir_utils.hpp"
#include "common/id_index.hpp"
#include <fstream>

void spg::SaveSupregraphState(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                              Supregraph &spg, dbg::DBGAlignedReadStorage &storage, ag::DLLAlignmentStorage &paths,
                              UniqueVertexStorage &unique_storage, const CoverageTracker &coverage,
                              const OldVertexTracker &vertex_tracker) {
    VERIFY_MSG(!storage.inReadCorrection(), "The state can not be saved while read corrections are pending");
    for (const Vertex &v : spg.vertices())
        VERIFY_MSG(!v.marked(), "The state can not be saved while vertices are marked for deletion");
    logger.info() << "Saving supregraph state to " << dir << std::endl;
    spg.resetEdgeCodes(logger, threads);
    ensure_dir_existance(dir);
    ag::Printer(ag::VertexPrintStyles::defaultLabeler()).printDirectGFA(dir / state_files::graph, spg);
    spg.getSampleSegments().save(dir / state_files::sample_segments);
    spg.getInfluence().save(dir / state_files::influence);
    storage.getReads().Save(dir / state_files::reads);
    unique_storage.save(dir / state_files::unique_vertices);
    coverage.save(dir / state_files::coverage_tracker);
    paths.save(dir / state_files::paths);
    std::vector<VertexId> single_vertex_starts;
    for (const ag::AlignedRead &read : storage.getReads()) {
        const ag::GraphPath &path = read.getPath();
        if (path.valid() && path.empty())
            single_vertex_starts.emplace_back(path.getStartId());
    }
    vertex_tracker.save(dir / state_files::old_vertices, single_vertex_starts);
    logger.info() << "Finished saving supregraph state" << std::endl;
}

spg::SupregraphFromRawInput
spg::LoadSupregraphState(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                         size_t k) {
    logger.info() << "Loading supregraph state from " << dir << std::endl;
    Supregraph spg(ag::LoadSupregraphFromGFA(logger, threads, dir / state_files::graph, k));
    spg.getSampleSegments().load(dir / state_files::sample_segments);
    spg.getInfluence().load(dir / state_files::influence);
//    Read paths spell their edges by the codes they were saved with, which were reset.
    spg.resetEdgeCodes(logger, threads);
    logger.info() << "Loading reads" << std::endl;
    std::vector<ag::AlignedRead> reads;
    {
        IdIndex<Vertex> index(spg.vertices().begin(), spg.vertices().end());
        std::ifstream is(dir / state_files::reads);
        VERIFY_MSG(is.good(), "Can not open read file " + (dir / state_files::reads).string());
        reads = ag::AlignedReadStorage::LoadReadAlignments(is, index);
    }
    dbg::DBGAlignedReadStorage storage(logger, threads, spg, std::move(reads));
    ag::DLLAlignmentStorage paths(spg);
    paths.load(dir / state_files::paths);
    if (paths.forwardContigNames().empty())
        paths.detach();
    logger.info() << "Finished loading supregraph state: " << spg.size() << " vertices, " << storage.size()
                  << " reads" << std::endl;
    return {std::move(spg), std::move(storage), std::move(paths)};
}
