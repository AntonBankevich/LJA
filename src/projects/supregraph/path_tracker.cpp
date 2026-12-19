#include "path_tracker.hpp"
#include "sequences/read_loader.hpp"

using namespace spg;

void spg::PrepareDLLPathTracker(logging::Logger &logger, size_t threads, dbg::SparseDBG &spg, size_t w,
            const io::Library &paths, const io::Library &reference, ag::DLLAlignmentStorage &path_tracker) {
    if (paths.empty() && reference.empty())
        return;
    dbg::KmerIndex index(spg);
    index.fillAnchors(logger, threads, spg, w);
    for (auto [library, drawn] : {std::make_pair(&paths, true), std::make_pair(&reference, false)}) {
        std::vector<Contig> contigs = io::ReadLoader(logger, threads).readAll(*library);
        std::vector<std::vector<ag::AlignmentChain<Contig, ag::Edge>>> als(contigs.size());
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (size_t i = 0; i < contigs.size(); i++)
            als[i] = index.carefulAlign(contigs[i]);
        for (size_t i = 0; i < contigs.size(); i++)
            path_tracker.addContig(contigs[i], als[i], drawn);
    }
}

void spg::DrawPathsAtCheckpoint(const ag::Printer &printer, ag::AssemblyGraph &graph, ag::DLLAlignmentStorage &paths,
                                const std::experimental::filesystem::path &dir, size_t index,
                                const std::string &checkpoint, size_t radius, size_t max_extra) {
    for (const std::string &name : paths.forwardContigNames(true)) {
        std::vector<ag::VertexId> vertices = paths.pathVertices(name);
        if (vertices.empty())
            continue;
        std::unordered_set<ag::ConstVertexId> on_path;
        for (ag::VertexId v : vertices) {
            on_path.insert(v);
            on_path.insert(v->rc().getId());
        }
        std::function<std::string(const ag::Vertex &)> colorer = [on_path](const ag::Vertex &v) -> std::string {
            return on_path.count(v.getId()) ? "orange" : "";
        };
        ensure_dir_existance(dir / name);
        (printer + ag::VertexInfo::Colorer(colorer)).printDot(dir / name / (itos(index, 2) + "_" + checkpoint + ".dot"),
                ag::Component::neighbourhood(graph, vertices, radius, on_path.size() + max_extra));
    }
}
