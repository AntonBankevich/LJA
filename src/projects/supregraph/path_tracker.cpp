#include "path_tracker.hpp"
#include "sequences/read_loader.hpp"

using namespace spg;

void spg::PrepareDLLPathTracker(logging::Logger &logger, size_t threads, dbg::SparseDBG &spg, size_t w,
            const io::Library &paths, ag::DLLAlignmentStorage &path_tracker) {
    std::vector<Contig> contigs = io::ReadLoader(logger, threads).readAll(paths);
    dbg::KmerIndex index(spg);
    index.fillAnchors(logger, threads, spg, w);
    for (Contig &contig : contigs) {
        std::vector<ag::AlignmentChain<Contig, ag::Edge>> al = index.carefulAlign(contig);
        path_tracker.addContig(contig, al);
    }
}

void spg::DrawPathsAtCheckpoint(const ag::Printer &printer, ag::AssemblyGraph &graph, ag::DLLAlignmentStorage &paths,
                                const std::experimental::filesystem::path &dir, size_t index,
                                const std::string &checkpoint, size_t radius, size_t max_extra) {
    for (const std::string &name : paths.forwardContigNames()) {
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
