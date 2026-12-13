#pragma once

#include "graph_polishing.hpp"
#include "uncompressed_output.hpp"
#include "homopolish.hpp"
#include "perfect_alignment.hpp"
#include <common/pipeline_tools.hpp>
#include <unordered_map>


//    Exactly one of corrected_reads and read_paths is used. With a non-empty read_paths (spg::PrintReadPaths) contig
//    paths are polished with reads assigned by their graph paths (DecompressingManager::PolishContigPaths, repeat
//    junctions shorter than max_absorbed are absorbed into neighbouring contigs); otherwise every vertex is polished
//    on its own with corrected_reads realigned to it.
std::unordered_map<std::string, std::experimental::filesystem::path> RunPolishing(
        logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
        const std::experimental::filesystem::path &gfa_file,
        const io::Library &corrected_reads, const std::experimental::filesystem::path &read_paths,
        const io::Library &reads, size_t min_alignment, size_t max_absorbed, bool debug);

//    With realign, compressed reads (input "corrected_reads") are realigned to the graph. Otherwise the read paths in
//    the graph (input "read_paths") are used.
class PolishingPhase : public Stage {
private:
    bool realign;
public:
    explicit PolishingPhase(bool realign = true) : Stage(AlgorithmParameters(
            {"min-alignment=500", "max-absorbed-repeat=200000"},
            {}, ""), {"graph", realign ? "corrected_reads" : "read_paths", "reads"}, {"assembly", "graph"}),
            realign(realign) {
    }
protected:
    std::unordered_map<std::string, std::experimental::filesystem::path> innerRun(logging::Logger &logger, size_t threads,
                                                                                  const std::experimental::filesystem::path &dir, bool debug,
                                                                                  const AlgorithmParameterValues &parameterValues, const std::unordered_map<std::string, io::Library> &input) override;
};
