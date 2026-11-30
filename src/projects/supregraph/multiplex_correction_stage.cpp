#include "multiplex_correction_stage.hpp"
#include "assembly_graph/dll_path_storage.hpp"
#include "assembly_graph/short_vertex_multiplicity.hpp"
#include "dll_coverage_watch.hpp"
#include "path_tracker.hpp"
#include "path_spy.hpp"
#include "coverage_tracker.hpp"
#include <cmath>
#include <limits>

using namespace spg;

std::unordered_map<std::string, std::experimental::filesystem::path>
spg::RunMultiplexingAndCorrection(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                     size_t k, size_t w, const io::Library &graph_gfa, const io::Library &reads_files,
                     const io::Library &extra_reads_files, const io::Library &paths,
                     size_t initial_core_length, size_t max_core_length, size_t core_length_step,
                     double vertex_coverage_threshold, size_t divergence_base, double initial_divergence_rate,
                     double final_divergence_rate, const ag::MultiplicityParams &multiplicity_params,
                     const std::string &watch_sequences, bool debug) {
    size_t unique_threshold = 40000;
    if (k % 2 == 0) {
        logger.info() << "Adjusted k from " << k << " to " << (k + 1) << " to make it odd" << std::endl;
        k += 1;
    }
    auto [spg, dbg_storage, path_storage] = ConstructSupregraphFromRawInput(logger, threads, dir, k, w, graph_gfa,
                                                                             reads_files, extra_reads_files, paths, debug);
    UniqueVertexStorage unique_storage(spg, unique_threshold);
    OldVertexTracker vertex_tracker(spg, debug);
    spg::CoverageTracker spgVertexCoverage(spg, dbg_storage, logger, threads);
    ag::Printer printer(ag::VertexPrintStyles::spgLabeler() +
                         ag::VertexInfo::Labeler(spgVertexCoverage.getVertexLabeler()), ag::EdgePrintStyles::defaultDotInfo());
    printer += path_storage.getPrinter();
    if (debug)
        path_storage.startDrawing(dir / "path_tracking", printer);
    std::experimental::filesystem::path figs = dir / "figs";
    if (debug) {
        recreate_dir(figs);
        ag::Printer dbg_printer(ag::VertexPrintStyles::defaultDotInfo() +
                         ag::VertexInfo::Labeler(spgVertexCoverage.getVertexLabeler()), ag::EdgePrintStyles::defaultDotInfo());
        dbg_printer.printDot(figs / "dbg_initial.dot", spg);
    }
    dbg_storage.trackSuffixes(logger, threads, spg, 0, 10000000);

    ag::VertexCoverageReliableFiller vertexReliableFiller(vertex_coverage_threshold);

    logger.info() << "Multiplexing and correcting" << std::endl;
    AndreyRule rule(dbg_storage.getSuffixes(), unique_storage);
    std::vector<size_t> thresholds;
    for (size_t threshold = initial_core_length; threshold < max_core_length; threshold += core_length_step)
        thresholds.push_back(threshold);
    thresholds.push_back(max_core_length);
    thresholds.push_back(std::numeric_limits<size_t>::max());
    spg::ParallelMultiplexer multiplexer(spg, dbg_storage, rule, thresholds.front());
    if (debug) {
        printer.setEdgeInfo(ag::EdgePrintStyles::spgLabeler() +
                             ag::EdgePrintStyles::simpleColorer("black"));
        printer.setVertexInfo(ag::VertexPrintStyles::spgLabeler() +
                               ag::VertexInfo::Labeler(spgVertexCoverage.getVertexLabeler()) +
                               ag::VertexPrintStyles::defaultDotColorer() + ag::VertexPrintStyles::defaultTooltiper() +
                               ag::VertexInfo::Colorer(unique_storage.getColorer("white", "green")));
        printer.printDot(dir / "initial.dot", spg);
        printer += path_storage.getPrinter();
    }
    if (debug)
        dbg_storage.logReads(threads, dir/"read_log.txt");
//    Debug aid: report when the reference path loses a vertex contained in one of the watched sequences.
    std::unique_ptr<DLLCoverageWatch> watch;
    auto checkWatch = [&](const std::string &checkpoint) {
        if (watch)
            watch->check(logger, checkpoint);
    };
    if (debug && watch_sequences != "none") {
        watch = std::make_unique<DLLCoverageWatch>(spg, path_storage, ReadWatchTargets(watch_sequences));
        logger.info() << "DLL watch: " << watch->watchedCount() << " vertices inside the watched sequences" << std::endl;
        checkWatch("start");
    }
    for (size_t pass = 0; pass < thresholds.size(); pass++) {
        const size_t threshold = thresholds[pass];
        logger.info() << "Multiplexing with core-length threshold "
                       << (threshold == std::numeric_limits<size_t>::max() ? std::string("inf") : itos(threshold)) << std::endl;
        multiplexer.setMaxCoreLength(threshold);
//        The DLL path tracker, attached in debug mode, is not thread-safe.
        multiplexer.fullMultiplex(logger, debug ? 1 : threads);
        checkWatch("pass " + itos(pass) + ", after multiplexing");
        logger.info() << "Filling reliable vertices" << std::endl;
        vertexReliableFiller.loggedRefill(logger, spg);
        const double progress = thresholds.size() == 1 ? 1.0 : double(pass) / double(thresholds.size() - 1);
        const double rate = initial_divergence_rate * std::pow(final_divergence_rate / initial_divergence_rate, progress);
        ag::AlignedSearchParams search_params;
        search_params.divergence = {divergence_base, rate};
        ag::ReliablePathCorrector reliablePathCorrector(search_params);
        if (debug)
            reliablePathCorrector.setReport(dir / ("correction_parts_" + itos(pass, 2) + ".tsv"));
        logger.info() << "Correcting read paths, allowed divergence " << divergence_base << " + " << rate << " * length"
                      << std::endl;
        ag::ErrorCorrectionEngine(reliablePathCorrector).run(logger, threads, spg, dbg_storage);
        checkWatch("pass " + itos(pass) + ", after read correction");
        logger.info() << "Removing uncovered vertices" << std::endl;
        size_t removed_vertices = spg::SimpleRemoveUncovered(logger, threads, spg);
        logger.info() << "Removed " << removed_vertices << " uncovered vertices" << std::endl;
        checkWatch("pass " + itos(pass) + ", after removing uncovered vertices");
//        Read correction and SimpleRemoveUncovered changed the graph: the next pass starts from the whole graph.
        multiplexer.reset();
        printer.printDot(dir / ("supregraph_" + itos(threshold, 5) + ".dot"), spg);
    }
    for (Vertex &v: spg.vertices())
        v.reliability = ag::VertexReliability::unknown;
    spg::MergeAllSPG(logger, debug ? 1 : threads, spg);
    checkWatch("after final merge");
    CleanSupregraph(spg);
    checkWatch("after cleaning");
    watch.reset();
    dbg_storage.stopTrackSuffixes();
    spg.resetEdgeCodes(logger, threads);
    logger.info() << "Estimating multiplicities of long vertices" << std::endl;
    ag::LongVertexMultiplicities multiplicities =
            ag::LongVertexMultiplicities::Estimate(logger, threads, spg, multiplicity_params);
//    Paths are tracked only in debug mode (see ConstructSupregraphFromRawInput).
    ag::LongVertexMultiplicities::ReferenceCounter reference;
    if (debug && !paths.empty()) {
        reference = ag::LongVertexMultiplicities::FromPaths(path_storage);
        multiplicities.compareWithReference(logger, reference);
    }
    multiplicities.printReport(dir / "multiplicities.tsv", reference);
    multiplicities.printDeadEnds(dir / "dead_ends.tsv", reference);
    logger.info() << "Estimating multiplicities of short vertices" << std::endl;
    ag::ShortVertexMultiplicities short_multiplicities =
            ag::ShortVertexMultiplicities::Estimate(logger, threads, spg, multiplicities, multiplicity_params);
    short_multiplicities.printReport(dir / "short_vertices.tsv", reference);
    if (reference)
        short_multiplicities.compareWithReference(logger, reference);
    printer += multiplicities.vertexInfo();
    logger.info() << "Printing final graph" << std::endl;
    printer.printDot(dir / "supregraph_final.dot", spg);
    dbg_storage.getReads().Save(dir/"reads.aln");
    auto alignments = PrintStorageAlignments(logger, threads, dbg_storage.getReads(), vertex_tracker, dir / "alignments");
    ag::Printer(ag::VertexPrintStyles::defaultLabeler()).printDirectGFA(dir / "supregraph_final.gfa", spg);
    printer.DrawSplit(ag::Component(spg), dir/"split", 10000);
//    path_storage detaches itself automatically before spg is destroyed (see SupregraphFromRawInput's
//    doc comment on struct member ordering).
    return {{"supregraph_final", dir / "supregraph_final.gfa"}, {"read_alignments", alignments.first}};
}

spg::MultiplexAndCorrectionPhase::MultiplexAndCorrectionPhase() : Stage(AlgorithmParameters(
        {"k-mer-size=501", "window=2000", "initial-core-length=600", "max-core-length=5000", "core-length-step=300",
         "vertex-coverage-threshold=4", "divergence-base=30", "initial-divergence-rate=0.001",
         "final-divergence-rate=0.05", "multiplicity-min-long=40000", "multiplicity-max-long=2000",
         "unit-coverage=0", "multiplicity-short-observation-length=1000", "multiplicity-short-plateau=1.1",
         "multiplicity-short-tail=0.3", "watch-sequences=none"},
        {}, ""), {"graph", "reads", "extra_reads", "paths"}, {"supregraph_final", "read_alignments"}) {
}

std::unordered_map<std::string, std::experimental::filesystem::path>
spg::MultiplexAndCorrectionPhase::innerRun(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                               bool debug, const AlgorithmParameterValues &parameterValues,
                               const std::unordered_map<std::string, io::Library> &input) {
    size_t k = std::stoull(parameterValues.getValue("k-mer-size"));
    size_t w = std::stoull(parameterValues.getValue("window"));
    size_t initial_core_length = std::stoull(parameterValues.getValue("initial-core-length"));
    size_t max_core_length = std::stoull(parameterValues.getValue("max-core-length"));
    size_t core_length_step = std::stoull(parameterValues.getValue("core-length-step"));
    double vertex_coverage_threshold = std::stod(parameterValues.getValue("vertex-coverage-threshold"));
    size_t divergence_base = std::stoull(parameterValues.getValue("divergence-base"));
    double initial_divergence_rate = std::stod(parameterValues.getValue("initial-divergence-rate"));
    double final_divergence_rate = std::stod(parameterValues.getValue("final-divergence-rate"));
    ag::MultiplicityParams multiplicity_params;
    multiplicity_params.min_long = std::stoull(parameterValues.getValue("multiplicity-min-long"));
    multiplicity_params.max_long_per_problem = std::stoull(parameterValues.getValue("multiplicity-max-long"));
    multiplicity_params.unit_coverage = std::stod(parameterValues.getValue("unit-coverage"));
    multiplicity_params.short_observation_length =
            std::stod(parameterValues.getValue("multiplicity-short-observation-length"));
    multiplicity_params.short_plateau = std::stod(parameterValues.getValue("multiplicity-short-plateau"));
    multiplicity_params.short_tail = std::stod(parameterValues.getValue("multiplicity-short-tail"));
    return RunMultiplexingAndCorrection(logger, threads, dir, k, w, input.at("graph"), input.at("reads"),
        input.at("extra_reads"), input.at("paths"), initial_core_length, max_core_length, core_length_step,
        vertex_coverage_threshold, divergence_base, initial_divergence_rate, final_divergence_rate,
        multiplicity_params, parameterValues.getValue("watch-sequences"), debug);
}
