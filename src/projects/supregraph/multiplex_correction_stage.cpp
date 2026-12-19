#include "multiplex_correction_stage.hpp"
#include "assembly_graph/dll_path_storage.hpp"
#include "assembly_graph/fingerprint.hpp"
#include "assembly_graph/operation_log.hpp"
#include "assembly_graph/short_vertex_multiplicity.hpp"
#include "error_correction/covered_subpath_correction.hpp"
#include "error_correction/unreliable_read_cleaning.hpp"
#include "dll_coverage_watch.hpp"
#include "path_tracker.hpp"
#include "path_spy.hpp"
#include "coverage_tracker.hpp"
#include "loop_resolution.hpp"
#include "supregraph_state.hpp"
#include <algorithm>
#include <unordered_set>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>

using namespace spg;

namespace {
//    The median length of the valid reads' paths (their sequence in the graph), 0 without reads.
    size_t MedianReadPathLength(const ag::AlignedReadStorage &reads) {
        std::vector<size_t> lengths;
        for (const ag::AlignedRead &read : reads)
            if (read.valid())
                lengths.push_back(read.getPath().len());
        if (lengths.empty())
            return 0;
        std::nth_element(lengths.begin(), lengths.begin() + lengths.size() / 2, lengths.end());
        return lengths[lengths.size() / 2];
    }

//    Places L<i> for dot_viewer: the vertices of each processed loop's neighbourhood that still exist in spg.
    void AddLoopPlaces(Supregraph &spg, const std::vector<LoopOutcome> &outcomes, ag::DotPlaces &places) {
        for (size_t i = 0; i < outcomes.size(); i++) {
            const LoopOutcome &loop = outcomes[i];
            std::vector<ag::ConstVertexId> vertices;
            for (Vertex::id_type id : loop.after) {
                ag::VertexId v = FindVertexById(spg, id);
                if (v.valid())
                    vertices.emplace_back(v);
            }
            if (vertices.empty())
                continue;
            const std::string id = "L" + std::to_string(i);
            if (loop.kind == "component")
                places.add(id, id + ": component loop at " + std::to_string(loop.core) + " (" +
                               std::to_string(loop.component_vertices) + " vertices, " +
                               std::to_string(loop.body_size) + " bp, entered at " + std::to_string(loop.body) +
                               "), " + loop.outcome, vertices);
            else
                places.add(id, id + ": loop at " + std::to_string(loop.core) + " (body " + std::to_string(loop.body) +
                               "), estimated " + std::to_string(loop.estimate) + " copies, " + loop.outcome +
                               (loop.outcome == "unrolled" ? " into " + std::to_string(loop.made) : ""), vertices);
        }
    }

//    One line per loop candidate of ResolveLoops and ResolveComponentLoops, with the reference traversals of its core
//    and body (before) if known. For a component loop body_size is the length of the component.
    void PrintLoopReport(const std::experimental::filesystem::path &path, const std::vector<LoopOutcome> &outcomes,
                         const std::unordered_map<Vertex::id_type, std::pair<size_t, size_t>> &reference) {
        std::ofstream os(path);
        os << "loop\tkind\tcore\tbody\tcomponent_vertices\tcore_size\tbody_size\tcore_cov\tbody_cov\tin_cov\tout_cov\t"
              "estimate\tcopies\tmade\toutcome\tref_core\tref_body\n";
        for (size_t i = 0; i < outcomes.size(); i++) {
            const LoopOutcome &l = outcomes[i];
            auto ref = reference.find(l.core);
            os << "L" << i << "\t" << l.kind << "\t" << l.core << "\t" << l.body << "\t" << l.component_vertices << "\t"
               << l.core_size << "\t" << l.body_size << "\t"
               << l.core_cov << "\t" << l.body_cov << "\t" << l.in_cov << "\t" << l.out_cov << "\t" << l.estimate
               << "\t" << l.copies << "\t" << l.made << "\t" << l.outcome << "\t"
               << (ref == reference.end() ? "-" : std::to_string(ref->second.first)) << "\t"
               << (ref == reference.end() ? "-" : std::to_string(ref->second.second)) << "\n";
        }
    }

//    Marks unique the short vertices ShortVertexMultiplicities::uniqueVertices trusts to have one copy. Long vertices are
//    not touched: UniqueVertexStorage already marks them by length.
    size_t MarkUniqueFromMultiplicities(const ag::ShortVertexMultiplicities &shorts, double delta,
                                        UniqueVertexStorage &unique_storage) {
        size_t marked = 0;
        for (const Vertex *v : shorts.uniqueVertices(delta)) {
            if (!v->isCanonical() || unique_storage.isUnique(*v))
                continue;
            unique_storage.add(*v);
            marked++;
        }
        return marked;
    }

    size_t OddK(logging::Logger &logger, size_t k) {
        if (k % 2 == 0) {
            logger.info() << "Adjusted k from " << k << " to " << (k + 1) << " to make it odd" << std::endl;
            k += 1;
        }
        return k;
    }

//    Merging stretches to correct (ReliablePathCorrector::setMergeDistance) never absorbs a reliable part of a read longer
//    than a tenth of the median read.
    size_t MaxMergeDistance(logging::Logger &logger, size_t median_read_path) {
        const size_t max_merge_distance = median_read_path / 10;
        logger.info() << "Reliable stretches of reads shorter than " << max_merge_distance
                      << " (a tenth of the median read path) may be merged into the stretches to correct" << std::endl;
        return max_merge_distance;
    }

//    The supregraph with everything both correction stages keep attached to it, built from the raw input or from the
//    state the first stage saved, and the debug output both stages share: the printer, path pictures at checkpoints
//    (numbered per stage) and the watched sequences. Members destruct in reverse order, listeners before the graph.
    class CorrectionContext {
    public:
        SupregraphFromRawInput built;
        Supregraph &spg;
        dbg::DBGAlignedReadStorage &dbg_storage;
        ag::DLLAlignmentStorage &path_storage;
//        Paths are tracked only in debug mode (see ConstructSupregraphFromRawInput); a loaded state brings its own.
        const bool tracks_paths;
        std::unique_ptr<UniqueVertexStorage> unique_storage;
        std::unique_ptr<OldVertexTracker> vertex_tracker;
        std::unique_ptr<spg::CoverageTracker> coverage;
        ag::Printer printer;
        std::unique_ptr<AndreyRule> rule;
        std::unique_ptr<spg::ParallelMultiplexer> multiplexer;
        std::unique_ptr<DLLCoverageWatch> watch;
//        Created last, so it is the graph's last listener and sees the labels the others attach.
        std::unique_ptr<ag::OperationLog> op_log;
    private:
        logging::Logger &logger;
        size_t threads;
        std::experimental::filesystem::path dir;
        bool fingerprints;
        bool debug;
        size_t checkpoint_count = 0;
    public:
//        state: the directory of a saved state built was loaded from, nullptr if it was built from the raw input.
        CorrectionContext(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                          const std::function<SupregraphFromRawInput()> &make,
                          const std::experimental::filesystem::path *state, double vertex_coverage_threshold,
                          size_t initial_core_length, const std::string &watch_sequences,
                          bool fingerprints, bool operation_log, bool debug) :
                built(make()), spg(built.spg), dbg_storage(built.dbg_storage), path_storage(built.path_storage),
                tracks_paths(debug && !built.path_storage.forwardContigNames().empty()),
                logger(logger), threads(threads), dir(dir), fingerprints(fingerprints), debug(debug) {
            const size_t unique_threshold = 40000;
            if (state != nullptr && debug)
                path_storage.startLogging(logger.trace());
            unique_storage = state != nullptr ?
                    std::make_unique<UniqueVertexStorage>(spg, *state / state_files::unique_vertices, unique_threshold) :
                    std::make_unique<UniqueVertexStorage>(spg, unique_threshold);
            vertex_tracker = std::make_unique<OldVertexTracker>(spg, debug);
            if (state != nullptr)
                vertex_tracker->load(*state / state_files::old_vertices);
            coverage = state != nullptr ?
                    std::make_unique<spg::CoverageTracker>(spg, dbg_storage, *state / state_files::coverage_tracker) :
                    std::make_unique<spg::CoverageTracker>(spg, dbg_storage, logger, threads);
            printer = ag::Printer(ag::VertexPrintStyles::spgLabeler() +
                                  ag::VertexInfo::Labeler(coverage->getVertexLabeler()) +
                                  ag::LongVertexMultiplicities::RecordInfo(),
                                  ag::EdgePrintStyles::defaultDotInfo());
            printer += path_storage.getPrinter();
            if (debug) {
                spg.getMultiplicities().startConflictLog(dir / "multiplicity_conflicts.tsv");
                recreate_dir(dir / "figs");
                ag::Printer dbg_printer(ag::VertexPrintStyles::defaultDotInfo() +
                                        ag::VertexInfo::Labeler(coverage->getVertexLabeler()),
                                        ag::EdgePrintStyles::defaultDotInfo());
                dbg_printer.printDot(dir / "figs" / "dbg_initial.dot", spg);
            }
            dbg_storage.trackSuffixes(logger, threads, spg, 0, 10000000);
//            Edges into bad vertices (as the reliable filler judges them) may be left unpaired.
            rule = std::make_unique<AndreyRule>(dbg_storage.getSuffixes(), *unique_storage, vertex_coverage_threshold);
            multiplexer = std::make_unique<spg::ParallelMultiplexer>(spg, dbg_storage, *rule, initial_core_length);
            if (debug) {
                printer.setEdgeInfo(ag::EdgePrintStyles::spgLabeler() + ag::EdgePrintStyles::simpleColorer("black"));
                printer.setVertexInfo(ag::VertexPrintStyles::spgLabeler() +
                                      ag::VertexInfo::Labeler(coverage->getVertexLabeler()) +
                                      ag::LongVertexMultiplicities::RecordInfo() +
                                      ag::VertexPrintStyles::defaultDotColorer() +
                                      ag::VertexPrintStyles::defaultTooltiper() +
                                      ag::VertexInfo::Colorer(unique_storage->getColorer("white", "green")));
                printer.printDot(dir / "initial.dot", spg);
                printer += path_storage.getPrinter();
                dbg_storage.logReads(threads, dir / "read_log.txt");
            }
            if (tracks_paths)
                ensure_dir_existance(dir / "path_pictures");
//            Debug aid: report when the reference path loses a vertex contained in one of the watched sequences.
            if (debug && watch_sequences != "none") {
                watch = std::make_unique<DLLCoverageWatch>(spg, path_storage, ReadWatchTargets(watch_sequences));
                logger.info() << "DLL watch: " << watch->watchedCount() << " vertices inside the watched sequences"
                              << std::endl;
                checkWatch("start");
            }
            if (operation_log)
                op_log = std::make_unique<ag::OperationLog>(spg, dir / "operation_log", printer);
        }

        size_t multiplexingThreads() const {return threads;}

//        Starts a new part of the operation log (a dump of the graph now), if there is one.
        void logPoint(const std::string &name) {
            if (op_log)
                op_log->startPart(name);
        }

        void fingerprint(const std::string &where) {
            if (fingerprints)
                ag::LogFingerprint(logger, threads, where, spg, &dbg_storage);
        }

        void checkWatch(const std::string &moment) {
            if (watch)
                watch->check(logger, moment);
        }

//        The fingerprint of the graph and the reads, for comparing runs (see ag::StateFingerprint).
//        Debug with --paths: the tracked paths are checked (DLLAlignmentStorage::checkConsistency, a warning on
//        failure, details on stderr) and the drawn ones pictured along the graph, in dir/path_pictures/<path>/.
        void checkpoint(const std::string &name) {
            fingerprint(name);
            logPoint(name);
            if (tracks_paths) {
                if (!path_storage.checkConsistency(std::cerr))
                    logger.info() << "WARNING: tracked paths are inconsistent at checkpoint " << name
                                  << " (see stderr)" << std::endl;
                DrawPathsAtCheckpoint(printer, spg, path_storage, dir / "path_pictures", checkpoint_count, name);
            }
            checkpoint_count++;
        }

        void fullMultiplex(size_t max_core_length) {
            multiplexer->reset();
            multiplexer->setMaxCoreLength(max_core_length);
            multiplexer->fullMultiplex(logger, multiplexingThreads());
        }
    };
}

std::unordered_map<std::string, std::experimental::filesystem::path>
spg::RunIterativeCorrection(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                            size_t k, size_t w, const io::Library &graph_gfa, const io::Library &reads_files,
                            const io::Library &extra_reads_files, const io::Library &paths,
                            const io::Library &reference,
                            size_t initial_core_length, size_t max_core_length, size_t core_length_step,
                            double vertex_coverage_threshold, size_t divergence_base, double initial_divergence_rate,
                            double final_divergence_rate, const std::string &watch_sequences,
                            bool fingerprints, bool operation_log, bool debug) {
    k = OddK(logger, k);
    std::vector<size_t> thresholds;
    for (size_t threshold = initial_core_length; threshold < max_core_length; threshold += core_length_step)
        thresholds.push_back(threshold);
    thresholds.push_back(max_core_length);
    thresholds.push_back(std::numeric_limits<size_t>::max());
    CorrectionContext ctx(logger, threads, dir, [&]() {
        return ConstructSupregraphFromRawInput(logger, threads, dir, k, w, graph_gfa, reads_files, extra_reads_files,
                                               paths, reference, debug);
    }, nullptr, vertex_coverage_threshold, thresholds.front(), watch_sequences, fingerprints, operation_log, debug);
    Supregraph &spg = ctx.spg;
    const size_t median_read_path = MedianReadPathLength(ctx.dbg_storage.getReads());
    logger.info() << "Median read path length " << median_read_path << std::endl;
    const size_t max_merge_distance = MaxMergeDistance(logger, median_read_path);
    ag::VertexCoverageReliableFiller vertexReliableFiller(vertex_coverage_threshold);

    logger.info() << "Multiplexing and correcting" << std::endl;
    ctx.checkpoint("initial");
//    Edge codes grow with merges; they are reset whenever the graph has shrunk at least four times since the last reset.
    size_t size_at_code_reset = spg.size();
    for (size_t pass = 0; pass < thresholds.size(); pass++) {
        const size_t threshold = thresholds[pass];
        const std::string threshold_name =
                threshold == std::numeric_limits<size_t>::max() ? std::string("inf") : itos(threshold);
        logger.info() << "Multiplexing with core-length threshold " << threshold_name << std::endl;
        vertexReliableFiller.refill(spg);
        ctx.fullMultiplex(threshold);
        ctx.checkWatch("pass " + itos(pass) + ", after multiplexing");
        ctx.logPoint("pass_" + threshold_name + "_multiplexed");
        logger.info() << "Filling reliable vertices" << std::endl;
        vertexReliableFiller.loggedRefill(logger, spg);
        const double progress = thresholds.size() == 1 ? 1.0 : double(pass) / double(thresholds.size() - 1);
        const double rate = initial_divergence_rate * std::pow(final_divergence_rate / initial_divergence_rate, progress);
        ag::AlignedSearchParams search_params;
        search_params.divergence = {divergence_base, rate};
        ag::ReliablePathCorrector reliablePathCorrector(search_params);
        reliablePathCorrector.setMergeDistance(std::min(threshold, max_merge_distance));
//        Dissimilar tips are trimmed from the correction just before the multiplexing without core-length threshold on
//        (and in FinalCorrection): earlier, at low divergence, the rule would trim too much.
        const bool trim_dissimilar_tips = pass + 2 >= thresholds.size();
        reliablePathCorrector.setTrimDissimilarTips(trim_dissimilar_tips);
        reliablePathCorrector.setDissimilarityLimit({divergence_base, final_divergence_rate});
        if (debug)
            reliablePathCorrector.setReport(dir / ("correction_parts_" + itos(pass, 2) + ".tsv"));
        logger.info() << "Correcting read paths, allowed divergence " << divergence_base << " + " << rate << " * length"
                      << std::endl;
        ag::ErrorCorrectionEngine(reliablePathCorrector).run(logger, threads, spg, ctx.dbg_storage);
        ctx.checkWatch("pass " + itos(pass) + ", after read correction");
        ctx.logPoint("pass_" + threshold_name + "_corrected");
        spg::SimpleRemoveUncovered(logger, threads, spg);
        ctx.checkWatch("pass " + itos(pass) + ", after removing uncovered vertices");
        if (spg.size() * 4 <= size_at_code_reset) {
            spg.resetEdgeCodes(logger, threads);
            size_at_code_reset = spg.size();
        }
        ctx.printer.printDot(dir / ("supregraph_" + itos(threshold, 5) + ".dot"), spg);
        ctx.checkpoint("pass_" + threshold_name);
    }
    const std::experimental::filesystem::path state = dir / "state";
    SaveSupregraphState(logger, threads, state, spg, ctx.dbg_storage, ctx.path_storage, *ctx.unique_storage,
                        *ctx.coverage, *ctx.vertex_tracker);
    const std::experimental::filesystem::path median_file = dir / "median_read_path.txt";
    std::ofstream(median_file) << median_read_path << "\n";
//    Stage outputs must be regular files: the state is passed on as its graph file.
    return {{"state", state / state_files::graph}, {"median_read_path", median_file}};
}

std::unordered_map<std::string, std::experimental::filesystem::path>
spg::RunFinalCorrection(logging::Logger &logger, size_t threads, const std::experimental::filesystem::path &dir,
                        size_t k, const std::experimental::filesystem::path &state,
                        const std::experimental::filesystem::path &median_file, double vertex_coverage_threshold,
                        size_t divergence_base, double final_divergence_rate,
                        ag::MultiplicityParams multiplicity_params, double unique_delta,
                        const std::string &watch_sequences, bool loop_consistency_check,
                        bool fingerprints, bool operation_log, bool debug) {
    k = OddK(logger, k);
    size_t median_read_path = 0;
    {
        std::ifstream is(median_file);
        is >> median_read_path;
        VERIFY_MSG(!is.fail(), "Can not read the median read path length from " + median_file.string());
    }
    logger.info() << "Median read path length " << median_read_path << " (from the iterative correction)" << std::endl;
    CorrectionContext ctx(logger, threads, dir, [&]() {return LoadSupregraphState(logger, threads, state, k);},
                          &state, vertex_coverage_threshold, std::numeric_limits<size_t>::max(), watch_sequences,
                          fingerprints, operation_log, debug);
    Supregraph &spg = ctx.spg;
    dbg::DBGAlignedReadStorage &dbg_storage = ctx.dbg_storage;
    ag::DLLAlignmentStorage &path_storage = ctx.path_storage;
    ag::Printer &printer = ctx.printer;
    const size_t max_merge_distance = MaxMergeDistance(logger, median_read_path);
    if (multiplicity_params.short_observation_length == 0)
        multiplicity_params.short_observation_length = double(std::max<size_t>(median_read_path, 1));
    logger.info() << "Short vertex coverage: one observation per " << multiplicity_params.short_observation_length
                  << " bp of measurement span" << std::endl;
    if (multiplicity_params.sample_length == 0)
        multiplicity_params.sample_length = double(std::max<size_t>(median_read_path, 1));
    logger.info() << "Long vertex coverage: effective sample length " << multiplicity_params.sample_length << std::endl;
    ag::VertexCoverageReliableFiller vertexReliableFiller(vertex_coverage_threshold);
    ctx.checkpoint("initial");

//    A correction pass with reliability taken from the min-cost-flow multiplicities of the current graph where they are
//    trusted (see MultiplicityReliableFiller) and the settings of the last iterative pass. Unlike the coverage passes,
//    it cuts the parts it can not correct (no alternative) out of the reads, and it removes reads left entirely inside
//    unreliable vertices. mark_unique also marks unique the short vertices the multiplicities trust to have one copy.
//    Debug output is named by tag: supregraph_mcmf_reliability<tag>.dot, correction_parts_mcmf<tag>.tsv and, with
//    --paths, multiplicities_mcmf<tag>.tsv and short_vertices_mcmf<tag>.tsv with the reference counts.
    auto correctByMultiplicities = [&](const std::string &tag, bool mark_unique) {
        spg::MergeAllSPG(logger, ctx.multiplexingThreads(), spg);
        ctx.fingerprint("merged before multiplicities" + tag);
        ctx.logPoint("merged" + tag);
        logger.info() << "Estimating multiplicities for reliability" << std::endl;
        ag::LongVertexMultiplicities mcmf_longs =
                ag::LongVertexMultiplicities::Estimate(logger, threads, spg, multiplicity_params);
        ag::ShortVertexMultiplicities mcmf_shorts =
                ag::ShortVertexMultiplicities::Estimate(logger, threads, spg, mcmf_longs, multiplicity_params);
        spg.getMultiplicities().record(logger, mcmf_longs, &mcmf_shorts, "mcmf" + tag);
        ag::MultiplicityReliableFiller(vertexReliableFiller, mcmf_longs, mcmf_shorts, unique_delta)
                .loggedRefill(logger, spg);
        if (mark_unique) {
            const size_t marked_unique = MarkUniqueFromMultiplicities(mcmf_shorts, unique_delta, *ctx.unique_storage);
            logger.info() << "Marked " << marked_unique << " short vertices unique: one copy, with a second copy and "
                          << "no copy both costing at least " << unique_delta
                          << " or on no cycle between unique vertices" << std::endl;
        }
        ctx.logPoint("estimated" + tag);
        if (debug) {
            ag::LongVertexMultiplicities::ReferenceCounter mcmf_reference;
            if (ctx.tracks_paths) {
                mcmf_reference = ag::LongVertexMultiplicities::FromPaths(path_storage);
                mcmf_longs.compareWithReference(logger, mcmf_reference);
                mcmf_shorts.compareWithReference(logger, mcmf_reference);
                mcmf_longs.printReport(dir / ("multiplicities_mcmf" + tag + ".tsv"), mcmf_reference);
                mcmf_shorts.printReport(dir / ("short_vertices_mcmf" + tag + ".tsv"), mcmf_reference);
            }
//            The reliability marks the correction pass below works with (fill: green reliable, pink unreliable,
//            grey unknown) and the short multiplicities they come from ("trusted" when the mark is taken from them).
            const std::unordered_set<const Vertex *> trusted = mcmf_shorts.trustedVertices(unique_delta);
            ag::VertexInfo short_info = ag::VertexInfo::Labeler(
                    [&mcmf_shorts, &trusted](const Vertex &v) -> std::string {
                if (mcmf_shorts.get(v) == nullptr)
                    return "";
                return trusted.count(&v) > 0 ? "trusted" : "untrusted";
            });
            ag::VertexInfo reliability_info = ag::VertexInfo::Colorer([](const Vertex &v) -> std::string {
                return v.reliability == ag::VertexReliability::reliable ? "#b7e4b0" :
                       v.reliability == ag::VertexReliability::unreliable ? "#f6b8c1" : "#d9d9d9";
            });
            ag::Printer(ag::VertexPrintStyles::spgLabeler() +
                        ag::VertexInfo::Labeler(ctx.coverage->getVertexLabeler()) +
                        ag::LongVertexMultiplicities::RecordInfo(mcmf_reference) + mcmf_longs.deadEndInfo() +
                        short_info + reliability_info +
                        ag::VertexInfo::Tooltiper(path_storage.getVertexTooltipper()),
                        ag::EdgePrintStyles::spgLabeler() + ag::EdgeInfo::Colorer(path_storage.getEdgeColorer()) +
                        ag::EdgeInfo::Tooltiper(path_storage.getEdgeTooltipper()))
                    .printDot(dir / ("supregraph_mcmf_reliability" + tag + ".dot"), spg);
        }
        ag::AlignedSearchParams search_params;
        search_params.divergence = {divergence_base, final_divergence_rate};
        ag::ReliablePathCorrector corrector(search_params);
        corrector.setMergeDistance(max_merge_distance);
        corrector.setTrimUncorrectable(true);
        corrector.setTrimDissimilarTips(true);
        if (debug)
            corrector.setReport(dir / ("correction_parts_mcmf" + tag + ".tsv"));
        logger.info() << "Correcting read paths with reliability from multiplicities, allowed divergence "
                      << divergence_base << " + " << final_divergence_rate << " * length" << std::endl;
        ctx.fingerprint("reliability marks" + tag);
        ag::ErrorCorrectionEngine(corrector).run(logger, threads, spg, dbg_storage);
        ctx.fingerprint("corrected" + tag);
        ag::InvalidateReadsInsideUnreliable(logger, threads, dbg_storage);
        ctx.logPoint("corrected" + tag);
    };

//    The reads are first corrected with reliability from the multiplicities of the untrimmed graph, so that the coverage
//    trim below sees the coverage of the corrected paths. No vertices are marked unique from these multiplicities:
//    the untrimmed graph is one tangle the estimate is least sure of.
    correctByMultiplicities("_untrimmed", false);
    ctx.checkWatch("after correction with reliability from multiplicities of the untrimmed graph");
    spg::SimpleRemoveUncovered(logger, threads, spg);
    ctx.checkWatch("after removing vertices uncovered after the correction of the untrimmed graph");
    ctx.checkpoint("mcmf_untrimmed_correction");

//    What the corrections left uncorrected is cut off the reads: each keeps its longest sub-path of raw coverage above
//    trim_coverage, and the vertices only those parts kept are removed before a last multiplexing.
    const double trim_coverage = 1.5;
    logger.info() << "Trimming reads to their longest sub-paths of coverage above " << trim_coverage << std::endl;
    ag::CoveredSubpathCorrector covered_subpath_corrector(trim_coverage);
    ag::ErrorCorrectionEngine(covered_subpath_corrector).run(logger, threads, spg, dbg_storage);
    ctx.checkWatch("after trimming reads");
    ctx.logPoint("reads_trimmed");
    spg::SimpleRemoveUncovered(logger, threads, spg);
    ctx.checkWatch("after removing vertices uncovered by trimmed reads");
    ctx.checkpoint("trimmed_reads");

    logger.info() << "Multiplexing trimmed reads with core-length threshold inf" << std::endl;
    ctx.fullMultiplex(std::numeric_limits<size_t>::max());
    ctx.checkWatch("after multiplexing trimmed reads");
    printer.printDot(dir / "supregraph_trimmed.dot", spg);
    ctx.checkpoint("trimmed_multiplexed");

//    Once more on the trimmed graph, now also marking unique vertices for the multiplexing below.
    correctByMultiplicities("", true);
    ctx.checkWatch("after correction with reliability from multiplicities");
    spg::SimpleRemoveUncovered(logger, threads, spg);
    ctx.checkpoint("mcmf_correction");

    logger.info() << "Multiplexing with vertices unique by multiplicity, core-length threshold inf" << std::endl;
//    Here the rule also believes the estimates: a vertex estimated at one copy counts as unique when a read pairs it
//    and the other two edges of the core are left (AndreyRule::uniqueHeuristic).
    ctx.rule->useMultiplicityUnique(true);
    ctx.fullMultiplex(std::numeric_limits<size_t>::max());
    ctx.rule->useMultiplicityUnique(false);
    ctx.checkWatch("after multiplexing with unique vertices from multiplicities");
    ctx.logPoint("unique_multiplexed");
//    That multiplexing can give a read its own copy of a repeat that, merged with the bad vertices the read ends in,
//    forms a new vertex no mark judged yet. Reliability is taken from the multiplicities of the merged graph once
//    more, and reads left entirely inside unreliable vertices are removed with the vertices only they covered.
    spg::MergeAllSPG(logger, ctx.multiplexingThreads(), spg);
    ctx.logPoint("unique_merged");
    {
        logger.info() << "Estimating multiplicities for cleaning after multiplexing" << std::endl;
        ag::LongVertexMultiplicities clean_longs =
                ag::LongVertexMultiplicities::Estimate(logger, threads, spg, multiplicity_params);
        ag::ShortVertexMultiplicities clean_shorts =
                ag::ShortVertexMultiplicities::Estimate(logger, threads, spg, clean_longs, multiplicity_params);
        spg.getMultiplicities().record(logger, clean_longs, &clean_shorts, "clean");
        ag::MultiplicityReliableFiller(vertexReliableFiller, clean_longs, clean_shorts, unique_delta)
                .loggedRefill(logger, spg);
        ag::InvalidateReadsInsideUnreliable(logger, threads, dbg_storage);
    }
    ctx.logPoint("clean_estimated");
    spg::SimpleRemoveUncovered(logger, threads, spg);
    ctx.checkWatch("after cleaning reads inside unreliable vertices");
    printer.printDot(dir / "supregraph_mcmf_corrected.dot", spg);
    ctx.checkpoint("mcmf_cleaned");

//    Small bulge removal: every multiplicity estimate is believed, also the untrusted ones on cycles and long vertices
//    without copies (MultiplicityReliableFiller with believe_all), and reads are moved off the vertices without copies
//    only onto near-identical routes, within small_bulge_divergence. Nothing is trimmed. This removes alternatives such
//    as a one-unit STR length variant that keeps a repeat with a loop through it from having the simple loop shape.
    {
        const ag::DivergenceLimit small_bulge_divergence{10, 0.0002};
        spg::MergeAllSPG(logger, ctx.multiplexingThreads(), spg);
        ctx.logPoint("merged_small_bulges");
        logger.info() << "Estimating multiplicities for small bulge removal" << std::endl;
        ag::LongVertexMultiplicities bulge_longs =
                ag::LongVertexMultiplicities::Estimate(logger, threads, spg, multiplicity_params);
        ag::ShortVertexMultiplicities bulge_shorts =
                ag::ShortVertexMultiplicities::Estimate(logger, threads, spg, bulge_longs, multiplicity_params);
        spg.getMultiplicities().record(logger, bulge_longs, &bulge_shorts, "small_bulges");
        ag::MultiplicityReliableFiller(vertexReliableFiller, bulge_longs, bulge_shorts, unique_delta, true)
                .loggedRefill(logger, spg);
        ag::AlignedSearchParams search_params;
        search_params.divergence = small_bulge_divergence;
        ag::ReliablePathCorrector corrector(search_params);
        corrector.setMergeDistance(max_merge_distance);
        if (debug)
            corrector.setReport(dir / "correction_parts_small_bulges.tsv");
        logger.info() << "Removing small bulges: correcting read paths with every multiplicity believed, allowed "
                      << "divergence " << small_bulge_divergence.base << " + " << small_bulge_divergence.rate
                      << " * length" << std::endl;
        ag::ErrorCorrectionEngine(corrector).run(logger, threads, spg, dbg_storage);
        ctx.fingerprint("small bulges corrected");
        ctx.logPoint("small_bulges_corrected");
        spg::SimpleRemoveUncovered(logger, threads, spg);
        ctx.checkWatch("after small bulge removal");
    }
    ctx.checkpoint("small_bulges");

//    Simple loops are unrolled into the number of copies their coverage suggests, then component loops are resolved
//    (ResolveComponentLoops). Debug: dir/loops/ has the neighbourhood of every loop before and after
//    (loop_<i>_before/after.dot, cloop_<j>_before/after.dot with j its index among the component candidates), loops.tsv
//    the outcomes of both kinds, and supregraph_loops.dot the graph right after, with each loop as place L<i>.
    std::vector<LoopOutcome> loop_outcomes;
    for (Vertex &v: spg.vertices())
        v.reliability = ag::VertexReliability::unknown;
    spg::MergeAllSPG(logger, ctx.multiplexingThreads(), spg);
    ctx.checkWatch("after final merge");
    ctx.logPoint("final_merged");
    std::unordered_map<Vertex::id_type, std::pair<size_t, size_t>> loop_reference;
    LoopDrawer draw;
    {
        if (debug) {
            recreate_dir(dir / "loops");
            draw = [&](const std::string &name, const std::vector<ag::VertexId> &vertices) {
                printer.printDot(dir / "loops" / (name + ".dot"), ag::Component::neighbourhood(spg, vertices, 2, 60));
            };
            if (ctx.tracks_paths) {
                ag::LongVertexMultiplicities::ReferenceCounter reference =
                        ag::LongVertexMultiplicities::FromPaths(path_storage);
                for (Vertex &v : spg.verticesUnique()) {
                    std::optional<SimpleLoop> loop = DetectSimpleLoop(v);
                    if (!loop)
                        continue;
                    loop_reference[v.getId().innerId()] = {reference(*loop->core).total(),
                                                           reference(*loop->body).total()};
                }
            }
        }
        spg::ResolveLoops(logger, spg, dbg_storage.getSuffixes(), 10, debug ? &loop_outcomes : nullptr, draw);
    }
    ctx.logPoint("loops_resolved");
    spg::MergeAllSPG(logger, ctx.multiplexingThreads(), spg);
//    Component loops need multiplicities of the graph as it is now: the outer neighbours reliably unique, the core 2 and
//    no breaks in the component.
    ctx.logPoint("simple_loops_merged");
    {
        logger.info() << "Estimating multiplicities for component loops" << std::endl;
        ag::LongVertexMultiplicities loop_longs =
                ag::LongVertexMultiplicities::Estimate(logger, threads, spg, multiplicity_params);
        ag::ShortVertexMultiplicities loop_shorts =
                ag::ShortVertexMultiplicities::Estimate(logger, threads, spg, loop_longs, multiplicity_params);
        spg.getMultiplicities().record(logger, loop_longs, &loop_shorts, "component_loops");
        const std::unordered_set<const Vertex *> trusted = loop_shorts.trustedVertices(unique_delta);
        spg::FlowMultiplicityLookup lookup = [&](const Vertex &v) -> std::optional<spg::FlowMultiplicity> {
            if (const ag::MultiplicityEstimate *est = loop_longs.get(v))
                return spg::FlowMultiplicity{est->multiplicity, true, est->break_starts + est->break_ends > 0};
            if (const ag::ShortVertexEstimate *est = loop_shorts.get(v))
                return spg::FlowMultiplicity{est->multiplicity, trusted.count(&v) > 0,
                                             est->break_starts + est->break_ends > 0};
            return std::nullopt;
        };
        const size_t max_component_vertices = 10;
        const size_t max_component_length = 1000000;
        spg::ResolveComponentLoops(logger, spg, dbg_storage.getSuffixes(), lookup, max_component_vertices,
                                   max_component_length, debug ? &loop_outcomes : nullptr, draw);
    }
    if (debug) {
        PrintLoopReport(dir / "loops.tsv", loop_outcomes, loop_reference);
        ag::DotPlaces loop_places;
        AddLoopPlaces(spg, loop_outcomes, loop_places);
        ag::Printer loop_printer = printer;
        loop_printer.setPlaces(std::move(loop_places));
        loop_printer.printDot(dir / "supregraph_loops.dot", spg);
    }
    ctx.logPoint("component_loops_resolved");
    spg::MergeAllSPG(logger, ctx.multiplexingThreads(), spg);
    if (debug && loop_consistency_check) {
        const bool consistent = dbg_storage.checkConsistency();
        if (!consistent)
            logger.info() << "WARNING: Read storage consistency check failed after loop resolution (see stderr)"
                          << std::endl;
    }
    ctx.checkWatch("after loop resolution");
    ctx.logPoint("loops_merged");
    CleanSupregraph(spg);
    ctx.checkWatch("after cleaning");
    ctx.checkpoint("loops_and_cleaning");

    ctx.watch.reset();
    dbg_storage.stopTrackSuffixes();
    spg.resetEdgeCodes(logger, threads);
    logger.info() << "Estimating multiplicities of long vertices" << std::endl;
    ag::LongVertexMultiplicities multiplicities =
            ag::LongVertexMultiplicities::Estimate(logger, threads, spg, multiplicity_params);
    ag::LongVertexMultiplicities::ReferenceCounter reference;
    if (ctx.tracks_paths) {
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
    spg.getMultiplicities().record(logger, multiplicities, &short_multiplicities, "final");
    printer += multiplicities.deadEndInfo();
    logger.info() << "Printing final graph" << std::endl;
    printer.printDot(dir / "supregraph_final.dot", spg);
    ctx.checkpoint("final");
    if (debug) {
//        For dot_viewer: the final graph with the short-vertex marks at tau 5 as fill colours and labels, the reference
//        paths on edges and in tooltips, and as places the unresolved regions and the disagreements with the reference.
        const double tau = 5;
        ag::Printer marks_printer(ag::VertexPrintStyles::spgLabeler() +
                                  ag::VertexInfo::Labeler(ctx.coverage->getVertexLabeler()) +
                                  ag::LongVertexMultiplicities::RecordInfo(reference) +
                                  multiplicities.deadEndInfo() + short_multiplicities.markColorer(tau) +
                                  ag::VertexInfo::Tooltiper(path_storage.getVertexTooltipper()),
                                  ag::EdgePrintStyles::spgLabeler() +
                                  ag::EdgeInfo::Colorer(path_storage.getEdgeColorer()) +
                                  ag::EdgeInfo::Tooltiper(path_storage.getEdgeTooltipper()));
        ag::DotPlaces places = short_multiplicities.places(spg, tau, reference);
        AddLoopPlaces(spg, loop_outcomes, places);
        logger.info() << "Printing final graph with multiplicity marks and " << places.size() << " places" << std::endl;
        marks_printer.setPlaces(std::move(places));
        marks_printer.printDot(dir / "supregraph_marks.dot", spg);
    }
    dbg_storage.getReads().Save(dir/"reads.aln");
    std::experimental::filesystem::path read_paths = PrintReadPaths(logger, threads, dbg_storage.getReads(),
                                                                    *ctx.vertex_tracker, dir / "read_paths.txt");
    ag::Printer(ag::VertexPrintStyles::defaultLabeler()).printDirectGFA(dir / "supregraph_final.gfa", spg);
    printer.DrawSplit(ag::Component(spg), dir/"split", 10000);
//    path_storage detaches itself automatically before spg is destroyed (see SupregraphFromRawInput's
//    doc comment on struct member ordering).
    return {{"supregraph_final", dir / "supregraph_final.gfa"}, {"read_paths", read_paths}};
}

spg::IterativeCorrectionPhase::IterativeCorrectionPhase() : Stage(AlgorithmParameters(
        {"k-mer-size=501", "window=2000", "initial-core-length=600", "max-core-length=5000", "core-length-step=300",
         "vertex-coverage-threshold=4", "divergence-base=30", "initial-divergence-rate=0.001",
         "final-divergence-rate=0.05", "watch-sequences=none", "fingerprints=false", "operation-log=false"},
        {}, ""), {"graph", "reads", "extra_reads", "paths", "reference"}, {"state", "median_read_path"}) {
}

std::unordered_map<std::string, std::experimental::filesystem::path>
spg::IterativeCorrectionPhase::innerRun(logging::Logger &logger, size_t threads,
                                        const std::experimental::filesystem::path &dir, bool debug,
                                        const AlgorithmParameterValues &parameterValues,
                                        const std::unordered_map<std::string, io::Library> &input) {
    return RunIterativeCorrection(logger, threads, dir, std::stoull(parameterValues.getValue("k-mer-size")),
        std::stoull(parameterValues.getValue("window")), input.at("graph"), input.at("reads"),
        input.at("extra_reads"), input.at("paths"), input.at("reference"),
        std::stoull(parameterValues.getValue("initial-core-length")),
        std::stoull(parameterValues.getValue("max-core-length")),
        std::stoull(parameterValues.getValue("core-length-step")),
        std::stod(parameterValues.getValue("vertex-coverage-threshold")),
        std::stoull(parameterValues.getValue("divergence-base")),
        std::stod(parameterValues.getValue("initial-divergence-rate")),
        std::stod(parameterValues.getValue("final-divergence-rate")), parameterValues.getValue("watch-sequences"),
        parameterValues.getValue("fingerprints") == "true", parameterValues.getValue("operation-log") == "true", debug);
}

spg::FinalCorrectionPhase::FinalCorrectionPhase() : Stage(AlgorithmParameters(
        {"k-mer-size=501", "vertex-coverage-threshold=4", "divergence-base=30", "final-divergence-rate=0.05",
         "multiplicity-min-long=40000", "multiplicity-min-unique=200000", "multiplicity-min-likely-unique=100000",
         "multiplicity-likely-unique-max-expected=1.75", "multiplicity-max-long=2000",
         "unit-coverage=0", "multiplicity-short-observation-length=0", "multiplicity-short-plateau=0.5",
         "multiplicity-short-tail=0.25", "multiplicity-short-error-flat=0.01", "multiplicity-break-cost=20",
         "multiplicity-long-repeat-prior=0.01", "multiplicity-sample-length=0", "unique-delta=5",
         "watch-sequences=none", "loop-consistency-check=true", "fingerprints=false",
         "operation-log=false"},
        {}, ""), {"state", "median_read_path"}, {"supregraph_final", "read_paths"}) {
}

std::unordered_map<std::string, std::experimental::filesystem::path>
spg::FinalCorrectionPhase::innerRun(logging::Logger &logger, size_t threads,
                                    const std::experimental::filesystem::path &dir, bool debug,
                                    const AlgorithmParameterValues &parameterValues,
                                    const std::unordered_map<std::string, io::Library> &input) {
    ag::MultiplicityParams multiplicity_params;
    multiplicity_params.min_long = std::stoull(parameterValues.getValue("multiplicity-min-long"));
    multiplicity_params.min_unique = std::stoull(parameterValues.getValue("multiplicity-min-unique"));
    multiplicity_params.min_likely_unique = std::stoull(parameterValues.getValue("multiplicity-min-likely-unique"));
    multiplicity_params.likely_unique_max_expected =
            std::stod(parameterValues.getValue("multiplicity-likely-unique-max-expected"));
    multiplicity_params.max_long_per_problem = std::stoull(parameterValues.getValue("multiplicity-max-long"));
    multiplicity_params.unit_coverage = std::stod(parameterValues.getValue("unit-coverage"));
    multiplicity_params.short_observation_length =
            std::stod(parameterValues.getValue("multiplicity-short-observation-length"));
    multiplicity_params.short_plateau = std::stod(parameterValues.getValue("multiplicity-short-plateau"));
    multiplicity_params.short_tail = std::stod(parameterValues.getValue("multiplicity-short-tail"));
    multiplicity_params.short_error_flat = std::stod(parameterValues.getValue("multiplicity-short-error-flat"));
    multiplicity_params.break_cost = std::stod(parameterValues.getValue("multiplicity-break-cost"));
    multiplicity_params.long_repeat_prior = std::stod(parameterValues.getValue("multiplicity-long-repeat-prior"));
    multiplicity_params.sample_length = std::stod(parameterValues.getValue("multiplicity-sample-length"));
    VERIFY(input.at("state").size() == 1 && input.at("median_read_path").size() == 1);
    return RunFinalCorrection(logger, threads, dir, std::stoull(parameterValues.getValue("k-mer-size")),
        input.at("state").front().parent_path(), input.at("median_read_path").front(),
        std::stod(parameterValues.getValue("vertex-coverage-threshold")),
        std::stoull(parameterValues.getValue("divergence-base")),
        std::stod(parameterValues.getValue("final-divergence-rate")), multiplicity_params,
        std::stod(parameterValues.getValue("unique-delta")), parameterValues.getValue("watch-sequences"),
        parameterValues.getValue("loop-consistency-check") == "true",
        parameterValues.getValue("fingerprints") == "true", parameterValues.getValue("operation-log") == "true", debug);
}
