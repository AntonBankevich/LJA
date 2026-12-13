#pragma once

#include "assembly_graph/assembly_graph.hpp"
#include "assembly_graph/data_structures/read_alignment_storage.hpp"

namespace ag {
    class AbstractCorrectionAlgorithm {
    private:
        std::string name;
    public:
        virtual ~AbstractCorrectionAlgorithm() = default;

        explicit AbstractCorrectionAlgorithm(const std::string &name) : name(name) {};
        std::string getName() const {return name;}
        virtual void initialize(logging::Logger &logger, size_t threads, ag::AssemblyGraph &graph, ag::AlignedReadStorage &reads) {};
//        Returns a non-empty message if it changed the path; an invalid path (GraphPath()) asks for the read to be
//        invalidated.
        virtual std::string correctRead(const std::string &name, ag::GraphPath &) = 0;
//        Called once after all reads were corrected, e.g. to log statistics.
        virtual void finish(logging::Logger &logger) {};
    };

    class ErrorCorrectionEngine {
    private:
        ag::AbstractCorrectionAlgorithm &algorithm;
    public:
        explicit ErrorCorrectionEngine(ag::AbstractCorrectionAlgorithm &algorithm) : algorithm(algorithm) {}

        size_t run(logging::Logger &logger, size_t threads, ag::AssemblyGraph &graph, ag::AlignedReadStorage &reads_storage) {
            algorithm.initialize(logger, threads, graph, reads_storage);
            logger.info() << "Correcting reads using algorithm " << algorithm.getName() << std::endl;
            ParallelCounter cnt(threads);
            omp_set_num_threads(threads);
            logging::ProgressBar progressBar(logger, reads_storage.size(), threads);
            reads_storage.startReadCorrection();
#pragma omp parallel for default(none) schedule(dynamic, 100) shared(std::cout, reads_storage, logger, cnt, progressBar)
            for(size_t read_ind = 0; read_ind < reads_storage.size(); read_ind++) {
                ag::AlignedRead &alignedRead = reads_storage[read_ind];
                progressBar.tick();
                if (!alignedRead.valid())
                    continue;
                if (alignedRead.getPath().empty())
                    continue;
                ag::GraphPath corrected = alignedRead.getPath();
                std::string message = algorithm.correctRead(alignedRead.getId(), corrected);
                if(!message.empty()) {
                    const std::string log_message = itos(omp_get_thread_num()) + "_" + algorithm.getName() + "_" + message;
                    if (!corrected.valid()) {
                        reads_storage.delayedInvalidateRead(alignedRead, log_message);
                    } else {
                        VERIFY_MSG(alignedRead.getPath() != corrected, message);
                        reads_storage.rerouteRead(alignedRead, corrected, log_message);
                    }
                    cnt += 1;
// #pragma omp critical
//                         logger.trace() << "Removed read " << alignedRead.getId() << " due to its size: " << alignedRead.getPath().truncLen() <<"->" << corrected.truncLen() << std::endl;
//                         reads_storage.delayedInvalidateRead(alignedRead, itos(omp_get_thread_num()) + "_" + algorithm.getName() + "_" + message + "_" + "invalidated_as_short");
                }
            }
            progressBar.finish();
            algorithm.finish(logger);
            reads_storage.applyCorrections(logger, threads);
            for(ag::Edge &edge: graph.edges()) edge.is_reliable = false;
            logger.info() << "Corrected " << cnt.get() << " reads using algorithm " << algorithm.getName() << std::endl;
            return cnt.get();
        }
    };
}
