#include "graph_algorithms.hpp"

#include "aln_reads_reader.hpp"
#include "dbg_graph_aligner.hpp"

using namespace hashing;
namespace dbg {

    void DbgConstructionHelper::checkSeqFilled(size_t threads, logging::Logger &logger, SparseDBG &dbg) const {
        logger.trace() << "Checking vertex sequences" << std::endl;
        std::function<void(size_t, Vertex &)> task =
                [&logger](size_t pos, Vertex &vert) {
                    if (vert.getSeq().empty() || vert.rc().getSeq().empty()) {
                        logger.trace() << "Sequence not filled " << vert.getInnerId() << std::endl;
                        VERIFY(false);
                    }
                    if (!vert.isCanonical()) {
                        logger.trace() << "Canonical vertex marked not canonical " << vert.getInnerId() << std::endl;
                        VERIFY(false);
                    }
                    if (vert.rc().isCanonical()) {
                        logger.trace() << "Noncanonical vertex marked canonical " << vert.getInnerId() << std::endl;
                        VERIFY(false);
                    }
                };
        processObjects(dbg.verticesUnique().begin(), dbg.verticesUnique().end(), logger, threads, task);
        logger.trace() << "Vertex sequence check success" << std::endl;
    }

//    SparseDBG DbgConstructionHelper::Subgraph(std::vector<Segment<Edge>> &pieces) const {
//        SparseDBG res(hasher());
//        std::unordered_map<VertexId, VertexId> vmap;
//        for(Segment<Edge> &seg : pieces) {
//            VERIFY(seg.contig().isCanonical());
//            Vertex &oldv = seg.contig().getStart();
//            if (seg.left == 0 && vmap.find(oldv.getId()) == vmap.end()) {
//                Vertex &newv = res.addVertex(oldv);
//                vmap[oldv.getId()] = newv.getId();
//                vmap[oldv.rc().getId()] = newv.rc().getId();
//            }
//            Segment<Edge> rcSeg = seg.RC();
//            Vertex &rc_oldv = rcSeg.contig().getStart();
//            if (rcSeg.left == 0 && vmap.find(rc_oldv.getId()) == vmap.end()) {
//                Vertex &newv = res.addVertex(rc_oldv);
//                vmap[rc_oldv.getId()] = newv.getId();
//                vmap[rc_oldv.rc().getId()] = newv.rc().getId();
//            }
//            if(seg.left == 0 && rcSeg.left == 0)
//                res.addEdge(*vmap[seg.contig().getStart().getId()], *vmap[seg.contig().getFinish().getId()],
//                            seg.fullSeq(), seg.contig().getInnerId(), rcSeg.contig().getInnerId());
//
//        }
//        for(Segment<Edge> &seg : pieces) {
//            if(seg.left == 0 && seg.RC().left == 0) continue;
//            VertexId left;
//            VertexId right;
//            if (seg.left == 0) {
//                left = vmap[seg.contig().getStart().getId()]->getId();
//            } else {
//                left = res.addKmerVertex(seg.contig().kmerSeq(seg.left)).getId();
//            }
//            Segment<Edge> rcSeg = seg.RC();
//            if (rcSeg.left == 0) {
//                right = vmap[rcSeg.contig().getStart().getId()]->getId();
//            } else if(seg == rcSeg) {
//                right = left;
//            } else {
//                right = res.addKmerVertex(rcSeg.contig().kmerSeq(rcSeg.left)).getId();
//            }
//            res.addEdge(*left, right->rc(), seg.fullSeq());
//        }
//        return std::move(res);
//    }

    void DbgConstructionHelper::addAllKmers(SparseDBG &dbg, const std::vector<Sequence> &new_seqs, KmerIndex &index) const {
        for(const Sequence &seq: new_seqs) {
            for(const KWH &kwh : hasher().kmers(seq)) {
                if(!index.containsVertex(kwh.hash())) {
                    Vertex &v = dbg.addKmerVertex(kwh);
                    index.addVertex(v);
                }
            }
        }
    }

    void DbgConstructionHelper::checkConsistency(size_t threads, logging::Logger &logger, SparseDBG &dbg) const {
        logger.trace() << "Checking consistency" << std::endl;
        std::unordered_set<Vertex::id_type> indices;
        for(Vertex &v : dbg.vertices()) {
            auto it = indices.find(v.getInnerId());
            VERIFY_MSG(it == indices.end(), v.getId());
            indices.emplace(v.getInnerId());
            std::unordered_set<Edge::id_type> edgeids;
            for(Edge &edge : v) {
                VERIFY_MSG(edgeids.find(edge.getInnerId()) == edgeids.end(), edge.getId());
                edgeids.emplace(edge.getInnerId());
            }
        }
        std::function<void(size_t,  Vertex &)> task =
                [this, &dbg](size_t pos, Vertex &vert) {
                    vert.checkConsistency();
                    vert.rc().checkConsistency();
                };
        processObjects(dbg.vertices().begin(), dbg.vertices().end(), logger, threads, task);
        logger.trace() << "Consistency check success" << std::endl;
    }

    void DbgConstructionHelper::checkDBGConsistency(size_t threads, logging::Logger &logger, SparseDBG &dbg) const {
        size_t sz = 0;
        for(Edge &edge : dbg.edgesUnique()) {
            sz += edge.truncSize();
        }
        for(Vertex &vertex: dbg.vertices()) {
            std::vector<Sequence> out;
            for(Edge &edge : vertex) {
                out.emplace_back(edge.truncSeq());
            }
            std::sort(out.begin(), out.end());
            for(size_t i = 0; i + 1 < out.size(); i++) {
                VERIFY(!out[i].startsWith(out[i + 1]));
                VERIFY(!out[i + 1].startsWith(out[i]));
            }
        }
        if(sz > 10000000)
            return;
        ParallelRecordCollector<hashing::htype> hashs(threads);
        std::function<void(size_t, Edge &)> task1 =
                [this, &hashs](size_t pos, Edge &edge) {
                    for(const hashing::KWH &kwh : hasher().innerKmers(edge.getSeq())) {
                        hashs.emplace_back(kwh.hash());
                    }
                };
        processObjects(dbg.edgesUnique().begin(), dbg.edgesUnique().end(), logger, threads, task1);
        for(Vertex &vertex : dbg.verticesUnique()) {
            hashs.emplace_back(hashing::MovingKWH(hasher(), vertex.getSeq(), 0).hash());
        }
        std::vector<hashing::htype> res = hashs.collect();
        __gnu_parallel::sort(res.begin(), res.end());
        bool ok = true;
        for(size_t i = 0; i + 1 < res.size(); i++) {
            ok &= res[i] != res[i + 1];
        }
        if(!ok) {
            logger.trace() << "Duplicated k-mers in the graph" << std::endl;
        }
    }

    void DbgConstructionHelper::checkIndexConsistency(logging::Logger &logger, size_t threads, SparseDBG &dbg, KmerIndex &index) const {
        logger.trace() << "Checking kmer index" << std::endl;
        std::function<void(size_t, Edge &)> task =
                [this, &index](size_t pos, Edge &edge) {
                    for (const MovingKWH &kwh : hasher().kmers(edge.getSeq())) {
                        if(index.containsVertex(kwh.hash())) {
                            VERIFY_OMP((kwh.isFirst() && index.getVertex(kwh) == edge.getStart()) ||
                                        (kwh.isLast() && index.getVertex(kwh) == edge.getFinish()), "Vertex kmer index corruption");
                        }
                        if(index.isAnchor(kwh.hash())) {
                            ag::EdgePosition ep = index.getAnchor(kwh);
                            VERIFY_OMP(ep.edge == edge.getId() && ep.pos == kwh.getPos(), "Anchor kmer index corruption " + itos(ep.pos) + " " +
                                                                                 itos(ep.edge->truncSize()));
                        }
                    }
                };
        processObjects(dbg.edges().begin(), dbg.edges().end(), logger, threads, task);
        logger.trace() << "Index check success" << std::endl;
    }

    void DbgConstructionHelper::processRead(SparseDBG &dbg, KmerIndex &index, const Sequence &seq) const {
        std::vector<hashing::MovingKWH> kmers = index.extractVertexPositions(seq);
        VERIFY(kmers.size() > 0);
        std::vector<Vertex *> vertices;
        for (size_t i = 0; i < kmers.size(); i++) {
            vertices.emplace_back(&index.getVertex(kmers[i]));
            if (i == 0 || vertices[i] != vertices[i - 1]) {
                vertices.back()->setSeq(kmers[i].getSeq());
            }
        }
        size_t k = hasher().getK();
        for (size_t i = 0; i + 1 < vertices.size(); i++) {
//            TODO: if too memory heavy save only some of the labels
            VERIFY(kmers[i].getPos() + k <= seq.size())
            if (i > 0 && vertices[i] == vertices[i - 1] && vertices[i] == vertices[i + 1] &&
                (kmers[i].getPos() - kmers[i - 1].getPos() == kmers[i + 1].getPos() - kmers[i].getPos()) &&
                kmers[i + 1].getPos() - kmers[i].getPos() < k) {
                continue;
            }
            dbg.addEdge(*vertices[i], *vertices[i + 1], seq.Subseq(kmers[i].getPos(), kmers[i + 1].getPos() + k));
        }
        VERIFY(kmers.front().getPos() == 0)
        VERIFY(kmers.back().getPos() + k == seq.size());
    }

    void DbgConstructionHelper::processFullEdgeSequence(SparseDBG &dbg, KmerIndex &index, const Sequence &full_seq) const {
        std::vector<hashing::MovingKWH> kmers = index.extractVertexPositions(full_seq);
        VERIFY(kmers.front().getPos() == 0 && kmers.back().getPos() == full_seq.size() - hasher().getK());
        std::vector<VertexId> vertices;
        for (auto & kmer : kmers) {
            vertices.emplace_back(index.getVertex(kmer).getId());
        }
        for(size_t i = 0; i < vertices.size(); i++) {
            if(i == 0 || vertices[i] != vertices[i-1]) {
                vertices[i]->setSeq(kmers[i].getSeq());
            }
        }
        for (size_t i = 0; i + 1 < vertices.size(); i++) {
//            TODO: if too memory heavy save only some of the labels
            if (i > 0 && vertices[i] == vertices[i - 1] && vertices[i] == vertices[i + 1] &&
                (kmers[i].getPos() - kmers[i - 1].getPos() == kmers[i + 1].getPos() - kmers[i].getPos()) &&
                kmers[i + 1].getPos() - kmers[i].getPos() < hasher().getK()) {
                continue;
            }
            dbg.addEdge(*vertices[i], *vertices[i + 1], full_seq.Subseq(kmers[i].getPos(), kmers[i + 1].getPos() + hasher().getK()));
        }
    }

    void FillSparseDBGEdges(SparseDBG &sdbg, const std::vector<Sequence> &seqs, logging::Logger &logger,
                            size_t threads, size_t min_size) {
        logger.trace() << "Starting to fill edges" << std::endl;
        KmerIndex index(sdbg);
        DbgConstructionHelper helper(sdbg.hasher());
        omp_set_num_threads(threads);
#pragma omp parallel for default(none) schedule(dynamic, 100) shared(seqs, sdbg, index, helper, min_size)
        for (size_t i = 0; i < seqs.size(); i++) {
            if (seqs[i].size() >= min_size)
                helper.processRead(sdbg, index, seqs[i]);
        }
        logger.trace() << "Sparse graph edges filled." << std::endl;
    }

    void FillSparseDBGEdges(SparseDBG &sdbg, const io::Library &lib, logging::Logger &logger, size_t threads,
                            size_t min_size, const io::Splitter &splitter) {
        logger.trace() << "Starting to fill edges" << std::endl;
        KmerIndex index(sdbg);
        DbgConstructionHelper helper(sdbg.hasher());
//        The graph keeps parts of the reads as vertex and edge sequences, so it gets copies.
        ReadLoader(logger, threads, CompressionParameters::global, splitter).process(lib, [&](size_t, Contig &contig) {
            if (contig.getSeq().size() >= min_size)
                helper.processRead(sdbg, index, contig.getSeq().copy());
        });
        logger.trace() << "Sparse graph edges filled." << std::endl;
    }

    void fillCoverage(logging::Logger &logger, size_t threads, const io::Library &lib, KmerIndex &index) {
        logger.info() << "Starting to fill edge coverages" << std::endl;
        ReadLoader(logger, threads).process(lib, [&index](size_t, Contig &contig) {
            if (contig.getSeq().size() < index.minReadLen())
                return;
            for (Segment<Edge> seg: index.align(contig.getSeq())) {
                seg.contig().incCov(seg.size());
                seg.contig().rc().incCov(seg.size());
            }
        });
        logger.info() << "Edge coverage calculated." << std::endl;
    }

    SparseDBG constructSparseDBGFromReads(logging::Logger &logger, const io::Library &reads_file, size_t threads,
                                          const RollingHash &hasher, const std::vector<htype> &hash_list,
                                          const size_t w) {
        logger.info() << "Starting construction of sparse de Bruijn graph" << std::endl;
        SparseDBG sdbg(hash_list.begin(), hash_list.end(), hasher);
//        ag::LoggingListener operationLog(sdbg, logger.getLoggerStream(logging::LogLevel::trace));
        logger.info() << "Vertex map constructed." << std::endl;
        logger.info() << "Filling edge sequences." << std::endl;
        FillSparseDBGEdges(sdbg, reads_file, logger, threads, w + hasher.getK() - 1,
                           io::Splitter((hasher.getK() + w) * 20, (hasher.getK() + w) * 4));
        logger.info() << "Finished sparse de Bruijn graph construction." << std::endl;
        return std::move(sdbg);
    }

    void CalculateCoverage(logging::Logger &logger, size_t threads, SparseDBG &dbg, KmerIndex &index,
                           const std::experimental::filesystem::path &dir, const io::Library &lib) {
        logger.info() << "Calculating edge coverage." << std::endl;
        fillCoverage(logger, threads, lib, index);
        std::ofstream os;
        os.open(dir / "coverages.save");
//        Read back by LoadCoverage (lja/dbg.cpp): one record per canonical vertex, each edge identified by its first
//        nucleotide as a number (getOutgoing finds it by that whether or not its code is empty).
        size_t records = 0;
        for ([[maybe_unused]] Vertex &v: dbg.verticesUnique())
            records++;
        os << records << std::endl;
        for (Vertex &v: dbg.verticesUnique()) {
            os << v.getInnerId() << " " << v.outDeg() << " " << v.inDeg() << std::endl;
            for (const Edge &edge: v) {
                os << size_t(edge.truncSeq()[0]) << " " << edge.intCov() << std::endl;
            }
            for (const Edge &edge: v.rc()) {
                os << size_t(edge.truncSeq()[0]) << " " << edge.intCov() << std::endl;
            }
        }
//    dbg.printCoverageStats(logger);
        os.close();
    }

    std::experimental::filesystem::path
    alignLib(logging::Logger &logger, size_t threads, KmerIndex &index, const io::Library &align_lib,
             const std::experimental::filesystem::path &dir) {
        logger.info() << "Aligning reads" << std::endl;
        ParallelRecordCollector<std::string> alignment_results(threads);
        std::string acgt = "ACGT";
        io::ReadLoader::Task task = [&index, &alignment_results, acgt](size_t, Contig &read) {
            if (read.truncSize() < index.minReadLen())
                return;
            ag::GraphPath path = index.align(read.getSeq());
            std::stringstream ss;
            ss << read.getInnerId() << " " << path.getStart().getInnerId() << " ";
            for (Edge &edge : path.edges()) {
                ss << edge.getCode();
            }
            alignment_results.emplace_back(ss.str());
            Contig rc_read = read.RC();
            ag::GraphPath rc_path = index.align(rc_read.getSeq());
            std::stringstream rc_ss;
            rc_ss << rc_read.getInnerId() << " " << rc_path.getStart().getInnerId() << " ";
            for (Edge &edge : rc_path.edges()) {
                rc_ss << edge.getCode();
            }
            alignment_results.emplace_back(rc_ss.str());
        };
        std::experimental::filesystem::path alignments_file = dir / "alignments.txt";
        std::ofstream os(alignments_file);
        ReadLoader(logger, threads).process(align_lib, task);
        for (std::string &rec: alignment_results) {
            os << rec << "\n";
        }
        os.close();
        logger.info() << "Finished read alignment. Results are in " << (dir / "alignments.txt") << std::endl;
        return alignments_file;
    }

    SparseDBG LoadDBGFromEdgeSequences(logging::Logger &logger, size_t threads, const io::Library &lib, RollingHash &hasher) {
        logger.info() << "Loading graph from " << lib << std::endl;
        ParallelRecordCollector<std::tuple<Sequence, Edge::id_type, Edge::id_type, KWH, KWH>> edges(threads);
        ParallelRecordCollector<std::tuple<Vertex::id_type, KWH>> vertices(threads);
        UniversalParallelCounter<size_t> bad_ids(threads);
//        The edge sequences are kept, so they are copied.
        io::ReadLoader::Task collect_task = [&edges, &vertices, &bad_ids, hasher](size_t, Contig &contig) {
            Sequence seq = contig.getSeq().copy();
            const std::string &id = contig.getInnerId();
            Sequence start = seq.Prefix(hasher.getK());
            Sequence end = (!seq).Prefix(hasher.getK());
            ag::EdgeSaveLabel eids = {{}, {}};
            bool parsed = true;
            try {
                eids = Parse<ag::EdgeSaveLabel>(id, 0, id.size());
            } catch (std::invalid_argument &e) {
                eids = {{}, {}};
                parsed = false;
                ++bad_ids;
            }
            Edge::id_type eid = eids.fId;
            Edge::id_type rceid = eids.rcId;
            MovingKWH start_kwh(hasher, start, 0);
            MovingKWH end_kwh(hasher, end, 0);
//            Only parsed ids carry an orientation; unparsed ones are all discarded below.
            VERIFY(!parsed || start.isCanonical() == eid.vid > 0);
            VERIFY(!parsed || end.isCanonical() == rceid.vid > 0);
            if(eid.vid < 0)
                vertices.emplace_back(-eid.vid, !start_kwh);
            else
                vertices.emplace_back(eid.vid, start_kwh);
            if(rceid.vid < 0)
                vertices.emplace_back(-rceid.vid, !end_kwh);
            else
                vertices.emplace_back(rceid.vid, end_kwh);
            edges.emplace_back(seq, eid, rceid, start_kwh, end_kwh);
        };
        ReadLoader(logger, threads).process(lib, collect_task);
        bool discard_ids = bad_ids.get() > 0;
        if(discard_ids > 0) {
            logger.info() << "Found " << bad_ids.get() << " edge ids that do not match standard notation. Edge id preservation disabled." << std::endl;
        } else {
            logger.info() << "Successfully preserved all edge and vertex ids." << std::endl;
        }
        std::vector<std::tuple<Vertex::id_type, KWH>> vertices_list = vertices.collectUnique();
        SparseDBG res(hasher);
        KmerIndex index(res);
//        Saved ids go through a loading bucket, which sorts the vertices once at the release.
        ag::LoadingVertexBucket bucket(1);
        if (!discard_ids)
            res.fillBucket(bucket);
        for(std::tuple<Vertex::id_type, KWH> &vrec : vertices_list) {
            KWH kwh = std::get<1>(vrec);
            if(!index.containsVertex(kwh.hash())) {
                if (discard_ids) {
                    index.addVertex(res.addKmerVertex(kwh));
                } else {
                    ag::VertexBucket::Subbucket sub = bucket.single(std::get<0>(vrec));
                    index.addVertex(res.addKmerVertex(kwh, sub));
                }
            }
        }
        if (!discard_ids)
            bucket.release(threads);
        std::vector<std::tuple<Sequence, Edge::id_type, Edge::id_type, KWH, KWH>> edge_list = edges.collect();
#pragma omp parallel for schedule(dynamic) shared(edges, res, index)
        for(size_t i = 0; i < edge_list.size(); i++) {
            std::tuple<Sequence, Edge::id_type, Edge::id_type, KWH, KWH> edge = edge_list[i];
            Edge::id_type eid = std::get<1>(edge);
            Edge::id_type rceid = std::get<2>(edge);
            Vertex &start = index.getVertex(std::get<3>(edge));
            Vertex &rcend = index.getVertex(std::get<4>(edge));
            res.addEdge(start, rcend.rc(), std::get<0>(edge), eid, rceid);
        }
//        The parallel loop above leaves outgoing edges in thread order; everything downstream (e.g. the supre-vertex
//        ids of Supregraph::FromDBG) follows that order, so it is made canonical.
        for (Vertex &v : res.vertices())
            v.sortOutgoing();
        logger.info() << "Finished loading graph" << std::endl;
        return std::move(res);
    }
}