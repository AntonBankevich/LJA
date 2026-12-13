#include "fingerprint.hpp"
#include <cstring>
#include <sstream>
#include <unordered_map>
#include <vector>

namespace {
    uint64_t Mix(uint64_t x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    uint64_t Combine(uint64_t h, uint64_t x) {return Mix(h ^ Mix(x));}

    uint64_t HashSequence(const Sequence &seq) {return Mix(seq.hash());}

    uint64_t HashString(const std::string &s) {
        uint64_t h = s.size();
        for (unsigned char c : s)
            h = h * 1000003ULL + c;
        return Mix(h);
    }

    uint64_t Bits(double x) {
        uint64_t res;
        std::memcpy(&res, &x, sizeof(res));
        return res;
    }
}

std::string ag::StateFingerprint::str() const {
    std::stringstream ss;
    ss << std::hex << "content " << content << " coverage " << coverage << " reads " << reads << " order " << order
       << " read_records " << read_records << std::dec << " (" << vertices << " vertices, " << edges << " edges, " << valid_reads << " valid reads)";
    return ss.str();
}

ag::StateFingerprint ag::Fingerprint(size_t threads, const AssemblyGraph &graph, const AlignedReadStorage *reads) {
    std::vector<const Vertex *> vertices;
    for (const Vertex &v : graph.vertices())
        vertices.push_back(&v);
    std::vector<uint64_t> label(vertices.size());
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
    for (size_t i = 0; i < vertices.size(); i++)
        label[i] = HashSequence(vertices[i]->getSeq());
    std::unordered_map<const Vertex *, uint64_t> label_of;
    for (size_t i = 0; i < vertices.size(); i++)
        label_of[vertices[i]] = label[i];
    std::vector<uint64_t> content(vertices.size()), coverage(vertices.size()), order(vertices.size()),
            read_records(vertices.size());
    std::vector<size_t> edges(vertices.size());
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
    for (size_t i = 0; i < vertices.size(); i++) {
        const Vertex &v = *vertices[i];
        uint64_t c = Combine(label[i], uint64_t(v.isCyclic()) | uint64_t(v.isCanonical()) << 1);
        uint64_t o = Combine(Combine(label[i], uint64_t(int64_t(v.getInnerId()))), v.outDeg());
        for (const Edge &e : v) {
            const uint64_t finish = label_of.at(&e.getFinish());
            const uint64_t edge = Combine(Combine(Combine(label[i], finish), HashSequence(e.truncSeq())),
                                          uint64_t(e.getVirtualType()) | uint64_t(e.getMarker()) << 8);
            c += Mix(edge);
            o = Combine(o, edge);
            edges[i]++;
        }
        const CoverageSamples &cov = v.coverage_info;
        coverage[i] = Combine(Combine(Combine(Combine(Combine(Combine(label[i], Bits(cov.support)), Bits(cov.weight)),
                                                      cov.raw_support), uint64_t(v.influence.first2)),
                                      uint64_t(v.influence.last2)), uint64_t(v.reliability));
        uint64_t rr = 0;
        if (reads != nullptr)
            for (const AlignedReadDirection &dir : reads->getOutgoingReadsLockFree(v))
                rr += Mix(Combine(HashString(dir.getRead().getId()), dir.isRC()));
        content[i] = Mix(c);
        order[i] = o;
        read_records[i] = Combine(label[i], rr);
    }
    StateFingerprint res;
    res.vertices = vertices.size();
    for (size_t i = 0; i < vertices.size(); i++) {
        res.content += content[i];
        res.coverage += Mix(coverage[i]);
        res.order = Combine(res.order, order[i]);
        res.read_records += Mix(read_records[i]);
        res.edges += edges[i];
    }
    if (reads != nullptr) {
        const AlignedReadStorage &storage = *reads;
        std::vector<uint64_t> read_hash(storage.size());
#pragma omp parallel for schedule(dynamic, 256) num_threads(threads)
        for (size_t i = 0; i < storage.size(); i++) {
            const AlignedRead &read = storage[i];
            const GraphPath &path = read.getPath();
            uint64_t h = HashString(read.getId());
            if (path.valid() && !path.isLegacy()) {
                h = Combine(h, label_of.at(&path.getStart()));
                h = Combine(h, label_of.at(&path.getFinish()));
                h = Combine(h, path.truncLen());
                h = Combine(Combine(h, path.leftCut()), path.rightCut());
            } else {
                h = Combine(h, path.valid() ? 1 : 2);
            }
            read_hash[i] = h;
        }
        for (size_t i = 0; i < storage.size(); i++) {
            res.reads += Mix(read_hash[i]);
            const GraphPath &path = storage[i].getPath();
            res.valid_reads += path.valid() && !path.isLegacy();
        }
    }
    return res;
}

void ag::LogFingerprint(logging::Logger &logger, size_t threads, const std::string &where, const AssemblyGraph &graph,
                        const AlignedReadStorage *reads) {
    logger.info() << "Fingerprint " << where << ": " << Fingerprint(threads, graph, reads).str() << std::endl;
}
