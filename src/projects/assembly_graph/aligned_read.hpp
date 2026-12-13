#pragma once
#include "assembly_graph_base.hpp"
#include "graph_paths.hpp"

namespace ag {
    //TODO: get rid of read names entirely and replace with integer ids
    inline std::string encodeReadId(const std::string &str) {
        std::string res = str;
        std::replace(res.begin(), res.end(), ' ', '^');
        std::replace(res.begin(), res.end(), '\t', '$');
        return std::move(res);
    }

    inline std::string decodeReadId(const std::string &str) {
        std::string res = str;
        std::replace(res.begin(), res.end(), '^', ' ');
        std::replace(res.begin(), res.end(), '$', '\t');
        return std::move(res);
    }

    class AlignedReadDirection;

    class AlignedRead {
    private:
        std::string id = {};
        GraphPath  path = {};
        GraphPath  corrected_path = {};
        omp_lock_t writelock = {};
        bool corrected = false;
//        Logical NuclDeck positions of the ends of path's fsplits and rsplits when the read got its path (set anew,
//        corrected or recoded). Deck positions survive pushes and pops at either end, and graph operations only ever add
//        codes past the ends (or remove empty codes there), so a SuffixTracker cutting the read's codes at these
//        positions computes the same suffixes whenever it adds or removes the read.
        NuclDeck::IteratorInfo suffix_fend = 0;
        NuclDeck::IteratorInfo suffix_rend = 0;
    public:
        AlignedRead() = default;
        AlignedRead(AlignedRead &&other) noexcept = default;
        AlignedRead &operator=(AlignedRead &&other) noexcept = default;
        explicit AlignedRead(std::string readId) : id(std::move(readId)), path(), corrected(false) {}
        AlignedRead(std::string readId, ag::GraphPath _path) : id(std::move(readId)), path(std::move(_path)),
                                                                              corrected(false) {resetSuffixEnds(path);}

        void lock() { omp_set_lock(&writelock); }

        void unlock() { omp_unset_lock(&writelock); }

        bool operator<(const AlignedRead &other) const { return id < other.id; }

        AlignedReadDirection forward();

        AlignedReadDirection backward();

        const std::string &getId() const { return id; }

//        A stored path spans exactly exactly the vertices for which it contains sample regions.
        GraphPath  &getPath() { return path; }

        const GraphPath  &getPath() const { return path; }

        GraphPath  &getCorrected() { return corrected_path; }

        const GraphPath  &getCorrected() const { return corrected_path; }

        bool checkCorrected() const { return corrected; }

        NuclDeck::IteratorInfo getSuffixFEnd() const { return suffix_fend; }

        NuclDeck::IteratorInfo getSuffixREnd() const { return suffix_rend; }

//        Sets the suffix cuts to the current ends of path's codes.
        void resetSuffixEnds(const GraphPath &path);

        bool valid() const { return path.valid(); }

        void delayedInvalidate();

        void correct(GraphPath  cpath);

        void resetEdgeCodes(const EdgeCodeFunction &new_code);

//        Also resets the suffix ends to the new path's.
        void setPath(GraphPath  new_path);

        void applyCorrection();

        static AlignedRead Load(std::istream &is, const IdIndex<Vertex> &index) {
            std::string id;
            is >> id;
            id = decodeReadId(id);
            return {id, GraphPath::Load(is, index)};
        }
    };


    inline std::ostream &operator<<(std::ostream &os, const AlignedRead &alignedRead) {
        return os << encodeReadId(alignedRead.getId()) << " " << alignedRead.getPath();
    }


    class AlignedReadDirection : public PathDirection {
    private:
        AlignedRead *read;
    public:
        AlignedReadDirection() = default;

        AlignedReadDirection(AlignedRead &read, bool rc) : PathDirection(read.getPath(), rc),
                                                                   read(&read) {
        }

        AlignedRead &getRead() const { return *read; }

        void setPath(GraphPath  path) const {
            this->isRC() ? read->setPath(path.RC()) : read->setPath(std::move(path));
        }

        AlignedReadDirection RC() const { return {*read, !this->isRC()}; }

        PathDirection  getCorrected() { return {read->getCorrected(), this->isRC()}; }
    };
}