#include "homopolish.hpp"
#include <sequences/contigs.hpp>
#include <common/cl_parser.hpp>
#include <common/logging.hpp>
#include <sequences/seqio.hpp>
#include <common/omp_utils.hpp>
#include <common/zip_utils.hpp>
#include <unordered_set>
#include <numeric>
#include <utility>
#include <vector>
#include <iostream>
#include <array>
#include <spoa/spoa.hpp>
#include <alignment/ksw_wrapper.hpp>
#include <dbg/aln_reads_reader.hpp>

using std::vector;
using std::pair;
using std::array;
using std::sort;
using logging::Logger;


struct AlignmentInfo {
    string read_id;
    string contig_id;
    size_t read_start = 0;
    size_t read_end = 0;
    size_t alignment_start = 0;
    size_t alignment_end = 0;
    bool rc = false;

    size_t length() const {
        return alignment_end - alignment_start;
    }

    string str() const {
        std::stringstream ss;
        ss << read_id << " " << contig_id << " " <<alignment_start << " " << alignment_end << " "<< rc;
        return ss.str();
    }
};


struct dinucleotide {
    size_t start, multiplicity;
    //do we need sequence?
    string seq;
    static const size_t MIN_DINUCLEOTIDE_REPEAT = 10;

    dinucleotide(size_t start, size_t multiplicity, string seq): start(start), multiplicity(multiplicity), seq(std::move(seq)) {
    }

    string str() const {
        std::stringstream ss;
        ss << start << " " << multiplicity << " " <<seq;
        return ss.str();
    }
};

//complex region positions sorted
template <class Contig>
vector<dinucleotide> GetDinucleotideRepeats(const Contig& compressed_contig) {
    size_t len = compressed_contig.size();
    size_t start = 0;
    vector<dinucleotide> res;
    while (start < len) {
        size_t multiplicity = 1;
        while ((start + 2 * multiplicity + 1 < len) &&
               compressed_contig[start] == compressed_contig[start + 2 * multiplicity ] &&
               compressed_contig[start + 1] == compressed_contig[start + 2 * multiplicity + 1]) {
            multiplicity++;
        }

        if (multiplicity >= dinucleotide::MIN_DINUCLEOTIDE_REPEAT)
        {
            std::stringstream ss;
            ss << compressed_contig[start] << compressed_contig[start+1];
            res.emplace_back(start, multiplicity, ss.str());
//Dirty hack to avoid reporting overlapping dinucleotide repeats
            start ++;
        }
        start = start + 2 * multiplicity - 1;
    }
    return res;
}

struct ContigInfo {
    string sequence;
    string name;
    size_t len = 0;
    vector<uint8_t > quantity;
//array size. possibly switch to []
    static const size_t VOTES_STORED = 21;
    //To avoid multiple resizes real length stored in first element of each vector
    vector<array<uint8_t, VOTES_STORED + 1>> amounts;
    vector<uint16_t> sum;
    size_t zero_covered = 0;
//neighbourhoud for complex regions;
    static const size_t COMPLEX_EPS = 5;
    static const size_t MAX_CONSENSUS_COVERAGE = 25;
    static constexpr double MAX_ALLOWED_MSA_LENGTH_VARIATION = 1.1;
    //Complex_regions: map from start to length;

    vector<pair<size_t, size_t>> complex_regions;
    std::map<size_t, vector<string>> complex_strings;
//TODO more efficient data structure

/*    vector <dinucleotide> dinucleotide_coords;
    vector <int> num_dinucleotide;
    vector<vector<size_t>> dinucleotide_read_voting;
*/
//Find dinucleotide repeats with multiplicity at least 10 (20 nucleotides), expand segment by 5 and unite
    void FillComplex() {
        size_t current_id = 0;
        auto dinucleotide_coords = GetDinucleotideRepeats(sequence);
        size_t total_d = dinucleotide_coords.size();
        while (current_id < total_d) {
            size_t cur_start = get_start(dinucleotide_coords[current_id]);
            size_t cur_finish = get_finish(dinucleotide_coords[current_id]);
            size_t next_id = current_id + 1;
            while ((next_id) < total_d && get_start(dinucleotide_coords[next_id]) <= cur_finish) {
                cur_finish = std::max(cur_finish, get_finish(dinucleotide_coords[next_id]));
                next_id ++;

            }
            if (cur_finish > len)
                cur_finish = len;
            complex_regions.emplace_back(std::make_pair(cur_start, cur_finish - cur_start));
            complex_strings[cur_start] = vector<string>();
            current_id = next_id;
        }

    }

    ContigInfo(const string& sequence, string name) :
                                sequence(sequence), name(std::move(name)) {
        len = sequence.length();
        quantity.resize(len);
        sum.resize(len);
        amounts.resize(len);
        for (size_t i = 0; i < len; i ++){
            sum[i] = 0;
            quantity[i] = 0;
//            amounts[i].resize(VOTES_STORED + 1);
            amounts[i][0] = 0;
        }
        FillComplex();
    }
    ContigInfo() = default;

    size_t get_finish(const dinucleotide& d) {
        return d.start + COMPLEX_EPS + d.multiplicity * 2;
    }

    size_t get_start(const dinucleotide& d) {
        if (d.start < COMPLEX_EPS) return 0;
        else return d.start - COMPLEX_EPS;
    }


//    void AddRead() {
//
//    }

    bool validLength(size_t med_len, size_t some) {
        return (med_len < some *MAX_ALLOWED_MSA_LENGTH_VARIATION && med_len * MAX_ALLOWED_MSA_LENGTH_VARIATION > some);
    }

    string MSAConsensus(vector<string> &s, Logger & logger) {
//Magic consts from spoa default settings
        auto alignment_engine = spoa::AlignmentEngine::Create(
// -8 in default for third parameter(gap) opening, -6 for forth(gap extension)
                spoa::AlignmentType::kNW, 10, -8, -8, -1);  // linear gaps
        spoa::Graph graph{};
        if (s.size() == 0) {
#pragma OMP critical
            logger.trace() << "WARNING: zero strings were provided for consensus counting" <<std::endl;
            return "";
        }
        size_t cov = 0;
        vector<size_t> all_len;
        for (const auto& it: s) {
            all_len.push_back(it.length());
        }
        sort(all_len.begin(), all_len.end());
        size_t med_len = all_len[all_len.size()/2];
        size_t good_cons = 0;
        for (size_t i = 0; i < all_len.size(); i++) {
            if (med_len < all_len[i] *1.1 && med_len * 1.1> all_len[i]){
                good_cons ++;
            }
        }
        bool only_good = true;
        if (good_cons < 5) {
            only_good = false;
            logger.debug() << "Few good consensus seqs: " << good_cons << " of " << all_len.size() <<std::endl;
        }

        for (const auto& it : s) {
            if (only_good && !validLength(med_len, it.length())) {
                continue;
            }
            std::int32_t score = 0;
            auto alignment = alignment_engine->Align(it, graph, &score);
            graph.AddAlignment(alignment, it);
            cov ++;
            if (cov == MAX_CONSENSUS_COVERAGE) {
                break;
            }
        }

        vector<uint32_t > coverages;
        string consensus = graph.GenerateConsensus(&coverages);
        size_t pref_remove = 0;
        int suf_remove = int(coverages.size()) - 1;
        while (pref_remove < coverages.size() && coverages[pref_remove] < cov / 2 )
            pref_remove ++;
        while (suf_remove >= 0 && coverages[suf_remove] < cov / 2 )
            suf_remove --;
        if (pref_remove > suf_remove) {
            return "";
        }
        return consensus.substr(pref_remove, suf_remove - pref_remove + 1);

    }

    string checkMSAConsensus(string s, vector<string> &all) {
        size_t cons_len = s.length();
//consensus in last
        vector<size_t> all_len(all.size() - 1);
        for (size_t i = 0; i < all.size() - 1; i ++) {
            all_len[i] = all[i].length();
        }
        sort(all_len.begin(), all_len.end());
        s.erase(std::unique(s.begin(), s.end()), s.end());
        if (s.length() <= 2 * COMPLEX_EPS + 2) return "TOO SHORT";
        if (cons_len != all_len[all_len.size()/2]) {
            return "CONSENSUS LENGTH DIFFER FROM MEDIAN";
        }
        return "";
//What are other suspicious cases? Since we can glue two dimeric regions, commented case is  actually OK
/*        size_t len = s.length();
        for (size_t i = COMPLEX_EPS + 2; i < len - COMPLEX_EPS; i++) {
            if (s[i] != s[COMPLEX_EPS] && s[i] != s[COMPLEX_EPS + 1])
                return "On position " + to_string(i) + " of " + to_string(len) + " not dimeric nucleo";
        } */
    }

//    uncompressed_cuts gets the positions of cuts on the returned sequence, in the order of cuts.
    string GenerateConsensus(Logger & logger, const std::vector<CompressedCut> &cuts, std::vector<size_t> &uncompressed_cuts){
        std::stringstream ss;
        vector<int> quantities(256);
        std::ofstream debug;
        size_t total_count = 0 ;
        size_t cur_complex_ind = 0;
#pragma omp parallel for default(none) shared(logger)
        for (size_t i = 0; i < complex_regions.size(); i++) {
            size_t start_pos = complex_regions[i].first;
            auto consensus = MSAConsensus(complex_strings[start_pos], logger);
            complex_strings[start_pos].push_back(consensus);
        }
        logger.debug() << " Consenus for contig " << name << " calculated "<<std::endl;
        string consensus;
//        Cuts are answered in the order of their positions as the blocks (a single position or a whole complex region)
//        are emitted; emitted counts the characters written so far.
        uncompressed_cuts.assign(cuts.size(), 0);
        std::vector<size_t> cut_order(cuts.size());
        std::iota(cut_order.begin(), cut_order.end(), size_t(0));
        std::stable_sort(cut_order.begin(), cut_order.end(),
                         [&cuts](size_t a, size_t b) {return cuts[a].pos < cuts[b].pos;});
        size_t next_cut = 0;
        size_t emitted = 0;
        auto answer_cuts = [&](size_t block_start, size_t block_end, size_t before, size_t after) {
            while (next_cut < cut_order.size() && cuts[cut_order[next_cut]].pos < block_end) {
                const CompressedCut &cut = cuts[cut_order[next_cut]];
                uncompressed_cuts[cut_order[next_cut]] = (cut.pos <= block_start || !cut.snap_right) ? before : after;
                next_cut++;
            }
        };

        for (size_t i = 0; i < len; ) {
            if (!complex_regions.empty() && complex_regions[cur_complex_ind].first == i ) {
                consensus = complex_strings[i][complex_strings[i].size() - 1];
                ss << consensus;
                answer_cuts(i, i + complex_regions[cur_complex_ind].second, emitted, emitted + consensus.size());
                emitted += consensus.size();
                auto check = checkMSAConsensus(consensus, complex_strings[i]);
 //            logger.info() << "consensus of " << complex_strings[start_pos].size() << ": " << consensus.length() <<std::endl << "At position " <<start_pos <<std::endl;
                if (!check.empty()){
                    logger.debug() << "Problematic consensus starting on decompressed position " << total_count <<" " << check <<" of " <<complex_strings[i].size() - 1 << " sequences "<<std::endl;
                    logger.debug() << "Position " << complex_regions[cur_complex_ind].first << " truncLen " << complex_regions[cur_complex_ind].second <<std::endl;
                    std::stringstream debug_l;
                    debug_l << "lengths: ";
                    for (size_t j = 0; j < complex_strings[i].size() - 1; j++) {
                        debug_l << complex_strings[i][j].length() << " ";
                    }
                    debug_l <<" : " << consensus.length() <<std::endl;
                    logger.debug() << debug_l.str();
                    for (size_t j = 0; j < complex_strings[i].size() - 1; j++) {
                        logger.debug() << complex_strings[i][j] <<std::endl;
                    }
                    logger.debug() <<std::endl;
                    logger.debug() << consensus <<std::endl;
                }
                i += complex_regions[cur_complex_ind].second;
                if (cur_complex_ind + 1< complex_regions.size())
                    cur_complex_ind ++;
            } else {
                int real_cov = 1;
                int cov = 1;
                if (quantity[i] == 0) {
                    zero_covered++;
                } else {
                    size_t real_len =  amounts[i][0];
                    sort(amounts[i].begin() + 1, amounts[i].begin() + 1 + real_len);
                    real_cov = amounts[i][(1 + real_len)/2];

                    cov = int(round(sum[i] * 1.0 / quantity[i]));
                    if (real_cov != cov) {
                        cov = real_cov;
                    }
                }

                quantities[quantity[i]]++;
                for (size_t j = 0; j < cov; j++) {
                    ss << sequence[i];
                    total_count++;
                }
                answer_cuts(i, i + 1, emitted, emitted + size_t(cov));
                emitted += size_t(cov);
                i++;
            }
        }
        answer_cuts(len, size_t(-1), emitted, emitted);
        logger.trace() <<"Contig " << name << " uncompressed length: " << sequence.length() << " processed." <<std::endl;
        logger.trace() << "Zero covered (after filtering) " << zero_covered <<std::endl;
//Constants;
        for (size_t i = 0; i < 20; i++) {
            logger.debug() << i << " " << quantities[i] <<std::endl;
        }
        return ss.str();
    }
};

struct AssemblyInfo {
    std::map<string, ContigInfo> contigs;
//dinucleotide repeats of larger length will be compressed
    size_t compression_length;

    static const size_t SW_BANDWIDTH = 10;

//We do not believe matches on the ends of match region, DO WE?
    static const size_t MATCH_EPS = 0;
//    A vote at a position where the read disagrees with the contig: it is not counted.
    static constexpr uint16_t NO_VOTE =std::numeric_limits<uint16_t>::max();

    static const size_t BATCH_SIZE = 100000;

    explicit AssemblyInfo (logging::Logger &logger,
                           const std::vector<Contig> &assembly,
                           size_t dicompress) {
//TODO paths;

        for (const auto& contig: assembly) {
//TODO switch to Contig()
            contigs.emplace(contig.getInnerId(), ContigInfo(contig.getSeq().str(), contig.getInnerId()));
            logger.debug() << contig.getInnerId() << std::endl;
        }
        compression_length= dicompress;
    }

//    void AddRead(const string& contig_name){
//        contigs[contig_name].AddRead();
//    }


    AlignmentInfo readAlignment(std::ifstream &ss){
        AlignmentInfo res;
        if (ss.eof())
            return res;
        ss >> res.read_id >> res.read_start >> res.read_end >>res.contig_id >> res.alignment_start>>res.alignment_end;

        if (res.contig_id[0] == '-') {
            res.contig_id = res.contig_id.substr(1);
            res.rc = true;
        } else {
            res.rc = false;
        }

        return res;
    }

    void RC(AlignmentInfo & aln, size_t read_len){
        size_t contig_len = contigs[aln.contig_id].len;
        size_t tmp = contig_len - aln.alignment_end;
        aln.alignment_end = contig_len - aln.alignment_start;
        aln.alignment_start = tmp;
        aln.read_end = std::min(aln.read_end, read_len);
        tmp = read_len - aln.read_end;
        aln.read_end = read_len - aln.read_start;
        aln.read_start = tmp;

    }

    size_t getUncompressedPos(const string &s, size_t pos){
        size_t real_pos = 0;
        while (pos > 0) {
            while (s[real_pos] == s[real_pos + 1]) {
                real_pos ++;
            }
            pos --;
            real_pos ++;
        }
        return real_pos;
    }

    string uncompress (size_t from, size_t to, const string &s) {
//        logger.info() << from << " " << to << " " << s.length() <<std::endl;
        size_t real_from = getUncompressedPos(s, from);
//can be optimised
        size_t real_to = getUncompressedPos(s, to);
        VERIFY(real_to >= real_from);
        return s.substr(real_from,  real_to -real_from);
    }

    string uncompressCoords (size_t from, size_t to, const string &s, const vector<size_t> & coords) {
//        logger.info() << from << " " << to << " " << s.length() <<std::endl;
        size_t real_from = coords[from];
//can be optimised
        size_t real_to = coords[to];
        VERIFY_MSG(real_to >= real_from, "Something went WRONG in uncompression");
        return s.substr(real_from,  real_to -real_from);
    }


    //Some strange cigars are output
    bool verifyCigar(vector<CigarPair> &cigars, int bandwidth ) {
//TODO constant??
        if (cigars.size() > 200) {
            return false;
        }
        int shift = 0;
        for(size_t i = 0; i + 1 < cigars.size(); i++) {
            if (cigars[i].type != 'M' && cigars[i+1].type != 'M') {
                return false;
            }
            if (cigars[i].type == 'D') {
                shift -= cigars[i].length;
            } else if (cigars[i].type == 'I') {
                shift += cigars[i].length;
            }
            if (shift > bandwidth || shift < -bandwidth)
                return false;
        }
        return true;
    }

    string str(vector<CigarPair> &cigars) {
        std::stringstream ss;
        for(size_t i = 0; i < cigars.size(); i++) {
            ss << cigars[i].length << cigars[i].type;
        }
        return ss.str();
    }

    size_t matchedLength(vector<CigarPair> &cigars) {
        size_t res = 0;
        for(size_t i = 0; i < cigars.size(); i++) {
            if (cigars[i].type == 'M')
                res += cigars[i].length;
        }
        return res;
    }

    std::vector<CigarPair> getFastAln(logging::Logger &logger, AlignmentInfo& aln, const char * contig, const char *read) {

        size_t cur_bandwidth = SW_BANDWIDTH;
//strings, match, mismatch, gap_open, gap_extend, width
        auto cigars = align_ksw(contig, read, 1, -5, 5, 2, cur_bandwidth);
        auto str_cigars = str(cigars);
        size_t matched_l = matchedLength(cigars);
        bool valid_cigar = true;
//TODO: consts
        while ((matched_l < strlen(read) * 0.9 || !(valid_cigar = verifyCigar(cigars, cur_bandwidth)))) {
//Do we really need this?
            if (matched_l < 50) {
                logger.debug() << aln.read_id << " ultrashort alignmnent, doing nothing" <<std::endl;
                logger.debug() <<str_cigars<<std::endl;
//                logger.trace() << string(contig) <<std::endl;
//                logger.trace() << string (read) <<std::endl;
                break;
            } else {
//We allow large indels now, so we'll have to increase bandwidth significantly to overcome them, otherwise iterative process will be stopped
                if (cur_bandwidth == 10)
                    cur_bandwidth *= 5;
                else
                    cur_bandwidth *= 2;
                if (cur_bandwidth > 260) {
                    break;
                }
                logger.debug() << aln.read_id <<std::endl << str(cigars) <<std::endl << "aln length " << aln.length()
                               << " read length " << strlen(read)
                               << " matched length " << matched_l <<std::endl;
                cigars = align_ksw(contig, read, 1, -5, 5, 2, cur_bandwidth);
                size_t new_matched_len = matchedLength(cigars);
                logger.debug() << aln.read_id << " alignment replaced using bandwindth " << cur_bandwidth <<std::endl
                               << str(cigars) <<std::endl;
                if (new_matched_len <= matched_l && valid_cigar) {
                    logger.debug() << aln.read_id << " alignmnent length did not improve after moving to bandwidth " << cur_bandwidth <<std::endl;
                    matched_l = new_matched_len;
                    break;
                }
                matched_l = new_matched_len;
            }
        }
        return cigars;
    }

    string compressRead(const string& read, vector<size_t>& uncompressed_positions) {
//TODO:: is it fast?
//        logger.trace() << read <<std::endl;
        string res;
        size_t current_coord = 0;
        uncompressed_positions.resize(0);
        for (size_t i = 0; i < read.length(); i++) {
            bool compressed = false;
            if (i > 0 && read[i] == read[i - 1]) {
                compressed = true;
            } else if (current_coord > 2*compression_length) {
                bool in_repeat = (read[i] ==res[current_coord - 2] || read[i] == res[current_coord - 1]);
                if (in_repeat) {
                    for (size_t j = 1; j < compression_length; j++) {
                        if (res[current_coord  - 2 * j] != res[current_coord -2]) {
                            in_repeat = false;
                            break;
                        }
                    }
                }
                if (in_repeat) {
                    for (size_t j = 1; j < compression_length; j++) {
                        if (res[current_coord -1 - 2 * j] != res[current_coord -1]) {
                            in_repeat = false;
                            break;
                        }
                    }
                }
                compressed |= in_repeat;
            }
            if (!compressed) {
                res = std::move(res) + read[i];
                uncompressed_positions.push_back(i);
                current_coord ++;
            }
        }
//        logger.trace() << res.str() <<std::endl;
        return res;
    }

//    What one read contributes to its contig: the homopolymer lengths it votes for along each matched block (0 where it
//    disagrees with the contig) and its sequences of the complex regions it traverses completely. Votes are collected in
//    parallel and applied in the order of the reads, so the capped counters keep the same votes whatever the threads.
    struct ReadVotes {
        ContigInfo *contig = nullptr;
        std::vector<std::pair<size_t, std::vector<uint16_t>>> blocks;  // (contig coordinate of the first vote, votes)
        std::vector<std::pair<size_t, string>> complex;  // (complex region start, read sequence)
    };

    ReadVotes collectVotes(logging::Logger &logger, string& read, AlignmentInfo& aln) {
        ReadVotes votes;
        auto contig_it = contigs.find(aln.contig_id);
        if (contig_it == contigs.end())
            return votes;
        Sequence uncompressed_read_seq (read);
        size_t rlen = read.length();
        vector<size_t> compressed_read_coords;
        string compressed_read;
        if (aln.rc) {
            uncompressed_read_seq = !uncompressed_read_seq;
            compressed_read = compressRead(uncompressed_read_seq.str(), compressed_read_coords);
            RC(aln, compressed_read.length());
//            read = read.RC();
        } else {
            compressed_read = compressRead(uncompressed_read_seq.str(), compressed_read_coords);
        }
        logger.debug() << aln.read_id << " "<<  aln.alignment_start << " " << aln.alignment_end <<std::endl;
        const ContigInfo& current_contig = contig_it->second;
//        compressed_read.erase(std::unique(compressed_read.begin(), compressed_read.end()), compressed_read.end());
        string contig_seq = current_contig.sequence.substr(aln.alignment_start , aln.alignment_end - aln.alignment_start);
        if (compressed_read.length() <= aln.read_start) {
            logger.trace() << "Read " << aln.read_id << " alignment outside the read bounds" << std::endl;
            return votes;
        }
        string read_seq = compressed_read.substr(aln.read_start, aln.read_end - aln.read_start);
        auto cigars = getFastAln(logger, aln, contig_seq.c_str(), read_seq.c_str());
        if (matchedLength(cigars) < 50) {
            logger.debug()<< "Read " << aln.read_id << " not aligned " <<std::endl;
            return votes;
        }
        votes.contig = &contig_it->second;
        int cur_ind = 0;
        std:vector<size_t> quantities;
        quantities.resize(compressed_read.length());

        for (size_t i = 0; i < compressed_read.size(); i++){
            size_t count = 0;
            cur_ind = compressed_read_coords[i];
            while (cur_ind < uncompressed_read_seq.size() && nucl(uncompressed_read_seq[cur_ind]) == compressed_read[i]) {
                count ++;
                cur_ind ++;
            }
            quantities[i] = count;
        }
        size_t cont_coords = 0; //minimapaln[0].seg_to.left;
        size_t read_coords = 0; //minimapaln[0].seg_from.left;
        read_coords = aln.read_start;
        size_t matches = 0;
        size_t mismatches = 0;
        size_t indels = 0;
        size_t complex_start = -1;
        size_t complex_fragment_finish = -1;
        size_t complex_id = -1;
        for (auto it = cigars.begin(); it != cigars.end(); ++it) {
            if ((*it).type == 'I') {
                read_coords += (*it).length;
                indels += (*it).length;
            } else if ((*it).type == 'D') {
                cont_coords += (*it).length;
//TODO do not forget add complex regions here
                indels += (*it).length;
            } else {
                size_t cur_complex_coord = -1;
                auto complex_regions_iter = lower_bound(current_contig.complex_regions.begin(),
                                                        current_contig.complex_regions.end(),
                                                        std::make_pair(cont_coords + aln.alignment_start, size_t(0)));
                if (complex_regions_iter !=  current_contig.complex_regions.end()) {
                    cur_complex_coord = complex_regions_iter->first;
                }
                std::vector<uint16_t> *block = nullptr;
                if (MATCH_EPS + MATCH_EPS < (*it).length) {
                    votes.blocks.emplace_back(cont_coords + aln.alignment_start + MATCH_EPS, std::vector<uint16_t>());
                    block = &votes.blocks.back().second;
                    block->reserve((*it).length - 2 * MATCH_EPS);
                }
                for (size_t i = MATCH_EPS; i + MATCH_EPS< (*it).length; i++) {
                    size_t coord = cont_coords + aln.alignment_start + i;
                    if (current_contig.sequence[coord] == nucl(compressed_read[read_coords + i])) {
                        block->push_back(uint16_t(quantities[read_coords + i]));
                        matches ++;
                    } else {
                        block->push_back(NO_VOTE);
                        mismatches ++;
                    }
//Only complete traversion of complex regions taken in account;
//                    if (current_contig.complex_regions.find(coord) != current_contig.complex_regions.end()) {
                    if (coord == cur_complex_coord) {
                        size_t complex_len = complex_regions_iter->second;
                        if (read_coords + complex_len < matchedLength(cigars)) {
                            complex_start = read_coords + i;
                            complex_fragment_finish = coord + complex_len;
                            complex_id = coord;
                        }
                        complex_regions_iter ++;
                        if (complex_regions_iter != current_contig.complex_regions.end())
                            cur_complex_coord = complex_regions_iter->first;
                    }
                    if (coord == complex_fragment_finish) {
                        votes.complex.emplace_back(complex_id, uncompressCoords(complex_start, read_coords + i, uncompressed_read_seq.str(), compressed_read_coords));
                        complex_fragment_finish = -1;
                    } else if (coord > complex_fragment_finish) {
                        logger.debug() << "Read " << aln.read_id << " missed fragment finish " << complex_fragment_finish <<std::endl;
                        complex_fragment_finish = -1;
                    }
                }
                read_coords += (*it).length;
                cont_coords += (*it).length;
            }
        }
        if (matches < mismatches * 3)
            logger.debug()<< "Too many mismatches in a read " << aln.read_id << " matches/MM: " << matches << "/" << mismatches <<std::endl;
        return votes;
    }

    static void applyVotes(ReadVotes &votes) {
        if (votes.contig == nullptr)
            return;
        ContigInfo &contig = *votes.contig;
        for (const auto &[first, block] : votes.blocks)
            for (size_t i = 0; i < block.size(); i++) {
                const size_t coord = first + i;
                if (block[i] == NO_VOTE || contig.quantity[coord] == 255 || contig.sum[coord] >= 60000)
                    continue;
                contig.quantity[coord]++;
                contig.sum[coord] += block[i];
                if (contig.amounts[coord][0] < ContigInfo::VOTES_STORED)
                    contig.amounts[coord][++contig.amounts[coord][0]] = block[i];
            }
        for (auto &[complex_id, s] : votes.complex)
            contig.complex_strings[complex_id].push_back(std::move(s));
    }

//    The thread count is explicit: it runs from the task of a single-threaded ReadLoader, which sets the default to 1.
//    Reads are taken in chunks: the chunk's votes are collected in parallel and then applied in read order.
    void processBatch(logging::Logger &logger, size_t threads, vector<string>& batch, vector<AlignmentInfo>& alignments){
        const size_t chunk = 64 * std::max<size_t>(threads, 1);
        std::vector<ReadVotes> votes;
        for (size_t from = 0; from < batch.size(); from += chunk) {
            const size_t to = std::min(batch.size(), from + chunk);
            votes.assign(to - from, ReadVotes());
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
            for (size_t i = from; i < to; i++)
                votes[i - from] = collectVotes(logger, batch[i], alignments[i]);
            for (ReadVotes &read_votes : votes)
                applyVotes(read_votes);
        }
    }

    vector<Contig> process(logging::Logger &logger, size_t threads, const io::Library &lib,
                           const std::experimental::filesystem::path &alignmens_file,
                           const std::unordered_map<std::string, std::vector<CompressedCut>> &cuts,
                           std::unordered_map<std::string, std::vector<size_t>> &uncompressed_cuts) {
        std::ifstream compressed_reads;
        std::ofstream corrected_contigs;
        compressed_reads.open(alignmens_file);
        logger.trace() << "Initialized\n";
        if (compressed_reads.eof()) {
            logger.info() << "NO ALIGNMENTS AVAILABLE!";
            exit(1);
        }
        AlignmentInfo cur_align = readAlignment(compressed_reads);
        string cur_compressed = cur_align.read_id;
        logger.info() << "Reading and processing initial reads from " << lib << "\n";
        size_t reads_count = 0;
        size_t aln_count = 1;
        vector<AlignmentInfo> align_batch;
        vector<string> contig_batch;
        bool alignments_over = compressed_reads.eof();
//        The alignments follow the order of the reads, so the reads, as they are, go in their order on one thread.
        io::ReadLoader::Task task = [&](size_t, Contig &read) {
            reads_count ++;
            if (reads_count % 1000 == 0) {
                logger.trace() << "Processed " << reads_count << " original reads " <<std::endl;
            }
//Some tools clip read names after whitespaces
            if (alignments_over || split(read.getInnerId())[0] != cur_compressed)
                return;
            const string seq = read.getSeq().str();
            align_batch.push_back(cur_align);
            contig_batch.push_back(seq);
//TODO:: appropriate logic for multiple alignment
            do {
                cur_align = readAlignment(compressed_reads);
                aln_count ++;
                if (aln_count % BATCH_SIZE == 0) {
                    logger.trace() << "Batch of size " <<BATCH_SIZE <<" created, processing" <<std::endl;
                    processBatch(logger, threads, contig_batch, align_batch);

                    logger.trace() << "Processed " << aln_count << " compressed mappings " <<std::endl;
                    contig_batch.resize(0);
                    align_batch.resize(0);
                    //exit(0);
                }

                if (cur_compressed == cur_align.read_id) {
                    align_batch.push_back(cur_align);
                    contig_batch.push_back(seq);
                }
            } while (cur_compressed == cur_align.read_id);
            cur_compressed = cur_align.read_id;
            alignments_over = compressed_reads.eof();
        };
        dbg::ReadLoader(logger, 1, CompressionParameters::None()).process(lib, task);
        if (!alignments_over)
            logger.info() << "Reads are over\n";
        processBatch(logger, threads, contig_batch, align_batch);
        logger.trace() << "Processed final batch of " << align_batch.size() << " compressed reads " <<std::endl;
        vector<Contig> res;
        logger.info() << "Uncompressing homopolymers in contigs" <<std::endl;
        const std::vector<CompressedCut> no_cuts;
        for (auto& contig: contigs){
            logger.trace() << "Generating consensus for contig " << contig.first <<std::endl;
            auto it = cuts.find(contig.first);
            std::vector<size_t> contig_cuts;
            res.emplace_back(Sequence(contig.second.GenerateConsensus(logger, it == cuts.end() ? no_cuts : it->second,
                                                                      contig_cuts)), contig.first);
            if (it != cuts.end())
                uncompressed_cuts[contig.first] = std::move(contig_cuts);
        }
        size_t total_zero_covered = 0;
        for (auto & contig: contigs) {
            total_zero_covered += contig.second.zero_covered;
        }
        logger.info() << "Total zero covered nucleotides: "  << total_zero_covered <<std::endl;
        return std::move(res);
    }
};


std::vector<Contig> Polish(logging::Logger &logger, size_t threads,
                                           const std::vector<Contig> &contigs,
                                           const std::experimental::filesystem::path &alignments,
                                           const io::Library &reads, size_t dicompress) {
    std::unordered_map<std::string, std::vector<size_t>> uncompressed_cuts;
    return Polish(logger, threads, contigs, alignments, reads, dicompress, {}, uncompressed_cuts);
}

std::vector<Contig> Polish(logging::Logger &logger, size_t threads, const std::vector<Contig> &contigs,
                           const std::experimental::filesystem::path &alignments, const io::Library &reads,
                           size_t dicompress, const std::unordered_map<std::string, std::vector<CompressedCut>> &cuts,
                           std::unordered_map<std::string, std::vector<size_t>> &uncompressed_cuts) {
    omp_set_num_threads(threads);
    AssemblyInfo assemblyInfo(logger, contigs, dicompress);
    return assemblyInfo.process(logger, threads, reads, alignments, cuts, uncompressed_cuts);
}

