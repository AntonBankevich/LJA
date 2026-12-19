#include "operation_index.hpp"

#include <zlib.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <experimental/filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <unordered_set>

namespace fs = std::experimental::filesystem;

namespace dot_viewer {
    namespace {
        /// Lines of a gzip (or plain) text file.
        class GzLines {
        public:
            explicit GzLines(const std::string &path) : file(gzopen(path.c_str(), "rb")), buf(1 << 20) {
                if (file == nullptr)
                    throw std::runtime_error("Can not open " + path);
                gzbuffer(file, 1 << 20);
            }

            ~GzLines() {
                gzclose(file);
            }

            GzLines(const GzLines &) = delete;
            GzLines &operator=(const GzLines &) = delete;

            bool next(std::string &line) {
                line.clear();
                while (true) {
                    if (pos == len) {
                        if (eof)
                            return !line.empty();
                        const int n = gzread(file, buf.data(), unsigned(buf.size()));
                        if (n < 0)
                            throw std::runtime_error("gzip read error");
                        if (n == 0) {
                            eof = true;
                            continue;
                        }
                        pos = 0;
                        len = size_t(n);
                    }
                    const char *start = buf.data() + pos;
                    const void *nl = std::memchr(start, '\n', len - pos);
                    if (nl != nullptr) {
                        const size_t take = static_cast<const char *>(nl) - start;
                        line.append(start, take);
                        pos += take + 1;
                        return true;
                    }
                    line.append(start, len - pos);
                    pos = len;
                }
            }

        private:
            gzFile file;
            std::vector<char> buf;
            size_t pos = 0;
            size_t len = 0;
            bool eof = false;
        };

        void SplitTabs(const std::string &line, std::vector<std::string_view> &fields) {
            fields.clear();
            size_t start = 0;
            while (true) {
                const size_t tab = line.find('\t', start);
                if (tab == std::string::npos) {
                    fields.emplace_back(line.data() + start, line.size() - start);
                    return;
                }
                fields.emplace_back(line.data() + start, tab - start);
                start = tab + 1;
            }
        }

//        A comma-separated list, "-" when empty.
        std::vector<std::string_view> SplitList(std::string_view s) {
            std::vector<std::string_view> res;
            if (s == "-" || s.empty())
                return res;
            size_t start = 0;
            while (true) {
                const size_t comma = s.find(',', start);
                if (comma == std::string_view::npos) {
                    res.push_back(s.substr(start));
                    return res;
                }
                res.push_back(s.substr(start, comma - start));
                start = comma + 1;
            }
        }

        long long ToInt(std::string_view s) {
            return std::strtoll(std::string(s).c_str(), nullptr, 10);
        }

        int32_t ToId(std::string_view s) {
            return int32_t(ToInt(s));
        }

//        "<vid>.<eid>"
        uint64_t EdgeKey(std::string_view s, int32_t *eid = nullptr) {
            const size_t dot = s.rfind('.');
            const int32_t v = ToId(s.substr(0, dot));
            const int32_t e = dot == std::string_view::npos ? 0 : ToId(s.substr(dot + 1));
            if (eid != nullptr)
                *eid = e;
            return (uint64_t(uint32_t(v)) << 32) | uint32_t(e);
        }

//        The vertex ids an OP record removes, by the guarantees of its kind (see OperationIndex).
        std::vector<int32_t> RemovedIds(const std::vector<std::string_view> &f) {
            std::vector<int32_t> res;
            if (f.size() < 4)
                return res;
            const std::string_view kind = f[2];
            if (kind == "replace" && f.size() > 5) {
                std::unordered_set<int32_t> kept;
                for (std::string_view v : SplitList(f[5]))
                    kept.insert(ToId(v));
                for (std::string_view v : SplitList(f[3]))
                    if (!kept.count(ToId(v)))
                        res.push_back(ToId(v));
            } else if (kind == "resolve" || kind == "cut") {
                res.push_back(ToId(f[3]));
            } else if (kind == "mergeToEdge") {
                const std::vector<std::string_view> path = SplitList(f[3]);
                for (size_t i = 1; i + 1 < path.size(); i++)
                    res.push_back(ToId(path[i]));
            }
            return res;
        }

        EventKind KindOf(std::string_view kind) {
            if (kind == "replace")
                return EventKind::Replace;
            if (kind == "resolve")
                return EventKind::Resolve;
            if (kind == "cut")
                return EventKind::Cut;
            return EventKind::Other;
        }

        constexpr Idx PENDING = 0xfffffffcu;
    }

    const char *eventKindName(EventKind kind) {
        switch (kind) {
            case EventKind::Replace: return "merge";
            case EventKind::Resolve: return "resolve";
            case EventKind::Cut: return "cut";
            case EventKind::Delete: return "delete";
            case EventKind::Other: return "other";
            case EventKind::Auto: return "auto";
        }
        return "?";
    }

//    Stored texts: a 4-byte header (length; the top bit set if encoded), then the bytes. An encoded text is a sequence
//    of items:
//      LITERAL (0x01), varint length, bytes;
//      TOKEN (0x80 | flags) for "[-]contig[a:b(-c)]->target[x,y]": varint contig id, varint a, varint b - a (or b),
//      [varint c], [varint target length, target], varint x, varint y - x (or y).
//    Every number is canonical decimal (no leading zeros), so the text is rebuilt exactly.
    namespace {
        constexpr unsigned char LITERAL = 0x01;
        constexpr unsigned char TOKEN = 0x80;
        constexpr unsigned char TOKEN_RC = 1;           // "-" before the contig
        constexpr unsigned char TOKEN_THIRD = 2;        // a:b-c
        constexpr unsigned char TOKEN_SAME_TARGET = 4;  // the target of the previous token
        constexpr unsigned char TOKEN_NEWLINE = 8;      // preceded by the escaped line break "\n" (two characters)
        constexpr unsigned char TOKEN_B_RAW = 16;       // b < a: b itself, not b - a
        constexpr unsigned char TOKEN_Y_RAW = 32;       // y < x: y itself
        constexpr uint32_t ENCODED = 0x80000000u;

        void PutVarint(std::string &out, uint64_t v) {
            while (v >= 0x80) {
                out += char((v & 0x7f) | 0x80);
                v >>= 7;
            }
            out += char(v);
        }

        uint64_t GetVarint(const char *data, size_t &i) {
            uint64_t v = 0;
            for (int shift = 0;; shift += 7) {
                const unsigned char b = static_cast<unsigned char>(data[i++]);
                v |= uint64_t(b & 0x7f) << shift;
                if (!(b & 0x80))
                    return v;
            }
        }

//        A canonical decimal number at s[i...] (no leading zeros, at most 18 digits); advances i.
        bool CanonicalNumber(const std::string &s, size_t &i, uint64_t &value) {
            const size_t start = i;
            value = 0;
            while (i < s.size() && i - start < 19 && std::isdigit(static_cast<unsigned char>(s[i])))
                value = value * 10 + uint64_t(s[i++] - '0');
            const size_t len = i - start;
            return len > 0 && len <= 18 && (len == 1 || s[start] != '0');
        }

        bool Delimiter(char c) {
            return c == '[' || c == ']' || c == '\\' || std::isspace(static_cast<unsigned char>(c));
        }
    }

    uint32_t OperationIndex::TextArena::contigId(const char *name, size_t length) {
        std::string key(name, length);
        auto it = contig_ids.find(key);
        if (it != contig_ids.end())
            return it->second;
        const uint32_t id = uint32_t(contig_names.size());
        contig_names.push_back(std::move(key));
        contig_ids.emplace(contig_names.back(), id);
        return id;
    }

    bool OperationIndex::TextArena::encode(const std::string &s, std::string &out) {
        out.clear();
        if (s.find("]->") == std::string::npos)
            return false;
        size_t cursor = 0;      // start of the text not written yet
        std::string_view previous_target;
        bool any = false;
        auto literal = [&](size_t from, size_t to) {
            if (to <= from)
                return;
            out += char(LITERAL);
            PutVarint(out, to - from);
            out.append(s, from, to - from);
        };
        for (size_t open = s.find('['); open != std::string::npos; open = s.find('[', open + 1)) {
//            The contig: back from '[' to a delimiter, the escaped line break or the end of the previous token.
            size_t start = open;
            while (start > cursor && !Delimiter(s[start - 1]) &&
                   !(s[start - 1] == 'n' && start - 1 > cursor && s[start - 2] == '\\'))
                start--;
            const bool rc = start < open && s[start] == '-' && start + 1 < open;
            const size_t name = rc ? start + 1 : start;
            if (name >= open)
                continue;
            size_t i = open + 1;
            uint64_t a = 0, b = 0, c = 0, x = 0, y = 0;
            if (!CanonicalNumber(s, i, a) || i >= s.size() || s[i++] != ':' || !CanonicalNumber(s, i, b))
                continue;
            bool third = false;
            if (i < s.size() && s[i] == '-') {
                size_t j = i + 1;
                if (CanonicalNumber(s, j, c)) {
                    third = true;
                    i = j;
                } else {
                    continue;
                }
            }
            if (s.compare(i, 3, "]->") != 0)
                continue;
            i += 3;
            const size_t target = i;
            while (i < s.size() && !Delimiter(s[i]))
                i++;
            if (i == target || i >= s.size() || s[i] != '[')
                continue;
            const std::string_view target_name(s.data() + target, i - target);
            i++;
            if (!CanonicalNumber(s, i, x) || i >= s.size() || s[i++] != ',' || !CanonicalNumber(s, i, y) ||
                i >= s.size() || s[i] != ']')
                continue;
            i++;
//            A token [start, i): the text before it is a literal, an escaped line break right before it a flag.
            unsigned char flags = TOKEN;
            size_t literal_end = start;
            if (literal_end >= cursor + 2 && s[literal_end - 2] == '\\' && s[literal_end - 1] == 'n') {
                flags |= TOKEN_NEWLINE;
                literal_end -= 2;
            }
            literal(cursor, literal_end);
            if (rc)
                flags |= TOKEN_RC;
            if (third)
                flags |= TOKEN_THIRD;
            const bool same = any && target_name == previous_target;
            if (same)
                flags |= TOKEN_SAME_TARGET;
            if (b < a)
                flags |= TOKEN_B_RAW;
            if (y < x)
                flags |= TOKEN_Y_RAW;
            out += char(flags);
            PutVarint(out, contigId(s.data() + name, open - name));
            PutVarint(out, a);
            PutVarint(out, b < a ? b : b - a);
            if (third)
                PutVarint(out, c);
            if (!same) {
                PutVarint(out, target_name.size());
                out.append(target_name.data(), target_name.size());
            }
            PutVarint(out, x);
            PutVarint(out, y < x ? y : y - x);
            previous_target = target_name;
            any = true;
            cursor = i;
            open = i - 1;
        }
        if (!any)
            return false;
        literal(cursor, s.size());
        return true;
    }

    std::string OperationIndex::TextArena::decode(const char *data, size_t n) const {
        std::string res;
        std::string_view previous_target;
        size_t i = 0;
        while (i < n) {
            const unsigned char item = static_cast<unsigned char>(data[i++]);
            if (item == LITERAL) {
                const size_t len = GetVarint(data, i);
                res.append(data + i, len);
                i += len;
                continue;
            }
            if (item & TOKEN_NEWLINE)
                res += "\\n";
            if (item & TOKEN_RC)
                res += '-';
            res += contig_names[GetVarint(data, i)];
            const uint64_t a = GetVarint(data, i), b = GetVarint(data, i);
            res += '[';
            res += std::to_string(a);
            res += ':';
            res += std::to_string(item & TOKEN_B_RAW ? b : a + b);
            if (item & TOKEN_THIRD) {
                res += '-';
                res += std::to_string(GetVarint(data, i));
            }
            res += "]->";
            if (!(item & TOKEN_SAME_TARGET)) {
                const size_t len = GetVarint(data, i);
                previous_target = std::string_view(data + i, len);
                i += len;
            }
            res.append(previous_target.data(), previous_target.size());
            const uint64_t x = GetVarint(data, i), y = GetVarint(data, i);
            res += '[';
            res += std::to_string(x);
            res += ',';
            res += std::to_string(item & TOKEN_Y_RAW ? y : x + y);
            res += ']';
        }
        return res;
    }

    uint64_t OperationIndex::TextArena::add(const std::string &s) {
        text_bytes += s.size();
        std::string encoded;
        const bool is_encoded = encode(s, encoded);
        const std::string &stored = is_encoded ? encoded : s;
        const size_t need = stored.size() + 4;
        if (chunks.empty() || chunks.back().size() + need > std::max(CHUNK, need)) {
            chunks.emplace_back();
            chunks.back().reserve(std::max(CHUNK, need));
        }
        std::string &c = chunks.back();
        const uint64_t offset = (uint64_t(chunks.size() - 1) << 32) | c.size();
        const uint32_t n = uint32_t(stored.size()) | (is_encoded ? ENCODED : 0);
        c.append(reinterpret_cast<const char *>(&n), 4);
        c.append(stored);
        if (check_round_trip && is_encoded && decode(encoded.data(), encoded.size()) != s)
            round_trip_errors++;
        return offset;
    }

    std::string OperationIndex::TextArena::get(uint64_t offset) const {
        const std::string &c = chunks[offset >> 32];
        const size_t pos = offset & 0xffffffffu;
        uint32_t n = 0;
        std::memcpy(&n, c.data() + pos, 4);
        if (n & ENCODED)
            return decode(c.data() + pos + 4, n & ~ENCODED);
        return c.substr(pos + 4, n);
    }

//    Encoding is deterministic, so two texts are equal iff their stored forms are.
    bool OperationIndex::TextArena::equals(uint64_t offset, const std::string &s) {
        const std::string &c = chunks[offset >> 32];
        const size_t pos = offset & 0xffffffffu;
        uint32_t n = 0;
        std::memcpy(&n, c.data() + pos, 4);
        std::string encoded;
        const bool is_encoded = encode(s, encoded);
        const std::string &stored = is_encoded ? encoded : s;
        return (n & ENCODED ? true : false) == is_encoded && (n & ~ENCODED) == stored.size() &&
               c.compare(pos + 4, stored.size(), stored) == 0;
    }

    size_t OperationIndex::TextArena::bytes() const {
        size_t res = 0;
        for (const std::string &c : chunks)
            res += c.size();
        return res;
    }

//    Replays the log part by part, assigning every record to an event (see the class comment of OperationIndex).
    class OperationIndex::Builder {
    public:
        explicit Builder(OperationIndex &ix) : ix(ix) {}

        void run(const std::vector<std::string> &log_dirs) {
            struct PartFiles {
                std::string name, stage, dump, ops;
                size_t dump_vertices;
            };
            std::vector<PartFiles> files;
            for (const std::string &dir : log_dirs) {
                std::ifstream is(fs::path(dir) / "index.tsv");
                if (!is)
                    throw std::runtime_error("No index.tsv in " + dir);
                const std::string stage = fs::path(dir).parent_path().filename().string();
                std::string line;
                std::getline(is, line);
                while (std::getline(is, line)) {
                    if (line.empty())
                        continue;
                    std::vector<std::string_view> f;
                    SplitTabs(line, f);
                    const std::string name(f[0]);
                    const std::string dump = (fs::path(dir) / (name + ".dump.gz")).string();
                    if (!fs::exists(dump))
                        continue;  // a part being written
                    files.push_back({name, stage, dump, (fs::path(dir) / (name + ".ops.gz")).string(),
                                     f.size() > 1 ? size_t(ToInt(f[1])) : 0});
                }
            }
            if (files.empty())
                throw std::runtime_error("The operation log has no parts");
            for (size_t q = 0; q < files.size(); q++) {
                const auto start = std::chrono::steady_clock::now();
                part = uint32_t(q);
                LogPart lp;
                lp.name = files[q].name;
                lp.stage = files[q].stage;
                lp.dump_vertices = files[q].dump_vertices;
                ix.parts_.push_back(lp);
//                Differences found in the dump are events of the previous part.
                readDump(files[q].dump, q == 0);
                if (q > 0)
                    ix.parts_[q - 1].end_event = Idx(ix.events_.size());
                ix.parts_[q].first_event = Idx(ix.events_.size());
                pending_extensions.clear();
                unresolved_extensions.clear();
                hanging_of.clear();
                if (fs::exists(files[q].ops))
                    readOps(files[q].ops);
                flushPlainAdds();
                ix.parts_[q].end_event = Idx(ix.events_.size());
                const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                std::cerr << "Indexed part " << files[q].stage << "/" << files[q].name << ": "
                          << ix.parts_[q].end_event - ix.parts_[q].first_event << " events, "
                          << ix.vertices_.size() << " vertices so far (" << secs << "s)" << std::endl;
            }
            finish();
        }

    private:
        OperationIndex &ix;
        uint32_t part = 0;
        std::unordered_map<uint64_t, Idx> edge_by_key;
        std::vector<std::vector<Idx>> incident;
        std::vector<Idx> alive_vertices, alive_edges;
        std::vector<uint64_t> last_vtext, last_etext;
        std::vector<Version> vv, ev;
        std::vector<Idx> pending_v, pending_e;
        std::map<std::string, size_t> counters;
//        Vertices the current part's ops delete outside of complex operations (DV without an OP removing them).
        std::unordered_set<int32_t> deleted_only;
//        Multiplexing groups being formed: per alive core (both strands), the neighbour extensions logged for it (replace
//        events keeping it); per hanging vertex left by a resolve, that resolve.
        std::unordered_map<Idx, std::vector<Idx>> pending_extensions;
        std::unordered_set<Idx> unresolved_extensions;  // the events listed in pending_extensions
        std::unordered_map<Idx, Idx> hanging_of;

        bool alive(const VertexRec &v) const {return v.created != NEVER && v.removed == NO_EVENT;}
        bool alive(const EdgeRec &e) const {return e.created != NEVER && e.removed == NO_EVENT;}

        Idx newEvent(EventKind kind, int64_t seq, uint32_t event_part) {
            const Idx e = Idx(ix.events_.size());
            ix.events_.push_back({seq, event_part, e, kind});
            return e;
        }

        Idx findAlive(int32_t id) const {
            const Idx v = ix.findVertex(id);
            return v != NO_EVENT && alive(ix.vertices_[v]) ? v : NO_EVENT;
        }

        static std::string vertexText(const std::vector<std::string_view> &f) {
            std::string res(f.size() > 3 ? f[3] : std::string_view());
            res += '\t';
            if (f.size() > 4)
                res += f[4];
            res += '\t';
            if (f.size() > 5)
                res += f[5];
            return res;
        }

//        Label, colour and (in logs written since 2026-12-15) tooltip.
        static std::string edgeText(const std::vector<std::string_view> &f) {
            std::string res(f.size() > 6 ? f[6] : std::string_view());
            res += '\t';
            if (f.size() > 7)
                res += f[7];
            res += '\t';
            if (f.size() > 8)
                res += f[8];
            return res;
        }

        Idx addVertex(const std::vector<std::string_view> &f, Idx created) {
            const int32_t id = ToId(f[1]);
            const Idx v = Idx(ix.vertices_.size());
            ix.vertices_.push_back({id, uint32_t(ToInt(f[2])), created, NO_EVENT, 0});
            ix.vertex_by_id[id] = v;
            incident.emplace_back();
            const uint64_t text = ix.texts.add(vertexText(f));
            last_vtext.push_back(text);
            vv.push_back({v, part, text});
            alive_vertices.push_back(v);
            return v;
        }

        Idx addEdge(const std::vector<std::string_view> &f, Idx created) {
            const Idx s = findAlive(ToId(f[3])), t = findAlive(ToId(f[4]));
            if (s == NO_EVENT || t == NO_EVENT) {
                counters["edge records with an end that is not in the graph (skipped)"]++;
                return NO_EVENT;
            }
            int32_t eid = 0;
            const uint64_t key = EdgeKey(f[1], &eid);
            const Idx e = Idx(ix.edges_.size());
            EdgeRec rec{s, t, eid, created, NO_EVENT, {'-', '-'}};
            if (f[5].size() > 0)
                rec.type[0] = f[5][0];
            if (f[5].size() > 1)
                rec.type[1] = f[5][1];
            ix.edges_.push_back(rec);
            auto it = edge_by_key.find(key);
            if (it != edge_by_key.end() && alive(ix.edges_[it->second]))
                counters["edge records with the id of an alive edge"]++;
            edge_by_key[key] = e;
            incident[s].push_back(e);
            if (t != s)
                incident[t].push_back(e);
            const uint64_t text = ix.texts.add(edgeText(f));
            last_etext.push_back(text);
            ev.push_back({e, part, text});
            alive_edges.push_back(e);
            return e;
        }

        void removeEdge(Idx e, Idx event) {
            ix.edges_[e].removed = event;
        }

//        Removes v and the edges still incident to it; the edges just added (of the operation not yet logged) stay.
        void removeVertex(Idx v, Idx event, bool by_mirror = false) {
            ix.vertices_[v].removed = event;
            if (by_mirror)
                ix.vertices_[v].sides |= REMOVED_BY_MIRROR;
            auto pending = pending_extensions.find(v);
            if (pending != pending_extensions.end()) {
                for (Idx x : pending->second)
                    unresolved_extensions.erase(x);
                pending_extensions.erase(pending);
            }
            for (Idx e : incident[v]) {
                EdgeRec &rec = ix.edges_[e];
                if (!alive(rec))
                    continue;
                if (rec.created == PENDING) {
                    counters["new edges incident to a vertex the same operation removes"]++;
                    continue;
                }
                removeEdge(e, event);
            }
        }

//        v and its reverse complement (if alive and different) removed by one Delete event.
        void deleteVertex(Idx v) {
            const Idx e = newEvent(EventKind::Delete, -1, part);
            removeVertex(v, e);
            const Idx rc = findAlive(-ix.vertices_[v].id);
            if (rc != NO_EVENT && rc != v)
                removeVertex(rc, e, true);
        }

//        Adds that no operation claimed: an Auto event of the current part.
        void flushPlainAdds() {
            if (pending_v.empty() && pending_e.empty())
                return;
            counters["vertices added without an operation"] += pending_v.size();
            counters["edges added without an operation"] += pending_e.size();
            const Idx e = newEvent(EventKind::Auto, -1, part);
            for (Idx v : pending_v)
                ix.vertices_[v].created = e;
            for (Idx x : pending_e)
                ix.edges_[x].created = e;
            pending_v.clear();
            pending_e.clear();
        }

        void readDump(const std::string &path, bool first) {
            GzLines lines(path);
            std::string line;
            std::vector<std::string_view> f;
            std::vector<bool> seen_v(ix.vertices_.size(), false), seen_e(ix.edges_.size(), false);
            std::vector<Idx> appeared_v, appeared_e;
            Idx fix = NO_EVENT;
//            Differences with the replayed graph: an Auto event of the previous part.
            auto fixEvent = [&]() {
                if (fix == NO_EVENT)
                    fix = newEvent(EventKind::Auto, -1, part - 1);
                return fix;
            };
            while (lines.next(line)) {
                SplitTabs(line, f);
                if (f[0] == "V" && f.size() >= 3) {
                    const int32_t id = ToId(f[1]);
                    Idx v = ix.findVertex(id);
                    if (v == NO_EVENT) {
                        if (!first)
                            counters["dump vertices the replay did not have (added)"]++;
                        v = addVertex(f, first ? INITIAL : fixEvent());
                        if (v >= seen_v.size())
                            seen_v.resize(v + 1, false);
                        seen_v[v] = true;
                        continue;
                    }
                    if (!alive(ix.vertices_[v])) {
                        counters["dump vertices the replay had removed (ignored)"]++;
                        continue;
                    }
                    seen_v[v] = true;
                    const std::string text = vertexText(f);
                    if (!ix.texts.equals(last_vtext[v], text)) {
                        last_vtext[v] = ix.texts.add(text);
                        vv.push_back({v, part, last_vtext[v]});
                    }
                } else if (f[0] == "E" && f.size() >= 6) {
                    const uint64_t key = EdgeKey(f[1]);
                    auto it = edge_by_key.find(key);
                    if (it == edge_by_key.end() || !alive(ix.edges_[it->second])) {
                        if (!first)
                            counters["dump edges the replay did not have (added)"]++;
                        const Idx e = addEdge(f, first ? INITIAL : fixEvent());
                        if (e != NO_EVENT) {
                            if (e >= seen_e.size())
                                seen_e.resize(e + 1, false);
                            seen_e[e] = true;
                        }
                        continue;
                    }
                    const Idx e = it->second;
                    seen_e[e] = true;
                    const std::string text = edgeText(f);
                    if (!ix.texts.equals(last_etext[e], text)) {
                        last_etext[e] = ix.texts.add(text);
                        ev.push_back({e, part, last_etext[e]});
                    }
                }
            }
//            Alive in the replay but not in the dump: removed by the fix event.
            std::vector<Idx> still_v, still_e;
            for (Idx e : alive_edges) {
                if (!alive(ix.edges_[e]))
                    continue;
                if (e < seen_e.size() && seen_e[e]) {
                    still_e.push_back(e);
                } else {
                    counters["replayed edges missing from the dump (removed)"]++;
                    removeEdge(e, fixEvent());
                }
            }
            for (Idx v : alive_vertices) {
                if (!alive(ix.vertices_[v]))
                    continue;
                if (v < seen_v.size() && seen_v[v]) {
                    still_v.push_back(v);
                } else {
                    counters["replayed vertices missing from the dump (removed)"]++;
                    removeVertex(v, fixEvent());
                }
            }
            alive_vertices.swap(still_v);
            alive_edges.swap(still_e);
        }

//        The ids the part's DV records delete that no OP record removes.
        void prescan(const std::string &path) {
            deleted_only.clear();
            std::unordered_set<int32_t> by_op;
            GzLines lines(path);
            std::string line;
            std::vector<std::string_view> f;
            while (lines.next(line)) {
                if (line.size() < 3 || (line[0] != 'O' && line[0] != 'D') || line[1] == 'E')
                    continue;
                SplitTabs(line, f);
                if (f[0] == "DV" && f.size() > 1) {
                    deleted_only.insert(ToId(f[1]));
                } else if (f[0] == "OP") {
                    for (int32_t id : RemovedIds(f))
                        by_op.insert(id);
                }
            }
            for (int32_t id : by_op)
                deleted_only.erase(id);
        }

        void readOps(const std::string &path) {
            prescan(path);
            GzLines lines(path);
            std::string line;
            std::vector<std::string_view> f;
            while (lines.next(line)) {
                SplitTabs(line, f);
                if (f[0] == "V" && f.size() >= 3) {
                    if (ix.findVertex(ToId(f[1])) != NO_EVENT) {
                        counters["vertex records with a used id (skipped)"]++;
                        continue;
                    }
                    pending_v.push_back(addVertex(f, PENDING));
                } else if (f[0] == "E" && f.size() >= 6) {
                    const Idx e = addEdge(f, PENDING);
                    if (e != NO_EVENT)
                        pending_e.push_back(e);
                } else if (f[0] == "DE" && f.size() >= 2) {
                    onDeleteEdge(f[1]);
                } else if (f[0] == "DV" && f.size() >= 2) {
                    flushPlainAdds();
                    const Idx v = ix.findVertex(ToId(f[1]));
                    if (v == NO_EVENT) {
                        counters["deleted vertices never added"]++;
                    } else if (alive(ix.vertices_[v])) {
                        deleteVertex(v);
                    }
                } else if (f[0] == "OP" && f.size() >= 3) {
                    onOperation(f);
                }
            }
        }

        void onDeleteEdge(std::string_view id) {
            auto it = edge_by_key.find(EdgeKey(id));
            if (it == edge_by_key.end()) {
                counters["deleted edges never added"]++;
                return;
            }
            const Idx e = it->second;
            EdgeRec &rec = ix.edges_[e];
            if (!alive(rec))
                return;  // removed with its operation already
            if (rec.created == PENDING) {
//                Added and deleted before the operation was logged: never part of the graph between events.
                rec.created = rec.removed = NEVER;
                pending_e.erase(std::find(pending_e.begin(), pending_e.end(), e));
                return;
            }
//            Cleaning isolates the vertices it deletes: the edge goes with one of its ends.
            for (Idx x : {rec.start, rec.finish})
                if (deleted_only.count(ix.vertices_[x].id) && alive(ix.vertices_[x])) {
                    deleteVertex(x);
                    return;
                }
            counters["deleted edges with no deleted end (Auto events)"]++;
            removeEdge(e, newEvent(EventKind::Auto, -1, part));
        }

        void onOperation(const std::vector<std::string_view> &f) {
            const std::string_view kind = f[2];
            std::vector<Idx> removed;
            bool some_dead = false;
            for (int32_t id : RemovedIds(f)) {
                const Idx v = ix.findVertex(id);
                if (v == NO_EVENT) {
                    counters["operations removing unknown vertices"]++;
                    continue;
                }
                if (alive(ix.vertices_[v]))
                    removed.push_back(v);
                else
                    some_dead = true;
            }
            std::vector<Idx> removed_edges;
            if ((kind == "supre" || kind == "split") && f.size() > 3) {
                auto it = edge_by_key.find(EdgeKey(f[3]));
                if (it != edge_by_key.end() && alive(ix.edges_[it->second]))
                    removed_edges.push_back(it->second);
            } else if (kind == "tips" && f.size() > 5) {
                for (size_t i : {size_t(4), size_t(5)}) {
                    auto it = edge_by_key.find(EdgeKey(f[i]));
                    if (it == edge_by_key.end())
                        continue;
                    const Idx x = i == 4 ? ix.edges_[it->second].finish : ix.edges_[it->second].start;
                    if (alive(ix.vertices_[x]))
                        removed.push_back(x);
                }
            }
            if (removed.empty() && removed_edges.empty()) {
//                The rc mirror of an operation already applied: its records belong to that event.
                Idx owner = NO_EVENT;
                if (some_dead) {
                    for (int32_t id : RemovedIds(f)) {
                        const Idx v = ix.findVertex(id);
                        if (v != NO_EVENT && isEvent(ix.vertices_[v].removed)) {
                            owner = ix.vertices_[v].removed;
                            break;
                        }
                    }
                }
//                The owner is exact (the event that removed these vertices); with parallel operations (CHM13, 64
//                threads) other operations may be logged between an operation and its mirror.
                if (owner != NO_EVENT) {
                    if (owner + 64 < ix.events_.size())
                        counters["rc mirrors logged more than 64 events after their operation (info)"]++;
                    for (Idx v : pending_v) {
                        ix.vertices_[v].created = owner;
                        ix.vertices_[v].sides |= CREATED_BY_MIRROR;
                    }
                    for (Idx e : pending_e)
                        ix.edges_[e].created = owner;
                    pending_v.clear();
                    pending_e.clear();
                    return;
                }
                counters["operations removing nothing alive"]++;
            } else if (some_dead) {
                counters["operations removing some vertices already removed"]++;
            }
            const Idx event = newEvent(KindOf(kind), ToInt(f[1]), part);
            formGroups(f, removed, event);
//            Both strands go with one event: the mirror record then finds them removed.
            std::vector<Idx> mirrored;
            for (Idx v : removed) {
                const Idx rc = findAlive(-ix.vertices_[v].id);
                if (rc != NO_EVENT && std::find(removed.begin(), removed.end(), rc) == removed.end() &&
                    std::find(mirrored.begin(), mirrored.end(), rc) == mirrored.end())
                    mirrored.push_back(rc);
            }
            for (Idx v : removed)
                removeVertex(v, event);
            for (Idx v : mirrored)
                removeVertex(v, event, true);
            for (Idx e : removed_edges)
                removeEdge(e, event);
//            New vertices come with both strands before the operation's record: the strands it does not list as new
//            are the mirror's.
            std::unordered_set<int32_t> own_new;
            const bool lists_new = OwnNewIds(f, own_new);
            for (Idx v : pending_v) {
                ix.vertices_[v].created = event;
                if (lists_new && !own_new.count(ix.vertices_[v].id))
                    ix.vertices_[v].sides |= CREATED_BY_MIRROR;
            }
            for (Idx e : pending_e)
                ix.edges_[e].created = event;
            pending_v.clear();
            pending_e.clear();
        }

//        The vertex ids an OP record lists as its new vertices (replace: the new path, resolve: the copies, cut: the new
//        vertex); false for kinds that list none.
        static bool OwnNewIds(const std::vector<std::string_view> &f, std::unordered_set<int32_t> &ids) {
            const std::string_view kind = f[2];
            if (kind == "replace" && f.size() > 5) {
                for (std::string_view v : SplitList(f[5]))
                    ids.insert(ToId(v));
                return true;
            }
            if ((kind == "resolve" || kind == "cut") && f.size() > 4) {
                for (std::string_view item : SplitList(f[4]))
                    ids.insert(ToId(item.substr(0, item.find(':'))));
                return true;
            }
            return false;
        }

//        Multiplexing groups, a union-find over events_[].group (the root is the group's latest event).
        Idx findGroup(Idx e) {
            Idx root = e;
            while (ix.events_[root].group != root)
                root = ix.events_[root].group;
            while (ix.events_[e].group != root) {
                const Idx next = ix.events_[e].group;
                ix.events_[e].group = root;
                e = next;
            }
            return root;
        }

        void uniteGroups(Idx a, Idx b) {
            a = findGroup(a);
            b = findGroup(b);
            if (a == b || ix.events_[a].part != ix.events_[b].part)
                return;
            if (a < b)
                std::swap(a, b);
            ix.events_[b].group = a;
        }

//        Multiplexing groups (called before the event's removals): a replace keeping exactly one vertex (an extension of a
//        neighbour towards it) waits for that vertex's resolve; the resolve takes the waiting extensions and notes its
//        hanging vertices, whose cuts then join it. Cores multiplexed together interleave: an extension may extend a
//        vertex that an extension towards another core, not resolved yet, created; their groups become one. Groups
//        never cross parts.
        void formGroups(const std::vector<std::string_view> &f, const std::vector<Idx> &removed, Idx event) {
            const std::string_view kind = f[2];
            if (kind == "replace" && f.size() > 5 && !removed.empty()) {
                std::unordered_set<int32_t> old_ids;
                for (std::string_view v : SplitList(f[3]))
                    old_ids.insert(ToId(v));
                Idx kept = NO_EVENT;
                size_t count = 0;
                for (std::string_view v : SplitList(f[5]))
                    if (old_ids.count(ToId(v))) {
                        count++;
                        kept = findAlive(ToId(v));
                    }
                if (count == 1 && kept != NO_EVENT) {
                    pending_extensions[kept].push_back(event);
                    for (Idx x : removed)
                        if (unresolved_extensions.count(ix.vertices_[x].created))
                            uniteGroups(event, ix.vertices_[x].created);
                    unresolved_extensions.insert(event);
                }
            } else if (kind == "resolve" && removed.size() == 1) {
                const Idx core = removed[0];
                for (Idx side : {core, findAlive(-ix.vertices_[core].id)}) {
                    auto it = side == NO_EVENT ? pending_extensions.end() : pending_extensions.find(side);
                    if (it == pending_extensions.end())
                        continue;
                    for (Idx x : it->second) {
                        uniteGroups(event, x);
                        unresolved_extensions.erase(x);
                    }
                    pending_extensions.erase(it);
                }
                if (f.size() > 6)
                    for (std::string_view item : SplitList(f[6])) {
                        const int32_t id = ToId(item.substr(0, item.find(':')));
                        for (Idx h : {findAlive(id), findAlive(-id)})
                            if (h != NO_EVENT)
                                hanging_of[h] = event;
                    }
            } else if (kind == "cut" && !removed.empty()) {
                auto it = hanging_of.find(removed[0]);
                if (it != hanging_of.end())
                    uniteGroups(event, it->second);
                if (it != hanging_of.end())
                    hanging_of.erase(it);
            }
        }

        template<class Rec>
        static void ByEvent(const std::vector<Rec> &recs, size_t events, Idx Rec::*field,
                            std::vector<uint64_t> &offsets, std::vector<Idx> &list) {
            offsets.assign(events + 1, 0);
            for (const Rec &r : recs)
                if (isEvent(r.*field))
                    offsets[r.*field + 1]++;
            for (size_t i = 0; i < events; i++)
                offsets[i + 1] += offsets[i];
            list.assign(offsets[events], 0);
            std::vector<uint64_t> fill(offsets.begin(), offsets.end() - 1);
            for (size_t i = 0; i < recs.size(); i++)
                if (isEvent(recs[i].*field))
                    list[fill[recs[i].*field]++] = Idx(i);
        }

        static void SortVersions(std::vector<Version> &versions, size_t items, std::vector<Version> &sorted,
                                 std::vector<uint64_t> &offsets) {
            offsets.assign(items + 1, 0);
            for (const Version &v : versions)
                offsets[v.item + 1]++;
            for (size_t i = 0; i < items; i++)
                offsets[i + 1] += offsets[i];
            sorted.resize(versions.size());
            std::vector<uint64_t> fill(offsets.begin(), offsets.end() - 1);
//            Versions were appended in part order, so each item's stay sorted by part.
            for (const Version &v : versions)
                sorted[fill[v.item]++] = v;
            std::vector<Version>().swap(versions);
        }

        void finish() {
            flushPlainAdds();
            for (LogPart &p : ix.parts_)
                for (Idx e = p.first_event; e < p.end_event; e++)
                    if (ix.events_[e].kind != EventKind::Auto)
                        p.user_events++;
            const size_t n = ix.vertices_.size();
            ix.incident_offsets_.assign(n + 1, 0);
            for (size_t v = 0; v < n; v++)
                ix.incident_offsets_[v + 1] = ix.incident_offsets_[v] + incident[v].size();
            ix.incident_.reserve(ix.incident_offsets_[n]);
            for (size_t v = 0; v < n; v++) {
                ix.incident_.insert(ix.incident_.end(), incident[v].begin(), incident[v].end());
                std::vector<Idx>().swap(incident[v]);
            }
            const size_t m = ix.events_.size();
            ByEvent(ix.vertices_, m, &VertexRec::removed, ix.removed_offsets, ix.removed_list);
            ByEvent(ix.vertices_, m, &VertexRec::created, ix.created_v_offsets, ix.created_v_list);
            ByEvent(ix.edges_, m, &EdgeRec::created, ix.created_e_offsets, ix.created_e_list);
            for (Idx e = 0; e < m; e++)
                ix.events_[e].group = findGroup(e);
            for (Idx e = 0; e < m; e++)
                if (ix.events_[e].group != e)
                    ix.groups_[ix.events_[e].group].push_back(e);
            size_t largest = 0;
            for (auto &g : ix.groups_) {
                g.second.push_back(g.first);
                std::sort(g.second.begin(), g.second.end());
                largest = std::max(largest, g.second.size());
            }
            counters["multiplexing groups: largest (events)"] = largest;
            counters["multiplexing groups (resolves with extensions or cuts)"] = ix.groups_.size();
            SortVersions(vv, n, ix.vertex_versions, ix.vertex_version_offsets);
            SortVersions(ev, ix.edges_.size(), ix.edge_versions, ix.edge_version_offsets);
            for (const VertexRec &v : ix.vertices_)
                if (v.created == PENDING)
                    counters["vertices left pending (bug)"]++;
            counters["vertices"] = n;
            counters["edges"] = ix.edges_.size();
            counters["events"] = m;
            counters["parts"] = ix.parts_.size();
            counters["label bytes"] = ix.texts.bytes();
            counters["label bytes before encoding coordinates (info)"] = ix.texts.textBytes();
            if (ix.texts.checksRoundTrip())
                counters["label texts not restored exactly by the coordinate encoding"] = ix.texts.roundTripErrors();
            ix.counters.assign(counters.begin(), counters.end());
        }
    };

    OperationIndex::OperationIndex(const std::vector<std::string> &log_dirs) {
        Builder(*this).run(log_dirs);
    }

    Idx OperationIndex::findVertex(int32_t id) const {
        auto it = vertex_by_id.find(id);
        return it == vertex_by_id.end() ? NO_EVENT : it->second;
    }

    std::vector<Idx> OperationIndex::removedBy(Idx e) const {
        return {removed_list.begin() + removed_offsets[e], removed_list.begin() + removed_offsets[e + 1]};
    }

    std::vector<Idx> OperationIndex::createdVerticesOf(Idx e) const {
        return {created_v_list.begin() + created_v_offsets[e], created_v_list.begin() + created_v_offsets[e + 1]};
    }

    std::vector<Idx> OperationIndex::createdEdgesOf(Idx e) const {
        return {created_e_list.begin() + created_e_offsets[e], created_e_list.begin() + created_e_offsets[e + 1]};
    }

    std::vector<Idx> OperationIndex::groupOf(Idx e) const {
        auto it = groups_.find(events_[e].group);
        return it == groups_.end() ? std::vector<Idx>{e} : it->second;
    }

    std::vector<Idx> OperationIndex::predecessors(Idx e) const {
        std::vector<Idx> res;
        auto add = [&](Idx f) {
            if (isEvent(f) && f < e)
                res.push_back(f);
        };
//        A removed vertex: its creation and every change of its edges before e.
        for (Idx x : removedBy(e)) {
            add(vertices_[x].created);
            for (const Idx *it = incidentBegin(x); it != incidentEnd(x); ++it) {
                add(edges_[*it].created);
                add(edges_[*it].removed);
            }
        }
//        A new edge: the creation of its ends.
        for (Idx ed : createdEdgesOf(e))
            for (Idx end : {edges_[ed].start, edges_[ed].finish})
                add(vertices_[end].created);
        std::sort(res.begin(), res.end());
        res.erase(std::unique(res.begin(), res.end()), res.end());
        return res;
    }

    std::vector<Idx> OperationIndex::successors(Idx e) const {
        std::vector<Idx> res;
        auto add = [&](Idx f) {
            if (isEvent(f) && f > e)
                res.push_back(f);
        };
//        Its new vertices: their removal and every later change of their edges.
        for (Idx c : createdVerticesOf(e)) {
            add(vertices_[c].removed);
            for (const Idx *it = incidentBegin(c); it != incidentEnd(c); ++it)
                add(edges_[*it].created);
        }
//        Edges it created or removed: the removal of their ends after e.
        for (Idx ed : createdEdgesOf(e))
            for (Idx end : {edges_[ed].start, edges_[ed].finish})
                add(vertices_[end].removed);
        for (Idx x : removedBy(e))
            for (const Idx *it = incidentBegin(x); it != incidentEnd(x); ++it)
                if (edges_[*it].removed == e)
                    for (Idx end : {edges_[*it].start, edges_[*it].finish})
                        add(vertices_[end].removed);
        std::sort(res.begin(), res.end());
        res.erase(std::unique(res.begin(), res.end()), res.end());
        return res;
    }

    uint64_t OperationIndex::versionAt(const std::vector<Version> &versions, const std::vector<uint64_t> &offsets,
                                       Idx item, uint32_t part) const {
        const uint64_t b = offsets[item], e = offsets[item + 1];
        uint64_t best = b;
        for (uint64_t i = b; i < e && versions[i].part <= part; i++)
            best = i;
        return versions[best].text;
    }

    OperationIndex::VertexText OperationIndex::vertexText(Idx v, uint32_t part) const {
        const std::string s = texts.get(versionAt(vertex_versions, vertex_version_offsets, v, part));
        VertexText res;
        const size_t a = s.find('\t'), b = s.find('\t', a + 1);
        res.label = s.substr(0, a);
        res.color = s.substr(a + 1, b - a - 1);
        res.tooltip = s.substr(b + 1);
        return res;
    }

    OperationIndex::EdgeText OperationIndex::edgeText(Idx e, uint32_t part) const {
        const std::string s = texts.get(versionAt(edge_versions, edge_version_offsets, e, part));
        EdgeText res;
        const size_t a = s.find('\t'), b = s.find('\t', a + 1);
        res.label = s.substr(0, a);
        res.color = s.substr(a + 1, b - a - 1);
        res.tooltip = s.substr(b + 1);
        return res;
    }

    std::string OperationIndex::edgeIdString(Idx e) const {
        return std::to_string(vertices_[edges_[e].start].id) + "." + std::to_string(edges_[e].eid);
    }

    std::string OperationIndex::stats() const {
        std::ostringstream os;
        for (const auto &c : counters)
            os << c.first << ": " << c.second << "\n";
        return os.str();
    }

    bool TimelineState::applied(Idx event) const {
        if (event == INITIAL)
            return true;
        if (!isEvent(event))
            return false;
        const EventRec &r = ix->events()[event];
        if (r.part != part)
            return r.part < part;
        return applied_events.count(event) > 0;
    }

    bool TimelineState::vertexAlive(Idx v) const {
        const VertexRec &r = ix->vertices()[v];
        return applied(r.created) && !applied(r.removed);
    }

    bool TimelineState::edgeAlive(Idx e) const {
        const EdgeRec &r = ix->edges()[e];
        return applied(r.created) && !applied(r.removed);
    }

    bool TimelineState::applicable(Idx e) const {
        if (!isEvent(e))
            return false;
        const EventRec &r = ix->events()[e];
        if (r.part != part || r.kind == EventKind::Auto || applied_events.count(e))
            return false;
        const std::vector<Idx> removed = ix->removedBy(e);
        for (Idx x : removed) {
            if (!vertexAlive(x))
                return false;
            for (const Idx *it = ix->incidentBegin(x); it != ix->incidentEnd(x); ++it)
                if (edgeAlive(*it) != (ix->edges()[*it].removed == e))
                    return false;
        }
//        The ends of the new edges outside the event are its neighbours: they must be there.
        for (Idx ed : ix->createdEdgesOf(e))
            for (Idx end : {ix->edges()[ed].start, ix->edges()[ed].finish})
                if (ix->vertices()[end].created != e && !vertexAlive(end))
                    return false;
        return true;
    }

    std::vector<Idx> TimelineState::neighbours(Idx v) const {
        std::vector<Idx> res;
        for (const Idx *it = ix->incidentBegin(v); it != ix->incidentEnd(v); ++it) {
            if (!edgeAlive(*it))
                continue;
            const EdgeRec &e = ix->edges()[*it];
            const Idx other = e.start == v ? e.finish : e.start;
            if (other != v)
                res.push_back(other);
        }
        std::sort(res.begin(), res.end());
        res.erase(std::unique(res.begin(), res.end()), res.end());
        return res;
    }

    void TimelineState::finishPart() {
        if (part + 1 < ix->parts().size()) {
            part++;
            applied_events.clear();
        }
    }

    std::string UnescapeLogText(const std::string &s) {
        std::string res;
        res.reserve(s.size());
        for (size_t i = 0; i < s.size(); i++) {
            if (s[i] == '\\' && i + 1 < s.size() && s[i + 1] == 'n') {
                res += '\n';
                i++;
            } else {
                res += s[i];
            }
        }
        return res;
    }

//    Matches (-?)([^\s\[\]]+)\[(\d+):(\d+)(?:-(\d+))?\]-> by hand: std::regex took ~40 min over the 32 GB of
//    tooltips of a CHM13 --paths log.
    std::vector<Fragment> Fragments(const std::string &tooltip) {
        auto delimiter = [](char c) {return c == '[' || c == ']' || std::isspace(static_cast<unsigned char>(c));};
        auto number = [&](size_t &i, size_t &value) {
            const size_t start = i;
            value = 0;
            while (i < tooltip.size() && std::isdigit(static_cast<unsigned char>(tooltip[i])))
                value = value * 10 + size_t(tooltip[i++] - '0');
            return i > start;
        };
        std::vector<Fragment> res;
        size_t resume = 0;  // matches do not overlap
        for (size_t open = tooltip.find('['); open != std::string::npos; open = tooltip.find('[', open + 1)) {
            size_t start = open;
            while (start > resume && !delimiter(tooltip[start - 1]))
                start--;
            const bool rc = start < open && tooltip[start] == '-' && start + 1 < open;
            const size_t name = rc ? start + 1 : start;
            if (name >= open)
                continue;
            size_t i = open + 1, from = 0, second = 0, third = 0;
            if (!number(i, from) || i >= tooltip.size() || tooltip[i++] != ':' || !number(i, second))
                continue;
            bool length_known = false;
            if (i < tooltip.size() && tooltip[i] == '-') {
                size_t j = i + 1;
                if (number(j, third)) {
                    length_known = true;
                    i = j;
                }
            }
            if (tooltip.compare(i, 3, "]->") != 0)
                continue;
            Fragment h;
            h.rc = rc;
            h.contig = tooltip.substr(name, open - name);
            h.from = from;
            h.length_known = length_known;
            h.length = length_known ? second : 0;
            h.to = length_known ? second - std::min(second, third) : second;
            res.push_back(h);
            resume = i + 3;
        }
        return res;
    }

    bool FragmentOverlaps(const Fragment &f, const std::string &contig, size_t lo, size_t hi) {
        if (f.contig != contig)
            return false;
        size_t a = f.from, b = f.to;
//        A fragment of the reverse complement contig: in forward coordinates if its length is known.
        if (f.rc) {
            if (!f.length_known)
                return false;
            a = f.length - f.to;
            b = f.length - f.from;
        }
        return a <= hi && b >= lo;
    }

    std::string PartTitle(const LogPart &p) {
        return p.stage + "/" + p.name;
    }

    std::string DotEscape(const std::string &s) {
        std::string res;
        res.reserve(s.size());
        for (char c : s) {
            if (c == '"')
                res += "\\\"";
            else
                res += c;
        }
        return res;
    }
}
