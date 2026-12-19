#pragma once

#include <cstdint>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace dot_viewer {

    /// Index of vertices, edges and events in the record space of an OperationIndex.
    using Idx = uint32_t;

    /// Special values of VertexRec/EdgeRec::created and removed.
    constexpr Idx NO_EVENT = 0xffffffffu;   // removed: never removed
    constexpr Idx INITIAL = 0xfffffffeu;    // created: present in the first dump
    constexpr Idx NEVER = 0xfffffffdu;      // created and removed: an edge added and deleted inside one operation

    inline bool isEvent(Idx e) {return e < NEVER;}

    enum class EventKind : uint8_t {
        Replace,    // mergePath, flip, extendVertex: the old path's vertices not on the new path are removed
        Resolve,    // resolveVertex: the core is removed, its copies and direct edges between its neighbours added
        Cut,        // cutHangingVertex: the vertex is replaced by its trimmed copy
        Delete,     // a vertex isolated and deleted outside of complex operations (cleaning)
        Other,      // complex events of other kinds (DBG operations), applied like the ones above
        Auto        // changes explained by no complex event: adds without an operation, a deleted edge with no
                    // deleted end, differences between the replayed graph and a dump. Applied with the part.
    };

    const char *eventKindName(EventKind kind);

    struct VertexRec {
        int32_t id;
        uint32_t size;
        Idx created;
        Idx removed;
        /// Which record of its event created / removed the vertex: an operation and its rc mirror are one event but
        /// two records (sides). CREATED_BY_MIRROR / REMOVED_BY_MIRROR bits; 0 = the operation's own record.
        uint8_t sides;
    };
    constexpr uint8_t CREATED_BY_MIRROR = 1;
    constexpr uint8_t REMOVED_BY_MIRROR = 2;

    struct EdgeRec {
        Idx start;
        Idx finish;
        int32_t eid;        // the edge's id is "<start id>.<eid>"
        Idx created;
        Idx removed;
        char type[2];       // P(refix)/S(uffix)/-, then the virtual type tag
    };

    struct EventRec {
        int64_t seq;        // OP seq within its part, -1 for events without an OP line
        uint32_t part;
        /// The event's multiplexing group: the resolve of a core with the neighbour extensions that prepared it (replace
        /// operations keeping the core, logged before it) and the cuts of the hanging vertices it left (after it).
        /// The group is one step of a picture; group == the resolve's index for all of them, the event itself otherwise.
        Idx group;
        EventKind kind;
    };

    /// One part of the log: the graph at its start (the dump) and the events until the next part.
    struct LogPart {
        std::string name;   // NN_name as in index.tsv
        std::string stage;  // the stage directory the log was found in, e.g. 01_Correction
        Idx first_event;
        Idx end_event;
        size_t dump_vertices = 0;
        size_t user_events = 0; // events of the part that are not Auto (those a picture can apply one by one)
    };

    /// "stage/name" of the part, as shown to the user.
    std::string PartTitle(const LogPart &p);
    /// A dot string from the log (written by ag::Printer, with its "\n" escapes) quoted for a dot attribute: only
    /// quotes need escaping.
    std::string DotEscape(const std::string &s);

    /// The whole history of a run's graph read from ag::OperationLog directories (one per stage, chained in order):
    /// every vertex and edge that ever existed with the event that created it and the event that removed it, and every
    /// event with the vertices it removed and the vertices and edges it created. A vertex takes part directly in two
    /// events only: its creation and its removal; events of its neighbours change its edges.
    ///
    /// Events are numbered in log order, part by part. An operation and its rc mirror (logged as two OP records) are one
    /// event that removes and creates both strands. Removals follow the guarantees of the operations, not the log's DE
    /// records (which an operation writes only with its thread's next unit): every edge incident to a removed vertex is
    /// removed by the same event. Vertices deleted outside of operations (cleaning: DE records of an alive edge, then
    /// DV) become Delete events, one per vertex (with its rc), removing the edges still incident to it.
    ///
    /// Labels (label, colour, tooltip as ag::Printer wrote them) are kept per version: the one written with the vertex's
    /// creation and every later one a dump showed different. Every dump is compared with the replayed graph; differences
    /// become Auto events of the preceding part and are counted in stats().
    class OperationIndex {
    public:
        /// log_dirs: operation_log directories in stage order.
        explicit OperationIndex(const std::vector<std::string> &log_dirs);

        const std::vector<LogPart> &parts() const {return parts_;}
        const std::vector<VertexRec> &vertices() const {return vertices_;}
        const std::vector<EdgeRec> &edges() const {return edges_;}
        const std::vector<EventRec> &events() const {return events_;}

        /// The vertex with this id, NO_EVENT if there never was one.
        Idx findVertex(int32_t id) const;
        /// The reverse complement of v (the vertex with id -id), NO_EVENT if there is none.
        Idx rcVertex(Idx v) const {return findVertex(-vertices_[v].id);}

        /// Every edge ever incident to v (either end), each once.
        const Idx *incidentBegin(Idx v) const {return incident_.data() + incident_offsets_[v];}
        const Idx *incidentEnd(Idx v) const {return incident_.data() + incident_offsets_[v + 1];}

        /// The vertices removed by event e, the vertices it created and the edges it created.
        std::vector<Idx> removedBy(Idx e) const;
        std::vector<Idx> createdVerticesOf(Idx e) const;
        std::vector<Idx> createdEdgesOf(Idx e) const;
        /// The events of e's multiplexing group in log order ({e} for an event of no group).
        std::vector<Idx> groupOf(Idx e) const;
        /// The events that must come before e (it removes vertices they created or whose edges they changed, or its new
        /// edges attach to vertices they created), and the events that must come after e (the reverse). All of them are
        /// earlier / later in log order.
        std::vector<Idx> predecessors(Idx e) const;
        std::vector<Idx> successors(Idx e) const;

        /// Label, colour and tooltip of vertex v at the given part (the latest version written up to that part).
        struct VertexText {
            std::string label, color, tooltip;
        };
        VertexText vertexText(Idx v, uint32_t part) const;
        struct EdgeText {
            std::string label, color, tooltip;
        };
        EdgeText edgeText(Idx e, uint32_t part) const;
        /// "<start id>.<eid>", the edge's id in the log and in dot files.
        std::string edgeIdString(Idx e) const;

        /// One line per counter: anomalies of the log (dump differences, unexplained records) and sizes.
        std::string stats() const;

    private:
        struct Version {
            Idx item;
            uint32_t part;
            uint64_t text;
        };

        /// Append-only storage of strings, addressed by offsets that stay valid. Reference coordinate lines
        /// ("[-]contig[a:b(-c)]->target[x,y]", most of a --paths log's text) are stored as compact binary tokens:
        /// contig names in a shared table, numbers as varints, the target once per text. get() returns the exact
        /// original text. add() and equals() are for the single-threaded build; get() may run concurrently after it.
        class TextArena {
        public:
            uint64_t add(const std::string &s);
            std::string get(uint64_t offset) const;
            bool equals(uint64_t offset, const std::string &s);
            /// Stored bytes, and the bytes of the texts as given.
            size_t bytes() const;
            size_t textBytes() const {return text_bytes;}
            /// With DOT_VIEWER_CHECK_TEXTS set, add() decodes every encoded text again: the number that differed.
            bool checksRoundTrip() const {return check_round_trip;}
            size_t roundTripErrors() const {return round_trip_errors;}
        private:
            static constexpr size_t CHUNK = size_t(1) << 26;
            std::vector<std::string> chunks;
            std::vector<std::string> contig_names;
            std::unordered_map<std::string, uint32_t> contig_ids;
            size_t text_bytes = 0;
            bool check_round_trip = std::getenv("DOT_VIEWER_CHECK_TEXTS") != nullptr;
            size_t round_trip_errors = 0;

            /// The stored form of s (encoded with coordinate tokens, or s itself if it has none: the bool).
            bool encode(const std::string &s, std::string &out);
            std::string decode(const char *data, size_t n) const;
            uint32_t contigId(const char *name, size_t length);
        };

        class Builder;
        friend class Builder;

        std::vector<LogPart> parts_;
        std::vector<VertexRec> vertices_;
        std::vector<EdgeRec> edges_;
        std::vector<EventRec> events_;
        std::unordered_map<int32_t, Idx> vertex_by_id;
        std::vector<uint64_t> incident_offsets_;
        std::vector<Idx> incident_;
        /// Per event: [offsets[e], offsets[e + 1]) in the list of removed vertices, created vertices, created edges.
        std::vector<uint64_t> removed_offsets, created_v_offsets, created_e_offsets;
        std::vector<Idx> removed_list, created_v_list, created_e_list;
        /// Members of the multiplexing groups with more than one event, by leader, in log order.
        std::unordered_map<Idx, std::vector<Idx>> groups_;
        /// Versions sorted by item then part; item i's versions are [offsets[i], offsets[i + 1]).
        std::vector<Version> vertex_versions, edge_versions;
        std::vector<uint64_t> vertex_version_offsets, edge_version_offsets;
        TextArena texts;
        std::vector<std::pair<std::string, size_t>> counters;

        uint64_t versionAt(const std::vector<Version> &versions, const std::vector<uint64_t> &offsets, Idx item,
                           uint32_t part) const;
    };

    /// A moment of the history kept in an OperationIndex: every event of the parts before `part` applied, and of part
    /// `part` exactly the events in `applied_events`. Events of one part may be applied in any order a vertex allows:
    /// an event is applicable when each vertex it removes is alive with exactly the edges the event removes (so every
    /// event that changed its edges before is applied, and none that changes them after). A vertex is alive when its
    /// creation is applied and its removal is not; likewise an edge.
    class TimelineState {
    public:
        TimelineState(const OperationIndex &ix, uint32_t part) : ix(&ix), part(part) {}

        uint32_t currentPart() const {return part;}
        bool applied(Idx event) const;
        bool vertexAlive(Idx v) const;
        bool edgeAlive(Idx e) const;
        /// Whether event e is a non-Auto event of the current part, not applied, that the state allows (see above).
        bool applicable(Idx e) const;
        /// The alive vertices joined to v by an alive edge (either direction), without v, each once.
        std::vector<Idx> neighbours(Idx v) const;

        /// Marks e (an event of the current part) applied; Auto events too, when replaying a part in log order.
        void apply(Idx e) {applied_events.insert(e);}
        /// Applies every remaining event of the current part and moves to the next one.
        void finishPart();
        const std::unordered_set<Idx> &appliedEvents() const {return applied_events;}

    private:
        const OperationIndex *ix;
        uint32_t part;
        std::unordered_set<Idx> applied_events;
    };

    /// Log texts escape line breaks as "\n": the text with real line breaks.
    std::string UnescapeLogText(const std::string &s);

    /// An alignment fragment of a tooltip, "<->contig[a:b]->" or "<->contig[a:L-b]->" (b = L - b' resolved).
    struct Fragment {
        std::string contig;
        bool rc;
        size_t from, to;
        bool length_known;
        size_t length;
    };
    /// The fragments of an unescaped tooltip.
    std::vector<Fragment> Fragments(const std::string &tooltip);
    /// Whether the fragment covers some of [lo, hi] of the forward contig (an rc fragment only if its length is known).
    bool FragmentOverlaps(const Fragment &f, const std::string &contig, size_t lo, size_t hi);
}
