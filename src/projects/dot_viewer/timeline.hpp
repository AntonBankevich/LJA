#pragma once

#include "operation_index.hpp"
#include "reference_track.hpp"

#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_set>
#include <vector>

namespace dot_viewer {

    /// A picture of the graph at a moment of its history that can be moved along the history: one step (a vertex's
    /// removal event, or the whole multiplexing group of a resolve), every possible step in the picture, or the whole
    /// graph to the next part. Every action can be undone.
    ///
    /// The state is the picture itself: a set of vertices that can all exist at one moment of the current part, and the
    /// events of the steps taken in this part (a deletion leaves no vertex that implies it). Nothing else is stored. An
    /// event of the current part counts as applied iff the creation of a picture vertex or a step depends on it
    /// (transitively), so every hidden vertex is in the least advanced form consistent with the picture; this is
    /// computed on demand and cached until the state changes.
    ///
    /// A step can be taken at any picture vertex (yellow ones too) whose removal no other unapplied removal of a picture
    /// vertex must precede; the earliest unapplied removal of a picture vertex always qualifies. For each record of
    /// the step (an operation, or its rc mirror) that removes picture vertices: if one of them was inner, all the
    /// record's new vertices join the picture with their neighbours; otherwise only the new vertices that become
    /// neighbours of inner picture vertices join.
    class TimelineSession {
    public:
        /// query: the query the picture was started from (after narrowing, see TimelineDocument::startSession); note is
        /// appended to the first message.
        TimelineSession(const OperationIndex &ix, uint32_t part, const std::vector<Idx> &picture,
                        const std::string &query = "", const std::string &note = "");

        uint32_t currentPart() const {return current.part;}
        const std::string &startQuery() const {return start_query;}
        const std::vector<Idx> &picture() const {return current.picture;}
        /// Whether an event, vertex or edge is applied / alive in the state (see above).
        bool applied(Idx event) const;
        bool vertexAlive(Idx v) const;
        bool edgeAlive(Idx e) const;

        /// Takes the step of the group of event e if it can be taken (returns false otherwise).
        bool advance(Idx e);
        /// Takes, while possible, the steps at the picture vertices that were in it at the start or were created since
        /// (not the neighbours that joined), at most max_steps steps.
        void advanceAll(size_t max_steps);
        /// Applies the rest of the current part to the whole graph and moves to the next part (false at the last
        /// part). Picture vertices removed meanwhile are replaced by what they became, which join with their
        /// neighbours.
        bool nextPart();
        bool undo();
        size_t undoDepth() const {return history.size();}
        /// Adds v's neighbours (expand) or v alone to the picture.
        void expand(Idx v);
        void add(Idx v);

        /// The picture as dot: vertices named by id with id="v<index>" for the page; the vertices with neighbours
        /// outside the picture filled yellow; those the last action created outlined green.
        std::string dot() const;
        /// Vertices of the picture with neighbours outside it.
        std::vector<Idx> frontier() const;
        /// JSON fields (without braces) describing the picture's advance buttons and the part:
        /// "buttons":[{"v":index,"e":event,"r":[indices],"nb":[indices],"w":[indices],"title":"..."}], "part":{...},
        /// "undo":n. Every picture vertex that changes later in the part has a button; w lists the picture vertices
        /// of the first step it must follow (taken first, see takeWithPrerequisites), empty if none.
        std::string controlsJson() const;
        const std::string &lastMessage() const {return current.message;}

        /// A short description of the step of event e's group.
        std::string describe(Idx e) const;

    private:
        struct Snapshot {
            uint32_t part;
            std::vector<Idx> picture;
            std::unordered_set<Idx> members;    // the vertices of picture
            std::vector<Idx> steps;             // events of the steps taken in this part
            std::vector<Idx> created;           // the last action's new vertices
            std::string message;
        };

        const OperationIndex &ix;
        std::string start_query;
        Snapshot current;
        std::vector<Snapshot> history;

//        Derived from current, rebuilt after every change.
        mutable bool derived = false;
        mutable std::unordered_set<Idx> targets;            // creations of picture vertices in this part, and steps
        mutable Idx max_target = 0;
        mutable std::unordered_set<Idx> picture_removals;   // removal events of picture vertices in this part
        mutable Idx min_picture_removal = NO_EVENT;
        mutable std::unordered_map<Idx, bool> applied_cache;

        void derive() const;
        void changed();
        std::vector<Idx> neighbours(Idx v) const;
        bool inPicture(Idx v) const;
        bool inner(Idx v) const;
        void addToPicture(Idx v);
        void removeFromPicture(const std::vector<Idx> &vertices);
        /// The group of the removal of picture vertex v if it is a step of this part, else empty.
        std::vector<Idx> stepAt(Idx v) const;
        /// Whether no unapplied removal of a picture vertex outside the group must precede it. If one must, *blocker
        /// is set to it.
        bool canTake(const std::vector<Idx> &group, Idx *blocker = nullptr) const;
        /// Takes the step (applicable); returns the vertices it added to the picture.
        std::vector<Idx> take(const std::vector<Idx> &group);
        /// Takes first, recursively, the steps of other picture vertices the step must follow in the log (an
        /// unbranching stretch merged in pieces, a tip deleted before a merge), then the step. Appends the added
        /// vertices to created; returns the number of steps taken.
        size_t takeWithPrerequisites(const std::vector<Idx> &group, std::vector<Idx> &created, size_t depth = 0);
        /// The vertices of the picture that the step's button highlights: removed ones and the neighbours involved.
        void affected(const std::vector<Idx> &group, std::vector<Idx> &removed, std::vector<Idx> &neighbours) const;
        void save();
    };

    /// An operation log opened in the viewer: the index of its history and the sessions (pictures) moved along it.
    class TimelineDocument {
    public:
        /// log_dirs: operation_log directories in stage order.
        explicit TimelineDocument(const std::vector<std::string> &log_dirs);

        const OperationIndex &index() const {return ix;}
        const std::vector<std::string> &logDirs() const {return dirs;}

        /// {"ok":true,"parts":[{name,stage,events}],"contigs":[...],"stats":"..."}
        std::string infoJson() const;

        /// A new session at the start of part: the vertices named in query (vertex ids, or windows
        /// "<contig>:<from>-<to>" of tracked paths, matching vertices whose tooltip has a fragment of the window) and
        /// their neighbourhood of the given radius, at most limit vertices. A window with more than limit vertices is
        /// narrowed to its first limit vertices along the path; the vertices of windows then come with all their
        /// neighbours, beyond the limit, so none of them is yellow. Returns its id, or throws with a message.
        size_t startSession(uint32_t part, const std::string &query, size_t radius, size_t limit);
        /// The session with this id (nullptr if none) and the lock every use of it must hold.
        TimelineSession *session(size_t id);
        std::mutex &lock() {return mutex;}

        /// The reference panel of the session's moment (alignments in the tooltips of the alive vertices).
        std::string referenceJson(size_t session_id);

    private:
        std::vector<std::string> dirs;
        OperationIndex ix;
        std::mutex mutex;
        std::map<size_t, std::unique_ptr<TimelineSession>> sessions;
        size_t next_session = 1;
        std::vector<std::string> annotation_files;
        /// Tracked path names seen in tooltips with their largest coordinate.
        std::vector<std::pair<std::string, size_t>> contigs;
        /// Vertices and edges whose tooltip (in their last version) has alignment fragments.
        std::vector<Idx> with_fragments;
        std::vector<Idx> edges_with_fragments;

        /// The alive vertices (and ends of alive edges) of the state with a fragment of contig overlapping [lo, hi],
        /// each with the first contig position in [lo, hi] its fragments (or its edges' fragments) cover; sorted by
        /// that position.
        std::vector<std::pair<Idx, size_t>> windowVertices(const TimelineState &state, const std::string &contig,
                                                           size_t lo, size_t hi) const;
    };

    /// The operation_log directories of a run to show as one history: the given one and those of the later stages of
    /// the same run (sibling directories NN_<stage>/operation_log with a larger NN), in order.
    std::vector<std::string> ChainedLogDirs(const std::string &log_dir);
}
