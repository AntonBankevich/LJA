#pragma once

#include "dot_graph.hpp"
#include "fold.hpp"

#include <string>
#include <unordered_map>
#include <vector>

namespace dot_viewer {

    /// One alignment piece: reference [start, end) against vertex [x, y).
    struct ReferencePiece {
        size_t start;
        size_t end;
        size_t x;
        size_t y;
    };

    /// One stretch of a reference sequence spelled by one vertex: [start, end) on the forward strand of the reference,
    /// [x, y) in the vertex (coordinates of the vertex as named). A stretch joined from several alignment pieces (one
    /// traversal of the vertex split by small differences from the reference) lists them in pieces, in order.
    struct ReferenceMark {
        size_t contig;
        size_t start;
        size_t end;
        size_t node;            // dot vertex index
        size_t x;
        size_t y;
        std::vector<ReferencePiece> pieces;
    };

    /// An annotated interval of a reference sequence (e.g. an rDNA array), in the same coordinates as the marks; it may
    /// lie partly or entirely outside the sequence (negative or beyond its length).
    struct ReferenceAnnotation {
        size_t contig;
        long long start;
        long long end;
        std::string name;
        std::string color;      // "r,g,b" or empty
        char strand;            // '+', '-' or '.' (BED column 6)
        std::string track;      // name from the latest "track name=..." line of the file, empty if none
    };

    struct ReferenceContig {
        std::string name;
        size_t length;          // exact if the file ever wrote it ("[a:L-b]" coordinates), else the largest end seen
        bool exact_length;
    };

    /// Alignments of the reference sequences to the vertices of a dot file, read from the tooltips ag::Printer writes
    /// with DLLAlignmentStorage (one fragment per line, "<contig>[a:b]-><id>[x,y]"):
    ///   - vertex tooltips: fragments inside a vertex ("->vertex[x,y]"), mapped to that vertex directly;
    ///   - edge label tooltips: fragments along an edge ("->start.code[x,y]", edge coordinates: the start vertex is
    ///     [0, |start|), the finish vertex is [|start| + trunc - |finish|, |start| + trunc)), split into the parts on
    ///     the two end vertices of the dot edge. Vertex lengths and edge truncs come from the labels (FoldParams).
    /// Coordinates "[a:L-b]" mean [a, L - b) on a contig of length L. Fragments of a reverse complement contig
    /// ("-<contig>") are only used for contigs that never appear forward, converted to forward coordinates when the
    /// contig length is known; they then belong to the reverse complement vertex if the file has one.
    /// Parts of the same vertex on the same contig nested in one another are merged (an edge into a vertex and the edge
    /// out of it both spell it). Consecutive parts of one traversal (the vertex coordinates move on) separated by a
    /// small difference from the reference (both the reference gap and the vertex gap at most MAX_JOIN_DIFF, overlaps
    /// included) are joined into one stretch that keeps its pieces.
    class ReferenceTrack {
    public:
        /// A vertex of the picture source: its index (what marks refer to), dot name, length (negative if unknown),
        /// the index of its reverse complement (-1 if none) and its tooltip.
        struct Node {
            size_t index;
            std::string name;
            double length;
            long long twin;
            std::string tooltip;
        };
        /// An edge between two Nodes (by index) with the sequence it adds beyond its start (negative if unknown) and
        /// its label tooltip.
        struct Edge {
            size_t from;
            size_t to;
            double trunc;
            std::string tooltip;
        };

        ReferenceTrack(const DotGraph &graph, const FoldParams &params);
        /// From vertices and edges given directly (e.g. a state of an operation log); only those with alignment
        /// fragments in their tooltips matter, plus the twins and edge ends they refer to.
        ReferenceTrack(const std::vector<Node> &nodes, const std::vector<Edge> &edges);

        const std::vector<ReferenceContig> &contigs() const {return contigs_;}
        const std::vector<ReferenceMark> &marks() const {return marks_;}
        const std::vector<ReferenceAnnotation> &annotations() const {return annotations_;}

        /// Reads BED files (chrom, start, end, name, score, strand, ..., itemRgb in column 9; start and end may be
        /// negative) and keeps the intervals on this track's sequences, matched by exact name. A "track name=<x>" line
        /// names the intervals after it (e.g. the contigs of another assembly aligned to the reference); the page
        /// draws named tracks as lanes of arrows and unnamed intervals as region bands. Unreadable files and malformed
        /// lines are skipped. Returns the number of intervals kept.
        size_t addAnnotations(const std::vector<std::string> &bed_files);

        /// Largest reference or vertex gap (compressed bp) between two alignment pieces still joined into one stretch.
        static constexpr size_t MAX_JOIN_DIFF = 5000;

        /// {"ok":true,"contigs":[{name,length,exact}],"marks":[[contig,start,end,node,twin,length,x,y,pieces],...],
        /// pieces being [[start,end,x,y],...] for joined stretches and [] otherwise,
        /// "names":[[node,name],...],"annotations":[[contig,start,end,name,color,strand,track],...]} where twin is the dot index of
        /// the reverse complement vertex ("-x" for "x" and back), -1 if there is none, and length the vertex length
        /// from its label (0 if unknown). Marks are sorted by contig and start.
        std::string json() const;

    private:
        struct NodeInfo {
            std::string name;
            double length;
            long long twin;
        };

        std::vector<ReferenceContig> contigs_;
        std::vector<ReferenceMark> marks_;
        std::vector<ReferenceAnnotation> annotations_;
        std::unordered_map<size_t, NodeInfo> info;

        void build(const std::vector<Node> &nodes, const std::vector<Edge> &edges);
        double nodeLength(size_t node) const;
        long long twinOf(size_t node) const;
    };
}
