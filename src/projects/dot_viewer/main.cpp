// Interactive viewer for large dot files.
//
// Usage: dot_viewer [<graph.dot>] [--dir DIR ...] [--port 8080] [--host 127.0.0.1]
// Then open http://<host>:<port>/ in a browser. Subgraphs are rendered server-side with graphviz. Several files can be
// loaded and switched between in the page; the dot files under the browse directories are offered for loading.

#include "dot_graph.hpp"
#include "fold.hpp"
#include "http_server.hpp"
#include "reference_track.hpp"
#include "viewer_page.hpp"

#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <experimental/filesystem>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <future>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>

using namespace dot_viewer;

namespace {
    const std::set<std::string> ENGINES = {"dot", "neato", "fdp", "sfdp", "twopi", "circo"};

    std::string readFile(const std::string &path) {
        std::ifstream in(path, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    }

    std::string makeTempFile(const std::string &suffix_tag) {
        const char *tmp = std::getenv("TMPDIR");
        std::string templ = std::string(tmp ? tmp : "/tmp") + "/dot_viewer_" + suffix_tag + "_XXXXXX";
        std::vector<char> buf(templ.begin(), templ.end());
        buf.push_back('\0');
        int fd = mkstemp(buf.data());
        if (fd < 0)
            throw std::runtime_error("Cannot create temporary file");
        close(fd);
        return std::string(buf.data());
    }

    /// Runs graphviz on `dot_text`; returns svg or throws with graphviz's stderr.
    std::string renderSvg(const std::string &dot_text, const std::string &engine) {
        if (!ENGINES.count(engine))
            throw std::runtime_error("Unknown layout engine " + engine);
        std::string in_path = makeTempFile("in");
        std::string out_path = makeTempFile("out");
        std::string err_path = makeTempFile("err");
        {
            std::ofstream out(in_path, std::ios::binary);
            out << dot_text;
        }
        // All paths come from mkstemp and the engine from a whitelist, so no shell quoting issues.
        std::string cmd = "dot -K" + engine + " -Tsvg -o '" + out_path + "' '" + in_path + "' 2> '" + err_path + "'";
        int rc = std::system(cmd.c_str());
        std::string svg = readFile(out_path);
        std::string err = readFile(err_path);
        std::remove(in_path.c_str());
        std::remove(out_path.c_str());
        std::remove(err_path.c_str());
        if (rc != 0 || svg.empty())
            throw std::runtime_error("graphviz failed (exit " + std::to_string(rc) + "): " + err);
        return svg;
    }

    size_t getNumber(const HttpRequest &req, const std::string &key, size_t def) {
        auto it = req.params.find(key);
        if (it == req.params.end() || it->second.empty())
            return def;
        return std::strtoull(it->second.c_str(), nullptr, 10);
    }

    std::string getString(const HttpRequest &req, const std::string &key, const std::string &def = "") {
        auto it = req.params.find(key);
        return it == req.params.end() ? def : it->second;
    }

    std::vector<size_t> getIndexList(const HttpRequest &req, const std::string &key, size_t bound) {
        std::vector<size_t> res;
        std::istringstream in(getString(req, key));
        std::string item;
        while (std::getline(in, item, ',')) {
            if (item.empty())
                continue;
            size_t v = std::strtoull(item.c_str(), nullptr, 10);
            if (v < bound)
                res.push_back(v);
        }
        return res;
    }

    void writeIndexArray(std::ostringstream &os, const std::vector<size_t> &vec) {
        os << "[";
        for (size_t i = 0; i < vec.size(); ++i)
            os << (i ? "," : "") << vec[i];
        os << "]";
    }

    HttpResponse jsonResponse(const std::string &json, int status = 200) {
        HttpResponse resp;
        resp.status = status;
        resp.content_type = "application/json; charset=utf-8";
        resp.body = json;
        return resp;
    }

    HttpResponse errorResponse(const std::string &message) {
        return jsonResponse("{\"ok\":false,\"message\":\"" + jsonEscape(message) + "\"}");
    }

    HttpResponse renderSelection(const DotGraph &graph, const Selection &sel, const std::string &engine) {
        if (sel.nodes.empty())
            return errorResponse(sel.message.empty() ? "Nothing selected" : sel.message);
        std::string dot_text = graph.inducedDot(sel.nodes, sel.highlighted_edges);
        std::string svg = renderSvg(dot_text, engine);
        std::vector<size_t> open = graph.frontier(sel.nodes);
        std::ostringstream os;
        os << "{\"ok\":true,\"kind\":\"orig\",\"svg\":\"" << jsonEscape(svg) << "\",\"dot\":\"" << jsonEscape(dot_text)
           << "\",\"nodes\":";
        writeIndexArray(os, sel.nodes);
        os << ",\"frontier\":";
        writeIndexArray(os, open);
        os << ",\"highlight\":";
        writeIndexArray(os, sel.highlighted_edges);
        os << ",\"truncated\":" << (sel.truncated ? "true" : "false")
           << ",\"message\":\"" << jsonEscape(sel.message) << "\"}";
        return jsonResponse(os.str());
    }

    /// Folded views are immutable, so their renders are cached. Concurrent requests for the same view share one
    /// graphviz run through the shared_future.
    std::string cachedRender(const std::string &dot_text, const std::string &engine) {
        static std::mutex mutex;
        static std::map<std::string, std::shared_future<std::string>> cache;
        std::string key = engine + "\n" + dot_text;
        std::promise<std::string> promise;
        std::shared_future<std::string> future;
        bool owner = false;
        {
            std::lock_guard<std::mutex> lock(mutex);
            auto it = cache.find(key);
            if (it == cache.end()) {
                future = promise.get_future().share();
                cache.emplace(key, future);
                owner = true;
            } else {
                future = it->second;
            }
        }
        if (owner) {
            try {
                promise.set_value(renderSvg(dot_text, engine));
            } catch (...) {
                {
                    std::lock_guard<std::mutex> lock(mutex);
                    cache.erase(key); // do not cache failures
                }
                promise.set_exception(std::current_exception());
            }
        }
        return future.get();
    }

    std::string fmtNumber(double x) {
        char buf[64];
        snprintf(buf, sizeof(buf), "%.0f", x);
        return buf;
    }

    /// Foldings of one graph for different long-vertex thresholds, built lazily and kept forever (component and
    /// path indices in the page refer to a specific folding).
    class FoldCache {
    public:
        FoldCache(const DotGraph &graph_, FoldParams defaults_) : graph(graph_), defaults(std::move(defaults_)) {}

        double defaultThreshold() const { return defaults.long_threshold; }

        std::shared_ptr<const FoldedGraph> get(double long_threshold) {
            std::lock_guard<std::mutex> lock(mutex);
            std::shared_ptr<const FoldedGraph> &res = cache[long_threshold];
            if (!res) {
                FoldParams params = defaults;
                params.long_threshold = long_threshold;
                auto start = std::chrono::steady_clock::now();
                res = std::make_shared<const FoldedGraph>(graph, params);
                double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                std::cerr << "Folded with long threshold " << fmtNumber(long_threshold) << " into " << res->topSize()
                          << " vertices: " << res->longCount() << " long, " << res->keptTipCount()
                          << " in kept tips, " << res->componentCount()
                          << " folded components, " << res->pathCount() << " folded paths (" << secs << "s)"
                          << std::endl;
            }
            return res;
        }

    private:
        const DotGraph &graph;
        FoldParams defaults;
        std::mutex mutex;
        std::map<double, std::shared_ptr<const FoldedGraph>> cache;
    };

    double getThreshold(const HttpRequest &req, const FoldCache &folds) {
        std::string s = getString(req, "long");
        if (s.empty())
            return folds.defaultThreshold();
        char *end = nullptr;
        double v = std::strtod(s.c_str(), &end);
        return end != s.c_str() && v >= 0 ? v : folds.defaultThreshold();
    }

    /// Modification time and size of a file; both zero if it can not be read.
    struct FileStamp {
        long long mtime_ns = 0;
        long long size = 0;
        bool operator==(const FileStamp &other) const {return mtime_ns == other.mtime_ns && size == other.size;}
    };

    FileStamp stampOf(const std::string &path) {
        struct stat st{};
        if (stat(path.c_str(), &st) != 0)
            return {};
        return {(long long) st.st_mtim.tv_sec * 1000000000LL + st.st_mtim.tv_nsec, (long long) st.st_size};
    }

    /// A loaded dot file with its foldings and reference alignments, and the file's stamp when it was read.
    struct Document {
        std::string path;
        FileStamp stamp;
        std::unique_ptr<DotGraph> graph;
        std::unique_ptr<FoldCache> folds;
        std::unique_ptr<ReferenceTrack> reference;

        Document(const std::string &path_, const FoldParams &params) : path(path_), stamp(stampOf(path_)) {
            auto start = std::chrono::steady_clock::now();
            std::cerr << "Loading " << path << " ..." << std::endl;
            graph = std::make_unique<DotGraph>(path);
            double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            std::cerr << "Loaded " << graph->nodeCount() << " vertices and " << graph->edgeCount() << " edges in "
                      << secs << "s" << std::endl;
            folds = std::make_unique<FoldCache>(*graph, params);
            reference = std::make_unique<ReferenceTrack>(*graph, params);
            size_t annotated = reference->contigs().empty() ? 0 : reference->addAnnotations(annotationFiles(path));
            std::cerr << "Reference alignments: " << reference->marks().size() << " vertex stretches on "
                      << reference->contigs().size() << " sequences, " << annotated << " annotated intervals"
                      << std::endl;
        }

        /// Annotations of the reference: the .bed files in the dot file's directory and its parent (so the dots of a
        /// subdirectory such as test_dots/cases share them); only intervals on the file's sequences are used.
        static std::vector<std::string> annotationFiles(const std::string &dot_path) {
            namespace fs = std::experimental::filesystem;
            std::vector<std::string> res;
            std::error_code ec;
            fs::path dir;
            try {
                dir = fs::absolute(fs::path(dot_path)).parent_path();
            } catch (const std::exception &) {
                return res;
            }
            for (const fs::path &d : {dir, dir.parent_path()}) {
                if (d.empty() || !fs::is_directory(d, ec))
                    continue;
                for (fs::directory_iterator it(d, ec), end; !ec && it != end; it.increment(ec))
                    if (fs::is_regular_file(it->status()) && it->path().extension() == ".bed")
                        res.push_back(it->path().string());
            }
            std::sort(res.begin(), res.end());
            res.erase(std::unique(res.begin(), res.end()), res.end());
            return res;
        }
    };

    /// The loaded documents, one of them current (the one the views show), and the directories whose dot files are
    /// offered for loading. Requests hold a shared_ptr to the document they work on, so switching or reloading never
    /// pulls a graph from under a running request. Files are read outside the lock.
    class Workspace {
    public:
        /// Browse directories and opened files are kept as canonical paths, so a file is the same entry however it
        /// was named (relative, absolute, through a link) and a directory given twice is browsed once.
        Workspace(FoldParams params_, const std::vector<std::string> &dirs_) : params(std::move(params_)) {
            for (const std::string &dir : dirs_) {
                std::string c = canonicalPath(dir);
                if (std::find(dirs.begin(), dirs.end(), c) == dirs.end())
                    dirs.push_back(c);
            }
        }

        static std::string canonicalPath(const std::string &path) {
            std::error_code ec;
            std::experimental::filesystem::path c = std::experimental::filesystem::canonical(path, ec);
            return ec ? path : c.string();
        }

        std::shared_ptr<Document> current() {
            std::lock_guard<std::mutex> lock(mutex);
            return docs.empty() ? nullptr : docs[current_index];
        }

        /// Makes the document of path current, loading it if it is not loaded yet.
        std::shared_ptr<Document> open(const std::string &given_path) {
            const std::string path = canonicalPath(given_path);
            {
                std::lock_guard<std::mutex> lock(mutex);
                for (size_t i = 0; i < docs.size(); ++i)
                    if (docs[i]->path == path) {
                        current_index = i;
                        return docs[i];
                    }
            }
            std::shared_ptr<Document> doc = std::make_shared<Document>(path, params);
            std::lock_guard<std::mutex> lock(mutex);
            docs.push_back(doc);
            current_index = docs.size() - 1;
            return doc;
        }

        bool select(size_t index) {
            std::lock_guard<std::mutex> lock(mutex);
            if (index >= docs.size())
                return false;
            current_index = index;
            return true;
        }

        /// Reads document index from its file again and makes it current.
        std::shared_ptr<Document> reload(size_t index) {
            std::string path;
            {
                std::lock_guard<std::mutex> lock(mutex);
                if (index >= docs.size())
                    return nullptr;
                path = docs[index]->path;
            }
            std::shared_ptr<Document> doc = std::make_shared<Document>(path, params);
            std::lock_guard<std::mutex> lock(mutex);
            docs[index] = doc;
            current_index = index;
            return doc;
        }

        /// {"ok", "current", "loaded": [{id, path, name, nodes, edges, changed}], "available": [{path, name}], "dirs"}.
        /// A loaded file has changed if its modification time or size differs from when it was read.
        std::string filesJson() {
            std::vector<std::shared_ptr<Document>> snapshot;
            size_t cur;
            {
                std::lock_guard<std::mutex> lock(mutex);
                snapshot = docs;
                cur = current_index;
            }
            std::ostringstream os;
            os << "{\"ok\":true,\"current\":" << (snapshot.empty() ? -1 : (long long) cur) << ",\"loaded\":[";
            for (size_t i = 0; i < snapshot.size(); ++i) {
                const Document &d = *snapshot[i];
                os << (i ? "," : "") << "{\"id\":" << i << ",\"path\":\"" << jsonEscape(d.path) << "\",\"name\":\""
                   << jsonEscape(baseName(d.path)) << "\",\"nodes\":" << d.graph->nodeCount() << ",\"edges\":"
                   << d.graph->edgeCount() << ",\"changed\":" << (stampOf(d.path) == d.stamp ? "false" : "true") << "}";
            }
            os << "],\"available\":[";
            std::vector<std::string> files = availableFiles();
            for (size_t i = 0; i < files.size(); ++i)
                os << (i ? "," : "") << "{\"path\":\"" << jsonEscape(files[i]) << "\",\"name\":\""
                   << jsonEscape(relativeName(files[i])) << "\"}";
            os << "],\"dirs\":[";
            for (size_t i = 0; i < dirs.size(); ++i)
                os << (i ? "," : "") << "\"" << jsonEscape(dirs[i]) << "\"";
            os << "]}";
            return os.str();
        }

    private:
        FoldParams params;
        std::vector<std::string> dirs;
        std::mutex mutex;
        std::vector<std::shared_ptr<Document>> docs;
        size_t current_index = 0;

        static std::string baseName(const std::string &path) {
            size_t slash = path.find_last_of('/');
            return slash == std::string::npos ? path : path.substr(slash + 1);
        }

        /// The path relative to the browse directory containing it.
        std::string relativeName(const std::string &path) const {
            for (const std::string &dir : dirs)
                if (path.size() > dir.size() && path.compare(0, dir.size(), dir) == 0 && path[dir.size()] == '/')
                    return path.substr(dir.size() + 1);
            return path;
        }

        /// The .dot files under the browse directories (at most 8 levels deep), sorted by path.
        std::vector<std::string> availableFiles() const {
            namespace fs = std::experimental::filesystem;
            std::vector<std::string> res;
            for (const std::string &dir : dirs) {
                std::error_code ec;
                if (!fs::is_directory(dir, ec))
                    continue;
                for (fs::recursive_directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec)) {
                    if (it.depth() >= 8)
                        it.disable_recursion_pending();
                    if (fs::is_regular_file(it->status()) && it->path().extension() == ".dot")
                        res.push_back(it->path().string());
                }
            }
            std::sort(res.begin(), res.end());
            res.erase(std::unique(res.begin(), res.end()), res.end());
            return res;
        }
    };

    HttpResponse renderFoldView(const FoldedGraph &folded, const std::string &view, const std::string &engine,
                                bool hide_isolated) {
        std::string dot_text, title;
        size_t idx = view.size() > 1 ? std::strtoull(view.c_str() + 1, nullptr, 10) : 0;
        if (view == "top") {
            size_t hidden = 0;
            dot_text = folded.topDot(hide_isolated, hidden);
            title = "Folded graph (long >= " + fmtNumber(folded.longThreshold()) + "): " +
                    std::to_string(folded.topSize()) + " vertices (" + std::to_string(folded.longCount()) +
                    " long, " + std::to_string(folded.componentCount()) + " folded components, " +
                    std::to_string(folded.pathCount()) + " folded paths).";
            if (folded.longCount() == 0)
                title += " No vertex reaches the threshold (longest is " + fmtNumber(folded.maxVertexLength()) +
                         "), so nothing is cut: lower it.";
            if (hidden > 0)
                title += " " + std::to_string(hidden) + " isolated vertices hidden.";
        } else if (view[0] == 'P' && idx < folded.pathCount()) {
            dot_text = folded.pathDot(idx);
            title = folded.pathTitle(idx) + ". Dashed: neighbouring forks.";
        } else {
            return errorResponse("Unknown folded view " + view);
        }
        std::string svg = cachedRender(dot_text, engine);
        std::ostringstream os;
        os << "{\"ok\":true,\"kind\":\"fold\",\"view\":\"" << jsonEscape(view) << "\",\"long\":"
           << fmtNumber(folded.longThreshold()) << ",\"svg\":\"" << jsonEscape(svg)
           << "\",\"dot\":\"" << jsonEscape(dot_text) << "\",\"nodes\":[],\"frontier\":[],\"highlight\":[]"
           << ",\"truncated\":false,\"message\":\"" << jsonEscape(title) << "\"}";
        return jsonResponse(os.str());
    }

    HttpResponse handle(Workspace &ws, const HttpRequest &req);

//    Requests about the current document's graph.
    HttpResponse handleGraph(const Document &doc, const HttpRequest &req);

    HttpResponse handle(Workspace &ws, const HttpRequest &req) {
        if (req.path == "/" || req.path == "/index.html") {
            HttpResponse resp;
            resp.content_type = "text/html; charset=utf-8";
            resp.body = VIEWER_PAGE;
            return resp;
        }
        try {
            if (req.path == "/api/files")
                return jsonResponse(ws.filesJson());
            if (req.path == "/api/open") {
                std::string path = getString(req, "path");
                if (path.empty())
                    return errorResponse("No file given");
                if (access(path.c_str(), R_OK) != 0)
                    return errorResponse("Can not read " + path);
                ws.open(path);
                return jsonResponse(ws.filesJson());
            }
            if (req.path == "/api/select") {
                if (!ws.select(getNumber(req, "id", size_t(-1))))
                    return errorResponse("Unknown file");
                return jsonResponse(ws.filesJson());
            }
            if (req.path == "/api/reload") {
                if (!ws.reload(getNumber(req, "id", size_t(-1))))
                    return errorResponse("Unknown file");
                return jsonResponse(ws.filesJson());
            }
        } catch (const std::exception &e) {
            return errorResponse(e.what());
        }
        std::shared_ptr<Document> doc = ws.current();
        if (!doc)
            return errorResponse("No file loaded: choose one in the Files panel");
        return handleGraph(*doc, req);
    }

    HttpResponse handleGraph(const Document &doc, const HttpRequest &req) {
        const DotGraph &graph = *doc.graph;
        FoldCache &folds = *doc.folds;
        if (req.path == "/api/reference")
            return jsonResponse(doc.reference->json());
        if (req.path == "/api/fold") {
            std::string view = getString(req, "view", "top");
            std::shared_ptr<const FoldedGraph> folded = folds.get(getThreshold(req, folds));
            return renderFoldView(*folded, view.empty() ? "top" : view, getString(req, "engine", "dot"),
                                  getString(req, "hide_isolated", "1") != "0");
        }
        if (req.path == "/api/info") {
            std::ostringstream os;
            os << "{\"nodes\":" << graph.nodeCount() << ",\"edges\":" << graph.edgeCount()
               << ",\"long\":" << fmtNumber(folds.defaultThreshold()) << "}";
            return jsonResponse(os.str());
        }
        if (req.path == "/api/places") {
            std::ostringstream os;
            os << "{\"ok\":true,\"places\":[";
            const std::vector<Place> &places = graph.places();
            for (size_t i = 0; i < places.size(); ++i)
                os << (i ? "," : "") << "{\"id\":\"" << jsonEscape(places[i].id) << "\",\"title\":\""
                   << jsonEscape(places[i].title) << "\",\"size\":" << places[i].nodes.size() << "}";
            os << "]}";
            return jsonResponse(os.str());
        }
        std::string engine = getString(req, "engine", "dot");
        size_t limit = std::max<size_t>(1, getNumber(req, "limit", 300));
        if (req.path == "/api/query") {
            std::string mode = getString(req, "mode", "vertex");
            std::string query = getString(req, "query");
            size_t radius = getNumber(req, "radius", 1);
            Selection sel;
            if (mode == "index") { // a vertex clicked in a folded view: itself plus its neighbours
                size_t v = std::strtoull(query.c_str(), nullptr, 10);
                sel = graph.expand({v}, v, limit);
            } else if (mode == "component") { // a folded component clicked: its vertices in the original graph
                std::shared_ptr<const FoldedGraph> folded = folds.get(getThreshold(req, folds));
                size_t c = std::strtoull(query.c_str(), nullptr, 10);
                if (c >= folded->componentCount())
                    return errorResponse("Unknown component " + query);
                sel.nodes = folded->componentVertices(c);
                sel.message = folded->componentTitle(c) + ".";
            } else if (mode == "place") { // a place of interest marked in the file: exactly its vertices
                const std::vector<Place> &places = graph.places();
                auto it = std::find_if(places.begin(), places.end(), [&](const Place &p) {return p.id == query;});
                if (it == places.end())
                    return errorResponse("Unknown place " + query);
                sel.nodes = it->nodes;
                sel.message = it->title;
            } else if (mode == "path") {
                sel = graph.selectPath(query, radius, limit);
            } else {
                sel = graph.selectAround(query, radius, limit);
            }
            if (getString(req, "highlight", "1") == "0")
                sel.highlighted_edges.clear();
            return renderSelection(graph, sel, engine);
        }
        if (req.path == "/api/expand") {
            std::vector<size_t> current = getIndexList(req, "nodes", graph.nodeCount());
            size_t vertex = getNumber(req, "vertex", graph.nodeCount());
            Selection sel = graph.expand(current, vertex, limit);
            sel.highlighted_edges = getIndexList(req, "highlight", graph.edgeCount());
            return renderSelection(graph, sel, engine);
        }
        if (req.path == "/api/add") { // the current vertices plus one more (without its neighbours)
            Selection sel;
            sel.nodes = getIndexList(req, "nodes", graph.nodeCount());
            size_t vertex = getNumber(req, "vertex", graph.nodeCount());
            if (vertex >= graph.nodeCount())
                return errorResponse("Unknown vertex");
            if (std::find(sel.nodes.begin(), sel.nodes.end(), vertex) == sel.nodes.end())
                sel.nodes.push_back(vertex);
            sel.highlighted_edges = getIndexList(req, "highlight", graph.edgeCount());
            return renderSelection(graph, sel, engine);
        }
        HttpResponse resp;
        resp.status = 404;
        resp.body = "Not found";
        return resp;
    }
}

int main(int argc, char **argv) {
    std::string path;
    std::string host = "127.0.0.1";
    int port = 8080;
    FoldParams fold_params;
    std::string dump_top;
    std::vector<std::string> dirs;
    bool help = false;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        bool has_value = i + 1 < argc;
        if (arg == "--dir" && has_value) {
            std::string dir = argv[++i];
            while (dir.size() > 1 && dir.back() == '/')
                dir.pop_back();
            dirs.push_back(dir);
        } else if ((arg == "--port" || arg == "-p") && has_value) {
            port = std::atoi(argv[++i]);
        } else if (arg == "--host" && has_value) {
            host = argv[++i];
        } else if (arg == "--long" && has_value) {
            fold_params.long_threshold = std::atof(argv[++i]);
        } else if (arg == "--length-regex" && has_value) {
            fold_params.length_regex = argv[++i];
        } else if (arg == "--coverage-regex" && has_value) {
            fold_params.coverage_regex = argv[++i];
        } else if (arg == "--trunc-regex" && has_value) {
            fold_params.trunc_regex = argv[++i];
        } else if (arg == "--tip-coverage" && has_value) {
            fold_params.tip_min_coverage = std::atof(argv[++i]);
        } else if (arg == "--dump-top" && has_value) {
            dump_top = argv[++i];
        } else if (arg == "-h" || arg == "--help") {
            help = true;
            break;
        } else {
            path = arg;
        }
    }
//    Browse directories: the given ones, the initial file's directory and ./test_dots if it exists.
    if (!path.empty()) {
        size_t slash = path.find_last_of('/');
        dirs.push_back(slash == std::string::npos ? "." : path.substr(0, slash));
    }
    struct stat st{};
    if (stat("test_dots", &st) == 0 && S_ISDIR(st.st_mode))
        dirs.push_back("test_dots");
    if (help || (path.empty() && dirs.empty())) {
        std::cerr << "Usage: " << argv[0] << " [<graph.dot>] [options]\n"
                  << "  --dir DIR             offer the dot files under DIR for loading (repeatable; ./test_dots and\n"
                  << "                        the initial file's directory are always offered)\n"
                  << "  --port N              (default 8080)\n"
                  << "  --host ADDR           (default 127.0.0.1)\n"
                  << "  --long LEN            vertices at least this long are cut when folding (default 50000)\n"
                  << "  --length-regex RE     vertex length from its label, group 1 (default " << fold_params.length_regex << ")\n"
                  << "  --coverage-regex RE   vertex coverage from its label (default " << fold_params.coverage_regex << ")\n"
                  << "  --trunc-regex RE      sequence an edge adds beyond its start vertex, from its label (default "
                  << fold_params.trunc_regex << ")\n"
                  << "  --tip-coverage COV    dead ends with at least this coverage stay unfolded (default "
                  << fold_params.tip_min_coverage << ")\n";
        return 1;
    }
    try {
        Workspace ws(fold_params, dirs);
        if (!path.empty()) {
            std::shared_ptr<Document> doc = ws.open(path);
            std::shared_ptr<const FoldedGraph> folded = doc->folds->get(fold_params.long_threshold);
            if (!dump_top.empty()) {
                size_t hidden = 0;
                std::ofstream(dump_top) << folded->topDot(false, hidden);
                std::cerr << "Wrote folded graph to " << dump_top << std::endl;
                return 0;
            }
            // Start rendering the default top view now: for big graphs graphviz takes a while.
            std::thread([doc, folded]() {
                try {
                    renderFoldView(*folded, "top", "dot", true);
                    std::cerr << "Folded graph rendered" << std::endl;
                } catch (const std::exception &e) {
                    std::cerr << "Rendering folded graph failed: " << e.what() << std::endl;
                }
            }).detach();
        }
        for (const std::string &dir : dirs)
            std::cerr << "Offering the dot files under " << dir << std::endl;
        HttpServer server(host, port, [&ws](const HttpRequest &req) {
            return handle(ws, req);
        });
        std::cerr << "Serving on http://" << host << ":" << port << "/" << std::endl;
        server.run();
    } catch (const std::exception &e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
