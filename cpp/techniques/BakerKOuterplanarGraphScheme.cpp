#include "techniques/BakerKOuterplanarGraphScheme.hpp"

#include <algorithm>
#include <deque>
#include <memory>
#include <utility>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/boyer_myrvold_planar_test.hpp>

namespace Koala {

// One append-only arena per construction. Published paths own the arena and
// store indices, so they survive vector growth, forest copies, and moves.
class BakerBoundaryPath::Builder {
    std::shared_ptr<Storage> storage = std::make_shared<Storage>();

 public:
    BakerBoundaryPath prepend(NetworKit::node vertex, const BakerBoundaryPath &tail) {
        BakerBoundaryPath path;
        path.storage = storage;
        path.head = storage->size();
        path.length = tail.size() + 1;
        storage->push_back({vertex, tail.head});
        return path;
    }
};

namespace {
using NetworKit::node;
using Id = std::size_t;
constexpr Id nil = std::numeric_limits<Id>::max();
using Walk = std::vector<Id>;

struct Faces {
    Walk face;
    std::vector<Walk> walks;
    explicit Faces(const Walk &next) : face(next.size(), nil) {
        for (Id d = 0; d < next.size(); ++d) {
            if (next[d] == nil || face[d] != nil) continue;
            Walk w;
            Id e = d;
            do {
                face[e] = walks.size();
                w.push_back(e);
                e = next[e];
            } while (e != d);
            walks.push_back(std::move(w));
        }
    }
};

// Consecutive indices are opposite darts. next follows the face on a dart's left.
struct PlaneMap {
    std::vector<node> tail;
    Walk next, prev;
    std::vector<Walk> rotation;
    std::vector<bool> exterior;

    PlaneMap(const NetworKit::Graph &G, const BakerPlaneEmbedding &embedding)
        : rotation(G.upperNodeIdBound()) {
        if (embedding.rotation.size() != rotation.size())
            throw std::invalid_argument("Incorrect Baker rotation size");
        for (auto [u, v] : G.edgeRange()) {
            if (u == v) continue;
            rotation[u].push_back(tail.size());
            tail.push_back(u);
            rotation[v].push_back(tail.size());
            tail.push_back(v);
        }
        next.resize(tail.size());
        prev.resize(tail.size());
        exterior.resize(tail.size());
        // Scatter opposite endpoints for just one row at a time. This matches
        // prescribed incidences in linear time even on a permuted star.
        Walk by_neighbor(rotation.size(), nil);
        for (Id u = 0; u < rotation.size(); ++u) {
            if (rotation[u].size() != embedding.rotation[u].size())
                throw std::invalid_argument("Incomplete Baker rotation");
            for (auto e : rotation[u]) {
                auto v = tail[e ^ 1];
                if (by_neighbor[v] != nil) throw std::invalid_argument("Parallel input edges");
                by_neighbor[v] = e;
            }
            rotation[u].clear();
            for (auto v : embedding.rotation[u]) {
                if (v >= rotation.size() || by_neighbor[v] == nil)
                    throw std::invalid_argument("Invalid Baker rotation");
                rotation[u].push_back(by_neighbor[v]);
                by_neighbor[v] = nil;
            }
            auto &a = rotation[u];
            for (Id i = 0; i < a.size(); ++i) link(a[i] ^ 1, a[(i + 1) % a.size()]);
        }
    }

    void link(Id a, Id b) {
        next[a] = b;
        prev[b] = a;
    }

    // Split a face by joining the corners at the tails of a and b.
    Id diagonal(Id a, Id b, BakerFakeEdgeType type, BakerForest &forest) {
        auto d = tail.size(), pa = prev[a], pb = prev[b];
        forest.fakeEdges.push_back({tail[a], tail[b], type});
        tail.push_back(tail[a]);
        tail.push_back(tail[b]);
        next.resize(d + 2);
        prev.resize(d + 2);
        exterior.resize(d + 2);
        link(pa, d);
        link(d, b);
        link(pb, d ^ 1);
        link(d ^ 1, a);
        return d;
    }

    void rotations() {
        for (auto &row : rotation) {
            if (row.empty()) continue;
            Id start = row[0], e = start;
            row.clear();
            do {
                row.push_back(e);
                e = next[e ^ 1];
            } while (e != start);
        }
    }
};

BakerPlaneEmbedding embed(const NetworKit::Graph &G) {
    if (G.isDirected()) throw std::invalid_argument("Baker requires an undirected graph");
    BakerPlaneEmbedding result;
    result.rotation.resize(G.upperNodeIdBound());
    if (!G.numberOfEdges()) return result;
    // Use the same planarity primitive as PlanarGraphTools, with dense vertex
    // descriptors and edge occurrences preserved for rotation validation.
    using Graph = boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS>;
    using Edge = boost::graph_traits<Graph>::edge_descriptor;
    Graph plane(G.numberOfNodes());
    Walk local(G.upperNodeIdBound());
    std::vector<node> global;
    for (auto u : G.nodeRange()) {
        local[u] = global.size();
        global.push_back(u);
    }
    for (auto [u, v] : G.edgeRange())
        if (u != v) boost::add_edge(local[u], local[v], plane);
    std::vector<std::vector<Edge>> rotation(global.size());
    if (!boost::boyer_myrvold_planarity_test(
            boost::boyer_myrvold_params::graph = plane,
            boost::boyer_myrvold_params::embedding = rotation.data()))
        throw std::invalid_argument("Baker requires a planar graph");
    for (Id i = 0; i < global.size(); ++i) {
        for (auto e : rotation[i]) {
            auto a = boost::source(e, plane), b = boost::target(e, plane);
            result.rotation[global[i]].push_back(global[a == i ? b : a]);
        }
    }
    return result;
}

std::vector<NetworKit::count> levels(
    const NetworKit::Graph &G, PlaneMap &map,
    const std::vector<node> *prescribed) {
    Faces faces(map.next);
    const auto bound = G.upperNodeIdBound();
    Walk component(bound, nil), vertex_count, edge_count, selected, requested, face_count;
    std::vector<bool> marked(bound);
    std::vector<NetworKit::count> level(bound);
    for (auto start : G.nodeRange()) {
        if (component[start] != nil) continue;
        Id c = vertex_count.size();
        Walk work{start};
        component[start] = c;
        Id n = 0, m = 0;
        while (!work.empty()) {
            auto u = work.back();
            work.pop_back();
            ++n;
            m += map.rotation[u].size();
            for (auto d : map.rotation[u]) {
                auto v = map.tail[d ^ 1];
                if (component[v] != nil) continue;
                component[v] = c;
                work.push_back(v);
            }
        }
        vertex_count.push_back(n);
        edge_count.push_back(m / 2);
    }
    selected.resize(vertex_count.size(), nil);
    requested.resize(vertex_count.size());
    face_count.resize(vertex_count.size());
    if (prescribed) {
        for (auto u : *prescribed) {
            if (!G.hasNode(u)) throw std::invalid_argument("Unknown exterior vertex");
            if (!marked[u]) ++requested[component[u]];
            marked[u] = true;
        }
    }
    Walk seen(bound, nil);
    for (Id i = 0; i < faces.walks.size(); ++i) {
        const auto &w = faces.walks[i];
        Id c = component[map.tail[w.front()]];
        ++face_count[c];
        Id distinct = 0, matches = 0;
        for (auto d : w) {
            auto u = map.tail[d];
            if (seen[u] == i) continue;
            seen[u] = i;
            ++distinct;
            matches += marked[u];
        }
        if (prescribed && (matches != requested[c] || matches != distinct)) continue;
        auto &s = selected[c];
        if (s == nil || w.size() > faces.walks[s].size()) s = i;
    }
    std::deque<node> queue;
    for (auto u : G.nodeRange()) {
        auto c = component[u];
        if (map.rotation[u].empty()) {
            if (prescribed && !marked[u]) throw std::invalid_argument("Missing isolated vertex");
            level[u] = 1;
        } else if (selected[c] == nil || vertex_count[c] + face_count[c] != edge_count[c] + 2) {
            throw std::invalid_argument("Invalid planar embedding or exterior face");
        }
    }
    for (auto s : selected) {
        if (s == nil) continue;
        for (auto d : faces.walks[s]) {
            map.exterior[d] = true;
            auto u = map.tail[d];
            if (!level[u]) {
                level[u] = 1;
                queue.push_back(u);
            }
        }
    }
    // Peeling a vertex exposes every incident face. Its other vertices become
    // exposed at the next peel. A face is scanned only at its earliest exposure.
    std::vector<bool> open(faces.walks.size());
    while (!queue.empty()) {
        auto u = queue.front();
        queue.pop_front();
        for (auto d : map.rotation[u]) {
            auto s = faces.face[d];
            if (open[s]) continue;
            open[s] = true;
            for (auto e : faces.walks[s]) {
                auto v = map.tail[e];
                if (level[v]) continue;
                level[v] = level[u] + 1;
                queue.push_back(v);
            }
        }
    }
    return level;
}

// Section 4.1. Ear clipping both connects upper components across alternating
// faces and triangulates the intervening region. The edge type records its role.
void triangulateRegion(PlaneMap &m, BakerForest &f, const Walk &w, std::vector<bool> &live) {
    auto level = [&](Id d) { return f.levels[m.tail[d]]; };
    if (std::all_of(w.begin(), w.end(), [&](Id d) { return level(d) == level(w[0]); }))
        return;
    // First clip mixed ears. If the remaining polygon alternates levels,
    // clipping a low corner joins two high runs across that corner.
    // Both sides of a diagonal across an alternating face contain lower
    // corners. Those corners can reach the exterior through lower levels.
    // A preexisting upper-level path between the endpoints would close a
    // separating cycle, so the diagonal joins distinct upper components.
    std::deque<Id> mixed, low;
    auto classify = [&](Id ear) {
        auto a = m.prev[ear], b = m.next[ear];
        if (level(a) != level(b)) mixed.push_back(ear);
        else if (level(ear) < level(a) && m.tail[a] != m.tail[b]) low.push_back(ear);
    };
    for (auto e : w) classify(e);
    for (auto length = w.size(); length > 3;) {
        if (mixed.empty() && low.empty())
            throw std::logic_error("No diagonal in Baker interlevel face");
        auto &queue = mixed.empty() ? low : mixed;
        auto ear = queue.front();
        queue.pop_front();
        if (!live[ear]) continue;
        auto a = m.prev[ear], b = m.next[ear];
        if ((level(a) != level(b)) != (&queue == &mixed)) continue;
        if (level(a) == level(b) && (level(a) <= level(ear) || m.tail[a] == m.tail[b]))
            continue;
        auto type = level(a) == level(b) ? BakerFakeEdgeType::CONNECTIVITY
                                          : BakerFakeEdgeType::TRIANGULATION;
        auto d = m.diagonal(a, b, type, f);
        live[a] = live[ear] = false;
        live.resize(m.tail.size(), true);
        --length;
        classify(m.prev[d]);
        classify(d);
        classify(b);
    }
}

void triangulateRegions(PlaneMap &m, BakerForest &f) {
    Faces faces(m.next);
    std::vector<bool> live(m.tail.size(), true);
    for (const auto &w : faces.walks) triangulateRegion(m, f, w, live);
    m.rotations();
}

// Rotation restricted to single levels. following[d] locates the next
// same-level incidence even when d is a spoke between consecutive levels.
struct LevelEmbedding {
    Walk next, following, preceding;
    Faces faces;
    LevelEmbedding(const PlaneMap &m, const BakerForest &f)
        : next(m.tail.size(), nil), following(next), preceding(next), faces(Walk{}) {
        for (const auto &row : m.rotation) {
            Id last = nil;
            for (auto e : row)
                if (f.levels[m.tail[e]] == f.levels[m.tail[e ^ 1]]) last = e;
            if (last == nil) continue;
            for (auto e : row) {
                preceding[e] = last;
                if (f.levels[m.tail[e]] == f.levels[m.tail[e ^ 1]]) {
                    next[last ^ 1] = e;
                    last = e;
                }
            }
            last = next[last ^ 1];
            for (auto it = row.rbegin(); it != row.rend(); ++it) {
                following[*it] = last;
                if (f.levels[m.tail[*it]] == f.levels[m.tail[*it ^ 1]]) last = *it;
            }
        }
        faces = Faces(next);
    }
};

void doubleBridges(PlaneMap &m, BakerForest &f) {
    LevelEmbedding rings(m, f);
    for (Id e = 0; e < rings.next.size(); e += 2) {
        if (rings.next[e] == nil || rings.faces.face[e] != rings.faces.face[e ^ 1]) continue;
        auto successor = m.next[e];
        auto copy = m.diagonal(e, successor, BakerFakeEdgeType::BRIDGE_COPY, f);
        m.exterior[copy] = m.exterior[e];
        m.exterior[e] = false;
    }
    m.rotations();
}

struct TreeBuilder {
    PlaneMap &m;
    BakerForest &f;
    LevelEmbedding rings;
    Walk component, face_vertex, position, base;
    std::vector<Walk> leaf_darts;
    BakerBoundaryPath::Builder paths;
    Walk attachment;
    std::vector<bool> visited_face;

    TreeBuilder(PlaneMap &map, BakerForest &forest)
        : m(map), f(forest), rings(m, f), component(f.levels.size(), nil),
          face_vertex(rings.faces.walks.size(), nil), position(m.tail.size(), nil),
          base(face_vertex), attachment(m.tail.size(), nil), visited_face(face_vertex.size()) {}

    void collectLevelComponents(const NetworKit::Graph &G) {
        for (auto u : G.nodeRange()) {
            if (component[u] != nil) continue;
            auto id = f.trees.size();
            f.trees.emplace_back();
            auto &t = f.trees.back();
            t.level = f.levels[u];
            t.component.push_back(u);
            component[u] = id;
            for (Id i = 0; i < t.component.size(); ++i) {
                for (auto e : m.rotation[t.component[i]]) {
                    auto v = m.tail[e ^ 1];
                    if (rings.next[e] == nil || component[v] != nil) continue;
                    component[v] = id;
                    t.component.push_back(v);
                }
            }
        }
        leaf_darts.resize(f.trees.size());
    }

    // Traverse the weak dual in each block. A newly encountered block at a
    // cutpoint starts immediately after the preceding exterior-edge occurrence.
    void buildFaceTree(BakerFaceTree &t, Id first, Id exterior) {
        struct Frame {
            Id vertex, dart, stop;
            bool branches;
        };
        std::vector<Frame> stack;
        auto enter = [&](Id d, Id incoming, Id parent) {
            auto face = rings.faces.face[d];
            auto id = t.vertices.size();
            t.vertices.emplace_back();
            if (parent != nil) {
                t.vertices[id].parent = parent;
                t.vertices[parent].children.push_back(id);
            }
            face_vertex[face] = id;
            base[face] = incoming == nil ? rings.preceding[d] ^ 1 : incoming;
            stack.push_back({id, d, incoming == nil ? d : incoming, false});
        };
        enter(first, nil, nil);
        while (!stack.empty()) {
            auto &frame = stack.back();
            auto id = frame.vertex, e = frame.dart;
            if (!frame.branches) {
                position[e] = t.vertices[id].children.size();
                frame.branches = true;
                if (rings.faces.face[e ^ 1] != exterior) {
                    enter(rings.next[e ^ 1], e ^ 1, id);
                    continue;
                }
                auto child = t.vertices.size();
                t.vertices.emplace_back();
                auto &leaf = t.vertices.back();
                leaf.parent = id;
                t.vertices[id].children.push_back(child);
                leaf.type = BakerFaceTreeVertexType::EXTERIOR_EDGE;
                leaf.labelLeft = m.tail[e];
                leaf.labelRight = m.tail[e ^ 1];
                t.leaves.push_back(child);
                leaf_darts[component[leaf.labelLeft]].push_back(e);
            }
            if (attachment[e] != nil) {
                auto d = std::exchange(attachment[e], nil);
                enter(d, nil, id);
                continue;
            }
            frame.dart = rings.next[e];
            frame.branches = false;
            if (frame.dart != frame.stop) continue;
            auto &v = t.vertices[id];
            v.labelLeft = t.vertices[v.children.front()].labelLeft;
            v.labelRight = t.vertices[v.children.back()].labelRight;
            if (frame.stop == base[rings.faces.face[e]])
                position[frame.stop] = v.children.size();
            stack.pop_back();
        }
    }

    // Section 4.1 chooses the root corner relative to its enclosing face.
    Id chooseRootEdge(Id id) {
        auto &t = f.trees[id];
        Id first = nil;
        if (t.level == 1) {
            f.roots.push_back(id);
            for (auto x : t.component) {
                for (auto e : m.rotation[x]) {
                    if (m.exterior[e]) first = e ^ 1;
                }
            }
        } else {
            Id spoke = nil;
            for (auto x : t.component) {
                for (auto e : m.rotation[x])
                    if (f.levels[m.tail[e ^ 1]] < t.level) spoke = e ^ 1;
            }
            auto enclosing = rings.following[spoke];
            auto parent_face = rings.faces.face[enclosing];
            t.enclosingTree = component[m.tail[spoke]];
            t.enclosingVertex = face_vertex[parent_face];
            auto &parent = f.trees[*t.enclosingTree].vertices.at(*t.enclosingVertex);
            parent.enclosedTree = id;
            // base is either the closing chord or the final face edge into x.
            auto anchor = m.next[base[parent_face]];
            first = rings.preceding[anchor ^ 1];
        }
        return first;
    }

    // Section 3 joins the face trees of blocks in exterior-walk order.
    void findBlockAttachments(Id first, Id exterior) {
        Id e = first, previous = nil;
        do {
            auto s = rings.faces.face[e];
            if (!visited_face[s]) {
                if (previous != nil) attachment[previous] = e;
                Walk work{s};
                visited_face[s] = true;
                while (!work.empty()) {
                    auto face = work.back();
                    work.pop_back();
                    for (auto d : rings.faces.walks[face]) {
                        auto neighbor = rings.faces.face[d ^ 1];
                        if (neighbor == exterior || visited_face[neighbor]) continue;
                        visited_face[neighbor] = true;
                        work.push_back(neighbor);
                    }
                }
            }
            previous = e;
            // Reverse the exterior face walk in constant time.
            e = rings.preceding[e ^ 1];
        } while (e != first);
    }

    void buildComponentTree(Id id) {
        auto first = chooseRootEdge(id);
        auto &t = f.trees[id];
        if (t.component.size() == 1) {
            t.vertices.emplace_back();
            auto &v = t.vertices.front();
            v.type = BakerFaceTreeVertexType::SINGLETON;
            v.labelLeft = v.labelRight = t.component.front();
        } else {
            auto exterior = rings.faces.face.at(first ^ 1);
            findBlockAttachments(first, exterior);
            buildFaceTree(t, first, exterior);
        }
    }

    // Section 4.2. The triangle corner gives the least cut in the dividing
    // sector; consecutive leaves may use the same cut.
    void computeDividingPoints(Id id) {
        auto &t = f.trees[id];
        const auto &p = f.trees[*t.enclosingTree];
        const auto &children = p.vertices[*t.enclosingVertex].children;
        Id previous = 0;
        for (Id i = 0; i < t.leaves.size(); ++i) {
            Id e = leaf_darts[id][i];
            // Figure 13 in Baker's paper contains an error in the rule for p.
            // Choosing the first vertex adjacent to y can select the opening
            // occurrence of a closed face walk when the spoke to y meets the
            // closing occurrence. This can omit an intervening spoke from x.
            // The lower corner of the triangle on this side of (x,y) separates
            // the spokes from x and y. Its dart identifies the correct occurrence
            // even at cutpoints and doubled bridges.
            Id spoke = m.next[e ^ 1] ^ 1;
            Id middle = position[rings.following[spoke]];
            if (middle < previous && p.vertices[children[0]].labelLeft == m.tail[spoke])
                middle = children.size();
            if (middle < previous || middle > children.size())
                throw std::logic_error("Nonmonotone Baker dividing points");
            t.vertices[t.leaves[i]].middleBoundaryIndex = middle;
            previous = middle;
        }
    }

    // F1 gives the leaf intervals; F2 takes the outermost cuts of the children.
    void computeBoundaryIndices(Id id) {
        auto &t = f.trees[id];
        const auto &p = f.trees[*t.enclosingTree];
        auto end = p.vertices[*t.enclosingVertex].children.size();
        if (t.leaves.empty()) t.vertices.front().rightBoundaryIndex = end;
        Id left = 0;
        for (auto v : t.leaves) {
            auto &leaf = t.vertices[v];
            leaf.leftBoundaryIndex = left;
            left = leaf.middleBoundaryIndex;
            leaf.rightBoundaryIndex = v == t.leaves.back() ? end : left;
        }
        for (Id i = t.vertices.size(); i-- > 0;) {
            auto &v = t.vertices[i];
            if (v.children.empty()) continue;
            v.leftBoundaryIndex = t.vertices[v.children.front()].leftBoundaryIndex;
            v.rightBoundaryIndex = t.vertices[v.children.back()].rightBoundaryIndex;
        }
    }

    // Section 4.2, B1-B2. Extend the enclosing cuts by one occurrence per side.
    void computeSliceBoundaries(Id id) {
        auto &t = f.trees[id];
        for (Id i = t.vertices.size(); i-- > 0;) {
            auto &v = t.vertices[i];
            auto cut = [&](Id j) {
                return t.enclosingTree ? f.trees[*t.enclosingTree].cut(*t.enclosingVertex, j)
                                       : BakerBoundaryPath{};
            };
            v.boundary = {paths.prepend(v.labelLeft, cut(v.leftBoundaryIndex)),
                          paths.prepend(v.labelRight, cut(v.rightBoundaryIndex))};
        }
    }

    void buildLevelTrees(const NetworKit::Graph &G) {
        collectLevelComponents(G);
        std::vector<Walk> by_level(f.outerplanarity() + 1);
        for (Id i = 0; i < f.trees.size(); ++i) by_level[f.trees[i].level].push_back(i);
        for (const auto &row : by_level) {
            for (auto id : row) {
                buildComponentTree(id);
                if (f.trees[id].enclosingTree) {
                    computeDividingPoints(id);
                    computeBoundaryIndices(id);
                }
                computeSliceBoundaries(id);
            }
        }
    }
};

BakerForest prepare(
    const NetworKit::Graph &G, BakerPlaneEmbedding embedding,
    const std::vector<node> *outer, bool slices) {
    if (G.isDirected()) throw std::invalid_argument("Baker requires an undirected graph");
    PlaneMap m(G, embedding);
    BakerForest f(levels(G, m, outer));
    f.embedding = std::move(embedding);
    if (slices) {
        triangulateRegions(m, f);
        doubleBridges(m, f);
        TreeBuilder(m, f).buildLevelTrees(G);
        BakerOriginalEdges edges(G);
        for (auto &tree : f.trees)
            for (auto &v : tree.vertices)
                v.originalLabelEdge = edges.hasEdge(v.labelLeft, v.labelRight);
        if (!f.hasTwoKBoundaryBound()) throw std::logic_error("Invalid Baker slice boundary");
    }
    return f;
}
}  // namespace

BakerOriginalEdges::BakerOriginalEdges(const NetworKit::Graph &G)
    : graph(G), later(G.upperNodeIdBound()), loops(later.size()) {
    Walk degree(later.size()), queue;
    std::vector<bool> removed(later.size());
    for (auto u : G.nodeRange()) {
        for (auto v : G.neighborRange(u)) {
            if (u == v) {
                loops[u] = true;
            } else {
                ++degree[u];
            }
        }
        if (degree[u] <= 5) queue.push_back(u);
    }
    while (!queue.empty()) {
        auto u = queue.back();
        queue.pop_back();
        removed[u] = true;
        for (auto v : G.neighborRange(u)) {
            if (removed[v]) continue;
            later[u].push_back(v);
            if (--degree[v] == 5) queue.push_back(v);
        }
    }
}

BakerSharedCut::BakerSharedCut(const BakerOriginalEdges &graph, const BakerSliceBoundary &b)
    : vertices{b.left.front()}, separate_tops(b.left.front() != b.right.front()) {
    if (separate_tops) vertices.push_back(b.right.front());
    auto first_lower = vertices.size();
    vertices.insert(vertices.end(), b.left.begin() + 1, b.left.end());
    auto add = [&](std::size_t a, std::size_t c) {
        if (graph.hasEdge(vertices[a], vertices[c])) edges.emplace_back(a, c);
    };
    for (std::size_t i = 0; i < vertices.size(); ++i) add(i, i);
    if (separate_tops) add(0, 1);
    if (first_lower < vertices.size()) {
        for (std::size_t i = 0; i < first_lower; ++i) add(i, first_lower);
        for (std::size_t i = first_lower + 1; i < vertices.size(); ++i) add(i - 1, i);
    }
}

std::vector<std::size_t> decodeBakerStates(
    std::size_t key, std::size_t radix, std::size_t length) {
    std::vector<std::size_t> states(length);
    for (auto i = length; i > 0; --i) {
        states[i - 1] = key % radix;
        key /= radix;
    }
    return states;
}

std::size_t BakerForest::width() const {
    std::size_t result = 0;
    for (const auto &tree : trees)
        for (const auto &v : tree.vertices) result = std::max(result, v.boundary.size());
    return result;
}

bool BakerForest::hasTwoKBoundaryBound() const {
    for (const auto &tree : trees) {
        if (tree.level == 0 || tree.level > depth) return false;
        for (const auto &v : tree.vertices) {
            if (v.boundary.left.size() != tree.level || v.boundary.right.size() != tree.level)
                return false;
            auto l = v.boundary.left.front(), r = v.boundary.right.front();
            if (l >= levels.size() || r >= levels.size()
                || levels[l] != tree.level || levels[r] != tree.level) return false;
            // Each suffix is another checked side, exactly one level shorter.
            if (tree.level == 1) continue;
            if (!tree.enclosingTree || !tree.enclosingVertex) return false;
            const auto &p = trees[*tree.enclosingTree];
            auto face = *tree.enclosingVertex;
            if (!v.boundary.left.hasTail(p.cut(face, v.leftBoundaryIndex))
                || !v.boundary.right.hasTail(p.cut(face, v.rightBoundaryIndex))) return false;
        }
    }
    return true;
}

BakerForest buildBakerLayers(const NetworKit::Graph &G) {
    return prepare(G, embed(G), nullptr, false);
}
BakerForest buildBakerForest(const NetworKit::Graph &G) {
    return prepare(G, embed(G), nullptr, true);
}
BakerForest buildBakerForest(const NetworKit::Graph &G, const std::vector<node> &outer) {
    return prepare(G, embed(G), &outer, true);
}
BakerForest buildBakerForest(
    const NetworKit::Graph &G, const BakerPlaneEmbedding &embedding,
    const std::vector<node> &outer) {
    return prepare(G, embedding, &outer, true);
}
}  // namespace Koala
