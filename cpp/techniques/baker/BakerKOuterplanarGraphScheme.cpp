#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"

#include <algorithm>
#include <deque>
#include <memory>
#include <utility>
#include <vector>

namespace Koala {

// One append-only arena per construction. Published paths own the arena and
// store indices, so they survive vector growth, forest copies, and moves.
class BakerBoundaryPath::Builder {
    std::shared_ptr<std::vector<Link>> storage = std::make_shared<std::vector<Link>>();

 public:
    /** Return a path starting with vertex and sharing the suffix of tail. */
    BakerBoundaryPath prepend(NetworKit::node vertex, const BakerBoundaryPath &tail) {
        BakerBoundaryPath path;
        path.storage = storage;
        path.head = storage->size();
        path.length = tail.size() + 1;
        storage->push_back({vertex, tail.head});
        return path;
    }
};

constexpr auto nil = NetworKit::none;

// Section 4.1. Ear clipping both connects upper components across alternating
// faces and triangulates the intervening region. The edge type records its role.
static void triangulate_region(
    PlanarGraphTools::PlaneMap &m, BakerForest &f, const PlanarGraphTools::Walk &w,
    std::vector<bool> &live) {
    auto level = [&](PlanarGraphTools::Dart d) { return f.levels[m.tail[d]]; };
    if (std::all_of(
            w.begin(), w.end(), [&](PlanarGraphTools::Dart d) { return level(d) == level(w[0]); }))
        return;
    // First clip mixed ears. If the remaining polygon alternates levels,
    // clipping a low corner joins two high runs across that corner.
    // Both sides of a diagonal across an alternating face contain lower
    // corners. Those corners can reach the exterior through lower levels.
    // A preexisting upper-level path between the endpoints would close a
    // separating cycle, so the diagonal joins distinct upper components.
    std::deque<PlanarGraphTools::Dart> mixed, low;
    auto classify = [&](PlanarGraphTools::Dart ear) {
        auto a = m.prev[ear], b = m.next[ear];
        if (level(a) != level(b)) mixed.push_back(ear);
        else if (level(ear) < level(a) && m.tail[a] != m.tail[b]) low.push_back(ear);
    };
    for (auto e : w) classify(e);
    for (auto length = w.size(); length > 3;) {
        if (mixed.empty() && low.empty())
            throw std::logic_error("No diagonal in Baker interlevel face");
        auto& queue = mixed.empty() ? low : mixed;
        auto ear = queue.front();
        queue.pop_front();
        if (!live[ear]) continue;
        auto a = m.prev[ear], b = m.next[ear];
        if ((level(a) != level(b)) != (&queue == &mixed)) continue;
        if (level(a) == level(b) && (level(a) <= level(ear) || m.tail[a] == m.tail[b]))
            continue;
        auto type = level(a) == level(b) ? BakerFakeEdgeType::CONNECTIVITY
                                          : BakerFakeEdgeType::TRIANGULATION;
        f.fakeEdges.push_back({m.tail[a], m.tail[b], type});
        auto d = m.diagonal(a, b);
        live[a] = live[ear] = false;
        live.resize(m.tail.size(), true);
        --length;
        classify(m.prev[d]);
        classify(d);
        classify(b);
    }
}

static void triangulate_regions(PlanarGraphTools::PlaneMap &m, BakerForest &f) {
    PlanarGraphTools::Faces faces(m.next);
    std::vector<bool> live(m.tail.size(), true);
    for (const auto& w : faces.walks) triangulate_region(m, f, w, live);
    m.rotations();
}

// Rotation restricted to single levels. following[d] locates the next
// same-level incidence even when d is a spoke between consecutive levels.
struct BakerLevelEmbedding {
    PlanarGraphTools::Walk next, following, preceding;
    PlanarGraphTools::Faces faces;
    BakerLevelEmbedding(const PlanarGraphTools::PlaneMap &m, const BakerForest &f)
        : next(m.tail.size(), nil), following(next), preceding(next),
          faces(PlanarGraphTools::Walk{}) {
        for (const auto& row : m.rotation) {
            PlanarGraphTools::Dart last = nil;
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
        faces = PlanarGraphTools::Faces(next);
    }
};

static void double_bridges(PlanarGraphTools::PlaneMap &m, BakerForest &f) {
    BakerLevelEmbedding rings(m, f);
    for (PlanarGraphTools::Dart e = 0; e < rings.next.size(); e += 2) {
        if (rings.next[e] == nil || rings.faces.face[e] != rings.faces.face[e ^ 1]) continue;
        auto successor = m.next[e];
        f.fakeEdges.push_back({m.tail[e], m.tail[successor], BakerFakeEdgeType::BRIDGE_COPY});
        auto copy = m.diagonal(e, successor);
        m.exterior[copy] = m.exterior[e];
        m.exterior[e] = false;
    }
    m.rotations();
}

struct BakerTreeBuilder {
    PlanarGraphTools::PlaneMap& m;
    BakerForest& f;
    BakerLevelEmbedding rings;
    std::vector<NetworKit::index> component, face_vertex, position;
    PlanarGraphTools::Walk base;
    std::vector<PlanarGraphTools::Walk> leaf_darts;
    BakerBoundaryPath::Builder paths;
    PlanarGraphTools::Walk attachment;
    std::vector<bool> visited_face;

    BakerTreeBuilder(PlanarGraphTools::PlaneMap &map, BakerForest &forest)
        : m(map), f(forest), rings(m, f), component(f.levels.size(), nil),
          face_vertex(rings.faces.walks.size(), nil), position(m.tail.size(), nil),
          base(face_vertex), attachment(m.tail.size(), nil), visited_face(face_vertex.size()) {}

    void build_level_trees(const NetworKit::Graph &graph) {
        collect_level_components(graph);
        std::vector<std::vector<NetworKit::index>> by_level(f.outerplanarity() + 1);
        for (NetworKit::index i = 0; i < f.trees.size(); ++i)
            by_level[f.trees[i].level].push_back(i);
        for (const auto& row : by_level) {
            for (auto id : row) {
                build_component_tree(id);
                if (f.trees[id].enclosingTree) {
                    compute_dividing_points(id);
                    compute_boundary_indices(id);
                }
                compute_slice_boundaries(id);
            }
        }
    }

    void collect_level_components(const NetworKit::Graph &graph) {
        for (auto u : graph.nodeRange()) {
            if (component[u] != nil) continue;
            auto id = f.trees.size();
            f.trees.emplace_back();
            auto& t = f.trees.back();
            t.level = f.levels[u];
            t.component.push_back(u);
            component[u] = id;
            for (std::size_t i = 0; i < t.component.size(); ++i) {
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

    void build_component_tree(NetworKit::index id) {
        auto first = choose_root_edge(id);
        auto& t = f.trees[id];
        if (t.component.size() == 1) {
            t.vertices.emplace_back();
            auto& v = t.vertices.front();
            v.type = BakerFaceTreeVertexType::SINGLETON;
            v.labelLeft = v.labelRight = t.component.front();
        } else {
            auto exterior = rings.faces.face.at(first ^ 1);
            find_block_attachments(first, exterior);
            build_face_tree(t, first, exterior);
        }
    }

    // Section 4.1 chooses the root corner relative to its enclosing face.
    PlanarGraphTools::Dart choose_root_edge(NetworKit::index id) {
        auto& t = f.trees[id];
        PlanarGraphTools::Dart first = nil;
        if (t.level == 1) {
            f.roots.push_back(id);
            for (auto x : t.component) {
                for (auto e : m.rotation[x]) {
                    if (m.exterior[e]) first = e ^ 1;
                }
            }
        } else {
            PlanarGraphTools::Dart spoke = nil;
            for (auto x : t.component) {
                for (auto e : m.rotation[x])
                    if (f.levels[m.tail[e ^ 1]] < t.level) spoke = e ^ 1;
            }
            auto enclosing = rings.following[spoke];
            auto parent_face = rings.faces.face[enclosing];
            t.enclosingTree = component[m.tail[spoke]];
            t.enclosingVertex = face_vertex[parent_face];
            auto& parent = f.trees[*t.enclosingTree].vertices.at(*t.enclosingVertex);
            parent.enclosedTree = id;
            // base is either the closing chord or the final face edge into x.
            auto anchor = m.next[base[parent_face]];
            first = rings.preceding[anchor ^ 1];
        }
        return first;
    }

    // Section 3 joins the face trees of blocks in exterior-walk order.
    void find_block_attachments(PlanarGraphTools::Dart first, NetworKit::index exterior) {
        PlanarGraphTools::Dart e = first, previous = nil;
        do {
            auto s = rings.faces.face[e];
            if (!visited_face[s]) {
                if (previous != nil) attachment[previous] = e;
                std::vector<NetworKit::index> work{s};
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

    // Traverse the weak dual in each block. A newly encountered block at a
    // cutpoint starts immediately after the preceding exterior-edge occurrence.
    void build_face_tree(
        BakerFaceTree &t, PlanarGraphTools::Dart first, NetworKit::index exterior) {
        struct Frame {
            NetworKit::index vertex;
            PlanarGraphTools::Dart dart, stop;
            bool branches;
        };
        std::vector<Frame> stack;
        auto enter = [&](
            PlanarGraphTools::Dart d, PlanarGraphTools::Dart incoming, NetworKit::index parent) {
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
            auto& frame = stack.back();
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
                auto& leaf = t.vertices.back();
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
            auto& v = t.vertices[id];
            v.labelLeft = t.vertices[v.children.front()].labelLeft;
            v.labelRight = t.vertices[v.children.back()].labelRight;
            if (frame.stop == base[rings.faces.face[e]])
                position[frame.stop] = v.children.size();
            stack.pop_back();
        }
    }

    // Section 4.2. The triangle corner gives the least cut in the dividing
    // sector; consecutive leaves may use the same cut.
    void compute_dividing_points(NetworKit::index id) {
        auto& t = f.trees[id];
        const auto& p = f.trees[*t.enclosingTree];
        const auto& children = p.vertices[*t.enclosingVertex].children;
        NetworKit::index previous = 0;
        for (std::size_t i = 0; i < t.leaves.size(); ++i) {
            PlanarGraphTools::Dart e = leaf_darts[id][i];
            // Figure 13 in Baker's paper contains an error in the rule for p.
            // Choosing the first vertex adjacent to y can select the opening
            // occurrence of a closed face walk when the spoke to y meets the
            // closing occurrence. This can omit an intervening spoke from x.
            // The lower corner of the triangle on this side of (x,y) separates
            // the spokes from x and y. Its dart identifies the correct occurrence
            // even at cutpoints and doubled bridges.
            PlanarGraphTools::Dart spoke = m.next[e ^ 1] ^ 1;
            NetworKit::index middle = position[rings.following[spoke]];
            if (middle < previous && p.vertices[children[0]].labelLeft == m.tail[spoke])
                middle = children.size();
            if (middle < previous || middle > children.size())
                throw std::logic_error("Nonmonotone Baker dividing points");
            t.vertices[t.leaves[i]].middleBoundaryIndex = middle;
            previous = middle;
        }
    }

    // F1 gives the leaf intervals; F2 takes the outermost cuts of the children.
    void compute_boundary_indices(NetworKit::index id) {
        auto& t = f.trees[id];
        const auto& p = f.trees[*t.enclosingTree];
        auto end = p.vertices[*t.enclosingVertex].children.size();
        if (t.leaves.empty()) t.vertices.front().rightBoundaryIndex = end;
        NetworKit::index left = 0;
        for (auto v : t.leaves) {
            auto& leaf = t.vertices[v];
            leaf.leftBoundaryIndex = left;
            left = leaf.middleBoundaryIndex;
            leaf.rightBoundaryIndex = v == t.leaves.back() ? end : left;
        }
        for (std::size_t i = t.vertices.size(); i-- > 0;) {
            auto& v = t.vertices[i];
            if (v.children.empty()) continue;
            v.leftBoundaryIndex = t.vertices[v.children.front()].leftBoundaryIndex;
            v.rightBoundaryIndex = t.vertices[v.children.back()].rightBoundaryIndex;
        }
    }

    // Section 4.2, B1-B2. Extend the enclosing cuts by one occurrence per side.
    void compute_slice_boundaries(NetworKit::index id) {
        auto& t = f.trees[id];
        for (std::size_t i = t.vertices.size(); i-- > 0;) {
            auto& v = t.vertices[i];
            auto cut = [&](NetworKit::index j) {
                return t.enclosingTree ? f.trees[*t.enclosingTree].cut(*t.enclosingVertex, j)
                                       : BakerBoundaryPath{};
            };
            v.boundary = {paths.prepend(v.labelLeft, cut(v.leftBoundaryIndex)),
                          paths.prepend(v.labelRight, cut(v.rightBoundaryIndex))};
        }
    }
};

static BakerForest prepare(const NetworKit::Graph &graph, PlanarGraphTools::PlanarLayers layers) {
    PlanarGraphTools::PlaneMap m(graph, layers.embedding);
    BakerForest f(std::move(layers.levels));
    f.embedding = std::move(layers.embedding);
    triangulate_regions(m, f);
    double_bridges(m, f);
    BakerTreeBuilder(m, f).build_level_trees(graph);
    PlanarGraphTools::PlanarEdgeIndex original_edges(graph);
    for (auto& tree : f.trees)
        for (auto& v : tree.vertices)
            v.originalLabelEdge = original_edges.hasEdge(v.labelLeft, v.labelRight);
    if (!f.hasTwoKBoundaryBound()) throw std::logic_error("Invalid Baker slice boundary");
    return f;
}

BakerForest buildBakerLayers(const NetworKit::Graph &graph) {
    auto layers = PlanarGraphTools::computeLayers(graph);
    BakerForest f(std::move(layers.levels));
    f.embedding = std::move(layers.embedding);
    return f;
}
BakerForest buildBakerForest(const NetworKit::Graph &graph) {
    return prepare(graph, PlanarGraphTools::computeLayers(graph));
}
BakerForest buildBakerForest(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &outer) {
    auto embedding = PlanarGraphTools::computeEmbedding(graph);
    return prepare(graph, PlanarGraphTools::computeLayers(graph, std::move(embedding), outer));
}
BakerForest buildBakerForest(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding,
    const std::vector<NetworKit::node> &outer) {
    return prepare(graph, PlanarGraphTools::computeLayers(graph, embedding, outer));
}
BakerForest buildBakerForest(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding) {
    return prepare(graph, PlanarGraphTools::computeLayers(graph, embedding));
}

NetworKit::count BakerForest::width() const {
    NetworKit::count result = 0;
    for (const auto& tree : trees)
        for (const auto& v : tree.vertices) result = std::max(result, v.boundary.size());
    return result;
}

bool BakerForest::hasTwoKBoundaryBound() const {
    for (const auto& tree : trees) {
        if (tree.level == 0 || tree.level > depth) return false;
        for (const auto& v : tree.vertices) {
            if (v.boundary.left.size() != tree.level || v.boundary.right.size() != tree.level)
                return false;
            auto l = v.boundary.left.front(), r = v.boundary.right.front();
            if (l >= levels.size() || r >= levels.size()
                || levels[l] != tree.level || levels[r] != tree.level) return false;
            // Each suffix is another checked side, exactly one level shorter.
            if (tree.level == 1) continue;
            if (!tree.enclosingTree || !tree.enclosingVertex) return false;
            const auto& p = trees[*tree.enclosingTree];
            auto face = *tree.enclosingVertex;
            if (!v.boundary.left.hasTail(p.cut(face, v.leftBoundaryIndex))
                || !v.boundary.right.hasTail(p.cut(face, v.rightBoundaryIndex))) return false;
        }
    }
    return true;
}

BakerSharedCut::BakerSharedCut(
    const PlanarGraphTools::PlanarEdgeIndex &original_edges, const BakerSliceBoundary &b)
    : vertices{b.left.front()}, separate_tops(b.left.front() != b.right.front()) {
    if (separate_tops) vertices.push_back(b.right.front());
    auto first_lower = vertices.size();
    vertices.insert(vertices.end(), b.left.begin() + 1, b.left.end());
    auto add = [&](std::size_t a, std::size_t c) {
        if (original_edges.hasEdge(vertices[a], vertices[c])) edges.emplace_back(a, c);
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

}  // namespace Koala
