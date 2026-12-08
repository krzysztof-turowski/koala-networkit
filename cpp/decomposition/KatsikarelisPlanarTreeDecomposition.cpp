#include "decomposition/KatsikarelisPlanarTreeDecomposition.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Koala {
constexpr auto none = PlanarGraphTools::noDart;

// A single component already has a root. Otherwise join the roots below one empty bag.
static TreeDecomposition join_components(
    std::vector<TreeDecomposition::Bag> bags, std::vector<TreeDecomposition::BagId> parents,
    const std::vector<TreeDecomposition::BagId> &roots) {
    if (roots.size() != 1) {
        auto connector = bags.size();
        bags.emplace_back();
        parents.push_back(connector);
        for (auto root : roots) parents[root] = connector;
    }
    return TreeDecomposition(std::move(bags), std::move(parents));
}

// Step i. Splicing the two darts at the surviving ends preserves their cyclic positions.
static TreeDecomposition decompose_outerplanar(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneMap &map) {
    const auto U = graph.upperNodeIdBound();
    PlanarGraphTools::Walk next(map.tail.size()), prev(next.size()), inverse(next.size());
    PlanarGraphTools::Walk head(U, none);
    std::vector<NetworKit::count> degree(U);
    std::vector<NetworKit::node> ready, order;
    std::vector<TreeDecomposition::BagId> roots;
    std::vector<TreeDecomposition::Bag> later(U);
    for (auto u : graph.nodeRange()) {
        const auto& row = map.rotation[u];
        degree[u] = row.size();
        if (row.size() <= 2) ready.push_back(u);
        if (!row.empty()) head[u] = row.front();
        for (std::size_t i = 0; i < row.size(); ++i) {
            auto d = row[i], e = row[(i + 1) % row.size()];
            next[d] = e;
            prev[e] = d;
            inverse[d] = d ^ 1;
        }
    }
    auto erase = [&](PlanarGraphTools::Dart d) {
        auto u = map.tail[d];
        next[prev[d]] = next[d];
        prev[next[d]] = prev[d];
        head[u] = --degree[u] ? next[d] : none;
        if (degree[u] == 2) ready.push_back(u);
    };
    for (std::size_t i = 0; i < ready.size(); ++i) {
        auto v = ready[i];
        order.push_back(v);
        if (!degree[v]) continue;
        auto d = inverse[head[v]];
        later[v].push_back(map.tail[d]);
        if (degree[v] == 1) {
            erase(d);
            continue;
        }
        auto e = inverse[next[head[v]]];
        auto b = map.tail[e];
        later[v].push_back(b);
        // If ab exists, one side of the triangle avb is an empty face.
        if (map.tail[inverse[next[d]]] == b || map.tail[inverse[prev[d]]] == b) {
            erase(d);
            erase(e);
        } else {
            inverse[d] = e;
            inverse[e] = d;
        }
    }
    if (order.size() != graph.numberOfNodes())
        throw std::logic_error("Outerplane elimination stalled");
    std::vector<TreeDecomposition::Bag> bags;
    std::vector<TreeDecomposition::BagId> parents;
    std::vector<TreeDecomposition::BagId> bag_of(U);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        auto v = *it;
        auto& row = later[v];
        TreeDecomposition::BagId id = bags.size();
        bag_of[v] = id;
        // The first neighbor eliminated after v has the largest bag ID among the survivors.
        auto parent = id;
        if (row.empty()) {
            roots.push_back(id);
        } else {
            parent = bag_of[row.front()];
            for (auto u : row) parent = std::max(parent, bag_of[u]);
        }
        parents.push_back(parent);
        row.push_back(v);
        bags.push_back(std::move(row));
    }
    return join_components(std::move(bags), std::move(parents), roots);
}

// Step iii. An edge first meets the exterior one round after its nearer incident face.
struct KatsikarelisStripping {
    std::vector<std::vector<NetworKit::edgeid>> rounds;
    std::vector<bool> open_face, residual;
};

static KatsikarelisStripping strip_exterior_edges(
    const PlanarGraphTools::PlaneMap &map, NetworKit::count k) {
    PlanarGraphTools::Faces faces(map.next);
    auto distance = PlanarGraphTools::computeFaceStrippingNumbers(map);
    const auto m = map.next.size() / 2;
    KatsikarelisStripping strip{
        std::vector<std::vector<NetworKit::edgeid>>(k), std::vector<bool>(m), std::vector<bool>(m)};
    for (NetworKit::edgeid e = 0; e < m; ++e) {
        auto round = std::min(distance[faces.face[2 * e]], distance[faces.face[2 * e + 1]]);
        if (round < k) {
            strip.rounds[round].push_back(e);
        } else {
            strip.residual[e] = true;
        }
    }
    // Reserve a cut from each bounded face to a preceding stripping layer. These
    // dual parent edges control the remember numbers of the resulting primal forest.
    for (NetworKit::index f = 0; f < distance.size(); ++f) {
        if (!distance[f]) continue;
        for (auto d : faces.walks[f]) {
            if (distance[faces.face[d ^ 1]] + 1 != distance[f]) continue;
            strip.open_face[d / 2] = true;
            break;
        }
    }
    return strip;
}

static std::vector<bool> build_spanning_forest(
    const PlanarGraphTools::PlaneMap &map, const KatsikarelisStripping &strip) {
    const auto n = map.rotation.size();
    auto F = strip.residual;
    for (auto round = strip.rounds.rbegin(); round != strip.rounds.rend(); ++round) {
        if (round->empty()) continue;
        std::vector<NetworKit::index> component(n, none);
        std::vector<NetworKit::node> stack;
        NetworKit::count count = 0;
        for (NetworKit::node s = 0; s < n; ++s) {
            if (component[s] != none) continue;
            component[s] = count;
            stack.push_back(s);
            while (!stack.empty()) {
                auto u = stack.back();
                stack.pop_back();
                for (auto d : map.rotation[u]) {
                    auto v = map.tail[d ^ 1];
                    if (!F[d / 2] || component[v] != none) continue;
                    component[v] = count;
                    stack.push_back(v);
                }
            }
            ++count;
        }
        // In the residual plane dual, all already exposed faces coalesce into
        // the exterior. The remaining reserved edges still span its dual, so
        // removing them preserves all primal connections in this quotient.
        std::vector<PlanarGraphTools::Walk> quotient(count);
        for (auto e : *round) {
            if (strip.open_face[e]) continue;
            auto a = component[map.tail[2 * e]], b = component[map.tail[2 * e + 1]];
            if (a == b) continue;
            quotient[a].push_back(2 * e);
            quotient[b].push_back(2 * e + 1);
        }
        std::vector<bool> visited(count);
        for (NetworKit::node s = 0; s < count; ++s) {
            if (visited[s]) continue;
            visited[s] = true;
            stack.push_back(s);
            while (!stack.empty()) {
                auto a = stack.back();
                stack.pop_back();
                for (auto d : quotient[a]) {
                    auto b = component[map.tail[d ^ 1]];
                    if (visited[b]) continue;
                    visited[b] = true;
                    F[d / 2] = true;
                    stack.push_back(b);
                }
            }
        }
    }
    return F;
}

// The bag forest is the subdivision of the primal forest (Theorem 3.6).
struct KatsikarelisBagForest {
    std::vector<NetworKit::node> parent;
    std::vector<NetworKit::count> depth;
    std::vector<TreeDecomposition::BagId> edge_bag, roots;
    std::vector<TreeDecomposition::Bag> bags;

    explicit KatsikarelisBagForest(NetworKit::count n)
        : parent(n, none), depth(n), edge_bag(n), bags(n) {}
};

static KatsikarelisBagForest initialize_bags(
    const PlanarGraphTools::PlaneMap &map, const std::vector<bool> &F) {
    const auto n = map.rotation.size();
    KatsikarelisBagForest result(n);
    auto& [parent, depth, edge_bag, roots, bags] = result;
    std::vector<NetworKit::node> queue;
    for (NetworKit::node s = 0; s < n; ++s) {
        bags[s].push_back(s);
        if (parent[s] != none) continue;
        parent[s] = s;
        roots.push_back(s);
        queue = {s};
        for (std::size_t i = 0; i < queue.size(); ++i) {
            auto v = queue[i];
            for (auto d : map.rotation[v]) {
                auto w = map.tail[d ^ 1];
                if (!F[d / 2] || parent[w] != none) continue;
                parent[w] = v;
                depth[w] = depth[v] + 1;
                edge_bag[w] = bags.size();
                bags.push_back({v, w});
                queue.push_back(w);
            }
        }
    }
    return result;
}

static void add_fundamental_cycles(
    KatsikarelisBagForest &result, const PlanarGraphTools::PlaneMap &map,
    const std::vector<bool> &F) {
    auto& [parent, depth, edge_bag, roots, bags] = result;
    for (NetworKit::edgeid e = 0; e < F.size(); ++e) {
        if (F[e]) continue;
        auto v = map.tail[2 * e], w = map.tail[2 * e + 1];
        auto a = v, b = w;
        while (a != b) {
            auto& x = depth[a] >= depth[b] ? a : b;
            if (x != w) bags[x].push_back(v);
            bags[edge_bag[x]].push_back(v);
            x = parent[x];
        }
        if (a != w) bags[a].push_back(v);
    }
}

static TreeDecomposition shrink_expanded_vertices(
    KatsikarelisBagForest &result, const std::vector<NetworKit::node> &original_of) {
    for (auto& row : result.bags)
        for (auto& x : row) x = original_of[x];
    std::vector<TreeDecomposition::BagId> parents(result.bags.size());
    for (NetworKit::node v = 0; v < result.parent.size(); ++v) {
        auto parent = result.parent[v];
        if (parent == v) {
            parents[v] = v;
        } else {
            auto edge = result.edge_bag[v];
            parents[v] = edge;
            parents[edge] = parent;
        }
    }
    return join_components(std::move(result.bags), std::move(parents), result.roots);
}

KatsikarelisPlanarTreeDecomposition::KatsikarelisPlanarTreeDecomposition(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding)
    : Treewidth(graph), embedding(embedding) {}

void KatsikarelisPlanarTreeDecomposition::run() {
    hasRun = false;
    decomposition = {};
    auto layers = PlanarGraphTools::computeLayers(graph, embedding);
    if (layers.depth <= 1) {
        decomposition = decompose_outerplanar(
            graph, PlanarGraphTools::PlaneMap(graph, layers.embedding));
    } else {
        auto expanded = PlanarGraphTools::convertToMaxDegree3ByPaths(graph, layers.embedding);
        PlanarGraphTools::PlaneMap map(expanded.graph, expanded.embedding);
        auto stripping = strip_exterior_edges(map, layers.depth);
        auto F = build_spanning_forest(map, stripping);
        auto bags = initialize_bags(map, F);
        add_fundamental_cycles(bags, map, F);
        decomposition = shrink_expanded_vertices(bags, expanded.originalOf);
    }
    outerplanarity = layers.depth;
    hasRun = true;
}

}  // namespace Koala
