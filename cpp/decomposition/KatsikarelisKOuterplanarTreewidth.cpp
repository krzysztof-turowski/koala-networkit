#include "decomposition/KatsikarelisKOuterplanarTreewidth.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Koala {
constexpr auto none = PlanarGraphTools::noDart;

// A single component already has a root. Otherwise join the roots below one empty bag.
static TreeDecomposition joinComponents(
    std::vector<TreeDecomposition::Bag> bags, std::vector<std::size_t> parents,
    const PlanarGraphTools::Walk &roots) {
    if (roots.size() != 1) {
        auto connector = bags.size();
        bags.emplace_back();
        parents.push_back(connector);
        for (auto root : roots) parents[root] = connector;
    }
    return TreeDecomposition(std::move(bags), std::move(parents));
}

// Step i. Splicing the two darts at the surviving ends preserves their cyclic positions.
static TreeDecomposition decomposeOuterplanar(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneMap &map) {
    const auto U = graph.upperNodeIdBound();
    PlanarGraphTools::Walk next(map.tail.size()), prev(next.size()), inverse(next.size());
    PlanarGraphTools::Walk head(U, none), degree(U);
    PlanarGraphTools::Walk ready, order, roots;
    std::vector<TreeDecomposition::Bag> later(U);
    for (auto u : graph.nodeRange()) {
        const auto &row = map.rotation[u];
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
    std::vector<std::size_t> parents;
    PlanarGraphTools::Walk bagOf(U);
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        auto v = *it;
        auto &row = later[v];
        auto id = bags.size();
        bagOf[v] = id;
        // The first neighbor eliminated after v has the largest bag ID among the survivors.
        auto parent = id;
        if (row.empty()) {
            roots.push_back(id);
        } else {
            parent = bagOf[row.front()];
            for (auto u : row) parent = std::max(parent, bagOf[u]);
        }
        parents.push_back(parent);
        row.push_back(v);
        bags.push_back(std::move(row));
    }
    return joinComponents(std::move(bags), std::move(parents), roots);
}

// Step iii. An edge first meets the exterior one round after its nearer incident face.
struct KatsikarelisStripping {
    std::vector<PlanarGraphTools::Walk> rounds;
    std::vector<bool> openFace, residual;
};

static KatsikarelisStripping stripExteriorEdges(
    const PlanarGraphTools::PlaneMap &map, std::size_t h) {
    PlanarGraphTools::Faces faces(map.next);
    auto distance = PlanarGraphTools::computeFaceStrippingNumbers(map);
    const auto m = map.next.size() / 2;
    KatsikarelisStripping strip{
        std::vector<PlanarGraphTools::Walk>(h), std::vector<bool>(m), std::vector<bool>(m)};
    for (std::size_t e = 0; e < m; ++e) {
        auto round = std::min(distance[faces.face[2 * e]], distance[faces.face[2 * e + 1]]);
        if (round < h) {
            strip.rounds[round].push_back(e);
        } else {
            strip.residual[e] = true;
        }
    }
    // Reserve a cut from each bounded face to a preceding stripping layer. These
    // dual parent edges control the remember numbers of the resulting primal forest.
    for (std::size_t f = 0; f < distance.size(); ++f) {
        if (!distance[f]) continue;
        for (auto d : faces.walks[f]) {
            if (distance[faces.face[d ^ 1]] + 1 != distance[f]) continue;
            strip.openFace[d / 2] = true;
            break;
        }
    }
    return strip;
}

static std::vector<bool> buildSpanningForest(
    const PlanarGraphTools::PlaneMap &map, const KatsikarelisStripping &strip) {
    const auto n = map.rotation.size();
    auto forest = strip.residual;
    for (auto round = strip.rounds.rbegin(); round != strip.rounds.rend(); ++round) {
        if (round->empty()) continue;
        PlanarGraphTools::Walk component(n, none), stack;
        std::size_t count = 0;
        for (NetworKit::node s = 0; s < n; ++s) {
            if (component[s] != none) continue;
            component[s] = count;
            stack.push_back(s);
            while (!stack.empty()) {
                auto u = stack.back();
                stack.pop_back();
                for (auto d : map.rotation[u]) {
                    auto v = map.tail[d ^ 1];
                    if (!forest[d / 2] || component[v] != none) continue;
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
            if (strip.openFace[e]) continue;
            auto a = component[map.tail[2 * e]], b = component[map.tail[2 * e + 1]];
            if (a == b) continue;
            quotient[a].push_back(2 * e);
            quotient[b].push_back(2 * e + 1);
        }
        std::vector<bool> visited(count);
        for (std::size_t s = 0; s < count; ++s) {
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
                    forest[d / 2] = true;
                    stack.push_back(b);
                }
            }
        }
    }
    return forest;
}

// The bag forest is the subdivision of the primal forest (Theorem 3.6).
struct KatsikarelisBagForest {
    PlanarGraphTools::Walk parent, depth, edgeBag, roots;
    std::vector<TreeDecomposition::Bag> bags;

    explicit KatsikarelisBagForest(std::size_t n)
        : parent(n, none), depth(n), edgeBag(n), bags(n) {}
};

static KatsikarelisBagForest initializeBags(
    const PlanarGraphTools::PlaneMap &map, const std::vector<bool> &forest) {
    const auto n = map.rotation.size();
    KatsikarelisBagForest result(n);
    auto &[parent, depth, edgeBag, roots, bags] = result;
    PlanarGraphTools::Walk queue;
    for (NetworKit::node s = 0; s < n; ++s) {
        bags[s].push_back(s);
        if (parent[s] != none) continue;
        parent[s] = s;
        roots.push_back(s);
        queue = {s};
        for (std::size_t i = 0; i < queue.size(); ++i) {
            auto u = queue[i];
            for (auto d : map.rotation[u]) {
                auto v = map.tail[d ^ 1];
                if (!forest[d / 2] || parent[v] != none) continue;
                parent[v] = u;
                depth[v] = depth[u] + 1;
                edgeBag[v] = bags.size();
                bags.push_back({u, v});
                queue.push_back(v);
            }
        }
    }
    return result;
}

static void addFundamentalCycles(
    KatsikarelisBagForest &result, const PlanarGraphTools::PlaneMap &map,
    const std::vector<bool> &forest, KatsikarelisKOuterplanarTreewidth::Statistics &stats) {
    const auto n = map.rotation.size();
    auto &[parent, depth, edgeBag, roots, bags] = result;
    stats.forestEdges = bags.size() - n;
    PlanarGraphTools::Walk vertexVisits(n), edgeVisits(n);
    for (std::size_t i = 0; i < forest.size(); ++i) {
        if (forest[i]) continue;
        auto u = map.tail[2 * i], v = map.tail[2 * i + 1];
        auto a = u, b = v;
        auto visit = [&](NetworKit::node x) {
            ++vertexVisits[x];
            if (x != v) bags[x].push_back(u);
        };
        while (a != b) {
            auto &x = depth[a] >= depth[b] ? a : b;
            visit(x);
            bags[edgeBag[x]].push_back(u);
            ++edgeVisits[x];
            ++stats.pathEdgeVisits;
            x = parent[x];
        }
        visit(a);
    }
    stats.maximumVertexRemember = *std::max_element(vertexVisits.begin(), vertexVisits.end());
    stats.maximumEdgeRemember = *std::max_element(edgeVisits.begin(), edgeVisits.end());
}

static TreeDecomposition shrinkExpandedVertices(
    KatsikarelisBagForest &result, const std::vector<NetworKit::node> &original_of,
    KatsikarelisKOuterplanarTreewidth::Statistics &stats) {
    for (auto &row : result.bags) {
        stats.rawOccurrences += row.size();
        for (auto &x : row) x = original_of[x];
    }
    std::vector<std::size_t> parents(result.bags.size());
    for (std::size_t v = 0; v < result.parent.size(); ++v) {
        auto parent = result.parent[v];
        if (parent == v) {
            parents[v] = v;
        } else {
            auto edge = result.edgeBag[v];
            parents[v] = edge;
            parents[edge] = parent;
        }
    }
    return joinComponents(std::move(result.bags), std::move(parents), result.roots);
}

void KatsikarelisKOuterplanarTreewidth::run() {
    hasRun = false;
    decomposition = {};
    statistics = {};
    auto layers = embedding ? PlanarGraphTools::computeLayers(graph, *embedding)
                            : PlanarGraphTools::computeLayers(graph);
    statistics.outerplanarity = layers.depth;
    if (layers.depth <= 1) {
        decomposition = decomposeOuterplanar(
            graph, PlanarGraphTools::PlaneMap(graph, layers.embedding));
    } else {
        auto expanded = PlanarGraphTools::convertToMaxDegree3ByPaths(graph, layers.embedding);
        statistics.expandedVertices = expanded.graph.numberOfNodes();
        statistics.expandedEdges = expanded.graph.numberOfEdges();
        statistics.rounds = layers.depth;
        PlanarGraphTools::PlaneMap map(expanded.graph, expanded.embedding);
        auto stripping = stripExteriorEdges(map, layers.depth);
        auto forest = buildSpanningForest(map, stripping);
        auto bags = initializeBags(map, forest);
        addFundamentalCycles(bags, map, forest, statistics);
        decomposition = shrinkExpandedVertices(bags, expanded.originalOf, statistics);
    }
    statistics.bags = decomposition.numberOfBags();
    statistics.width = decomposition.width();
    for (std::size_t i = 0; i < statistics.bags; ++i)
        statistics.finalOccurrences += decomposition.getBag(i).size();
    if (layers.depth <= 1) statistics.rawOccurrences = statistics.finalOccurrences;
    hasRun = true;
}

}  // namespace Koala
