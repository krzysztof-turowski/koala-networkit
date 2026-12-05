#include "decomposition/KatsikarelisKOuterplanarTreewidth.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Koala {
namespace {
using NetworKit::node;
using PlanarGraphTools::Dart;
using PlanarGraphTools::Faces;
using PlanarGraphTools::PlaneMap;
using PlanarGraphTools::Walk;
using Stats = KatsikarelisKOuterplanarTreewidth::Statistics;
using Bag = TreewidthDecomposition::Bag;
constexpr auto none = PlanarGraphTools::noDart;

void joinComponents(TreewidthDecomposition &td, const Walk &roots) {
    if (roots.size() == 1) return;
    auto connector = td.addBag({});
    for (auto r : roots) td.addEdge(r, connector);
}

// Step i. Splicing the two darts at the surviving ends preserves their cyclic positions.
TreewidthDecomposition decomposeOuterplanar(const NetworKit::Graph &G, const PlaneMap &map) {
    const auto U = G.upperNodeIdBound();
    Walk next(map.tail.size()), prev(next.size()), inverse(next.size()), head(U, none), degree(U);
    Walk ready, order, rank(U), bag(U), roots;
    std::vector<Bag> later(U);
    for (auto u : G.nodeRange()) {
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
    auto erase = [&](Dart d) {
        auto u = map.tail[d];
        next[prev[d]] = next[d];
        prev[next[d]] = prev[d];
        head[u] = --degree[u] ? next[d] : none;
        if (degree[u] == 2) ready.push_back(u);
    };
    for (std::size_t i = 0; i < ready.size(); ++i) {
        auto v = ready[i];
        rank[v] = order.size();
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
    if (order.size() != G.numberOfNodes()) throw std::logic_error("Outerplane elimination stalled");
    TreewidthDecomposition td;
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        auto v = *it;
        auto &row = later[v];
        auto parent = none;
        for (auto u : row)
            if (parent == none || rank[u] < rank[parent]) parent = u;
        row.push_back(v);
        bag[v] = td.addBag(std::move(row));
        if (parent == none) {
            roots.push_back(bag[v]);
        } else {
            td.addEdge(bag[v], bag[parent]);
        }
    }
    joinComponents(td, roots);
    return td;
}

// Step iii. An edge first meets the exterior one round after its nearer incident face.
struct Stripping {
    std::vector<Walk> rounds;
    std::vector<bool> openFace, residual;
};

Stripping stripExteriorEdges(const PlaneMap &map, std::size_t h) {
    Faces faces(map.next);
    auto distance = PlanarGraphTools::computeFaceStrippingNumbers(map);
    const auto m = map.next.size() / 2;
    Stripping strip{std::vector<Walk>(h), std::vector<bool>(m), std::vector<bool>(m)};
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

std::vector<bool> buildSpanningForest(const PlaneMap &map, const Stripping &strip) {
    const auto n = map.rotation.size();
    auto forest = strip.residual;
    for (auto round = strip.rounds.rbegin(); round != strip.rounds.rend(); ++round) {
        if (round->empty()) continue;
        Walk component(n, none), stack;
        std::size_t count = 0;
        for (node s = 0; s < n; ++s) {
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
        std::vector<Walk> quotient(count);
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
struct BagForest {
    Walk parent, depth, edgeBag, roots;
    std::vector<Bag> bags;
    std::vector<std::pair<std::size_t, std::size_t>> links;

    explicit BagForest(std::size_t n) : parent(n, none), depth(n), edgeBag(n), bags(n) {}
};

BagForest initializeBags(const PlaneMap &map, const std::vector<bool> &forest) {
    const auto n = map.rotation.size();
    BagForest result(n);
    auto &[parent, depth, edgeBag, roots, bags, links] = result;
    Walk queue;
    for (node s = 0; s < n; ++s) {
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
                links.emplace_back(u, edgeBag[v]);
                links.emplace_back(edgeBag[v], v);
                queue.push_back(v);
            }
        }
    }
    return result;
}

void addFundamentalCycles(
    BagForest &result, const PlaneMap &map, const std::vector<bool> &forest, Stats &stats) {
    const auto n = map.rotation.size();
    auto &[parent, depth, edgeBag, roots, bags, links] = result;
    stats.forestEdges = bags.size() - n;
    Walk vertexVisits(n), edgeVisits(n);
    for (std::size_t i = 0; i < forest.size(); ++i) {
        if (forest[i]) continue;
        auto u = map.tail[2 * i], v = map.tail[2 * i + 1];
        auto a = u, b = v;
        auto visit = [&](node x) {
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

TreewidthDecomposition shrinkExpandedVertices(
    BagForest &result, const std::vector<node> &originalOf, Stats &stats) {
    TreewidthDecomposition td;
    for (auto &row : result.bags) {
        stats.rawOccurrences += row.size();
        for (auto &x : row) x = originalOf[x];
        td.addBag(std::move(row));
    }
    for (auto [a, b] : result.links) td.addEdge(a, b);
    joinComponents(td, result.roots);
    return td;
}
}  // namespace

void KatsikarelisKOuterplanarTreewidth::run() {
    hasRun = false;
    decomposition = {};
    statistics = {};
    auto layers = embedding ? PlanarGraphTools::computeLayers(graph, *embedding)
                            : PlanarGraphTools::computeLayers(graph);
    statistics.outerplanarity = layers.depth;
    if (layers.depth <= 1) {
        decomposition = decomposeOuterplanar(graph, PlaneMap(graph, layers.embedding));
    } else {
        auto expanded = PlanarGraphTools::convertToMaxDegree3ByPaths(graph, layers.embedding);
        statistics.expandedVertices = expanded.graph.numberOfNodes();
        statistics.expandedEdges = expanded.graph.numberOfEdges();
        statistics.rounds = layers.depth;
        PlaneMap map(expanded.graph, expanded.embedding);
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
