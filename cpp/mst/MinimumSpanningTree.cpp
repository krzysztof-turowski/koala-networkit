/*
 * MinimumSpanningTree.cpp
 *
 *  Created on: 07.04.2023
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#include "mst/MinimumSpanningTree.hpp"

#include <bit>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/graph/GraphTools.hpp>

#include "structures/lca/OptimalLCA.hpp"

namespace Koala {

MinimumSpanningTree::MinimumSpanningTree(NetworKit::Graph &graph) : graph(graph) {}

const NetworKit::Graph& MinimumSpanningTree::getForest() const {
    assureFinished();
    return tree;
}

void MinimumSpanningTree::initialize() {
    hasRun = false;
    if (graph.isDirected()) {
        throw std::runtime_error("Minimum spanning forests require an undirected graph");
    }
    tree = NetworKit::GraphTools::copyNodes(graph);
}

std::vector<MinimumSpanningTree::Edge> MinimumSpanningTree::collect_edges(
    const NetworKit::Graph &G, std::vector<NetworKit::node> &vertices) {
    // Keep the inverse map even for isolated vertices and sparse input IDs.
    vertices.clear();
    vertices.reserve(G.numberOfNodes());
    std::vector<NetworKit::node> local(G.upperNodeIdBound());
    for (auto u : G.nodeRange()) {
        local[u] = vertices.size();
        vertices.push_back(u);
    }
    std::vector<Edge> edges;
    edges.reserve(G.numberOfEdges());
    G.forEdges([&](NetworKit::node u, NetworKit::node v, NetworKit::edgeweight w) {
        if (u == v) return;
        if (std::isnan(w)) throw std::runtime_error("Unordered MST edge weight");
        if (u > v) std::swap(u, v);
        edges.push_back({local[u], local[v], edges.size(), w});
    });
    return edges;
}

void MinimumSpanningTree::run_exact(
    std::vector<NetworKit::edgeid> (*solve)(
        const std::vector<Edge>&, const std::vector<NetworKit::node>&)) {
    initialize();
    std::vector<NetworKit::node> vertices;
    const auto edges = collect_edges(graph, vertices);
    for (auto id : solve(edges, vertices)) {
        const auto& e = edges[id];
        tree.addEdge(vertices[e.u], vertices[e.v], e.weight);
    }
    hasRun = true;
}

struct MinimumSpanningTree::Components {
    Components(NetworKit::count n, const std::vector<Edge> &edges);
    std::vector<NetworKit::node> label, local;
    std::vector<NetworKit::count> size;
    std::vector<std::pair<NetworKit::count, std::vector<Edge>>> split(
        const std::vector<Edge> &edges) const;
};

MinimumSpanningTree::Components::Components(
    NetworKit::count n, const std::vector<Edge> &edges)
    : label(n, NetworKit::none), local(n) {
    // Linear even for a forest of many small trees. Union-find here would add
    // an inverse-Ackermann factor to verification and sampling.
    std::vector<std::vector<NetworKit::node>> neighbors(n);
    for (const auto& e : edges) {
        neighbors[e.u].push_back(e.v);
        neighbors[e.v].push_back(e.u);
    }
    std::vector<NetworKit::node> stack;
    for (NetworKit::node u = 0; u < n; ++u) {
        if (label[u] != NetworKit::none) continue;
        label[u] = size.size();
        size.push_back(0);
        stack.push_back(u);
        while (!stack.empty()) {
            auto v = stack.back();
            stack.pop_back();
            local[v] = size.back()++;
            for (auto w : neighbors[v]) {
                if (label[w] != NetworKit::none) continue;
                label[w] = label[u];
                stack.push_back(w);
            }
        }
    }
}

void BoruvkaMinimumSpanningTree::step(
    NetworKit::count &n, std::vector<Edge> &edges, const auto &record) {
    std::vector<NetworKit::index> choice(n, NetworKit::none);
    for (NetworKit::index i = 0; i < edges.size(); ++i) {
        const auto& e = edges[i];
        for (auto u : {e.u, e.v}) {
            if (choice[u] == NetworKit::none || e < edges[choice[u]]) choice[u] = i;
        }
    }

    // A mutual choice labels two child arcs but contributes only one forest edge.
    std::vector<Edge> selected;
    for (NetworKit::index i = 0; i < edges.size(); ++i) {
        const auto& e = edges[i];
        if (choice[e.u] == i || choice[e.v] == i) selected.push_back(e);
    }
    Components groups(n, selected);
    record(choice, selected, groups);

    n = groups.size.size();
    for (auto& e : edges) {
        e.u = groups.label[e.u];
        e.v = groups.label[e.v];
    }
    std::erase_if(edges, [](const auto &e) noexcept { return e.u == e.v; });
}

auto MinimumSpanningTree::Components::split(const std::vector<Edge> &edges) const
    -> std::vector<std::pair<NetworKit::count, std::vector<Edge>>> {
    std::vector<std::pair<NetworKit::count, std::vector<Edge>>> parts(size.size());
    for (std::size_t i = 0; i < size.size(); ++i) parts[i].first = size[i];
    for (const auto& e : edges) {
        parts[label[e.u]].second.push_back({local[e.u], local[e.v], e.id, e.weight});
    }
    return parts;
}

void BoruvkaMinimumSpanningTree::simplify(NetworKit::count n, std::vector<Edge> &edges) {
    std::vector<std::vector<Edge>> buckets(n);
    for (auto e : edges) {
        if (e.u > e.v) std::swap(e.u, e.v);
        if (e.u != e.v) buckets[e.u].push_back(e);
    }
    edges.clear();
    std::vector<NetworKit::index> slot(n, NetworKit::none);
    for (const auto& bucket : buckets) {
        for (const auto& e : bucket) {
            auto& i = slot[e.v];
            if (i == NetworKit::none) {
                i = edges.size();
                edges.push_back(e);
            } else if (e < edges[i]) {
                edges[i] = e;
            }
        }
        for (const auto& e : bucket) slot[e.v] = NetworKit::none;
    }
}

void BoruvkaMinimumSpanningTree::drop_isolates(NetworKit::count &n, std::vector<Edge> &edges) {
    std::vector<NetworKit::node> label(n, NetworKit::none);
    n = 0;
    for (auto& e : edges) {
        if (label[e.u] == NetworKit::none) label[e.u] = n++;
        if (label[e.v] == NetworKit::none) label[e.v] = n++;
        e.u = label[e.u];
        e.v = label[e.v];
    }
}

void BoruvkaMinimumSpanningTree::step(
    NetworKit::count &n, std::vector<Edge> &edges, std::vector<NetworKit::edgeid> &forest) {
    step(n, edges, [&](const auto&, const auto &selected, const Components&) {
        for (const auto& e : selected) forest.push_back(e.id);
    });
    simplify(n, edges);
    drop_isolates(n, edges);
}

auto MinimumSpanningTree::split(NetworKit::count n, const std::vector<Edge> &edges)
    -> std::vector<std::pair<NetworKit::count, std::vector<Edge>>> {
    return Components(n, edges).split(edges);
}

static std::size_t bit(std::size_t i) {
    return std::size_t{1} << i;
}

// Hagerup §4. Carries reach exactly the strict successors in B.
static std::size_t down(std::size_t A, std::size_t B) {
    return B & (~(A | B) ^ (A + (A | ~B)));
}

static std::vector<std::size_t> medians(std::size_t h) {
    // §4 upper median table. Removing both extremes preserves the median
    // rank relative to the remaining set. That smaller mask is already built.
    std::vector<std::size_t> result(bit(h + 1));
    for (std::size_t mask = 1; mask < result.size(); ++mask) {
        auto inner = (mask & (mask - 1)) & ~std::bit_floor(mask);
        result[mask] = inner ? result[inner] : std::bit_width(mask) - 1;
    }
    return result;
}

void MinimumSpanningTree::solve_tree(
    NetworKit::count n, std::vector<Edge> edges, const std::vector<Edge> &batch,
    std::vector<NetworKit::edgeid> &result) {
    // King's reduction, Hagerup pp. 179-180. Number each level after its children.
    // Even a mutual choice labels both child arcs.
    std::vector<NetworKit::node> parent;
    std::vector<Edge> up;
    auto add_level = [&](const auto &choice, const auto&, const Components &groups) {
        auto first = parent.size() + n;
        for (NetworKit::node u = 0; u < n; ++u) {
            parent.push_back(first + groups.label[u]);
            up.push_back(edges[choice[u]]);
        }
    };
    while (n > 1) BoruvkaMinimumSpanningTree::step(n, edges, add_level);
    auto root = parent.size();
    parent.push_back(NetworKit::none);

    OptimalLCA lca(parent, root);
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> queries(parent.size());
    std::vector<std::size_t> D(parent.size());
    for (std::size_t i = 0; i < batch.size(); ++i) {
        const auto& e = batch[i];
        auto upper = lca.depth(lca.query(e.u, e.v));
        for (auto leaf : {e.u, e.v}) {
            queries[leaf].emplace_back(i, upper);
            D[leaf] |= bit(upper);
        }
    }

    // §3. Every child's D is complete when its bits propagate to its parent.
    std::vector<std::vector<NetworKit::node>> children(parent.size());
    for (NetworKit::node u = 0; u < root; ++u) {
        auto p = parent[u];
        children[p].push_back(u);
        D[p] |= D[u] & ~bit(lca.depth(p));
    }

    // All leaves of the branching tree have the same depth.
    auto height = lca.depth(0);
    const auto median = medians(height);
    std::vector<NetworKit::node> path(height + 1);
    auto search = [&](std::size_t X, const Edge &edge) {
        while (X & (X - 1)) {
            auto j = median[X];
            auto lower = bit(j) - 1;
            X &= edge < up[path[j]] ? ~lower : lower;
        }
        return X && edge < up[path[median[X]]] ? median[X] : 0;
    };

    std::vector<const Edge*> answers(batch.size());
    auto visit = [&](
        auto &recurse, NetworKit::node u, std::size_t d, std::size_t previous) -> void {
        path[d] = u;
        // §3, p. 183. S = D[u] ↓ M[u], retaining only suffix maxima that
        // can answer a query. Search the decreasing keys in D[u] ↓ S[parent].
        std::size_t S = 0;
        if (d) {
            auto k = search(down(D[u], previous), up[u]);
            S = down(D[u], (previous & (bit(k + 1) - 1)) | bit(d));
        }
        for (auto [i, upper] : queries[u]) {
            const auto& e = up[path[median[down(bit(upper), S)]]];
            if (!answers[i] || *answers[i] < e) answers[i] = &e;
        }
        for (auto v : children[u]) recurse(recurse, v, d + 1, S);
    };
    visit(visit, root, 0, 0);
    for (std::size_t i = 0; i < batch.size(); ++i) result[batch[i].id] = answers[i]->id;
}

// Queries have distinct endpoints. Pairs in different trees get no maximum.
std::vector<NetworKit::edgeid> MinimumSpanningTree::path_maxima(
    NetworKit::count n, const std::vector<Edge> &forest, const std::vector<Edge> &queries) {
    Components groups(n, forest);
    if (forest.size() + groups.size.size() != n) {
        throw std::runtime_error("Candidate contains a cycle");
    }
    auto trees = groups.split(forest);
    std::vector<std::vector<Edge>> batches(trees.size());
    std::vector<NetworKit::edgeid> result(queries.size(), NetworKit::none);
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const auto& e = queries[i];
        if (groups.label[e.u] != groups.label[e.v]) continue;
        batches[groups.label[e.u]].push_back({groups.local[e.u], groups.local[e.v], i, 0});
    }
    for (std::size_t i = 0; i < trees.size(); ++i) {
        if (!batches[i].empty()) {
            auto& [size, edges] = trees[i];
            solve_tree(size, std::move(edges), batches[i], result);
        }
    }
    return result;
}

void MinimumSpanningTree::check() const {
    const auto& candidate = getForest();
    std::vector<NetworKit::node> vertices, forest_vertices;
    const auto G = collect_edges(graph, vertices);
    const auto F = collect_edges(candidate, forest_vertices);
    auto n = vertices.size();
    if (candidate.isDirected() || candidate.numberOfSelfLoops() || vertices != forest_vertices) {
        throw std::runtime_error("Invalid spanning forest");
    }
    // Match edges in linear time even for stars and parallel input edges.
    std::vector<std::vector<const Edge*>> edges(n), wanted(n);
    for (const auto& e : G) edges[e.u].push_back(&e);
    for (const auto& e : F) wanted[e.u].push_back(&e);
    std::vector<const Edge*> slot(n);
    for (NetworKit::node u = 0; u < n; ++u) {
        for (auto e : wanted[u]) slot[e->v] = e;
        for (auto e : edges[u]) {
            auto& f = slot[e->v];
            if (f && f->weight == e->weight) f = nullptr;
        }
        for (auto e : wanted[u]) {
            if (slot[e->v]) throw std::runtime_error("Forest edge absent from input");
        }
    }
    auto maxima = path_maxima(n, F, G);
    for (const auto& e : G) {
        auto id = maxima[e.id];
        if (id == NetworKit::none) throw std::runtime_error("Forest does not span input");
        // Compare raw weights here. Any minimum forest is a valid certificate.
        if (F[id].weight > e.weight) throw std::runtime_error("Improving swap exists");
    }
}

}  // namespace Koala
