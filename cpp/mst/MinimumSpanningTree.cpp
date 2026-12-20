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

struct MinimumSpanningTree::Input {
    std::vector<NetworKit::node> vertex;
    Minor original;

    explicit Input(const NetworKit::Graph &G);
};

MinimumSpanningTree::Input::Input(const NetworKit::Graph &G) {
    std::vector<NetworKit::node> local(G.upperNodeIdBound());
    for (auto u : G.nodeRange()) {
        local[u] = vertex.size();
        vertex.push_back(u);
    }
    original.n = vertex.size();
    original.edges.reserve(G.numberOfEdges());
    G.forEdges([&](NetworKit::node u, NetworKit::node v, NetworKit::edgeweight w) {
        if (u == v) return;
        if (std::isnan(w)) throw std::runtime_error("Unordered MST edge weight");
        if (u > v) std::swap(u, v);
        original.edges.push_back({local[u], local[v], original.edges.size(), w});
    });
}

MinimumSpanningTree::Minor MinimumSpanningTree::Minor::from_graph(const NetworKit::Graph &G) {
    return Input(G).original;
}

void MinimumSpanningTree::run_exact(std::vector<NetworKit::edgeid> (*solve)(const Minor&)) {
    initialize();
    Input input(graph);
    for (auto id : solve(input.original)) {
        const auto& e = input.original.edges[id];
        tree.addEdge(input.vertex[e.u], input.vertex[e.v], e.weight);
    }
    hasRun = true;
}

struct MinimumSpanningTree::Components {
    explicit Components(const Minor &G);
    std::vector<NetworKit::node> label, local;
    std::vector<NetworKit::count> size;
    void contract(Minor &G) const;
    std::vector<Minor> split(const Minor &G) const;
};

MinimumSpanningTree::Components::Components(const Minor &G)
    : label(G.n, NetworKit::none), local(G.n) {
    // Linear even for a forest of many small trees. Union-find here would add
    // an inverse-Ackermann factor to verification and sampling.
    std::vector<std::vector<NetworKit::node>> neighbors(G.n);
    for (const auto& e : G.edges) {
        neighbors[e.u].push_back(e.v);
        neighbors[e.v].push_back(e.u);
    }
    std::vector<NetworKit::node> stack;
    for (NetworKit::node u = 0; u < G.n; ++u) {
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

void MinimumSpanningTree::Components::contract(Minor &G) const {
    G.n = size.size();
    for (auto& e : G.edges) {
        e.u = label[e.u];
        e.v = label[e.v];
    }
    std::erase_if(G.edges, [](const auto &e) noexcept { return e.u == e.v; });
}

std::vector<MinimumSpanningTree::Minor> MinimumSpanningTree::Components::split(
    const Minor &G) const {
    std::vector<Minor> parts;
    for (auto n : size) parts.push_back({n, {}});
    for (const auto& e : G.edges) {
        parts[label[e.u]].edges.push_back({local[e.u], local[e.v], e.id, e.weight});
    }
    return parts;
}

void MinimumSpanningTree::Minor::simplify() {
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

void MinimumSpanningTree::Minor::drop_isolates() {
    std::vector<NetworKit::node> label(n, NetworKit::none);
    n = 0;
    for (auto& e : edges) {
        if (label[e.u] == NetworKit::none) label[e.u] = n++;
        if (label[e.v] == NetworKit::none) label[e.v] = n++;
        e.u = label[e.u];
        e.v = label[e.v];
    }
}

static std::vector<NetworKit::index> choices(const auto &G) {
    std::vector<NetworKit::index> choice(G.n, NetworKit::none);
    for (NetworKit::index i = 0; i < G.edges.size(); ++i) {
        const auto& e = G.edges[i];
        for (auto u : {e.u, e.v}) {
            if (choice[u] == NetworKit::none || e < G.edges[choice[u]]) choice[u] = i;
        }
    }
    return choice;
}

template<class Minor>
static Minor selected_edges(const Minor &G, const std::vector<NetworKit::index> &choice) {
    // Each mutual choice labels two child arcs but contributes only one edge.
    Minor selected{G.n, {}};
    for (NetworKit::index i = 0; i < G.edges.size(); ++i) {
        const auto& e = G.edges[i];
        if (choice[e.u] == i || choice[e.v] == i) selected.edges.push_back(e);
    }
    return selected;
}

void MinimumSpanningTree::Minor::boruvka(std::vector<NetworKit::edgeid> &forest) {
    auto selected = selected_edges(*this, choices(*this));
    for (const auto& e : selected.edges) forest.push_back(e.id);
    Components(selected).contract(*this);
    simplify();
    drop_isolates();
}

std::vector<MinimumSpanningTree::Minor> MinimumSpanningTree::Minor::split() const {
    return Components(*this).split(*this);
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

class MinimumSpanningTree::BranchingTree {
    std::vector<std::vector<NetworKit::node>> children;
    std::vector<Edge> up;
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> queries;
    std::vector<std::size_t> D, median;
    std::vector<NetworKit::node> path;

    // King's reduction, Hagerup pp. 179-180. The selected tree components
    // become parents. Even a mutual choice labels BOTH of its child arcs.
    std::vector<NetworKit::node> build(Minor T) {
        std::vector<NetworKit::node> parent(T.n, NetworKit::none);
        NetworKit::node offset = 0;
        children.resize(T.n);
        up.resize(T.n);
        path.push_back(0);
        while (T.n > 1) {
            auto choice = choices(T);
            Components groups(selected_edges(T, choice));
            auto first = children.size();
            children.resize(first + groups.size.size());
            up.resize(children.size());
            parent.resize(children.size(), NetworKit::none);
            for (NetworKit::node u = 0; u < T.n; ++u) {
                up[offset + u] = T.edges[choice[u]];
                parent[offset + u] = first + groups.label[u];
                children[parent[offset + u]].push_back(offset + u);
            }
            offset = first;
            groups.contract(T);
            path.push_back(0);
        }
        return parent;
    }

    std::size_t init(NetworKit::node u, std::size_t d) {
        for (auto v : children[u]) D[u] |= init(v, d + 1) & ~bit(d);
        return D[u];
    }

    std::size_t search(std::size_t X, const Edge &edge) const {
        while (X & (X - 1)) {
            auto j = median[X];
            auto lower = bit(j) - 1;
            X &= edge < up[path[j]] ? ~lower : lower;
        }
        return X && edge < up[path[median[X]]] ? median[X] : 0;
    }

    void visit(
        NetworKit::node u, std::size_t d, std::size_t parent,
        std::vector<const Edge*> &answers) {
        path[d] = u;
        // §3, p. 183. S = D[u] ↓ M[u], retaining only suffix maxima that
        // can answer a query. Search the decreasing keys in D[u] ↓ S[parent].
        std::size_t S = 0;
        if (d) {
            auto k = search(down(D[u], parent), up[u]);
            S = down(D[u], (parent & (bit(k + 1) - 1)) | bit(d));
        }
        for (auto [i, upper] : queries[u]) {
            const auto& e = up[path[median[down(bit(upper), S)]]];
            if (!answers[i] || *answers[i] < e) answers[i] = &e;
        }
        for (auto v : children[u]) visit(v, d + 1, S, answers);
    }

 public:
    void solve(
        Minor T, const std::vector<Edge> &batch,
        std::vector<NetworKit::edgeid> &result) {
        auto parent = build(std::move(T));
        auto root = children.size() - 1;
        OptimalLCA lca(parent, root);
        queries.resize(children.size());
        D.resize(children.size());
        for (std::size_t i = 0; i < batch.size(); ++i) {
            const auto& e = batch[i];
            auto upper = lca.depth(lca.query(e.u, e.v));
            for (auto leaf : {e.u, e.v}) {
                queries[leaf].emplace_back(i, upper);
                D[leaf] |= bit(upper);
            }
        }
        median = medians(path.size() - 1);
        init(root, 0);
        std::vector<const Edge*> answers(batch.size());
        visit(root, 0, 0, answers);
        for (std::size_t i = 0; i < batch.size(); ++i) {
            result[batch[i].id] = answers[i]->id;
        }
    }
};

// Queries have distinct endpoints. Pairs in different trees get no maximum.
std::vector<NetworKit::edgeid> MinimumSpanningTree::Minor::path_maxima(
    const std::vector<Edge> &queries) const {
    Components groups(*this);
    if (edges.size() + groups.size.size() != n) {
        throw std::runtime_error("Candidate contains a cycle");
    }
    auto trees = groups.split(*this);
    std::vector<std::vector<Edge>> batches(trees.size());
    std::vector<NetworKit::edgeid> result(queries.size(), NetworKit::none);
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const auto& e = queries[i];
        if (groups.label[e.u] != groups.label[e.v]) continue;
        batches[groups.label[e.u]].push_back({groups.local[e.u], groups.local[e.v], i, 0});
    }
    for (std::size_t i = 0; i < trees.size(); ++i) {
        if (!batches[i].empty()) {
            BranchingTree().solve(std::move(trees[i]), batches[i], result);
        }
    }
    return result;
}

void MinimumSpanningTree::check() const {
    const auto& candidate = getForest();
    Input input(graph), output(candidate);
    const auto& G = input.original;
    const auto& F = output.original;
    if (candidate.isDirected() || candidate.numberOfSelfLoops() || input.vertex != output.vertex) {
        throw std::runtime_error("Invalid spanning forest");
    }
    // Match edges in linear time even for stars and parallel input edges.
    std::vector<std::vector<const Edge*>> edges(G.n), wanted(G.n);
    for (const auto& e : G.edges) edges[e.u].push_back(&e);
    for (const auto& e : F.edges) wanted[e.u].push_back(&e);
    std::vector<const Edge*> slot(G.n);
    for (NetworKit::node u = 0; u < G.n; ++u) {
        for (auto e : wanted[u]) slot[e->v] = e;
        for (auto e : edges[u]) {
            auto& f = slot[e->v];
            if (f && f->weight == e->weight) f = nullptr;
        }
        for (auto e : wanted[u]) {
            if (slot[e->v]) throw std::runtime_error("Forest edge absent from input");
        }
    }
    auto maxima = F.path_maxima(G.edges);
    for (const auto& e : G.edges) {
        auto id = maxima[e.id];
        if (id == NetworKit::none) throw std::runtime_error("Forest does not span input");
        // Compare raw weights here. Any minimum forest is a valid certificate.
        if (F.edges[id].weight > e.weight) throw std::runtime_error("Improving swap exists");
    }
}

}  // namespace Koala
