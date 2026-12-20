/*
 * MinimumSpanningTree.cpp
 *
 *  Created on: 07.04.2023
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#include "mst/MinimumSpanningTree.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Random.hpp>
#include <networkit/graph/GraphTools.hpp>
#include <networkit/structures/UnionFind.hpp>

#include "./MinimumSpanningTreeInternal.hpp"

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

MstInput::MstInput(const NetworKit::Graph &G) {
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

void MstInput::write(
    NetworKit::Graph &tree, const std::vector<NetworKit::edgeid> &ids) const {
    for (auto id : ids) {
        const auto& e = original.edges[id];
        tree.addEdge(vertex[e.u], vertex[e.v], e.weight);
    }
}

MstComponents::MstComponents(const MstMinor &G) : label(G.n, NetworKit::none), local(G.n) {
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

std::vector<MstMinor> MstComponents::split(const MstMinor &G) const {
    std::vector<MstMinor> parts;
    for (auto n : size) parts.push_back({n, {}});
    for (const auto& e : G.edges) {
        parts[label[e.u]].edges.push_back({local[e.u], local[e.v], e.id, e.weight});
    }
    return parts;
}

void MstMinor::simplify() {
    std::vector<std::vector<MstEdge>> buckets(n);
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

void MstMinor::drop_isolates() {
    std::vector<NetworKit::node> label(n, NetworKit::none);
    n = 0;
    for (auto& e : edges) {
        if (label[e.u] == NetworKit::none) label[e.u] = n++;
        if (label[e.v] == NetworKit::none) label[e.v] = n++;
        e.u = label[e.u];
        e.v = label[e.v];
    }
}

std::vector<NetworKit::index> MstMinor::choices() const {
    std::vector<NetworKit::index> choice(n, NetworKit::none);
    for (NetworKit::index i = 0; i < edges.size(); ++i) {
        for (auto u : {edges[i].u, edges[i].v}) {
            if (choice[u] == NetworKit::none || edges[i] < edges[choice[u]]) choice[u] = i;
        }
    }
    return choice;
}

void MstMinor::contract(const std::vector<NetworKit::node> &label, NetworKit::count size) {
    n = size;
    for (auto& e : edges) {
        e.u = label[e.u];
        e.v = label[e.v];
    }
    std::erase_if(edges, [](const auto &e) noexcept { return e.u == e.v; });
}

MstMinor MstMinor::selected_edges(const std::vector<NetworKit::index> &choice) const {
    // Each mutual choice labels two child arcs but contributes only one edge.
    MstMinor selected{n, {}};
    for (NetworKit::index i = 0; i < edges.size(); ++i) {
        const auto& e = edges[i];
        if (choice[e.u] == i || choice[e.v] == i) selected.edges.push_back(e);
    }
    return selected;
}

void MstMinor::boruvka(std::vector<NetworKit::edgeid> &forest) {
    auto selected = selected_edges(choices());
    for (const auto& e : selected.edges) forest.push_back(e.id);
    MstComponents groups(selected);
    contract(groups.label, groups.size.size());
    simplify();
    drop_isolates();
}

void KruskalMinimumSpanningTree::run() {
    initialize();
    MstInput input(graph);
    auto edges = input.original.edges;
    std::sort(edges.begin(), edges.end());
    NetworKit::UnionFind components(input.original.n);
    std::vector<NetworKit::edgeid> forest;
    for (const auto& e : edges) {
        if (components.find(e.u) == components.find(e.v)) continue;
        components.merge(e.u, e.v);
        forest.push_back(e.id);
    }
    input.write(tree, forest);
    hasRun = true;
}

void PrimMinimumSpanningTree::run() {
    initialize();
    MstInput input(graph);
    const auto& G = input.original;
    std::vector<std::vector<NetworKit::edgeid>> incident(G.n);
    for (const auto& e : G.edges) {
        incident[e.u].push_back(e.id);
        incident[e.v].push_back(e.id);
    }
    auto heavier = [&](auto a, auto b) { return G.edges[b] < G.edges[a]; };
    std::priority_queue<NetworKit::edgeid, std::vector<NetworKit::edgeid>, decltype(heavier)>
        cut(heavier);
    std::vector<bool> reached(G.n);
    std::vector<NetworKit::edgeid> forest;
    auto visit = [&](auto u) {
        reached[u] = true;
        for (auto id : incident[u]) {
            const auto& e = G.edges[id];
            if (!reached[e.u] || !reached[e.v]) cut.push(id);
        }
    };
    for (NetworKit::node root = 0; root < G.n; ++root) {
        if (reached[root]) continue;
        visit(root);
        while (!cut.empty()) {
            const auto& e = G.edges[cut.top()];
            cut.pop();
            if (reached[e.u] && reached[e.v]) continue;
            forest.push_back(e.id);
            visit(reached[e.u] ? e.v : e.u);
        }
    }
    input.write(tree, forest);
    hasRun = true;
}

void BoruvkaMinimumSpanningTree::run() {
    initialize();
    MstInput input(graph);
    auto G = input.original;
    std::vector<NetworKit::edgeid> forest;
    while (!G.edges.empty()) G.boruvka(forest);
    input.write(tree, forest);
    hasRun = true;
}

static MstMinor sample_half(const MstMinor &G, const std::function<bool()> &heads) {
    MstMinor sample{G.n, {}};
    for (const auto& e : G.edges) {
        if (heads()) sample.edges.push_back(e);
    }
    sample.drop_isolates();
    return sample;
}

static void remove_heavy_edges(
    MstMinor &G, const MstMinor &original, const std::vector<NetworKit::edgeid> &provisional,
    std::vector<bool> &mark) {
    // Rebind to the parent, including vertices absent from the sample.
    MstMinor forest{G.n, {}};
    for (const auto& e : G.edges) mark[e.id] = false;
    for (auto id : provisional) mark[id] = true;
    for (const auto& e : G.edges) {
        if (mark[e.id]) forest.edges.push_back(e);
    }
    auto maxima = mst_path_maxima(forest, G.edges);
    std::size_t kept = 0;
    for (std::size_t i = 0; i < G.edges.size(); ++i) {
        const auto& e = G.edges[i];
        if (maxima[i] == NetworKit::none || !(original.edges[maxima[i]] < e)) {
            G.edges[kept++] = e;
        }
    }
    G.edges.resize(kept);
}

// Karger, Klein and Tarjan §3. Only the two contraction rounds and the
// right child contribute to the answer. Marks are reset only on local IDs.
static void sample_msf(
    MstMinor G, const MstMinor &original, const std::function<bool()> &heads,
    std::vector<bool> &mark, std::vector<NetworKit::edgeid> &answer) {
    for (int step = 0; step < 2 && !G.edges.empty(); ++step) G.boruvka(answer);
    if (G.edges.empty()) return;

    std::vector<NetworKit::edgeid> provisional;
    sample_msf(sample_half(G, heads), original, heads, mark, provisional);
    remove_heavy_edges(G, original, provisional, mark);
    sample_msf(std::move(G), original, heads, mark, answer);
}

std::vector<NetworKit::edgeid> MstInput::kkt(const std::function<bool()> &heads) const {
    auto G = original;
    G.simplify();
    G.drop_isolates();
    std::vector<NetworKit::edgeid> answer;
    std::vector<bool> mark(original.edges.size());
    sample_msf(std::move(G), original, heads, mark, answer);
    return answer;
}

std::vector<NetworKit::edgeid> MstInput::kkt() const {
    return kkt([] { return Aux::Random::integer(1) != 0; });
}

void KargerKleinTarjanMinimumSpanningTree::run() {
    initialize();
    MstInput input(graph);
    input.write(tree, input.kkt());
    hasRun = true;
}

}  // namespace Koala
