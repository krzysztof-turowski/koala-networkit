/*
 * DahlhausCographRecognition.cpp
 *
 *  Created on: 07.06.2024
 *      Author: fixikmila
 */

#include <numeric>
#include <utility>
#include <vector>

#include <networkit/components/ConnectedComponents.hpp>

#include "graph/GraphTools.hpp"
#include "recognition/CographRecognition.hpp"

namespace Koala {

struct DahlhausCographRecognition::Branch {
    NetworKit::node parent;
    std::vector<NetworKit::node> vertices;
};

struct DahlhausCographRecognition::DecompositionState {
    explicit DecompositionState(NetworKit::count bound)
        : member(bound), neighbor(bound), degree(bound), index(bound, NetworKit::none),
          level(bound) { }

    std::vector<bool> member, neighbor;
    std::vector<NetworKit::count> degree;
    std::vector<NetworKit::node> index, level;
};

bool DahlhausCographRecognition::build_cotree() {
    std::vector<NetworKit::node> vertices;
    for (auto v : graph.nodeRange()) {
        vertices.push_back(v);
    }
    if (vertices.empty()) {
        return true;
    }
    DecompositionState state(graph.upperNodeIdBound());
    return decompose(state, {NetworKit::none, std::move(vertices)});
}

NetworKit::node DahlhausCographRecognition::attach(
    NodeType type, NetworKit::node parent, NetworKit::node number) {
    if (parent != NetworKit::none && cotree.getNode(parent).type == type) {
        return parent;
    }
    auto u = cotree.add(type, number);
    if (parent == NetworKit::none) {
        cotree.setRoot(u);
    } else {
        cotree.addChild(parent, u);
    }
    return u;
}

std::vector<std::vector<NetworKit::node>> DahlhausCographRecognition::components(
    DecompositionState &state, const std::vector<NetworKit::node> &vertices, bool complement) {
    if (vertices.empty()) {
        return {};
    }
    // Compact this one induced graph so component initialization costs
    // its own size, including when many small siblings are processed.
    NetworKit::Graph subgraph(vertices.size());
    for (size_t i = 0; i < vertices.size(); ++i) {
        state.index[vertices[i]] = i;
    }
    for (auto v : vertices) {
        for (auto u : graph.neighborRange(v)) {
            if (u < v && state.index[u] != NetworKit::none) {
                subgraph.addEdge(state.index[u], state.index[v]);
            }
        }
    }
    for (auto v : vertices) {
        state.index[v] = NetworKit::none;
    }
    std::vector<std::vector<NetworKit::node>> groups;
    if (complement) {
        std::vector<NetworKit::node> ids(vertices.size());
        std::iota(ids.begin(), ids.end(), NetworKit::node{0});
        groups = GraphTools::complementComponents(subgraph, ids);
    } else {
        NetworKit::ConnectedComponents cc(subgraph);
        cc.run();
        groups = cc.getComponents();
    }
    for (auto &group : groups) {
        for (auto &v : group) {
            v = vertices[v];
        }
    }
    return groups;
}

NetworKit::node DahlhausCographRecognition::choose_pivot(
    DecompositionState &state, const std::vector<NetworKit::node> &vertices,
    std::size_t low, std::size_t high) {
    for (auto v : vertices) {
        state.member[v] = true;
    }
    for (auto v : vertices) {
        state.degree[v] = 0;
        for (auto u : graph.neighborRange(v)) {
            state.degree[v] += state.member[u];
        }
    }
    for (auto v : vertices) {
        if (low <= state.degree[v] && state.degree[v] <= high) {
            return v;
        }
    }
    // High/low case (lemmas 4-6): choose a low vertex whose
    // neighborhood in H is largest. An all-high set is handled separately.
    auto pivot = NetworKit::none;
    NetworKit::count best = 0;
    for (auto v : vertices) {
        if (state.degree[v] < low) {
            NetworKit::count score = 0;
            for (auto u : graph.neighborRange(v)) {
                score += state.member[u] && state.degree[u] > high;
            }
            if (pivot == NetworKit::none || score > best) {
                best = score;
                pivot = v;
            }
        }
    }
    return pivot;
}

std::vector<DahlhausCographRecognition::Branch> DahlhausCographRecognition::pivot_branches(
    DecompositionState &state, const Branch &branch, NetworKit::node pivot) {
    // Lemmas 1-3. Equal external neighborhood sizes give one union
    // level. A pivot neighbor enters the intervening join level at the
    // first component whose representative sees it (or after the last).
    for (auto u : graph.neighborRange(pivot)) {
        state.neighbor[u] = true;
    }
    std::vector<NetworKit::node> outside;
    for (auto u : branch.vertices) {
        if (!state.neighbor[u] && u != pivot) {
            outside.push_back(u);
        }
        state.level[u] = NetworKit::none;
    }
    auto groups = components(state, outside, false);
    std::vector<std::vector<size_t>> by_size(branch.vertices.size() + 1);
    for (size_t i = 0; i < groups.size(); ++i) {
        size_t size = 0;
        for (auto v : groups[i]) {
            for (auto u : graph.neighborRange(v)) {
                if (state.neighbor[u] && state.member[u] && state.level[u] != i) {
                    ++size;
                    state.level[u] = i;
                }
            }
        }
        by_size[size].push_back(i);
    }
    for (auto u : branch.vertices) {
        state.level[u] = NetworKit::none;
    }
    for (size_t k = 0; k < by_size.size(); ++k) {
        for (auto i : by_size[k]) {
            for (auto u : graph.neighborRange(groups[i].front())) {
                if (state.member[u] && state.neighbor[u] && state.level[u] == NetworKit::none) {
                    state.level[u] = k;
                }
            }
        }
    }
    std::vector<std::vector<NetworKit::node>> joins(by_size.size() + 1);
    for (auto u : branch.vertices) {
        if (state.neighbor[u]) {
            auto k = state.level[u] == NetworKit::none ? by_size.size() : state.level[u];
            joins[k].push_back(u);
        }
    }
    for (auto u : graph.neighborRange(pivot)) {
        state.neighbor[u] = false;
    }
    auto parent = branch.parent;
    std::vector<Branch> children;
    for (size_t k = 0; k < joins.size(); ++k) {
        if (!joins[k].empty()) {
            parent = attach(NodeType::COMPLEMENT_NODE, parent);
            children.push_back({parent, std::move(joins[k])});
        }
        if (k < by_size.size() && !by_size[k].empty()) {
            parent = attach(NodeType::UNION_NODE, parent);
            for (auto i : by_size[k]) {
                children.push_back({parent, std::move(groups[i])});
            }
        }
    }
    attach(NodeType::LEAF, parent, pivot);
    return children;
}

bool DahlhausCographRecognition::large_component(
    DecompositionState &state, const Branch &branch, std::size_t bound) {
    // Page 39. V' contains only high vertices of the parent graph.
    // Its complement components must satisfy the recursion size bound.
    auto parent = attach(NodeType::COMPLEMENT_NODE, branch.parent);
    for (auto &group : components(state, branch.vertices, true)) {
        if (group.size() > bound || !decompose(state, {parent, std::move(group)})) {
            return false;
        }
    }
    return true;
}

bool DahlhausCographRecognition::decompose(
    DecompositionState &state, const Branch &branch) {
    auto n = branch.vertices.size();
    if (n == 1) {
        attach(NodeType::LEAF, branch.parent, branch.vertices.front());
        return true;
    }
    // Dahlhaus requires a > 4. Use a = 5, with inclusive middle
    // thresholds ceil(n/5) and floor(4n/5), without multiplying n.
    auto low = n / 5 + (n % 5 != 0);
    auto high = n - low;
    auto pivot = choose_pivot(state, branch.vertices, low, high);
    std::vector<Branch> children;
    if (pivot != NetworKit::none) {
        children = pivot_branches(state, branch, pivot);
    }
    for (auto u : branch.vertices) {
        state.member[u] = false;
    }
    if (pivot == NetworKit::none) {
        return large_component(state, branch, high);
    }
    for (const auto &child : children) {
        if (child.vertices.size() > high) {
            if (!large_component(state, child, high)) {
                return false;
            }
        } else if (!decompose(state, child)) {
            return false;
        }
    }
    return true;
}

// The builder labels the candidate's leaves bijectively with the vertices of G.
static bool verify_cotree(const NetworKit::Graph &G, const Cotree &tree) {
    // Page 40. Count all pairs whose LCA is a join and independently
    // check every input edge. Fold the binary join products left to right.
    auto n = tree.upperNodeIdBound();
    std::vector<NetworKit::count> size(n);
    std::vector<NetworKit::node> heavy(n, NetworKit::none), head(n), depth(n);
    auto remaining = G.numberOfEdges() / (G.isDirected() ? 2 : 1);
    std::vector<NetworKit::node> leaf(G.upperNodeIdBound());
    std::vector<NetworKit::node> order;
    if (tree.getRoot() != NetworKit::none) {
        order.push_back(tree.getRoot());
    }
    for (size_t i = 0; i < order.size(); ++i) {
        const auto &node = tree.getNode(order[i]);
        if (node.type == NodeType::LEAF) {
            leaf[node.number] = order[i];
        }
        for (auto w = node.first_child; w != NetworKit::none; w = tree.getNode(w).next_sibling) {
            order.push_back(w);
        }
    }
    for (size_t i = order.size(); i-- > 0;) {
        auto v = order[i];
        const auto &node = tree.getNode(v);
        size[v] = node.type == NodeType::LEAF;
        for (auto w = node.first_child; w != NetworKit::none;
                w = tree.getNode(w).next_sibling) {
            if (node.type == NodeType::COMPLEMENT_NODE) {
                if (size[v] > remaining / size[w]) {
                    return false;
                }
                remaining -= size[v] * size[w];
            }
            size[v] += size[w];
            if (heavy[v] == NetworKit::none || size[w] > size[heavy[v]]) {
                heavy[v] = w;
            }
        }
    }
    if (remaining != 0) {
        return false;
    }
    // Heavy paths answer edge LCA queries with O(n) words and O(log n)
    // parent jumps. Process parents before their children.
    for (auto v : order) {
        auto p = tree.getNode(v).parent;
        head[v] = p != NetworKit::none && heavy[p] == v ? head[p] : v;
        depth[v] = p == NetworKit::none ? 0 : depth[p] + 1;
    }
    for (auto [x, y] : G.edgeRange()) {
        auto u = leaf[x], v = leaf[y];
        while (head[u] != head[v]) {
            if (depth[head[u]] < depth[head[v]]) {
                std::swap(u, v);
            }
            u = tree.getNode(head[u]).parent;
        }
        auto lca = depth[u] < depth[v] ? u : v;
        if (tree.getNode(lca).type != NodeType::COMPLEMENT_NODE) {
            return false;
        }
    }
    return true;
}

void DahlhausCographRecognition::run() {
    hasRun = false;
    cotree.clear();
    if (build_cotree() && verify_cotree(graph, cotree)) {
        cotree.prepared = true;
        is_cograph = State::COGRAPH;
    } else {
        cotree.clear();
        is_cograph = State::NOT_COGRAPH;
    }
    hasRun = true;
}

} /* namespace Koala */
