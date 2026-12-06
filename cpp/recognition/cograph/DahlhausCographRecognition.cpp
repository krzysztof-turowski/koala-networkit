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

bool DahlhausCographRecognition::build_cotree() {
    std::vector<NetworKit::node> vertices;
    for (auto v : graph.nodeRange()) {
        vertices.push_back(v);
    }
    if (vertices.empty()) {
        return true;
    }
    auto bound = graph.upperNodeIdBound();
    member.assign(bound, false);
    neighbor.assign(bound, false);
    degree.resize(bound);
    index.assign(bound, NetworKit::none);
    level.resize(bound);
    bool built = decompose({NetworKit::none, std::move(vertices)});

    // Only the vertex index buffer is needed in the verification phase.
    std::vector<bool>().swap(member);
    std::vector<bool>().swap(neighbor);
    std::vector<NetworKit::count>().swap(degree);
    std::vector<NetworKit::index>().swap(level);
    return built;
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
    const std::vector<NetworKit::node> &vertices, bool complement) {
    if (vertices.empty()) {
        return {};
    }
    // Compact this one induced graph so component initialization costs
    // its own size, including when many small siblings are processed.
    NetworKit::Graph subgraph(vertices.size());
    for (size_t i = 0; i < vertices.size(); ++i) {
        index[vertices[i]] = i;
    }
    for (auto v : vertices) {
        for (auto u : graph.neighborRange(v)) {
            if (u < v && index[u] != NetworKit::none) {
                subgraph.addEdge(index[u], index[v]);
            }
        }
    }
    for (auto v : vertices) {
        index[v] = NetworKit::none;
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
    const std::vector<NetworKit::node> &vertices,
    std::size_t low, std::size_t high) {
    for (auto v : vertices) {
        member[v] = true;
    }
    for (auto v : vertices) {
        degree[v] = 0;
        for (auto u : graph.neighborRange(v)) {
            degree[v] += member[u];
        }
    }
    for (auto v : vertices) {
        if (low <= degree[v] && degree[v] <= high) {
            return v;
        }
    }
    // High/low case (lemmas 4-6): choose a low vertex whose
    // neighborhood in H is largest. An all-high set is handled separately.
    auto pivot = NetworKit::none;
    NetworKit::count best = 0;
    for (auto v : vertices) {
        if (degree[v] < low) {
            NetworKit::count score = 0;
            for (auto u : graph.neighborRange(v)) {
                score += member[u] && degree[u] > high;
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
    const Branch &branch, NetworKit::node v) {
    // Lemmas 1-3. Equal external neighborhood sizes give one union
    // level. A pivot neighbor enters the intervening join level at the
    // first component whose representative sees it (or after the last).
    for (auto u : graph.neighborRange(v)) {
        neighbor[u] = true;
    }
    std::vector<NetworKit::node> outside;
    for (auto u : branch.vertices) {
        if (!neighbor[u] && u != v) {
            outside.push_back(u);
        }
        level[u] = NetworKit::none;
    }
    auto groups = components(outside, false);
    std::vector<std::vector<size_t>> by_size(branch.vertices.size() + 1);
    for (size_t i = 0; i < groups.size(); ++i) {
        size_t size = 0;
        for (auto w : groups[i]) {
            for (auto u : graph.neighborRange(w)) {
                if (neighbor[u] && member[u] && level[u] != i) {
                    ++size;
                    level[u] = i;
                }
            }
        }
        by_size[size].push_back(i);
    }
    for (auto u : branch.vertices) {
        level[u] = NetworKit::none;
    }
    for (size_t k = 0; k < by_size.size(); ++k) {
        for (auto i : by_size[k]) {
            for (auto u : graph.neighborRange(groups[i].front())) {
                if (member[u] && neighbor[u] && level[u] == NetworKit::none) {
                    level[u] = k;
                }
            }
        }
    }
    std::vector<std::vector<NetworKit::node>> joins(by_size.size() + 1);
    for (auto u : branch.vertices) {
        if (neighbor[u]) {
            auto k = level[u] == NetworKit::none ? by_size.size() : level[u];
            joins[k].push_back(u);
        }
    }
    for (auto u : graph.neighborRange(v)) {
        neighbor[u] = false;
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
    attach(NodeType::LEAF, parent, v);
    return children;
}

bool DahlhausCographRecognition::large_component(
    const Branch &branch, std::size_t bound) {
    // Page 39. V' contains only high vertices of the parent graph.
    // Its complement components must satisfy the recursion size bound.
    auto parent = attach(NodeType::COMPLEMENT_NODE, branch.parent);
    for (auto &group : components(branch.vertices, true)) {
        if (group.size() > bound || !decompose({parent, std::move(group)})) {
            return false;
        }
    }
    return true;
}

bool DahlhausCographRecognition::decompose(const Branch &branch) {
    auto n = branch.vertices.size();
    if (n == 1) {
        attach(NodeType::LEAF, branch.parent, branch.vertices.front());
        return true;
    }
    // Dahlhaus requires a > 4. Use a = 5, with inclusive middle
    // thresholds ceil(n/5) and floor(4n/5), without multiplying n.
    auto low = n / 5 + (n % 5 != 0);
    auto high = n - low;
    auto v = choose_pivot(branch.vertices, low, high);
    std::vector<Branch> children;
    if (v != NetworKit::none) {
        children = pivot_branches(branch, v);
    }
    for (auto u : branch.vertices) {
        member[u] = false;
    }
    if (v == NetworKit::none) {
        return large_component(branch, high);
    }
    for (const auto &child : children) {
        if (child.vertices.size() > high) {
            if (!large_component(child, high)) {
                return false;
            }
        } else if (!decompose(child)) {
            return false;
        }
    }
    return true;
}

// The builder labels the candidate's leaves bijectively with the vertices of G.
bool DahlhausCographRecognition::verify_cotree(std::vector<NetworKit::node> &leaf) const {
    // Page 40. Count all pairs whose LCA is a join and independently
    // check every input edge. Fold the binary join products left to right.
    auto n = cotree.upperNodeIdBound();
    std::vector<NetworKit::count> size(n);
    std::vector<NetworKit::node> heavy(n, NetworKit::none), head(n), depth(n);
    auto remaining = graph.numberOfEdges() / (graph.isDirected() ? 2 : 1);
    std::vector<NetworKit::node> order;
    if (cotree.getRoot() != NetworKit::none) {
        order.push_back(cotree.getRoot());
    }
    for (size_t i = 0; i < order.size(); ++i) {
        const auto &node = cotree.getNode(order[i]);
        if (node.type == NodeType::LEAF) {
            leaf[node.number] = order[i];
        }
        for (auto w = node.first_child; w != NetworKit::none; w = cotree.getNode(w).next_sibling) {
            order.push_back(w);
        }
    }
    for (size_t i = order.size(); i-- > 0;) {
        auto v = order[i];
        const auto &node = cotree.getNode(v);
        size[v] = node.type == NodeType::LEAF;
        for (auto w = node.first_child; w != NetworKit::none;
                w = cotree.getNode(w).next_sibling) {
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
        auto p = cotree.getNode(v).parent;
        head[v] = p != NetworKit::none && heavy[p] == v ? head[p] : v;
        depth[v] = p == NetworKit::none ? 0 : depth[p] + 1;
    }
    for (auto [x, y] : graph.edgeRange()) {
        auto u = leaf[x], v = leaf[y];
        while (head[u] != head[v]) {
            if (depth[head[u]] < depth[head[v]]) {
                std::swap(u, v);
            }
            u = cotree.getNode(head[u]).parent;
        }
        auto lca = depth[u] < depth[v] ? u : v;
        if (cotree.getNode(lca).type != NodeType::COMPLEMENT_NODE) {
            return false;
        }
    }
    return true;
}

void DahlhausCographRecognition::run() {
    hasRun = false;
    cotree.clear();
    bool built = build_cotree();
    // The local subgraph indices can now be overwritten with cotree leaf IDs.
    auto leaf = std::move(index);
    if (built && verify_cotree(leaf)) {
        cotree.prepared = true;
        is_cograph = State::COGRAPH;
    } else {
        cotree.clear();
        is_cograph = State::NOT_COGRAPH;
    }
    hasRun = true;
}

} /* namespace Koala */
