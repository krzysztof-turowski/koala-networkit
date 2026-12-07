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
    join_bucket.resize(bound);
    bool built = decompose({NetworKit::none, std::move(vertices)});

    // Only the vertex index buffer is needed in the verification phase.
    std::vector<bool>().swap(member);
    std::vector<bool>().swap(neighbor);
    std::vector<NetworKit::count>().swap(degree);
    std::vector<NetworKit::index>().swap(join_bucket);
    return built;
}

std::vector<std::vector<NetworKit::node>> DahlhausCographRecognition::induced_components(
    const std::vector<NetworKit::node>& vertices, bool complement) {
    if (vertices.empty()) {
        return {};
    }
    // Compact this one induced graph so component initialization costs
    // its own size, including when many small siblings are processed.
    NetworKit::Graph subgraph(vertices.size());
    for (NetworKit::index i = 0; i < vertices.size(); ++i) {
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
    for (auto& group : groups) {
        for (auto& v : group) {
            v = vertices[v];
        }
    }
    return groups;
}

NetworKit::node DahlhausCographRecognition::choose_pivot(
    const std::vector<NetworKit::node>& vertices,
    NetworKit::count low, NetworKit::count high) {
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
    const Branch& branch, NetworKit::node v) {
    auto groups = nonneighbor_components(branch.vertices, v);
    auto by_size = order_by_gamma_size(groups, branch.vertices.size());
    auto joins = neighborhood_differences(branch.vertices, groups, by_size);
    for (auto u : graph.neighborRange(v)) {
        neighbor[u] = false;
    }
    return construct_spine(branch.parent, v, groups, by_size, joins);
}

std::vector<std::vector<NetworKit::node>> DahlhausCographRecognition::nonneighbor_components(
    const std::vector<NetworKit::node>& vertices, NetworKit::node v) {
    for (auto u : graph.neighborRange(v)) {
        neighbor[u] = true;
    }
    std::vector<NetworKit::node> outside;
    for (auto u : vertices) {
        if (!neighbor[u] && u != v) {
            outside.push_back(u);
        }
        join_bucket[u] = NetworKit::none;
    }
    return induced_components(outside, false);
}

std::vector<std::vector<NetworKit::index>> DahlhausCographRecognition::order_by_gamma_size(
    const std::vector<std::vector<NetworKit::node>>& groups, NetworKit::count n) {
    // Count each distinct external neighbor across the whole component.
    std::vector<std::vector<NetworKit::index>> by_size(n + 1);
    for (NetworKit::index i = 0; i < groups.size(); ++i) {
        NetworKit::count size = 0;
        for (auto w : groups[i]) {
            for (auto u : graph.neighborRange(w)) {
                if (neighbor[u] && member[u] && join_bucket[u] != i) {
                    ++size;
                    join_bucket[u] = i;
                }
            }
        }
        by_size[size].push_back(i);
    }
    return by_size;
}

std::vector<std::vector<NetworKit::node>> DahlhausCographRecognition::neighborhood_differences(
    const std::vector<NetworKit::node>& vertices,
    const std::vector<std::vector<NetworKit::node>>& groups,
    const std::vector<std::vector<NetworKit::index>>& by_size) {
    // Lemmas 1-3. The first representative seeing u determines its join level.
    for (auto u : vertices) {
        join_bucket[u] = NetworKit::none;
    }
    for (NetworKit::index k = 0; k < by_size.size(); ++k) {
        for (auto i : by_size[k]) {
            for (auto u : graph.neighborRange(groups[i].front())) {
                if (member[u] && neighbor[u] && join_bucket[u] == NetworKit::none) {
                    join_bucket[u] = k;
                }
            }
        }
    }
    std::vector<std::vector<NetworKit::node>> joins(by_size.size() + 1);
    for (auto u : vertices) {
        if (neighbor[u]) {
            auto k = join_bucket[u] == NetworKit::none ? by_size.size() : join_bucket[u];
            joins[k].push_back(u);
        }
    }
    return joins;
}

std::vector<DahlhausCographRecognition::Branch> DahlhausCographRecognition::construct_spine(
    NetworKit::node parent, NetworKit::node v,
    std::vector<std::vector<NetworKit::node>>& groups,
    const std::vector<std::vector<NetworKit::index>>& by_size,
    std::vector<std::vector<NetworKit::node>>& joins) {
    std::vector<Branch> children;
    for (NetworKit::index k = 0; k < joins.size(); ++k) {
        if (!joins[k].empty()) {
            parent = cotree.ensureOperation(parent, NodeType::JOIN_NODE);
            children.push_back({parent, std::move(joins[k])});
        }
        if (k < by_size.size() && !by_size[k].empty()) {
            parent = cotree.ensureOperation(parent, NodeType::UNION_NODE);
            for (auto i : by_size[k]) {
                children.push_back({parent, std::move(groups[i])});
            }
        }
    }
    cotree.addLeaf(parent, v);
    return children;
}

bool DahlhausCographRecognition::large_component(
    const Branch& branch, NetworKit::count bound) {
    // Page 39. V' contains only high vertices of the parent graph.
    // Its complement components must satisfy the recursion size bound.
    auto parent = cotree.ensureOperation(branch.parent, NodeType::JOIN_NODE);
    for (auto& group : induced_components(branch.vertices, true)) {
        if (group.size() > bound || !decompose({parent, std::move(group)})) {
            return false;
        }
    }
    return true;
}

bool DahlhausCographRecognition::decompose(const Branch& branch) {
    NetworKit::count n = branch.vertices.size();
    if (n == 1) {
        cotree.addLeaf(branch.parent, branch.vertices.front());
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
    for (const auto& child : children) {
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
bool DahlhausCographRecognition::verify_cotree(std::vector<NetworKit::node>& leaf) const {
    // Page 40. Count all pairs whose LCA is a join and independently
    // check every input edge. Fold the binary join products left to right.
    std::vector<NetworKit::node> order;
    if (cotree.getRoot() != NetworKit::none) {
        order.push_back(cotree.getRoot());
    }
    for (NetworKit::index i = 0; i < order.size(); ++i) {
        const auto& node = cotree.getNode(order[i]);
        if (node.type == NodeType::LEAF) {
            leaf[node.number] = order[i];
        }
        for (auto w : cotree.children(order[i])) {
            order.push_back(w);
        }
    }
    std::vector<NetworKit::node> heavy(cotree.upperNodeIdBound(), NetworKit::none);
    return represented_edge_count_matches(order, heavy)
        && every_edge_has_join_lca(order, heavy, leaf);
}

bool DahlhausCographRecognition::represented_edge_count_matches(
    const std::vector<NetworKit::node>& order, std::vector<NetworKit::node>& heavy) const {
    std::vector<NetworKit::count> size(cotree.upperNodeIdBound());
    auto remaining = graph.numberOfEdges() / (graph.isDirected() ? 2 : 1);
    for (NetworKit::index i = order.size(); i-- > 0;) {
        auto v = order[i];
        const auto& node = cotree.getNode(v);
        size[v] = node.type == NodeType::LEAF;
        for (auto w : cotree.children(v)) {
            if (node.type == NodeType::JOIN_NODE) {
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
    return remaining == 0;
}

bool DahlhausCographRecognition::every_edge_has_join_lca(
    const std::vector<NetworKit::node>& order, const std::vector<NetworKit::node>& heavy,
    const std::vector<NetworKit::node>& leaf) const {
    std::vector<NetworKit::node> head(cotree.upperNodeIdBound());
    std::vector<NetworKit::count> depth(cotree.upperNodeIdBound());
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
        if (cotree.getNode(lca).type != NodeType::JOIN_NODE) {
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
        is_cograph = State::COGRAPH;
    } else {
        cotree.clear();
        is_cograph = State::NOT_COGRAPH;
    }
    hasRun = true;
}

} /* namespace Koala */
