/*
 * GreedyVertexColoring.cpp
 *
 *  Created on: 22.10.2021
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#include "coloring/GreedyVertexColoring.hpp"

#include <bit>
#include <span>

#include <algorithm>
#include <iterator>
#include <set>
#include <tuple>
#include <vector>

#include "details/ColoringOrder.hpp"

namespace Koala {

ColoringBuckets::ColoringBuckets(const NetworKit::Graph &graph)
    : entries(graph.upperNodeIdBound()), head(graph.numberOfNodes() + 1, NetworKit::none),
      minimum(head.size()) {}

void ColoringBuckets::insert(NetworKit::node u, NetworKit::count key) {
    entries[u] = {key, NetworKit::none, head[key]};
    if (head[key] != NetworKit::none) {
        entries[head[key]].prev = u;
    }
    head[key] = u;
    minimum = std::min(minimum, key);
}

bool ColoringBuckets::contains(NetworKit::node u) const {
    return entries[u].key != NetworKit::none;
}

void ColoringBuckets::remove(NetworKit::node u) {
    auto& entry = entries[u];
    if (entry.prev == NetworKit::none) {
        head[entry.key] = entry.next;
    } else {
        entries[entry.prev].next = entry.next;
    }
    if (entry.next != NetworKit::none) {
        entries[entry.next].prev = entry.prev;
    }
    entry.key = NetworKit::none;
}

void ColoringBuckets::decrease(NetworKit::node u) {
    const auto key = entries[u].key;
    remove(u);
    insert(u, key - 1);
}

NetworKit::node ColoringBuckets::pop() {
    while (minimum < head.size() && head[minimum] == NetworKit::none) {
        ++minimum;
    }
    if (minimum == head.size()) {
        return NetworKit::none;
    }
    const auto u = head[minimum];
    remove(u);
    return u;
}

NeighborColors::NeighborColors(NetworKit::count bound) : trees(bound) {}

void NeighborColors::clear(NetworKit::node u) {
    trees[u].clear();
}

bool NeighborColors::insert(NetworKit::node u, NetworKit::count color) {
    auto& tree = trees[u];
    const Branch leaf{color, 0, {}};
    if (tree.empty()) {
        tree.push_back(leaf);
        return true;
    }
    NetworKit::index i = 0;
    while (tree[i].sample != color) {
        const auto bit = std::bit_floor(tree[i].sample ^ color);
        if (bit > tree[i].bit) {
            // The common prefix ends before this subtree's first branch.
            const auto left = tree.size();
            const auto side = (color & bit) != 0;
            tree.push_back(tree[i]);
            tree.push_back(leaf);
            tree[i] = {color, bit, {left + !side, left + side}};
            return true;
        }
        i = tree[i].child[(color & tree[i].bit) != 0];
    }
    return false;
}

// Mark with the current vertex ID. At most deg(u) positive labels can be skipped.
static NetworKit::count least_color(
    const NetworKit::Graph &graph, NetworKit::node u,
    const std::vector<NetworKit::count> &colors, std::vector<NetworKit::node> &seen) {
    graph.forNeighborsOf(u, [&](NetworKit::node v) { seen[colors[v]] = u; });
    NetworKit::count c = 1;
    while (seen[c] == u) {
        ++c;
    }
    return c;
}

std::vector<NetworKit::count> first_fit(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &order) {
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound());
    std::vector<NetworKit::node> seen(graph.numberOfNodes() + 1, NetworKit::none);
    for (auto u : order) {
        colors[u] = least_color(graph, u, colors, seen);
    }
    return colors;
}

void RandomSequentialVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound());
    std::vector<NetworKit::node> seen(graph.numberOfNodes() + 1, NetworKit::none);
    graph.forNodesInRandomOrder([&](auto u) { colors[u] = least_color(graph, u, colors, seen); });
    finish(colors);
}

void LargestFirstVertexColoring::run() {
    hasRun = false;
    std::vector<std::vector<NetworKit::node>> by_degree(graph.numberOfNodes());
    for (auto u : graph.nodeRange()) {
        by_degree[graph.degree(u)].push_back(u);
    }
    std::vector<NetworKit::node> order;
    order.reserve(graph.numberOfNodes());
    for (auto it = by_degree.rbegin(); it != by_degree.rend(); ++it) {
        order.insert(order.end(), it->begin(), it->end());
    }
    finish(first_fit(graph, order));
}

std::vector<NetworKit::node> smallest_last(const NetworKit::Graph &graph) {
    ColoringBuckets remaining(graph);
    for (auto u : graph.nodeRange()) {
        remaining.insert(u, graph.degree(u));
    }
    std::vector<NetworKit::node> order(graph.numberOfNodes());
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        *it = remaining.pop();
        graph.forNeighborsOf(*it, [&](NetworKit::node v) {
            if (remaining.contains(v)) {
                remaining.decrease(v);
            }
        });
    }
    return order;
}

void SmallestLastVertexColoring::run() {
    hasRun = false;
    finish(first_fit(graph, smallest_last(graph)));
}

// Both orders maximize (score, degree), with smaller IDs first on a tie.
// Only the selection and neighbor updates depend on the ordering rule.
template <class Select, class Update>
static std::vector<NetworKit::node> priority_order(
    const NetworKit::Graph &graph, Select &&select, Update &&update,
    std::span<const NetworKit::node> seed = {}) {
    const auto n = graph.numberOfNodes();
    const auto bound = graph.upperNodeIdBound();
    std::vector<NetworKit::count> score(bound), degree(bound);
    std::vector<bool> placed(bound);
    std::vector<NetworKit::node> order, active, isolated;
    order.reserve(n);
    auto priority = [&](NetworKit::node u) noexcept {
        return std::tuple(score[u], degree[u], NetworKit::none - u);
    };
    // O(B + min(n², m log n)) time. Isolates follow all positive-degree vertices.
    const bool scan = graph.numberOfEdges() / (n + 1) > n / std::bit_width(n + 1);
    std::set<std::tuple<NetworKit::count, NetworKit::count, NetworKit::node>> queue;
    auto place = [&](NetworKit::node u, bool queued) {
        order.push_back(u);
        placed[u] = true;
        select(u);
        graph.forNeighborsOf(u, [&](NetworKit::node v) {
            if (placed[v]) {
                return;
            }
            if (queued) {
                queue.erase(priority(v));
            }
            update(u, v, score[v], degree[v]);
            if (queued) {
                queue.insert(priority(v));
            }
        });
    };
    for (auto u : graph.nodeRange()) {
        degree[u] = graph.degree(u);
    }
    // Build priorities only after the clique has updated all remaining vertices.
    for (auto u : seed) {
        place(u, false);
    }
    for (auto u : graph.nodeRange()) {
        if (placed[u]) {
            continue;
        }
        // A vertex with zero residual degree can still have positive saturation.
        if (!graph.degree(u)) {
            isolated.push_back(u);
        } else if (scan) {
            active.push_back(u);
        } else {
            queue.insert(priority(u));
        }
    }
    while (!active.empty() || !queue.empty()) {
        NetworKit::node u;
        if (scan) {
            auto it = std::ranges::max_element(active, {}, priority);
            u = *it;
            *it = active.back();
            active.pop_back();
        } else {
            auto it = std::prev(queue.end());
            u = NetworKit::none - std::get<2>(*it);
            queue.erase(it);
        }
        place(u, !scan);
    }
    for (auto u : isolated) {
        select(u);
        order.push_back(u);
    }
    return order;
}

// Kubale–Jackowski §3.1.1. Count all earlier neighbors and retain original degrees.
std::vector<NetworKit::node> greedy_largest_first(const NetworKit::Graph &graph) {
    return priority_order(
        graph, [](auto) {}, [](auto, auto, auto &earlier, auto&) { ++earlier; });
}

// Brélaz §1. Count distinct colors and use degree in the uncolored subgraph.
std::vector<NetworKit::count> dsatur(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> &order,
    std::span<const NetworKit::node> seed) {
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound());
    std::vector<NetworKit::node> seen(graph.numberOfNodes() + 1, NetworKit::none);
    NeighborColors adjacent(graph.upperNodeIdBound());
    order = priority_order(
        graph, [&](auto u) { colors[u] = least_color(graph, u, colors, seen); },
        [&](auto u, auto v, auto &saturation, auto &degree) {
            saturation += adjacent.insert(v, colors[u]);
            --degree;
        }, seed);
    return colors;
}

void SaturatedLargestFirstVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::node> order;
    finish(dsatur(graph, order));
}

void GreedyIndependentSetVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound());
    std::vector<NetworKit::node> uncolored;
    for (auto u : graph.nodeRange()) {
        uncolored.push_back(u);
    }
    ColoringBuckets eligible(graph);
    // Johnson's GIS. Degrees always refer to the subgraph induced by available vertices.
    auto exclude = [&](auto u) {
        eligible.remove(u);
        graph.forNeighborsOf(u, [&](NetworKit::node v) {
            if (eligible.contains(v)) {
                eligible.decrease(v);
            }
        });
    };
    for (NetworKit::count c = 1; !uncolored.empty(); ++c) {
        for (auto u : uncolored) {
            NetworKit::count degree = 0;
            graph.forNeighborsOf(u, [&](NetworKit::node v) { degree += colors[v] == 0; });
            eligible.insert(u, degree);
        }
        // Only vertices compatible with every member of this class remain eligible.
        for (auto u = eligible.pop(); u != NetworKit::none; u = eligible.pop()) {
            colors[u] = c;
            graph.forNeighborsOf(u, [&](NetworKit::node v) {
                if (eligible.contains(v)) {
                    exclude(v);
                }
            });
        }
        std::erase_if(uncolored, [&](auto u) noexcept { return colors[u] != 0; });
    }
    finish(colors);
}

} /* namespace Koala */
