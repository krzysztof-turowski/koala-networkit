/*
 * GreedyVertexColoring.cpp
 *
 *  Created on: 22.10.2021
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#include "coloring/GreedyVertexColoring.hpp"

#include <algorithm>
#include <bit>
#include <iterator>
#include <ranges>
#include <set>
#include <span>
#include <tuple>
#include <unordered_set>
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
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound(), UNCOLORED);
    std::vector<NetworKit::node> seen(graph.numberOfNodes() + 1, NetworKit::none);
    for (auto u : order) {
        colors[u] = least_color(graph, u, colors, seen);
    }
    return colors;
}

std::vector<NetworKit::node> smallest_last(const NetworKit::Graph &graph) {
    ColoringBuckets remaining(graph);
    for (auto u : graph.nodeRange()) {
        remaining.insert(u, graph.degree(u));
    }
    std::vector<NetworKit::node> order(graph.numberOfNodes());
    for (auto& u : std::views::reverse(order)) {
        u = remaining.pop();
        graph.forNeighborsOf(
            u, [&](NetworKit::node v) {
                if (remaining.contains(v)) {
                    remaining.decrease(v);
                }
            });
    }
    return order;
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
    std::vector<NetworKit::node> order, active;
    order.reserve(n);
    auto priority = [&](NetworKit::node u) noexcept {
        return std::tuple(score[u], degree[u], NetworKit::none - u);
    };
    // Priority selection takes O(B + min(n², m log n)) time.
    const bool scan = graph.numberOfEdges() / (n + 1) > n / std::bit_width(n + 1);
    std::set<std::tuple<NetworKit::count, NetworKit::count, NetworKit::node>> queue;
    auto place = [&](NetworKit::node u, bool queued) {
        order.push_back(u);
        score[u] = NetworKit::none;
        select(u);
        graph.forNeighborsOf(
            u, [&](NetworKit::node v) {
                if (score[v] == NetworKit::none) {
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
        // A vertex with zero residual degree can still have positive saturation.
        if (score[u] == NetworKit::none || !graph.degree(u)) {
            continue;
        }
        if (scan) {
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
    // Only isolates remain, tied in increasing ID order.
    for (auto u : graph.nodeRange()) {
        if (score[u] != NetworKit::none) {
            place(u, false);
        }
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
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound(), UNCOLORED);
    std::vector<NetworKit::node> seen(graph.numberOfNodes() + 1, NetworKit::none);
    std::vector<std::unordered_set<NetworKit::count>> adjacent(graph.upperNodeIdBound());
    order = priority_order(
        graph, [&](auto u) { colors[u] = least_color(graph, u, colors, seen); },
        [&](auto u, auto v, auto &saturation, auto &degree) {
            saturation += adjacent[v].insert(colors[u]).second;
            --degree;
        }, seed);
    return colors;
}

void RandomSequentialVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound(), UNCOLORED);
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
    for (const auto& bucket : std::views::reverse(by_degree)) {
        order.insert(order.end(), bucket.begin(), bucket.end());
    }
    finish(first_fit(graph, order));
}

void SmallestLastVertexColoring::run() {
    hasRun = false;
    finish(first_fit(graph, smallest_last(graph)));
}

void SaturatedLargestFirstVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::node> order;
    finish(dsatur(graph, order));
}

void GreedyIndependentSetVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound(), UNCOLORED);
    std::vector<NetworKit::node> rest;
    std::ranges::copy(graph.nodeRange(), std::back_inserter(rest));
    // Johnson D2. Rebuild POSS from REST at the start of each color class.
    // Bucket keys are degrees in the subgraph induced by POSS.
    ColoringBuckets poss(graph);
    auto exclude = [&](auto u) {
        poss.remove(u);
        graph.forNeighborsOf(
            u, [&](NetworKit::node v) {
                if (poss.contains(v)) {
                    poss.decrease(v);
                }
            });
    };
    for (NetworKit::count color = 1; !rest.empty(); ++color) {
        for (auto u : rest) {
            const NetworKit::count degree = std::ranges::count_if(
                graph.neighborRange(u), [&](auto v) noexcept { return colors[v] == UNCOLORED; });
            poss.insert(u, degree);
        }
        for (auto x = poss.pop(); x != NetworKit::none; x = poss.pop()) {
            colors[x] = color;
            graph.forNeighborsOf(
                x, [&](NetworKit::node v) {
                    if (poss.contains(v)) {
                        exclude(v);
                    }
                });
        }
        std::erase_if(rest, [&](auto u) noexcept { return colors[u] != UNCOLORED; });
    }
    finish(colors);
}

} /* namespace Koala */
