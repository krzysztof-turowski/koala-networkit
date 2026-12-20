/*
 * EnumerationVertexColoring.cpp
 *
 * Created on: 06.02.2023
 *   Author: Zofia Glapa (zofia.glapa@student.uj.edu.pl)
 */

#include <algorithm>
#include <utility>
#include <vector>

#include "coloring/ExactVertexColoring.hpp"
#include "details/ColoringOrder.hpp"

namespace Koala {

static std::vector<NetworKit::index> inverse_order(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &order) {
    std::vector<NetworKit::index> rank(graph.upperNodeIdBound());
    for (size_t i = 0; i < order.size(); ++i) {
        rank[order[i]] = i;
    }
    return rank;
}

// Kubale–Jackowski §2. The initial strict bound admits the first complete coloring.
void EnumerationVertexColoring::initialize(NetworKit::count bound) {
    depth = 0;
    upper = bound + 1;
    colors.assign(graph.upperNodeIdBound(), 0);
    best.resize(graph.upperNodeIdBound());
    prefix.assign(order.size() + 1, 0);
    next.resize(order.size());
    blocked.assign(order.size() + 1, false);
}

// §3.1.1. FC is implicit. Cache just its second element for BACKWARDS.
// On resumption the first element is already known and the prefix is unchanged.
bool EnumerationVertexColoring::assign(NetworKit::count first) {
    const auto u = order[depth];
    const auto limit = std::min(upper - 1, prefix[depth] + 1);
    graph.forNeighborsOf(u, [&](NetworKit::node v) { blocked[colors[v]] = true; });
    auto feasible = [&](NetworKit::count c) {
        while (c <= limit && blocked[c]) {
            ++c;
        }
        return c;
    };
    const auto c = feasible(first);
    next[depth] = feasible(c + 1);
    graph.forNeighborsOf(u, [&](NetworKit::node v) { blocked[colors[v]] = false; });
    if (c > limit) {
        return false;
    }
    colors[u] = c;
    prefix[depth + 1] = std::max(prefix[depth], c);
    ++depth;
    return true;
}

void EnumerationVertexColoring::enumerate(NetworKit::count lower) {
    do {
        while (depth < order.size()) {
            if (!assign(1)) {
                break;
            }
        }
    } while (advance(lower));
}

bool EnumerationVertexColoring::advance(NetworKit::count lower) {
    if (depth == order.size()) {
        for (auto u : order) {
            best[u] = colors[u];
        }
        upper = prefix.back();
        // The first occurrence of the new strict bound is the resumption point.
        while (depth && prefix[depth] == upper) {
            colors[order[--depth]] = 0;
        }
    }
    if (upper <= lower || !backwards()) {
        finish(best);
        return false;
    }
    // Commit the known feasible alternative before Korman reorders the suffix.
    assign(next[depth]);
    return true;
}

bool EnumerationVertexColoring::can_resume() const {
    return next[depth] < upper && next[depth] <= prefix[depth] + 1;
}

bool EnumerationVertexColoring::pop_predecessor() {
    while (depth) {
        colors[order[--depth]] = 0;
        if (pending.empty()) {
            return true;
        }
        if (pending[depth]) {
            pending[depth] = false;
            return true;
        }
    }
    return false;
}

bool EnumerationVertexColoring::backwards() {
    while (pop_predecessor()) {
        if (can_resume()) {
            return true;
        }
    }
    return false;
}

void BrownEnumerationVertexColoring::run() {
    hasRun = false;
    order = greedy_largest_first(graph);
    initialize(order.size());
    enumerate(1);
}

void ChristofidesEnumerationVertexColoring::run() {
    hasRun = false;
    order.clear();
    for (auto u : graph.nodeRange()) {
        order.push_back(u);
    }
    // §3.2. Orient each edge towards the larger rank. All predecessors of
    // an in-neighbor have already been computed when we reach its successor.
    const auto rank = inverse_order(graph, order);
    closure.assign(order.size(), std::vector<bool>(order.size()));
    for (size_t i = 0; i < order.size(); ++i) {
        graph.forNeighborsOf(order[i], [&](NetworKit::node v) {
            const auto j = rank[v];
            if (j < i) {
                closure[j][i] = true;
                for (size_t k = 0; k < j; ++k) {
                    closure[k][i] = closure[k][i] || closure[k][j];
                }
            }
        });
    }
    pending.assign(order.size(), false);
    initialize(order.size());
    enumerate(1);
}

bool ChristofidesEnumerationVertexColoring::backwards() {
    // CP is persistent. Take the union with P(r) once at each resumption point.
    for (size_t i = 0; i < depth; ++i) {
        pending[i] = pending[i] || closure[i][depth];
    }
    return EnumerationVertexColoring::backwards();
}

const std::vector<std::vector<bool>>&
ChristofidesEnumerationVertexColoring::getTransitiveClosure() const {
    assureFinished();
    return closure;
}

// Brélaz §§1–2. The i-th new color at position i requires adjacency to all earlier vertices.
static std::pair<NetworKit::count, NetworKit::count> coloring_bounds(
    const std::vector<NetworKit::node> &order, const std::vector<NetworKit::count> &colors) {
    NetworKit::count clique = 0, upper = 0;
    for (auto u : order) {
        upper = std::max(upper, colors[u]);
    }
    while (clique < order.size() && colors[order[clique]] == clique + 1) {
        ++clique;
    }
    return {clique, upper};
}

void BrelazEnumerationVertexColoring::run() {
    hasRun = false;
    auto initial = dsatur(graph, order);
    auto matula = smallest_last(graph);
    auto other = first_fit(graph, matula);
    auto [size, bound] = coloring_bounds(order, initial);
    const auto [other_size, other_bound] = coloring_bounds(matula, other);
    if (other_size > size || (other_size == size && other_bound < bound)) {
        order = std::move(matula);
        initial = std::move(other);
        size = other_size;
        bound = other_bound;
    }
    if (size == bound) {
        finish(initial);
        return;
    }
    clique = size;
    rank = inverse_order(graph, order);
    representative.assign(order.size() + 1, NetworKit::none);
    pending.assign(order.size(), false);
    initialize(bound);
    enumerate(clique);
}

// §3.3, Peemöller's correction. For each prohibited color add only its
// earliest adjacent predecessor, excluding the fixed initial clique.
void BrelazEnumerationVertexColoring::add_representatives(NetworKit::index i) {
    graph.forNeighborsOf(order[i], [&](NetworKit::node v) {
        if (rank[v] < i) {
            auto& first = representative[colors[v]];
            first = std::min(first, rank[v]);
        }
    });
    graph.forNeighborsOf(order[i], [&](NetworKit::node v) {
        auto& first = representative[colors[v]];
        if (first != NetworKit::none) {
            if (first >= clique) {
                pending[first] = true;
            }
            first = NetworKit::none;
        }
    });
}

bool BrelazEnumerationVertexColoring::backwards() {
    // CP includes R(r) and is expanded by R(i) each time we remove i.
    add_representatives(depth);
    while (pop_predecessor()) {
        add_representatives(depth);
        if (can_resume()) {
            return true;
        }
    }
    return false;
}

void KormanEnumerationVertexColoring::run() {
    hasRun = false;
    order = greedy_largest_first(graph);
    auto rank = inverse_order(graph, order);
    initialize(order.size());
    ColoringBuckets remaining(graph);
    NeighborColors adjacent(graph.upperNodeIdBound());
    // §3.4. Every candidate has the same initial color range. The minimum
    // bucket key n - saturation therefore minimizes the number of feasible colors.
    auto prohibit = [&](NetworKit::node u) {
        graph.forNeighborsOf(u, [&](NetworKit::node v) {
            if (remaining.contains(v) && adjacent.insert(v, colors[u])) {
                remaining.decrease(v);
            }
        });
    };
    do {
        // Rebuild from the surviving prefix. Reverse insertion preserves the
        // current suffix order for the initial equal keys.
        for (auto u : order) {
            if (remaining.contains(u)) {
                remaining.remove(u);
            }
            adjacent.clear(u);
        }
        for (size_t i = order.size(); i > depth; --i) {
            remaining.insert(order[i - 1], order.size());
        }
        for (size_t i = 0; i < depth; ++i) {
            prohibit(order[i]);
        }
        while (depth < order.size()) {
            const auto u = remaining.pop();
            const auto j = rank[u];
            std::swap(order[depth], order[j]);
            rank[order[j]] = j;
            rank[u] = depth;
            if (!assign(1)) {
                break;
            }
            prohibit(u);
        }
    } while (advance(1));
}

} /* namespace Koala */
