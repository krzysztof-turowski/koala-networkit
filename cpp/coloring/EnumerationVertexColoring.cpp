/*
 * EnumerationVertexColoring.cpp
 *
 * Created on: 06.02.2023
 *   Author: Zofia Glapa (zofia.glapa@student.uj.edu.pl)
 */

#include "coloring/ExactVertexColoring.hpp"

#include <algorithm>
#include <cassert>
#include <iterator>
#include <ranges>
#include <span>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

#include "details/ColoringOrder.hpp"

namespace Koala {

// Kubale–Jackowski §2. The initial strict bound admits the first complete coloring.
void EnumerationVertexColoring::initialize(NetworKit::count upper_bound) {
    depth = 0;
    ub = upper_bound + 1;
    colors.assign(graph.upperNodeIdBound(), UNCOLORED);
    best.resize(graph.upperNodeIdBound());
    prefix_max.assign(order.size() + 1, 0);
    next_color.resize(order.size());
    pc.assign(order.size() + 1, false);
}

void EnumerationVertexColoring::enumerate(NetworKit::count lower_bound) {
    do {
        while (depth < order.size()) {
            if (!assign(1)) {
                break;
            }
        }
    } while (advance(lower_bound));
}

// §3.1.1. FC is implicit. Cache just its second element for BACKWARDS.
// On resumption the first element is already known and the prefix is unchanged.
bool EnumerationVertexColoring::assign(NetworKit::count first) {
    const auto u = order[depth];
    const auto cap = std::min(ub - 1, prefix_max[depth] + 1);
    graph.forNeighborsOf(u, [&](NetworKit::node v) { pc[colors[v]] = true; });
    auto feasible = [&](NetworKit::count c) {
        while (c <= cap && pc[c]) {
            ++c;
        }
        return c;
    };
    const auto c = feasible(first);
    const auto next_feasible = feasible(c + 1);
    graph.forNeighborsOf(u, [&](NetworKit::node v) { pc[colors[v]] = false; });
    if (c > cap) {
        return false;
    }
    next_color[depth] = next_feasible <= cap ? next_feasible : NetworKit::none;
    colors[u] = c;
    prefix_max[depth + 1] = std::max(prefix_max[depth], c);
    ++depth;
    return true;
}

bool EnumerationVertexColoring::advance(NetworKit::count lower_bound) {
    if (depth == order.size()) {
        record_improvement();
    }
    if (ub <= lower_bound || !backwards()) {
        finish(best);
        return false;
    }
    // Consume FC(r)'s next member before Korman rearranges the remaining suffix.
    [[maybe_unused]] const bool assigned = assign(next_color[depth]);
    assert(assigned);
    return true;
}

void EnumerationVertexColoring::record_improvement() {
    for (auto u : order) {
        best[u] = colors[u];
    }
    ub = prefix_max.back();
    // FORWARDS sets r to the first use of ub. CP persists across passes, but
    // BACKWARDS can only visit entries strictly before the current r.
    while (depth && prefix_max[depth] == ub) {
        colors[order[--depth]] = UNCOLORED;
    }
}

bool EnumerationVertexColoring::backwards() {
    while (pop_predecessor()) {
        if (can_resume()) {
            return true;
        }
    }
    return false;
}

bool EnumerationVertexColoring::pop_predecessor() {
    while (depth) {
        colors[order[--depth]] = UNCOLORED;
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

bool EnumerationVertexColoring::can_resume() const {
    return next_color[depth] < ub;
}

void BrownEnumerationVertexColoring::run() {
    hasRun = false;
    order = greedy_largest_first(graph);
    initialize(order.size());
    enumerate(1);
}

static std::vector<NetworKit::index> inverse_order(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &order) {
    std::vector<NetworKit::index> rank(graph.upperNodeIdBound());
    for (NetworKit::index i = 0; i < order.size(); ++i) {
        rank[order[i]] = i;
    }
    return rank;
}

// §3.2. Row i contains the endpoints of increasing paths from i.
// Process in reverse order so each successor row is already complete.
static std::vector<std::vector<bool>> increasing_path_closure(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &order) {
    const auto rank = inverse_order(graph, order);
    std::vector<std::vector<bool>> closure(order.size(), std::vector<bool>(order.size()));
    for (NetworKit::index i = order.size(); i-- > 0;) {
        auto& row = closure[i];
        graph.forNeighborsOf(
            order[i], [&](NetworKit::node v) {
                const auto j = rank[v];
                if (i < j) {
                    row[j] = true;
                    for (NetworKit::index k = j + 1; k < order.size(); ++k) {
                        row[k] = row[k] || closure[j][k];
                    }
                }
            });
    }
    return closure;
}

void ChristofidesEnumerationVertexColoring::run() {
    hasRun = false;
    order.clear();
    std::ranges::copy(graph.nodeRange(), std::back_inserter(order));
    closure = increasing_path_closure(graph, order);
    pending.assign(order.size(), false);
    initialize(order.size());
    enumerate(1);
}

bool ChristofidesEnumerationVertexColoring::backwards() {
    // CP is persistent. Take the union with P(r) once at each resumption point.
    for (NetworKit::index i = 0; i < depth; ++i) {
        pending[i] = pending[i] || closure[i][depth];
    }
    return EnumerationVertexColoring::backwards();
}

const std::vector<std::vector<bool>>&
ChristofidesEnumerationVertexColoring::getTransitiveClosure() const {
    assureFinished();
    return closure;
}

// Brélaz §2, step 1. The first w vertices form a clique and the trial uses r colors.
// A new color at each position of the prefix requires adjacency to every earlier vertex.
static std::pair<NetworKit::count, NetworKit::count> coloring_bounds(
    const std::vector<NetworKit::node> &order, const std::vector<NetworKit::count> &colors) {
    NetworKit::count w = 0, r = 0;
    for (auto u : order) {
        r = std::max(r, colors[u]);
    }
    while (w < order.size() && colors[order[w]] == w + 1) {
        ++w;
    }
    return {w, r};
}

// Brélaz §1, p. 252. Start DSATUR with the larger of the two initial cliques.
// Break ties by fewer trial colors, then favor the ordinary DSATUR order.
static std::vector<NetworKit::count> matula_dsatur(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> &order,
    NetworKit::count &w, NetworKit::count &r) {
    auto initial = dsatur(graph, order);
    const auto matula = smallest_last(graph);
    std::tie(w, r) = coloring_bounds(order, initial);
    const auto [matula_w, matula_r] = coloring_bounds(matula, first_fit(graph, matula));
    if (matula_w > w || (matula_w == w && matula_r < r)) {
        initial = dsatur(graph, order, std::span(matula).first(matula_w));
        // §2, step 1. The continuation can extend the clique or change the color count.
        std::tie(w, r) = coloring_bounds(order, initial);
    }
    return initial;
}

void BrelazEnumerationVertexColoring::run() {
    hasRun = false;
    NetworKit::count r;
    const auto initial = matula_dsatur(graph, order, w, r);
    if (w == r) {
        finish(initial);
        return;
    }
    rank = inverse_order(graph, order);
    rep.assign(order.size() + 1, NetworKit::none);
    pending.assign(order.size(), false);
    initialize(r);
    enumerate(w);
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

// §3.3, Peemöller's correction. For each prohibited color add only its
// earliest adjacent predecessor, excluding the fixed initial clique.
void BrelazEnumerationVertexColoring::add_representatives(NetworKit::index i) {
    graph.forNeighborsOf(
        order[i], [&](NetworKit::node v) {
            if (rank[v] < i) {
                auto& r_c = rep[colors[v]];
                r_c = std::min(r_c, rank[v]);
            }
        });
    graph.forNeighborsOf(
        order[i], [&](NetworKit::node v) {
            const auto r_c = std::exchange(rep[colors[v]], NetworKit::none);
            if (r_c != NetworKit::none && r_c >= w) {
                pending[r_c] = true;
            }
        });
}

void KormanEnumerationVertexColoring::run() {
    hasRun = false;
    order = greedy_largest_first(graph);
    auto rank = inverse_order(graph, order);
    initialize(order.size());
    ColoringBuckets remaining(graph);
    std::vector<std::unordered_set<NetworKit::count>> adjacent(graph.upperNodeIdBound());
    // §3.4. Every candidate has the same initial color range. The minimum
    // bucket key n - saturation therefore minimizes the number of feasible colors.
    auto prohibit = [&](NetworKit::node u) {
        graph.forNeighborsOf(
            u, [&](NetworKit::node v) {
                if (remaining.contains(v) && adjacent[v].insert(colors[u]).second) {
                    remaining.decrease(v);
                }
            });
    };
    do {
        // After rollback every queued vertex is in the new suffix. Reinsert
        // it in reverse order so equal keys preserve the suffix order.
        for (auto u : std::views::reverse(std::span(order).subspan(depth))) {
            if (remaining.contains(u)) {
                remaining.remove(u);
            }
            adjacent[u].clear();
            remaining.insert(u, order.size());
        }
        for (auto u : std::span(order).first(depth)) {
            prohibit(u);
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
