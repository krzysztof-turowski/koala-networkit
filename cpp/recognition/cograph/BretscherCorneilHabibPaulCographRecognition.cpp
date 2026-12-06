/*
 * BretscherCorneilHabibPaulCographRecognition.cpp
 *
 *  Created on: 21.04.2024
 *      Author: fixikmila
 */

#include <array>
#include <cassert>
#include <iterator>
#include <list>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "recognition/CographRecognition.hpp"

namespace Koala {

struct CographSliceOrder {
    std::vector<NetworKit::node> vertices;
    std::vector<size_t> rank;
    std::vector<std::vector<size_t>> nonneighbor_cells;
};

struct LexCell {
    std::list<NetworKit::node> vertices;
    std::list<NetworKit::node> moved;
};

static CographSliceOrder lex_sweep(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties, bool complement) {
    // Transposition orders every adjacency list by the tie breaker. Splicing
    // in this order preserves it in both halves of every partition refinement.
    std::vector<std::vector<NetworKit::node>> adj(G.upperNodeIdBound());
    for (auto v : ties) {
        for (auto u : G.neighborRange(v)) {
            adj[u].push_back(v);
        }
    }
    std::list<LexCell> cells(1);
    std::vector<std::list<LexCell>::iterator> owner(adj.size(), cells.begin());
    std::vector<std::list<NetworKit::node>::iterator> position(adj.size());
    for (auto v : ties) {
        position[v] = cells.front().vertices.insert(cells.front().vertices.end(), v);
    }
    CographSliceOrder slices;
    slices.rank.resize(adj.size());
    slices.nonneighbor_cells.resize(ties.size());
    std::vector<std::vector<std::pair<size_t, size_t>>> freeze(ties.size());
    std::vector<std::list<LexCell>::iterator> touched;
    for (size_t i = 0; i < ties.size(); ++i) {
        // The v-cells are the partition immediately after S^A(v) is numbered.
        // Later pivots can split these cells. Save their first ranks now.
        for (auto [pivot, end] : freeze[i]) {
            auto cell = cells.begin();
            for (size_t j = i; j < end; j += cell->vertices.size(), ++cell) {
                slices.nonneighbor_cells[pivot].push_back(j);
            }
        }
        auto first = cells.begin();
        auto v = first->vertices.front();
        auto end = i + first->vertices.size();
        slices.vertices.push_back(v);
        slices.rank[v] = i;
        owner[v] = cells.end();
        first->vertices.pop_front();
        touched.clear();
        for (auto u : adj[v]) {
            auto cell = owner[u];
            if (cell == cells.end()) {
                continue;
            }
            if (cell->moved.empty()) {
                touched.push_back(cell);
            }
            cell->moved.splice(cell->moved.end(), cell->vertices, position[u]);
        }
        auto neighbors = first->moved.size();
        auto adjacent_end = complement ? end - neighbors : i + 1 + neighbors;
        if (adjacent_end < end) {
            freeze[adjacent_end].emplace_back(i, end);
        }
        bool exhausted = first->vertices.empty() && first->moved.empty();
        for (auto cell : touched) {
            if (cell->vertices.empty()) {
                cell->vertices.swap(cell->moved);
            } else {
                auto split = cells.emplace(complement ? std::next(cell) : cell);
                split->vertices.swap(cell->moved);
                for (auto u : split->vertices) {
                    owner[u] = split;
                }
            }
        }
        if (exhausted) {
            cells.erase(first);
        }
    }
    return slices;
}

// Report P4, lemma 4.5 of the journal version. The first failing pair has a
// distinguishing w in S^A(v). The rightmost new neighbor y selects the case.
static std::array<NetworKit::node, 4> report_path(
    const NetworKit::Graph &G, const CographSliceOrder &order, bool complement,
    size_t i, size_t previous, size_t current, std::vector<bool> &marked) {
    auto v = order.vertices[i], a = order.vertices[previous], b = order.vertices[current];
    auto first = order.nonneighbor_cells[i].front();
    auto w = NetworKit::none, y = NetworKit::none;
    // In the complement the two set differences inside S^A(v) exchange roles.
    auto left = complement ? b : a, right = complement ? a : b;
    for (auto u : G.neighborRange(right)) {
        marked[u] = true;
    }
    for (auto u : G.neighborRange(left)) {
        if (i < order.rank[u] && order.rank[u] < first && !marked[u]) {
            w = u;
        }
        marked[u] = false;
    }
    for (auto u : G.neighborRange(right)) {
        if (i < order.rank[u] && order.rank[u] < first && marked[u]
            && (y == NetworKit::none || order.rank[y] < order.rank[u])) {
            y = u;
        }
        marked[u] = false;
    }
    for (auto u : G.neighborRange(b)) {
        marked[u] = true;
        if (!complement && first <= order.rank[u] && order.rank[u] < current
            && (y == NetworKit::none || order.rank[y] < order.rank[u])) {
            y = u;
        }
    }
    if (complement) {
        // Each skipped vertex costs one original edge of b.
        for (size_t j = current; j-- > first;) {
            if (!marked[order.vertices[j]]) {
                y = order.vertices[j];
                break;
            }
        }
    }
    assert(w != NetworKit::none && y != NetworKit::none);
    std::array<NetworKit::node, 4> path;
    if (order.rank[y] >= first) {
        path = {v, w, y, b};
    } else if (G.hasEdge(w, y) != complement) {
        path = {a, w, y, b};
    } else {
        path = {y, v, w, a};
    }
    if (complement) {
        return {path[2], path[0], path[3], path[1]};
    }
    return path;
}

// Section 3.2, neighborhood subset property. Each cell starts a distinct
// child slice, so scanning the original lists of its representatives costs O(m).
static std::optional<std::array<NetworKit::node, 4>> check_neighborhoods(
    const NetworKit::Graph &G, const CographSliceOrder &order, bool complement) {
    std::vector<size_t> last_seen(order.rank.size(), order.vertices.size());
    std::vector<bool> marked(order.rank.size());
    for (size_t i = 0; i < order.vertices.size(); ++i) {
        const auto &cells = order.nonneighbor_cells[i];
        if (cells.size() < 2) {
            continue;
        }
        auto first = cells.front(), previous = first;
        size_t previous_size = 0;
        for (auto j : cells) {
            size_t local = 0, shared = 0, cross = 0;
            for (auto u : G.neighborRange(order.vertices[j])) {
                if (i < order.rank[u] && order.rank[u] < first) {
                    ++local;
                    shared += last_seen[u] == previous;
                    last_seen[u] = j;
                } else if (first <= order.rank[u] && order.rank[u] < j) {
                    ++cross;
                }
            }
            if (j != first) {
                bool nested = complement ? shared == previous_size && local > previous_size
                                         : shared == local && local < previous_size;
                if (!nested || cross != (complement ? j - first : 0)) {
                    return report_path(G, order, complement, i, previous, j, marked);
                }
            }
            previous_size = local;
            previous = j;
        }
    }
    return std::nullopt;
}

// Algorithm Cotree, corollary 4.9. Interleave the 0 and 1 ancestor sequences
// of each pivot. The first representatives determine its parent's label when
// the lengths tie. Build from the root down, flattening like operations.
static void build_cotree(
    const NetworKit::Graph &G, const CographSliceOrder &plus,
    const CographSliceOrder &minus, Cotree &tree) {
    std::vector<std::pair<NetworKit::node, NetworKit::node>> stack;
    if (!plus.vertices.empty()) {
        stack.emplace_back(plus.vertices.front(), NetworKit::none);
    }
    auto attach = [&](NodeType type, NetworKit::node parent, NetworKit::node number) {
        auto child = tree.add(type, number);
        if (parent == NetworKit::none) {
            tree.setRoot(child);
        } else {
            tree.addChild(parent, child);
        }
        return child;
    };
    while (!stack.empty()) {
        auto [v, parent] = stack.back();
        stack.pop_back();
        const auto &zeros = plus.nonneighbor_cells[plus.rank[v]];
        const auto &ones = minus.nonneighbor_cells[minus.rank[v]];
        auto z = zeros.size(), o = ones.size();
        bool join = o > z || (o == z && z != 0
            && G.hasEdge(plus.vertices[zeros.front()], minus.vertices[ones.front()]));
        while (z + o != 0) {
            auto type = join ? NodeType::COMPLEMENT_NODE : NodeType::UNION_NODE;
            if (parent == NetworKit::none || tree.getNode(parent).type != type) {
                parent = attach(type, parent, NetworKit::none);
            }
            auto representative = join ? minus.vertices[ones[--o]] : plus.vertices[zeros[--z]];
            stack.emplace_back(representative, parent);
            join = !join;
        }
        attach(NodeType::LEAF, parent, v);
    }
    tree.prepared = true;
}

void BretscherCorneilHabibPaulCographRecognition::run() {
    hasRun = false;
    cotree.clear();
    std::vector<NetworKit::node> ties;
    for (auto v : graph.nodeRange()) {
        ties.push_back(v);
    }
    auto initial = lex_sweep(graph, ties, false).vertices;
    auto minus = lex_sweep(graph, initial, true);
    auto plus = lex_sweep(graph, minus.vertices, false);
    auto obstruction = check_neighborhoods(graph, minus, true);
    if (!obstruction) {
        obstruction = check_neighborhoods(graph, plus, false);
    }
    if (obstruction) {
        path = *obstruction;
        is_cograph = State::NOT_COGRAPH;
    } else {
        build_cotree(graph, plus, minus, cotree);
        is_cograph = State::COGRAPH;
    }
    hasRun = true;
}

const std::array<NetworKit::node, 4> &BretscherCorneilHabibPaulCographRecognition::getInducedP4()
    const {
    if (isCograph()) {
        throw std::logic_error("An induced P4 is available after rejection");
    }
    return path;
}

} /* namespace Koala */
