/*
 * BretscherCorneilHabibPaulCographRecognition.cpp
 *
 *  Created on: 21.04.2024
 *      Author: fixikmila
 */

#include <array>
#include <cassert>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "recognition/CographRecognition.hpp"
#include "traversal/LexBFS.hpp"

namespace Koala {

// Report P4, lemma 4.5 of the journal version. The first failing pair has a
// distinguishing w in S^A(v). The rightmost new neighbor y selects the case.
static std::array<NetworKit::node, 4> report_path(
    const NetworKit::Graph &G, const Traversal::LexBFSSliceOrder &order, bool complement,
    size_t i, size_t previous, size_t current, std::vector<bool> &marked) {
    auto v = order.vertices[i];
    auto v_j = order.vertices[previous], v_j_plus_1 = order.vertices[current];
    auto first = order.nonneighbor_cells[i].front();
    auto w = NetworKit::none, y = NetworKit::none;
    // In the complement the two set differences inside S^A(v) exchange roles.
    auto left = complement ? v_j_plus_1 : v_j, right = complement ? v_j : v_j_plus_1;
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
    for (auto u : G.neighborRange(v_j_plus_1)) {
        marked[u] = true;
        if (!complement && first <= order.rank[u] && order.rank[u] < current
            && (y == NetworKit::none || order.rank[y] < order.rank[u])) {
            y = u;
        }
    }
    if (complement) {
        // Each skipped vertex costs one original edge of v_j_plus_1.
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
        path = {v, w, y, v_j_plus_1};
    } else if (G.hasEdge(w, y) != complement) {
        path = {v_j, w, y, v_j_plus_1};
    } else {
        path = {y, v, w, v_j};
    }
    if (complement) {
        return {path[2], path[0], path[3], path[1]};
    }
    return path;
}

// Section 3.2, neighborhood subset property. Each cell starts a distinct
// child slice, so scanning the original lists of its representatives costs O(m).
static std::optional<std::array<NetworKit::node, 4>> check_neighborhoods(
    const NetworKit::Graph &G, const Traversal::LexBFSSliceOrder &order, bool complement) {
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
    const NetworKit::Graph &G, const Traversal::LexBFSSliceOrder &sigma_2,
    const Traversal::LexBFSSliceOrder &sigma_1, Cotree &tree) {
    std::vector<std::pair<NetworKit::node, NetworKit::node>> stack;
    if (!sigma_2.vertices.empty()) {
        stack.emplace_back(sigma_2.vertices.front(), NetworKit::none);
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
        const auto &zeros = sigma_2.nonneighbor_cells[sigma_2.rank[v]];
        const auto &ones = sigma_1.nonneighbor_cells[sigma_1.rank[v]];
        auto z = zeros.size(), o = ones.size();
        bool join = o > z || (o == z && z != 0
            && G.hasEdge(sigma_2.vertices[zeros.front()], sigma_1.vertices[ones.front()]));
        while (z + o != 0) {
            auto type = join ? NodeType::COMPLEMENT_NODE : NodeType::UNION_NODE;
            if (parent == NetworKit::none || tree.getNode(parent).type != type) {
                parent = attach(type, parent, NetworKit::none);
            }
            auto representative = join ? sigma_1.vertices[ones[--o]] : sigma_2.vertices[zeros[--z]];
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
    auto tau = Traversal::LexBFS(graph, ties);
    auto sigma_1 = Traversal::LexBFSWithSlices(graph, tau, true);
    auto sigma_2 = Traversal::LexBFSWithSlices(graph, sigma_1.vertices);
    auto obstruction = check_neighborhoods(graph, sigma_1, true);
    if (!obstruction) {
        obstruction = check_neighborhoods(graph, sigma_2, false);
    }
    if (obstruction) {
        path = *obstruction;
        is_cograph = State::NOT_COGRAPH;
    } else {
        build_cotree(graph, sigma_2, sigma_1, cotree);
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
