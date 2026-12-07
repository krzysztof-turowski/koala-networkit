/*
 * BretscherCorneilHabibPaulCographRecognition.cpp
 *
 *  Created on: 21.04.2024
 *      Author: fixikmila
 */

#include <utility>
#include <vector>

#include "recognition/CographRecognition.hpp"
#include "traversal/LexBFS.hpp"

namespace Koala {
namespace {

// Section 3.2, neighborhood subset property. Each cell starts a distinct
// child slice, so scanning the original lists of its representatives costs O(m).
bool check_neighborhoods(
    const NetworKit::Graph &G, const Traversal::LexBFSSliceOrder &order, bool complement) {
    std::vector<NetworKit::index> last_seen(order.rank.size(), order.vertices.size());
    for (NetworKit::index i = 0; i < order.vertices.size(); ++i) {
        const auto &cells = order.nonneighbor_cells[i];
        if (cells.size() < 2) {
            continue;
        }
        auto first = cells.front(), previous = first;
        NetworKit::count previous_size = 0;
        for (auto j : cells) {
            NetworKit::count local = 0, shared = 0, cross = 0;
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
                    return false;
                }
            }
            previous_size = local;
            previous = j;
        }
    }
    return true;
}

// Algorithm Cotree, corollary 4.9. Interleave the 0 and 1 ancestor sequences
// of each pivot. The first representatives determine its parent's label when
// the lengths tie. Build from the root down, flattening like operations.
void build_cotree(
    const NetworKit::Graph &G, const Traversal::LexBFSSliceOrder &sigma_2,
    const Traversal::LexBFSSliceOrder &sigma_1, Cotree &tree) {
    std::vector<std::pair<NetworKit::node, NetworKit::node>> stack;
    if (!sigma_2.vertices.empty()) {
        stack.emplace_back(sigma_2.vertices.front(), NetworKit::none);
    }
    while (!stack.empty()) {
        auto [v, parent] = stack.back();
        stack.pop_back();
        const auto &zeros = sigma_2.nonneighbor_cells[sigma_2.rank[v]];
        const auto &ones = sigma_1.nonneighbor_cells[sigma_1.rank[v]];
        NetworKit::count z = zeros.size(), o = ones.size();
        bool join = o > z || (o == z && z != 0
            && G.hasEdge(
                sigma_2.vertices[zeros.front()], sigma_1.vertices[ones.front()]));
        while (z + o != 0) {
            auto type = join ? NodeType::JOIN_NODE : NodeType::UNION_NODE;
            parent = tree.ensureOperation(parent, type);
            auto representative = join ? sigma_1.vertices[ones[--o]]
                                       : sigma_2.vertices[zeros[--z]];
            stack.emplace_back(representative, parent);
            join = !join;
        }
        tree.addLeaf(parent, v);
    }
}

}  // namespace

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
    if (check_neighborhoods(graph, sigma_1, true) && check_neighborhoods(graph, sigma_2, false)) {
        build_cotree(graph, sigma_2, sigma_1, cotree);
        is_cograph = State::COGRAPH;
    } else {
        is_cograph = State::NOT_COGRAPH;
    }
    hasRun = true;
}

} /* namespace Koala */
