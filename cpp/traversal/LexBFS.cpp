#include "traversal/LexBFS.hpp"

#include <iterator>
#include <list>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Koala {
namespace Traversal {

struct LexCell {
    std::list<NetworKit::node> vertices;
    std::list<NetworKit::node> moved;
};

static LexBFSSliceOrder lex_sweep(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties,
    bool complement, bool record_slices) {
    if (ties.size() != G.numberOfNodes()) {
        throw std::invalid_argument("LexBFS ties must list each live vertex exactly once");
    }
    std::vector<std::vector<NetworKit::node>> adj(G.upperNodeIdBound());
    std::list<LexCell> cells(1);
    std::vector<std::list<LexCell>::iterator> owner(adj.size(), cells.end());
    std::vector<std::list<NetworKit::node>::iterator> position(adj.size());
    for (auto v : ties) {
        if (!G.hasNode(v) || owner[v] != cells.end()) {
            throw std::invalid_argument("LexBFS ties must list each live vertex exactly once");
        }
        owner[v] = cells.begin();
        position[v] = cells.front().vertices.insert(cells.front().vertices.end(), v);
        // Transposition orders each adjacency list by the tie breaker. Splicing
        // in this order preserves it in both halves of every partition refinement.
        for (auto u : G.neighborRange(v)) {
            if (u == v || (!adj[u].empty() && adj[u].back() == v)) {
                throw std::invalid_argument("LexBFS requires a simple graph");
            }
            adj[u].push_back(v);
        }
        if (G.isDirected()) {
            for (auto u : G.inNeighborRange(v)) {
                if (adj[u].empty() || adj[u].back() != v) {
                    throw std::invalid_argument("LexBFS requires reciprocal adjacency");
                }
            }
        }
    }
    LexBFSSliceOrder slices;
    slices.vertices.reserve(ties.size());
    std::vector<std::vector<std::pair<size_t, size_t>>> freeze;
    if (record_slices) {
        slices.rank.resize(adj.size());
        slices.nonneighbor_cells.resize(ties.size());
        freeze.resize(ties.size());
    }
    std::vector<std::list<LexCell>::iterator> touched;
    for (size_t i = 0; i < ties.size(); ++i) {
        if (record_slices) {
            // The v-cells are the partition immediately after S^A(v) is numbered.
            // Later pivots can split these cells. Save their first ranks now.
            // Each saved rank starts a distinct child slice, so there are O(n) in total.
            for (auto [pivot, end] : freeze[i]) {
                auto cell = cells.begin();
                for (size_t j = i; j < end; j += cell->vertices.size(), ++cell) {
                    slices.nonneighbor_cells[pivot].push_back(j);
                }
            }
        }
        auto first = cells.begin();
        auto v = first->vertices.front();
        auto end = i + first->vertices.size();
        slices.vertices.push_back(v);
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
        if (record_slices) {
            slices.rank[v] = i;
            auto neighbors = first->moved.size();
            auto adjacent_end = complement ? end - neighbors : i + 1 + neighbors;
            if (adjacent_end < end) {
                freeze[adjacent_end].emplace_back(i, end);
            }
        }
        bool exhausted = first->vertices.empty() && first->moved.empty();
        for (auto cell : touched) {
            if (cell->vertices.empty()) {
                cell->vertices.swap(cell->moved);
            } else {
                // Put original neighbors last for a complement sweep (WG 2003, §2.2).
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

std::vector<NetworKit::node> LexBFS(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties, bool complement) {
    return lex_sweep(G, ties, complement, false).vertices;
}

LexBFSSliceOrder LexBFSWithSlices(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties, bool complement) {
    return lex_sweep(G, ties, complement, true);
}

}  // namespace Traversal
}  // namespace Koala
