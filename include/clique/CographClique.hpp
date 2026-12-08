#pragma once

#include <stack>
#include <vector>

#include "clique/Clique.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/**
 * @ingroup clique
 * Maximum clique in a cograph given its cotree.
 *
 * At a join, combine maximum cliques from all children. At a union, take one from
 * a child with largest clique number.
 *
 * @see D. G. Corneil, H. Lerchs, and L. Stewart Burlingham,
 *      "Complement reducible graphs", 1981.
 *      https://doi.org/10.1016/0166-218X(81)90013-5
 */
class CographMaxClique final : public MaxClique {
 public:
    /**
     * Borrow the graph and its cotree. Both must outlive the algorithm.
     *
     * @param graph  Input cograph.
     * @param cotree Cotree whose selected root represents exactly the input graph.
     */
    CographMaxClique(const NetworKit::Graph &graph, const Cotree &cotree)
        : MaxClique(graph), cotree(cotree) {}

    CographMaxClique(const NetworKit::Graph&&, const Cotree&) = delete;

    /**
     * Prevent borrowing a temporary cotree.
     */
    CographMaxClique(const NetworKit::Graph&, const Cotree&&) = delete;

    /**
     * Compute a maximum clique from the cotree.
     */
    void run() override;

 private:
    void recurse_run();

    void add_to_set();

    const Cotree& cotree;

    std::vector<NetworKit::count> subgraph_clique_size;

    std::vector<bool> used;

    std::stack<NetworKit::node> st;
};

} /* namespace Koala */
