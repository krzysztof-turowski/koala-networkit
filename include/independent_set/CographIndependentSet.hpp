#pragma once

#include <stack>
#include <vector>

#include "independent_set/IndependentSet.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Maximum independent set in a cograph given its cotree.
 *
 * At a union, combine the children's independent sets. At a join, take a largest
 * independent set from a single child.
 *
 * @see D. G. Corneil, H. Lerchs, and L. Stewart Burlingham,
 *      "Complement reducible graphs", 1981.
 *      https://doi.org/10.1016/0166-218X(81)90013-5
 */
class CographIndependentSet final : public IndependentSet {
 public:
    /**
     * Borrow the graph and its cotree. Both must outlive the algorithm.
     *
     * @param graph  Input cograph.
     * @param cotree Cotree whose selected root represents exactly the input graph.
     */
    CographIndependentSet(const NetworKit::Graph &graph, const Cotree &cotree)
        : IndependentSet(graph), cotree(cotree) {}

    CographIndependentSet(const NetworKit::Graph&&, const Cotree&) = delete;

    /**
     * Prevent borrowing a temporary cotree.
     */
    CographIndependentSet(const NetworKit::Graph&, const Cotree&&) = delete;

    /**
     * Compute a maximum independent set from the cotree.
     */
    void run() override;

 private:
    void recurse_run();

    void add_to_set();

    const Cotree& cotree;

    std::vector<NetworKit::count> independent_set_size;

    std::vector<bool> used;

    std::stack<NetworKit::node> st;
};

} /* namespace Koala */
