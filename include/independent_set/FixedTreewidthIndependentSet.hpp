#pragma once

#include "decomposition/TreeDecomposition.hpp"
#include "independent_set/IndependentSet.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Exact maximum independent set on a supplied tree decomposition.
 *
 * A binary vertex label records membership. Each edge forbids selecting both endpoints.
 *
 * @see H. L. Bodlaender, "Dynamic Programming on Graphs with Bounded Treewidth", ICALP, 1988.
 *      https://doi.org/10.1007/3-540-19488-6_110
 */
class BodlaenderFixedTreewidthIndependentSet final : public IndependentSet {
 public:
    /**
     * Prepare the exact independent set solver.
     *
     * @param graph Undirected graph, which must outlive the algorithm.
     * @param decomposition Valid tree decomposition of graph, which must outlive the algorithm.
     */
    BodlaenderFixedTreewidthIndependentSet(
        const NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : IndependentSet(graph), decomposition(decomposition) {}
    BodlaenderFixedTreewidthIndependentSet(
        const NetworKit::Graph&&, const TreeDecomposition&) = delete;
    BodlaenderFixedTreewidthIndependentSet(
        const NetworKit::Graph&, const TreeDecomposition&&) = delete;

    /** Compute a maximum independent set. */
    void run() override;

 private:
    const TreeDecomposition& decomposition;
};
}  // namespace Koala
