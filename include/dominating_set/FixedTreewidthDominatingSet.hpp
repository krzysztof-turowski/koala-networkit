#pragma once

#include "decomposition/TreeDecomposition.hpp"
#include "dominating_set/DominatingSet.hpp"

namespace Koala {

/**
 * @ingroup dominating_set
 * Exact minimum dominating set on a supplied tree decomposition.
 *
 * Each vertex names a dominator in its closed neighborhood. Each edge checks whether an
 * endpoint named by its neighbor selects itself. Bag assignment counts depend on vertex degrees.
 * Table 1 of the paper gives a polynomial ECC bound for dominating set at fixed treewidth.
 *
 * @see H. L. Bodlaender, "Dynamic Programming on Graphs with Bounded Treewidth", ICALP, 1988.
 *      https://doi.org/10.1007/3-540-19488-6_110
 */
class BodlaenderFixedTreewidthDominatingSet final : public DominatingSet {
 public:
    /**
     * Prepare the exact dominating set solver.
     *
     * @param graph Undirected graph, which must outlive the algorithm.
     * @param decomposition Valid tree decomposition of graph, which must outlive the algorithm.
     */
    BodlaenderFixedTreewidthDominatingSet(
        const NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : DominatingSet(graph), decomposition(decomposition) {}
    BodlaenderFixedTreewidthDominatingSet(
        const NetworKit::Graph&&, const TreeDecomposition&) = delete;
    BodlaenderFixedTreewidthDominatingSet(
        const NetworKit::Graph&, const TreeDecomposition&&) = delete;

    /** Compute a minimum dominating set. */
    void run() override;

 private:
    const TreeDecomposition& decomposition;
};
}  // namespace Koala
