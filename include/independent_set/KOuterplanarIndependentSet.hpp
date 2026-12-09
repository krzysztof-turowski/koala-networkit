#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/planar/BakerIndependentSet.hpp"
#include "independent_set/PlanarIndependentSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Exact maximum independent set on a k-outerplanar embedding.
 *
 * Reject a slice assignment when both endpoints of an original edge are selected.
 * The solver reconstructs an optimum from the face-tree root tables.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerKOuterplanarIndependentSet final
    : public PlanarIndependentSet,
      public BakerKOuterplanarScheme<BakerIndependentSet> {
 public:
    /**
     * Prepare the exact independent set solver.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     */
    explicit BakerKOuterplanarIndependentSet(const NetworKit::Graph &graph)
        : PlanarIndependentSet(graph),
          BakerKOuterplanarScheme<BakerIndependentSet>() {}
    explicit BakerKOuterplanarIndependentSet(const NetworKit::Graph&&) = delete;

    /**
     * Compute a maximum independent set.
     */
    void run() override;
};

}  // namespace Koala
