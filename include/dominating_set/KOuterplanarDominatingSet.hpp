#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "dominating_set/planar/BakerDominatingSet.hpp"
#include "dominating_set/PlanarDominatingSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"

namespace Koala {

/**
 * @ingroup dominating_set
 * Exact minimum dominating set on a k-outerplanar embedding.
 *
 * Track selection and domination certificates for vertices on both slice boundaries.
 * The solver reconstructs an optimum from the face-tree root tables.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerKOuterplanarDominatingSet final
    : public PlanarDominatingSet,
      public BakerKOuterplanarScheme<BakerDominatingSet> {
 public:
    /**
     * Prepare the exact dominating set solver.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     */
    explicit BakerKOuterplanarDominatingSet(const NetworKit::Graph &graph)
        : PlanarDominatingSet(graph),
          BakerKOuterplanarScheme<BakerDominatingSet>() {}
    explicit BakerKOuterplanarDominatingSet(const NetworKit::Graph&&) = delete;

    /** Compute a minimum dominating set. */
    void run() override;
};

}  // namespace Koala
