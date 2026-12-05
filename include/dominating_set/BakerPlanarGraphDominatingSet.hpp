#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "dominating_set/BakerDominatingSet.hpp"
#include "dominating_set/DominatingSet.hpp"
#include "techniques/BakerKOuterplanarGraphScheme.hpp"
#include "techniques/BakerPlanarApproximationScheme.hpp"

namespace Koala {

/**
 * Baker PTAS for minimum dominating set on planar graphs.
 *
 * For q = ceil(2 / epsilon), a strip has up to q core levels and one
 * additional level on either side. Its solution must dominate the core.
 * Every core vertex has its whole neighborhood in the strip. Over all q
 * shifts, the total size of the restrictions of an optimum D to the strips
 * is at most (q + 2)|D|. The best feasible union has size at most
 * (1 + epsilon)|D|. When q exceeds the vertex count, one shift is exact.
 */
class BakerPlanarGraphDominatingSet final
    : public DominatingSet,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarGraphScheme, BakerDominatingSet> {
 public:
    BakerPlanarGraphDominatingSet(
            NetworKit::Graph &graph, double epsilon)
        : DominatingSet(graph),
          BakerPlanarApproximationScheme<
              BakerKOuterplanarGraphScheme, BakerDominatingSet>(
                  graph, epsilon) { }

    /**
     * Compute a Baker planar approximation.
     */
    void run() override;
};

}  // namespace Koala
