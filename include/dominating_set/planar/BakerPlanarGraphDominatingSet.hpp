#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "dominating_set/PlanarDominatingSet.hpp"
#include "dominating_set/planar/BakerDominatingSet.hpp"
#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"

namespace Koala {

/**
 * Baker PTAS for minimum dominating set on planar graphs.
 *
 * This modifies Appendix A1(2). With p = ceil(2 / epsilon), a strip has up
 * to p core levels and a halo of one level on either side. An optimum D
 * restricted to the strip dominates its core, since every neighbor is present.
 * Over all p shifts each vertex occurs in a core once per shift and in at
 * most two additional halos in total. For even p, the pairs of overlap
 * residues {s-1, s} for even shifts partition the period. Each vertex then
 * contributes at most one extra copy over p/2 shifts. Both averages give
 * the bound (1 + 2/p)|D|. At the vertex-count cap one full core is exact.
 */
class BakerPlanarGraphDominatingSet final
    : public PlanarDominatingSet,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarGraphScheme, BakerDominatingSet> {
 public:
    /** Prepare the planar dominating set approximation for positive finite epsilon. */
    BakerPlanarGraphDominatingSet(
        NetworKit::Graph &graph, double epsilon)
        : PlanarDominatingSet(graph),
          BakerPlanarApproximationScheme<
              BakerKOuterplanarGraphScheme, BakerDominatingSet>(
                  graph, epsilon) {}

    /**
     * Compute a Baker planar approximation.
     */
    void run() override;
};

}  // namespace Koala
