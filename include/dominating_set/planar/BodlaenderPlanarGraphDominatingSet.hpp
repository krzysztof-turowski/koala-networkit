#pragma once

#include "dominating_set/PlanarDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderDominatingSet.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {
/** Baker shifting with Bodlaender ECC solving each band on its tree decomposition. */
class BodlaenderPlanarGraphDominatingSet final
    : public PlanarDominatingSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderDominatingSet> {
 public:
    /** Prepare the planar dominating set approximation for positive finite epsilon. */
    BodlaenderPlanarGraphDominatingSet(NetworKit::Graph &graph, double epsilon)
        : PlanarDominatingSet(graph), BakerPlanarApproximationScheme(this->graph, epsilon) {}
    /** Compute an approximate dominating set. */
    void run() override;
};
}  // namespace Koala
