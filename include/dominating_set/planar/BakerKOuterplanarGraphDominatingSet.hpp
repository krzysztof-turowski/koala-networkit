#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "dominating_set/PlanarDominatingSet.hpp"
#include "dominating_set/planar/BakerDominatingSet.hpp"
#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"

namespace Koala {

/**
 * Exact minimum dominating set algorithm for k-outerplanar graphs.
 */
class BakerKOuterplanarGraphDominatingSet final
    : public PlanarDominatingSet,
      public BakerKOuterplanarGraphScheme<BakerDominatingSet> {
 public:
    /** Prepare the exact dominating set solver for the supplied planar graph. */
    explicit BakerKOuterplanarGraphDominatingSet(
        NetworKit::Graph &graph)
        : PlanarDominatingSet(graph),
          BakerKOuterplanarGraphScheme<BakerDominatingSet>() {}

    /** Compute a minimum dominating set. */
    void run() override;
};

}  // namespace Koala
