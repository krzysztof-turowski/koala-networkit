#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "dominating_set/PlanarDominatingSet.hpp"
#include "dominating_set/planar/BakerDominatingSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"

namespace Koala {

/**
 * Exact minimum dominating set algorithm for k-outerplanar graphs.
 */
class BakerKOuterplanarDominatingSet final
    : public PlanarDominatingSet,
      public BakerKOuterplanarScheme<BakerDominatingSet> {
 public:
    /** Prepare the exact dominating set solver for the supplied planar graph. */
    explicit BakerKOuterplanarDominatingSet(
        NetworKit::Graph &graph)
        : PlanarDominatingSet(graph),
          BakerKOuterplanarScheme<BakerDominatingSet>() {}

    /** Compute a minimum dominating set. */
    void run() override;
};

}  // namespace Koala
