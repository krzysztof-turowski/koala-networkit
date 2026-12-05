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
    explicit BakerKOuterplanarGraphDominatingSet(
            NetworKit::Graph &graph)
        : PlanarDominatingSet(graph),
          BakerKOuterplanarGraphScheme<BakerDominatingSet>() { }

    void run() override;
};

}  // namespace Koala
