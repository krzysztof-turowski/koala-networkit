#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/PlanarIndependentSet.hpp"
#include "independent_set/planar/BakerIndependentSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"

namespace Koala {

/**
 * Exact maximum independent set algorithm for k-outerplanar graphs.
 *
 * The planar embedding, levels, fake triangulation edges, Baker forest, and
 * boundary-state dynamic program are constructed when run() is called.
 */
class BakerKOuterplanarIndependentSet final
    : public PlanarIndependentSet,
      public BakerKOuterplanarScheme<BakerIndependentSet> {
 public:
    /** Prepare the exact independent set solver for the supplied planar graph. */
    explicit BakerKOuterplanarIndependentSet(const NetworKit::Graph &graph)
        : PlanarIndependentSet(graph),
          BakerKOuterplanarScheme<BakerIndependentSet>() {}

    /**
     * Compute a maximum independent set.
     */
    void run() override;
};

}  // namespace Koala
