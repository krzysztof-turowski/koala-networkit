#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/IndependentSet.hpp"
#include "independent_set/planar/BakerIndependentSet.hpp"
#include "independent_set/planar/BodlaenderIndependentSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

/** Base class for independent set algorithms that require a planar graph. */
class PlanarIndependentSet : public IndependentSet {
 public:
    /** Construct the algorithm for the supplied undirected planar graph. */
    using IndependentSet::IndependentSet;
};

/**
 * Baker PTAS for maximum independent set on planar graphs.
 */
class BakerPlanarIndependentSet final
    : public PlanarIndependentSet,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarScheme, BakerIndependentSet> {
 public:
    /** Prepare the planar independent set approximation for positive finite epsilon. */
    BakerPlanarIndependentSet(
        const NetworKit::Graph &graph, double epsilon)
        : PlanarIndependentSet(graph),
          BakerPlanarApproximationScheme(this->graph, epsilon) {}

    /**
     * Compute a Baker planar approximation.
     */
    void run() override;
};

/** Baker shifting with Bodlaender ECC solving each band on its tree decomposition. */
class BodlaenderPlanarIndependentSet final
    : public PlanarIndependentSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderIndependentSet> {
 public:
    /** Prepare the planar independent set approximation for positive finite epsilon. */
    BodlaenderPlanarIndependentSet(const NetworKit::Graph &graph, double epsilon)
        : PlanarIndependentSet(graph), BakerPlanarApproximationScheme(this->graph, epsilon) {}
    /** Compute an approximate independent set. */
    void run() override;
};

}  // namespace Koala
