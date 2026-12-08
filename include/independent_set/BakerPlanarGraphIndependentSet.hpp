#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/BakerIndependentSet.hpp"
#include "independent_set/IndependentSet.hpp"
#include "techniques/BakerKOuterplanarGraphScheme.hpp"
#include "techniques/BakerPlanarApproximationScheme.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Baker's approximation scheme for maximum independent set on planar graphs.
 *
 * Try the layer shifts, solve the remaining bounded-outerplanarity components exactly,
 * and keep the largest combined independent set.
 *
 * @see B. S. Baker,
 *      "Approximation algorithms for NP-complete problems on planar graphs", 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerPlanarGraphIndependentSet final
    : public IndependentSet,
      public BakerPlanarApproximationScheme<BakerKOuterplanarGraphScheme, BakerIndependentSet> {
 public:
    /**
     * Construct a planar independent-set approximation instance.
     *
     * @param graph   Input simple undirected planar graph, which must outlive the algorithm.
     * @param epsilon Finite, positive approximation tolerance.
     * @throws std::invalid_argument if the tolerance is invalid.
     */
    BakerPlanarGraphIndependentSet(const NetworKit::Graph &graph, double epsilon)
        : IndependentSet(graph),
          BakerPlanarApproximationScheme<BakerKOuterplanarGraphScheme, BakerIndependentSet>(
              graph, epsilon) {}

    BakerPlanarGraphIndependentSet(const NetworKit::Graph&&, double) = delete;

    /**
     * Compute an independent set using the chosen approximation tolerance.
     */
    void run() override;
};

}  // namespace Koala
