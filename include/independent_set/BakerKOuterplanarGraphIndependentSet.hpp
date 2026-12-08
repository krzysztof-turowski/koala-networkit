#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/BakerIndependentSet.hpp"
#include "independent_set/IndependentSet.hpp"
#include "techniques/BakerKOuterplanarGraphScheme.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Baker's exact maximum independent set algorithm for k-outerplanar graphs.
 *
 * The shared scheme constructs the embedding, peeling levels, triangulation edges, and
 * Baker forest during run(). Its boundary tables record compatible independent sets.
 *
 * @see B. S. Baker,
 *      "Approximation algorithms for NP-complete problems on planar graphs", 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerKOuterplanarGraphIndependentSet final
    : public IndependentSet,
      public BakerKOuterplanarGraphScheme<BakerIndependentSet> {
 public:
    /**
     * Construct an exact independent-set instance.
     *
     * @param graph Input simple undirected planar graph, which must outlive the algorithm.
     */
    explicit BakerKOuterplanarGraphIndependentSet(const NetworKit::Graph &graph)
        : IndependentSet(graph), BakerKOuterplanarGraphScheme<BakerIndependentSet>() {}

    BakerKOuterplanarGraphIndependentSet(const NetworKit::Graph&&) = delete;

    /**
     * Compute a maximum independent set.
     */
    void run() override;
};

}  // namespace Koala
