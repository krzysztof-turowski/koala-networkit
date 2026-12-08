#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/IndependentSet.hpp"
#include "independent_set/planar/BakerIndependentSet.hpp"
#include "independent_set/planar/BodlaenderIndependentSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Base class for independent set algorithms on undirected planar graphs.
 */
class PlanarIndependentSet : public IndependentSet {
 public:
    using IndependentSet::IndependentSet;
};

/**
 * @ingroup independent_set
 * Baker approximation scheme for maximum independent set on planar graphs.
 *
 * Delete one residue class of peeling levels modulo \f$k+1\f$, where
 * \f$k=\min(n,\lceil 1/\varepsilon\rceil)\f$ and \f$n\f$ is the vertex count.
 * The best shift retains at least \f$k/(k+1)\f$ of the optimum.
 * Each band is solved exactly on its ordered slices.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerPlanarIndependentSet final
    : public PlanarIndependentSet,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarScheme, BakerIndependentSet> {
 public:
    /**
     * Prepare the planar independent set approximation.
     *
     * @param graph Undirected planar graph (copied).
     * @param epsilon Positive, finite approximation tolerance.
     */
    BakerPlanarIndependentSet(
        const NetworKit::Graph &graph, double epsilon)
        : PlanarIndependentSet(graph),
          BakerPlanarApproximationScheme(this->graph, epsilon) {}

    /**
     * Solve the shifted bands and store the largest independent set.
     */
    void run() override;
};

/**
 * @ingroup independent_set
 * Baker approximation scheme for maximum independent set with a tree-decomposition solver.
 *
 * Delete one residue class of levels and maximize the union of the band solutions.
 * Bodlaender's edge condition composition solves each band exactly.
 *
 * @see BakerPlanarIndependentSet
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 * @see H. L. Bodlaender, "Dynamic Programming on Graphs with Bounded Treewidth", ICALP, 1988.
 *      https://doi.org/10.1007/3-540-19488-6_110
 */
class BodlaenderPlanarIndependentSet final
    : public PlanarIndependentSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderIndependentSet> {
 public:
    /**
     * Prepare the planar independent set approximation.
     *
     * @param graph Undirected planar graph (copied).
     * @param epsilon Positive, finite approximation tolerance.
     */
    BodlaenderPlanarIndependentSet(const NetworKit::Graph &graph, double epsilon)
        : PlanarIndependentSet(graph), BakerPlanarApproximationScheme(this->graph, epsilon) {}

    /**
     * Solve the shifted bands and store the largest independent set.
     */
    void run() override;
};

}  // namespace Koala
