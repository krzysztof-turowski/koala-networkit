#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "dominating_set/DominatingSet.hpp"
#include "dominating_set/planar/BakerDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderDominatingSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

/** Base class for dominating set algorithms that require a planar graph. */
class PlanarDominatingSet : public DominatingSet {
 public:
    /** Construct the algorithm for the supplied undirected planar graph. */
    using DominatingSet::DominatingSet;
};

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
class BakerPlanarDominatingSet final
    : public PlanarDominatingSet,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarScheme, BakerDominatingSet> {
 public:
    /** Prepare the planar dominating set approximation for positive finite epsilon. */
    BakerPlanarDominatingSet(
        NetworKit::Graph &graph, double epsilon)
        : PlanarDominatingSet(graph),
          BakerPlanarApproximationScheme(this->graph, epsilon) {}

    /**
     * Compute a Baker planar approximation.
     */
    void run() override;
};

/** Baker shifting with Bodlaender ECC solving each band on its tree decomposition. */
class BodlaenderPlanarDominatingSet final
    : public PlanarDominatingSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderDominatingSet> {
 public:
    /** Prepare the planar dominating set approximation for positive finite epsilon. */
    BodlaenderPlanarDominatingSet(NetworKit::Graph &graph, double epsilon)
        : PlanarDominatingSet(graph), BakerPlanarApproximationScheme(this->graph, epsilon) {}
    /** Compute an approximate dominating set. */
    void run() override;
};

}  // namespace Koala
