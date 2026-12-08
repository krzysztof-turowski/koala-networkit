#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "dominating_set/DominatingSet.hpp"
#include "dominating_set/planar/BakerDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderDominatingSet.hpp"
#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

/**
 * @ingroup dominating_set
 * Base class for dominating set algorithms on undirected planar graphs.
 */
class PlanarDominatingSet : public DominatingSet {
 public:
    using DominatingSet::DominatingSet;
};

/**
 * @ingroup dominating_set
 * Baker approximation scheme for minimum dominating set on planar graphs.
 *
 * A core contains up to \f$p=\min(n,\lceil 2/\varepsilon\rceil)\f$ levels for
 * \f$n\f$ vertices. One extra level on either side keeps every potential dominator of a
 * core vertex in its band. The slice solver requires domination only on the core.
 *
 * @note This modifies Appendix A1(2), where a boundary vertex may need an outside dominator.
 * For even \f$p\f$, the even shifts partition the overlap residues into pairs. For odd
 * \f$p\f$, all shifts are used and each residue contributes at most two extra copies.
 * Averaging gives a factor of \f$1+2/p\f$, at most \f$1+\varepsilon\f$ when uncapped.
 * A core covering all levels gives an exact solve, including at the vertex-count cap.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerPlanarDominatingSet final
    : public PlanarDominatingSet,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarScheme, BakerDominatingSet> {
 public:
    /**
     * Prepare the planar dominating set approximation.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     * @param epsilon Positive, finite approximation tolerance.
     */
    BakerPlanarDominatingSet(const NetworKit::Graph &graph, double epsilon);
    BakerPlanarDominatingSet(const NetworKit::Graph&&, double) = delete;

    /**
     * Solve the shifted bands and store the smallest union of band solutions.
     */
    void run() override;
};

/**
 * @ingroup dominating_set
 * Baker approximation scheme for minimum dominating set with a tree-decomposition solver.
 *
 * Use the two-sided halos, core domination obligations, and shifts of BakerPlanarDominatingSet.
 * Bodlaender's edge condition composition solves each band exactly.
 *
 * @see BakerPlanarDominatingSet
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 * @see H. L. Bodlaender, "Dynamic Programming on Graphs with Bounded Treewidth", ICALP, 1988.
 *      https://doi.org/10.1007/3-540-19488-6_110
 */
class BodlaenderPlanarDominatingSet final
    : public PlanarDominatingSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderDominatingSet> {
 public:
    /**
     * Prepare the planar dominating set approximation.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     * @param epsilon Positive, finite approximation tolerance.
     */
    BodlaenderPlanarDominatingSet(const NetworKit::Graph &graph, double epsilon);
    BodlaenderPlanarDominatingSet(const NetworKit::Graph&&, double) = delete;

    /**
     * Solve the shifted bands and store the smallest union of band solutions.
     */
    void run() override;
};

}  // namespace Koala
