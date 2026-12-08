#pragma once

#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"
#include "vertex_cover/planar/BakerVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderVertexCover.hpp"
#include "vertex_cover/VertexCover.hpp"

namespace Koala {

/** The two vertex sets of the bipartite residual subgraph. */
struct Bipartite {
    std::vector<NetworKit::node> X;
    std::vector<NetworKit::node> Y;
};

/**
 * Base class for vertex cover algorithms on undirected planar graphs.
 */
class PlanarVertexCover : public VertexCover {
 public:
    using VertexCover::VertexCover;
};

/**
 * Baker approximation scheme for minimum vertex cover on planar graphs.
 *
 * Cover every edge in each band of at most \f$k+1\f$ levels, where
 * \f$k=\min(n,\lceil 1/\varepsilon\rceil)\f$ and \f$n\f$ is the vertex count.
 * Adjacent bands share one level. The smallest union is within \f$1+1/k\f$ of optimum.
 * Each band is solved exactly on its ordered slices.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerPlanarVertexCover final
    : public PlanarVertexCover,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarScheme, BakerVertexCover> {
 public:
    /**
     * Prepare the planar vertex cover approximation.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     * @param epsilon Positive, finite approximation tolerance.
     */
    BakerPlanarVertexCover(const NetworKit::Graph &graph, double epsilon);
    BakerPlanarVertexCover(const NetworKit::Graph&&, double) = delete;

    /**
     * Solve the shifted bands and store the smallest union of band covers.
     */
    void run() override;
};

/**
 * Baker approximation scheme for minimum vertex cover with a tree-decomposition solver.
 *
 * Solve the overlapping bands and minimize the union of their vertex covers.
 * Bodlaender's edge condition composition solves each band exactly.
 *
 * @see BakerPlanarVertexCover
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 * @see H. L. Bodlaender, "Dynamic Programming on Graphs with Bounded Treewidth", ICALP, 1988.
 *      https://doi.org/10.1007/3-540-19488-6_110
 */
class BodlaenderPlanarVertexCover final
    : public PlanarVertexCover,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderVertexCover> {
 public:
    /**
     * Prepare the planar vertex cover approximation.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     * @param epsilon Positive, finite approximation tolerance.
     */
    BodlaenderPlanarVertexCover(const NetworKit::Graph &graph, double epsilon);
    BodlaenderPlanarVertexCover(const NetworKit::Graph&&, double) = delete;

    /**
     * Solve the shifted bands and store the smallest union of band covers.
     */
    void run() override;
};

/** Compute a vertex cover of a planar graph using the planar separator scheme. */
class PlanarSeparatorVertexCover : public PlanarVertexCover {
 public:
    /** Initialize the separator algorithm for the supplied planar graph. */
    explicit PlanarSeparatorVertexCover(const NetworKit::Graph &graph);
    explicit PlanarSeparatorVertexCover(const NetworKit::Graph&&) = delete;

    /** Compute an approximate vertex cover. */
    void run() override;

 private:
    void prepare(
        const NetworKit::Graph &G, std::vector<bool> &U,
        std::vector<bool> &VC, NetworKit::count n);
    Bipartite bipartite(
        const NetworKit::Graph &G, std::vector<bool> &U,
        std::vector<NetworKit::count> &deg_residual);

    NetworKit::Graph residual;
};
}  // namespace Koala
