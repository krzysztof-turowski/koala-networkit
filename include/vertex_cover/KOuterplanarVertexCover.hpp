#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "vertex_cover/planar/BakerVertexCover.hpp"
#include "vertex_cover/PlanarVertexCover.hpp"

namespace Koala {

/**
 * Exact minimum vertex cover on a k-outerplanar embedding.
 *
 * Require at least one selected endpoint for every original edge in a slice.
 * The solver reconstructs an optimum from the face-tree root tables.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
class BakerKOuterplanarVertexCover final
    : public PlanarVertexCover,
      public BakerKOuterplanarScheme<BakerVertexCover> {
 public:
    /**
     * Prepare the exact vertex cover solver.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     */
    explicit BakerKOuterplanarVertexCover(const NetworKit::Graph &graph)
        : PlanarVertexCover(graph),
          BakerKOuterplanarScheme<BakerVertexCover>() {}
    explicit BakerKOuterplanarVertexCover(const NetworKit::Graph&&) = delete;

    /** Compute a minimum vertex cover. */
    void run() override;
};

}  // namespace Koala
