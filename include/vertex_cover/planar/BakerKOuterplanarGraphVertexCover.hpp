#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"
#include "vertex_cover/PlanarVertexCover.hpp"
#include "vertex_cover/planar/BakerVertexCover.hpp"

namespace Koala {

/**
 * Exact minimum vertex cover algorithm for k-outerplanar graphs.
 */
class BakerKOuterplanarGraphVertexCover final
    : public PlanarVertexCover,
      public BakerKOuterplanarGraphScheme<BakerVertexCover> {
 public:
    /** Prepare the exact vertex cover solver for the supplied planar graph. */
    explicit BakerKOuterplanarGraphVertexCover(
        const NetworKit::Graph &graph)
        : PlanarVertexCover(graph),
          BakerKOuterplanarGraphScheme<BakerVertexCover>() {}

    /** Compute a minimum vertex cover. */
    void run() override;
};

}  // namespace Koala
