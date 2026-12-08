#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "vertex_cover/PlanarVertexCover.hpp"
#include "vertex_cover/planar/BakerVertexCover.hpp"

namespace Koala {

/**
 * Exact minimum vertex cover algorithm for k-outerplanar graphs.
 */
class BakerKOuterplanarVertexCover final
    : public PlanarVertexCover,
      public BakerKOuterplanarScheme<BakerVertexCover> {
 public:
    /** Prepare the exact vertex cover solver for the supplied planar graph. */
    explicit BakerKOuterplanarVertexCover(
        const NetworKit::Graph &graph)
        : PlanarVertexCover(graph),
          BakerKOuterplanarScheme<BakerVertexCover>() {}

    /** Compute a minimum vertex cover. */
    void run() override;
};

}  // namespace Koala
