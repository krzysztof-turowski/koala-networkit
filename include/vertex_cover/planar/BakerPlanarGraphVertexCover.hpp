#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "vertex_cover/PlanarVertexCover.hpp"
#include "vertex_cover/planar/BakerVertexCover.hpp"

namespace Koala {

/**
 * Baker PTAS for minimum vertex cover on planar graphs.
 */
class BakerPlanarGraphVertexCover final
    : public PlanarVertexCover,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarGraphScheme, BakerVertexCover> {
 public:
    /** Prepare the planar vertex cover approximation for positive finite epsilon. */
    BakerPlanarGraphVertexCover(
        const NetworKit::Graph &graph, double epsilon)
        : PlanarVertexCover(graph),
          BakerPlanarApproximationScheme<
              BakerKOuterplanarGraphScheme, BakerVertexCover>(
                  graph, epsilon) {}

    /**
     * Compute a Baker planar approximation.
     */
    void run() override;
};

}  // namespace Koala
