#pragma once

#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"
#include "vertex_cover/PlanarVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderVertexCover.hpp"

namespace Koala {
/** Baker shifting with Bodlaender ECC solving each band on its tree decomposition. */
class BodlaenderPlanarGraphVertexCover final
    : public PlanarVertexCover,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderVertexCover> {
 public:
    /** Prepare the planar vertex cover approximation for positive finite epsilon. */
    BodlaenderPlanarGraphVertexCover(const NetworKit::Graph &graph, double epsilon)
        : PlanarVertexCover(graph), BakerPlanarApproximationScheme(this->graph, epsilon) {}
    /** Compute an approximate vertex cover. */
    void run() override;
};
}  // namespace Koala
