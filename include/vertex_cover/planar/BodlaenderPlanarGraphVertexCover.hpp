#pragma once

#include "vertex_cover/PlanarVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderVertexCover.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {
/** Baker shifting with Katsikarelis decomposition and Bodlaender ECC exact band solves. */
class BodlaenderPlanarGraphVertexCover final
    : public PlanarVertexCover,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderVertexCover> {
 public:
    BodlaenderPlanarGraphVertexCover(const NetworKit::Graph &graph, double epsilon)
        : PlanarVertexCover(graph), BakerPlanarApproximationScheme(graph, epsilon) {}
    void run() override;
};
}  // namespace Koala
