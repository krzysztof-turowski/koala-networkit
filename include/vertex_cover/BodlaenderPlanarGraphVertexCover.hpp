#pragma once

#include "vertex_cover/BodlaenderVertexCover.hpp"
#include "vertex_cover/VertexCover.hpp"
#include "techniques/BakerPlanarApproximationScheme.hpp"
#include "techniques/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {
/** Baker shifting with Katsikarelis decomposition and Bodlaender ECC exact band solves. */
class BodlaenderPlanarGraphVertexCover final
    : public VertexCover,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderVertexCover> {
 public:
    BodlaenderPlanarGraphVertexCover(const NetworKit::Graph &graph, double epsilon)
        : VertexCover(graph), BakerPlanarApproximationScheme(graph, epsilon) {}
    void run() override;
};
}  // namespace Koala
