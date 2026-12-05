#include "vertex_cover/planar/BakerPlanarGraphVertexCover.hpp"

#include "vertex_cover/planar/BodlaenderPlanarGraphVertexCover.hpp"

namespace Koala {

static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 1);
    return {k, k, 0, 1, 1};
}

void BakerPlanarGraphVertexCover::run() {
    vertex_cover = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

void BodlaenderPlanarGraphVertexCover::run() {
    hasRun = false;
    vertex_cover = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

}  // namespace Koala
