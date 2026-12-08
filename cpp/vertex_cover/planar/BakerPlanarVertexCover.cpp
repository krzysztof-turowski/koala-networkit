#include "vertex_cover/PlanarVertexCover.hpp"

namespace Koala {

static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 1);
    return {k, k, 0, 1, 1};
}

void BakerPlanarVertexCover::run() {
    vertex_cover = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

void BodlaenderPlanarVertexCover::run() {
    hasRun = false;
    vertex_cover = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

}  // namespace Koala
