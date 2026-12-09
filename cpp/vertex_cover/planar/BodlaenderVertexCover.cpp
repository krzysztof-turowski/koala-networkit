#include "vertex_cover/FixedTreewidthVertexCover.hpp"

#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"
#include "vertex_cover/planar/BodlaenderVertexCover.hpp"

namespace Koala {

BakerLayerLayout BodlaenderVertexCover::getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 1);
    return {k, k, 0, 1, 1};
}

void BodlaenderFixedTreewidthVertexCover::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderVertexCover> solver;
    vertex_cover = solver.solve(graph, decomposition);
    hasRun = true;
}

}  // namespace Koala
