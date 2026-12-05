#include "vertex_cover/planar/BodlaenderVertexCover.hpp"

#include "vertex_cover/planar/BodlaenderFixedTreewidthVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderPlanarGraphVertexCover.hpp"

namespace Koala {

void BodlaenderFixedTreewidthVertexCover::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderVertexCover> solver;
    vertex_cover = solver.solve(*graph, decomposition);
    hasRun = true;
}

void BodlaenderPlanarGraphVertexCover::run() {
    hasRun = false;
    vertex_cover = solve();
    hasRun = true;
}
}  // namespace Koala
