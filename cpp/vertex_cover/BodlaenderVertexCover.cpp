#include "vertex_cover/BodlaenderVertexCover.hpp"

#include "vertex_cover/BodlaenderFixedTreeWidthVertexCover.hpp"
#include "vertex_cover/BodlaenderPlanarGraphVertexCover.hpp"

namespace Koala {

void BodlaenderFixedTreeWidthVertexCover::run() {
    hasRun = false;
    BodlaenderFixedTreeWidthScheme<BodlaenderVertexCover> solver;
    vertex_cover = solver.solve(*graph, decomposition);
    hasRun = true;
}

void BodlaenderPlanarGraphVertexCover::run() {
    hasRun = false;
    vertex_cover = solve();
    hasRun = true;
}
}  // namespace Koala
