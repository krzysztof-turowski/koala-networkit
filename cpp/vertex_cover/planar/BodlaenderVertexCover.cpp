#include "vertex_cover/planar/BodlaenderVertexCover.hpp"

#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"
#include "vertex_cover/planar/BodlaenderFixedTreewidthVertexCover.hpp"

namespace Koala {

void BodlaenderFixedTreewidthVertexCover::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderVertexCover> solver;
    vertex_cover = solver.solve(*graph, decomposition);
    hasRun = true;
}

}  // namespace Koala
