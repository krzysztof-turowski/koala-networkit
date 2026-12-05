#include "vertex_cover/planar/BodlaenderVertexCover.hpp"

#include "vertex_cover/planar/BodlaenderFixedTreewidthVertexCover.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

void BodlaenderFixedTreewidthVertexCover::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderVertexCover> solver;
    vertex_cover = solver.solve(*graph, decomposition);
    hasRun = true;
}

}  // namespace Koala
