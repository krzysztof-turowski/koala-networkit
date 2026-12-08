#include "vertex_cover/KOuterplanarVertexCover.hpp"

namespace Koala {

void BakerKOuterplanarVertexCover::run() {
    vertex_cover =
        BakerKOuterplanarScheme<BakerVertexCover>::solve(graph);
    hasRun = true;
}

}  // namespace Koala
