#pragma once

#include "vertex_cover/VertexCover.hpp"
#include "decomposition/TreewidthDecomposition.hpp"

namespace Koala {
/** Exact VertexCover via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreeWidthVertexCover final : public VertexCover {
 public:
    BodlaenderFixedTreeWidthVertexCover(
        const NetworKit::Graph &graph, const TreewidthDecomposition &decomposition)
        : VertexCover(graph), decomposition(decomposition) {}
    void run() override;

 private:
    TreewidthDecomposition decomposition;
};
}  // namespace Koala
