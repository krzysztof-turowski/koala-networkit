#pragma once

#include "vertex_cover/VertexCover.hpp"
#include "decomposition/TreeDecomposition.hpp"

namespace Koala {
/** Exact VertexCover via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthVertexCover final : public VertexCover {
 public:
    BodlaenderFixedTreewidthVertexCover(
        const NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : VertexCover(graph), decomposition(decomposition) {}
    void run() override;

 private:
    TreeDecomposition decomposition;
};
}  // namespace Koala
