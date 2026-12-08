#pragma once

#include "decomposition/TreeDecomposition.hpp"
#include "vertex_cover/VertexCover.hpp"

namespace Koala {
/** Exact VertexCover via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthVertexCover final : public VertexCover {
 public:
    /** Prepare to compute a minimum vertex cover on the supplied tree decomposition. */
    BodlaenderFixedTreewidthVertexCover(
        const NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : VertexCover(graph), decomposition(decomposition) {}
    /** Compute a minimum vertex cover. */
    void run() override;

 private:
    TreeDecomposition decomposition;
};
}  // namespace Koala
