#pragma once

#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

#include "vertex_cover/VertexCover.hpp"
namespace Koala {
/** The two vertex sets of the bipartite residual subgraph. */
struct Bipartite {
    std::vector<NetworKit::node> X;
    std::vector<NetworKit::node> Y;
};

/** Base class for vertex cover algorithms that require a planar graph. */
class PlanarVertexCover : public VertexCover {
 public:
    /** Construct the algorithm for the supplied undirected planar graph. */
    using VertexCover::VertexCover;
};

/** Compute a vertex cover of a planar graph using the planar separator scheme. */
class PlanarSeparatorVertexCover : public PlanarVertexCover {
 public:
    /** Initialize the separator algorithm for the supplied planar graph. */
    explicit PlanarSeparatorVertexCover(const NetworKit::Graph &G);
    /** Compute an approximate vertex cover. */
    void run() override;

 private:
    void prepare(
        const NetworKit::Graph &G, std::vector<bool> &U,
        std::vector<bool> &VC, NetworKit::count n);
    Bipartite bipartite(
        const NetworKit::Graph &G, std::vector<bool> &U,
        std::vector<NetworKit::count> &deg_residual);

    NetworKit::Graph residual;
};
}  // namespace Koala
