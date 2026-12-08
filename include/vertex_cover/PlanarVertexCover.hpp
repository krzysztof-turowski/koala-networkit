#pragma once

#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"
#include "vertex_cover/VertexCover.hpp"
#include "vertex_cover/planar/BakerVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderVertexCover.hpp"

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

/** Baker PTAS for minimum vertex cover on planar graphs. */
class BakerPlanarVertexCover final
    : public PlanarVertexCover,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarScheme, BakerVertexCover> {
 public:
    /** Prepare the planar vertex cover approximation for positive finite epsilon. */
    BakerPlanarVertexCover(
        const NetworKit::Graph &graph, double epsilon)
        : PlanarVertexCover(graph),
          BakerPlanarApproximationScheme(this->graph, epsilon) {}

    /** Compute a Baker planar approximation. */
    void run() override;
};

/** Baker shifting with Bodlaender ECC solving each band on its tree decomposition. */
class BodlaenderPlanarVertexCover final
    : public PlanarVertexCover,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderVertexCover> {
 public:
    /** Prepare the planar vertex cover approximation for positive finite epsilon. */
    BodlaenderPlanarVertexCover(const NetworKit::Graph &graph, double epsilon)
        : PlanarVertexCover(graph), BakerPlanarApproximationScheme(this->graph, epsilon) {}
    /** Compute an approximate vertex cover. */
    void run() override;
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
