#pragma once

#include <optional>

#include "decomposition/Treewidth.hpp"
#include "graph/PlanarGraphTools.hpp"

namespace Koala {

/**
 * Construct a tree decomposition of an undirected planar graph (Katsikarelis, Sections 3 and 4).
 * For an embedding with k outerplanar layers, the decomposition has width at most 3k - 1.
 */
class KatsikarelisPlanarTreeDecomposition final : public Treewidth {
 public:
    using Treewidth::Treewidth;
    KatsikarelisPlanarTreeDecomposition(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding)
        : Treewidth(graph), embedding(embedding) {}
    void run() override;
    NetworKit::count getOuterplanarity() const {
        assureFinished();
        return outerplanarity;
    }

 private:
    std::optional<PlanarGraphTools::PlaneEmbedding> embedding;
    NetworKit::count outerplanarity = 0;
};
}  // namespace Koala
