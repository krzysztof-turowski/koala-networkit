#pragma once

#include <optional>

#include "decomposition/Treewidth.hpp"
#include "graph/PlanarGraphTools.hpp"

namespace Koala {

/** Tree decomposition of a specified plane embedding (Katsikarelis, Sections 3 and 4). */
class KatsikarelisKOuterplanarTreewidth final : public Treewidth {
 public:
    struct Statistics {
        std::size_t expandedVertices = 0, expandedEdges = 0, rounds = 0, forestEdges = 0;
        std::size_t pathEdgeVisits = 0, rawOccurrences = 0, finalOccurrences = 0, bags = 0;
        std::size_t maximumVertexRemember = 0, maximumEdgeRemember = 0;
        std::ptrdiff_t width = -1;
        NetworKit::count outerplanarity = 0;
    };

    using Treewidth::Treewidth;
    KatsikarelisKOuterplanarTreewidth(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding)
        : Treewidth(graph), embedding(embedding) {}
    void run() override;
    NetworKit::count getOuterplanarity() const { return getStatistics().outerplanarity; }
    const Statistics &getStatistics() const { assureFinished(); return statistics; }

 private:
    std::optional<PlanarGraphTools::PlaneEmbedding> embedding;
    Statistics statistics;
};
}  // namespace Koala
