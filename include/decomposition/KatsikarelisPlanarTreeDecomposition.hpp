#pragma once

#include "decomposition/Treewidth.hpp"
#include "graph/PlanarGraphTools.hpp"

namespace Koala {

/**
 * Construct a rooted tree decomposition of an undirected planar graph.
 *
 * For an embedding with \f$k\f$ peeling levels, the width is at most \f$3k-1\f$. The
 * construction in Sections 3 and 4 expands high-degree vertices into paths, builds bags on
 * a spanning forest, and maps the bags back to the original vertices. The implementation
 * handles one-layer embeddings directly by eliminating vertices of degree at most two and
 * joins disconnected bag trees under an empty root.
 *
 * @see I. Katsikarelis, "Computing bounded-width tree and branch decompositions of
 *      k-outerplanar graphs", arXiv, 2013.
 *      https://doi.org/10.48550/arXiv.1301.5896
 */
class KatsikarelisPlanarTreeDecomposition final : public Treewidth {
 public:
    /**
     * Use the prescribed embedding for peeling.
     *
     * @param graph Undirected planar graph, which must outlive the algorithm.
     * @param embedding Rotation system and exterior incidences, which must outlive the algorithm.
     */
    KatsikarelisPlanarTreeDecomposition(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding);
    KatsikarelisPlanarTreeDecomposition(
        const NetworKit::Graph&&, const PlanarGraphTools::PlaneEmbedding&) = delete;
    KatsikarelisPlanarTreeDecomposition(
        const NetworKit::Graph&, const PlanarGraphTools::PlaneEmbedding&&) = delete;

    /** Construct a rooted tree decomposition. */
    void run() override;

    /**
     * @return The number of peeling levels in the chosen embedding.
     */
    NetworKit::count getOuterplanarity() const {
        assureFinished();
        return outerplanarity;
    }

 private:
    const PlanarGraphTools::PlaneEmbedding& embedding;
    NetworKit::count outerplanarity = 0;
};
}  // namespace Koala
