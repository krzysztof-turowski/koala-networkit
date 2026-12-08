/*
 * ChordalVertexColoring.hpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#pragma once

#include <optional>

#include "coloring/VertexColoring.hpp"
#include "recognition/ChordalGraphRecognition.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Minimum vertex coloring of a chordal graph by reverse perfect elimination order.
 *
 * Assign each vertex the smallest positive color unused by its already colored neighbors.
 * If no ordering is supplied, run() obtains one by maximum cardinality search.
 *
 * @see F. Gavril,
 *      "Algorithms for Minimum Coloring, Maximum Clique, Minimum Covering by Cliques,
 *      and Maximum Independent Set of a Chordal Graph", 1972.
 *      https://doi.org/10.1137/0201013
 */
class ChordalVertexColoring final : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;

    /**
     * Borrow the graph and copy a previously computed ordering.
     *
     * @param graph Input chordal graph, which must outlive the algorithm.
     * @param peo   A valid perfect elimination ordering for this graph.
     */
    ChordalVertexColoring(const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo);

    ChordalVertexColoring(const NetworKit::Graph&&, const PerfectEliminationOrdering&) = delete;

    /**
     * Color the vertices in reverse perfect elimination order.
     */
    void run() override;

 private:
    std::optional<PerfectEliminationOrdering> peo;
};

} /* namespace Koala */
