/*
 * ChordalVertexColoring.cpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#include "coloring/ChordalVertexColoring.hpp"

#include "coloring/ColoringOrder.hpp"

namespace Koala {

ChordalVertexColoring::ChordalVertexColoring(
    const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo)
    : VertexColoring(graph),
      reverse_peo(peo.alpha_inv.rbegin(), peo.alpha_inv.rbegin() + graph.numberOfNodes()) {}

void ChordalVertexColoring::run() {
    hasRun = false;
    // Gavril's lower neighbors form a clique, so each new color is necessary.
    finish(first_fit(graph, reverse_peo));
}

} /* namespace Koala */
