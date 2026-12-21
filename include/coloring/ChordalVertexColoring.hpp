/*
 * ChordalVertexColoring.hpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#pragma once

#include <vector>

#include "coloring/VertexColoring.hpp"
#include "recognition/ChordalGraphRecognition.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Gavril's minimum vertex coloring algorithm for chordal graphs.
 *
 * In reverse perfect elimination order, the previously colored neighbors of each vertex
 * form a clique. First fit therefore introduces a new color only when it is necessary.
 * Given the ordering, coloring takes \f$O(n + m)\f$ time.
 *
 * @see F. Gavril,
 *      "Algorithms for Minimum Coloring, Maximum Clique, Minimum Covering by Cliques,
 *      and Maximum Independent Set of a Chordal Graph", SIAM J. Comput. 1, 1972, §2, p. 184.
 *      https://doi.org/10.1137/0201013
 */
class ChordalVertexColoring final : public VertexColoring {
 public:
    /**
     * Borrow the graph and copy the vertex sequence in reverse order.
     *
     * @param graph Chordal graph that must outlive the algorithm.
     * @param peo   Perfect elimination ordering of the graph, with positions numbered
     *              from one in alpha_inv. The algorithm does not validate this ordering.
     */
    ChordalVertexColoring(const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo);

    /**
     * Prevent borrowing a temporary graph.
     */
    ChordalVertexColoring(const NetworKit::Graph&&, const PerfectEliminationOrdering&) = delete;

    /**
     * Apply first fit in reverse order of the supplied perfect elimination ordering.
     */
    void run() override;

 private:
    std::vector<NetworKit::node> reverse_peo;
};

} /* namespace Koala */
