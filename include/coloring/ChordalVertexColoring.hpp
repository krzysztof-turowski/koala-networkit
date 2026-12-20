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
 * Minimum coloring of a chordal graph in reverse perfect elimination order.
 * @see F. Gavril, SIAM J. Comput. 1 (1972), §2, p. 184. https://doi.org/10.1137/0201013
 */
class ChordalVertexColoring final : public VertexColoring {
 public:
    /** Borrow the graph and copy a valid perfect elimination ordering for it. */
    ChordalVertexColoring(const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo);

    /** Prevent borrowing a temporary graph. */
    ChordalVertexColoring(const NetworKit::Graph&&, const PerfectEliminationOrdering&) = delete;

    /** Apply first fit in reverse order of the supplied PEO. */
    void run() override;

 private:
    std::vector<NetworKit::node> reverse_peo;
};

} /* namespace Koala */
