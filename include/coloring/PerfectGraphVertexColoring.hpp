/*
 * PerfectGraphVertexColoring.hpp
 *
 *  Created on: 30.03.2023
 *      Author: Adrian Siwiec
 *      Ported by: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#pragma once

#include <vector>

#include "coloring/VertexColoring.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Minimum coloring of a perfect graph. Each class meets every maximum clique
 * of the remaining graph. The algorithm assumes perfection throughout.
 * @see M. Grötschel, L. Lovász and A. Schrijver, Polynomial Algorithms for Perfect
 *      Graphs, §§5–7 (1984). https://doi.org/10.1016/S0304-0208(08)72943-8
 */
class PerfectGraphVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;

    /** Remove one stable set per color, using integer-certified weighted theta values. */
    void run() override;

    /** Check feasibility and assert that a clique witnesses the number of colors. */
    void check() const;

 private:
    std::vector<NetworKit::node> clique;
};

} /* namespace Koala */
