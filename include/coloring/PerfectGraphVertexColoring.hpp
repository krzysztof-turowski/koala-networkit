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
 * Minimum coloring of a perfect graph by cardinality clique cover of its complement.
 * Each round constructs a dual certificate for the unit objective and normalizes
 * it to (7.1). Its first clique meets every maximum stable set of the complement.
 * The algorithm assumes perfection throughout.
 * With n vertices and k colors, O(1 + k² n²) weighted theta calls suffice.
 * @see M. Grötschel, L. Lovász and A. Schrijver, Polynomial Algorithms for Perfect
 *      Graphs, §§5–7 (1984). https://doi.org/10.1016/S0304-0208(08)72943-8
 */
class PerfectGraphVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;

    /** Apply (7.2) with integer-certified theta values and unit clique multipliers. */
    void run() override;

    /** Check feasibility and assert that a clique witnesses the number of colors. */
    void check() const override;

 private:
    std::vector<NetworKit::node> clique;
};

} /* namespace Koala */
