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
 * Grötschel–Lovász–Schrijver minimum vertex coloring algorithm for perfect graphs.
 *
 * The input must be perfect. Each round constructs a dual clique cover of the complement
 * and normalizes it as in (7.1). The first clique gives a color class meeting every
 * maximum clique of the remaining graph. For \f$k\f$ colors, the algorithm makes
 * \f$O(1 + k^2 n^2)\f$ calls to compute weighted Lovász theta numbers.
 *
 * @note The implementation uses unit clique multipliers. The theta solver uses adaptive
 *       ellipsoid precision and stops once the bounds certify an integer optimum.
 *
 * @see M. Grötschel, L. Lovász, and A. Schrijver,
 *      "Polynomial Algorithms for Perfect Graphs", 1984, §§5–7.
 *      https://doi.org/10.1016/S0304-0208(08)72943-8
 */
class PerfectGraphVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;

    /**
     * Compute a maximum clique and color the graph by successive applications of (7.2).
     *
     * @throws std::runtime_error If a required optimum or cover cannot be certified.
     */
    void run() override;

    /**
     * Check the coloring and assert that the stored clique has one vertex per color.
     */
    void check() const override;

 private:
    std::vector<NetworKit::node> clique;
};

} /* namespace Koala */
