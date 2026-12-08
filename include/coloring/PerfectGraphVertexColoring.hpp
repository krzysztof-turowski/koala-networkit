/*
 * PerfectGraphVertexColoring.hpp
 *
 *  Created on: 30.03.2023
 *      Author: Adrian Siwiec
 *      Ported by: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#pragma once

#include <set>
#include <vector>

#include "coloring/VertexColoring.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Grötschel–Lovász–Schrijver coloring algorithm for perfect graphs.
 *
 * Each color class is a stable set meeting every maximum clique in the remaining graph.
 * The implementation evaluates the Lovász theta function with a numerical semidefinite
 * solver and rounds the result to an integer.
 *
 * @see M. Grötschel, L. Lovász, and A. Schrijver,
 *      "Polynomial Algorithms for Perfect Graphs", 1984.
 *      https://doi.org/10.1016/S0304-0208(08)72943-8
 */
class PerfectGraphVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;

    /**
     * Compute a minimum coloring by removing one stable set per color.
     */
    void run();

    /**
     * Assert that the largest color label equals the computed clique number.
     *
     * @pre The computed coloring is nonempty.
     */
    void check() const;

 private:
    int omega;

    static std::vector<int> get_stable_set_intersecting_all_maximum_cliques(
        const NetworKit::Graph &G);

    static int get_theta(const NetworKit::Graph&, const std::vector<int>&);
    static int get_omega(const NetworKit::Graph&);
    static std::vector<int> get_maximum_clique(const NetworKit::Graph&);
    static std::vector<int> get_maximum_stable_set(const NetworKit::Graph&);
    static std::vector<int> get_maximum_weighted_stable_set(
        const NetworKit::Graph&, const std::vector<int>&);
};

} /* namespace Koala */
