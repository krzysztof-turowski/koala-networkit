/*
 * GreedyVertexColoring.hpp
 *
 *  Created on: 22.10.2021
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#pragma once

#include "coloring/VertexColoring.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Greedy heuristics with positive integer color labels.
 */
class GreedyVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;
};

/**
 * Sequential coloring in random order using the NetworKit random generator.
 * @see D. W. Matula and L. L. Beck, Smallest-Last Ordering and Clustering and Graph
 *      Coloring Algorithms, §4, equation (3) (1983). https://doi.org/10.1145/2402.322385
 */
class RandomSequentialVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Apply first fit to a random permutation of the vertices. */
    void run() override;
};

/**
 * Largest-first coloring in O(B + m) time, with B the upper node ID bound.
 * @see D. J. A. Welsh and M. B. Powell, An upper bound for the chromatic number of a graph
 *      and its application to timetabling problems, §2 (1967).
 *      https://doi.org/10.1093/comjnl/10.1.85
 */
class LargestFirstVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Apply first fit in decreasing degree order, breaking ties by increasing ID. */
    void run() override;
};

/**
 * Smallest-last coloring in O(B + m) time, with B the upper node ID bound.
 * @see D. W. Matula and L. L. Beck, Smallest-Last Ordering and Clustering and Graph
 *      Coloring Algorithms, §§2, 4 (1983). https://doi.org/10.1145/2402.322385
 */
class SmallestLastVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Apply first fit in reverse order of minimum residual degree removal. */
    void run() override;
};

/**
 * DSATUR coloring by decreasing saturation degree.
 * @see D. Brélaz, New methods to color the vertices of a graph, §1 (1979).
 *      https://doi.org/10.1145/359094.359101
 */
class SaturatedLargestFirstVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Maximize distinct neighbor colors, then uncolored degree, then prefer smaller IDs. */
    void run() override;
};

/**
 * Johnson's greedy independent sets (D2). Within each class choose minimum degree
 * in the subgraph induced by eligible vertices, preferring the latest bucket insertion.
 * For k colors the time is O(B + k(n + m)), with B the upper node ID bound.
 * @see D. S. Johnson, Approximation algorithms for combinatorial problems, §7,
 *      algorithm D2, p. 274 (1974). https://doi.org/10.1016/S0022-0000(74)80044-9
 */
class GreedyIndependentSetVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Give each independent set a new color and exclude its neighbors from that set. */
    void run() override;
};

} /* namespace Koala */
