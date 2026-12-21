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
 * Base class for greedy vertex coloring heuristics.
 *
 * Sequential methods use first fit, assigning each vertex the smallest positive color
 * absent from its colored neighbors. Independent-set methods build one color class at
 * a time. Neither strategy guarantees a minimum coloring on general graphs.
 */
class GreedyVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;
};

/**
 * @ingroup coloring
 * Random sequential vertex coloring.
 *
 * Each run uses NetworKit's random number generator to shuffle the vertices before
 * applying the sequential rule described by Matula and Beck.
 *
 * @see D. W. Matula and L. L. Beck,
 *      "Smallest-Last Ordering and Clustering and Graph Coloring Algorithms", 1983,
 *      §4, equation (3).
 *      https://doi.org/10.1145/2402.322385
 */
class RandomSequentialVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /**
     * Apply first fit to a random permutation of the vertices.
     */
    void run() override;
};

/**
 * @ingroup coloring
 * Welsh–Powell largest-first vertex coloring.
 *
 * Degree buckets and a single first-fit pass produce the same color classes as
 * the paper's successive scans of the degree order. The total time is \f$O(n + m)\f$.
 *
 * @see D. J. A. Welsh and M. B. Powell,
 *      "An upper bound for the chromatic number of a graph and its application to
 *      timetabling problems", 1967, §2.
 *      https://doi.org/10.1093/comjnl/10.1.85
 */
class LargestFirstVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /**
     * Apply first fit in nonincreasing degree order, breaking ties by increasing ID.
     */
    void run() override;
};

/**
 * @ingroup coloring
 * Matula–Beck smallest-last vertex coloring.
 *
 * Repeatedly removing a vertex of minimum remaining degree determines the order
 * from last to first. Degree buckets keep the total running time at \f$O(n + m)\f$.
 *
 * @see D. W. Matula and L. L. Beck,
 *      "Smallest-Last Ordering and Clustering and Graph Coloring Algorithms", 1983, §§2, 4.
 *      https://doi.org/10.1145/2402.322385
 */
class SmallestLastVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /**
     * Apply first fit in reverse order of removal.
     */
    void run() override;
};

/**
 * @ingroup coloring
 * Brélaz's DSATUR vertex coloring heuristic.
 *
 * Select a vertex with the most distinct colors among its neighbors. Break ties by
 * maximum degree in the uncolored subgraph, then by smallest vertex ID.
 *
 * @note Inserting a neighbor color into a hash set takes \f$O(1)\f$ time on average
 *       and \f$O(n)\f$ in the worst case.
 *
 * @see D. Brélaz,
 *      "New methods to color the vertices of a graph", 1979, §1.
 *      https://doi.org/10.1145/359094.359101
 */
class SaturatedLargestFirstVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /**
     * Assign the first available color and update the saturation degrees after each choice.
     */
    void run() override;
};

/**
 * @ingroup coloring
 * Johnson's greedy independent-set algorithm for vertex coloring (D2).
 *
 * Each color class is a maximal independent set of the remaining graph. Among vertices
 * still eligible for that class, choose one with the fewest eligible neighbors. Ties
 * favor the most recent bucket insertion. Using \f$k\f$ colors takes \f$O(k(n + m))\f$ time.
 *
 * @see D. S. Johnson,
 *      "Approximation algorithms for combinatorial problems", 1974, §7, algorithm D2, p. 274.
 *      https://doi.org/10.1016/S0022-0000(74)80044-9
 */
class GreedyIndependentSetVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /**
     * Build each color class by excluding neighbors of every selected vertex.
     */
    void run() override;
};

} /* namespace Koala */
