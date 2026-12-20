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

/** Random sequential coloring with the NetworKit random generator. */
class RandomSequentialVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Apply first fit to a random permutation of the vertices. */
    void run() override;
};

/** Welsh–Powell largest-first coloring. */
class LargestFirstVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Apply first fit in decreasing degree order, breaking ties by increasing ID. */
    void run() override;
};

/** Matula–Beck smallest-last coloring. */
class SmallestLastVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Apply first fit in reverse order of minimum residual degree removal. */
    void run() override;
};

/** Brélaz's DSATUR heuristic (1979, §1). */
class SaturatedLargestFirstVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Maximize distinct neighbor colors, then uncolored degree, then prefer smaller IDs. */
    void run() override;
};

/**
 * Color by successive maximal independent sets. Within each class pick a vertex of
 * minimum degree among eligible vertices, preferring the latest bucket insertion.
 */
class GreedyIndependentSetVertexColoring final : public GreedyVertexColoring {
 public:
    using GreedyVertexColoring::GreedyVertexColoring;

    /** Give each independent set a new color and exclude its neighbors from that set. */
    void run() override;
};

} /* namespace Koala */
