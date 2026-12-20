/*
 * ExactVertexColoring.hpp
 *
 * Created on: 06.02.2023
 *   Author: Zofia Glapa (zofia.glapa@student.uj.edu.pl)
 */

#pragma once

#include <vector>

#include "coloring/VertexColoring.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Minimum coloring by implicit enumeration with positive color labels.
 * @see M. Kubale and B. Jackowski, A Generalized Implicit Enumeration Algorithm for
 *      Graph Coloring, §§2–3 (1985). https://doi.org/10.1145/3341.3350
 */
class EnumerationVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;
};

/** Brown's ordinary algorithm (§3.1.1), with a fixed greedy largest-first order. */
class BrownEnumerationVertexColoring : public EnumerationVertexColoring {
 public:
    using EnumerationVertexColoring::EnumerationVertexColoring;

    /** Enumerate feasible colors, allowing at most one new label per vertex. */
    void run() override;
};

/** Corrected Christofides algorithm (§3.2) with increasing vertex ID order. */
class ChristofidesEnumerationVertexColoring : public BrownEnumerationVertexColoring {
 public:
    using BrownEnumerationVertexColoring::BrownEnumerationVertexColoring;

    /** Restrict backtracking to predecessors along increasing paths. */
    void run() override;

    /**
     * @return After run(), entry [i][j] indicates a positive-length increasing path
     * from the i-th to the j-th live vertex (zero-based ranks in ID order).
     */
    const std::vector<std::vector<bool>>& getTransitiveClosure() const;

 private:
    std::vector<std::vector<bool>> closure;
};

/** Corrected Brélaz algorithm (§3.3) with Matula–DSATUR preordering. */
class BrelazEnumerationVertexColoring : public EnumerationVertexColoring {
 public:
    using EnumerationVertexColoring::EnumerationVertexColoring;

    /** Fix the initial clique and backtrack using earliest representatives of colors. */
    void run() override;
};

/** Korman's dynamic reordering algorithm (§3.4). */
class KormanEnumerationVertexColoring : public BrownEnumerationVertexColoring {
 public:
    using BrownEnumerationVertexColoring::BrownEnumerationVertexColoring;

    /** Select a vertex with the fewest feasible colors at each forward step. */
    void run() override;
};

} /* namespace Koala */
