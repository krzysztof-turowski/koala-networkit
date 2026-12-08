/*
 * ChordalIndependentSet.hpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#pragma once

#include <optional>

#include "independent_set/IndependentSet.hpp"
#include "recognition/ChordalGraphRecognition.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Maximum independent set of a chordal graph in perfect elimination order.
 *
 * Select each uncovered vertex and mark its later neighbors as covered.
 * If no ordering is supplied, run() obtains one by maximum cardinality search.
 *
 * @see F. Gavril,
 *      "Algorithms for Minimum Coloring, Maximum Clique, Minimum Covering by Cliques,
 *      and Maximum Independent Set of a Chordal Graph", 1972.
 *      https://doi.org/10.1137/0201013
 */
class ChordalIndependentSet final : public IndependentSet {
 public:
    using IndependentSet::IndependentSet;

    /**
     * Borrow the graph and copy a previously computed ordering.
     *
     * @param graph Input chordal graph, which must outlive the algorithm.
     * @param peo   A valid perfect elimination ordering for this graph.
     */
    ChordalIndependentSet(const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo);

    ChordalIndependentSet(const NetworKit::Graph&&, const PerfectEliminationOrdering&) = delete;

    /**
     * Find a maximum independent set using a perfect elimination ordering.
     */
    void run() override;

 private:
    std::optional<PerfectEliminationOrdering> peo;
};

} /* namespace Koala */
