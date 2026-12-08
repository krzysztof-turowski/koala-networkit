/*
 * ChordalClique.hpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#pragma once

#include <optional>

#include "clique/Clique.hpp"
#include "recognition/ChordalGraphRecognition.hpp"

namespace Koala {

/**
 * @ingroup clique
 * Maximum clique of a chordal graph in perfect elimination order.
 *
 * Each vertex forms a clique with its later neighbors. Return a largest such clique.
 * If no ordering is supplied, run() obtains one by maximum cardinality search.
 *
 * @see F. Gavril,
 *      "Algorithms for Minimum Coloring, Maximum Clique, Minimum Covering by Cliques,
 *      and Maximum Independent Set of a Chordal Graph", 1972.
 *      https://doi.org/10.1137/0201013
 */
class ChordalMaxClique final : public MaxClique {
 public:
    using MaxClique::MaxClique;

    /**
     * Borrow the graph and copy a previously computed ordering.
     *
     * @param graph Input chordal graph, which must outlive the algorithm.
     * @param peo   A valid perfect elimination ordering for this graph.
     */
    ChordalMaxClique(const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo);

    ChordalMaxClique(const NetworKit::Graph&&, const PerfectEliminationOrdering&) = delete;

    /**
     * Find a maximum clique using a perfect elimination ordering.
     */
    void run() override;

 private:
    std::optional<PerfectEliminationOrdering> peo;
};

} /* namespace Koala */
