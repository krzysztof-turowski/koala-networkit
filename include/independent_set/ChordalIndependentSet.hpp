/*
 * ChordalIndependentSet.hpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#pragma once

#include "independent_set/IndependentSet.hpp"
#include "recognition/ChordalGraphRecognition.hpp"

namespace Koala {

/**
 * @ingroup independent_set
 * Linear-time Maximum Independent Set algorithm for Chordal Graphs.
 */
class ChordalIndependentSet final : public IndependentSet {
 public:
    /**
     * Constructor injecting a pre-calculated PEO.
     * @param graph Input chordal graph, which must outlive the algorithm.
     * @param peo Valid perfect elimination ordering, which must outlive the algorithm.
     */
    ChordalIndependentSet(
        const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo);
    ChordalIndependentSet(
        const NetworKit::Graph&&, const PerfectEliminationOrdering&) = delete;
    ChordalIndependentSet(
        const NetworKit::Graph&, const PerfectEliminationOrdering&&) = delete;

    void run() override;

 private:
    const PerfectEliminationOrdering& peo;
};

} /* namespace Koala */
