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
 * Maximum Clique algorithm for Chordal Graphs.
 */
class ChordalMaxClique final : public MaxClique {
 public:
    using MaxClique::MaxClique;

    /**
     * Constructor injecting a pre-calculated PEO.
     * @param graph Input chordal graph, which must outlive the algorithm.
     * @param peo A valid perfect elimination ordering.
     */
    ChordalMaxClique(const NetworKit::Graph &graph, const PerfectEliminationOrdering &peo);

    /** Prevent borrowing a temporary graph. */
    ChordalMaxClique(const NetworKit::Graph&&, const PerfectEliminationOrdering&) = delete;

    /** Find a maximum clique using a perfect elimination ordering. */
    void run() override;

 private:
    std::optional<PerfectEliminationOrdering> peo;
};

} /* namespace Koala */
