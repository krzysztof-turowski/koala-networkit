/*
 * LexBFSChordalGraphRecognition.cpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#include "recognition/ChordalGraphRecognition.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

#include "traversal/LexBFS.hpp"

namespace Koala {

void LexBFSChordalGraphRecognition::run() {
    hasRun = false;
    peo = get_lex_bfs_ordering();
    is_chordal = is_zero_fill_in(peo) ? State::CHORDAL : State::NOT_CHORDAL;
    hasRun = true;
}

PerfectEliminationOrdering LexBFSChordalGraphRecognition::get_lex_bfs_ordering() const {
    auto nodes = graph.nodeRange();
    const std::vector<NetworKit::node> ties(nodes.begin(), nodes.end());
    auto visit = Traversal::LexBFS(graph, ties);
    PerfectEliminationOrdering ordering(visit.size(), graph.upperNodeIdBound());
    // Rose-Tarjan-Lueker number the first pivot n and the last pivot 1.
    for (NetworKit::index i = 0; i < visit.size(); ++i) {
        ordering.set(visit[i], visit.size() - i);
    }
    return ordering;
}

bool LexBFSChordalGraphRecognition::is_zero_fill_in(
    const PerfectEliminationOrdering &ordering) const {
    NetworKit::count n = graph.numberOfNodes();
    NetworKit::count bound = graph.upperNodeIdBound();

    std::vector<std::vector<NetworKit::node>> A(bound);
    NetworKit::count original_edges = 0;

    for (auto v : graph.nodeRange()) {
        for (auto w : graph.neighborRange(v)) {
            if (ordering.alpha[v] < ordering.alpha[w]) {
                A[v].push_back(w);
                original_edges++;
            }
        }
    }

    std::vector<uint8_t> test(n + 1, false);
    NetworKit::count g_star_edges = 0;

    for (NetworKit::index i = 1; i < n; i++) {
        NetworKit::index k = n;
        NetworKit::node v = ordering.alpha_inv[i];

        std::vector<NetworKit::node> unique_A;

        for (NetworKit::node w : A[v]) {
            NetworKit::index alpha_w = ordering.alpha[w];

            if (!test[alpha_w]) {
                test[alpha_w] = true;
                unique_A.push_back(w);

                k = std::min(k, alpha_w);
            }
        }

        g_star_edges += unique_A.size();

        if (g_star_edges > original_edges) {
            return false;
        }

        NetworKit::node m_v = ordering.alpha_inv[k];

        for (NetworKit::node w : unique_A) {
            test[ordering.alpha[w]] = false;
            if (w != m_v) {
                A[m_v].push_back(w);
            }
        }
    }

    return g_star_edges == original_edges;
}

} /* namespace Koala */
