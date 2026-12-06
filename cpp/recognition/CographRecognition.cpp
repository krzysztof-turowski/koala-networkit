/*
 * CographRecognition.cpp
 *
 *  Created on: 29.10.2023
 *      Author: fixikmila
 */

#include "recognition/CographRecognition.hpp"

#include <stdexcept>
#include <vector>

namespace Koala {

CographRecognition::CographRecognition(const NetworKit::Graph &graph) : graph(graph) {
    if (graph.numberOfSelfLoops() != 0) {
        throw std::runtime_error("Cograph recognition requires a simple undirected graph");
    }
    std::vector<NetworKit::node> seen(graph.upperNodeIdBound(), NetworKit::none);
    for (auto u : graph.nodeRange()) {
        for (auto v : graph.neighborRange(u)) {
            if (seen[v] == u) {
                throw std::runtime_error("Cograph recognition requires distinct edges");
            }
            seen[v] = u;
        }
        if (graph.isDirected()) {
            for (auto v : graph.inNeighborRange(u)) {
                if (seen[v] != u) {
                    throw std::runtime_error("Cograph recognition requires reciprocal adjacency");
                }
            }
        }
    }
}

bool CographRecognition::isCograph() const {
    return getState() == State::COGRAPH;
}

CographRecognition::State CographRecognition::getState() const {
    assureFinished();
    return is_cograph;
}

const Cotree &CographRecognition::getCotree() const {
    if (!isCograph()) {
        throw std::logic_error("The input has no cotree");
    }
    return cotree;
}

void CographRecognition::check() const {
    bool result = isCograph();
    // Enumerate the middle edge bc. A P4 requires an exclusive neighbor on
    // either side, with the two endpoints nonadjacent.
    for (auto [b, c] : graph.edgeRange()) {
        for (auto a : graph.neighborRange(b)) {
            if (a == c || graph.hasEdge(a, c)) {
                continue;
            }
            for (auto d : graph.neighborRange(c)) {
                if (d != b && !graph.hasEdge(b, d) && !graph.hasEdge(a, d)) {
                    if (result) {
                        throw std::logic_error("A recognized cograph contains an induced P4");
                    }
                    return;
                }
            }
        }
    }
    if (!result) {
        throw std::logic_error("A rejected graph is P4-free");
    }
}

} /* namespace Koala */
