/*
 * IndependentSet.cpp
 *
 *  Created on: 30.12.2022
 *      Author: Artur Salawa
 */

#include "independent_set/IndependentSet.hpp"

#include <algorithm>
#include <bitset>
#include <set>
#include <vector>

namespace Koala {

IndependentSet::IndependentSet(const NetworKit::Graph &graph)
    : graph(graph) {}

bool IndependentSet::edgeComparator(const NetworKit::Edge& a, const NetworKit::Edge& b) {
    return a.u < b.u || (a.u == b.u && a.v < b.v);
}

const std::vector<NetworKit::node>& IndependentSet::getIndependentSet() const {
    assureFinished();
    return independentSet;
}

void IndependentSet::check() const {
    assureFinished();
    std::set<NetworKit::node> independentSetLookup(
        independentSet.begin(), independentSet.end());
    graph.forEdges([&](NetworKit::node u, NetworKit::node v) {
        assert(!(independentSetLookup.contains(u) && independentSetLookup.contains(v)));
    });
}

std::vector<NetworKit::node> RecursiveIndependentSet::getNeighbors(
    const NetworKit::Graph &G, NetworKit::node v) {
    return std::vector<NetworKit::node>(
        G.neighborRange(v).begin(), G.neighborRange(v).end());
}

std::vector<NetworKit::node> RecursiveIndependentSet::getNeighborsPlus(
    const NetworKit::Graph &G, NetworKit::node v) {
    std::vector<NetworKit::node> neighborsPlus = getNeighbors(G, v);
    neighborsPlus.push_back(v);
    return neighborsPlus;
}

std::vector<NetworKit::node> RecursiveIndependentSet::getNeighbors2(
    const NetworKit::Graph &G, NetworKit::node v) {
    std::vector<NetworKit::node> neighbors = getNeighbors(G, v), visitedNodes;
    for (auto n : neighbors) {
        G.forNeighborsOf(n, [&](NetworKit::node n2) {
            visitedNodes.push_back(n2);
        });
    }
    std::vector<bool> visitedOnGraph(G.upperNodeIdBound());
    visitedOnGraph[v] = true;
    for (auto x : neighbors) {
        visitedOnGraph[x] = true;
    }
    std::vector<NetworKit::node> neighbors2;
    for (auto x : visitedNodes) {
        if (!visitedOnGraph[x]) {
            visitedOnGraph[x] = true;
            neighbors2.push_back(x);
        }
    }
    return neighbors2;
}

RecursiveIndependentSet::EdgeSet RecursiveIndependentSet::getConnectedEdges(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes) {
    EdgeSet connectedEdges(edgeComparator);
    for (auto u : nodes) {
        G.forNeighborsOf(u, [&](NetworKit::node v) {
            connectedEdges.insert(NetworKit::Edge(u, v, true));
        });
    }
    return connectedEdges;
}

RecursiveIndependentSet::EdgeSet RecursiveIndependentSet::getInducedEdges(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes) {
    EdgeSet connectedEdges(edgeComparator);
    std::set<NetworKit::node> nodeSet(nodes.begin(), nodes.end());
    for (auto u : nodes) {
        G.forNeighborsOf(u, [&](NetworKit::node v) {
            if (nodeSet.contains(v)) {
                connectedEdges.insert(NetworKit::Edge(u, v, true));
            }
        });
    }
    return connectedEdges;
}

std::vector<NetworKit::node> RecursiveIndependentSet::getMirrors(
    const NetworKit::Graph &G, NetworKit::node v) {
    std::vector<NetworKit::node> mirrors, neighborsV = getNeighbors(G, v);
    for (auto w : getNeighbors2(G, v)) {
        std::vector<NetworKit::node> neighborsW = getNeighbors(G, w);
        std::set<NetworKit::node> potentialClique(neighborsV.begin(), neighborsV.end());
        for (auto node : neighborsW) {
            potentialClique.erase(node);
        }
        bool clique = true;
        for (auto a : potentialClique) {
            for (auto b : potentialClique) {
                if (a != b && !G.hasEdge(a, b)) {
                    clique = false;
                }
            }
        }
        if (clique) {
            mirrors.push_back(w);
        }
    }
    return mirrors;
}

NetworKit::node RecursiveIndependentSet::getMinimumDegreeNode(const NetworKit::Graph &G) {
    assert(!G.isEmpty());
    return *std::min_element(G.nodeRange().begin(), G.nodeRange().end(),
        [&](NetworKit::node v, NetworKit::node u) {return G.degree(v) < G.degree(u);});
}

NetworKit::node RecursiveIndependentSet::getMaximumDegreeNode(const NetworKit::Graph &G) {
    assert(!G.isEmpty());
    return *std::max_element(G.nodeRange().begin(), G.nodeRange().end(),
        [&](NetworKit::node v, NetworKit::node u) {return G.degree(v) < G.degree(u);});
}

void RecursiveIndependentSet::removeElements(
    NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes) {
    for (auto v : nodes) {
        G.removeNode(v);
    }
}

std::vector<NetworKit::node> RecursiveIndependentSet::runIndependentSetDegree2(
    const NetworKit::Graph &G) {
    NetworKit::Graph graphDeg2(G);
    std::vector<NetworKit::node> independentSet;
    auto solvePath = [&](NetworKit::node u) {  // u -> v -> w
        while (graphDeg2.hasNode(u) && graphDeg2.degree(u) <= 1) {
            if (graphDeg2.degree(u) == 0) {
                independentSet.push_back(u);
                graphDeg2.removeNode(u);
                break;
            }
            independentSet.push_back(u);
            auto v = graphDeg2.getIthNeighbor(u, 0);
            graphDeg2.removeNode(u);
            if (graphDeg2.degree(v) == 1) {
                auto w = graphDeg2.getIthNeighbor(v, 0);
                u = w;
            }
            graphDeg2.removeNode(v);
        }
    };
    graphDeg2.forNodes([&](NetworKit::node u) {
        solvePath(u);
    });
    graphDeg2.forNodes([&](NetworKit::node u) {  // t <- u -> v -> w
        if (graphDeg2.degree(u) == 2) {
            independentSet.push_back(u);
            auto t = graphDeg2.getIthNeighbor(u, 0);
            graphDeg2.removeNode(t);
            auto v = graphDeg2.getIthNeighbor(u, 0);
            graphDeg2.removeNode(u);
            if (graphDeg2.degree(v) > 0) {
                auto w = graphDeg2.getIthNeighbor(v, 0);
                graphDeg2.removeNode(v);
                solvePath(w);
            } else {
                graphDeg2.removeNode(v);
            }
        }
    });
    return independentSet;
}

void BruteForceIndependentSet::run() {
    hasRun = false;
    independentSet.clear();
    std::vector<bool> testSet(graph.numberOfNodes(), false);
    std::size_t best = 0;
    for (uint64_t binary = 1, max = (1 << graph.numberOfNodes()); binary != max; ++binary) {
        std::bitset<8 * sizeof(uint64_t)> testSet(binary);
        std::size_t testSetSize = testSet.count();
        if (testSetSize <= best) {
            continue;
        }
        bool illegalEdge = false;
        for (const auto& [u, v] : graph.edgeRange()) {
            if (testSet[u] && testSet[v]) {
                illegalEdge = true;
                break;
            }
        }
        if (!illegalEdge) {
            independentSet.clear();
            for (std::size_t i = 0; i < testSet.size(); ++i) {
                if (testSet[i]) {
                    independentSet.push_back(i);
                }
            }
            best = testSetSize;
        }
    }
    hasRun = true;
}

}  /* namespace Koala */
