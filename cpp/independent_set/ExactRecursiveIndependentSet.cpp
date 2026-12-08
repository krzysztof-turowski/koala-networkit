/*
 * ExactRecursiveIndependentSet.cpp
 *
 *  Created on: 26.08.2023
 *      Author: Artur Salawa
 */

#include "independent_set/IndependentSet.hpp"

#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

#include <networkit/graph/GraphTools.hpp>

#include "traversal/DFS.hpp"

namespace Koala {

void RecursiveIndependentSet::run() {
    hasRun = false;
    NetworKit::Graph G(graph);
    independentSet = recursive(G);
    hasRun = true;
}

std::vector<NetworKit::node> Mis1IndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }
    int selectedToSet = -1;
    std::vector<NetworKit::node> largestSet;
    for (auto u : getNeighborsPlus(G, getMinimumDegreeNode(G))) {
        auto neighborsPlus = getNeighborsPlus(G, u);
        EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
        removeElements(G, neighborsPlus);
        auto bestWithU = recursive(G);
        if (bestWithU.size() >= largestSet.size()) {
            largestSet = bestWithU;
            selectedToSet = u;
        }
        restoreElements(G, neighborsPlus, connectedEdges);
    }
    largestSet.push_back(selectedToSet);
    return largestSet;
}

std::vector<NetworKit::node> Mis2IndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }

    auto v = getMinimumDegreeNode(G);
    switch (G.degree(v)) {
    case 0:
    case 1: {
        auto neighborsPlus = getNeighborsPlus(G, v);
        EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);

        removeElements(G, neighborsPlus);
        auto independentSet = recursive(G);
        independentSet.push_back(v);
        restoreElements(G, neighborsPlus, connectedEdges);
        return independentSet;
    }
    case 2: {
        auto u1 = G.getIthNeighbor(v, 0), u2 = G.getIthNeighbor(v, 1);
        if (G.hasEdge(u1, u2)) {
            auto neighborsPlus = getNeighborsPlus(G, v);
            EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);

            removeElements(G, neighborsPlus);
            auto independentSet = recursive(G);
            independentSet.push_back(v);
            restoreElements(G, neighborsPlus, connectedEdges);
            return independentSet;
        } else {
            auto neighbors2 = getNeighbors2(G, v);
            if (neighbors2.size() == 1) {  // book adds second branch but IMO it is obsolete
                NetworKit::node w = *neighbors2.begin();
                std::vector<NetworKit::node> nodesToBeRemoved{v, u1, u2, w};
                EdgeSet connectedEdges = getConnectedEdges(G, nodesToBeRemoved);
                removeElements(G, nodesToBeRemoved);
                auto independentSet = recursive(G);
                independentSet.push_back(u1), independentSet.push_back(u2);
                restoreElements(G, nodesToBeRemoved, connectedEdges);
                return independentSet;
            } else {
                auto neighborsPlus = getNeighborsPlus(G, v);
                EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
                removeElements(G, neighborsPlus);
                auto setWithV = recursive(G);
                setWithV.push_back(v);
                restoreElements(G, neighborsPlus, connectedEdges);
                auto vWithMirrors = getMirrors(G, v);
                vWithMirrors.push_back(v);
                connectedEdges = getConnectedEdges(G, vWithMirrors);
                removeElements(G, vWithMirrors);
                auto setWithoutV = recursive(G);
                restoreElements(G, vWithMirrors, connectedEdges);

                return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
            }
        }
        break;
    }
    case 3: {
        auto u1 = G.getIthNeighbor(v, 0);
        auto u2 = G.getIthNeighbor(v, 1);
        auto u3 = G.getIthNeighbor(v, 2);
        if (!G.hasEdge(u1, u2) && !G.hasEdge(u2, u3) && !G.hasEdge(u1, u3)) {
            std::vector<NetworKit::node> vMirrors = getMirrors(G, v);
            if (!vMirrors.empty()) {
                std::vector<NetworKit::node> neighborsPlus{v, u1, u2, u3};
                EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
                removeElements(G, neighborsPlus);
                auto setWithV = recursive(G);
                setWithV.push_back(v);
                restoreElements(G, neighborsPlus, connectedEdges);

                auto vWithMirrors = getMirrors(G, v);
                vWithMirrors.push_back(v);
                connectedEdges = getConnectedEdges(G, vWithMirrors);
                removeElements(G, vWithMirrors);
                auto setWithoutV = recursive(G);
                restoreElements(G, vWithMirrors, connectedEdges);

                return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
            } else {
                std::vector<NetworKit::node> vNeighborsPlus = {v, u1, u2, u3};
                G.removeNode(v);
                auto u1NeighborsPlus = getNeighborsPlus(G, u1);  // without v
                auto u2NeighborsPlus = getNeighborsPlus(G, u2);  // without v
                auto u3NeighborsPlus = getNeighborsPlus(G, u3);  // without v
                G.restoreNode(v);
                G.addEdge(v, u1), G.addEdge(v, u2), G.addEdge(v, u3);

                auto delVerticesCase1 = vNeighborsPlus;
                auto delVerticesCase2 = std::vector<NetworKit::node>{v};
                delVerticesCase2.insert(
                    delVerticesCase2.end(), u1NeighborsPlus.begin(), u1NeighborsPlus.end());
                delVerticesCase2.insert(
                    delVerticesCase2.end(), u2NeighborsPlus.begin(), u2NeighborsPlus.end());
                std::vector<NetworKit::node> delVerticesCase3 = {v, u2};
                delVerticesCase3.insert(
                    delVerticesCase3.end(), u1NeighborsPlus.begin(), u1NeighborsPlus.end());
                delVerticesCase3.insert(
                    delVerticesCase3.end(), u3NeighborsPlus.begin(), u3NeighborsPlus.end());
                std::vector<NetworKit::node> delVerticesCase4 = {v, u1};
                delVerticesCase4.insert(
                    delVerticesCase4.end(), u2NeighborsPlus.begin(), u2NeighborsPlus.end());
                delVerticesCase4.insert(
                    delVerticesCase4.end(), u3NeighborsPlus.begin(), u3NeighborsPlus.end());

                EdgeSet connectedEdgesCase1 = getConnectedEdges(G, delVerticesCase1);
                EdgeSet connectedEdgesCase2 = getConnectedEdges(G, delVerticesCase2);
                EdgeSet connectedEdgesCase3 = getConnectedEdges(G, delVerticesCase3);
                EdgeSet connectedEdgesCase4 = getConnectedEdges(G, delVerticesCase4);

                removeElements(G, delVerticesCase1);
                auto setCase1 = recursive(G);
                setCase1.push_back(v);
                restoreElements(G, delVerticesCase1, connectedEdgesCase1);

                removeElements(G, delVerticesCase2);
                auto setCase2 = recursive(G);
                setCase2.push_back(u1), setCase2.push_back(u2);
                restoreElements(G, delVerticesCase2, connectedEdgesCase2);

                removeElements(G, delVerticesCase3);
                auto setCase3 = recursive(G);
                setCase3.push_back(u1), setCase3.push_back(u3);
                restoreElements(G, delVerticesCase3, connectedEdgesCase3);

                removeElements(G, delVerticesCase4);
                auto setCase4 = recursive(G);
                setCase4.push_back(u2), setCase4.push_back(u3);
                restoreElements(G, delVerticesCase4, connectedEdgesCase4);

                std::vector<std::vector<NetworKit::node>> solutions{
                    setCase1, setCase2, setCase3, setCase4};
                return *std::max_element(
                    solutions.begin(), solutions.end(),
                    [](std::vector<NetworKit::node> a, std::vector<NetworKit::node> b)
                    {return a.size() < b.size();});
            }
        } else if (G.hasEdge(u1, u2) && G.hasEdge(u2, u3) && G.hasEdge(u1, u3)) {
            auto neighborsPlus = getNeighborsPlus(G, v);
            EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
            removeElements(G, neighborsPlus);
            std::vector<NetworKit::node> setWithV = recursive(G);
            setWithV.push_back(v);
            restoreElements(G, neighborsPlus, connectedEdges);
            return setWithV;
        } else {  // G[{u1,u2,u3}] has 1 or 2 edges
            auto neighborsPlus = getNeighborsPlus(G, v);
            EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
            removeElements(G, neighborsPlus);
            auto setWithV = recursive(G);
            setWithV.push_back(v);
            restoreElements(G, neighborsPlus, connectedEdges);
            auto vWithMirrors = getMirrors(G, v);
            vWithMirrors.push_back(v);
            connectedEdges = getConnectedEdges(G, vWithMirrors);
            removeElements(G, vWithMirrors);
            auto setWithoutV = recursive(G);
            restoreElements(G, vWithMirrors, connectedEdges);
            return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
        }
        break;
    }
    default:
        break;
    }  // no verticle with deg 0,1,2,3 exists after leaving this switch

    v = getMaximumDegreeNode(G);
    if (G.degree(v) >= 6) {
        auto neighborsPlus = getNeighborsPlus(G, v);
        EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
        removeElements(G, neighborsPlus);
        auto setWithV = recursive(G);
        setWithV.push_back(v);
        restoreElements(G, neighborsPlus, connectedEdges);
        auto justV = std::vector<NetworKit::node>{v};
        connectedEdges = getConnectedEdges(G, justV);
        removeElements(G, justV);
        auto setWithoutV = recursive(G);
        restoreElements(G, justV, connectedEdges);

        return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
    }

    std::vector<bool> visited(G.upperNodeIdBound(), false);
    Koala::Traversal::DFSFrom(
        G, *G.nodeRange().begin(),
        [&](auto v) { visited[v] = true; }, [&](auto) { return true; });
    std::vector<NetworKit::node> component, theRest, allVertices;
    G.forNodes([&](NetworKit::node u) {
        if (visited[u]) {
            component.push_back(u);
        } else {
            theRest.push_back(u);
        }
        allVertices.push_back(u);
    });

    if (component.size() != allVertices.size()) {
        std::vector<NetworKit::Edge> allEdges(G.edgeRange().begin(), G.edgeRange().end());

        removeElements(G, theRest);
        auto setComponent = recursive(G);
        removeElements(G, component);
        restoreElements(G, allVertices, allEdges);

        removeElements(G, component);
        auto setTheRest = recursive(G);
        removeElements(G, theRest);
        restoreElements(G, allVertices, allEdges);

        setComponent.insert(setComponent.end(), setTheRest.begin(), setTheRest.end());
        return setComponent;
    }

    bool hasDegree4 = false, hasDegree5 = false;
    G.forNodes([&](NetworKit::node u) {  // all must be 4 or 5
        if (G.degree(u) == 4) {
            hasDegree4 = true;
        } else {
            hasDegree5 = true;
        }
    });

    if (!(hasDegree4 && hasDegree5)) {
        std::vector<NetworKit::node> neighborsPlus = getNeighborsPlus(G, v);
        EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
        removeElements(G, neighborsPlus);
        auto setWithV = recursive(G);
        setWithV.push_back(v);
        restoreElements(G, neighborsPlus, connectedEdges);

        auto vWithMirrors = getMirrors(G, v);
        vWithMirrors.push_back(v);
        connectedEdges = getConnectedEdges(G, vWithMirrors);
        removeElements(G, vWithMirrors);
        auto setWithoutV = recursive(G);
        restoreElements(G, vWithMirrors, connectedEdges);

        return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
    }
    NetworKit::node w;
    for (const auto &[a, b] : G.edgeRange()) {
        if (G.degree(a) != G.degree(b)) {
            if (G.degree(a) == 5) {
                v = a, w = b;
            } else {
                v = b, w = a;
            }
            break;
        }
    }

    auto vNeighborsPlus = getNeighborsPlus(G, v);  // for case 1
    auto vMirrors = getMirrors(G, v);  // for case 2
    auto wNeighborsPlus = getNeighborsPlus(G, w);
    std::set<NetworKit::node> case2TemporarySet(vMirrors.begin(), vMirrors.end());
    case2TemporarySet.insert(wNeighborsPlus.begin(), wNeighborsPlus.end());
    std::vector<NetworKit::node> vMirrorsWNeighborsPlus(
        case2TemporarySet.begin(), case2TemporarySet.end());

    auto vMirrorsPlusW = vMirrors;  // for case 3
    vMirrorsPlusW.push_back(v), vMirrorsPlusW.push_back(w);

    EdgeSet connectedEdgesCase1 = getConnectedEdges(G, vNeighborsPlus);
    EdgeSet connectedEdgesCase2 = getConnectedEdges(G, vMirrorsWNeighborsPlus);
    EdgeSet connectedEdgesCase3 = getConnectedEdges(G, vMirrorsPlusW);

    removeElements(G, vNeighborsPlus);
    auto setCase1 = recursive(G);
    setCase1.push_back(v);
    restoreElements(G, vNeighborsPlus, connectedEdgesCase1);

    removeElements(G, vMirrorsWNeighborsPlus);
    auto setCase2 = recursive(G);
    setCase2.push_back(w);
    restoreElements(G, vMirrorsWNeighborsPlus, connectedEdgesCase2);

    removeElements(G, vMirrorsPlusW);
    auto setCase3 = recursive(G);
    restoreElements(G, vMirrorsPlusW, connectedEdgesCase3);

    if (setCase1.size() >= setCase2.size() && setCase1.size() >= setCase3.size()) {
        return setCase1;
    }
    if (setCase2.size() >= setCase1.size() && setCase2.size() >= setCase3.size()) {
        return setCase2;
    }
    return setCase3;
}

std::vector<NetworKit::node> Mis3IndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }
    auto u = getMinimumDegreeNode(G);
    switch (G.degree(u)) {
    case 0: {
        G.removeNode(u);
        std::vector<NetworKit::node> independentSet = recursive(G);
        independentSet.push_back(u);
        G.restoreNode(u);
        return independentSet;
    }
    case 1: {
        std::vector<NetworKit::node> neighborsPlus = getNeighborsPlus(G, u);
        EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);

        removeElements(G, neighborsPlus);
        auto independentSet = recursive(G);
        independentSet.push_back(u);
        restoreElements(G, neighborsPlus, connectedEdges);
        return independentSet;
    }
    default:
        auto v = getMaximumDegreeNode(G);
        if (G.degree(v) >= 3) {
            auto v = getMaximumDegreeNode(G);
            std::vector<NetworKit::node> neighborsPlus = getNeighborsPlus(G, v);
            EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
            removeElements(G, neighborsPlus);
            auto setWithV = recursive(G);
            setWithV.push_back(v);
            restoreElements(G, neighborsPlus, connectedEdges);

            auto justV = std::vector<NetworKit::node>{v};
            connectedEdges = getConnectedEdges(G, justV);
            removeElements(G, justV);
            auto setWithoutV = recursive(G);
            restoreElements(G, justV, connectedEdges);

            return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
        } else {
            return runIndependentSetDegree2(G);
        }
    }
}

std::vector<NetworKit::node> Mis4IndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }

    auto v = getMaximumDegreeNode(G);
    if (G.degree(v) >= 3) {
        G.forNodes([&](NetworKit::node u) {
            if (G.degree(u) >= 3) {
                v = u;
            }
        });

        auto neighborsPlus = getNeighborsPlus(G, v);
        EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
        removeElements(G, neighborsPlus);
        auto setWithV = recursive(G);
        setWithV.push_back(v);
        restoreElements(G, neighborsPlus, connectedEdges);

        auto justV = std::vector<NetworKit::node>{v};
        connectedEdges = getConnectedEdges(G, justV);
        removeElements(G, justV);
        auto setWithoutV = recursive(G);
        restoreElements(G, justV, connectedEdges);

        return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
    } else {
        return runIndependentSetDegree2(G);
    }
}

std::vector<NetworKit::node> Mis5IndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }

    auto v = getMaximumDegreeNode(G);
    if (G.degree(v) >= 3) {
        auto neighborsPlus = getNeighborsPlus(G, v);
        EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
        removeElements(G, neighborsPlus);
        auto setWithV = recursive(G);
        setWithV.push_back(v);
        restoreElements(G, neighborsPlus, connectedEdges);

        auto justV = std::vector<NetworKit::node>{v};
        connectedEdges = getConnectedEdges(G, justV);
        removeElements(G, justV);
        auto setWithoutV = recursive(G);
        restoreElements(G, justV, connectedEdges);
        return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
    } else {
        return runIndependentSetDegree2(G);
    }
}

std::vector<NetworKit::node> MeasureAndConquerIndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }
    std::vector<bool> visited(G.upperNodeIdBound(), false);
    Koala::Traversal::DFSFrom(
        G, *G.nodeRange().begin(),
        [&](auto v) { visited[v] = true; }, [&](auto) { return true; });
    std::vector<NetworKit::node> component, theRest, allVertices;
    G.forNodes([&](NetworKit::node u) {
        if (visited[u]) {
            component.push_back(u);
        } else {
            theRest.push_back(u);
        }
        allVertices.push_back(u);
    });

    if (component.size() != allVertices.size()) {
        std::vector<NetworKit::Edge> allEdges(G.edgeRange().begin(), G.edgeRange().end());

        removeElements(G, theRest);
        std::vector<NetworKit::node> setComponent = recursive(G);
        removeElements(G, component);
        restoreElements(G, allVertices, allEdges);

        removeElements(G, component);
        std::vector<NetworKit::node> setTheRest = recursive(G);
        removeElements(G, theRest);
        restoreElements(G, allVertices, allEdges);

        setComponent.insert(setComponent.end(), setTheRest.begin(), setTheRest.end());
        return setComponent;
    }

    struct NodeNeighbors {
        NetworKit::node index;
        std::set<NetworKit::node> neighbors;
    };
    std::vector<NodeNeighbors> nodeNeighbors;
    G.forNodes([&](NetworKit::node v) {
        std::vector<NetworKit::node> vec = getNeighborsPlus(G, v);
        nodeNeighbors.push_back({v, std::set<NetworKit::node>(vec.begin(), vec.end())});
    });

    for (auto &nodeV : nodeNeighbors) {
        for (auto &nodeW : nodeNeighbors) {
            if (nodeV.index != nodeW.index) {
                if (std::includes(
                        nodeV.neighbors.begin(), nodeV.neighbors.end(),
                        nodeW.neighbors.begin(), nodeW.neighbors.end())) {
                    std::vector<NetworKit::node> justV = {nodeV.index};
                    EdgeSet connectedEdges = getConnectedEdges(G, justV);
                    removeElements(G, justV);
                    std::vector<NetworKit::node> setWithoutV = recursive(G);
                    restoreElements(G, justV, connectedEdges);
                    return setWithoutV;
                }
            }
        }
    }  // vertices degree 1 don't exist at this point

    // A node v is foldable if N(v) contains no anti-triangles.
    // If none of the conditions above holds, and (3) there is a foldable node v of degree
    // d(v) <= 3, or a foldable node of degree d(v) = 4 with at most three anti-edges in
    // N(v), the algorithm selects one such node v of minimum degree and folds it
    for (auto v : G.nodeRange()) {
        if (G.degree(v) <= 4) {
            std::vector<NetworKit::node> vNeighbors = getNeighbors(G, v);
            EdgeSet inducedEdges = getInducedEdges(G, vNeighbors);
            bool shallFold = false;
            switch (G.degree(v)) {
            case 0: {
                G.removeNode(v);
                std::vector<NetworKit::node> setWithV = recursive(G);
                setWithV.push_back(v);
                G.restoreNode(v);
                return setWithV;
                break;
            }
            case 1: {
                throw std::domain_error("Invalid vertex with degree 1");
            }
            case 2: {
                // this also works: shallFold = true;
                if (inducedEdges.empty()) {
                    auto u1 = vNeighbors[0];
                    auto u2 = vNeighbors[1];
                    auto u12 = u1;
                    std::vector<NetworKit::node> vNeighbors2 = getNeighbors2(G, v);

                    std::vector<NetworKit::node> neighborsPlus = getNeighborsPlus(G, v);
                    EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
                    removeElements(G, neighborsPlus);
                    G.restoreNode(u12);
                    for (auto u : vNeighbors2) {
                        G.addEdge(u12, u);
                    }

                    std::vector<NetworKit::node> resultSet = recursive(G);
                    bool newNodeChosen = false;
                    for (std::size_t i = 0; i < resultSet.size(); ++i) {
                        if (resultSet[i] == u12) {
                            resultSet.push_back(u2);
                            newNodeChosen = true;
                            break;
                        }
                    }
                    if (!newNodeChosen) {
                        resultSet.push_back(v);
                    }

                    G.removeNode(u12);
                    restoreElements(G, neighborsPlus, connectedEdges);
                    return resultSet;
                } else {
                    std::vector<NetworKit::node> neighborsPlus = getNeighborsPlus(G, v);
                    EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
                    removeElements(G, neighborsPlus);
                    std::vector<NetworKit::node> setWithV = recursive(G);
                    setWithV.push_back(v);
                    restoreElements(G, neighborsPlus, connectedEdges);
                    return setWithV;
                }
                break;
            }
            case 3: {
                if (!inducedEdges.empty()) {
                    if (inducedEdges.size() == 1) {  // other cases removed by domination
                        shallFold = true;
                    } else {
                      throw std::domain_error(
                          "Invalid vertex with degree 3 with more than one induced edge");
                    }
                }
                break;
            }
            case 4: {
                if (6 - inducedEdges.size() <= 3) {  // at most 3 anti-edges from K4
                    break;
                }
                if (inducedEdges.size() >= 4) {  // no triangle possible with 4 edges
                    shallFold = true;
                } else if (inducedEdges.size() == 3) {
                    // FOLD <=> no induced vertex has degree 3
                    bool hasDegree3 = false;
                    std::map<NetworKit::node, int> counter;
                    for (auto e : inducedEdges) {
                        ++counter[e.u], ++counter[e.v];
                        if (counter[e.u] == 3 || counter[e.v] == 3) {
                            hasDegree3 = true;
                        }
                    }
                    shallFold = !hasDegree3;
                }
                break;
            }
            default:
                break;
            }

            if (shallFold) {
                struct FoldingNode {
                    NetworKit::node oldU1, oldU2, u12;
                };
                std::vector<FoldingNode> foldingNodes;  // create one for each antiedge
                std::vector<std::set<NetworKit::node>> vNeighborsNeighbors(
                    G.upperNodeIdBound());
                std::set<NetworKit::node> vNeighborsPlusSet(vNeighbors.begin(), vNeighbors.end());
                vNeighborsPlusSet.insert(v);

                for (auto u : vNeighbors) {
                    std::vector<NetworKit::node> uNeighborsVect = getNeighbors(G, u);
                    std::set<NetworKit::node> uNeighborsSet(
                        uNeighborsVect.begin(), uNeighborsVect.end());
                    std::set_difference(
                        uNeighborsSet.begin(), uNeighborsSet.end(),
                        vNeighborsPlusSet.begin(), vNeighborsPlusSet.end(),
                        std::inserter(vNeighborsNeighbors[u], vNeighborsNeighbors[u].end()));
                }

                for (auto u : vNeighbors) {
                    for (auto v : vNeighbors) {
                        if (u < v) {
                            if (!G.hasEdge(u, v)) {
                                foldingNodes.push_back({u, v, NetworKit::none});
                            }
                        }
                    }
                }
                for (std::size_t i = 0; i < foldingNodes.size(); ++i) {
                    foldingNodes[i].u12 = vNeighbors[i];
                }

                std::vector<NetworKit::node> neighborsPlus = getNeighborsPlus(G, v);
                EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
                removeElements(G, neighborsPlus);

                for (auto f : foldingNodes) {
                    G.restoreNode(f.u12);
                    for (auto node : vNeighborsNeighbors[f.oldU1]) {
                        G.addEdge(f.u12, node);
                    }
                    for (auto node : vNeighborsNeighbors[f.oldU2]) {
                        if (!G.hasEdge(f.u12, node)) {
                            G.addEdge(f.u12, node);
                        }
                    }
                }
                for (auto f : foldingNodes) {
                    for (auto g : foldingNodes) {
                        if (f.u12 < g.u12) {
                            G.addEdge(f.u12, g.u12);
                        }
                    }
                }

                std::vector<NetworKit::node> resultSet = recursive(G);
                bool newNodeChosen = false;
                for (std::size_t i = 0; !newNodeChosen && i < resultSet.size(); ++i) {
                    for (auto f : foldingNodes) {
                        if (resultSet[i] == f.u12) {
                            resultSet[i] = f.oldU1;
                            resultSet.push_back(f.oldU2);
                            newNodeChosen = true;
                            break;
                        }
                    }
                }
                if (!newNodeChosen) {
                    resultSet.push_back(v);
                }
                for (auto f : foldingNodes) {
                    G.removeNode(f.u12);
                }
                restoreElements(G, neighborsPlus, connectedEdges);
                return resultSet;
            }
        }
    }

    auto v = getMaximumDegreeNode(G);
    auto neighborsPlus = getNeighborsPlus(G, v);
    EdgeSet connectedEdges = getConnectedEdges(G, neighborsPlus);
    removeElements(G, neighborsPlus);
    auto setWithV = recursive(G);
    setWithV.push_back(v);
    restoreElements(G, neighborsPlus, connectedEdges);

    auto vWithMirrors = getMirrors(G, v);
    vWithMirrors.push_back(v);
    connectedEdges = getConnectedEdges(G, vWithMirrors);
    removeElements(G, vWithMirrors);
    auto setWithoutV = recursive(G);
    restoreElements(G, vWithMirrors, connectedEdges);

    return setWithV.size() > setWithoutV.size() ? setWithV : setWithoutV;
}

}  // namespace Koala
