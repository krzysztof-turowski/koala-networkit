/*
 * ExactRecursiveIndependentSet.cpp
 *
 *  Created on: 26.08.2023
 *      Author: Artur Salawa
 */

#include "independent_set/IndependentSet.hpp"

#include <algorithm>
#include <cstddef>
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
    int selected_to_set = -1;
    std::vector<NetworKit::node> largest_set;
    for (auto u : getNeighborsPlus(G, getMinimumDegreeNode(G))) {
        auto neighbors_plus = getNeighborsPlus(G, u);
        EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
        removeElements(G, neighbors_plus);
        auto best_with_u = recursive(G);
        if (best_with_u.size() >= largest_set.size()) {
            largest_set = best_with_u;
            selected_to_set = u;
        }
        restoreElements(G, neighbors_plus, connected_edges);
    }
    largest_set.push_back(selected_to_set);
    return largest_set;
}

std::vector<NetworKit::node> Mis2IndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }

    auto v = getMinimumDegreeNode(G);
    switch (G.degree(v)) {
    case 0:
    case 1: {
        auto neighbors_plus = getNeighborsPlus(G, v);
        EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);

        removeElements(G, neighbors_plus);
        auto independent_set = recursive(G);
        independent_set.push_back(v);
        restoreElements(G, neighbors_plus, connected_edges);
        return independent_set;
    }
    case 2: {
        auto u1 = G.getIthNeighbor(v, 0), u2 = G.getIthNeighbor(v, 1);
        if (G.hasEdge(u1, u2)) {
            auto neighbors_plus = getNeighborsPlus(G, v);
            EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);

            removeElements(G, neighbors_plus);
            auto independent_set = recursive(G);
            independent_set.push_back(v);
            restoreElements(G, neighbors_plus, connected_edges);
            return independent_set;
        } else {
            auto neighbors2 = getNeighbors2(G, v);
            if (neighbors2.size() == 1) {  // book adds second branch but IMO it is obsolete
                NetworKit::node w = *neighbors2.begin();
                std::vector<NetworKit::node> nodes_to_be_removed{v, u1, u2, w};
                EdgeSet connected_edges = getConnectedEdges(G, nodes_to_be_removed);
                removeElements(G, nodes_to_be_removed);
                auto independent_set = recursive(G);
                independent_set.push_back(u1), independent_set.push_back(u2);
                restoreElements(G, nodes_to_be_removed, connected_edges);
                return independent_set;
            } else {
                auto neighbors_plus = getNeighborsPlus(G, v);
                EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
                removeElements(G, neighbors_plus);
                auto set_with_v = recursive(G);
                set_with_v.push_back(v);
                restoreElements(G, neighbors_plus, connected_edges);
                auto v_with_mirrors = getMirrors(G, v);
                v_with_mirrors.push_back(v);
                connected_edges = getConnectedEdges(G, v_with_mirrors);
                removeElements(G, v_with_mirrors);
                auto set_without_v = recursive(G);
                restoreElements(G, v_with_mirrors, connected_edges);

                return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
            }
        }
        break;
    }
    case 3: {
        auto u1 = G.getIthNeighbor(v, 0);
        auto u2 = G.getIthNeighbor(v, 1);
        auto u3 = G.getIthNeighbor(v, 2);
        if (!G.hasEdge(u1, u2) && !G.hasEdge(u2, u3) && !G.hasEdge(u1, u3)) {
            std::vector<NetworKit::node> v_mirrors = getMirrors(G, v);
            if (!v_mirrors.empty()) {
                std::vector<NetworKit::node> neighbors_plus{v, u1, u2, u3};
                EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
                removeElements(G, neighbors_plus);
                auto set_with_v = recursive(G);
                set_with_v.push_back(v);
                restoreElements(G, neighbors_plus, connected_edges);

                auto v_with_mirrors = getMirrors(G, v);
                v_with_mirrors.push_back(v);
                connected_edges = getConnectedEdges(G, v_with_mirrors);
                removeElements(G, v_with_mirrors);
                auto set_without_v = recursive(G);
                restoreElements(G, v_with_mirrors, connected_edges);

                return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
            } else {
                std::vector<NetworKit::node> v_neighbors_plus = {v, u1, u2, u3};
                G.removeNode(v);
                auto u1_neighbors_plus = getNeighborsPlus(G, u1);  // without v
                auto u2_neighbors_plus = getNeighborsPlus(G, u2);  // without v
                auto u3_neighbors_plus = getNeighborsPlus(G, u3);  // without v
                G.restoreNode(v);
                G.addEdge(v, u1), G.addEdge(v, u2), G.addEdge(v, u3);

                auto del_vertices_case1 = v_neighbors_plus;
                auto del_vertices_case2 = std::vector<NetworKit::node>{v};
                del_vertices_case2.insert(
                    del_vertices_case2.end(), u1_neighbors_plus.begin(), u1_neighbors_plus.end());
                del_vertices_case2.insert(
                    del_vertices_case2.end(), u2_neighbors_plus.begin(), u2_neighbors_plus.end());
                std::vector<NetworKit::node> del_vertices_case3 = {v, u2};
                del_vertices_case3.insert(
                    del_vertices_case3.end(), u1_neighbors_plus.begin(), u1_neighbors_plus.end());
                del_vertices_case3.insert(
                    del_vertices_case3.end(), u3_neighbors_plus.begin(), u3_neighbors_plus.end());
                std::vector<NetworKit::node> del_vertices_case4 = {v, u1};
                del_vertices_case4.insert(
                    del_vertices_case4.end(), u2_neighbors_plus.begin(), u2_neighbors_plus.end());
                del_vertices_case4.insert(
                    del_vertices_case4.end(), u3_neighbors_plus.begin(), u3_neighbors_plus.end());

                EdgeSet connected_edges_case1 = getConnectedEdges(G, del_vertices_case1);
                EdgeSet connected_edges_case2 = getConnectedEdges(G, del_vertices_case2);
                EdgeSet connected_edges_case3 = getConnectedEdges(G, del_vertices_case3);
                EdgeSet connected_edges_case4 = getConnectedEdges(G, del_vertices_case4);

                removeElements(G, del_vertices_case1);
                auto set_case1 = recursive(G);
                set_case1.push_back(v);
                restoreElements(G, del_vertices_case1, connected_edges_case1);

                removeElements(G, del_vertices_case2);
                auto set_case2 = recursive(G);
                set_case2.push_back(u1), set_case2.push_back(u2);
                restoreElements(G, del_vertices_case2, connected_edges_case2);

                removeElements(G, del_vertices_case3);
                auto set_case3 = recursive(G);
                set_case3.push_back(u1), set_case3.push_back(u3);
                restoreElements(G, del_vertices_case3, connected_edges_case3);

                removeElements(G, del_vertices_case4);
                auto set_case4 = recursive(G);
                set_case4.push_back(u2), set_case4.push_back(u3);
                restoreElements(G, del_vertices_case4, connected_edges_case4);

                std::vector<std::vector<NetworKit::node>> solutions{
                    set_case1, set_case2, set_case3, set_case4};
                return *std::max_element(
                    solutions.begin(), solutions.end(),
                    [](std::vector<NetworKit::node> a, std::vector<NetworKit::node> b) {
                        return a.size() < b.size();
                    });
            }
        } else if (G.hasEdge(u1, u2) && G.hasEdge(u2, u3) && G.hasEdge(u1, u3)) {
            auto neighbors_plus = getNeighborsPlus(G, v);
            EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
            removeElements(G, neighbors_plus);
            std::vector<NetworKit::node> set_with_v = recursive(G);
            set_with_v.push_back(v);
            restoreElements(G, neighbors_plus, connected_edges);
            return set_with_v;
        } else {  // G[{u1,u2,u3}] has 1 or 2 edges
            auto neighbors_plus = getNeighborsPlus(G, v);
            EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
            removeElements(G, neighbors_plus);
            auto set_with_v = recursive(G);
            set_with_v.push_back(v);
            restoreElements(G, neighbors_plus, connected_edges);
            auto v_with_mirrors = getMirrors(G, v);
            v_with_mirrors.push_back(v);
            connected_edges = getConnectedEdges(G, v_with_mirrors);
            removeElements(G, v_with_mirrors);
            auto set_without_v = recursive(G);
            restoreElements(G, v_with_mirrors, connected_edges);
            return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
        }
        break;
    }
    default:
        break;
    }  // no verticle with deg 0,1,2,3 exists after leaving this switch

    v = getMaximumDegreeNode(G);
    if (G.degree(v) >= 6) {
        auto neighbors_plus = getNeighborsPlus(G, v);
        EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
        removeElements(G, neighbors_plus);
        auto set_with_v = recursive(G);
        set_with_v.push_back(v);
        restoreElements(G, neighbors_plus, connected_edges);
        auto just_v = std::vector<NetworKit::node>{v};
        connected_edges = getConnectedEdges(G, just_v);
        removeElements(G, just_v);
        auto set_without_v = recursive(G);
        restoreElements(G, just_v, connected_edges);

        return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
    }

    std::vector<bool> visited(G.upperNodeIdBound(), false);
    Koala::Traversal::DFSFrom(
        G, *G.nodeRange().begin(), [&](auto v) { visited[v] = true; }, [&](auto) { return true; });
    std::vector<NetworKit::node> component, the_rest, all_vertices;
    G.forNodes(
        [&](NetworKit::node u) {
            if (visited[u]) {
                component.push_back(u);
            } else {
                the_rest.push_back(u);
            }
            all_vertices.push_back(u);
        });

    if (component.size() != all_vertices.size()) {
        std::vector<NetworKit::Edge> all_edges(G.edgeRange().begin(), G.edgeRange().end());

        removeElements(G, the_rest);
        auto set_component = recursive(G);
        removeElements(G, component);
        restoreElements(G, all_vertices, all_edges);

        removeElements(G, component);
        auto set_the_rest = recursive(G);
        removeElements(G, the_rest);
        restoreElements(G, all_vertices, all_edges);

        set_component.insert(set_component.end(), set_the_rest.begin(), set_the_rest.end());
        return set_component;
    }

    bool has_degree4 = false, has_degree5 = false;
    G.forNodes(
        [&](NetworKit::node u) {  // all must be 4 or 5
            if (G.degree(u) == 4) {
                has_degree4 = true;
            } else {
                has_degree5 = true;
            }
        });

    if (!(has_degree4 && has_degree5)) {
        std::vector<NetworKit::node> neighbors_plus = getNeighborsPlus(G, v);
        EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
        removeElements(G, neighbors_plus);
        auto set_with_v = recursive(G);
        set_with_v.push_back(v);
        restoreElements(G, neighbors_plus, connected_edges);

        auto v_with_mirrors = getMirrors(G, v);
        v_with_mirrors.push_back(v);
        connected_edges = getConnectedEdges(G, v_with_mirrors);
        removeElements(G, v_with_mirrors);
        auto set_without_v = recursive(G);
        restoreElements(G, v_with_mirrors, connected_edges);

        return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
    }
    NetworKit::node w;
    for (const auto& [a, b] : G.edgeRange()) {
        if (G.degree(a) != G.degree(b)) {
            if (G.degree(a) == 5) {
                v = a, w = b;
            } else {
                v = b, w = a;
            }
            break;
        }
    }

    auto v_neighbors_plus = getNeighborsPlus(G, v);  // for case 1
    auto v_mirrors = getMirrors(G, v);               // for case 2
    auto w_neighbors_plus = getNeighborsPlus(G, w);
    std::set<NetworKit::node> case2_temporary_set(v_mirrors.begin(), v_mirrors.end());
    case2_temporary_set.insert(w_neighbors_plus.begin(), w_neighbors_plus.end());
    std::vector<NetworKit::node> v_mirrors_wneighbors_plus(
        case2_temporary_set.begin(), case2_temporary_set.end());

    auto v_mirrors_plus_w = v_mirrors;  // for case 3
    v_mirrors_plus_w.push_back(v), v_mirrors_plus_w.push_back(w);

    EdgeSet connected_edges_case1 = getConnectedEdges(G, v_neighbors_plus);
    EdgeSet connected_edges_case2 = getConnectedEdges(G, v_mirrors_wneighbors_plus);
    EdgeSet connected_edges_case3 = getConnectedEdges(G, v_mirrors_plus_w);

    removeElements(G, v_neighbors_plus);
    auto set_case1 = recursive(G);
    set_case1.push_back(v);
    restoreElements(G, v_neighbors_plus, connected_edges_case1);

    removeElements(G, v_mirrors_wneighbors_plus);
    auto set_case2 = recursive(G);
    set_case2.push_back(w);
    restoreElements(G, v_mirrors_wneighbors_plus, connected_edges_case2);

    removeElements(G, v_mirrors_plus_w);
    auto set_case3 = recursive(G);
    restoreElements(G, v_mirrors_plus_w, connected_edges_case3);

    if (set_case1.size() >= set_case2.size() && set_case1.size() >= set_case3.size()) {
        return set_case1;
    }
    if (set_case2.size() >= set_case1.size() && set_case2.size() >= set_case3.size()) {
        return set_case2;
    }
    return set_case3;
}

std::vector<NetworKit::node> Mis3IndependentSet::recursive(NetworKit::Graph &G) {
    if (G.isEmpty()) {
        return {};
    }
    auto u = getMinimumDegreeNode(G);
    switch (G.degree(u)) {
    case 0: {
        G.removeNode(u);
        std::vector<NetworKit::node> independent_set = recursive(G);
        independent_set.push_back(u);
        G.restoreNode(u);
        return independent_set;
    }
    case 1: {
        std::vector<NetworKit::node> neighbors_plus = getNeighborsPlus(G, u);
        EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);

        removeElements(G, neighbors_plus);
        auto independent_set = recursive(G);
        independent_set.push_back(u);
        restoreElements(G, neighbors_plus, connected_edges);
        return independent_set;
    }
    default:
        auto v = getMaximumDegreeNode(G);
        if (G.degree(v) >= 3) {
            auto v = getMaximumDegreeNode(G);
            std::vector<NetworKit::node> neighbors_plus = getNeighborsPlus(G, v);
            EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
            removeElements(G, neighbors_plus);
            auto set_with_v = recursive(G);
            set_with_v.push_back(v);
            restoreElements(G, neighbors_plus, connected_edges);

            auto just_v = std::vector<NetworKit::node>{v};
            connected_edges = getConnectedEdges(G, just_v);
            removeElements(G, just_v);
            auto set_without_v = recursive(G);
            restoreElements(G, just_v, connected_edges);

            return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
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
        G.forNodes(
            [&](NetworKit::node u) {
                if (G.degree(u) >= 3) {
                    v = u;
                }
            });

        auto neighbors_plus = getNeighborsPlus(G, v);
        EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
        removeElements(G, neighbors_plus);
        auto set_with_v = recursive(G);
        set_with_v.push_back(v);
        restoreElements(G, neighbors_plus, connected_edges);

        auto just_v = std::vector<NetworKit::node>{v};
        connected_edges = getConnectedEdges(G, just_v);
        removeElements(G, just_v);
        auto set_without_v = recursive(G);
        restoreElements(G, just_v, connected_edges);

        return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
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
        auto neighbors_plus = getNeighborsPlus(G, v);
        EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
        removeElements(G, neighbors_plus);
        auto set_with_v = recursive(G);
        set_with_v.push_back(v);
        restoreElements(G, neighbors_plus, connected_edges);

        auto just_v = std::vector<NetworKit::node>{v};
        connected_edges = getConnectedEdges(G, just_v);
        removeElements(G, just_v);
        auto set_without_v = recursive(G);
        restoreElements(G, just_v, connected_edges);
        return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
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
        G, *G.nodeRange().begin(), [&](auto v) { visited[v] = true; }, [&](auto) { return true; });
    std::vector<NetworKit::node> component, the_rest, all_vertices;
    G.forNodes(
        [&](NetworKit::node u) {
            if (visited[u]) {
                component.push_back(u);
            } else {
                the_rest.push_back(u);
            }
            all_vertices.push_back(u);
        });

    if (component.size() != all_vertices.size()) {
        std::vector<NetworKit::Edge> all_edges(G.edgeRange().begin(), G.edgeRange().end());

        removeElements(G, the_rest);
        std::vector<NetworKit::node> set_component = recursive(G);
        removeElements(G, component);
        restoreElements(G, all_vertices, all_edges);

        removeElements(G, component);
        std::vector<NetworKit::node> set_the_rest = recursive(G);
        removeElements(G, the_rest);
        restoreElements(G, all_vertices, all_edges);

        set_component.insert(set_component.end(), set_the_rest.begin(), set_the_rest.end());
        return set_component;
    }

    struct NodeNeighbors {
        NetworKit::node index;
        std::set<NetworKit::node> neighbors;
    };
    std::vector<NodeNeighbors> node_neighbors;
    G.forNodes(
        [&](NetworKit::node v) {
            std::vector<NetworKit::node> vec = getNeighborsPlus(G, v);
            node_neighbors.push_back({v, std::set<NetworKit::node>(vec.begin(), vec.end())});
        });

    for (auto& node_v : node_neighbors) {
        for (auto& node_w : node_neighbors) {
            if (node_v.index != node_w.index) {
                if (std::includes(
                        node_v.neighbors.begin(), node_v.neighbors.end(), node_w.neighbors.begin(),
                        node_w.neighbors.end())) {
                    std::vector<NetworKit::node> just_v = {node_v.index};
                    EdgeSet connected_edges = getConnectedEdges(G, just_v);
                    removeElements(G, just_v);
                    std::vector<NetworKit::node> set_without_v = recursive(G);
                    restoreElements(G, just_v, connected_edges);
                    return set_without_v;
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
            std::vector<NetworKit::node> v_neighbors = getNeighbors(G, v);
            EdgeSet induced_edges = getInducedEdges(G, v_neighbors);
            bool shall_fold = false;
            switch (G.degree(v)) {
            case 0: {
                G.removeNode(v);
                std::vector<NetworKit::node> set_with_v = recursive(G);
                set_with_v.push_back(v);
                G.restoreNode(v);
                return set_with_v;
                break;
            }
            case 1: {
                throw std::domain_error("Invalid vertex with degree 1");
            }
            case 2: {
                // this also works: shall_fold = true;
                if (induced_edges.empty()) {
                    auto u1 = v_neighbors[0];
                    auto u2 = v_neighbors[1];
                    auto u12 = u1;
                    std::vector<NetworKit::node> v_neighbors2 = getNeighbors2(G, v);

                    std::vector<NetworKit::node> neighbors_plus = getNeighborsPlus(G, v);
                    EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
                    removeElements(G, neighbors_plus);
                    G.restoreNode(u12);
                    for (auto u : v_neighbors2) {
                        G.addEdge(u12, u);
                    }

                    std::vector<NetworKit::node> result_set = recursive(G);
                    bool new_node_chosen = false;
                    for (std::size_t i = 0; i < result_set.size(); ++i) {
                        if (result_set[i] == u12) {
                            result_set.push_back(u2);
                            new_node_chosen = true;
                            break;
                        }
                    }
                    if (!new_node_chosen) {
                        result_set.push_back(v);
                    }

                    G.removeNode(u12);
                    restoreElements(G, neighbors_plus, connected_edges);
                    return result_set;
                } else {
                    std::vector<NetworKit::node> neighbors_plus = getNeighborsPlus(G, v);
                    EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
                    removeElements(G, neighbors_plus);
                    std::vector<NetworKit::node> set_with_v = recursive(G);
                    set_with_v.push_back(v);
                    restoreElements(G, neighbors_plus, connected_edges);
                    return set_with_v;
                }
                break;
            }
            case 3: {
                if (!induced_edges.empty()) {
                    if (induced_edges.size() == 1) {  // other cases removed by domination
                        shall_fold = true;
                    } else {
                        throw std::domain_error(
                            "Invalid vertex with degree 3 with more than one induced edge");
                    }
                }
                break;
            }
            case 4: {
                if (6 - induced_edges.size() <= 3) {  // at most 3 anti-edges from K4
                    break;
                }
                if (induced_edges.size() >= 4) {  // no triangle possible with 4 edges
                    shall_fold = true;
                } else if (induced_edges.size() == 3) {
                    // FOLD <=> no induced vertex has degree 3
                    bool has_degree3 = false;
                    std::map<NetworKit::node, int> counter;
                    for (auto e : induced_edges) {
                        ++counter[e.u], ++counter[e.v];
                        if (counter[e.u] == 3 || counter[e.v] == 3) {
                            has_degree3 = true;
                        }
                    }
                    shall_fold = !has_degree3;
                }
                break;
            }
            default:
                break;
            }

            if (shall_fold) {
                struct FoldingNode {
                    NetworKit::node old_u1, old_u2, u12;
                };
                std::vector<FoldingNode> folding_nodes;  // create one for each antiedge
                std::vector<std::set<NetworKit::node>> v_neighbors_neighbors(G.upperNodeIdBound());
                std::set<NetworKit::node> v_neighbors_plus_set(
                    v_neighbors.begin(), v_neighbors.end());
                v_neighbors_plus_set.insert(v);

                for (auto u : v_neighbors) {
                    std::vector<NetworKit::node> u_neighbors_vect = getNeighbors(G, u);
                    std::set<NetworKit::node> u_neighbors_set(
                        u_neighbors_vect.begin(), u_neighbors_vect.end());
                    std::set_difference(
                        u_neighbors_set.begin(), u_neighbors_set.end(),
                        v_neighbors_plus_set.begin(), v_neighbors_plus_set.end(),
                        std::inserter(v_neighbors_neighbors[u], v_neighbors_neighbors[u].end()));
                }

                for (auto u : v_neighbors) {
                    for (auto v : v_neighbors) {
                        if (u < v) {
                            if (!G.hasEdge(u, v)) {
                                folding_nodes.push_back({u, v, NetworKit::none});
                            }
                        }
                    }
                }
                for (std::size_t i = 0; i < folding_nodes.size(); ++i) {
                    folding_nodes[i].u12 = v_neighbors[i];
                }

                std::vector<NetworKit::node> neighbors_plus = getNeighborsPlus(G, v);
                EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
                removeElements(G, neighbors_plus);

                for (auto f : folding_nodes) {
                    G.restoreNode(f.u12);
                    for (auto node : v_neighbors_neighbors[f.old_u1]) {
                        G.addEdge(f.u12, node);
                    }
                    for (auto node : v_neighbors_neighbors[f.old_u2]) {
                        if (!G.hasEdge(f.u12, node)) {
                            G.addEdge(f.u12, node);
                        }
                    }
                }
                for (auto f : folding_nodes) {
                    for (auto g : folding_nodes) {
                        if (f.u12 < g.u12) {
                            G.addEdge(f.u12, g.u12);
                        }
                    }
                }

                std::vector<NetworKit::node> result_set = recursive(G);
                bool new_node_chosen = false;
                for (std::size_t i = 0; !new_node_chosen && i < result_set.size(); ++i) {
                    for (auto f : folding_nodes) {
                        if (result_set[i] == f.u12) {
                            result_set[i] = f.old_u1;
                            result_set.push_back(f.old_u2);
                            new_node_chosen = true;
                            break;
                        }
                    }
                }
                if (!new_node_chosen) {
                    result_set.push_back(v);
                }
                for (auto f : folding_nodes) {
                    G.removeNode(f.u12);
                }
                restoreElements(G, neighbors_plus, connected_edges);
                return result_set;
            }
        }
    }

    auto v = getMaximumDegreeNode(G);
    auto neighbors_plus = getNeighborsPlus(G, v);
    EdgeSet connected_edges = getConnectedEdges(G, neighbors_plus);
    removeElements(G, neighbors_plus);
    auto set_with_v = recursive(G);
    set_with_v.push_back(v);
    restoreElements(G, neighbors_plus, connected_edges);

    auto v_with_mirrors = getMirrors(G, v);
    v_with_mirrors.push_back(v);
    connected_edges = getConnectedEdges(G, v_with_mirrors);
    removeElements(G, v_with_mirrors);
    auto set_without_v = recursive(G);
    restoreElements(G, v_with_mirrors, connected_edges);

    return set_with_v.size() > set_without_v.size() ? set_with_v : set_without_v;
}

}  // namespace Koala
