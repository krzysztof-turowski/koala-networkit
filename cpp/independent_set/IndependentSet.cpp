/*
 * IndependentSet.cpp
 *
 *  Created on: 30.12.2022
 *      Author: Artur Salawa
 */

#include "independent_set/IndependentSet.hpp"

#include <algorithm>
#include <bitset>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <set>
#include <vector>

namespace Koala {

IndependentSet::IndependentSet(const NetworKit::Graph &graph) : graph(graph) {}

const std::vector<NetworKit::node>& IndependentSet::getIndependentSet() const {
    assureFinished();
    return independentSet;
}

void IndependentSet::check() const {
    assureFinished();
    std::set<NetworKit::node> independent_set_lookup(independentSet.begin(), independentSet.end());
    graph.forEdges(
        [&](NetworKit::node u, NetworKit::node v) {
            assert(!(independent_set_lookup.contains(u) && independent_set_lookup.contains(v)));
        });
}

bool IndependentSet::edgeComparator(const NetworKit::Edge &a, const NetworKit::Edge &b) {
    return a.u < b.u || (a.u == b.u && a.v < b.v);
}

void BruteForceIndependentSet::run() {
    hasRun = false;
    independentSet.clear();
    std::vector<bool> test_set(graph.numberOfNodes(), false);
    std::size_t best = 0;
    for (uint64_t binary = 1, max = (1 << graph.numberOfNodes()); binary != max; ++binary) {
        std::bitset<8 * sizeof(uint64_t)> test_set(binary);
        std::size_t test_set_size = test_set.count();
        if (test_set_size <= best) {
            continue;
        }
        bool illegal_edge = false;
        for (const auto& [u, v] : graph.edgeRange()) {
            if (test_set[u] && test_set[v]) {
                illegal_edge = true;
                break;
            }
        }
        if (!illegal_edge) {
            independentSet.clear();
            for (std::size_t i = 0; i < test_set.size(); ++i) {
                if (test_set[i]) {
                    independentSet.push_back(i);
                }
            }
            best = test_set_size;
        }
    }
    hasRun = true;
}

NetworKit::node RecursiveIndependentSet::getMinimumDegreeNode(const NetworKit::Graph &G) {
    assert(!G.isEmpty());
    return *std::min_element(
        G.nodeRange().begin(), G.nodeRange().end(),
        [&](NetworKit::node v, NetworKit::node u) { return G.degree(v) < G.degree(u); });
}

NetworKit::node RecursiveIndependentSet::getMaximumDegreeNode(const NetworKit::Graph &G) {
    assert(!G.isEmpty());
    return *std::max_element(
        G.nodeRange().begin(), G.nodeRange().end(),
        [&](NetworKit::node v, NetworKit::node u) { return G.degree(v) < G.degree(u); });
}

std::vector<NetworKit::node> RecursiveIndependentSet::getNeighbors(
    const NetworKit::Graph &G, NetworKit::node v) {
    return std::vector<NetworKit::node>(G.neighborRange(v).begin(), G.neighborRange(v).end());
}

std::vector<NetworKit::node> RecursiveIndependentSet::getNeighborsPlus(
    const NetworKit::Graph &G, NetworKit::node v) {
    std::vector<NetworKit::node> neighbors_plus = getNeighbors(G, v);
    neighbors_plus.push_back(v);
    return neighbors_plus;
}

std::vector<NetworKit::node> RecursiveIndependentSet::getNeighbors2(
    const NetworKit::Graph &G, NetworKit::node v) {
    std::vector<NetworKit::node> neighbors = getNeighbors(G, v), visited_nodes;
    for (auto n : neighbors) {
        G.forNeighborsOf(n, [&](NetworKit::node n2) { visited_nodes.push_back(n2); });
    }
    std::vector<bool> visited_on_graph(G.upperNodeIdBound());
    visited_on_graph[v] = true;
    for (auto x : neighbors) {
        visited_on_graph[x] = true;
    }
    std::vector<NetworKit::node> neighbors2;
    for (auto x : visited_nodes) {
        if (!visited_on_graph[x]) {
            visited_on_graph[x] = true;
            neighbors2.push_back(x);
        }
    }
    return neighbors2;
}

RecursiveIndependentSet::EdgeSet RecursiveIndependentSet::getConnectedEdges(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes) {
    EdgeSet connected_edges(edgeComparator);
    for (auto u : nodes) {
        G.forNeighborsOf(
            u, [&](NetworKit::node v) { connected_edges.insert(NetworKit::Edge(u, v, true)); });
    }
    return connected_edges;
}

RecursiveIndependentSet::EdgeSet RecursiveIndependentSet::getInducedEdges(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes) {
    EdgeSet connected_edges(edgeComparator);
    std::set<NetworKit::node> node_set(nodes.begin(), nodes.end());
    for (auto u : nodes) {
        G.forNeighborsOf(
            u, [&](NetworKit::node v) {
                if (node_set.contains(v)) {
                    connected_edges.insert(NetworKit::Edge(u, v, true));
                }
            });
    }
    return connected_edges;
}

std::vector<NetworKit::node> RecursiveIndependentSet::getMirrors(
    const NetworKit::Graph &G, NetworKit::node v) {
    std::vector<NetworKit::node> mirrors, neighbors_v = getNeighbors(G, v);
    for (auto w : getNeighbors2(G, v)) {
        std::vector<NetworKit::node> neighbors_w = getNeighbors(G, w);
        std::set<NetworKit::node> potential_clique(neighbors_v.begin(), neighbors_v.end());
        for (auto node : neighbors_w) {
            potential_clique.erase(node);
        }
        bool clique = true;
        for (auto a : potential_clique) {
            for (auto b : potential_clique) {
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

void RecursiveIndependentSet::removeElements(
    NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes) {
    for (auto v : nodes) {
        G.removeNode(v);
    }
}

std::vector<NetworKit::node> RecursiveIndependentSet::runIndependentSetDegree2(
    const NetworKit::Graph &G) {
    NetworKit::Graph graph_deg2(G);
    std::vector<NetworKit::node> independent_set;
    auto solve_path = [&](NetworKit::node u) {  // u -> v -> w
        while (graph_deg2.hasNode(u) && graph_deg2.degree(u) <= 1) {
            if (graph_deg2.degree(u) == 0) {
                independent_set.push_back(u);
                graph_deg2.removeNode(u);
                break;
            }
            independent_set.push_back(u);
            auto v = graph_deg2.getIthNeighbor(u, 0);
            graph_deg2.removeNode(u);
            if (graph_deg2.degree(v) == 1) {
                auto w = graph_deg2.getIthNeighbor(v, 0);
                u = w;
            }
            graph_deg2.removeNode(v);
        }
    };
    graph_deg2.forNodes([&](NetworKit::node u) { solve_path(u); });
    graph_deg2.forNodes(
        [&](NetworKit::node u) {  // t <- u -> v -> w
            if (graph_deg2.degree(u) == 2) {
                independent_set.push_back(u);
                auto t = graph_deg2.getIthNeighbor(u, 0);
                graph_deg2.removeNode(t);
                auto v = graph_deg2.getIthNeighbor(u, 0);
                graph_deg2.removeNode(u);
                if (graph_deg2.degree(v) > 0) {
                    auto w = graph_deg2.getIthNeighbor(v, 0);
                    graph_deg2.removeNode(v);
                    solve_path(w);
                } else {
                    graph_deg2.removeNode(v);
                }
            }
        });
    return independent_set;
}

} /* namespace Koala */
