/*
 * GraphTools.hpp
 *
 *  Created on: 12.11.2021
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#pragma once

#include <stdexcept>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

namespace GraphTools {

/**
 * Check that the supplied graph uses undirected storage.
 *
 * @throws std::runtime_error for a directed graph.
 */
void assureUndirectedGraph(const NetworKit::Graph&);

/**
 * Check that the graph is undirected, loopless, and has no repeated neighbor.
 *
 * @param G Input graph to inspect.
 * @throws std::runtime_error if any condition fails.
 */
void ensureSimpleUndirectedGraph(const NetworKit::Graph &G);

/**
 * Convert the graph to directed storage if necessary.
 */
void ensureDirectedGraph(NetworKit::Graph&);

/**
 * @return Whether an edge occurs more than once in the supplied graph's edge range.
 */
bool hasMultiEdges(const NetworKit::Graph&);

/**
 * @return The unweighted undirected complement on the same live vertex IDs.
 */
NetworKit::Graph toComplement(const NetworKit::Graph&);

/**
 * Combine arcs on each unordered pair of vertices.
 *
 * @param weighted Sum arc weights in the result when true.
 * @return An undirected graph with the same live vertex IDs.
 */
NetworKit::Graph convertDirectedGraphToUndirected(const NetworKit::Graph&, bool weighted = false);

/**
 * Insert both orientations of every undirected edge.
 *
 * @param weighted Retain edge weights when true.
 * @return A directed graph with the same live vertex IDs.
 */
NetworKit::Graph convertUndirectedGraphToDirected(const NetworKit::Graph&, bool weighted = false);

/**
 * @return Whether the supplied undirected graph has exactly one connected component.
 */
bool isConnected(const NetworKit::Graph&);

/**
 * @return A copy of the supplied undirected graph with one edge from its first component
 *         to each other component.
 */
NetworKit::Graph makeConnected(const NetworKit::Graph&);

/**
 * Find connected components in the complement of the subgraph induced by the supplied
 * distinct live vertices of an undirected graph.
 *
 * @return The components as lists of original vertex IDs.
 */
std::vector<std::vector<NetworKit::node>> complementComponents(
    const NetworKit::Graph&, const std::vector<NetworKit::node>&);

/**
 * @return Whether all edge weights are distinct nonnegative integers.
 */
bool hasDistinctIntegerWeights(const NetworKit::Graph&);

/**
 * Assign random distinct positive integer weights up to the supplied upper bound.
 *
 * @return A weighted copy of the graph.
 * @throws std::runtime_error if there are more edges than available weights.
 */
NetworKit::Graph makeDistinctIntegerWeights(const NetworKit::Graph&, NetworKit::edgeweight);

/**
 * Print the supplied graph.
 */
void printGraph(const NetworKit::Graph&);

}  // namespace GraphTools

}  // namespace Koala
