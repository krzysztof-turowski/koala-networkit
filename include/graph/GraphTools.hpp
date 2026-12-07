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

/** Throw if the graph uses directed storage. */
void assureUndirectedGraph(const NetworKit::Graph&);

/** Throw std::runtime_error for directed storage, self-loops, or parallel edges. */
void ensureSimpleUndirectedGraph(const NetworKit::Graph &G);

/** Convert the graph to directed storage if necessary. */
void ensureDirectedGraph(NetworKit::Graph&);

/** Return whether the edge range contains a duplicate edge. */
bool hasMultiEdges(const NetworKit::Graph&);

/** Return the undirected complement on the same live vertex identifiers. */
NetworKit::Graph toComplement(const NetworKit::Graph&);

/** Return an undirected graph, combining arcs on the same unordered vertex pair. */
NetworKit::Graph convertDirectedGraphToUndirected(const NetworKit::Graph&, bool weighted = false);

/** Return a directed graph with both orientations of each edge. */
NetworKit::Graph convertUndirectedGraphToDirected(const NetworKit::Graph&, bool weighted = false);

/** Return whether the graph has exactly one connected component. */
bool isConnected(const NetworKit::Graph&);

/** Return a copy with consecutive components joined by an edge. */
NetworKit::Graph makeConnected(const NetworKit::Graph&);

/** Return the components of the complement induced by the supplied vertices. */
std::vector<std::vector<NetworKit::node>> complementComponents(
    const NetworKit::Graph&, const std::vector<NetworKit::node>&);

/** Return whether every edge has a distinct nonnegative integer weight. */
bool hasDistinctIntegerWeights(const NetworKit::Graph&);

/** Return a weighted copy with distinct random integer weights from 1 to max_weight. */
NetworKit::Graph makeDistinctIntegerWeights(const NetworKit::Graph&, NetworKit::edgeweight);

/** Print the supplied graph. */
void printGraph(const NetworKit::Graph&);

}  // namespace GraphTools

}  // namespace Koala
