#pragma once

#include <algorithm>
#include <unordered_map>
#include <utility>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

namespace PlanarGraphTools {

using Dart = NetworKit::index;
using Walk = std::vector<Dart>;
inline constexpr Dart noDart = NetworKit::none;

/** Counterclockwise rotations, with one directed exterior-face incidence per
 * component. (u,u) denotes an isolate. Empty markers request longest-face selection. */
struct PlaneEmbedding {
    std::vector<std::vector<NetworKit::node>> rotation;
    std::vector<std::pair<NetworKit::node, NetworKit::node>> exterior{};
};

/** Face ID for each dart and the boundary walk of each face. */
struct Faces {
    std::vector<NetworKit::index> face;
    std::vector<Walk> walks;
    /** Enumerate the face walks and assign a face ID to each dart in the successor map. */
    explicit Faces(const Walk &next);
};

/** Consecutive darts are inverses. next follows the face on a dart's left. */
struct PlaneMap {
    std::vector<NetworKit::node> tail;
    Walk next, prev;
    std::vector<Walk> rotation;
    std::vector<bool> exterior;
    /** Construct the dart map of the undirected graph from its rotation and exterior markers. */
    PlaneMap(const NetworKit::Graph &graph, const PlaneEmbedding &embedding);
    /** Make the second dart the face successor of the first and update its predecessor. */
    void link(Dart a, Dart b);
    /** Split a face between the two supplied corners and return the new dart from a to b. */
    Dart diagonal(Dart a, Dart b);
    /** Rebuild each vertex's cyclic dart order from the face successors. */
    void rotations();
};

/** Embedding with vertex peeling levels, exposing neighbors, and maximum level. */
struct PlanarLayers {
    PlaneEmbedding embedding;
    std::vector<NetworKit::count> levels;
    // Outgoing corner of the face that first exposed this vertex, by opposite endpoint.
    std::vector<NetworKit::node> exposingNeighbor;
    NetworKit::count depth = 0;
    /** Return the maximum vertex peeling level, or zero for an empty graph. */
    NetworKit::count outerplanarity() const { return depth; }
};

/** Return a planar rotation system with an exterior marker for each component. */
PlaneEmbedding computeEmbedding(const NetworKit::Graph &graph);
/** Embed the undirected planar graph and compute its vertex peeling levels. */
PlanarLayers computeLayers(const NetworKit::Graph &graph);
/** Compute peeling levels from the supplied planar embedding. */
PlanarLayers computeLayers(const NetworKit::Graph &graph, PlaneEmbedding embedding);
/** Compute peeling levels using the supplied rotation and exterior vertex set. */
PlanarLayers computeLayers(
    const NetworKit::Graph &graph, PlaneEmbedding embedding,
    const std::vector<NetworKit::node> &outer);
/** Face distance from the marked exteriors across vertices. */
std::vector<NetworKit::count> computeFaceLayers(const PlaneMap &map);
/** Face distance from the marked exteriors across edges (exterior-edge stripping). */
std::vector<NetworKit::count> computeFaceStrippingNumbers(const PlaneMap &map);

/** Degree-three expansion with its embedding and the original vertex of each copy. */
struct PathExpansionResult {
    NetworKit::Graph graph;
    PlaneEmbedding embedding;
    std::vector<NetworKit::node> originalOf;
};
/** Embed the graph and expand high-degree vertices into paths of maximum degree three. */
PathExpansionResult convertToMaxDegree3ByPaths(const NetworKit::Graph &graph);
/** Expand high-degree vertices into paths in the supplied embedding. */
PathExpansionResult convertToMaxDegree3ByPaths(
    const NetworKit::Graph &graph, const PlaneEmbedding &e);

/** Induced subgraph with an inherited embedding and a local-to-original vertex map. */
struct EmbeddedSubgraph {
    NetworKit::Graph graph;
    PlaneEmbedding embedding;
    std::vector<NetworKit::node> global;
};
/**
 * Build the induced subgraph and restrict its rotation, preserving retained edge weights.
 * The vertices in global must be in nondecreasing level order.
 * Before the first call, local must contain graph.upperNodeIdBound() entries set to
 * NetworKit::none. A successful call restores the scratch entries for reuse.
 */
EmbeddedSubgraph restrictEmbedding(
    const NetworKit::Graph &graph, const PlanarLayers &layers, std::vector<NetworKit::node> global,
    std::vector<NetworKit::node> &local);

/**
 * Membership index for the original edges and loops of an undirected planar graph. Every simple
 * planar subgraph has a vertex of degree at most five. Store an edge at its first peeled endpoint
 * for bounded-cost membership queries.
 */
class PlanarEdgeIndex {
 public:
    /** Index the edges of a planar graph, which must outlive the index. */
    explicit PlanarEdgeIndex(const NetworKit::Graph &graph);
    /** Return whether the indexed graph contains the edge, including a loop when u equals v. */
    bool hasEdge(NetworKit::node u, NetworKit::node v) const {
        if (u == v) return loops[u];
        auto contains = [](const auto &row, auto x) {
            return std::find(row.begin(), row.end(), x) != row.end();
        };
        return contains(later[u], v) || contains(later[v], u);
    }
    /** Return the graph referenced by the index. */
    operator const NetworKit::Graph&() const { return graph; }

 private:
    const NetworKit::Graph& graph;
    std::vector<std::vector<NetworKit::node>> later;
    std::vector<bool> loops;
};

using planar_embedding_t = std::unordered_map<NetworKit::node, std::vector<NetworKit::node>>;
using node_subsets_t = std::vector<std::vector<NetworKit::node>>;

/** Return cyclic neighbor lists for the nonisolated vertices of a planar graph. */
planar_embedding_t findPlanarEmbedding(const NetworKit::Graph&);
/** Return a planar triangulation obtained by augmenting the input graph. */
NetworKit::Graph makeMaximalPlanar(NetworKit::Graph&);
/** Return the graph obtained by expanding high-degree vertices into cycles. */
NetworKit::Graph convertToMaxDegree3ByCycles(NetworKit::Graph&, bool directed = false);
/** Check vertex membership counts and coverage of edges by the supplied regions. */
void assertDivision(const node_subsets_t&, NetworKit::Graph&);

}  // namespace PlanarGraphTools

}  // namespace Koala
