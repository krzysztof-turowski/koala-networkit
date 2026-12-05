#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

namespace PlanarGraphTools {

using Dart = std::size_t;
using Walk = std::vector<Dart>;
inline constexpr Dart noDart = std::numeric_limits<Dart>::max();

/** Counterclockwise rotations, with one directed exterior-face incidence per
 * component. (u,u) denotes an isolate. Empty markers request longest-face selection. */
struct PlaneEmbedding {
    std::vector<std::vector<NetworKit::node>> rotation;
    std::vector<std::pair<NetworKit::node, NetworKit::node>> exterior{};
};

struct Faces {
    Walk face;
    std::vector<Walk> walks;
    explicit Faces(const Walk &next);
};

/** Consecutive darts are inverses. next follows the face on a dart's left. */
struct PlaneMap {
    std::vector<NetworKit::node> tail;
    Walk next, prev;
    std::vector<Walk> rotation;
    std::vector<bool> exterior;
    PlaneMap(const NetworKit::Graph &graph, const PlaneEmbedding &embedding);
    void link(Dart a, Dart b);
    Dart diagonal(Dart a, Dart b);
    void rotations();
};

struct PlanarLayers {
    PlaneEmbedding embedding;
    std::vector<NetworKit::count> levels;
    // Outgoing corner of the face that first exposed this vertex, by opposite endpoint.
    std::vector<NetworKit::node> exposingNeighbor;
    NetworKit::count depth = 0;
    NetworKit::count outerplanarity() const { return depth; }
};

PlaneEmbedding computeEmbedding(const NetworKit::Graph &graph);
PlanarLayers computeLayers(const NetworKit::Graph &graph);
PlanarLayers computeLayers(const NetworKit::Graph &graph, PlaneEmbedding embedding);
PlanarLayers computeLayers(
    const NetworKit::Graph &graph, PlaneEmbedding embedding,
    const std::vector<NetworKit::node> &outer);
/** Face distance from the marked exteriors across vertices. */
std::vector<NetworKit::count> computeFaceLayers(const PlaneMap &map);
/** Face distance from the marked exteriors across edges (exterior-edge stripping). */
std::vector<NetworKit::count> computeFaceStrippingNumbers(const PlaneMap &map);

struct PathExpansionResult {
    NetworKit::Graph graph;
    PlaneEmbedding embedding;
    std::vector<NetworKit::node> originalOf;
};
PathExpansionResult convertToMaxDegree3ByPaths(const NetworKit::Graph &graph);
PathExpansionResult convertToMaxDegree3ByPaths(
    const NetworKit::Graph &graph, const PlaneEmbedding &e);

struct EmbeddedSubgraph {
    NetworKit::Graph graph;
    PlaneEmbedding embedding;
    std::vector<NetworKit::node> global;
};
/** global is ordered by nondecreasing level. local is reusable ID-indexed scratch. */
EmbeddedSubgraph restrictEmbedding(
    const NetworKit::Graph &graph, const PlanarLayers &layers, std::vector<NetworKit::node> global,
    std::vector<NetworKit::node> &local);

// Every simple planar subgraph has a vertex of degree at most five. Store
// an edge at its first peeled endpoint for bounded-cost membership queries.
class PlanarEdgeIndex {
 public:
    explicit PlanarEdgeIndex(const NetworKit::Graph &graph);
    bool hasEdge(NetworKit::node u, NetworKit::node v) const {
        if (u == v) return loops[u];
        auto contains = [](const auto &row, auto x) {
            return std::find(row.begin(), row.end(), x) != row.end();
        };
        return contains(later[u], v) || contains(later[v], u);
    }
    operator const NetworKit::Graph &() const { return graph; }

 private:
    const NetworKit::Graph &graph;
    std::vector<std::vector<NetworKit::node>> later;
    std::vector<bool> loops;
};

using planar_embedding_t = std::unordered_map<NetworKit::node, std::vector<NetworKit::node>>;
using node_subsets_t = std::vector<std::vector<NetworKit::node>>;

planar_embedding_t findPlanarEmbedding(const NetworKit::Graph&);
NetworKit::Graph makeMaximalPlanar(NetworKit::Graph&);
NetworKit::Graph convertToMaxDegree3ByCycles(NetworKit::Graph&, bool directed = false);
void assertDivision(const node_subsets_t&, NetworKit::Graph&);

}  // namespace PlanarGraphTools

}  // namespace Koala
