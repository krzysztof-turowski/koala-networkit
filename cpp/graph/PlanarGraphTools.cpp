#include "graph/PlanarGraphTools.hpp"

#include <deque>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/biconnected_components.hpp>
#include <boost/graph/boyer_myrvold_planar_test.hpp>
#include <boost/graph/make_biconnected_planar.hpp>
#include <boost/graph/make_maximal_planar.hpp>
#include <networkit/graph/BFS.hpp>
#include <networkit/graph/GraphTools.hpp>

// Boost graph typedefs
using boost_graph_t = boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS,
    boost::property<boost::vertex_index_t, NetworKit::node>,
    boost::property<boost::edge_index_t, NetworKit::edgeid>>;

// Boost planar embedding typedefs based on
// https://www.boost.org/doc/libs/1_53_0/libs/graph/example/straight_line_drawing.cpp
using embedding_storage_t =
    std::vector<std::vector<boost::graph_traits<boost_graph_t>::edge_descriptor>>;
using embedding_t = boost::iterator_property_map<
    embedding_storage_t::iterator,
    boost::property_map<boost_graph_t, boost::vertex_index_t>::type>;

namespace Koala::PlanarGraphTools {

std::pair<boost_graph_t, std::vector<NetworKit::node>> convert_networkit_to_boost(
    const NetworKit::Graph &networkit_graph, bool geometric = false) {
    std::vector<NetworKit::node> node_map;
    std::vector<NetworKit::node> reverse_map(networkit_graph.upperNodeIdBound());
    networkit_graph.forNodes(
        [&](NetworKit::node u) {
            node_map.push_back(u);
            reverse_map[u] = node_map.size() - 1;
        });
    boost_graph_t boost_graph(networkit_graph.numberOfNodes());
    networkit_graph.forEdges(
        [&](NetworKit::node u, NetworKit::node v) {
            if (geometric && u == v) return;
            add_edge(reverse_map[u], reverse_map[v], boost_graph);
        });
    return {boost_graph, node_map};
}

NetworKit::Graph convert_boost_to_networkit(
    boost_graph_t boost_graph, std::vector<NetworKit::node> node_map, NetworKit::Graph graph) {
    NetworKit::Graph result(graph);

    for (auto [ei, ei_end] = edges(boost_graph); ei != ei_end; ++ei) {
        auto u = source(*ei, boost_graph);
        auto v = target(*ei, boost_graph);

        result.addEdge(node_map[u], node_map[v]);
    }
    return result;
}

static std::vector<std::vector<NetworKit::node>> rotation_system(
    const NetworKit::Graph &graph, bool geometric) {
    auto [boost_graph, node_map] = convert_networkit_to_boost(graph, geometric);
    embedding_storage_t embedding_storage(num_vertices(boost_graph));
    embedding_t embedding(embedding_storage.begin(), get(boost::vertex_index, boost_graph));

    if (!boost::boyer_myrvold_planarity_test(
            boost::boyer_myrvold_params::graph = boost_graph,
            boost::boyer_myrvold_params::embedding = embedding)) {
        if (geometric) throw std::invalid_argument("Expected a planar graph");
        throw std::runtime_error("Graph have to be planar!");
    }

    std::vector<std::vector<NetworKit::node>> result(graph.upperNodeIdBound());
    for (NetworKit::index i = 0; i < embedding_storage.size(); i++) {
        for (auto& edge : embedding_storage[i]) {
            NetworKit::node node = (
                source(edge, boost_graph) == i
                ? target(edge, boost_graph) : source(edge, boost_graph));
            auto& row = result[node_map[i]];
            if (geometric || row.empty() || row.back() != node_map[node]) {
                row.push_back(node_map[node]);
            }
        }
    }
    return result;
}

planar_embedding_t findPlanarEmbedding(const NetworKit::Graph &graph) {
    auto rows = rotation_system(graph, false);
    planar_embedding_t result;
    for (auto u : graph.nodeRange())
        if (!rows[u].empty()) result.emplace(u, std::move(rows[u]));
    return result;
}

NetworKit::Graph makeMaximalPlanar(NetworKit::Graph &input_graph) {
    NetworKit::count n = input_graph.numberOfNodes();
    if (n >= 3 && input_graph.numberOfEdges() == 3 * n - 6) {
        return input_graph;
    }
    typedef boost::adjacency_list<
        boost::vecS, boost::vecS, boost::undirectedS,
        boost::property<boost::vertex_index_t, NetworKit::node>,
        boost::property<boost::edge_index_t, NetworKit::edgeid>> graph;
    auto [g, node_map] = convert_networkit_to_boost(input_graph);

    boost::property_map<graph, boost::edge_index_t>::type e_index = get(boost::edge_index, g);
    boost::graph_traits<graph>::edges_size_type edge_count = 0;
    boost::graph_traits<graph>::edge_iterator ei, ei_end;
    for (boost::tie(ei, ei_end) = edges(g); ei != ei_end; ++ei) put(e_index, *ei, edge_count++);

    typedef std::vector<boost::graph_traits<graph>::edge_descriptor> vec_t;
    std::vector<vec_t> embedding(num_vertices(g));
    boost::boyer_myrvold_planarity_test(
        boost::boyer_myrvold_params::graph = g,
        boost::boyer_myrvold_params::embedding = &embedding[0]);

    make_biconnected_planar(g, &embedding[0]);

    edge_count = 0;
    for (boost::tie(ei, ei_end) = edges(g); ei != ei_end; ++ei) put(e_index, *ei, edge_count++);

    boost::boyer_myrvold_planarity_test(
        boost::boyer_myrvold_params::graph = g,
        boost::boyer_myrvold_params::embedding = &embedding[0]);

    make_maximal_planar(g, &embedding[0]);

    // Re-initialize the edge index, since we just added a few edges
    edge_count = 0;
    for (boost::tie(ei, ei_end) = edges(g); ei != ei_end; ++ei) put(e_index, *ei, edge_count++);

    return convert_boost_to_networkit(g, node_map, input_graph);
}

NetworKit::Graph convertToMaxDegree3ByCycles(NetworKit::Graph &graph, bool directed) {
    planar_embedding_t embedding = findPlanarEmbedding(graph);
    NetworKit::count result_size = graph.upperNodeIdBound();

    for (auto [i, node_embeding] : embedding) {
        if (node_embeding.size() > 3) {
            result_size += node_embeding.size() - 1;
        }
    }

    if (result_size == graph.upperNodeIdBound()) {
        return graph;
    }

    std::vector<std::unordered_map<NetworKit::node, NetworKit::node>> vertex_maps(
        graph.upperNodeIdBound());

    NetworKit::node empty_vertex = graph.upperNodeIdBound();
    NetworKit::Graph result(result_size, true, directed);

    for (NetworKit::node i = 0; i < graph.upperNodeIdBound(); ++i)
        if (!graph.hasNode(i)) result.removeNode(i);
    for (auto i : graph.nodeRange()) {
        if (embedding[i].size() > 3) {
            NetworKit::node t = embedding[i][0];
            vertex_maps[i][t] = i;

            result.addEdge(i, empty_vertex, 0);
            for (NetworKit::index j = 1; j < embedding[i].size(); ++j) {
                t = embedding[i][j];
                vertex_maps[i][t] = empty_vertex;
                if (j < embedding[i].size() - 1) {
                    result.addEdge(empty_vertex, empty_vertex + 1, 0);
                }
                empty_vertex++;
            }

            result.addEdge(empty_vertex - 1, i, 0);
        }
    }

    for (const auto& edge : graph.edgeWeightRange()) {
        NetworKit::node u = edge.u;
        NetworKit::node v = edge.v;
        NetworKit::edgeweight ew = edge.weight;

        NetworKit::node s = v;
        NetworKit::node t = u;
        if (vertex_maps[u].find(v) != vertex_maps[u].end()) {
            t = vertex_maps[u][v];
        }
        if (vertex_maps[v].find(u) != vertex_maps[v].end()) {
            s = vertex_maps[v][u];
        }
        result.addEdge(t, s, ew);
    }

    for (auto node : result.nodeRange()) {
        assert(result.degree(node) < 4);
    }

    return result;
}

void assertDivision(const node_subsets_t &division, NetworKit::Graph &graph) {
    std::vector<std::vector<NetworKit::index>> components_of_node(graph.numberOfNodes());

    for (NetworKit::index i = 0; i < division.size(); i++) {
        for (auto node : division[i]) {
            components_of_node[node].push_back(i);
        }
    }

    for (auto& components : components_of_node) {
        assert(components.size() > 0);
        assert(components.size() < 4);
    }

    for (const auto& [u, v] : graph.edgeRange()) {
        bool has_common = std::any_of(
            components_of_node[u].begin(), components_of_node[u].end(), [&](NetworKit::index x) {
                return std::find(components_of_node[v].begin(), components_of_node[v].end(), x) !=
                       components_of_node[v].end();
            });
        assert(has_common && "edge must be in at least one region fully");
    }
}

constexpr auto nil = noDart;

Faces::Faces(const Walk &next) : face(next.size(), nil) {
    for (Dart d = 0; d < next.size(); ++d) {
        if (next[d] == nil || face[d] != nil) continue;
        Walk w;
        Dart e = d;
        do {
            face[e] = walks.size();
            w.push_back(e);
            e = next[e];
        } while (e != d);
        walks.push_back(std::move(w));
    }
}

PlaneMap::PlaneMap(const NetworKit::Graph &graph, const PlaneEmbedding &embedding)
    : rotation(graph.upperNodeIdBound()) {
    if (graph.isDirected()) throw std::invalid_argument("Expected an undirected plane graph");
    std::vector<bool> loops(rotation.size());
    if (embedding.rotation.size() != rotation.size())
        throw std::invalid_argument("Incorrect plane rotation size");
    for (auto [u, v] : graph.edgeRange()) {
        if (u == v) {
            if (loops[u]) throw std::invalid_argument("Parallel input loops");
            loops[u] = true;
            continue;
        }
        rotation[u].push_back(tail.size());
        tail.push_back(u);
        rotation[v].push_back(tail.size());
        tail.push_back(v);
    }
    next.resize(tail.size());
    prev.resize(tail.size());
    exterior.resize(tail.size());
    // Scatter opposite endpoints for just one row at a time. This matches
    // prescribed incidences in linear time even on a permuted star.
    Walk by_neighbor(rotation.size(), nil);
    for (NetworKit::node u = 0; u < rotation.size(); ++u) {
        if (rotation[u].size() != embedding.rotation[u].size())
            throw std::invalid_argument("Incomplete plane rotation");
        for (auto e : rotation[u]) {
            auto v = tail[e ^ 1];
            if (by_neighbor[v] != nil) throw std::invalid_argument("Parallel input edges");
            by_neighbor[v] = e;
        }
        rotation[u].clear();
        for (auto v : embedding.rotation[u]) {
            if (v >= rotation.size() || by_neighbor[v] == nil)
                throw std::invalid_argument("Invalid plane rotation");
            rotation[u].push_back(by_neighbor[v]);
            by_neighbor[v] = nil;
        }
        auto& a = rotation[u];
        for (std::size_t i = 0; i < a.size(); ++i) link(a[i] ^ 1, a[(i + 1) % a.size()]);
    }
    for (auto [u, v] : embedding.exterior) {
        if (!graph.hasNode(u) || !graph.hasNode(v))
            throw std::invalid_argument("Invalid exterior marker");
        if (u == v && rotation[u].empty()) continue;
        auto it = std::find_if(
            rotation[u].begin(), rotation[u].end(), [&](auto d) { return tail[d ^ 1] == v; });
        if (it == rotation[u].end()) throw std::invalid_argument("Missing exterior incidence");
        auto d = *it;
        do {
            if (exterior[d]) throw std::invalid_argument("Repeated exterior face");
            exterior[d] = true;
            d = next[d];
        } while (d != *it);
    }
}

void PlaneMap::link(Dart a, Dart b) {
    next[a] = b;
    prev[b] = a;
}

Dart PlaneMap::diagonal(Dart a, Dart b) {
    auto d = tail.size(), pa = prev[a], pb = prev[b];
    tail.push_back(tail[a]);
    tail.push_back(tail[b]);
    next.resize(d + 2);
    prev.resize(d + 2);
    exterior.resize(d + 2);
    link(pa, d);
    link(d, b);
    link(pb, d ^ 1);
    link(d ^ 1, a);
    return d;
}

void PlaneMap::rotations() {
    for (auto& row : rotation) {
        if (row.empty()) continue;
        Dart start = row[0], e = start;
        row.clear();
        do {
            row.push_back(e);
            e = next[e ^ 1];
        } while (e != start);
    }
}

static PlanarLayers identify_layers(
    const NetworKit::Graph &graph, PlaneEmbedding embedding,
    const std::vector<NetworKit::node> *prescribed) {
    if (prescribed) embedding.exterior.clear();
    PlaneMap map(graph, embedding);
    Faces faces(map.next);
    const auto bound = graph.upperNodeIdBound();
    std::vector<NetworKit::index> component(bound, nil), selected;
    std::vector<NetworKit::count> vertex_count, edge_count, requested, face_count;
    std::vector<bool> marked(bound);
    std::vector<NetworKit::count> level(bound);
    for (auto start : graph.nodeRange()) {
        if (component[start] != nil) continue;
        auto c = vertex_count.size();
        std::vector<NetworKit::node> work{start};
        component[start] = c;
        NetworKit::count n = 0, m = 0;
        while (!work.empty()) {
            auto u = work.back();
            work.pop_back();
            ++n;
            m += map.rotation[u].size();
            for (auto d : map.rotation[u]) {
                auto v = map.tail[d ^ 1];
                if (component[v] != nil) continue;
                component[v] = c;
                work.push_back(v);
            }
        }
        vertex_count.push_back(n);
        edge_count.push_back(m / 2);
    }
    selected.resize(vertex_count.size(), nil);
    requested.resize(vertex_count.size());
    face_count.resize(vertex_count.size());
    if (prescribed) {
        for (auto u : *prescribed) {
            if (!graph.hasNode(u)) throw std::invalid_argument("Unknown exterior vertex");
            if (!marked[u]) ++requested[component[u]];
            marked[u] = true;
        }
    }
    const bool designated = !embedding.exterior.empty();
    std::vector<NetworKit::index> seen(bound, nil);
    if (designated) {
        std::vector<bool> found(vertex_count.size());
        for (auto [u, v] : embedding.exterior) {
            if (found[component[u]]) throw std::invalid_argument("Multiple exterior markers");
            found[component[u]] = true;
        }
        if (std::find(found.begin(), found.end(), false) != found.end())
            throw std::invalid_argument("Missing exterior marker");
    }
    embedding.exterior.clear();
    std::vector<NetworKit::node> exposing(bound, NetworKit::none);
    for (NetworKit::index i = 0; i < faces.walks.size(); ++i) {
        const auto& w = faces.walks[i];
        auto c = component[map.tail[w.front()]];
        ++face_count[c];
        NetworKit::count distinct = 0, matches = 0;
        for (auto d : w) {
            auto u = map.tail[d];
            if (seen[u] == i) continue;
            seen[u] = i;
            ++distinct;
            matches += marked[u];
        }
        if (designated && !map.exterior[w.front()]) continue;
        if (prescribed && (matches != requested[c] || matches != distinct)) continue;
        auto& s = selected[c];
        if (s == nil || w.size() > faces.walks[s].size()) s = i;
    }
    std::deque<NetworKit::node> queue;
    for (auto u : graph.nodeRange()) {
        auto c = component[u];
        if (map.rotation[u].empty()) {
            if (prescribed && !marked[u]) throw std::invalid_argument("Missing isolated vertex");
            level[u] = 1;
            embedding.exterior.emplace_back(u, u);
        } else if (selected[c] == nil || vertex_count[c] + face_count[c] != edge_count[c] + 2) {
            throw std::invalid_argument("Invalid planar embedding or exterior face");
        }
    }
    for (auto s : selected) {
        if (s == nil) continue;
        auto first = faces.walks[s].front();
        embedding.exterior.emplace_back(map.tail[first], map.tail[first ^ 1]);
        for (auto d : faces.walks[s]) {
            map.exterior[d] = true;
            auto u = map.tail[d];
            if (!level[u]) {
                level[u] = 1;
                exposing[u] = map.tail[d ^ 1];
                queue.push_back(u);
            }
        }
    }
    // Peeling a vertex exposes every incident face. Its other vertices become
    // exposed at the next peel. A face is scanned only at its earliest exposure.
    std::vector<bool> open(faces.walks.size());
    while (!queue.empty()) {
        auto u = queue.front();
        queue.pop_front();
        for (auto d : map.rotation[u]) {
            auto s = faces.face[d];
            if (open[s]) continue;
            open[s] = true;
            for (auto e : faces.walks[s]) {
                auto v = map.tail[e];
                if (level[v]) continue;
                level[v] = level[u] + 1;
                exposing[v] = map.tail[e ^ 1];
                queue.push_back(v);
            }
        }
    }
    auto depth = level.empty() ? 0 : *std::max_element(level.begin(), level.end());
    return {std::move(embedding), std::move(level), std::move(exposing), depth};
}

PlanarLayers computeLayers(const NetworKit::Graph &graph) {
    if (graph.isDirected()) throw std::invalid_argument("Expected an undirected plane graph");
    PlaneEmbedding e;
    e.rotation = rotation_system(graph, true);
    return identify_layers(graph, std::move(e), nullptr);
}

PlaneEmbedding computeEmbedding(const NetworKit::Graph &graph) {
    return computeLayers(graph).embedding;
}

PlanarLayers computeLayers(const NetworKit::Graph &graph, PlaneEmbedding e) {
    return identify_layers(graph, std::move(e), nullptr);
}
PlanarLayers computeLayers(
    const NetworKit::Graph &graph, PlaneEmbedding e, const std::vector<NetworKit::node> &outer) {
    return identify_layers(graph, std::move(e), &outer);
}

// Traverse the incidence graph implicitly. Each vertex fan is expanded once.
static std::vector<NetworKit::count> face_distances(const PlaneMap &map, bool through_vertex) {
    Faces faces(map.next);
    std::vector<NetworKit::count> distance(faces.walks.size(), NetworKit::none);
    std::vector<NetworKit::index> queue;
    for (Dart d = 0; d < map.next.size(); ++d) {
        auto f = faces.face[d];
        if (map.exterior[d] && distance[f] != 0) {
            distance[f] = 0;
            queue.push_back(f);
        }
    }
    std::vector<bool> visited(map.rotation.size());
    for (std::size_t i = 0; i < queue.size(); ++i) {
        auto f = queue[i];
        auto discover = [&](Dart d) {
            auto g = faces.face[d];
            if (distance[g] != NetworKit::none) return;
            distance[g] = distance[f] + 1;
            queue.push_back(g);
        };
        for (auto d : faces.walks[f]) {
            if (!through_vertex) {
                discover(d ^ 1);
            } else if (!visited[map.tail[d]]) {
                visited[map.tail[d]] = true;
                for (auto e : map.rotation[map.tail[d]]) discover(e);
            }
        }
    }
    if (std::find(distance.begin(), distance.end(), NetworKit::none) != distance.end())
        throw std::invalid_argument("Missing exterior face");
    return distance;
}

std::vector<NetworKit::count> computeFaceLayers(const PlaneMap &map) {
    return face_distances(map, true);
}

std::vector<NetworKit::count> computeFaceStrippingNumbers(const PlaneMap &map) {
    return face_distances(map, false);
}

PathExpansionResult convertToMaxDegree3ByPaths(const NetworKit::Graph &graph) {
    return convertToMaxDegree3ByPaths(graph, computeEmbedding(graph));
}

PathExpansionResult convertToMaxDegree3ByPaths(
    const NetworKit::Graph &graph, const PlaneEmbedding &e) {
    // Includes validity and Euler checks for caller-supplied rotations.
    const auto embedding = computeLayers(graph, e).embedding;
    PlaneMap map(graph, embedding);
    Faces faces(map.next);
    auto layers = computeFaceLayers(map);
    std::vector<NetworKit::node> endpoint(map.tail.size()), original;
    std::vector<NetworKit::node> first(graph.upperNodeIdBound());
    std::vector<Walk> ports;
    for (auto u : graph.nodeRange()) {
        auto& row = map.rotation[u];
        auto n = row.size();
        auto length = n > 3 ? n - 2 : 1;
        first[u] = original.size();
        auto best = std::min_element(
            row.begin(), row.end(), [&](auto a, auto b) {
                return layers[faces.face[a]] < layers[faces.face[b]];
            });
        if (n > 3) std::rotate(row.begin(), best, row.end());
        original.insert(original.end(), length, u);
        ports.resize(original.size());
        for (std::size_t i = 0; i < n; ++i) {
            auto x = first[u] + std::min(i == 0 ? 0 : i - 1, length - 1);
            endpoint[row[i]] = x;
            ports[x].push_back(row[i]);
        }
    }
    PathExpansionResult result{NetworKit::Graph(original.size()), {}, std::move(original)};
    result.embedding.rotation.resize(ports.size());
    for (NetworKit::node x = 0; x < ports.size(); ++x) {
        auto& row = result.embedding.rotation[x];
        if (x != first[result.originalOf[x]]) {
            row.push_back(x - 1);
            result.graph.addEdge(x - 1, x);
        }
        for (auto d : ports[x]) {
            row.push_back(endpoint[d ^ 1]);
            if (d % 2 == 0) result.graph.addEdge(x, endpoint[d ^ 1]);
        }
        if (x + 1 < ports.size() && result.originalOf[x] == result.originalOf[x + 1])
            row.push_back(x + 1);
    }
    for (auto [u, v] : embedding.exterior) {
        if (u == v) {
            result.embedding.exterior.emplace_back(first[u], first[u]);
        } else {
            auto& row = map.rotation[u];
            auto d = *std::find_if(
                row.begin(), row.end(), [&](auto dart) { return map.tail[dart ^ 1] == v; });
            result.embedding.exterior.emplace_back(endpoint[d], endpoint[d ^ 1]);
        }
    }
    return result;
}

EmbeddedSubgraph restrictEmbedding(
    const NetworKit::Graph &graph, const PlanarLayers &layers, std::vector<NetworKit::node> global,
    std::vector<NetworKit::node> &local) {
    EmbeddedSubgraph result{NetworKit::Graph(global.size(), graph.isWeighted()),
                            {}, std::move(global)};
    result.embedding.rotation.resize(result.global.size());
    for (NetworKit::node a = 0; a < result.global.size(); ++a) local[result.global[a]] = a;
    for (auto u : result.global) {
        auto a = local[u];
        for (auto v : layers.embedding.rotation[u]) {
            auto b = local[v];
            if (b == NetworKit::none) continue;
            result.embedding.rotation[a].push_back(b);
        }
        graph.forNeighborsOf(
            u, [&](NetworKit::node v, NetworKit::edgeweight weight) {
                auto b = local[v];
                if (b != NetworKit::none && a <= b) result.graph.addEdge(a, b, weight);
            });
    }
    // The first vertex of each component has minimum layer. Its exposing face
    // leads to the exterior through lower levels. When incidences disappear,
    // the same corner precedes the next retained outgoing dart in the rotation.
    std::vector<bool> seen(result.global.size());
    for (auto a : result.graph.nodeRange()) {
        if (seen[a]) continue;
        auto u = result.global[a];
        NetworKit::node head = a;
        if (!result.embedding.rotation[a].empty()) {
            const auto& row = layers.embedding.rotation[u];
            std::size_t i = std::find(row.begin(), row.end(), layers.exposingNeighbor[u])
                            - row.begin();
            while (local[row[i]] == NetworKit::none) i = (i + 1) % row.size();
            head = local[row[i]];
        }
        result.embedding.exterior.emplace_back(a, head);
        std::vector<NetworKit::node> queue{a};
        seen[a] = true;
        for (std::size_t i = 0; i < queue.size(); ++i) {
            for (auto b : result.embedding.rotation[queue[i]]) {
                if (seen[b]) continue;
                seen[b] = true;
                queue.push_back(b);
            }
        }
    }
    for (auto u : result.global) local[u] = NetworKit::none;
    return result;
}

PlanarEdgeIndex::PlanarEdgeIndex(const NetworKit::Graph &graph)
    : graph(graph), later(graph.upperNodeIdBound()), loops(later.size()) {
    std::vector<NetworKit::count> degree(later.size());
    std::vector<NetworKit::node> queue;
    std::vector<bool> removed(later.size());
    for (auto u : graph.nodeRange()) {
        for (auto v : graph.neighborRange(u)) {
            if (u == v) {
                loops[u] = true;
            } else {
                ++degree[u];
            }
        }
        if (degree[u] <= 5) queue.push_back(u);
    }
    while (!queue.empty()) {
        auto u = queue.back();
        queue.pop_back();
        removed[u] = true;
        for (auto v : graph.neighborRange(u)) {
            if (removed[v]) continue;
            later[u].push_back(v);
            if (--degree[v] == 5) queue.push_back(v);
        }
    }
}

}  // namespace Koala::PlanarGraphTools
