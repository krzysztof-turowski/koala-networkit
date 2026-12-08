#include "vertex_cover/PlanarVertexCover.hpp"

#include <bit>
#include <cstdint>
#include <queue>
#include <vector>

#include <networkit/auxiliary/Log.hpp>
#include <networkit/Globals.hpp>
#include <networkit/graph/GraphTools.hpp>

#include "techniques/separator/MISP.hpp"

namespace Koala {

BakerPlanarVertexCover::BakerPlanarVertexCover(const NetworKit::Graph &graph, double epsilon)
    : PlanarVertexCover(graph),
      BakerPlanarApproximationScheme(this->graph, epsilon) {}

void BakerPlanarVertexCover::run() {
    hasRun = false;
    vertex_cover = solve();
    hasRun = true;
}

BodlaenderPlanarVertexCover::BodlaenderPlanarVertexCover(
    const NetworKit::Graph &graph, double epsilon)
    : PlanarVertexCover(graph),
      BakerPlanarApproximationScheme(this->graph, epsilon) {}

void BodlaenderPlanarVertexCover::run() {
    hasRun = false;
    vertex_cover = solve();
    hasRun = true;
}

PlanarSeparatorVertexCover::PlanarSeparatorVertexCover(
    const NetworKit::Graph &graph)
    : PlanarVertexCover(graph) {}

std::vector<NetworKit::node> independent_set_solver(const NetworKit::Graph &cc) {
    std::vector<NetworKit::node> indp_set;
    auto map_compact_to_original = NetworKit::GraphTools::getContinuousNodeIds(cc);
    auto map_original_to_compact =
        NetworKit::GraphTools::invertContinuousNodeIds(map_compact_to_original, cc);

    std::vector<std::uint64_t> adj(cc.numberOfNodes());
    cc.forEdges(
        [&](NetworKit::node eu, NetworKit::node ev) {
            auto v = map_original_to_compact[ev];
            auto u = map_original_to_compact[eu];
            adj[v] = adj[v] | (1ULL << u);
            adj[u] = adj[u] | (1ULL << v);
        });

    std::uint64_t max_indp_set = 0;
    NetworKit::count max_size = 0;
    for (std::uint64_t i = 0; i < (1ULL << adj.size()); i++) {
        bool valid = true;
        for (NetworKit::node j = 0; j < adj.size(); j++) {
            if (((i >> j) & 1ULL) && (adj[j] & i) != 0) {
                valid = false;
                break;
            }
        }
        if (valid) {
            NetworKit::count count = std::popcount(i);
            if (count > max_size) {
                max_size = count;
                max_indp_set = i;
            }
        }
    }
    for (NetworKit::node i = 0; i < adj.size(); i++) {
        if ((max_indp_set & (1ULL << i)) != 0)
            indp_set.push_back(map_compact_to_original[i]);
    }

    return indp_set;
}

void PlanarSeparatorVertexCover::run() {
    hasRun = false;
    vertex_cover.clear();
    const auto& G = graph;
    std::vector<bool> VC(G.upperNodeIdBound());
    std::vector<bool> U(G.upperNodeIdBound());
    NetworKit::count n = G.numberOfNodes();
    prepare(G, U, VC, n);

    NetworKit::count removed_count = 0;
    for (auto v : U) {
        if (v)
            removed_count++;
    }
    if (n - removed_count == 0) {
        for (NetworKit::node i = 0; i < VC.size(); i++) {
            if (VC[i])
                vertex_cover.insert(i);
        }
    } else {
        std::unordered_set<NetworKit::node> residual_nodes;
        G.forNodes(
            [&](NetworKit::node v) {
                if (!U[v])
                    residual_nodes.insert(v);
            });
        const NetworKit::Graph residual_graph =
            NetworKit::GraphTools::subgraphFromNodes(G, residual_nodes);
        const auto bounded_size = static_cast<double>(
            std::max<NetworKit::count>(4, residual_graph.numberOfNodes()));
        double loglog = std::max(1.0, std::log2(std::log2(bounded_size)));
        double epsilon = loglog / std::max<NetworKit::count>(1, residual_graph.numberOfNodes());
        MISP<NetworKit::node> misp_algo(residual_graph, epsilon, independent_set_solver);
        misp_algo.run();
        auto indep_set = misp_algo.getIndependentSet();
        std::unordered_set<NetworKit::node> is_set(indep_set.begin(), indep_set.end());

        for (auto v : residual_nodes)
            if (!is_set.count(v))
                vertex_cover.insert(v);
        for (NetworKit::node i = 0; i < VC.size(); i++)
            if (VC[i])
                vertex_cover.insert(i);
    }

    hasRun = true;
}

// It is worth noting that in contrary to prepare algorithm described in
// **Bar-Yehuda, Reuven, and Shimon Even. "On approximating a vertex cover for
// planar graphs." Proceedings of the fourteenth annual ACM symposium on Theory
// of computing. 1982.** which is linear, this algorithm is O(n log n). In the
// end it does not affect the time complexity of the whole vertex cover
// algorithm, as usage of MISP algorithm is O(n log n) itself.
void PlanarSeparatorVertexCover::prepare(
    const NetworKit::Graph &G, std::vector<bool> &U,
    std::vector<bool> &VC, NetworKit::count n) {
    bool stop = false;

    while (!stop) {
        std::vector<NetworKit::count> deg_residual(G.upperNodeIdBound());
        G.forNodes(
            [&](NetworKit::node v) {
                if (U[v])
                    return;
                NetworKit::count deg = 0;
                G.forNeighborsOf(
                    v, [&](NetworKit::node t) {
                        if (!U[t])
                            deg++;
                    });
                deg_residual[v] = deg;
            });

        std::queue<NetworKit::node> Q;
        G.forNodes(
            [&](NetworKit::node v) {
                if (!U[v] && deg_residual[v] < 2)
                    Q.push(v);
            });

        while (!Q.empty()) {
            auto v = Q.front();
            Q.pop();

            if (U[v])
                continue;

            if (deg_residual[v] == 0) {
                U[v] = true;
            }
            if (deg_residual[v] == 1) {
                NetworKit::node u = NetworKit::none;
                G.forNeighborsOf(
                    v, [&](NetworKit::node t) {
                        if (u == NetworKit::none && !U[t])
                            u = t;
                    });
                U[v] = true;
                U[u] = true;
                VC[u] = true;
                G.forNeighborsOf(
                    u, [&](NetworKit::node t) {
                        if (!U[t] && --deg_residual[t] < 2)
                            Q.push(t);
                    });
            }
        }

        // here deg(v) >= 2 for each v
        std::vector<bool> visited(G.upperNodeIdBound(), true);
        G.forNodes(
            [&](NetworKit::node t) {
                if (!U[t])
                    visited[t] = false;
            });

        for (NetworKit::node i = 0; i < visited.size(); i++) {
            if (!visited[i]) {
                std::vector<std::pair<NetworKit::node, NetworKit::count>> seen_deg_pair;
                Q.push(i);
                visited[i] = true;

                while (!Q.empty()) {
                    auto v = Q.front();
                    Q.pop();

                    seen_deg_pair.push_back({v, deg_residual[v]});

                    G.forNeighborsOf(
                        v, [&](NetworKit::node t) {
                            if (!(visited[t] || U[t])) {
                                Q.push(t);
                                visited[t] = true;
                            }
                        });
                }

                bool all_degs_two = true;
                for (auto [v, deg] : seen_deg_pair) {
                    if (deg != 2) {
                        all_degs_two = false;
                        break;
                    }
                }

                if (all_degs_two) {
                    NetworKit::count len = seen_deg_pair.size();
                    auto cur = seen_deg_pair.front().first;
                    auto prev = NetworKit::none;

                    for (std::size_t k = 0; k < len; k++) {
                        if (k % 2 == 0)
                            VC[cur] = true;

                        NetworKit::node next = NetworKit::none;
                        for (auto v : G.neighborRange(cur)) {
                            if (v != prev && !U[v]) {
                                next = v;
                                break;
                            }
                        }

                        U[cur] = true;
                        prev = cur;
                        cur = next;
                    }
                }
            }
        }

        // bipartite finding
        auto bip_graph = bipartite(G, U, deg_residual);

        NetworKit::count removed_count = 0;
        for (auto v : U) {
            if (v)
                removed_count++;
        }
        NetworKit::count remaining_count = n - removed_count;
        if (bip_graph.Y.size() >= (1.0 / 6) * remaining_count) {
            for (auto v : bip_graph.X) {
                VC[v] = true;
                U[v] = true;
            }
            for (auto v : bip_graph.Y)
                U[v] = true;
        }

        if (bip_graph.Y.size() < (1.0 / 6) * remaining_count || remaining_count == 0)
            stop = true;
    }
}

Bipartite PlanarSeparatorVertexCover::bipartite(
    const NetworKit::Graph &G, std::vector<bool> &U,
    std::vector<NetworKit::count> &deg_residual) {
    std::queue<NetworKit::node> Q;
    std::vector<int> label(G.upperNodeIdBound(), 0);
    G.forNodes(
        [&](NetworKit::node t) {
            if (!U[t] && deg_residual[t] > 2) {
                label[t] = '+';
                Q.push(t);
            }
        });
    while (!Q.empty()) {
        auto v = Q.front();
        Q.pop();

        G.forNeighborsOf(
            v, [&](NetworKit::node t) {
                if (!U[t] && label[t] == 0) {
                    if (label[v] == '+')
                        label[t] = '-';
                    else
                        label[t] = '+';

                    Q.push(t);
                }
            });
    }

    std::vector<bool> is_in_x(G.upperNodeIdBound(), false);
    std::vector<bool> is_in_y(G.upperNodeIdBound(), false);
    std::vector<NetworKit::count> deg_b(G.upperNodeIdBound(), 0);

    for (NetworKit::node i = 0; i < label.size(); i++) {
        if (label[i] == '+') {
            is_in_x[i] = true;
            G.forNeighborsOf(
                i, [&](NetworKit::node t) {
                    if (label[t] == '-') {
                        deg_b[i]++;
                        deg_b[t]++;
                    }
                });
        }
        if (label[i] == '-')
            is_in_y[i] = true;
    }

    G.forNodes(
        [&](NetworKit::node v) {
            if (!U[v] && deg_b[v] < 2)
                Q.push(v);
        });

    while (!Q.empty()) {
        auto v = Q.front();
        Q.pop();
        if (!is_in_x[v] && !is_in_y[v])
            continue;

        is_in_x[v] = false;
        is_in_y[v] = false;
        if (deg_b[v] == 0)
            continue;
        G.forNeighborsOf(
            v, [&](NetworKit::node t) {
                bool b_edge =
                    (label[v] == '+' && label[t] == '-') || (label[v] == '-' && label[t] == '+');
                if (b_edge && (is_in_x[t] || is_in_y[t]) && --deg_b[t] < 2)
                    Q.push(t);
            });
    }

    Bipartite bip = {{}, {}};

    for (NetworKit::node i = 0; i < is_in_x.size(); i++) {
        if (is_in_x[i])
            bip.X.push_back(i);
    }

    for (NetworKit::node i = 0; i < is_in_y.size(); i++) {
        if (is_in_y[i])
            bip.Y.push_back(i);
    }

    return bip;
}

}  // namespace Koala
