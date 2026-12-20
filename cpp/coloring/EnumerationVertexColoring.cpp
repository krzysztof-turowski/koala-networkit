/*
 * EnumerationVertexColoring.cpp
 *
 * Created on: 06.02.2023
 *   Author: Zofia Glapa (zofia.glapa@student.uj.edu.pl)
 */

#include <algorithm>
#include <optional>
#include <utility>
#include <vector>

#include "coloring/ExactVertexColoring.hpp"
#include "details/ColoringOrder.hpp"

namespace Koala {

// Kubale–Jackowski §3.4. For a fixed prefix every vertex has the same candidate
// range prior to removing prohibited colors. Thus maximizing saturation minimizes
// |FC|. Rebuild on resumption, so no reference counts or rollback log are needed.
class DynamicColorOrder {
 public:
    explicit DynamicColorOrder(const NetworKit::Graph &graph)
        : graph(graph), remaining(graph), adjacent(graph.upperNodeIdBound()) {}

    void prepare(
        const std::vector<NetworKit::node> &order, const std::vector<NetworKit::count> &colors) {
        for (auto u : order) {
            if (remaining.contains(u)) {
                remaining.remove(u);
            }
            adjacent.clear(u);
        }
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            if (!colors[*it]) {
                remaining.insert(*it, order.size());
            }
        }
        for (auto u : order) {
            if (colors[u]) {
                prohibit(u, colors[u]);
            }
        }
    }

    void prohibit(NetworKit::node u, NetworKit::count color) {
        graph.forNeighborsOf(u, [&](NetworKit::node v) {
            if (remaining.contains(v) && adjacent.insert(v, color)) {
                remaining.decrease(v);
            }
        });
    }

    NetworKit::node select() {
        return remaining.pop();
    }

 private:
    const NetworKit::Graph& graph;
    ColoringBuckets remaining;
    NeighborColors adjacent;
};

// §2. Positions are zero based. Only the prefix [0, depth) has nonzero colors.
// pending is the persistent CP set, indexed by position in the fixed order.
class ColoringSearch {
 public:
    ColoringSearch(const NetworKit::Graph &graph, std::vector<NetworKit::node> order)
        : graph(graph), order(std::move(order)), rank(graph.upperNodeIdBound()),
          colors(graph.upperNodeIdBound()), best(graph.upperNodeIdBound()),
          prefix(this->order.size() + 1), next(this->order.size()), pending(this->order.size()),
          blocked(this->order.size() + 1), representative(this->order.size() + 1, NetworKit::none),
          upper(this->order.size() + 1) {
        for (size_t i = 0; i < this->order.size(); ++i) {
            rank[this->order[i]] = i;
        }
    }

    std::vector<NetworKit::count> solve() {
        if (!order.empty()) {
            do {
                forwards();
            } while (upper > lower && backwards());
        }
        return std::move(best);
    }

    void christofides(std::vector<std::vector<bool>> &paths) {
        // §3.2. Orient each edge towards the larger rank. All predecessors of
        // an in-neighbor have already been computed when we reach its successor.
        paths.assign(order.size(), std::vector<bool>(order.size()));
        for (size_t i = 0; i < order.size(); ++i) {
            graph.forNeighborsOf(order[i], [&](NetworKit::node v) {
                const auto j = rank[v];
                if (j < i) {
                    paths[j][i] = true;
                    for (size_t k = 0; k < j; ++k) {
                        paths[k][i] = paths[k][i] || paths[k][j];
                    }
                }
            });
        }
        closure = &paths;
    }

    void brelaz(NetworKit::count clique, NetworKit::count bound) {
        lower = clique;
        upper = bound + 1;
        use_representatives = true;
    }

    void korman() {
        dynamic.emplace(graph);
    }

 private:
    const NetworKit::Graph& graph;
    std::vector<NetworKit::node> order;
    std::vector<NetworKit::index> rank;
    std::vector<NetworKit::count> colors, best, prefix, next;
    std::vector<bool> pending, blocked;
    std::vector<NetworKit::index> representative;
    NetworKit::count upper, lower = 1;
    size_t depth = 0;
    const std::vector<std::vector<bool>>* closure = nullptr;
    bool use_representatives = false;
    std::optional<DynamicColorOrder> dynamic;

    // §3.1.1. FC is implicit. Cache just its second element for BACKWARDS.
    // On resumption the first element is already known and the prefix is unchanged.
    bool assign(NetworKit::count first) {
        const auto u = order[depth];
        const auto limit = std::min(upper - 1, prefix[depth] + 1);
        graph.forNeighborsOf(u, [&](NetworKit::node v) { blocked[colors[v]] = true; });
        auto feasible = [&](NetworKit::count c) {
            while (c <= limit && blocked[c]) {
                ++c;
            }
            return c;
        };
        const auto c = feasible(first);
        next[depth] = feasible(c + 1);
        graph.forNeighborsOf(u, [&](NetworKit::node v) { blocked[colors[v]] = false; });
        if (c > limit) {
            return false;
        }
        colors[u] = c;
        prefix[depth + 1] = std::max(prefix[depth], c);
        ++depth;
        return true;
    }

    void forwards() {
        if (depth > 0) {
            // BACKWARDS chose this vertex, so dynamic reordering starts after it.
            assign(next[depth]);
        }
        if (dynamic) {
            dynamic->prepare(order, colors);
        }
        while (depth < order.size()) {
            if (dynamic) {
                const auto u = dynamic->select();
                const auto j = rank[u];
                std::swap(order[depth], order[j]);
                rank[order[j]] = j;
                rank[u] = depth;
            }
            const auto u = order[depth];
            if (!assign(1)) {
                return;
            }
            if (dynamic) {
                dynamic->prohibit(u, colors[u]);
            }
        }

        for (auto u : order) {
            best[u] = colors[u];
        }
        upper = prefix.back();
        // The first occurrence of the new strict bound is the resumption point.
        while (depth && prefix[depth] == upper) {
            colors[order[--depth]] = 0;
        }
    }

    // §3.3, Peemöller's correction. For each prohibited color add only its
    // earliest adjacent predecessor, excluding the fixed initial clique.
    void add_representatives(size_t i) {
        graph.forNeighborsOf(order[i], [&](NetworKit::node v) {
            if (rank[v] < i) {
                auto& first = representative[colors[v]];
                first = std::min(first, rank[v]);
            }
        });
        graph.forNeighborsOf(order[i], [&](NetworKit::node v) {
            auto& first = representative[colors[v]];
            if (first != NetworKit::none) {
                if (first >= lower) {
                    pending[first] = true;
                }
                first = NetworKit::none;
            }
        });
    }

    bool backwards() {
        if (use_representatives) {
            add_representatives(depth);
        } else if (closure) {
            for (size_t i = 0; i < depth; ++i) {
                pending[i] = pending[i] || (*closure)[i][depth];
            }
        }
        while (depth) {
            const auto i = --depth;
            colors[order[i]] = 0;
            if ((use_representatives || closure) && !pending[i]) {
                continue;
            }
            pending[i] = false;
            if (use_representatives) {
                add_representatives(i);
            }
            if (next[i] < upper && next[i] <= prefix[i] + 1) {
                return true;
            }
        }
        return false;
    }
};

void BrownEnumerationVertexColoring::run() {
    hasRun = false;
    ColoringSearch search(graph, greedy_largest_first(graph));
    finish(search.solve());
}

void ChristofidesEnumerationVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::node> order;
    for (auto u : graph.nodeRange()) {
        order.push_back(u);
    }
    ColoringSearch search(graph, std::move(order));
    search.christofides(closure);
    finish(search.solve());
}

const std::vector<std::vector<bool>>&
ChristofidesEnumerationVertexColoring::getTransitiveClosure() const {
    assureFinished();
    return closure;
}

void BrelazEnumerationVertexColoring::run() {
    hasRun = false;
    // Brélaz §§1–2. Compare the cliques starting the two first-fit orders.
    // The i-th new color at position i requires adjacency to all earlier vertices.
    auto bounds = [](const SequentialColoring &coloring) {
        const auto& [order, colors] = coloring;
        NetworKit::count clique = 0, upper = 0;
        for (auto u : order) {
            upper = std::max(upper, colors[u]);
        }
        while (clique < order.size() && colors[order[clique]] == clique + 1) {
            ++clique;
        }
        return std::pair(clique, upper);
    };
    auto initial = dsatur(graph);
    SequentialColoring matula;
    matula.order = smallest_last(graph);
    matula.colors = first_fit(graph, matula.order);
    auto [clique, upper] = bounds(initial);
    const auto [other_clique, other_upper] = bounds(matula);
    if (other_clique > clique || (other_clique == clique && other_upper < upper)) {
        initial = std::move(matula);
        clique = other_clique;
        upper = other_upper;
    }
    if (clique == upper) {
        finish(initial.colors);
        return;
    }
    ColoringSearch search(graph, std::move(initial.order));
    search.brelaz(clique, upper);
    finish(search.solve());
}

void KormanEnumerationVertexColoring::run() {
    hasRun = false;
    ColoringSearch search(graph, greedy_largest_first(graph));
    search.korman();
    finish(search.solve());
}

} /* namespace Koala */
