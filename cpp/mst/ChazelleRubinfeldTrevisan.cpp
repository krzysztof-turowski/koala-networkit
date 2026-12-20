#include <bit>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <vector>

#include <networkit/auxiliary/Random.hpp>

#include "detail/CrtSearch.hpp"
#include "detail/MstGraph.hpp"
#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

// A trial cannot afford a graph-sized visited array. Chaining with a random
// odd multiply-shift multiplier gives expected O(1) probes for any fixed BFS.
// Queue order (and thus the search) is independent of collisions.
class CrtQueue {
    struct Entry {
        NetworKit::node vertex;
        NetworKit::index next;
    };
    std::vector<Entry> queue;
    std::vector<NetworKit::index> first;
    std::uint64_t multiplier = Aux::Random::integer() | 1;

    std::size_t bucket(NetworKit::node u) const {
        return (u * multiplier) >> (64 - std::countr_zero(first.size()));
    }

 public:
    CrtQueue() : first(4, NetworKit::none) {}

    NetworKit::node operator[](std::size_t i) const { return queue[i].vertex; }
    std::size_t size() const { return queue.size(); }

    NetworKit::index position(NetworKit::node u) const {
        for (auto i = first[bucket(u)]; i != NetworKit::none; i = queue[i].next) {
            if (queue[i].vertex == u) return i;
        }
        return NetworKit::none;
    }

    void push(NetworKit::node u) {
        if (queue.size() == first.size()) {
            first.assign(2 * first.size(), NetworKit::none);
            for (std::size_t i = 0; i < queue.size(); ++i) {
                auto& head = first[bucket(queue[i].vertex)];
                queue[i].next = head;
                head = i;
            }
        }
        auto& head = first[bucket(u)];
        queue.push_back({u, head});
        head = queue.size() - 1;
    }
};

long double mst_local_beta(
    const NetworKit::Graph &G, NetworKit::node root, unsigned int threshold,
    NetworKit::count cap, NetworKit::count cutoff, const std::function<bool()> &heads) {
    if (cap <= 1 || G.degree(root) > cutoff) return 0;
    if (!G.degree(root)) return 2;
    CrtQueue queue;
    queue.push(root);
    NetworKit::count budget = 0, edges = 0;
    for (std::size_t i = 0; i < queue.size(); ++i) {
        auto u = queue[i];
        for (NetworKit::index j = 0; j < G.degree(u); ++j) {
            auto [v, w] = G.getIthNeighborWithWeight(u, j);
            // Each rejected incidence is a private loop, as in the audit.
            // NetworKit also stores an actual loop just once. Both contribute
            // two to virtual degree and one to the virtual edge count.
            if (w > threshold) v = u;
            auto pos = queue.position(v);
            if (pos < i) continue;  // Reverse of an already counted edge.
            if (i == 0) {
                budget += v == u ? 2 : 1;
            } else if (edges == budget) {
                // Flip only when a further distinct edge really exists.
                if (!heads()) return 0;
                budget *= 2;
            }
            ++edges;
            if (pos == NetworKit::none) {
                if (queue.size() + 1 >= cap || G.degree(v) > cutoff) return 0;
                queue.push(v);
            }
        }
    }
    return static_cast<long double>(budget) / edges;
}

ChazelleRubinfeldTrevisanMinimumSpanningTree::ChazelleRubinfeldTrevisanMinimumSpanningTree(
    NetworKit::Graph &graph) : input(graph) {}

void ChazelleRubinfeldTrevisanMinimumSpanningTree::run() {
    hasRun = false;
    throw std::runtime_error("MST weight estimation needs a weight bound");
}

const NetworKit::Graph& ChazelleRubinfeldTrevisanMinimumSpanningTree::getForest() const {
    throw std::runtime_error("MST weight estimation does not produce a forest");
}

NetworKit::edgeweight ChazelleRubinfeldTrevisanMinimumSpanningTree::getTreeWeight() const {
    assureFinished();
    return tree_weight;
}

void ChazelleRubinfeldTrevisanMinimumSpanningTree::run(unsigned int w, float eps) {
    hasRun = false;
    if (input.isDirected() || !input.numberOfNodes()) {
        throw std::runtime_error("MST estimation requires a connected undirected graph");
    }
    if (!w || !(eps > 0 && eps < 0.5f)) {
        throw std::runtime_error("Expected w >= 1 and 0 < eps < 1/2");
    }
    auto n = input.numberOfNodes();
    long double trials = std::ceil(64.0L / eps / eps);
    long double scale = 4.0L * w / eps;
    long double samples = std::ceil(scale * std::log(16.0L));
    if (n == 1 || w == 1) {
        tree_weight = n - 1;
    } else if (2ULL * w >= n || std::max(trials, samples) >= std::ldexp(1.0L, 64)) {
        // §3.2. Linear expected work also fits if either sample counter
        // would overflow, since then w/eps^2 is at least a constant times n.
        MstInput data(input);
        long double weight = 0;
        for (auto id : data.kkt()) weight += data.original.edges[id].weight;
        tree_weight = weight;
    } else {
        std::vector<NetworKit::node> live;
        if (input.upperNodeIdBound() != n) {
            for (auto u : input.nodeRange()) live.push_back(u);
        }
        auto draw = [&]() {
            auto i = Aux::Random::integer(n - 1);
            return live.empty() ? i : live[i];
        };
        // Lemma 4, once for all thresholds. Missing the top eps/(4w)
        // fraction has probability at most 1/16.
        auto cap = static_cast<NetworKit::count>(std::ceil(scale));
        auto draws = static_cast<NetworKit::count>(samples);
        NetworKit::count cutoff = 0;
        for (NetworKit::count j = 0; j < draws; ++j) {
            cutoff = std::max(cutoff, input.degree(draw()));
        }
        // Claim 5 and Fig. 2. Bound the variance of the SUM, so the trial
        // count per threshold is independent of w (Theorem 6).
        long double estimate = n - w;
        auto r = static_cast<NetworKit::count>(trials);
        for (unsigned int i = 1; i < w; ++i) {
            long double sum = 0;
            for (NetworKit::count j = 0; j < r; ++j) {
                sum += mst_local_beta(
                    input, draw(), i, cap, cutoff, [] { return Aux::Random::integer(1) != 0; });
            }
            estimate += n * sum / (2 * trials);
        }
        tree_weight = estimate;
    }
    hasRun = true;
}

}  // namespace Koala
