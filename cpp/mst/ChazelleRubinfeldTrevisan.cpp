#include <bit>

#include <algorithm>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <vector>

#include <boost/multiprecision/cpp_bin_float.hpp>
#include <networkit/auxiliary/Random.hpp>

#include "./MinimumSpanningTreeInternal.hpp"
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

// A sum of at most 2^64 integer weights needs 96 bits. Its product
// with a float tolerance needs at most 120. Round only the final answer.
static NetworKit::edgeweight checked_weight(
    const boost::multiprecision::cpp_bin_float_50 &weight, float eps) {
    auto result = static_cast<NetworKit::edgeweight>(weight);
    if (abs(weight - result) > weight * eps) {
        throw std::range_error("No representable MST weight within the requested tolerance");
    }
    return result;
}

NetworKit::edgeweight mst_exact_weight(
    const MstMinor &G, const std::vector<NetworKit::edgeid> &ids, float eps) {
    boost::multiprecision::cpp_bin_float_50 weight = 0;
    for (auto id : ids) weight += G.edges[id].weight;
    return checked_weight(weight, eps);
}

class CrtSampler {
    const NetworKit::Graph& G;
    std::vector<NetworKit::node> live;

    NetworKit::node draw() const {
        auto i = Aux::Random::integer(G.numberOfNodes() - 1);
        return live.empty() ? i : live[i];
    }

    // Lemma 4. One cutoff for all thresholds. Missing the top eps/(4w)
    // fraction of the degrees has probability at most 1/16.
    NetworKit::count estimate_degree(NetworKit::count cap) const {
        // 3 > ln(16). In the sampling branch 3 cap < w r < n.
        auto draws = 3 * cap;
        NetworKit::count cutoff = 0;
        for (NetworKit::count j = 0; j < draws; ++j) {
            cutoff = std::max(cutoff, G.degree(draw()));
        }
        return cutoff;
    }

    long double estimate_components(
        unsigned int threshold, NetworKit::count r, NetworKit::count cap,
        NetworKit::count cutoff) const {
        // Summing up to 2^64 nonnegative terms can lose even a constant
        // fraction of the answer in native floating point.
        boost::multiprecision::cpp_bin_float_50 sum = 0;
        for (NetworKit::count j = 0; j < r; ++j) {
            sum += mst_local_beta(
                G, draw(), threshold, cap, cutoff, [] { return Aux::Random::integer(1) != 0; });
        }
        return static_cast<long double>(G.numberOfNodes() * sum / (2 * r));
    }

 public:
    explicit CrtSampler(const NetworKit::Graph &G) : G(G) {
        if (G.upperNodeIdBound() != G.numberOfNodes()) {
            for (auto u : G.nodeRange()) live.push_back(u);
        }
    }

    // Claim 5 and Fig. 2. Bound the variance of the sum, so r is
    // independent of the number of thresholds (Theorem 6).
    NetworKit::edgeweight estimate(unsigned int w, float eps, NetworKit::count r) const {
        auto scale = boost::multiprecision::cpp_bin_float_50(4) * w / eps;
        auto cap = static_cast<NetworKit::count>(ceil(scale));
        auto cutoff = estimate_degree(cap);
        boost::multiprecision::cpp_bin_float_50 weight = G.numberOfNodes() - w;
        for (unsigned int i = 1; i < w; ++i) {
            weight += estimate_components(i, r, cap, cutoff);
        }
        return static_cast<NetworKit::edgeweight>(weight);
    }
};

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
    auto trials = ceil(boost::multiprecision::cpp_bin_float_50(64) / eps / eps);
    if (n == 1 || w == 1) {
        tree_weight = checked_weight(n - 1, eps);
    } else if (w * trials >= n) {
        // §3.2. Expected O(d n) exact work fits the sampling budget here.
        // This also covers counters too large for NetworKit::count.
        MstInput data(input);
        tree_weight = mst_exact_weight(data.original, data.kkt(), eps);
    } else {
        tree_weight = CrtSampler(input).estimate(w, eps, static_cast<NetworKit::count>(trials));
    }
    hasRun = true;
}

}  // namespace Koala
