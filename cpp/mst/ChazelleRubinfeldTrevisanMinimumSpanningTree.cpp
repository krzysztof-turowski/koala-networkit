#include <bit>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include <networkit/auxiliary/Random.hpp>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

static long double local_beta(
    const NetworKit::Graph &G, NetworKit::node root, unsigned int threshold,
    NetworKit::count cap, NetworKit::count cutoff) {
    if (cap <= 1 || G.degree(root) > cutoff) return 0;
    if (!G.degree(root)) return 2;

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
                if (!Aux::Random::integer(1)) return 0;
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

// Compute ceil(a / b) even if long double has only 53 significand bits.
// For w >= 2, any trial count reaching 2^63 already implies exact KKT.
static NetworKit::count sample_count(long double a, long double b) {
    if (a >= 0x1p63L * b) return NetworKit::none;
    // Split the quotient into 32-bit parts. A division can round onto an
    // integer from either side, so check the residual before accepting it.
    auto block = 0x1p32L * b;
    auto high = std::floor(a / block);
    if (std::fma(high, block, -a) > 0) --high;
    auto remainder = std::fmod(a, block);
    auto low = std::ceil(remainder / b);
    if (std::fma(low, b, -remainder) < 0) ++low;
    return (static_cast<NetworKit::count>(high) << 32) + static_cast<NetworKit::count>(low);
}

// Sum nonnegative estimates in logarithmic depth, keeping the draw order.
static long double pairwise_sum(
    NetworKit::count begin, NetworKit::count end, const auto &term) {
    if (end - begin == 1) return term(begin);
    auto middle = begin + (end - begin) / 2;
    auto left = pairwise_sum(begin, middle, term);
    return left + pairwise_sum(middle, end, term);
}

static long double add_weight(long double sum, NetworKit::edgeweight weight) {
    auto next = sum + weight;
    // Small integer sums are exact. Once sum >= weight, next and sum are
    // within a factor of two, so their difference is exact (Sterbenz's lemma).
    if (next - sum != weight) {
        throw std::range_error("Rounding during MST weight accumulation");
    }
    return next;
}

static NetworKit::edgeweight checked_weight(long double weight, float eps) {
    auto result = static_cast<NetworKit::edgeweight>(weight);
    if (std::fma(weight, eps, -std::abs(weight - result)) < 0) {
        throw std::range_error("No representable MST weight within the requested tolerance");
    }
    return result;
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
    auto r = sample_count(64, static_cast<long double>(eps) * eps);
    if (n == 1 || w == 1) {
        if (std::bit_width(n - 1) > std::numeric_limits<long double>::digits +
                std::countr_zero(n - 1)) {
            throw std::range_error("Rounding during MST weight conversion to long double");
        }
        tree_weight = checked_weight(n - 1, eps);
    } else if (r > (n - 1) / w) {
        // §3.2. Expected O(d n) exact work fits the sampling budget here.
        // This also covers counters too large for NetworKit::count.
        std::vector<NetworKit::node> vertices;
        const auto edges = collect_edges(input, vertices);
        long double weight = 0;
        for (auto id : KargerKleinTarjanMinimumSpanningTree::solve(edges, vertices)) {
            weight = add_weight(weight, edges[id].weight);
        }
        tree_weight = checked_weight(weight, eps);
    } else {
        std::vector<NetworKit::node> live;
        if (input.upperNodeIdBound() != n) {
            for (auto u : input.nodeRange()) live.push_back(u);
        }
        auto draw = [&] {
            auto i = Aux::Random::integer(n - 1);
            return live.empty() ? i : live[i];
        };

        // Lemma 4. Use one cutoff for all thresholds. Since 3 > ln(16),
        // the chance of missing the top eps/(4w) fraction is below 1/16.
        auto cap = sample_count(4.0L * w, eps);
        NetworKit::count cutoff = 0;
        for (NetworKit::count j = 0; j < 3 * cap; ++j) {
            cutoff = std::max(cutoff, input.degree(draw()));
        }

        // Claim 5 and Fig. 2. Theorem 6 bounds the variance of the sum,
        // so each threshold uses the same number of fresh roots.
        auto components = pairwise_sum(1, w, [&](unsigned int i) {
            auto sum = pairwise_sum(0, r, [&](auto) {
                return local_beta(input, draw(), i, cap, cutoff);
            });
            return n * sum / (2 * r);
        });
        tree_weight = static_cast<NetworKit::edgeweight>((n - w) + components);
    }
    hasRun = true;
}

}  // namespace Koala
