#pragma once

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

struct BooleanAndMonoid {
    using Value = bool;
    static constexpr Value identity() { return true; }
    static constexpr Value combine(bool a, bool b) { return a && b; }
};

template <bool Maximize>
struct CardinalityMonoid {
    using Value = NetworKit::count;
    static constexpr Value identity() { return 0; }
    static Value combine(Value a, Value b) {
        if (b > std::numeric_limits<Value>::max() - a)
            throw std::overflow_error("ECC cardinality overflow");
        return a + b;
    }
    static bool better(Value a, Value b) { return Maximize ? a > b : a < b; }
};

inline std::size_t checkedECCProduct(std::size_t a, std::size_t b) {
    if (a && b > std::numeric_limits<std::size_t>::max() / a)
        throw std::length_error("ECC assignment space exceeds index range");
    return a * b;
}

template <class Monoids>
auto eccConstraintIdentities(const Monoids &monoids) {
    return std::apply([](const auto &...m) { return std::make_tuple(m.identity()...); }, monoids);
}

template <class Monoids, class Values>
Values composeECCConstraints(const Monoids &monoids, const Values &a, const Values &b) {
    return [&]<std::size_t... I>(std::index_sequence<I...>) {
        return Values{std::get<I>(monoids).combine(std::get<I>(a), std::get<I>(b))...};
    }(std::make_index_sequence<std::tuple_size_v<Values>>{});
}

/** Charge each nonisolated selected vertex to one original incident edge (including loops). */
class ECCVertexCardinality {
 public:
    void prepare(const NetworKit::Graph &graph) {
        designated.assign(graph.upperNodeIdBound(), NetworKit::none);
        for (auto v : graph.nodeRange())
            for (auto u : graph.neighborRange(v))
                designated[v] = std::min(designated[v], u);
    }
    bool isolated(NetworKit::node v) const { return designated[v] == NetworKit::none; }
    NetworKit::count evaluate(
        NetworKit::node u, NetworKit::node v, bool select_u, bool select_v) const {
        return (select_u && designated[u] == v) + (u != v && select_v && designated[v] == u);
    }

 private:
    std::vector<NetworKit::node> designated;
};

}  // namespace Koala
