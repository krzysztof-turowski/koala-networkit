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

namespace ECC {
inline std::size_t checkedProduct(std::size_t a, std::size_t b) {
    if (a && b > std::numeric_limits<std::size_t>::max() / a)
        throw std::length_error("ECC assignment space exceeds index range");
    return a * b;
}

template <class Monoids>
auto identities(const Monoids &monoids) {
    return std::apply([](const auto &...m) { return std::make_tuple(m.identity()...); }, monoids);
}

template <class Monoids, class Values>
Values compose(const Monoids &monoids, const Values &a, const Values &b) {
    return [&]<std::size_t... I>(std::index_sequence<I...>) {
        return Values{std::get<I>(monoids).combine(std::get<I>(a), std::get<I>(b))...};
    }(std::make_index_sequence<std::tuple_size_v<Values>>{});
}
}  // namespace ECC

/** Charge each nonisolated selected vertex to one original incident edge (including loops). */
class ECCVertexCardinality {
 public:
    using node = NetworKit::node;
    void prepare(const NetworKit::Graph &G) {
        designated.assign(G.upperNodeIdBound(), NetworKit::none);
        for (auto v : G.nodeRange())
            for (auto u : G.neighborRange(v))
                designated[v] = std::min(designated[v], u);
    }
    bool isolated(node v) const { return designated[v] == NetworKit::none; }
    NetworKit::count evaluate(node u, node v, bool selectU, bool selectV) const {
        return (selectU && designated[u] == v) + (u != v && selectV && designated[v] == u);
    }

 private:
    std::vector<node> designated;
};

}  // namespace Koala
