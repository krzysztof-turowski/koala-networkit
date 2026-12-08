#pragma once

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/** Combine Boolean edge constraints by conjunction. */
struct BooleanAndMonoid {
    using Value = bool;

    /** Return true, the identity for conjunction. */
    static constexpr Value identity() { return true; }

    /** Return the conjunction of the two constraints. */
    static constexpr Value combine(bool a, bool b) { return a && b; }
};

/**
 * Add edge contributions to the cardinality objective.
 *
 * @tparam Maximize True to prefer larger totals, false to prefer smaller totals.
 */
template <bool Maximize>
struct CardinalityMonoid {
    using Value = NetworKit::count;

    /** Return zero, the identity for addition. */
    static constexpr Value identity() { return 0; }

    /** Return the sum of two cardinalities, throwing on overflow. */
    static Value combine(Value a, Value b) {
        if (b > std::numeric_limits<Value>::max() - a)
            throw std::overflow_error("ECC cardinality overflow");
        return a + b;
    }

    /** Return whether the first objective value is strictly better. */
    static bool better(Value a, Value b) { return Maximize ? a > b : a < b; }
};

/**
 * Extend the assignment space by one domain.
 *
 * @param a Number of assignments to the preceding variables.
 * @param b Number of labels in the new domain.
 * @return The number of joint assignments.
 * @throws std::length_error If the product exceeds the index range.
 */
inline std::size_t checkedECCProduct(std::size_t a, std::size_t b) {
    if (a && b > std::numeric_limits<std::size_t>::max() / a)
        throw std::length_error("ECC assignment space exceeds index range");
    return a * b;
}

/** Return the tuple of neutral elements for the supplied constraint monoids. */
template <class Monoids>
auto eccConstraintIdentities(const Monoids &monoids) {
    return std::apply([](const auto &...m) { return std::make_tuple(m.identity()...); }, monoids);
}

/** Combine corresponding components of two tuples using their constraint monoids. */
template <class Monoids, class Values>
Values composeECCConstraints(const Monoids &monoids, const Values &a, const Values &b) {
    return [&]<std::size_t... I>(std::index_sequence<I...>) {
        return Values{std::get<I>(monoids).combine(std::get<I>(a), std::get<I>(b))...};
    }(std::make_index_sequence<std::tuple_size_v<Values>>{});
}

/**
 * Charge a selected vertex to the incident edge with the smallest opposite endpoint.
 *
 * A loop can receive one charge. Isolated vertices have no incident edge and contribute
 * nothing to the edge objective. Their membership is fixed by the problem's label domain.
 */
class ECCVertexCardinality {
 public:
    /**
     * Choose the incident edge that receives each nonisolated vertex's contribution.
     *
     * @param graph Undirected graph whose edges will be evaluated.
     */
    void prepare(const NetworKit::Graph &graph) {
        designated.assign(graph.upperNodeIdBound(), NetworKit::none);
        for (auto v : graph.nodeRange())
            for (auto u : graph.neighborRange(v))
                designated[v] = std::min(designated[v], u);
    }

    /**
     * @param v Vertex of the prepared graph.
     * @return True if v has no incident edge.
     */
    bool isolated(NetworKit::node v) const { return designated[v] == NetworKit::none; }

    /**
     * Count the selected endpoints charged to an original edge.
     *
     * @param u First endpoint.
     * @param v Second endpoint, equal to u for a loop.
     * @param select_u Whether u is selected.
     * @param select_v Whether v is selected.
     * @return Number of distinct selected endpoints charged here.
     */
    NetworKit::count evaluate(
        NetworKit::node u, NetworKit::node v, bool select_u, bool select_v) const {
        return (select_u && designated[u] == v) + (u != v && select_v && designated[v] == u);
    }

 private:
    std::vector<NetworKit::node> designated;
};

}  // namespace Koala
