#pragma once

#include <array>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderECC.hpp"

namespace Koala {

/** Edge condition composition for dominating set. */
class BodlaenderDominatingSet {
 public:
    using VertexLabel = NetworKit::node;
    using EdgeLabel = unsigned char;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid>;
    using ConstraintValues = std::tuple<bool>;
    using ObjectiveMonoid = CardinalityMonoid<false>;
    using Solution = std::set<NetworKit::node>;

    void setRequiredVertices(std::vector<bool> mask) { required = std::move(mask); }
    void prepare(const NetworKit::Graph &graph);
    const std::vector<NetworKit::node> &vertexLabels(NetworKit::node v) const { return domains[v]; }
    std::array<EdgeLabel, 1> edgeLabels(NetworKit::node, NetworKit::node) const { return {0}; }
    ConstraintValues val(
        NetworKit::node u, NetworKit::node v, VertexLabel x, VertexLabel y, EdgeLabel) const {
        return {u == v || ((x != v || y == v) && (y != u || x == u))};
    }
    NetworKit::count valObjective(
        NetworKit::node u, NetworKit::node v, VertexLabel x, VertexLabel y, EdgeLabel) const {
        return cardinality.evaluate(u, v, isSelected(u, x), isSelected(v, y));
    }
    bool isSelected(NetworKit::node v, VertexLabel x) const { return v == x; }
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }
    bool isMaximization() const { return false; }
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
        return BakerLayerLayout::dominatingSet(epsilon, n);
    }

 private:
    ECCVertexCardinality cardinality;
    std::vector<bool> required;
    std::vector<std::vector<NetworKit::node>> domains;
};

}  // namespace Koala
