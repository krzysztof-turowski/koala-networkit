#pragma once

#include <array>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "techniques/BakerLayerLayout.hpp"
#include "techniques/BodlaenderECC.hpp"

namespace Koala {

/** Edge condition composition for dominating set. */
class BodlaenderDominatingSet {
 public:
    using node = NetworKit::node;
    using VertexLabel = node;
    using EdgeLabel = unsigned char;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid>;
    using ConstraintValues = std::tuple<bool>;
    using ObjectiveMonoid = CardinalityMonoid<false>;
    using Solution = std::set<node>;

    void setRequiredVertices(std::vector<bool> mask) { required = std::move(mask); }
    void prepare(const NetworKit::Graph &G);
    const std::vector<node> &vertexLabels(node v) const { return domains[v]; }
    std::array<EdgeLabel, 1> edgeLabels(node, node) const { return {0}; }
    ConstraintValues val(node u, node v, VertexLabel x, VertexLabel y, EdgeLabel) const {
        return {u == v || ((x != v || y == v) && (y != u || x == u))};
    }
    NetworKit::count valObjective(node u, node v, VertexLabel x, VertexLabel y, EdgeLabel) const {
        return cardinality.evaluate(u, v, isSelected(u, x), isSelected(v, y));
    }
    bool isSelected(node v, VertexLabel x) const { return v == x; }
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }
    bool isMaximization() const { return false; }
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
        return BakerLayerLayout::dominatingSet(epsilon, n);
    }

 private:
    ECCVertexCardinality cardinality;
    std::vector<bool> required;
    std::vector<std::vector<node>> domains;
};

}  // namespace Koala
