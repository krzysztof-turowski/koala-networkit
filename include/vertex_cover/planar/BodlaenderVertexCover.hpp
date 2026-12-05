#pragma once

#include <array>
#include <set>
#include <tuple>
#include <vector>

#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderECC.hpp"

namespace Koala {

/** Edge condition composition for vertex cover. */
class BodlaenderVertexCover {
 public:
    using VertexLabel = unsigned char;
    using EdgeLabel = unsigned char;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid>;
    using ConstraintValues = std::tuple<bool>;
    using ObjectiveMonoid = CardinalityMonoid<false>;
    using Solution = std::set<NetworKit::node>;

    void prepare(const NetworKit::Graph &graph) { cardinality.prepare(graph); }
    std::vector<VertexLabel> vertexLabels(NetworKit::node v) const {
        if (cardinality.isolated(v)) return {0};
        return {0, 1};
    }
    std::array<EdgeLabel, 1> edgeLabels(NetworKit::node, NetworKit::node) const { return {0}; }
    ConstraintValues val(
        NetworKit::node, NetworKit::node, VertexLabel x, VertexLabel y, EdgeLabel) const {
        return {x || y};
    }
    NetworKit::count valObjective(
        NetworKit::node u, NetworKit::node v, VertexLabel x, VertexLabel y, EdgeLabel) const {
        return cardinality.evaluate(u, v, isSelected(u, x), isSelected(v, y));
    }
    bool isSelected(NetworKit::node, VertexLabel x) const { return x != 0; }
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }
    bool isMaximization() const { return false; }
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
        return BakerLayerLayout::vertexCover(epsilon, n);
    }

 private:
    ECCVertexCardinality cardinality;
};

}  // namespace Koala
