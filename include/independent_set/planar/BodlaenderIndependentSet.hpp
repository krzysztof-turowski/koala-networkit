#pragma once

#include <array>
#include <set>
#include <tuple>
#include <vector>

#include "techniques/bodlaender/BodlaenderECC.hpp"

namespace Koala {

/** Edge condition composition for independent set. */
class BodlaenderIndependentSet {
 public:
    using VertexLabel = unsigned char;
    using EdgeLabel = unsigned char;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid>;
    using ConstraintValues = std::tuple<bool>;
    using ObjectiveMonoid = CardinalityMonoid<true>;
    using Solution = std::vector<NetworKit::node>;

    void prepare(const NetworKit::Graph &graph) { cardinality.prepare(graph); }
    std::vector<VertexLabel> vertexLabels(NetworKit::node v) const {
        if (cardinality.isolated(v)) return {1};
        return {0, 1};
    }
    std::array<EdgeLabel, 1> edgeLabels(NetworKit::node, NetworKit::node) const { return {0}; }
    ConstraintValues evaluateConstraints(
        NetworKit::node, NetworKit::node, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return {!(f_v && f_w)};
    }
    NetworKit::count evaluateObjective(
        NetworKit::node v, NetworKit::node w, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return cardinality.evaluate(v, w, isSelected(v, f_v), isSelected(w, f_w));
    }
    bool isSelected(NetworKit::node, VertexLabel f_v) const { return f_v != 0; }
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }
    bool isMaximization() const { return true; }

 private:
    ECCVertexCardinality cardinality;
};

}  // namespace Koala
