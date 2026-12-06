#pragma once

#include <array>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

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
    ConstraintValues evaluateConstraints(
        NetworKit::node v, NetworKit::node w, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return {v == w || ((f_v != w || f_w == w) && (f_w != v || f_v == v))};
    }
    NetworKit::count evaluateObjective(
        NetworKit::node v, NetworKit::node w, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return cardinality.evaluate(v, w, isSelected(v, f_v), isSelected(w, f_w));
    }
    bool isSelected(NetworKit::node v, VertexLabel f_v) const { return v == f_v; }
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }
    bool isMaximization() const { return false; }

 private:
    ECCVertexCardinality cardinality;
    std::vector<bool> required;
    std::vector<std::vector<NetworKit::node>> domains;
};

}  // namespace Koala
