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

    /** Choose the incident edges used to count selected vertices. */
    void prepare(const NetworKit::Graph &graph) { cardinality.prepare(graph); }
    /** Return the membership labels for v, fixing the optimal choice for an isolated vertex. */
    std::vector<VertexLabel> vertexLabels(NetworKit::node v) const {
        if (cardinality.isolated(v)) return {1};
        return {0, 1};
    }
    /** Return the singleton domain of edge labels for this problem. */
    std::array<EdgeLabel, 1> edgeLabels(NetworKit::node, NetworKit::node) const { return {0}; }
    /** Return whether at most one endpoint is selected. */
    ConstraintValues evaluateConstraints(
        NetworKit::node, NetworKit::node, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return {!(f_v && f_w)};
    }
    /** Return the cardinality contribution charged to this labeled edge. */
    NetworKit::count evaluateObjective(
        NetworKit::node v, NetworKit::node w, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return cardinality.evaluate(v, w, isSelected(v, f_v), isSelected(w, f_w));
    }
    /** Return whether the label selects the vertex itself. */
    bool isSelected(NetworKit::node, VertexLabel f_v) const { return f_v != 0; }
    /** Return whether the accumulated edge constraints admit a solution. */
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }
    /** Return whether the partial constraints can still admit a solution. */
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }
    /** Return true when the solver should prefer larger objective values. */
    bool isMaximization() const { return true; }

 private:
    ECCVertexCardinality cardinality;
};

}  // namespace Koala
