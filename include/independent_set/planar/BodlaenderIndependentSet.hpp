#pragma once

#include <array>
#include <set>
#include <tuple>
#include <vector>

#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderECC.hpp"

namespace Koala {

/**
 * Edge condition composition for maximum independent set.
 *
 * A binary vertex label records membership. Each edge forbids selecting both endpoints.
 * Selected nonisolated vertices contribute one unit at a designated incident edge.
 *
 * @see BodlaenderFixedTreewidthScheme
 */
class BodlaenderIndependentSet {
 public:
    using VertexLabel = unsigned char;
    using EdgeLabel = unsigned char;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid>;
    using ConstraintValues = std::tuple<bool>;
    using ObjectiveMonoid = CardinalityMonoid<true>;
    using Solution = std::vector<NetworKit::node>;

    /** Return bands separated by one deleted level for independent set. */
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n);

    /** Choose the incident edges used to count selected vertices. */
    void prepare(const NetworKit::Graph &graph) { cardinality.prepare(graph); }

    /** Return the membership labels for v, fixing the optimal choice for an isolated vertex. */
    std::vector<VertexLabel> vertexLabels(NetworKit::node v) const {
        if (cardinality.isolated(v)) return {1};
        return {0, 1};
    }

    /** Return the singleton edge-label domain. */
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

    /** Return whether the accumulated constraints are satisfied. */
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }

    /** Return whether the partial constraints can still be satisfied. */
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }

    /**
     * @return True to maximize the independent-set cardinality.
     */
    bool isMaximization() const { return true; }

 private:
    ECCVertexCardinality cardinality;
};

}  // namespace Koala
