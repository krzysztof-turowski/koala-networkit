#pragma once

#include <array>
#include <set>
#include <tuple>
#include <vector>

#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderECC.hpp"

namespace Koala {

/**
 * Edge condition composition for minimum vertex cover.
 *
 * A binary vertex label records membership. Each edge requires a selected endpoint.
 * Selected nonisolated vertices contribute one unit at a designated incident edge.
 *
 * @see BodlaenderFixedTreewidthScheme
 */
class BodlaenderVertexCover {
 public:
    using VertexLabel = unsigned char;
    using EdgeLabel = unsigned char;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid>;
    using ConstraintValues = std::tuple<bool>;
    using ObjectiveMonoid = CardinalityMonoid<false>;
    using Solution = std::set<NetworKit::node>;

    /** Return bands with one shared level for vertex cover. */
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n);

    /** Choose the incident edges used to count selected vertices. */
    void prepare(const NetworKit::Graph &graph) { cardinality.prepare(graph); }

    /** Return the membership labels for v, fixing the optimal choice for an isolated vertex. */
    std::vector<VertexLabel> vertexLabels(NetworKit::node v) const {
        if (cardinality.isolated(v)) return {0};
        return {0, 1};
    }

    /** Return the singleton edge-label domain. */
    std::array<EdgeLabel, 1> edgeLabels(NetworKit::node, NetworKit::node) const { return {0}; }

    /** Return whether at least one endpoint is selected. */
    ConstraintValues evaluateConstraints(
        NetworKit::node, NetworKit::node, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return {f_v || f_w};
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
     * @return False to minimize the vertex cover cardinality.
     */
    bool isMaximization() const { return false; }

 private:
    ECCVertexCardinality cardinality;
};

}  // namespace Koala
