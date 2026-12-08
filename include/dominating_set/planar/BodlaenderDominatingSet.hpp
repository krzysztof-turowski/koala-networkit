#pragma once

#include <array>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderECC.hpp"

namespace Koala {

/**
 * Edge condition composition for minimum dominating set.
 *
 * Each vertex names a dominator in its closed neighborhood. Each edge checks whether an
 * endpoint named by its neighbor selects itself. Bag assignment counts depend on vertex degrees.
 * Selected nonisolated vertices contribute one unit at a designated incident edge.
 *
 * @see BodlaenderFixedTreewidthScheme
 */
class BodlaenderDominatingSet {
 public:
    using VertexLabel = NetworKit::node;
    using EdgeLabel = unsigned char;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid>;
    using ConstraintValues = std::tuple<bool>;
    using ObjectiveMonoid = CardinalityMonoid<false>;
    using Solution = std::set<NetworKit::node>;

    /** Return core bands with a halo on each side for dominating set. */
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n);

    /**
     * Set the domination obligations for the next solve.
     *
     * @param mask Vertex-ID-indexed mask covering upperNodeIdBound(), or empty to require
     *             every vertex. An optional vertex may be selected to dominate a neighbor.
     */
    void setRequiredVertices(std::vector<bool> mask) { required = std::move(mask); }

    /** Initialize the vertex label domains and cardinality charges for this graph. */
    void prepare(const NetworKit::Graph &graph);

    /**
     * Return the allowed dominators of v, including the optional undominated label when
     * applicable.
     */
    const std::vector<NetworKit::node>& vertexLabels(NetworKit::node v) const { return domains[v]; }

    /** Return the singleton edge-label domain. */
    std::array<EdgeLabel, 1> edgeLabels(NetworKit::node, NetworKit::node) const { return {0}; }

    /** Return whether each endpoint named as a dominator is selected. */
    ConstraintValues evaluateConstraints(
        NetworKit::node v, NetworKit::node w, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return {v == w || ((f_v != w || f_w == w) && (f_w != v || f_v == v))};
    }

    /** Return the cardinality contribution charged to this labeled edge. */
    NetworKit::count evaluateObjective(
        NetworKit::node v, NetworKit::node w, VertexLabel f_v, VertexLabel f_w, EdgeLabel) const {
        return cardinality.evaluate(v, w, isSelected(v, f_v), isSelected(w, f_w));
    }

    /** Return whether the label selects the vertex itself. */
    bool isSelected(NetworKit::node v, VertexLabel f_v) const { return v == f_v; }

    /** Return whether the accumulated constraints are satisfied. */
    bool accepts(const ConstraintValues &c) const { return std::get<0>(c); }

    /** Return whether the partial constraints can still be satisfied. */
    bool canExtend(const ConstraintValues &c) const { return accepts(c); }

    /**
     * @return False to minimize the dominating set cardinality.
     */
    bool isMaximization() const { return false; }

 private:
    ECCVertexCardinality cardinality;
    std::vector<bool> required;
    std::vector<std::vector<NetworKit::node>> domains;
};

}  // namespace Koala
