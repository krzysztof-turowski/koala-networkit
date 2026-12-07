#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <set>
#include <utility>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"

namespace Koala {

/**
 * Problem adapter for minimum dominating set in the Baker scheme.
 *
 * SELECTED puts the boundary vertex in the dominating set. CERTIFIED records
 * that this slice supplies a selected neighbor. PENDING makes no domination
 * promise and leaves responsibility to another slice. PENDING remains valid
 * even if the represented partial solution happens to dominate the vertex;
 * this relaxation permits a three-way merge split and an O(3^(3k) n) bound.
 * When a shared physical vertex survives on an output boundary, the same
 * three transition codes route no, left, or right certificate ownership.
 * If a cutpoint occurs on both surviving boundaries, a certificate carried
 * by either occurrence certifies the physical vertex on both occurrences.
 */
class BakerDominatingSet {
 public:
    using Value = std::int64_t;
    using Table = BakerSliceTable<Value>;
    using Solution = std::set<NetworKit::node>;

    static constexpr std::size_t SELECTED = 0;
    static constexpr std::size_t CERTIFIED = 1;
    static constexpr std::size_t PENDING = 2;

    /**
     * Mark the vertices requiring domination. A nonempty mask is indexed by
     * graph node ID and must cover upperNodeIdBound(). An empty mask requires
     * every vertex to be dominated.
     */
    void setRequiredVertices(std::vector<bool> required) {
        required_vertices = std::move(required);
    }

    /** Return true when the solver should prefer larger objective values. */
    bool isMaximization() const {
        return false;
    }

    /** Return the number of possible states of one boundary occurrence. */
    NetworKit::count stateCount() const {
        return 3;
    }

    /** Return the contribution of the empty selection. */
    Value identityValue() const {
        return 0;
    }

    /** Return the sentinel for a boundary assignment with no feasible solution. */
    Value infeasibleValue() const {
        return std::numeric_limits<Value>::max() / 4;
    }

    /** Return whether the value denotes an infeasible assignment. */
    bool isInfeasible(Value value) const {
        return value == infeasibleValue();
    }

    /** Return whether the first objective value is strictly preferable to the second. */
    bool better(Value first, Value second) const {
        return first < second;
    }

    /** Return this vertex's contribution to the cardinality in the given state. */
    Value vertexValue(NetworKit::node, std::size_t state) const {
        return state == SELECTED ? 1 : 0;
    }

    /** Return true. Domination is enforced through vertex certificates. */
    bool isValidEdge(
        NetworKit::node, std::size_t,
        NetworKit::node, std::size_t) const {
        return true;
    }

    /** Add two partial cardinalities, propagating infeasibility. */
    Value combineValues(Value first, Value second) const {
        if (isInfeasible(first) || isInfeasible(second)) {
            return infeasibleValue();
        }
        return first + second;
    }

    /** Subtract the contribution of a vertex counted on both boundaries. */
    Value removeDuplicate(
        Value value, NetworKit::node vertex, std::size_t state) const {
        return value - vertexValue(vertex, state);
    }

    /** Populate the leaf table from assignments on the cut and its original edges. */
    void create(const PlanarGraphTools::PlanarEdgeIndex &original_edges, Table &out) const;

    /** Return the cardinality of a feasible leaf assignment, or an empty optional. */
    std::optional<Value> directValue(
        const auto &graph,
        const BakerSliceBoundary &boundary,
        const std::vector<std::size_t> &states) const {
        if (states.size() != boundary.size()) {
            return std::nullopt;
        }

        Value value = identityValue();
        for (std::size_t i = 0; i < boundary.size(); ++i) {
            if (states[i] >= stateCount()) {
                return std::nullopt;
            }
            bool duplicate = false;
            for (std::size_t j = 0; j < i; ++j) {
                if (boundary[i] == boundary[j]) {
                    duplicate = true;
                    if (states[i] != states[j]) {
                        return std::nullopt;
                    }
                }
            }
            if (!duplicate) {
                value = combineValues(
                    value, vertexValue(boundary[i], states[i]));
            }
        }
        for (std::size_t i = 0; i < boundary.size(); ++i) {
            if (states[i] == CERTIFIED&& requires_domination(boundary[i])
                && !has_selected_neighbor(
                    graph, boundary[i], boundary, states)) {
                return std::nullopt;
            }
        }
        return value;
    }

    /** Update the table for coincident boundary heads or an original edge between them. */
    void adjust(
        const PlanarGraphTools::PlanarEdgeIndex &original_edges, const Table &in, Table &out) const;

    /** Return the number of child transitions to examine for each adjusted assignment. */
    NetworKit::count adjustmentCount() const {
        return 3;
    }

    /** Write the child assignment and return true when this adjustment is feasible. */
    bool adjustInputStates(
        const auto &graph,
        const BakerSliceBoundary &boundary,
        NetworKit::node x, NetworKit::node y,
        const std::vector<std::size_t> &output_states,
        std::size_t transition,
        std::vector<std::size_t> &input_states) const {
        const NetworKit::count level = boundary.left.size();
        if (level == 0 || boundary.right.size() != level
            || output_states.size() != 2 * level
            || !valid_states(output_states)) {
            return false;
        }
        input_states = output_states;
        if (x != y) {
            if (transition != 0) {
                return false;
            }
            if (graph.hasEdge(x, y)) {
                if (output_states[0] == CERTIFIED
                    && output_states[level] == SELECTED) {
                    input_states[0] = PENDING;
                }
                if (output_states[level] == CERTIFIED
                    && output_states[0] == SELECTED) {
                    input_states[level] = PENDING;
                }
            }
            return true;
        }

        if (output_states[0] != output_states[level]) {
            return false;
        }
        const std::size_t state = output_states[0];
        if (state != CERTIFIED) {
            return transition == 0;
        }
        if (transition == 0) {
            input_states[0] = CERTIFIED;
            input_states[level] = PENDING;
            return true;
        }
        if (transition == 1) {
            input_states[0] = PENDING;
            input_states[level] = CERTIFIED;
            return true;
        }
        if (transition == 2) {
            input_states[0] = CERTIFIED;
            input_states[level] = CERTIFIED;
            return true;
        }
        return false;
    }

    /** Correct the child cardinality when the two boundary heads coincide. */
    Value adjustValue(
        Value input_value, NetworKit::node x, NetworKit::node y,
        const std::vector<std::size_t> &output_states) const {
        if (x == y) {
            return removeDuplicate(input_value, x, output_states[0]);
        }
        return input_value;
    }

    /** Return whether the outer and shared states can be routed to both child tables. */
    bool mergeInputStates(
        NetworKit::node left_vertex, NetworKit::node middle_vertex,
        NetworKit::node right_vertex,
        std::size_t output_left_state, std::size_t merge_state,
        std::size_t output_right_state,
        std::size_t &first_left_state,
        std::size_t &first_middle_state,
        std::size_t &second_middle_state,
        std::size_t &second_right_state) const {
        if (output_left_state >= stateCount()
            || merge_state >= stateCount()
            || output_right_state >= stateCount()) {
            return false;
        }
        const bool preserved_on_left = left_vertex == middle_vertex;
        const bool preserved_on_right = middle_vertex == right_vertex;
        if (!preserved_on_left && !preserved_on_right) {
            first_left_state = output_left_state;
            second_right_state = output_right_state;
            return splitMergeState(
                merge_state, first_middle_state, second_middle_state);
        }

        if (preserved_on_left && preserved_on_right) {
            return merge_fully_preserved_state(
                output_left_state, merge_state, output_right_state,
                first_left_state, first_middle_state,
                second_middle_state, second_right_state);
        }
        if (preserved_on_left) {
            second_right_state = output_right_state;
            return merge_left_preserved_state(
                output_left_state, merge_state,
                first_left_state, first_middle_state,
                second_middle_state);
        }
        first_left_state = output_left_state;
        return merge_right_preserved_state(
            merge_state, output_right_state, first_middle_state,
            second_middle_state, second_right_state);
    }

    /** Decode a valid shared routing state into its two child states. */
    bool splitMergeState(
        std::size_t merge_state, std::size_t &first_state,
        std::size_t &second_state) const {
        if (merge_state == SELECTED) {
            first_state = SELECTED;
            second_state = SELECTED;
            return true;
        }
        if (merge_state == CERTIFIED) {
            first_state = CERTIFIED;
            second_state = PENDING;
            return true;
        }
        if (merge_state == PENDING) {
            first_state = PENDING;
            second_state = CERTIFIED;
            return true;
        }
        return false;
    }

    /** Write the normalized output states and return whether they are compatible. */
    bool canonicalMergeOutputStates(
        NetworKit::node left_vertex, NetworKit::node right_vertex,
        std::size_t left_state, std::size_t right_state,
        std::size_t &output_left_state,
        std::size_t &output_right_state) const {
        if (left_state >= stateCount() || right_state >= stateCount()) {
            return false;
        }
        output_left_state = left_state;
        output_right_state = right_state;
        if (left_vertex != right_vertex) {
            return true;
        }

        const bool left_selected = left_state == SELECTED;
        const bool right_selected = right_state == SELECTED;
        if (left_selected != right_selected) {
            return false;
        }
        if (!left_selected
            && (left_state == CERTIFIED || right_state == CERTIFIED)) {
            output_left_state = CERTIFIED;
            output_right_state = CERTIFIED;
        }
        return true;
    }

    /** Combine the child cardinalities and subtract the shared boundary contribution. */
    Value mergeValue(
        Value first, Value second,
        const std::vector<NetworKit::node> &middle_boundary,
        const std::vector<std::size_t> &middle_states) const {
        if (middle_boundary.size() != middle_states.size()) {
            return infeasibleValue();
        }
        Value value = combineValues(first, second);
        for (std::size_t i = 0; i < middle_boundary.size(); ++i) {
            value = removeDuplicate(
                value, middle_boundary[i], middle_states[i]);
        }
        return value;
    }

    /**
     * Combine the child cardinalities with a precomputed overlap correction. The overlap
     * correction depends only on the shared boundary assignment.
     */
    Value mergeCorrectedValues(Value left, Value right, Value correction) const {
        return combineValues(combineValues(left, right), correction);
    }

    /** Return whether the vertex may leave the boundary in the given state. */
    bool canContract(NetworKit::node, std::size_t state) const {
        return state == SELECTED || state == CERTIFIED;
    }

    /** Introduce the new vertex at both boundary heads and record feasible child entries. */
    void extend(
        const PlanarGraphTools::PlanarEdgeIndex &original_edges, const Table &in, Table &out) const;

    /** Write the preceding boundary assignment if it can extend to the requested states. */
    bool extendInputStates(
        const auto &graph, NetworKit::node z,
        const BakerSliceBoundary &input_boundary,
        const std::vector<std::size_t> &output_states,
        std::vector<std::size_t> &input_states) const {
        const NetworKit::count input_level = input_boundary.left.size();
        const NetworKit::count output_level = input_level + 1;
        if (input_boundary.right.size() != input_level
            || output_states.size() != 2 * output_level
            || output_states[0] != output_states[output_level]
            || !valid_states(output_states)) {
            return false;
        }

        const std::size_t introduced_state = output_states[0];
        if (introduced_state == CERTIFIED&& requires_domination(z)
            && !introduced_has_selected_neighbor(
                graph, z, input_boundary, output_states)) {
            return false;
        }

        input_states.resize(2 * input_level);
        for (std::size_t i = 0; i < input_level; ++i) {
            input_states[i] = preceding_state(
                graph, z, input_boundary.left[i], introduced_state,
                output_states[i + 1]);
            input_states[input_level + i] = preceding_state(
                graph, z, input_boundary.right[i], introduced_state,
                output_states[output_level + i + 1]);
        }
        return true;
    }

    /** Add the newly introduced vertex's contribution to the child cardinality. */
    Value extendValue(
        Value input_value, NetworKit::node z,
        std::size_t state) const {
        return combineValues(input_value, vertexValue(z, state));
    }

    /** Return whether the root assignment satisfies all remaining obligations. */
    bool isFinalAssignment(
        const BakerSliceBoundary &boundary,
        const std::vector<std::size_t> &states) const {
        return states.size() == boundary.size()
            && std::all_of(
                states.begin(), states.end(), [](std::size_t state) {
                    return state == SELECTED || state == CERTIFIED;
                });
    }

    /** Return whether the boundary state selects the vertex. */
    bool isSelectedState(std::size_t state) const {
        return state == SELECTED;
    }

    /** Add the vertex to the reconstructed solution if its state selects it. */
    void appendToSolution(
        NetworKit::node vertex, std::size_t state,
        Solution &solution) const {
        if (state == SELECTED) {
            solution.insert(vertex);
        }
    }

    /** Finish reconstruction. The solution set already stores each vertex once. */
    void finalizeSolution(Solution&) const {}

 private:
    // An empty mask denotes the ordinary exact problem. A halo vertex can be
    // selected to dominate the core, and its own obligation is vacuous.
    std::vector<bool> required_vertices;

    bool requires_domination(NetworKit::node vertex) const {
        return required_vertices.empty() || required_vertices[vertex];
    }

    bool merge_left_preserved_state(
        std::size_t output_state, std::size_t merge_state,
        std::size_t &first_left_state,
        std::size_t &first_middle_state,
        std::size_t &second_middle_state) const {
        if (output_state == SELECTED) {
            if (merge_state != SELECTED) {
                return false;
            }
            first_left_state = SELECTED;
            first_middle_state = SELECTED;
            second_middle_state = SELECTED;
            return true;
        }
        if (output_state == PENDING) {
            if (merge_state == SELECTED) {
                first_left_state = CERTIFIED;
                first_middle_state = CERTIFIED;
                second_middle_state = PENDING;
                return true;
            }
            if (merge_state == PENDING) {
                first_left_state = PENDING;
                first_middle_state = PENDING;
                second_middle_state = CERTIFIED;
                return true;
            }
            first_left_state = PENDING;
            first_middle_state = PENDING;
            second_middle_state = PENDING;
            return merge_state == CERTIFIED;
        }
        if (merge_state == SELECTED) {
            first_left_state = CERTIFIED;
            first_middle_state = PENDING;
            second_middle_state = PENDING;
            return true;
        }
        if (merge_state == CERTIFIED) {
            first_left_state = CERTIFIED;
            first_middle_state = CERTIFIED;
            second_middle_state = PENDING;
            return true;
        }
        first_left_state = PENDING;
        first_middle_state = PENDING;
        second_middle_state = CERTIFIED;
        return merge_state == PENDING;
    }

    bool merge_right_preserved_state(
        std::size_t merge_state, std::size_t output_state,
        std::size_t &first_middle_state,
        std::size_t &second_middle_state,
        std::size_t &second_right_state) const {
        if (output_state == SELECTED) {
            if (merge_state != SELECTED) {
                return false;
            }
            first_middle_state = SELECTED;
            second_middle_state = SELECTED;
            second_right_state = SELECTED;
            return true;
        }
        if (output_state == PENDING) {
            if (merge_state == SELECTED) {
                first_middle_state = PENDING;
                second_middle_state = CERTIFIED;
                second_right_state = CERTIFIED;
                return true;
            }
            if (merge_state == PENDING) {
                first_middle_state = CERTIFIED;
                second_middle_state = PENDING;
                second_right_state = PENDING;
                return true;
            }
            first_middle_state = PENDING;
            second_middle_state = PENDING;
            second_right_state = PENDING;
            return merge_state == CERTIFIED;
        }
        if (merge_state == SELECTED) {
            first_middle_state = PENDING;
            second_middle_state = PENDING;
            second_right_state = CERTIFIED;
            return true;
        }
        if (merge_state == CERTIFIED) {
            first_middle_state = CERTIFIED;
            second_middle_state = PENDING;
            second_right_state = PENDING;
            return true;
        }
        first_middle_state = PENDING;
        second_middle_state = CERTIFIED;
        second_right_state = CERTIFIED;
        return merge_state == PENDING;
    }

    bool merge_fully_preserved_state(
        std::size_t output_left_state, std::size_t merge_state,
        std::size_t output_right_state,
        std::size_t &first_left_state,
        std::size_t &first_middle_state,
        std::size_t &second_middle_state,
        std::size_t &second_right_state) const {
        const bool left_selected = output_left_state == SELECTED;
        const bool right_selected = output_right_state == SELECTED;
        if (left_selected != right_selected) {
            return false;
        }
        if (left_selected) {
            if (merge_state != SELECTED) {
                return false;
            }
            first_left_state = SELECTED;
            first_middle_state = SELECTED;
            second_middle_state = SELECTED;
            second_right_state = SELECTED;
            return true;
        }
        const bool requires_certificate =
            output_left_state == CERTIFIED
            || output_right_state == CERTIFIED;
        if (!requires_certificate) {
            if (merge_state == SELECTED) {
                first_left_state = CERTIFIED;
                first_middle_state = CERTIFIED;
                second_middle_state = PENDING;
                second_right_state = PENDING;
                return true;
            }
            if (merge_state == PENDING) {
                first_left_state = PENDING;
                first_middle_state = PENDING;
                second_middle_state = CERTIFIED;
                second_right_state = CERTIFIED;
                return true;
            }
            first_left_state = PENDING;
            first_middle_state = PENDING;
            second_middle_state = PENDING;
            second_right_state = PENDING;
            return merge_state == CERTIFIED;
        }
        if (merge_state == SELECTED) {
            first_left_state = CERTIFIED;
            first_middle_state = PENDING;
            second_middle_state = PENDING;
            second_right_state = PENDING;
            return true;
        }
        if (merge_state == CERTIFIED) {
            first_left_state = CERTIFIED;
            first_middle_state = CERTIFIED;
            second_middle_state = PENDING;
            second_right_state = PENDING;
            return true;
        }
        if (merge_state == PENDING) {
            first_left_state = PENDING;
            first_middle_state = PENDING;
            second_middle_state = CERTIFIED;
            second_right_state = CERTIFIED;
            return true;
        }
        return false;
    }

    bool valid_states(const std::vector<std::size_t> &states) const {
        return std::all_of(
            states.begin(), states.end(), [this](std::size_t state) {
                return state < stateCount();
            });
    }

    bool has_selected_neighbor(
        const auto &graph, NetworKit::node vertex,
        const BakerSliceBoundary &boundary,
        const std::vector<std::size_t> &states) const {
        for (std::size_t i = 0; i < boundary.size(); ++i) {
            if (states[i] == SELECTED
                && graph.hasEdge(vertex, boundary[i])) {
                return true;
            }
        }
        return false;
    }

    bool introduced_has_selected_neighbor(
        const auto &graph, NetworKit::node z,
        const BakerSliceBoundary &input_boundary,
        const std::vector<std::size_t> &output_states) const {
        const NetworKit::count input_level = input_boundary.left.size();
        const NetworKit::count output_level = input_level + 1;
        for (std::size_t i = 0; i < input_level; ++i) {
            if (output_states[i + 1] == SELECTED
                && graph.hasEdge(z, input_boundary.left[i])) {
                return true;
            }
            if (output_states[output_level + i + 1] == SELECTED
                && graph.hasEdge(z, input_boundary.right[i])) {
                return true;
            }
        }
        return false;
    }

    std::size_t preceding_state(
        const auto &graph, NetworKit::node z,
        NetworKit::node boundary_vertex,
        std::size_t introduced_state,
        std::size_t output_state) const {
        if (output_state == CERTIFIED
            && introduced_state == SELECTED
            && graph.hasEdge(z, boundary_vertex)) {
            return PENDING;
        }
        return output_state;
    }
};

/** Return the table operations for this problem. */
inline const BakerDominatingSet& bakerSliceOperations(const BakerDominatingSet &problem) {
    return problem;
}

}  // namespace Koala
