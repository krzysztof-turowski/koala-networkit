#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"

namespace Koala {

/**
 * Problem adapter for maximum independent set in the Baker scheme.
 *
 * State 0 excludes a vertex and state 1 includes it. Table values are
 * maximized, and an original edge forbids assigning state 1 to both endpoints.
 */
class BakerIndependentSet {
 public:
    using Value = std::int64_t;
    using Table = BakerSliceTable<Value>;
    using Solution = std::vector<NetworKit::node>;

    /** Return true when the solver should prefer larger objective values. */
    bool isMaximization() const {
        return true;
    }

    /** Return the number of possible states of one boundary occurrence. */
    NetworKit::count stateCount() const {
        return 2;
    }

    /** Return the contribution of the empty selection. */
    Value identityValue() const {
        return 0;
    }

    /** Return the sentinel for a boundary assignment with no feasible solution. */
    Value infeasibleValue() const {
        return std::numeric_limits<Value>::lowest() / 4;
    }

    /** Return whether the value denotes an infeasible assignment. */
    bool isInfeasible(Value value) const {
        return value == infeasibleValue();
    }

    /** Return whether the first objective value is strictly preferable to the second. */
    bool better(Value first, Value second) const {
        return first > second;
    }

    /** Return this vertex's contribution to the cardinality in the given state. */
    Value vertexValue(NetworKit::node, std::size_t state) const {
        return state == 1 ? 1 : 0;
    }

    /** Return whether the endpoint states satisfy the local edge constraint. */
    bool isValidEdge(
        NetworKit::node, std::size_t first_state,
        NetworKit::node, std::size_t second_state) const {
        return first_state == 0 || second_state == 0;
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

    /**
     * Return the cardinality of a feasible leaf assignment, or an empty optional. Full-boundary
     * interface for custom adapters using the generic slice program.
     */
    std::optional<Value> directValue(
        const auto &graph,
        const BakerSliceBoundary &boundary,
        const std::vector<std::size_t> &states) const {
        if (states.size() != boundary.size()) {
            return std::nullopt;
        }

        Value value = identityValue();
        for (std::size_t i = 0; i < boundary.size(); ++i) {
            bool duplicate = false;
            for (std::size_t j = 0; j < i; ++j) {
                if (boundary[i] == boundary[j]) {
                    duplicate = true;
                    if (states[i] != states[j]) {
                        return std::nullopt;
                    }
                }
            }
            if (graph.hasEdge(boundary[i], boundary[i])
                && !isValidEdge(
                    boundary[i], states[i], boundary[i], states[i])) {
                return std::nullopt;
            }
            if (!duplicate) {
                value = combineValues(
                    value, vertexValue(boundary[i], states[i]));
            }
        }
        for (std::size_t first = 0; first < boundary.size(); ++first) {
            for (std::size_t second = first + 1;
                 second < boundary.size(); ++second) {
                if (boundary[first] != boundary[second]
                    && graph.hasEdge(boundary[first], boundary[second])
                    && !isValidEdge(
                        boundary[first], states[first],
                        boundary[second], states[second])) {
                    return std::nullopt;
                }
            }
        }
        return value;
    }

    /** Update the table for coincident boundary heads or an original edge between them. */
    void adjust(
        const PlanarGraphTools::PlanarEdgeIndex &original_edges, const Table &in, Table &out) const;

    /** Return the number of child transitions to examine for each adjusted assignment. */
    NetworKit::count adjustmentCount() const {
        return 1;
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
        if (transition != 0 || level == 0
            || boundary.right.size() != level
            || output_states.size() != 2 * level) {
            return false;
        }
        input_states = output_states;
        if (x == y) {
            return output_states[0] == output_states[level]
                && (!graph.hasEdge(x, x)
                    || isValidEdge(
                        x, output_states[0], x, output_states[0]));
        }
        return !graph.hasEdge(x, y)
            || isValidEdge(
                x, output_states[0], y, output_states[level]);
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
        NetworKit::node, NetworKit::node, NetworKit::node,
        std::size_t output_left_state, std::size_t merge_state,
        std::size_t output_right_state,
        std::size_t &first_left_state,
        std::size_t &first_middle_state,
        std::size_t &second_middle_state,
        std::size_t &second_right_state) const {
        if (output_left_state >= stateCount()
            || output_right_state >= stateCount()) {
            return false;
        }
        first_left_state = output_left_state;
        second_right_state = output_right_state;
        return splitMergeState(
            merge_state, first_middle_state, second_middle_state);
    }

    /** Decode a valid shared routing state into its two child states. */
    bool splitMergeState(
        std::size_t merge_state, std::size_t &first_state,
        std::size_t &second_state) const {
        if (merge_state >= stateCount()) {
            return false;
        }
        first_state = merge_state;
        second_state = merge_state;
        return true;
    }

    /** Write the normalized output states and return whether they are compatible. */
    bool canonicalMergeOutputStates(
        NetworKit::node, NetworKit::node,
        std::size_t left_state, std::size_t right_state,
        std::size_t &output_left_state,
        std::size_t &output_right_state) const {
        output_left_state = left_state;
        output_right_state = right_state;
        return left_state < stateCount() && right_state < stateCount();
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
        return state < stateCount();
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
            || output_states[0] != output_states[output_level]) {
            return false;
        }
        const std::size_t state = output_states[0];
        if (graph.hasEdge(z, z)
            && !isValidEdge(z, state, z, state)) {
            return false;
        }

        input_states.resize(2 * input_level);
        for (std::size_t i = 0; i < input_level; ++i) {
            input_states[i] = output_states[i + 1];
            input_states[input_level + i] =
                output_states[output_level + i + 1];
            if (graph.hasEdge(z, input_boundary.left[i])
                && !isValidEdge(
                    z, state, input_boundary.left[i], input_states[i])) {
                return false;
            }
            if (graph.hasEdge(z, input_boundary.right[i])
                && !isValidEdge(
                    z, state, input_boundary.right[i],
                    input_states[input_level + i])) {
                return false;
            }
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
                states.begin(), states.end(), [this](std::size_t state) {
                    return state < stateCount();
                });
    }

    /** Return whether the boundary state selects the vertex. */
    bool isSelectedState(std::size_t state) const {
        return state == 1;
    }

    /** Add the vertex to the reconstructed solution if its state selects it. */
    void appendToSolution(
        NetworKit::node vertex, std::size_t state, Solution &solution) const {
        if (state == 1) {
            solution.push_back(vertex);
        }
    }

    /** Sort the selected vertices and remove duplicate occurrences. */
    void finalizeSolution(Solution &solution) const {
        std::sort(solution.begin(), solution.end());
        solution.erase(std::unique(solution.begin(), solution.end()), solution.end());
    }
};

/** Return the table operations for this problem. */
inline const BakerIndependentSet& bakerSliceOperations(const BakerIndependentSet &problem) {
    return problem;
}

}  // namespace Koala
