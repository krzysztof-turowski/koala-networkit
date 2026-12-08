#include "dominating_set/planar/BakerDominatingSet.hpp"

#include <algorithm>
#include <vector>

namespace Koala {

BakerLayerLayout BakerDominatingSet::getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 2);
    return {k, k, 1, 1, k % 2 == 0 ? 2u : 1u};
}

void BakerDominatingSet::create(
    const PlanarGraphTools::PlanarEdgeIndex &original_edges, Table &out) const {
    BakerSharedCut cut(original_edges, out.boundary);
    const auto count = cut.separate_tops ? 3 * out.side : out.side;
    std::vector<bool> witnessed(cut.vertices.size());
    std::vector<std::size_t> states(cut.vertices.size());
    for (std::size_t key = 0; key < count; ++key) {
        auto digits = key;
        for (auto i = states.size(); i > 0; --i) {
            states[i - 1] = digits % 3;
            digits /= 3;
        }
        std::fill(witnessed.begin(), witnessed.end(), false);
        for (auto [i, j] : cut.edges) {
            if (states[i] == SELECTED) witnessed[j] = true;
            if (states[j] == SELECTED) witnessed[i] = true;
        }
        bool valid = true;
        std::int64_t value = 0;
        for (std::size_t i = 0; i < states.size(); ++i) {
            value += states[i] == SELECTED;
            if (states[i] == CERTIFIED&& requires_domination(cut.vertices[i]) && !witnessed[i]) {
                valid = false;
                break;
            }
        }
        if (valid) out.entries[cut.entry(key, out.side, out.side / 3)].value = value;
    }
}

void BakerDominatingSet::adjust(
    const PlanarGraphTools::PlanarEdgeIndex &original_edges, const Table &in, Table &out) const {
    auto x = in.boundary.left.front(), y = in.boundary.right.front();
    const bool edge = original_edges.hasEdge(x, y);
    const auto tails = in.side / 3;
    for (std::size_t key = 0; key < out.entries.size(); ++key) {
        auto left = key / in.side, right = key % in.side;
        auto l = left / tails, r = right / tails;
        if (x == y && l != r) continue;
        auto suffix = (left % tails) * in.side + right % tails;
        std::size_t source = key;
        if (x == y && l == CERTIFIED) {
            // Either old occurrence may supply the certificate, or both may.
            source = (CERTIFIED *in.side + PENDING) * tails + suffix;
            auto other = (PENDING *in.side + CERTIFIED) * tails + suffix;
            if (in.entries[other].value < in.entries[source].value) source = other;
            if (in.entries[key].value < in.entries[source].value) source = key;
        } else if (x != y && edge) {
            // The new edge can discharge a certificate left pending in the child.
            if (l == CERTIFIED&& r == SELECTED) l = PENDING;
            if (r == CERTIFIED&& l == SELECTED) r = PENDING;
            source = (l * in.side + r) * tails + suffix;
        }
        auto value = in.entries[source].value;
        if (value != in.infeasible) out.entries[key] = {value - (x == y && l == SELECTED), source};
    }
}

void BakerDominatingSet::extend(
    const PlanarGraphTools::PlanarEdgeIndex &original_edges, const Table &in, Table &out) const {
    auto z = out.boundary.left.front();
    const bool required_z = requires_domination(z);
    const bool left_edge = original_edges.hasEdge(z, in.boundary.left.front());
    const bool right_edge = original_edges.hasEdge(z, in.boundary.right.front());
    const auto tails = in.side / 3;
    for (std::size_t left = 0; left < in.side; ++left) {
        for (std::size_t right = 0; right < in.side; ++right) {
            auto l = left / tails, r = right / tails;
            for (auto state : {SELECTED, CERTIFIED, PENDING}) {
                if (state == CERTIFIED&& required_z
                    && !(left_edge && l == SELECTED) && !(right_edge && r == SELECTED)) continue;
                // Only the two old heads can be adjacent to z. All lower digits
                // keep their addresses, even if an old head occurs on both sides.
                auto child_left = left, child_right = right;
                if (state == SELECTED&& left_edge && l == CERTIFIED)
                    child_left = PENDING* tails + left % tails;
                if (state == SELECTED&& right_edge && r == CERTIFIED)
                    child_right = PENDING* tails + right % tails;
                auto source = child_left * in.side + child_right;
                auto value = in.entries[source].value;
                if (value == in.infeasible) continue;
                auto prefix = state * in.side;
                out.entries[(prefix + left) * out.side + prefix + right] =
                    {value + (state == SELECTED), source};
            }
        }
    }
}

}  // namespace Koala
