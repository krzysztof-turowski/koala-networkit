#include "vertex_cover/planar/BakerVertexCover.hpp"

#include <bit>
#include <cstdint>
#include <vector>

namespace Koala {

BakerLayerLayout BakerVertexCover::getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 1);
    return {k, k, 0, 1, 1};
}

void BakerVertexCover::create(
    const PlanarGraphTools::PlanarEdgeIndex &original_edges, Table &out) const {
    BakerSharedCut cut(original_edges, out.boundary);
    std::vector<std::size_t> masks;
    for (auto [i, j] : cut.edges) {
        auto last = cut.vertices.size() - 1;
        masks.push_back((std::size_t{1} << (last - i)) | (std::size_t{1} << (last - j)));
    }
    const auto count = cut.separate_tops ? 2 * out.side : out.side;
    for (std::size_t key = 0; key < count; ++key) {
        bool valid = true;
        for (auto mask : masks) {
            if ((key & mask) == 0) {
                valid = false;
                break;
            }
        }
        if (valid) out.entries[cut.entry(key, out.side, out.side / 2)].value = std::popcount(key);
    }
}

void BakerVertexCover::adjust(
    const PlanarGraphTools::PlanarEdgeIndex &original_edges, const Table &in, Table &out) const {
    auto x = in.boundary.left.front(), y = in.boundary.right.front();
    const bool edge = original_edges.hasEdge(x, y);
    const auto head = in.side / 2;
    for (std::size_t key = 0; key < in.entries.size(); ++key) {
        auto value = in.entries[key].value;
        if (value == in.infeasible) continue;
        auto left = (key / in.side) / head, right = (key % in.side) / head;
        if (x == y && left != right) continue;
        if (edge && left == EXCLUDED&& right == EXCLUDED) continue;
        out.entries[key] = {value - (x == y && left == INCLUDED), key};
    }
}

void BakerVertexCover::extend(
    const PlanarGraphTools::PlanarEdgeIndex &original_edges, const Table &in, Table &out) const {
    auto z = out.boundary.left.front();
    const bool loop = original_edges.hasEdge(z, z);
    const bool left_edge = original_edges.hasEdge(z, in.boundary.left.front());
    const bool right_edge = original_edges.hasEdge(z, in.boundary.right.front());
    const auto head = in.side / 2;
    for (std::size_t key = 0; key < in.entries.size(); ++key) {
        auto value = in.entries[key].value;
        if (value == in.infeasible) continue;
        auto left = key / in.side, right = key % in.side;
        bool excluded_neighbor = (left_edge && left / head == EXCLUDED)
            || (right_edge && right / head == EXCLUDED);
        for (std::size_t z_bit = 0; z_bit < 2; ++z_bit) {
            if (z_bit == EXCLUDED && (loop || excluded_neighbor)) continue;
            auto prefix = z_bit * in.side;
            out.entries[(prefix + left) * out.side + prefix + right] =
                {value + static_cast<std::int64_t>(z_bit), key};
        }
    }
}

}  // namespace Koala
