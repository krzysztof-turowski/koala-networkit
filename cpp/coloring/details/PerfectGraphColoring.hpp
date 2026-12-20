#pragma once

#include <NTL/mat_ZZ.h>

#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

// Elimination overwrites the upper triangle. The lower triangle must be zero.
NTL::vec_ZZ separating_vector(NTL::mat_ZZ &matrix);

void update_theta_bounds(
    const NTL::ZZ &value, const NTL::ZZ &unit, const NTL::ZZ &radius,
    NTL::ZZ &low, NTL::ZZ &high);

NTL::ZZ theta_volume_bound(const NTL::ZZ &best, const NTL::ZZ &denominator);

NetworKit::count perfect_theta(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::count> &weight, bool complement,
    NetworKit::count upper = NetworKit::none);

std::vector<NetworKit::node> stable_set(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> vertices,
    const std::vector<NetworKit::count> &weight, bool complement, NetworKit::count optimum);

std::vector<std::vector<NetworKit::node>> unit_dual(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::count> &unit, NetworKit::count omega,
    std::vector<NetworKit::count> &hits, std::vector<NetworKit::count> &coverage);

void normalize_clique_cover(
    std::vector<std::vector<NetworKit::node>> &facets, std::vector<NetworKit::count> &coverage);

} /* namespace Koala */
