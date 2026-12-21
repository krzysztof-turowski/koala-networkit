/*
 * PerfectGraphColoring.cpp
 *
 *  Created on: 30.03.2023
 *      Author: Adrian Siwiec
 *      Ported by: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#include "coloring/PerfectGraphVertexColoring.hpp"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <utility>
#include <vector>

#include <NTL/mat_ZZ.h>

namespace Koala {

/**
 * Find the separating vector of Grötschel, Lovász and Schrijver (GLS), procedure (5.5).
 *
 * @param B Upper triangle of a symmetric matrix, overwritten by elimination.
 *          Entries below the diagonal must be zero.
 * @return An empty vector if the matrix is positive semidefinite, otherwise a nonzero
 *         vector \f$d\f$ with \f$d^T B d \leq 0\f$ for the original symmetric matrix.
 */
NTL::vec_ZZ separating_vector(NTL::mat_ZZ &B) {
    // Symmetric fraction-free elimination computes the successive principal minors.
    // A zero Schur row is dependent and can be skipped. At the first bad pivot,
    // back substitution gives the cofactor column of (5.5.5), with quadratic form
    // <= 0. A zero pivot with a nonzero row gives a central cut even in the equality case.
    const auto n = B.NumRows();
    NTL::ZZ minor(1);
    for (int64_t i = 0; i < n; ++i) {
        const auto& pivot = B[i][i];
        if (pivot <= 0) {
            if (pivot == 0 && NTL::IsZero(B[i])) {
                continue;
            }
            NTL::vec_ZZ d(NTL::INIT_SIZE, n);
            d[i] = minor;
            for (int64_t j = i - 1; j >= 0; --j) {
                if (B[j][j] > 0) {
                    d[j] = -(B[j] * d) / B[j][j];
                }
            }
            return d;
        }
        for (int64_t j = i + 1; j < n; ++j) {
            for (int64_t k = j; k < n; ++k) {
                B[j][k] = (pivot * B[j][k] - B[i][j] * B[i][k]) / minor;
            }
        }
        minor = pivot;
    }
    return {};
}

// Coordinates from §5 are the first n-1 diagonal entries followed by nonedges.
// The last diagonal is fixed by the trace. All other entries are zero.
static NTL::vec_ZZ separate(
    int64_t n, const std::vector<std::pair<int64_t, int64_t>> &nonedges,
    const NTL::vec_ZZ &center, const NTL::ZZ &scale) {
    NTL::mat_ZZ B(NTL::INIT_SIZE, n, n);
    B[n - 1][n - 1] = scale;
    for (int64_t i = 0; i < n - 1; ++i) {
        B[i][i] = center[i];
        B[n - 1][n - 1] -= B[i][i];
    }
    int64_t index = n - 1;
    for (const auto& [i, j] : nonedges) {
        B[i][j] = center[index++];
    }
    const auto d = separating_vector(B);
    if (!d.length()) {
        return {};
    }
    // Return -D in (5.5.6), the gradient of d'Bd pointing into the retained half.
    NTL::vec_ZZ direction(NTL::INIT_SIZE, center.length());
    for (int64_t i = 0; i < n - 1; ++i) {
        direction[i] = NTL::sqr(d[i]) - NTL::sqr(d[n - 1]);
    }
    index = n - 1;
    for (const auto& [i, j] : nonedges) {
        direction[index++] = 2 * d[i] * d[j];
    }
    return direction;
}

// GLS (6.3.1). The trace constraint eliminates the last diagonal coordinate.
static NTL::vec_ZZ theta_objective(
    const std::vector<NetworKit::node> &vertices, const std::vector<NetworKit::count> &w,
    const std::vector<std::pair<int64_t, int64_t>> &nonedges, const NTL::ZZ &Q,
    NTL::ZZ &constant) {
    // (4.21), (6.1)–(6.3). Approximate each square root down to a multiple
    // of 1/Q. Since |B_ij| <= 1, total objective error is below 1/16.
    const int64_t n = vertices.size();
    const int64_t d = n - 1 + nonedges.size();
    NTL::vec_ZZ objective(NTL::INIT_SIZE, d);
    constant = Q * NTL::to_ZZ(w[vertices.back()]);
    for (int64_t i = 0; i < n - 1; ++i) {
        objective[i] = Q * NTL::to_ZZ(w[vertices[i]]) - constant;
    }
    int64_t index = n - 1;
    for (const auto& [i, j] : nonedges) {
        const auto product = NTL::to_ZZ(w[vertices[i]]) * NTL::to_ZZ(w[vertices[j]]);
        objective[index++] = 2 * NTL::SqrRoot(product * Q * Q);
    }
    return objective;
}

// GLS (6.3.2). Return the rounding guard for cut_ellipsoid and the cut limit.
static std::pair<NTL::ZZ, NTL::ZZ> theta_precision(
    int64_t n, const NTL::vec_ZZ &objective, const NTL::ZZ &Q) {
    const auto d = objective.length();
    // Volume argument of (2.4) with the adaptive rounding above. By (5.2),
    // R = 1 and r >= 1/n³. Contracting the inner ball toward the optimum by
    // 1/(16 ||c||), c = objective/Q, gives a ball within 1/8 of the optimum.
    // Until a feasible center reaches this accuracy, every cut retains that ball.
    // The rank-one update has determinant ratio (d-1)/(d+1) before inflation.
    // Using log(1+x) <= x, inflation and rounding give a log volume ratio
    // <= -(1/4 - 1/1024)/d. Thus 4 d² log2(16 n³ ||c||) cuts suffice.
    const auto norm_bound = NTL::SqrRoot(objective * objective) + 1;
    const auto bits = NTL::NumBits(16 * NTL::power_ZZ(n, 3) * norm_bound / Q + 1);
    return {1024 * NTL::power_ZZ(d, 3), 4 * NTL::power_ZZ(d, 2) * bits};
}

// GLS (6.3.3). Project I/n to the free coordinates and start with the unit ball.
static std::pair<NTL::vec_ZZ, NTL::mat_ZZ> initial_ellipsoid(
    int64_t n, int64_t d, const NTL::ZZ &scale) {
    NTL::vec_ZZ center(NTL::INIT_SIZE, d);
    for (int64_t i = 0; i < n - 1; ++i) {
        center[i] = scale / n;
    }
    NTL::mat_ZZ shape;
    NTL::ident(shape, d);
    shape *= scale;
    return {std::move(center), std::move(shape)};
}

// (2.3.9)–(2.3.12). Store the center and shape with a common denominator.
// Integer square roots round each center displacement toward zero. The
// rank-one update to the shape needs no square root.
static void cut_ellipsoid(
    const NTL::vec_ZZ &direction, NTL::vec_ZZ &center, NTL::mat_ZZ &shape,
    NTL::ZZ &scale, NTL::ZZ &eigen_bound, const NTL::ZZ &guard) {
    const auto d = center.length();
    const auto projected = shape * direction;
    const auto norm = direction * projected;
    const auto divisor = (d + 1) * norm;
    const auto factor = 2 * NTL::sqr(NTL::to_ZZ(d));
    for (int64_t i = 0; i < d; ++i) {
        const auto step = NTL::SqrRoot(NTL::sqr(projected[i]) * scale / (divisor * (d + 1)));
        center[i] += projected[i] < 0 ? -step : step;
        for (int64_t j = i; j < d; ++j) {
            const auto entry = divisor * shape[i][j] - 2 * projected[i] * projected[j];
            shape[i][j] = (factor + 3) * entry / (factor * divisor);
            shape[j][i] = shape[i][j];
        }
    }

    // GLS (2.3.3) fixes p fractional bits for the whole run. Here a lower
    // eigenvalue bound tells us when to double the common denominator exactly.
    // Before the GLS inflation, H = A - 2bb'/(d+1) >= (d-1)A/(d+1).
    // Keep scale * lambda_min(H) >= 1024 d^3. Rounding then costs at most
    // 1/(1024 d²) in relative shape and in the H^{-1} norm of the center shift.
    // Indeed the spectral error is at most d/scale and the Euclidean displacement
    // error is at most sqrt(d)/scale. Divide by lambda_min(H) and its square root,
    // respectively, using scale >= guard for the second bound.
    // The extra inflation over d²/(d²-1) exceeds 1/(8d²), absorbing both.
    eigen_bound = eigen_bound * (d - 1) / (d + 1);
    while (eigen_bound < 4 * guard) {
        scale *= 2;
        shape *= 2;
        center *= 2;
        eigen_bound *= 2;
    }
}

/**
 * Tighten the integral theta bounds using a feasible center and its support radius.
 *
 * The ellipsoid contains a maximizer of the rounded objective. Its support gives an
 * upper bound after allowing \f$1/16\f$ for coefficient error and one numerator unit
 * for truncation of the radius.
 *
 * @param value  Objective numerator at the center.
 * @param unit   Common positive denominator of the objective and radius.
 * @param radius Support radius numerator rounded down.
 * @param low    Lower bound to raise if the center improves it.
 * @param high   Upper bound to lower if the support improves it.
 */
void update_theta_bounds(
    const NTL::ZZ &value, const NTL::ZZ &unit, const NTL::ZZ &radius,
    NTL::ZZ &low, NTL::ZZ &high) {
    low = std::max(low, (value - unit / 16 + unit - 1) / unit);
    high = std::min(high, (value + unit / 16 + radius + 1) / unit);
}

/**
 * Bound the integral optimum after exhausting the ellipsoid cut budget in GLS (6.3.5).
 *
 * @param best        Numerator of the best feasible objective value.
 * @param denominator Its positive denominator.
 * @return The integral upper bound allowing \f$1/8\f$ for the remaining optimality gap
 *         and \f$1/16\f$ for coefficient error.
 */
NTL::ZZ theta_volume_bound(const NTL::ZZ &best, const NTL::ZZ &denominator) {
    return (best + 3 * denominator / 16) / denominator;
}

// GLS (6.3.4) specialized to the integral optimum on a perfect graph.
static NetworKit::count maximize_theta(
    int64_t n, const std::vector<std::pair<int64_t, int64_t>> &nonedges,
    const NTL::vec_ZZ &objective, const NTL::ZZ &constant, const NTL::ZZ &Q,
    NTL::ZZ low, NTL::ZZ high) {
    auto [guard, steps] = theta_precision(n, objective, Q);
    NTL::ZZ scale = n * guard * 4;
    NTL::ZZ eigen_bound = scale;
    auto [center, shape] = initial_ellipsoid(n, objective.length(), scale);
    NTL::ZZ best, denominator(1);
    while (low < high && steps > 0) {
        auto direction = separate(n, nonedges, center, scale);
        if (!direction.length()) {
            const auto value = constant * scale + objective * center;
            const auto unit = Q * scale;
            const auto radius = NTL::SqrRoot(scale * (objective * (shape * objective)));
            if (value * denominator > best * unit) {
                best = value;
                denominator = unit;
            }
            update_theta_bounds(value, unit, radius, low, high);
            direction = objective;
        }
        cut_ellipsoid(direction, center, shape, scale, eigen_bound, guard);
        --steps;
    }
    // A singleton interval already certifies theta by integrality. Otherwise
    // the exhausted budget supplies a second, independent upper bound.
    if (steps == 0 && low < high) {
        high = std::min(high, theta_volume_bound(best, denominator));
    }
    if (low != high) {
        throw std::runtime_error("No integral theta value for this graph");
    }
    return NTL::conv<NetworKit::count>(low);
}

/**
 * Compute the weighted Lovász theta number of an induced perfect graph or its complement.
 *
 * @param graph      Input perfect graph.
 * @param vertices   Vertices inducing the subgraph.
 * @param w          Weights indexed by vertex ID, positive on the supplied vertices.
 * @param complement Use the complement of the induced graph if true.
 * @param upper      Known upper bound for deletion tests in (6.4), or NetworKit::none.
 * @return The integral theta value, equal to the maximum stable set weight.
 */
NetworKit::count perfect_theta(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::count> &w, bool complement,
    NetworKit::count upper = NetworKit::none) {
    const int64_t n = vertices.size();
    std::vector<std::pair<int64_t, int64_t>> nonedges;
    NTL::ZZ sum, low;
    for (int64_t i = 0; i < n; ++i) {
        const auto vertex_weight = NTL::to_ZZ(w[vertices[i]]);
        low = std::max(low, vertex_weight);
        sum += vertex_weight;
        for (int64_t j = i + 1; j < n; ++j) {
            if (graph.hasEdge(vertices[i], vertices[j]) == complement) {
                nonedges.emplace_back(i, j);
            }
        }
    }
    // The ellipsoid update needs d >= 2. Below that dimension the graph is
    // empty, a singleton or a single edge, with optimum max w (zero if empty).
    if (n - 1 + static_cast<int64_t>(nonedges.size()) < 2) {
        return NTL::conv<NetworKit::count>(low);
    }
    const auto Q = 16 * NTL::power_ZZ(n, 2);
    NTL::ZZ constant;
    const auto objective = theta_objective(vertices, w, nonedges, Q, constant);
    // A constant objective has no direction for the cut in (6.3.4).
    if (NTL::IsZero(objective)) {
        return NTL::conv<NetworKit::count>(constant / Q);
    }
    return maximize_theta(
        n, nonedges, objective, constant, Q, low, std::min(sum, NTL::to_ZZ(upper)));
}

/**
 * Recover a maximum-weight stable set by vertex deletion as in GLS (6.4).
 *
 * A retained vertex belongs to every remaining optimum. Removing dispensable vertices
 * preserves that fact, so the final set itself is optimal.
 *
 * @param graph      Input perfect graph.
 * @param vertices   Vertices to test for deletion in reverse order.
 * @param w          Weights indexed by vertex ID, positive on the supplied vertices.
 * @param complement Use the complement of the induced graph if true.
 * @param t          Known maximum stable set weight in the chosen graph.
 * @return A stable set of weight t in the original order of the supplied vertices.
 */
std::vector<NetworKit::node> stable_set(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> vertices,
    const std::vector<NetworKit::count> &w, bool complement, NetworKit::count t) {
    for (NetworKit::index i = vertices.size(); i > 0 && vertices.size() > 1; --i) {
        const auto u = vertices[i - 1];
        vertices.erase(vertices.begin() + i - 1);
        const auto s = perfect_theta(graph, vertices, w, complement, t);
        if (s < t) {
            vertices.insert(vertices.begin() + i - 1, u);
        }
    }
    NetworKit::count total = 0;
    for (auto u : vertices) {
        total += w[u];
        for (auto v : vertices) {
            if (u < v && graph.hasEdge(u, v) != complement) {
                throw std::runtime_error("GLS found an unstable optimum");
            }
        }
    }
    if (total != t) {
        throw std::runtime_error("GLS could not certify the optimum weight");
    }
    return vertices;
}

// Find a facet of P(complement G) tight on the optimal face of the residual
// objective 1_active. Its maximizing vertices are the maximum cliques of G[active]
// (possibly extended outside active). A stable set must meet each such clique once.
static std::vector<NetworKit::node> tight_facet(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::node> &active, const std::vector<NetworKit::count> &unit,
    NetworKit::count optimum, std::vector<NetworKit::count> &hits) {
    for (auto u : active) {
        hits[u] = 0;
    }
    auto witness = stable_set(graph, active, unit, true, optimum);
    for (NetworKit::count t = 1;; ++t) {
        for (auto u : witness) {
            ++hits[u];
        }
        // The average of t maximizing vertices is optimal. Some clique inequality
        // is tight there by (3.2), since otherwise we could scale the average up.
        // Thus the maximum stable set weight for their sum is exactly t.
        std::vector<NetworKit::node> support;
        std::ranges::copy_if(
            active, std::back_inserter(support), [&](auto u) noexcept { return hits[u] != 0; });
        auto facet = stable_set(graph, std::move(support), hits, false, t);
        std::vector<NetworKit::node> missed;
        std::ranges::set_difference(active, facet, std::back_inserter(missed));
        if (perfect_theta(graph, missed, unit, true, optimum) < optimum) {
            // Lift to a maximal clique of the whole complement, as required for
            // a facet. This may also cover coordinates of zero residual weight.
            for (auto u : vertices) {
                auto incompatible = [&](auto v) noexcept { return u == v || graph.hasEdge(u, v); };
                if (std::ranges::none_of(facet, incompatible)) {
                    facet.push_back(u);
                }
            }
            return facet;
        }
        // A missed row has dot product zero with the candidate, versus one
        // for every previous row. Equal row sums force coefficients to sum to
        // one in any linear combination, so at most |active| rows can arise.
        witness = stable_set(graph, std::move(missed), unit, true, optimum);
    }
}

/**
 * Construct the dual of GLS (2.6c) on the complement for the unit objective of (7.2.1).
 *
 * Each tight clique facet has multiplier one. Subtracting it lowers the residual optimum
 * by one because each maximum clique loses one vertex and all clique sizes are integral.
 * Excess coverage gives the multipliers of the coordinate facets \f$-x_u \leq 0\f$.
 *
 * @param graph    Input perfect graph.
 * @param vertices Vertices of the current induced subgraph in increasing ID order.
 * @param unit     Vertex weights equal to one on the subgraph.
 * @param omega    Clique number \f$\omega\f$ of the subgraph.
 * @param hits     Workspace indexed by vertex ID for counting witness occurrences.
 * @param coverage Output number of rows containing each supplied vertex, indexed by ID.
 * @return A cover by \f$\omega\f$ maximal stable sets of the subgraph.
 */
std::vector<std::vector<NetworKit::node>> unit_dual(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::count> &unit, NetworKit::count omega,
    std::vector<NetworKit::count> &hits, std::vector<NetworKit::count> &coverage) {
    auto active = vertices;
    for (auto u : vertices) {
        coverage[u] = 0;
    }
    std::vector<std::vector<NetworKit::node>> facets;
    for (auto optimum = omega; optimum > 0; --optimum) {
        facets.push_back(tight_facet(graph, vertices, active, unit, optimum, hits));
        for (auto u : facets.back()) {
            ++coverage[u];
        }
        std::erase_if(active, [&](auto u) noexcept { return coverage[u] != 0; });
    }
    if (!active.empty()) {
        throw std::runtime_error("Incomplete GLS dual cover");
    }
    // The clique rows sum to 1 + (coverage - 1) and their costs sum to omega.
    // Every vertex of a fixed maximum clique has coverage 1. Hence at most
    // n - omega coordinate facets have a positive multiplier, as in (2.6c).
    return facets;
}

/**
 * Remove excess occurrences from a unit-multiplier cover to satisfy GLS (7.1).
 *
 * @param facets   Cover rows to trim in order, preserving the choice of \f$C_1\f$ in (7.2.2).
 * @param coverage Row counts indexed by vertex ID, reduced to one for each covered vertex.
 */
void normalize_clique_cover(
    std::vector<std::vector<NetworKit::node>> &facets, std::vector<NetworKit::count> &coverage) {
    for (auto& facet : facets) {
        std::erase_if(
            facet, [&](auto u) noexcept {
                if (coverage[u] == 1) {
                    return false;
                }
                --coverage[u];
                return true;
            });
    }
}

// GLS (7.2.1). Before normalization coverage[u] - 1 is the multiplier of
// -x_u <= 0. Afterwards each vertex belongs to exactly one row.
static std::vector<std::vector<NetworKit::node>> clique_cover(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::count> &unit, NetworKit::count omega,
    std::vector<NetworKit::count> &hits, std::vector<NetworKit::count> &coverage) {
    auto facets = unit_dual(graph, vertices, unit, omega, hits, coverage);
    normalize_clique_cover(facets, coverage);
    return facets;
}

void PerfectGraphVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::node> remaining;
    std::ranges::copy(graph.nodeRange(), std::back_inserter(remaining));
    const auto bound = graph.upperNodeIdBound();
    std::vector<NetworKit::count> colors(bound), unit(bound, 1), hits(bound), coverage(bound);
    auto omega = perfect_theta(graph, remaining, unit, true);
    clique = stable_set(graph, remaining, unit, true, omega);
    for (NetworKit::count color = 1; !remaining.empty(); ++color) {
        // GLS (7.2) on the complement. Every positive term in the normalized
        // dual meets every maximum clique, so removing C_1 decreases omega by one.
        const auto cover = clique_cover(graph, remaining, unit, omega, hits, coverage);
        for (auto u : cover.front()) {
            colors[u] = color;
        }
        std::erase_if(remaining, [&](auto u) noexcept { return colors[u] == color; });
        --omega;
    }
    finish(colors);
}

void PerfectGraphVertexColoring::check() const {
    VertexColoring::check();
    assert(clique.size() == getMaximumColor());
    for (NetworKit::index i = 0; i < clique.size(); ++i) {
        assert(graph.hasNode(clique[i]));
        for (NetworKit::index j = 0; j < i; ++j) {
            assert(graph.hasEdge(clique[i], clique[j]));
        }
    }
}

} /* namespace Koala */
