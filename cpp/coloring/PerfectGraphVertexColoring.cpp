/*
 * PerfectGraphVertexColoring.cpp
 *
 *  Created on: 30.03.2023
 *      Author: Adrian Siwiec
 *      Ported by: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#include "coloring/PerfectGraphVertexColoring.hpp"

#include <NTL/mat_ZZ.h>

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Koala {

// Grötschel–Lovász–Schrijver (5.5). Symmetric fraction-free elimination
// computes the successive principal minors. A zero Schur row is dependent
// and can be skipped. At the first bad pivot, back substitution gives the
// cofactor column of (5.5.5), with quadratic form <= 0. A zero pivot with
// a nonzero row gives a valid central cut even in the equality case.
static NTL::vec_ZZ separating_vector(NTL::mat_ZZ &matrix) {
    const auto n = matrix.NumRows();
    NTL::ZZ minor(1);
    for (int64_t i = 0; i < n; ++i) {
        const auto& pivot = matrix[i][i];
        if (pivot <= 0) {
            if (pivot == 0 && NTL::IsZero(matrix[i])) {
                continue;
            }
            NTL::vec_ZZ vector(NTL::INIT_SIZE, n);
            vector[i] = minor;
            for (int64_t j = i - 1; j >= 0; --j) {
                if (matrix[j][j] > 0) {
                    vector[j] = -(matrix[j] * vector) / matrix[j][j];
                }
            }
            return vector;
        }
        for (int64_t j = i + 1; j < n; ++j) {
            for (int64_t k = j; k < n; ++k) {
                matrix[j][k] = (pivot * matrix[j][k] - matrix[i][j] * matrix[i][k]) / minor;
            }
        }
        minor = pivot;
    }
    return {};
}

// (2.3.9)–(2.3.12). Store the center and shape with a common denominator.
// Integer square roots round each center displacement toward zero. The
// rank-one update to the shape needs no square root.
class ThetaEllipsoid {
 public:
    ThetaEllipsoid(int64_t n, int64_t dimension)
        : d(dimension), guard(1024 * NTL::power_ZZ(d, 3)), scale(n * guard * 4),
          eigen_bound(scale), center(NTL::INIT_SIZE, d) {
        NTL::ident(shape, d);
        shape *= scale;
        for (int64_t i = 0; i < n - 1; ++i) {
            center[i] = scale / n;
        }
    }

    void cut(const NTL::vec_ZZ &direction) {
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

        // Adaptive precision in place of allocating the final bit budget up front.
        // Before the GLS inflation, H = A - 2bb'/(d+1) >= (d-1)A/(d+1).
        // Keep scale * lambda_min(H) >= 1024 d^3. Rounding then costs at most
        // 1/(1024 d²) in relative shape and in the H-norm of the center shift.
        // The extra inflation over d²/(d²-1) exceeds 1/(8d²), absorbing both.
        eigen_bound = eigen_bound * (d - 1) / (d + 1);
        while (eigen_bound < 4 * guard) {
            scale *= 2;
            shape *= 2;
            center *= 2;
            eigen_bound *= 2;
        }
    }

    const int64_t d;
    const NTL::ZZ guard;
    NTL::ZZ scale, eigen_bound;
    NTL::vec_ZZ center;
    NTL::mat_ZZ shape;
};

// Coordinates from §5 are the first n-1 diagonal entries followed by nonedges.
// The last diagonal is fixed by the trace. All other entries are zero.
static NTL::vec_ZZ separate(
    int64_t n, const std::vector<std::pair<int64_t, int64_t>> &nonedges,
    const ThetaEllipsoid &ellipsoid) {
    NTL::mat_ZZ matrix(NTL::INIT_SIZE, n, n);
    matrix[n - 1][n - 1] = ellipsoid.scale;
    for (int64_t i = 0; i < n - 1; ++i) {
        matrix[i][i] = ellipsoid.center[i];
        matrix[n - 1][n - 1] -= matrix[i][i];
    }
    int64_t index = n - 1;
    for (auto [i, j] : nonedges) {
        matrix[i][j] = ellipsoid.center[index++];
    }
    const auto v = separating_vector(matrix);
    if (!v.length()) {
        return {};
    }
    // Return -D in (5.5.6), the gradient of v'Bv pointing into the retained half.
    NTL::vec_ZZ direction(NTL::INIT_SIZE, ellipsoid.d);
    for (int64_t i = 0; i < n - 1; ++i) {
        direction[i] = NTL::sqr(v[i]) - NTL::sqr(v[n - 1]);
    }
    index = n - 1;
    for (auto [i, j] : nonedges) {
        direction[index++] = 2 * v[i] * v[j];
    }
    return direction;
}

// Integral weighted theta of an induced perfect graph or its complement.
// Weights are positive on the supplied vertices. A known upper bound can be
// supplied when testing whether a vertex is dispensable in (6.4).
static NetworKit::count perfect_theta(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::count> &weight, bool complement,
    NetworKit::count upper = NetworKit::none) {
    const int64_t n = vertices.size();
    std::vector<std::pair<int64_t, int64_t>> nonedges;
    NTL::ZZ sum, low;
    for (int64_t i = 0; i < n; ++i) {
        const auto w = NTL::to_ZZ(weight[vertices[i]]);
        low = std::max(low, w);
        sum += w;
        for (int64_t j = i + 1; j < n; ++j) {
            if (graph.hasEdge(vertices[i], vertices[j]) == complement) {
                nonedges.emplace_back(i, j);
            }
        }
    }
    // Complete and edgeless graphs include all cases of dimension below two.
    if (nonedges.empty()) {
        return NTL::conv<NetworKit::count>(low);
    }
    if (2 * NTL::to_ZZ(nonedges.size()) == NTL::to_ZZ(n) * (n - 1)) {
        return NTL::conv<NetworKit::count>(sum);
    }

    // (4.21), (6.1)–(6.3). Approximate each square root down to a multiple
    // of 1/Q. Since |B_ij| <= 1, total objective error is below 1/16.
    const auto Q = 16 * NTL::power_ZZ(n, 2);
    const int64_t d = n - 1 + nonedges.size();
    NTL::vec_ZZ objective(NTL::INIT_SIZE, d);
    const auto constant = Q * NTL::to_ZZ(weight[vertices.back()]);
    for (int64_t i = 0; i < n - 1; ++i) {
        objective[i] = Q * NTL::to_ZZ(weight[vertices[i]]) - constant;
    }
    int64_t index = n - 1;
    for (auto [i, j] : nonedges) {
        auto product = NTL::to_ZZ(weight[vertices[i]]) * NTL::to_ZZ(weight[vertices[j]]);
        objective[index++] = 2 * NTL::SqrRoot(product * Q * Q);
    }

    ThetaEllipsoid ellipsoid(n, d);
    NTL::ZZ high = std::min(sum, NTL::to_ZZ(upper));
    // (5.2) gives R=1 and r >= 1/n³. With E=1/8, the near-optimal body
    // contains a ball of radius r/(16 ||c||). The log volume ratio per cut
    // is <= -1/(4d) + 1/(1024d), including rounding, so this many cuts suffice.
    const auto norm_bound = NTL::SqrRoot(objective * objective) + 1;
    const auto bits = NTL::NumBits(16 * NTL::power_ZZ(n, 3) * norm_bound / Q + 1);
    auto steps = 4 * NTL::power_ZZ(d, 2) * bits;
    NTL::ZZ best, denominator(1);
    while (low < high && steps > 0) {
        auto direction = separate(n, nonedges, ellipsoid);
        if (!direction.length()) {
            // The center is feasible. Its value bounds theta from below.
            // Every cut retains an optimum, hence ellipsoid support bounds it
            // from above. Intersect both bounds with the integer lattice.
            const auto& scale = ellipsoid.scale;
            const auto value = constant * scale + objective * ellipsoid.center;
            const auto unit = Q * scale;
            const auto radius = NTL::SqrRoot(scale * (objective * (ellipsoid.shape * objective)));
            if (value * denominator > best * unit) {
                best = value;
                denominator = unit;
            }
            low = std::max(low, (value - unit / 16 + unit - 1) / unit);
            high = std::min(high, (value + unit / 16 + radius + 1) / unit);
            direction = objective;
        }
        ellipsoid.cut(direction);
        --steps;
    }
    if (steps == 0 && low < high) {
        // (2.4) bounds the remaining objective gap by 1/8. Including both
        // coefficient errors gives width <= 1/4, hence at most one integer.
        high = std::min(high, (best + 3 * denominator / 16) / denominator);
    }
    if (low != high) {
        throw std::runtime_error("No integral theta value for this graph");
    }
    return NTL::conv<NetworKit::count>(low);
}

// GLS (6.4). A retained vertex belongs to every remaining optimum. Removing
// dispensable vertices preserves that fact, so the final set itself is optimal.
static std::vector<NetworKit::node> stable_set(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> vertices,
    const std::vector<NetworKit::count> &weight, bool complement, NetworKit::count optimum) {
    for (size_t i = vertices.size(); i > 0 && vertices.size() > 1; --i) {
        const auto u = vertices[i - 1];
        vertices.erase(vertices.begin() + i - 1);
        if (perfect_theta(graph, vertices, weight, complement, optimum) < optimum) {
            vertices.insert(vertices.begin() + i - 1, u);
        }
    }
    NetworKit::count total = 0;
    for (auto u : vertices) {
        total += weight[u];
        for (auto v : vertices) {
            if (u < v && graph.hasEdge(u, v) != complement) {
                throw std::runtime_error("GLS found an unstable optimum");
            }
        }
    }
    if (total != optimum) {
        throw std::runtime_error("GLS could not certify the optimum weight");
    }
    return vertices;
}

void PerfectGraphVertexColoring::run() {
    hasRun = false;
    clique.clear();
    std::vector<NetworKit::node> remaining;
    for (auto u : graph.nodeRange()) {
        remaining.push_back(u);
    }
    const auto bound = graph.upperNodeIdBound();
    std::vector<NetworKit::count> colors(bound), unit(bound, 1), hits(bound);
    auto omega = perfect_theta(graph, remaining, unit, true);
    for (NetworKit::count color = 1; !remaining.empty(); ++color) {
        // GLS (7.2) on the complement. Construct the first positive term of
        // (7.1) lazily. Its coefficient can be one if deletion lowers omega.
        auto witness = stable_set(graph, remaining, unit, true, omega);
        if (color == 1) {
            clique = witness;
        }
        for (auto u : remaining) {
            hits[u] = 0;
        }
        for (NetworKit::count constraints = 1;; ++constraints) {
            for (auto u : witness) {
                ++hits[u];
            }
            // A stable set hits at most one vertex per maximum clique. In an
            // omega-coloring every class hits them all, so the bound is attained.
            std::vector<NetworKit::node> support;
            for (auto u : remaining) {
                if (hits[u]) {
                    support.push_back(u);
                }
            }
            const auto stable = stable_set(graph, support, hits, false, constraints);
            for (auto u : stable) {
                colors[u] = color;
            }
            std::vector<NetworKit::node> rest;
            for (auto u : remaining) {
                if (!colors[u]) {
                    rest.push_back(u);
                }
            }
            if (perfect_theta(graph, rest, unit, true, omega) < omega) {
                --omega;
                remaining.swap(rest);
                break;
            }
            // A missed maximum clique is linearly independent of those already
            // imposed. Its incidence vector has dot product zero with this stable
            // set, versus one for every previous row. Equal row sums would force
            // coefficients in any linear combination to sum to one. At most n rows.
            witness = stable_set(graph, rest, unit, true, omega);
            for (auto u : stable) {
                colors[u] = 0;
            }
        }
    }
    finish(colors);
}

void PerfectGraphVertexColoring::check() const {
    VertexColoring::check();
    assert(clique.size() == getMaximumColor());
#ifndef NDEBUG
    for (auto u : clique) {
        for (auto v : clique) {
            assert(u == v || graph.hasEdge(u, v));
        }
    }
#endif
}

} /* namespace Koala */
