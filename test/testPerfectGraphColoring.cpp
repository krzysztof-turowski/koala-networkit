#include <gtest/gtest.h>
#include <NTL/mat_ZZ.h>
#include <ranges>

#include <algorithm>
#include <cstdint>
#include <vector>

#include "cpp/coloring/details/PerfectGraphColoring.hpp"

TEST(PerfectGraphColoring, separation_at_the_semidefinite_boundary) {
    // Dividing by the trace gives the rational matrices for GLS (5.5).
    const auto scale = NTL::power2_ZZ(100);
    for (int delta : {-1, 0, 1}) {
        NTL::mat_ZZ matrix(NTL::INIT_SIZE, 2, 2);
        matrix[0][0] = matrix[1][1] = scale;
        matrix[0][1] = matrix[1][0] = scale + delta;
        auto work = matrix;
        work[1][0] = 0;  // Separation stores only the upper triangle.
        const auto v = Koala::separating_vector(work);
        if (delta <= 0) {
            EXPECT_EQ(v.length(), 0);
        } else {
            ASSERT_EQ(v.length(), 2);
            EXPECT_LT(v * (matrix * v), 0);
        }
    }

    // A zero pivot with a nonzero row gives equality at the center in (5.7).
    NTL::mat_ZZ matrix(NTL::INIT_SIZE, 2, 2);
    matrix[0][1] = matrix[1][0] = matrix[1][1] = 1;
    auto work = matrix;
    work[1][0] = 0;
    const auto v = Koala::separating_vector(work);
    ASSERT_EQ(v.length(), 2);
    EXPECT_FALSE(NTL::IsZero(v));
    EXPECT_EQ(v * (matrix * v), 0);
    matrix[0][0] = 1;
    EXPECT_GT(v * (matrix * v), 0);
}

TEST(PerfectGraphColoring, integer_certificates_at_rounding_boundaries) {
    // Move one numerator unit to either side of each rounding threshold.
    const auto unit = 9 * NTL::power2_ZZ(128);
    const auto radius = unit + 3;
    for (int delta : {-1, 0, 1}) {
        NTL::ZZ low(0), high(9);
        Koala::update_theta_bounds(3 * unit + unit / 16 + delta, unit, radius, low, high);
        EXPECT_EQ(low, delta > 0 ? 4 : 3);
        low = 0;
        high = 9;
        Koala::update_theta_bounds(
            3 * unit - unit / 16 - radius - 1 + delta, unit, radius, low, high);
        EXPECT_EQ(high, delta < 0 ? 2 : 3);

        // At the cut limit the gap and coefficient error together allow 3/16.
        const auto best = 3 * unit - 3 * unit / 16 + delta;
        EXPECT_EQ(Koala::theta_volume_bound(best, unit), delta < 0 ? 2 : 3);
    }
}

// Enumerate subsets independently of theta, with bits indexed by position in vertices.
static NetworKit::count maximum_weight(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices,
    const std::vector<NetworKit::count> &weights, bool clique) {
    NetworKit::count best = 0;
    for (uint32_t mask = 1; mask < (1u << vertices.size()); ++mask) {
        NetworKit::count weight = 0;
        bool valid = true;
        for (size_t i = 0; i < vertices.size(); ++i) {
            if (mask & (1u << i)) {
                weight += weights[vertices[i]];
                for (size_t j = 0; j < i; ++j) {
                    if ((mask & (1u << j)) && graph.hasEdge(vertices[i], vertices[j]) != clique) {
                        valid = false;
                    }
                }
            }
        }
        if (valid) {
            best = std::max(best, weight);
        }
    }
    return best;
}

static void check_unit_dual(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &vertices) {
    const auto bound = graph.upperNodeIdBound();
    std::vector<NetworKit::count> unit(bound, 1), hits(bound), coverage(bound), actual(bound);
    const auto omega = maximum_weight(graph, vertices, unit, true);
    auto rows = Koala::unit_dual(graph, vertices, unit, omega, hits, coverage);
    ASSERT_EQ(rows.size(), omega);
    for (const auto& row : rows) {
        for (auto u : row) {
            ++actual[u];
        }
        for (auto v : vertices) {
            const bool member = std::ranges::count(row, v) == 1;
            const auto adjacent = [&](auto u) noexcept { return graph.hasEdge(u, v); };
            EXPECT_EQ(member, std::ranges::none_of(row, adjacent));
        }
    }
    EXPECT_EQ(actual, coverage);
    for (auto u : vertices) {
        EXPECT_GE(coverage[u], 1u);
    }
    // The positive multipliers of the coordinate facets are the excess counts.
    const auto excess = std::ranges::count_if(
        actual, [](auto count) noexcept { return count > 1; });
    EXPECT_LE(omega + excess, vertices.size());

    Koala::normalize_clique_cover(rows, coverage);
    ASSERT_EQ(rows.size(), omega);
    std::ranges::fill(actual, 0);
    for (const auto& row : rows) {
        ASSERT_FALSE(row.empty());
        auto rest = vertices;
        for (auto u : row) {
            EXPECT_EQ(std::erase(rest, u), 1u);
            ++actual[u];
        }
        EXPECT_EQ(maximum_weight(graph, row, unit, false), row.size());
        EXPECT_EQ(maximum_weight(graph, rest, unit, true) + 1, omega);
    }
    EXPECT_EQ(actual, coverage);
    for (auto u : vertices) {
        EXPECT_EQ(coverage[u], 1u);
    }
}

TEST(PerfectGraphColoring, weighted_theta_deletions_and_all_dual_rows) {
    // All four-vertex graphs are perfect. Include a gap in the vertex IDs.
    const std::vector<NetworKit::node> vertices{0, 2, 3, 4};
    const std::vector<NetworKit::count> weights{2, 0, 3, 1, 2};
    for (uint32_t mask = 0; mask < 64; ++mask) {
        SCOPED_TRACE(mask);
        NetworKit::Graph graph(5);
        graph.removeNode(1);
        uint32_t bit = 1;
        for (auto u : vertices) {
            for (auto v : vertices) {
                if (u < v) {
                    if (mask & bit) {
                        graph.addEdge(u, v);
                    }
                    bit <<= 1;
                }
            }
        }
        for (bool complement : {false, true}) {
            const auto optimum = maximum_weight(graph, vertices, weights, complement);
            EXPECT_EQ(Koala::perfect_theta(graph, vertices, weights, complement), optimum);
            // GLS (6.4) tests deletions in reverse order. A retained vertex
            // must belong to every optimum of the current induced subgraph.
            auto expected = vertices;
            for (auto u : std::views::reverse(vertices)) {
                auto trial = expected;
                std::erase(trial, u);
                if (maximum_weight(graph, trial, weights, complement) == optimum) {
                    expected = trial;
                }
            }
            EXPECT_EQ(Koala::stable_set(graph, vertices, weights, complement, optimum), expected);
        }
        check_unit_dual(graph, vertices);
    }
}
