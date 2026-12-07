#include <concepts>

#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

#include "benchmark/utils.hpp"
#include "decomposition/KatsikarelisPlanarTreeDecomposition.hpp"
#include "vertex_cover/PlanarVertexCover.hpp"
#include "vertex_cover/planar/BakerKOuterplanarGraphVertexCover.hpp"
#include "vertex_cover/planar/BakerPlanarGraphVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderFixedTreewidthVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderPlanarGraphVertexCover.hpp"

template <typename T, typename... Args>
NetworKit::count run_algorithm(NetworKit::Graph &graph, const Args &...args) {
    if constexpr (std::derived_from<T, Koala::PlanarVertexCover>) {
        // TODO(codex): Check whether the graph is planar.
    }
    auto algorithm = T(graph, args...);
    algorithm.run();
    const auto& vertex_cover = algorithm.getVertexCover();
    std::cout << vertex_cover.size() << " " << std::flush;
    algorithm.check();
    return vertex_cover.size();
}

enum class Algorithm : std::uint32_t {
    KOUTERPLANAR,
    FIXED_TREEWIDTH,
    BAKER_PTAS,
    BODLAENDER_PTAS,
    PLANAR_SEPARATOR
};

std::map<std::string, Algorithm> ALGORITHM = {
    {"k-outerplanar", Algorithm::KOUTERPLANAR},
    {"fixed-treewidth", Algorithm::FIXED_TREEWIDTH},
    {"Baker", Algorithm::BAKER_PTAS},
    {"Bodlaender", Algorithm::BODLAENDER_PTAS},
    {"planar_separator", Algorithm::PLANAR_SEPARATOR}
};

void choose_algorithm(NetworKit::Graph &graph, Algorithm algorithm, double epsilon) {
    switch (algorithm) {
        case Algorithm::KOUTERPLANAR:
            run_algorithm<Koala::BakerKOuterplanarGraphVertexCover>(graph);
            break;
        case Algorithm::FIXED_TREEWIDTH: {
            Koala::KatsikarelisPlanarTreeDecomposition treewidth(graph);
            treewidth.run();
            run_algorithm<Koala::BodlaenderFixedTreewidthVertexCover>(
                graph, treewidth.getTreeDecomposition());
            break;
        }
        case Algorithm::BAKER_PTAS:
            run_algorithm<Koala::BakerPlanarGraphVertexCover>(graph, epsilon);
            break;
        case Algorithm::BODLAENDER_PTAS:
            run_algorithm<Koala::BodlaenderPlanarGraphVertexCover>(graph, epsilon);
            break;
        case Algorithm::PLANAR_SEPARATOR:
            run_algorithm<Koala::PlanarSeparatorVertexCover>(graph);
            break;
        default:
            throw std::invalid_argument("Unknown algorithm");
    }
}

int main(int argc, const char *argv[]) {
    if (argc < 3 || argc > 4) {
        std::cerr << "Usage: " << argv[0]
                  << " <algorithm> <file> [epsilon]"
                  << std::endl;
        return 1;
    }
    const std::string algorithm_name(argv[1]);
    const auto algorithm = ALGORITHM.find(algorithm_name);
    if (algorithm == ALGORITHM.end()) {
        throw std::invalid_argument(
            "Unknown algorithm: " + algorithm_name);
    }
    const bool is_approximation = algorithm->second == Algorithm::BAKER_PTAS
        || algorithm->second == Algorithm::BODLAENDER_PTAS;
    if (argc != (is_approximation ? 4 : 3)) {
        throw std::invalid_argument(
            "Baker, Bodlaender and planar require epsilon. Other modes take only a file.");
    }
    const double epsilon = is_approximation ? std::stod(argv[3]) : 0.0;
    Koala::Benchmark::executeForEachGraph(
        argv[2], [&](const std::string &label, NetworKit::Graph graph) {
            std::cout << label << " " << std::flush;
            choose_algorithm(graph, algorithm->second, epsilon);
            std::cout << std::endl;
        });
    return 0;
}
