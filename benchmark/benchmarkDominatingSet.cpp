#include <concepts>

#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

#include "benchmark/utils.hpp"
#include "decomposition/KatsikarelisPlanarTreeDecomposition.hpp"
#include "dominating_set/ExactDominatingSet.hpp"
#include "dominating_set/PlanarDominatingSet.hpp"
#include "dominating_set/planar/BakerKOuterplanarGraphDominatingSet.hpp"
#include "dominating_set/planar/BakerPlanarGraphDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderFixedTreewidthDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderPlanarGraphDominatingSet.hpp"
#include "set_cover/BranchAndReduceSetCover.hpp"

template <typename T, typename... Args>
NetworKit::count run_algorithm(NetworKit::Graph &graph, const Args &...args) {
    if constexpr (std::derived_from<T, Koala::PlanarDominatingSet>) {
        // TODO(codex): Check whether the graph is planar.
    }
    auto algorithm = T(graph, args...);
    algorithm.run();
    const auto& dominating_set = algorithm.getDominatingSet();
    std::cout << dominating_set.size() << " " << std::flush;
    algorithm.check();
    return dominating_set.size();
}

enum class Algorithm : uint32_t {
    EXACT, FKW, SCHIERMEYER, GRANDONI, FGK, ROOIJ,
    KOUTERPLANAR, FIXED_TREEWIDTH, BAKER_PTAS, BODLAENDER_PTAS
};

std::map<std::string, Algorithm> ALGORITHM = {
    { "exact", Algorithm::EXACT },
    { "FKW", Algorithm::FKW },
    { "Schiermeyer", Algorithm::SCHIERMEYER },
    { "Grandoni", Algorithm::GRANDONI },
    { "FGK", Algorithm::FGK },
    { "Rooij", Algorithm::ROOIJ },
    { "k-outerplanar", Algorithm::KOUTERPLANAR },
    { "fixed-treewidth", Algorithm::FIXED_TREEWIDTH },
    { "Baker", Algorithm::BAKER_PTAS },
    { "Bodlaender", Algorithm::BODLAENDER_PTAS }
};

void choose_algorithm(NetworKit::Graph &graph, Algorithm algorithm, double epsilon) {
    std::set<NetworKit::count> dominating_sets;
    switch (algorithm) {
    case Algorithm::EXACT:
        dominating_sets.insert(run_algorithm<Koala::FominKratschWoegingerDominatingSet>(graph));
        dominating_sets.insert(run_algorithm<Koala::SchiermeyerDominatingSet>(graph));
        dominating_sets.insert(
            run_algorithm<Koala::BranchAndReduceDominatingSet<Koala::GrandoniSetCover>>(graph));
        dominating_sets.insert(
            run_algorithm<
            Koala::BranchAndReduceDominatingSet<Koala::FominGrandoniKratschSetCover>>(graph));
        dominating_sets.insert(
            run_algorithm<
            Koala::BranchAndReduceDominatingSet<Koala::RooijBodlaenderSetCover>>(graph));
        assert(dominating_sets.size() == 1);
        break;
    case Algorithm::FKW:
        run_algorithm<Koala::FominKratschWoegingerDominatingSet>(graph);
        break;
    case Algorithm::SCHIERMEYER:
        run_algorithm<Koala::SchiermeyerDominatingSet>(graph);
        break;
    case Algorithm::GRANDONI:
        run_algorithm<Koala::BranchAndReduceDominatingSet<Koala::GrandoniSetCover>>(graph);
        break;
    case Algorithm::FGK:
        run_algorithm<Koala::BranchAndReduceDominatingSet<Koala::FominGrandoniKratschSetCover>>(
            graph);
        break;
    case Algorithm::ROOIJ:
        run_algorithm<Koala::BranchAndReduceDominatingSet<Koala::RooijBodlaenderSetCover>>(graph);
        break;
    case Algorithm::KOUTERPLANAR:
        run_algorithm<Koala::BakerKOuterplanarGraphDominatingSet>(graph);
        break;
    case Algorithm::FIXED_TREEWIDTH: {
        Koala::KatsikarelisPlanarTreeDecomposition treewidth(graph);
        treewidth.run();
        run_algorithm<Koala::BodlaenderFixedTreewidthDominatingSet>(
            graph, treewidth.getTreeDecomposition());
        break;
    }
    case Algorithm::BAKER_PTAS:
        run_algorithm<Koala::BakerPlanarGraphDominatingSet>(graph, epsilon);
        break;
    case Algorithm::BODLAENDER_PTAS:
        run_algorithm<Koala::BodlaenderPlanarGraphDominatingSet>(graph, epsilon);
        break;
    default:
        throw std::invalid_argument("Unknown algorithm");
    }
}

int main(int argc, char **argv) {
    if (argc < 3 || argc > 4) {
        std::cerr << "Usage: " << argv[0] << " <algorithm> <file> [epsilon]" << std::endl;
        return 1;
    }
    std::string algorithm_name(argv[1]);
    auto algorithm = ALGORITHM.find(algorithm_name);
    if (algorithm == ALGORITHM.end()) {
        throw std::invalid_argument("Unknown algorithm: " + algorithm_name);
    }
    const bool is_approximation = algorithm->second == Algorithm::BAKER_PTAS
        || algorithm->second == Algorithm::BODLAENDER_PTAS;
    if (argc != (is_approximation ? 4 : 3)) {
        throw std::invalid_argument("PTAS requires epsilon. Other modes take only a file.");
    }
    const double epsilon = is_approximation ? std::stod(argv[3]) : 0.0;
    Koala::Benchmark::executeForEachGraph(
        argv[2], [&](const std::string &label, NetworKit::Graph G) {
        std::cout << label << " " << std::flush;
        choose_algorithm(G, algorithm->second, epsilon);
        std::cout << std::endl;
    });
    return 0;
}
