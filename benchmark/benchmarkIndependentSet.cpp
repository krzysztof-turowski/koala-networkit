#include <concepts>

#include <cassert>
#include <iostream>
#include <map>
#include <set>
#include <string>

#include "benchmark/utils.hpp"
#include "decomposition/KatsikarelisPlanarTreeDecomposition.hpp"
#include "independent_set/ChordalIndependentSet.hpp"
#include "independent_set/CographIndependentSet.hpp"
#include "independent_set/IndependentSet.hpp"
#include "independent_set/PlanarIndependentSet.hpp"
#include "independent_set/planar/BakerKOuterplanarGraphIndependentSet.hpp"
#include "independent_set/planar/BakerPlanarGraphIndependentSet.hpp"
#include "independent_set/planar/BodlaenderFixedTreewidthIndependentSet.hpp"
#include "independent_set/planar/BodlaenderPlanarGraphIndependentSet.hpp"
#include "recognition/ChordalGraphRecognition.hpp"
#include "recognition/CographRecognition.hpp"

template <typename T, typename... Args>
NetworKit::count run_algorithm(NetworKit::Graph &graph, const Args &...args) {
    auto run = [](T &&algorithm) {
        algorithm.run();
        algorithm.check();
        const auto size = algorithm.getIndependentSet().size();
        std::cout << size << " " << std::flush;
        return size;
    };
    if constexpr (std::derived_from<T, Koala::CographIndependentSet>) {
        Koala::HabibPaulCographRecognition recognition(graph);
        recognition.run();
        return run(T(graph, recognition.cotree));
    } else if constexpr (std::derived_from<T, Koala::ChordalIndependentSet>) {
        Koala::MaximumCardinalitySearchChordalGraphRecognition recognition(graph);
        recognition.run();
        return run(T(graph, recognition.getPEO()));
    } else {
        if constexpr (std::derived_from<T, Koala::PlanarIndependentSet>) {
            // TODO(codex): Check whether the graph is planar.
        }
        return run(T(graph, args...));
    }
}

enum class Algorithm : uint32_t {
    EXACT, BRUTE_FORCE, MIS1, MIS2, MIS3, MIS4, MIS5,
    MEASURE_AND_CONQUER, COGRAPH, CHORDAL,
    KOUTERPLANAR, FIXED_TREEWIDTH, BAKER_PTAS, BODLAENDER_PTAS
};

std::map<std::string, Algorithm> ALGORITHM = {
    { "exact", Algorithm::EXACT },
    { "bruteforce", Algorithm::BRUTE_FORCE },
    { "MIS1", Algorithm::MIS1 }, { "MIS2", Algorithm::MIS2 }, { "MIS3", Algorithm::MIS3 },
    { "MIS4", Algorithm::MIS4 }, { "MIS5", Algorithm::MIS5 },
    { "MeasureAndConquer", Algorithm::MEASURE_AND_CONQUER },
    { "cograph", Algorithm::COGRAPH },
    { "chordal", Algorithm::CHORDAL },
    { "k-outerplanar", Algorithm::KOUTERPLANAR },
    { "fixed-treewidth", Algorithm::FIXED_TREEWIDTH },
    { "Baker", Algorithm::BAKER_PTAS },
    { "Bodlaender", Algorithm::BODLAENDER_PTAS }
};

NetworKit::Graph normalize_graph(NetworKit::Graph &G_directed) {
    NetworKit::Graph G = NetworKit::Graph(G_directed.numberOfNodes(), true, false);
    G_directed.forEdges(
        [&](NetworKit::node u, NetworKit::node v, NetworKit::edgeweight w) {
            if (!G.hasEdge(u, v) && !G.hasEdge(v, u) && w > 0) {
                G.addEdge(u, v);
            }
        });
    return G;
}

void choose_algorithm(NetworKit::Graph &graph, Algorithm algorithm, double epsilon) {
    std::set<NetworKit::count> independent_sets;
    switch (algorithm) {
    case Algorithm::EXACT:
        independent_sets.insert(run_algorithm<Koala::BruteForceIndependentSet>(graph));
        independent_sets.insert(run_algorithm<Koala::Mis1IndependentSet>(graph));
        independent_sets.insert(run_algorithm<Koala::Mis2IndependentSet>(graph));
        independent_sets.insert(run_algorithm<Koala::Mis3IndependentSet>(graph));
        independent_sets.insert(run_algorithm<Koala::Mis4IndependentSet>(graph));
        independent_sets.insert(run_algorithm<Koala::Mis5IndependentSet>(graph));
        independent_sets.insert(run_algorithm<Koala::MeasureAndConquerIndependentSet>(graph));
        assert(independent_sets.size() == 1);
        break;
    case Algorithm::BRUTE_FORCE:
        run_algorithm<Koala::BruteForceIndependentSet>(graph);
        break;
    case Algorithm::MIS1:
        run_algorithm<Koala::Mis1IndependentSet>(graph);
        break;
    case Algorithm::MIS2:
        run_algorithm<Koala::Mis2IndependentSet>(graph);
        break;
    case Algorithm::MIS3:
        run_algorithm<Koala::Mis3IndependentSet>(graph);
        break;
    case Algorithm::MIS4:
        run_algorithm<Koala::Mis4IndependentSet>(graph);
        break;
    case Algorithm::MIS5:
        run_algorithm<Koala::Mis5IndependentSet>(graph);
        break;
    case Algorithm::MEASURE_AND_CONQUER:
        run_algorithm<Koala::MeasureAndConquerIndependentSet>(graph);
        break;
    case Algorithm::COGRAPH:
        run_algorithm<Koala::CographIndependentSet>(graph);
        break;
    case Algorithm::KOUTERPLANAR:
        run_algorithm<Koala::BakerKOuterplanarGraphIndependentSet>(graph);
        break;
    case Algorithm::FIXED_TREEWIDTH: {
        Koala::KatsikarelisPlanarTreeDecomposition treewidth(graph);
        treewidth.run();
        run_algorithm<Koala::BodlaenderFixedTreewidthIndependentSet>(
            graph, treewidth.getTreeDecomposition());
        break;
    }
    case Algorithm::BAKER_PTAS:
        run_algorithm<Koala::BakerPlanarGraphIndependentSet>(graph, epsilon);
        break;
    case Algorithm::BODLAENDER_PTAS:
        run_algorithm<Koala::BodlaenderPlanarGraphIndependentSet>(graph, epsilon);
        break;
    case Algorithm::CHORDAL:
        run_algorithm<Koala::ChordalIndependentSet>(graph);
        break;
    default:
        throw std::invalid_argument("Unknown algorithm");
    }
}

int main(int argc, const char *argv[]) {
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
        argv[2], [&](const std::string &label, NetworKit::Graph input_graph) {
        auto G = normalize_graph(input_graph);
        std::cout << label << " " << std::flush;
        choose_algorithm(G, algorithm->second, epsilon);
        std::cout << std::endl;
    });
    return 0;
}
