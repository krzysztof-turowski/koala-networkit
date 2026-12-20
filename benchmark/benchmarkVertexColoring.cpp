#include <concepts>

#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

#include "benchmark/utils.hpp"
#include "coloring/ChordalVertexColoring.hpp"
#include "coloring/CographVertexColoring.hpp"
#include "coloring/ExactVertexColoring.hpp"
#include "coloring/GreedyVertexColoring.hpp"
#include "coloring/PerfectGraphVertexColoring.hpp"
#include "recognition/ChordalGraphRecognition.hpp"
#include "recognition/CographRecognition.hpp"
#include "recognition/PerfectGraphRecognition.hpp"

template <typename T, typename... Args>
NetworKit::count run_algorithm(NetworKit::Graph &graph, const Args &...args) {
    auto run = [](T &&algorithm) {
        algorithm.run();
        algorithm.check();
        const auto size = algorithm.getMaximumColor();
        std::cout << size << " " << std::flush;
        return size;
    };
    if constexpr (std::derived_from<T, Koala::CographVertexColoring>) {
        Koala::HabibPaulCographRecognition recognition(graph);
        recognition.run();
        return run(T(graph, recognition.getCotree()));
    } else if constexpr (std::derived_from<T, Koala::ChordalVertexColoring>) {
        Koala::MaximumCardinalitySearchChordalGraphRecognition recognition(graph);
        recognition.run();
        return run(T(graph, recognition.getPEO()));
    } else {
        if constexpr (std::derived_from<T, Koala::PerfectGraphVertexColoring>) {
            Koala::PerfectGraphRecognition recognition(graph);
            recognition.run();
            if (!recognition.isPerfect()) {
                throw std::invalid_argument("Graph is not perfect");
            }
        }
        return run(T(graph, args...));
    }
}

enum class Algorithm : uint32_t {
    EXACT, RS, LF, SL, SLF, GIS, BROWN, CHRISTOFIDES, BRELAZ, KORMAN, PERFECT, COGRAPH, CHORDAL
};

std::map<std::string, Algorithm> ALGORITHM = {
    { "exact", Algorithm::EXACT },
    { "RS", Algorithm::RS }, { "LF", Algorithm::LF }, { "SL", Algorithm::SL },
    { "SLF", Algorithm::SLF }, { "GIS", Algorithm::GIS },
    { "Brown", Algorithm::BROWN },
    { "Christofides", Algorithm::CHRISTOFIDES },
    { "Brelaz", Algorithm::BRELAZ },
    { "Korman", Algorithm::KORMAN },
    { "perfect", Algorithm::PERFECT },
    { "cograph", Algorithm::COGRAPH },
    { "chordal", Algorithm::CHORDAL }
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

void choose_algorithm(NetworKit::Graph &graph, Algorithm algorithm) {
    std::set<NetworKit::count> colors;
    switch (algorithm) {
    case Algorithm::EXACT:
        colors.insert(run_algorithm<Koala::BrownEnumerationVertexColoring>(graph));
        colors.insert(run_algorithm<Koala::ChristofidesEnumerationVertexColoring>(graph));
        colors.insert(run_algorithm<Koala::BrelazEnumerationVertexColoring>(graph));
        colors.insert(run_algorithm<Koala::KormanEnumerationVertexColoring>(graph));
        assert(colors.size() == 1);
        break;
    case Algorithm::RS:
        run_algorithm<Koala::RandomSequentialVertexColoring>(graph);
        break;
    case Algorithm::LF:
        run_algorithm<Koala::LargestFirstVertexColoring>(graph);
        break;
    case Algorithm::SL:
        run_algorithm<Koala::SmallestLastVertexColoring>(graph);
        break;
    case Algorithm::SLF:
        run_algorithm<Koala::SaturatedLargestFirstVertexColoring>(graph);
        break;
    case Algorithm::GIS:
        run_algorithm<Koala::GreedyIndependentSetVertexColoring>(graph);
        break;
    case Algorithm::BROWN:
        run_algorithm<Koala::BrownEnumerationVertexColoring>(graph);
        break;
    case Algorithm::CHRISTOFIDES:
        run_algorithm<Koala::ChristofidesEnumerationVertexColoring>(graph);
        break;
    case Algorithm::BRELAZ:
        run_algorithm<Koala::BrelazEnumerationVertexColoring>(graph);
        break;
    case Algorithm::KORMAN:
        run_algorithm<Koala::KormanEnumerationVertexColoring>(graph);
        break;
    case Algorithm::PERFECT:
        run_algorithm<Koala::PerfectGraphVertexColoring>(graph);
        break;
    case Algorithm::COGRAPH:
        run_algorithm<Koala::CographVertexColoring>(graph);
        break;
    case Algorithm::CHORDAL:
        run_algorithm<Koala::ChordalVertexColoring>(graph);
        break;
    default:
        throw std::invalid_argument("Unknown algorithm");
    }
}

int main(int argc, const char *argv[]) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " <algorithm> <file>" << std::endl;
        return 1;
    }
    std::string algorithm_name(argv[1]);
    auto algorithm = ALGORITHM.find(algorithm_name);
    if (algorithm == ALGORITHM.end()) {
        throw std::invalid_argument("Unknown algorithm: " + algorithm_name);
    }
    Koala::Benchmark::executeForEachGraph(
        argv[2], [&](const std::string &label, NetworKit::Graph input_graph) {
        auto G = normalize_graph(input_graph);
        std::cout << label << " " << std::flush;
        choose_algorithm(G, algorithm->second);
        std::cout << std::endl;
    });
    return 0;
}
