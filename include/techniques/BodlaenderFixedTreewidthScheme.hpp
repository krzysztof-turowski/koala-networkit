#pragma once

#include <algorithm>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "decomposition/KatsikarelisKOuterplanarTreewidth.hpp"
#include "techniques/BodlaenderECC.hpp"

namespace Koala {

/** Bodlaender (ICALP 1988), Definition 2.7 and Section 3, applied to original edges. */
template <class Problem>
class BodlaenderFixedTreewidthScheme {
    using VertexLabel = typename Problem::VertexLabel;
    using EdgeLabel = typename Problem::EdgeLabel;
    using Constraints = typename Problem::ConstraintValues;
    using Cost = typename Problem::ObjectiveMonoid::Value;

 public:
    using Solution = typename Problem::Solution;
    struct Result {
        std::vector<std::optional<VertexLabel>> vertexLabels;
        std::vector<std::pair<NetworKit::node, NetworKit::node>> edges;
        std::vector<std::optional<EdgeLabel>> edgeLabels;
        Constraints constraints;
        Cost objective;
    };
    struct Statistics {
        std::size_t stages = 0, assignments = 0, traceRecords = 0, projectedEntries = 0;
        std::size_t compatibleTransitions = 0, maximumTableSize = 0;
    };

    BodlaenderFixedTreewidthScheme() = default;
    explicit BodlaenderFixedTreewidthScheme(Problem problem) : problem(std::move(problem)) {}

    Result solveECC(const NetworKit::Graph &G, const TreewidthDecomposition &td) {
        finished = false;
        outer.reset();
        stats = {};
        if (&td != &decomposition) decomposition = td;
        auto rooted = rootTree(G, decomposition);
        problem.prepare(G);
        Program program(problem, stats, G, decomposition, rooted);
        auto result = program.run();
        finished = true;
        return result;
    }

    Solution solve(const NetworKit::Graph &G, const TreewidthDecomposition &td) {
        return extract(G, solveECC(G, td));
    }
    Solution solve(const NetworKit::Graph &G, const PlanarGraphTools::PlaneEmbedding &embedding) {
        finished = false;
        outer.reset();
        KatsikarelisKOuterplanarTreewidth constructor(G, embedding);
        constructor.run();
        auto solution = solve(G, constructor.getTreewidthDecomposition());
        outer = constructor.getOuterplanarity();
        return solution;
    }
    Solution solve(const NetworKit::Graph &G, const PlanarGraphTools::PlaneEmbedding &embedding, const std::vector<NetworKit::node> &outerFace) {
        finished = false;
        outer.reset();
        return solve(G, PlanarGraphTools::computeLayers(G, embedding, outerFace).embedding);
    }
    const TreewidthDecomposition &getTreewidthDecomposition() const {
        if (!finished) throw std::runtime_error("No completed ECC decomposition");
        return decomposition;
    }
    NetworKit::count getOuterplanarity() const {
        if (!outer) throw std::runtime_error("Outerplanarity requires a completed embedded solve");
        return *outer;
    }
    const Statistics &getStatistics() const {
        if (!finished) throw std::runtime_error("No completed ECC solve");
        return stats;
    }

 private:
    Problem problem;
    TreewidthDecomposition decomposition;
    std::optional<NetworKit::count> outer;
    Statistics stats;
    bool finished = false;

    Solution extract(const NetworKit::Graph &G, const Result &result) {
        finished = false;
        if constexpr (requires { problem.extractSolution(G, result); }) {
            auto solution = problem.extractSolution(G, result);
            finished = true;
            return solution;
        } else {
            Solution solution;
            for (auto v : G.nodeRange()) {
                if (problem.isSelected(v, *result.vertexLabels[v]))
                    solution.insert(solution.end(), v);
            }
            finished = true;
            return solution;
        }
    }

    struct Entry {
        Constraints constraints;
        Cost cost;
        std::size_t predecessor = 0, childAssignment = 0, childEntry = 0;
    };
    using Bucket = std::vector<Entry>;
    using Table = std::vector<Bucket>;
    struct Variable {
        std::size_t id, stride, radix;
        std::size_t digit(std::size_t assignment) const { return assignment / stride % radix; }
    };
    struct Evaluation {
        std::size_t edge;
        Variable u, v, label;
    };
    struct Interface {
        std::size_t count = 1;
        std::vector<Variable> variables;
        std::vector<Evaluation> owned;
        std::vector<Table> stages;
        Variable locate(std::size_t id) const {
            auto it = std::lower_bound(
                variables.begin(), variables.end(), id,
                [](const auto &var, std::size_t value) { return var.id < value; });
            return *it;
        }
        void append(std::size_t id, std::size_t radix) {
            variables.push_back({id, count, radix});
            count = checkedECCProduct(count, radix);
        }
    };

    // Run-local storage. Domain ordinals identify immutable labels throughout the bag tree.
    struct Program {
        Problem &problem;
        Statistics &stats;
        const NetworKit::Graph &G;
        const TreewidthDecomposition &td;
        const RootedTreewidthDecomposition &tree;
        typename Problem::ConstraintMonoids monoids;
        typename Problem::ObjectiveMonoid objective;
        std::vector<std::vector<VertexLabel>> vertexDomains;
        std::vector<std::vector<EdgeLabel>> edgeDomains;
        std::vector<std::pair<NetworKit::node, NetworKit::node>> edges;
        std::vector<Interface> bags;

        Program(
            Problem &p, Statistics &s, const NetworKit::Graph &G, const TreewidthDecomposition &td,
            const RootedTreewidthDecomposition &tree)
            : problem(p), stats(s), G(G), td(td), tree(tree),
              monoids([&] {
                  if constexpr (requires { p.constraintMonoids(); }) {
                      return p.constraintMonoids();
                  } else {
                      return typename Problem::ConstraintMonoids{};
                  }
              }()),
              objective([&] {
                  if constexpr (requires { p.objectiveMonoid(); }) {
                      return p.objectiveMonoid();
                  } else {
                      return typename Problem::ObjectiveMonoid{};
                  }
              }()), vertexDomains(G.upperNodeIdBound()), bags(td.numberOfBags()) {}

        void computeInterfaces() {
            const std::size_t U = vertexDomains.size();
            std::vector<std::vector<std::size_t>> owned(bags.size());
            std::vector<NetworKit::node> seen(U, NetworKit::none);
            for (auto u : G.nodeRange()) {
                auto &&labels = problem.vertexLabels(u);
                vertexDomains[u].assign(labels.begin(), labels.end());
                if (vertexDomains[u].empty()) throw std::runtime_error("Empty ECC vertex domain");
                for (auto v : G.neighborRange(u)) {
                    if (u > v) continue;
                    if (seen[v] == u) throw std::invalid_argument("Parallel original ECC edge");
                    seen[v] = u;
                    std::size_t e = edges.size();
                    if (e > std::numeric_limits<std::size_t>::max() - U)
                        throw std::length_error("ECC variable ID overflow");
                    edges.emplace_back(u, v);
                    auto &&domain = problem.edgeLabels(u, v);
                    edgeDomains.emplace_back(domain.begin(), domain.end());
                    if (edgeDomains.back().empty())
                        throw std::runtime_error("Empty ECC edge domain");
                    owned[tree.edgeOwner(u, v)].push_back(e);
                }
            }
            std::vector<std::size_t> member(U, bags.size());
            for (auto it = tree.postorder.rbegin(); it != tree.postorder.rend(); ++it) {
                std::size_t i = *it;
                auto &bag = bags[i];
                for (auto v : td.getBag(i)) {
                    member[v] = i;
                    bag.append(v, vertexDomains[v].size());
                }
                std::vector<std::size_t> inherited, local;
                if (i != tree.root) {
                    for (auto &var : bags[tree.parent[i]].variables) {
                        if (var.id < U) continue;
                        std::size_t e = var.id - U;
                        auto [u, v] = edges[e];
                        if (member[u] == i && member[v] == i) inherited.push_back(e);
                    }
                }
                for (auto e : owned[i])
                    if (edgeDomains[e].size() != 1) local.push_back(e);
                std::vector<std::size_t> variables;
                std::merge(
                    inherited.begin(), inherited.end(), local.begin(), local.end(),
                    std::back_inserter(variables));
                for (auto e : variables) bag.append(U + e, edgeDomains[e].size());
                for (auto e : owned[i]) {
                    auto [u, v] = edges[e];
                    Variable label = edgeDomains[e].size() == 1 ? Variable{U + e, 1, 1}
                                                               : bag.locate(U + e);
                    bag.owned.push_back({e, bag.locate(u), bag.locate(v), label});
                }
            }
        }

        bool viable(const Constraints &c) const {
            if constexpr (requires { problem.canExtend(c); }) {
                return problem.canExtend(c);
            }
            return true;
        }

        Table initializeTemp(std::size_t i) {
            auto &bag = bags[i];
            Table table(bag.count);
            for (std::size_t a = 0; a < bag.count; ++a) {
                ++stats.assignments;
                auto constraints = eccConstraintIdentities(monoids);
                auto cost = objective.identity();
                for (auto &ev : bag.owned) {
                    auto [u, v] = edges[ev.edge];
                    VertexLabel x = vertexDomains[u][ev.u.digit(a)];
                    VertexLabel y = vertexDomains[v][ev.v.digit(a)];
                    EdgeLabel z = edgeDomains[ev.edge][ev.label.digit(a)];
                    constraints = composeECCConstraints(monoids, constraints, problem.val(u, v, x, y, z));
                    cost = objective.combine(cost, problem.valObjective(u, v, x, y, z));
                }
                if (viable(constraints)) table[a].push_back({constraints, cost});
            }
            return table;
        }

        void updateEntry(Bucket &bucket, Entry candidate) const {
            for (auto &old : bucket) {
                if (old.constraints != candidate.constraints) continue;
                if (objective.better(candidate.cost, old.cost)) old = std::move(candidate);
                return;
            }
            bucket.push_back(std::move(candidate));
        }

        // Matching mixed-radix codes express equality on all shared vertex and edge labels.
        static std::size_t projection(std::size_t assignment, const std::vector<Variable> &positions) {
            std::size_t result = 0;
            for (const auto &v : positions) result = result * v.radix + v.digit(assignment);
            return result;
        }

        Table projectTable(const Table &child, const std::vector<Variable> &positions, std::size_t size) {
            Table projected(size);
            for (std::size_t a = 0; a < child.size(); ++a) {
                auto &bucket = projected[projection(a, positions)];
                for (std::size_t j = 0; j < child[a].size(); ++j) {
                    const auto &entry = child[a][j];
                    updateEntry(bucket, {entry.constraints, entry.cost, 0, a, j});
                }
            }
            for (auto &bucket : projected) stats.projectedEntries += bucket.size();
            return projected;
        }

        Table calculateTemp(std::size_t i, std::size_t child) {
            const auto &parent = bags[i];
            const auto &other = bags[child];
            Table next(parent.count);
            std::vector<Variable> left, right;
            std::size_t j = 0, size = 1;
            for (auto &v : parent.variables) {
                while (j < other.variables.size() && other.variables[j].id < v.id) ++j;
                if (j == other.variables.size() || other.variables[j].id != v.id) continue;
                left.push_back(v);
                right.push_back(other.variables[j]);
                size = checkedECCProduct(size, v.radix);
            }
            auto projected = projectTable(other.stages.back(), right, size);
            const auto &previous = parent.stages.back();
            for (std::size_t a = 0; a < parent.count; ++a) {
                const auto &matches = projected[projection(a, left)];
                for (std::size_t k = 0; k < previous[a].size(); ++k) {
                    const auto &p = previous[a][k];
                    for (const auto &c : matches) {
                        ++stats.compatibleTransitions;
                        auto values = composeECCConstraints(monoids, p.constraints, c.constraints);
                        if (!viable(values)) continue;
                        updateEntry(
                            next[a], {values, objective.combine(p.cost, c.cost), k,
                                      c.childAssignment, c.childEntry});
                    }
                }
            }
            return next;
        }

        void calculateTable(std::size_t i) {
            auto &stages = bags[i].stages;
            stages.push_back(initializeTemp(i));
            for (auto child : tree.children[i]) stages.push_back(calculateTemp(i, child));
            for (const auto &table : stages) {
                std::size_t size = 0;
                for (const auto &bucket : table) size += bucket.size();
                ++stats.stages;
                stats.traceRecords += size;
                stats.maximumTableSize = std::max(stats.maximumTableSize, size);
            }
        }

        std::pair<std::size_t, std::size_t> findOptimalEntry() const {
            const auto &root = bags[tree.root].stages.back();
            std::optional<std::pair<std::size_t, std::size_t>> best;
            for (std::size_t a = 0; a < root.size(); ++a) {
                for (std::size_t k = 0; k < root[a].size(); ++k) {
                    const auto &e = root[a][k];
                    if (!problem.accepts(e.constraints)) continue;
                    if (!best || objective.better(e.cost, root[best->first][best->second].cost))
                        best = {a, k};
                }
            }
            if (!best) throw std::runtime_error("No feasible ECC labeling");
            return *best;
        }

        Result reconstructSolution(std::size_t assignment, std::size_t index) const {
            const auto &opt = bags[tree.root].stages.back()[assignment][index];
            Result result{{}, edges, {}, opt.constraints, opt.cost};
            result.vertexLabels.resize(vertexDomains.size());
            result.edgeLabels.resize(edges.size());
            struct Witness { std::size_t bag, assignment, entry; };
            std::vector<Witness> todo{{tree.root, assignment, index}};
            while (!todo.empty()) {
                auto [i, a, k] = todo.back();
                todo.pop_back();
                const auto &bag = bags[i];
                for (auto v : tree.ownedVertices[i])
                    result.vertexLabels[v] = vertexDomains[v][bag.locate(v).digit(a)];
                for (auto &ev : bag.owned)
                    result.edgeLabels[ev.edge] = edgeDomains[ev.edge][ev.label.digit(a)];
                for (std::size_t j = tree.children[i].size(); j; --j) {
                    const auto &e = bag.stages[j][a][k];
                    todo.push_back({tree.children[i][j - 1], e.childAssignment, e.childEntry});
                    k = e.predecessor;
                }
            }
            return result;
        }
        Result run() {
            computeInterfaces();
            for (auto i : tree.postorder) calculateTable(i);
            auto [a, k] = findOptimalEntry();
            return reconstructSolution(a, k);
        }
    };
};
}  // namespace Koala
