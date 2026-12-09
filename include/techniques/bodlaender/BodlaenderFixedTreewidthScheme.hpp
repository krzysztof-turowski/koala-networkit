#pragma once

#include <algorithm>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "decomposition/KatsikarelisPlanarTreeDecomposition.hpp"
#include "techniques/bodlaender/BodlaenderECC.hpp"

namespace Koala {

/**
 * Exact optimization by edge condition composition (ECC), Definition 2.7 and Section 3.
 *
 * Each original edge is evaluated in the highest bag containing its endpoints. Child tables
 * are joined on common labels, retaining the best objective for each aggregate constraint
 * value. Backtracking from an accepting root entry recovers the optimal labeling.
 * The supplied-decomposition overload accepts undirected graphs without parallel edges
 * and borrows its tree only for the duration of the call.
 * Embedding overloads first construct a decomposition of the planar input.
 *
 * @tparam Problem Supplies label domains, constraint and objective monoids, and acceptance.
 *         The sizes of the label domains help determine the cost of a bag table.
 *
 * @see H. L. Bodlaender, "Dynamic Programming on Graphs with Bounded Treewidth", ICALP, 1988.
 *      https://doi.org/10.1007/3-540-19488-6_110
 */
template <class Problem>
class BodlaenderFixedTreewidthScheme {
    using Cost = typename Problem::ObjectiveMonoid::Value;
    using TreeDecompositionAlgorithm = KatsikarelisPlanarTreeDecomposition;

 public:
    /** Use the default edge condition adapter. */
    BodlaenderFixedTreewidthScheme() = default;

    /**
     * Use a configured edge condition composition.
     *
     * @param problem Problem adapter to store.
     */
    explicit BodlaenderFixedTreewidthScheme(Problem problem) : problem(std::move(problem)) {}

     * @param graph Undirected graph without parallel edges.
     * @param td Valid decomposition of graph. Keep it alive while the solver uses it.
    /**
     * Extract a problem solution from the optimal labeling.
     *
     * @param graph Undirected graph without parallel edges.
     * @param td Valid decomposition of graph.
     * @return The solution decoded by the problem adapter.
     */
    typename Problem::Solution solve(const NetworKit::Graph &graph, const TreeDecomposition &td) {
        return extract(graph, solve_ecc(graph, td));
    }
    typename Problem::Solution solve(const NetworKit::Graph&, const TreeDecomposition&&) = delete;

    /**
     * Construct a tree decomposition from the supplied embedding.
     *
     * @param graph Undirected planar graph without parallel edges.
     * @param embedding Rotation system and exterior incidences for graph.
     * @return The solution decoded by the problem adapter.
     */
    typename Problem::Solution solve(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding) {
        hasRun = false;
        TreeDecompositionAlgorithm constructor(graph, embedding);
        constructor.run();
        auto solution = solve(graph, constructor.getTreeDecomposition());
        outer = constructor.getOuterplanarity();
        hasRun = true;
        return solution;
    }

    /**
     * Construct a tree decomposition from the rotation and prescribed exterior vertices.
     *
     * @param graph Undirected planar graph without parallel edges.
     * @param embedding Rotation system and exterior incidences for graph.
     * @param outer_face Vertices of the chosen exterior face in each component.
     * @return The solution decoded by the problem adapter.
     */
    typename Problem::Solution solve(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding,
        const std::vector<NetworKit::node> &outer_face) {
        hasRun = false;
        return solve(
            graph, PlanarGraphTools::computeLayers(graph, embedding, outer_face).embedding);
    }

    /**
     * @return The peeling depth of the last embedded solve.
     * @throws std::runtime_error If the last solve did not complete with an embedding.
     */
    NetworKit::count getOuterplanarity() const {
        if (!hasRun) throw std::runtime_error("Outerplanarity requires a completed embedded solve");
        return outer;
    }

 private:
    Problem problem;
    NetworKit::count outer = 0;
    bool hasRun = false;

    /**
     * An optimal labeling, its aggregate constraints, and its objective value.
     *
     * vertexLabels is indexed by original vertex ID, with absent IDs left empty. edgeLabels[i]
     * labels the original edge edges[i]. These indices refer to the solver's edge enumeration.
     * The objective aggregates edge contributions. For the built-in cardinality problems,
     * selected isolates appear in the solution and contribute zero to this field.
     */
    struct Result {
        std::vector<std::optional<typename Problem::VertexLabel>> vertexLabels;
        std::vector<std::pair<NetworKit::node, NetworKit::node>> edges;
        std::vector<std::optional<typename Problem::EdgeLabel>> edgeLabels;
        typename Problem::ConstraintValues constraints;
        Cost objective;
    };

    struct Entry {
        typename Problem::ConstraintValues constraints;
        Cost cost;
        std::size_t predecessor = 0, child_assignment = 0, child_entry = 0;
    };
    using Bucket = std::vector<Entry>;
    using Table = std::vector<Bucket>;
    struct Variable {
        NetworKit::index id;
        std::size_t stride, radix;
        std::size_t digit(std::size_t assignment) const { return assignment / stride % radix; }
    };
    struct Evaluation {
        NetworKit::edgeid edge;
        Variable v, w, label;
    };

    /**
     * Extend the assignment space by one domain.
     *
     * @param a Number of assignments to the preceding variables.
     * @param b Number of labels in the new domain.
     * @return The number of joint assignments.
     * @throws std::length_error If the product exceeds the index range.
     */
    static std::size_t checked_product(std::size_t a, std::size_t b) {
        if (a && b > std::numeric_limits<std::size_t>::max() / a)
            throw std::length_error("ECC assignment space exceeds index range");
        return a * b;
    }

    /** Return the tuple of neutral elements for the supplied constraint monoids. */
    template <class Monoids>
    static auto constraint_identities(const Monoids &monoids) {
        return std::apply(
            [](const auto &...m) { return std::make_tuple(m.identity()...); }, monoids);
    }

    /** Combine corresponding components of two tuples using their constraint monoids. */
    template <class Monoids, class Values>
    static Values compose_constraints(const Monoids &monoids, const Values &a, const Values &b) {
        return [&]<std::size_t... I>(std::index_sequence<I...>) {
            return Values{std::get<I>(monoids).combine(std::get<I>(a), std::get<I>(b))...};
        }(std::make_index_sequence<std::tuple_size_v<Values>>{});
    }

    struct Interface {
        std::size_t count = 1;
        std::vector<Variable> variables;
        std::vector<Evaluation> owned;
        std::vector<Table> stages;
        Variable locate(NetworKit::index id) const {
            auto it = std::lower_bound(
                variables.begin(), variables.end(), id,
                [](const auto &var, NetworKit::index value) { return var.id < value; });
            return *it;
        }
        void append(NetworKit::index id, std::size_t radix) {
            variables.push_back({id, count, radix});
            count = checked_product(count, radix);
        }
    };

    // Run-local storage. Domain ordinals identify immutable labels throughout the bag tree.
    class Program {
     public:
        Program(
            Problem &p, const NetworKit::Graph &graph, const TreeDecomposition &td,
            const std::vector<TreeDecomposition::BagId> &owner)
            : problem(p), G(graph), td(td), owner(owner),
              monoids(
                  [&] {
                      if constexpr (requires { p.constraintMonoids(); }) {
                          return p.constraintMonoids();
                      } else {
                          return typename Problem::ConstraintMonoids{};
                      }
                  }()),
              objective(
                  [&] {
                      if constexpr (requires { p.objectiveMonoid(); }) {
                          return p.objectiveMonoid();
                      } else {
                          return typename Problem::ObjectiveMonoid{};
                      }
                  }()), vertex_domains(graph.upperNodeIdBound()), bags(td.numberOfBags()) {}

        Result run() {
            compute_interfaces();
            const auto& order = td.getTopDownOrder();
            for (auto it = order.rbegin(); it != order.rend(); ++it) calculate_table(*it);
            auto [a, k] = find_optimal_entry();
            return reconstruct_solution(a, k);
        }

     private:
        Problem& problem;
        const NetworKit::Graph& G;
        const TreeDecomposition& td;
        const std::vector<TreeDecomposition::BagId>& owner;
        typename Problem::ConstraintMonoids monoids;
        typename Problem::ObjectiveMonoid objective;
        std::vector<std::vector<typename Problem::VertexLabel>> vertex_domains;
        std::vector<std::vector<typename Problem::EdgeLabel>> edge_domains;
        std::vector<std::pair<NetworKit::node, NetworKit::node>> edges;
        std::vector<Interface> bags;

        void compute_interfaces() {
            const NetworKit::count U = vertex_domains.size();
            std::vector<std::vector<NetworKit::edgeid>> owned(bags.size());
            std::vector<NetworKit::node> seen(U, NetworKit::none);
            for (auto u : G.nodeRange()) {
                auto&& labels = problem.vertexLabels(u);
                vertex_domains[u].assign(labels.begin(), labels.end());
                if (vertex_domains[u].empty()) throw std::runtime_error("Empty ECC vertex domain");
                for (auto v : G.neighborRange(u)) {
                    if (u > v) continue;
                    if (seen[v] == u) throw std::invalid_argument("Parallel original ECC edge");
                    seen[v] = u;
                    NetworKit::edgeid e = edges.size();
                    if (e > std::numeric_limits<NetworKit::index>::max() - U)
                        throw std::length_error("ECC variable ID overflow");
                    edges.emplace_back(u, v);
                    auto&& domain = problem.edgeLabels(u, v);
                    edge_domains.emplace_back(domain.begin(), domain.end());
                    if (edge_domains.back().empty())
                        throw std::runtime_error("Empty ECC edge domain");
                    owned[td.edgeOwner(owner[u], owner[v])].push_back(e);
                }
            }
            std::vector<TreeDecomposition::BagId> member(U, bags.size());
            for (auto i : td.getTopDownOrder()) {
                auto& bag = bags[i];
                for (auto v : td.getBag(i)) {
                    member[v] = i;
                    bag.append(v, vertex_domains[v].size());
                }
                std::vector<NetworKit::edgeid> inherited, local;
                if (i != td.getRoot()) {
                    for (auto& var : bags[td.getParent(i)].variables) {
                        if (var.id < U) continue;
                        NetworKit::edgeid e = var.id - U;
                        auto [u, v] = edges[e];
                        if (member[u] == i && member[v] == i) inherited.push_back(e);
                    }
                }
                for (auto e : owned[i])
                    if (edge_domains[e].size() != 1) local.push_back(e);
                std::vector<NetworKit::edgeid> variables;
                std::merge(
                    inherited.begin(), inherited.end(), local.begin(), local.end(),
                    std::back_inserter(variables));
                for (auto e : variables) bag.append(U + e, edge_domains[e].size());
                for (auto e : owned[i]) {
                    auto [u, v] = edges[e];
                    Variable label = edge_domains[e].size() == 1 ? Variable{U + e, 1, 1}
                                                               : bag.locate(U + e);
                    bag.owned.push_back({e, bag.locate(u), bag.locate(v), label});
                }
            }
        }

        bool viable(const typename Problem::ConstraintValues &c) const {
            if constexpr (requires { problem.canExtend(c); }) {
                return problem.canExtend(c);
            }
            return true;
        }

        void calculate_table(TreeDecomposition::BagId i) {
            auto& stages = bags[i].stages;
            stages.push_back(initialize_temp(i));
            for (auto j_a : td.getChildren(i)) stages.push_back(calculate_temp(i, j_a));
        }

        Table initialize_temp(TreeDecomposition::BagId i) {
            auto& bag = bags[i];
            Table temp(bag.count);
            for (std::size_t a = 0; a < bag.count; ++a) {
                auto constraints = constraint_identities(monoids);
                auto cost = objective.identity();
                for (auto& ev : bag.owned) {
                    auto [v, w] = edges[ev.edge];
                    typename Problem::VertexLabel f_v = vertex_domains[v][ev.v.digit(a)];
                    typename Problem::VertexLabel f_w = vertex_domains[w][ev.w.digit(a)];
                    typename Problem::EdgeLabel g_e = edge_domains[ev.edge][ev.label.digit(a)];
                    constraints = compose_constraints(
                        monoids, constraints, problem.evaluateConstraints(v, w, f_v, f_w, g_e));
                    cost = objective.combine(cost, problem.evaluateObjective(v, w, f_v, f_w, g_e));
                }
                if (viable(constraints)) temp[a].push_back({constraints, cost});
            }
            return temp;
        }

        void update_entry(Bucket &bucket, Entry candidate) const {
            for (auto& old : bucket) {
                if (old.constraints != candidate.constraints) continue;
                if (objective.better(candidate.cost, old.cost)) old = std::move(candidate);
                return;
            }
            bucket.push_back(std::move(candidate));
        }

        // Matching mixed-radix codes express equality on all shared vertex and edge labels.
        static std::size_t projection(
            std::size_t assignment, const std::vector<Variable> &positions) {
            std::size_t result = 0;
            for (const auto& v : positions) result = result * v.radix + v.digit(assignment);
            return result;
        }

        Table project_table(
            const Table &child, const std::vector<Variable> &positions, std::size_t size) {
            Table projected(size);
            for (std::size_t a = 0; a < child.size(); ++a) {
                auto& bucket = projected[projection(a, positions)];
                for (std::size_t j = 0; j < child[a].size(); ++j) {
                    const auto& entry = child[a][j];
                    update_entry(bucket, {entry.constraints, entry.cost, 0, a, j});
                }
            }
            return projected;
        }

        Table calculate_temp(TreeDecomposition::BagId i, std::size_t j_a) {
            const auto& parent = bags[i];
            const auto& other = bags[j_a];
            Table temp(parent.count);
            std::vector<Variable> left, right;
            std::size_t j = 0, size = 1;
            for (auto& v : parent.variables) {
                while (j < other.variables.size() && other.variables[j].id < v.id) ++j;
                if (j == other.variables.size() || other.variables[j].id != v.id) continue;
                left.push_back(v);
                right.push_back(other.variables[j]);
                size = checked_product(size, v.radix);
            }
            auto projected = project_table(other.stages.back(), right, size);
            const auto& previous = parent.stages.back();
            for (std::size_t a = 0; a < parent.count; ++a) {
                const auto& matches = projected[projection(a, left)];
                for (std::size_t k = 0; k < previous[a].size(); ++k) {
                    const auto& p = previous[a][k];
                    for (const auto& c : matches) {
                        auto values = compose_constraints(monoids, p.constraints, c.constraints);
                        if (!viable(values)) continue;
                        update_entry(
                            temp[a], {values, objective.combine(p.cost, c.cost), k,
                                      c.child_assignment, c.child_entry});
                    }
                }
            }
            return temp;
        }

        std::pair<std::size_t, std::size_t> find_optimal_entry() const {
            const auto& root = bags[td.getRoot()].stages.back();
            std::optional<std::pair<std::size_t, std::size_t>> best;
            for (std::size_t a = 0; a < root.size(); ++a) {
                for (std::size_t k = 0; k < root[a].size(); ++k) {
                    const auto& e = root[a][k];
                    if (!problem.accepts(e.constraints)) continue;
                    if (!best || objective.better(e.cost, root[best->first][best->second].cost))
                        best = {a, k};
                }
            }
            if (!best) throw std::runtime_error("No feasible ECC labeling");
            return *best;
        }

        Result reconstruct_solution(std::size_t assignment, std::size_t index) const {
            const auto& opt = bags[td.getRoot()].stages.back()[assignment][index];
            Result result{{}, edges, {}, opt.constraints, opt.cost};
            result.vertexLabels.resize(vertex_domains.size());
            result.edgeLabels.resize(edges.size());
            struct Witness {
                TreeDecomposition::BagId bag;
                std::size_t assignment, entry;
            };
            std::vector<Witness> todo{{td.getRoot(), assignment, index}};
            while (!todo.empty()) {
                auto [i, a, k] = todo.back();
                todo.pop_back();
                const auto& bag = bags[i];
                for (auto v : td.getBag(i)) {
                    if (owner[v] != i) continue;
                    result.vertexLabels[v] = vertex_domains[v][bag.locate(v).digit(a)];
                }
                for (auto& ev : bag.owned)
                    result.edgeLabels[ev.edge] = edge_domains[ev.edge][ev.label.digit(a)];
                for (std::size_t j = td.getChildren(i).size(); j; --j) {
                    const auto& e = bag.stages[j][a][k];
                    todo.push_back({td.getChildren(i)[j - 1], e.child_assignment, e.child_entry});
                    k = e.predecessor;
                }
            }
            return result;
        }
    };

    /**
     * Optimize over feasible vertex and edge labelings.
     *
     * @param graph Undirected graph without parallel edges.
     * @param td Valid decomposition of graph.
     * @return The optimal labels, aggregate constraints, and objective.
     * @throws std::runtime_error If no feasible labeling exists.
     */
    Result solve_ecc(const NetworKit::Graph &graph, const TreeDecomposition &td) {
        hasRun = false;
        auto owner = td.vertexOwners(graph);
        problem.prepare(graph);
        Program program(problem, graph, td, owner);
        return program.run();
    }
    Result solve_ecc(const NetworKit::Graph&, const TreeDecomposition&&) = delete;

    typename Problem::Solution extract(const NetworKit::Graph &graph, const Result &result) {
        typename Problem::Solution solution;
        for (auto v : graph.nodeRange()) {
            if (problem.isSelected(v, *result.vertexLabels[v]))
                solution.insert(solution.end(), v);
        }
        return solution;
    }
};
}  // namespace Koala
