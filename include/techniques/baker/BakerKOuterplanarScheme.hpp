#pragma once

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

#include "graph/PlanarGraphTools.hpp"

namespace Koala {

/**
 * One side of a slice boundary as defined by Baker's B1 and B2.
 *
 * Occurrences run from the innermost level towards the exterior. Prepending an occurrence
 * shares the entire existing suffix, including at a cutpoint visited by multiple slices.
 */
class BakerBoundaryPath {
    static constexpr auto end_index = NetworKit::none;
    struct Link {
        NetworKit::node vertex;
        NetworKit::index next;
    };
    std::shared_ptr<std::vector<Link>> storage;
    NetworKit::index head = end_index;
    NetworKit::count length = 0;

 public:
    /** Create an empty suffix whose descendants share one append-only array of links. */
    static BakerBoundaryPath sharedRoot();

    /**
     * Prepend one occurrence in amortized constant time.
     *
     * @param vertex Vertex at the new innermost level.
     * @return A path with the new head and this path as its suffix.
     * @note Synchronize concurrent access to the shared links while prepending.
     */
    BakerBoundaryPath prepend(NetworKit::node vertex) const;

    /** Forward iterator over boundary occurrences from the innermost level outwards. */
    class Iterator {
        friend class BakerBoundaryPath;
        std::shared_ptr<const std::vector<Link>> storage;
        NetworKit::index index = end_index;
        Iterator(std::shared_ptr<const std::vector<Link>> storage, NetworKit::index index) noexcept
            : storage(std::move(storage)), index(index) {}

     public:
        using iterator_category = std::forward_iterator_tag;
        using value_type = NetworKit::node;
        using difference_type = std::ptrdiff_t;

        /** Construct a singular iterator. */
        Iterator() = default;

        /** Return the vertex at the current occurrence. */
        value_type operator*() const noexcept { return (*storage)[index].vertex; }

        /** Advance to the next occurrence and return this iterator. */
        Iterator& operator++() noexcept {
            index = (*storage)[index].next;
            return *this;
        }

        /** Advance to the next occurrence and return the previous iterator. */
        Iterator operator++(int) noexcept {
            auto previous = *this;
            ++*this;
            return previous;
        }

        /** Return whether both iterators denote the same position. */
        bool operator==(const Iterator&) const = default;
    };

    /** Return an iterator to the first occurrence. */
    Iterator begin() const noexcept { return {storage, head}; }

    /** Return the past-the-end iterator. */
    Iterator end() const noexcept { return {storage, end_index}; }

    /** Return the number of vertex occurrences on the path. */
    NetworKit::count size() const noexcept { return length; }

    /** Return whether the path contains no occurrences. */
    bool empty() const noexcept { return length == 0; }

    /** Return the innermost vertex. The path must be nonempty. */
    NetworKit::node front() const { return *begin(); }

    /**
     * Return occurrence i in linear time. Requires i < size().
     */
    NetworKit::node operator[](NetworKit::index i) const { return *std::next(begin(), i); }

    /** Return whether the paths contain the same ordered vertex occurrences. */
    bool operator==(const BakerBoundaryPath &other) const {
        return size() == other.size() && std::equal(begin(), end(), other.begin());
    }

    /** Return whether removing the first occurrence leaves the given shared suffix. */
    bool hasTail(const BakerBoundaryPath &tail) const {
        return length == tail.length + 1
            && (tail.empty() || (storage == tail.storage && (*storage)[head].next == tail.head));
    }

    /** Materialize the path in traversal order. */
    std::vector<NetworKit::node> nodes() const { return {begin(), end()}; }
};

/** One occurrence per layer on either side, innermost first (B1–B2). */
struct BakerSliceBoundary {
    std::vector<NetworKit::node> left, right;

    /** Return the number of vertex occurrences on both boundary sides. */
    NetworKit::count size() const { return left.size() + right.size(); }

    /** Return occurrence i, indexing the left side first. Requires i < size(). */
    NetworKit::node operator[](NetworKit::index i) const {
        return i < left.size() ? left[i] : right[i - left.size()];
    }
};

/** Reason an auxiliary edge was introduced into the embedding. */
enum class BakerFakeEdgeType { BRIDGE_COPY, CONNECTIVITY, TRIANGULATION };

/** Endpoints and construction role of an auxiliary edge. */
struct BakerFakeEdge {
    NetworKit::node u, v;
    BakerFakeEdgeType type;
};

/** Distinguishes a face, an exterior edge occurrence, and an isolated component vertex. */
enum class BakerFaceTreeVertexType { FACE, EXTERIOR_EDGE, SINGLETON };

/** Persistent left and right boundary paths of a face-tree vertex. */
struct BakerFaceBoundary {
    BakerBoundaryPath left, right;

    /** Return the number of vertex occurrences on both boundary sides. */
    NetworKit::count size() const { return left.size() + right.size(); }

    /** Return occurrence i, indexing the left side first. Requires i < size(). */
    NetworKit::node operator[](NetworKit::index i) const {
        return i < left.size() ? left[i] : right[i - left.size()];
    }

    /** Materialize both sides in innermost-first order. */
    BakerSliceBoundary nodes() const { return {left.nodes(), right.nodes()}; }
};

/** Ordered face-tree vertex. LB and RB index cuts between the enclosing face's children. */
struct BakerFaceTreeVertex {
    BakerFaceTreeVertexType type = BakerFaceTreeVertexType::FACE;
    NetworKit::node labelLeft = NetworKit::none, labelRight = NetworKit::none;
    std::optional<NetworKit::index> parent;
    std::vector<NetworKit::index> children;
    std::optional<NetworKit::index> enclosedTree;
    NetworKit::index leftBoundaryIndex = 0, rightBoundaryIndex = 0, middleBoundaryIndex = 0;
    BakerFaceBoundary boundary;
    bool originalLabelEdge = false;
};

/** Ordered face tree for one component at a single outerplanar level. */
struct BakerFaceTree {
    NetworKit::count level = 0;
    std::vector<NetworKit::node> component;
    std::vector<BakerFaceTreeVertex> vertices;
    std::vector<NetworKit::index> leaves;
    NetworKit::index root = 0;
    std::optional<NetworKit::index> enclosingTree, enclosingVertex;

    /**
     * Locate a B2 cut in the ordered children of an enclosing face.
     *
     * @param face Face-tree vertex with at least one child.
     * @param index Child position, or the child count for the final right boundary.
     * @return The left boundary of that child, or the right boundary of the last child.
     */
    const BakerBoundaryPath& cut(NetworKit::index face, NetworKit::index index) const {
        const auto& children = vertices[face].children;
        return index == children.size() ? vertices[children.back()].boundary.right
                                        : vertices[children[index]].boundary.left;
    }
};

/** Ordered component trees, peeling levels, and auxiliary edges of the Baker embedding. */
struct BakerForest {

    /** Construct an empty forest. */
    BakerForest() = default;

    /** Initialize the forest depth from the supplied vertex levels. */
    explicit BakerForest(std::vector<NetworKit::count> layer_numbers)
        : levels(std::move(layer_numbers)),
          depth(levels.empty() ? 0 : *std::max_element(levels.begin(), levels.end())) {}

    std::vector<BakerFaceTree> trees;
    std::vector<NetworKit::index> roots;
    std::vector<NetworKit::count> levels;
    PlanarGraphTools::PlaneEmbedding embedding;
    std::vector<BakerFakeEdge> fakeEdges;

    /** Return the number of peeling levels. */
    NetworKit::count outerplanarity() const { return depth; }

    /** Return the maximum number of boundary occurrences over all slices. */
    NetworKit::count width() const;

    /** Check that each side has one occurrence per level and shares its prescribed lower cut. */
    bool hasTwoKBoundaryBound() const;

 private:
    NetworKit::count depth = 0;
};

/**
 * Peel the graph from its computed exterior faces.
 *
 * @param graph Undirected planar graph without parallel edges.
 * @return The embedding and peeling levels, with no face trees.
 */
BakerForest buildBakerLayers(const NetworKit::Graph &graph);

/**
 * Construct the Baker forest from a computed embedding.
 *
 * @param graph Undirected planar graph without parallel edges.
 * @return The ordered face trees, auxiliary edges, and slice boundaries.
 */
BakerForest buildBakerForest(const NetworKit::Graph &graph);

/**
 * Construct the ordered face trees and their slice boundaries.
 *
 * @param graph Undirected planar graph without parallel edges.
 * @param outer_face_vertices Vertices of the exterior face in each component.
 * @return The Baker forest for the chosen exterior faces.
 */
BakerForest buildBakerForest(
    const NetworKit::Graph &graph,
    const std::vector<NetworKit::node> &outer_face_vertices);

/**
 * Construct the ordered face trees and their slice boundaries.
 *
 * @param graph Undirected planar graph without parallel edges.
 * @param embedding Rotation system and exterior incidences for graph.
 * @return The Baker forest for the chosen exterior faces.
 */
BakerForest buildBakerForest(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding);

/**
 * Construct the ordered face trees and their slice boundaries.
 *
 * @param graph Undirected planar graph without parallel edges.
 * @param embedding Rotation system and exterior incidences for graph.
 * @param outer_face_vertices Vertices of the exterior face in each component.
 * @return The Baker forest for the chosen exterior faces.
 */
BakerForest buildBakerForest(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding,
    const std::vector<NetworKit::node> &outer_face_vertices);

/** Square dynamic programming table indexed by the left and right boundary assignments. */
template <class Value>
struct BakerSliceTable {

    /** Objective value and child entry indices used for reconstruction. */
    struct Entry {
        Value value;
        std::size_t first = 0, second = 0;
    };

    BakerSliceBoundary boundary;
    std::size_t side;  // Number of assignments to one side. Address (L,R) as L * side + R.
    Value infeasible;
    std::size_t first, second;
    std::vector<Entry> entries;

    /**
     * Allocate an infeasible entry for each pair of side assignments and record the child tables.
     */
    BakerSliceTable(
        BakerSliceBoundary b, std::size_t side_count, Value undefined,
        std::size_t first_child, std::size_t second_child)
        : boundary(std::move(b)), side(side_count), infeasible(undefined),
          first(first_child), second(second_child) {
        if (side == 0 || side > std::numeric_limits<std::size_t>::max() / side)
            throw std::length_error("Baker state index overflow");
        entries.assign(side * side, Entry{infeasible});
    }
};

/**
 * Figure 13 create uses one copy of the lower cut. Its vertices have distinct levels. Only
 * consecutive levels, the two top vertices, and loops can be adjacent.
 */
struct BakerSharedCut {
    std::vector<NetworKit::node> vertices;
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    bool separate_tops;

    /** Collect the shared lower cut, its distinct heads, and the original edges between them. */
    BakerSharedCut(
        const PlanarGraphTools::PlanarEdgeIndex &original_edges, const BakerSliceBoundary &b);

    /**
     * Return the square table address for an assignment on the shared cut. Digits in key are x,
     * optionally y, then the common lower suffix.
     */
    std::size_t entry(std::size_t key, std::size_t side, std::size_t tails) const {
        auto left = separate_tops ? (key / side) * tails + key % tails : key;
        return left * side + key % side;
    }
};

/** Decode a table index into the specified number of most-significant-first radix digits. */
std::vector<std::size_t> decodeBakerStates(
    std::size_t key, std::size_t radix, std::size_t length);

/** Full-boundary operations for user-defined problem adapters. */
template <class Problem>
class BakerSliceOperations {
    const Problem& problem;
    const std::size_t radix;

    std::size_t encode(const std::vector<std::size_t> &states) const {
        std::size_t key = 0;
        for (auto s : states) key = radix * key + s;
        return key;
    }

 public:
    /** Bind the adapter and use its state count as the table radix. */
    explicit BakerSliceOperations(const Problem &p) : problem(p), radix(p.stateCount()) {}
    explicit BakerSliceOperations(const Problem&&) = delete;

    /** Populate the leaf table from assignments on the cut and its original edges. */
    void create(
        const PlanarGraphTools::PlanarEdgeIndex &original_edges,
        BakerSliceTable<typename Problem::Value> &out) const {
        for (std::size_t i = 0; i < out.entries.size(); ++i) {
            auto states = decodeBakerStates(i, radix, out.boundary.size());
            auto value = problem.directValue(original_edges, out.boundary, states);
            if (value) out.entries[i].value = *value;
        }
    }

    /** Update the table for coincident boundary heads or an original edge between them. */
    void adjust(
        const PlanarGraphTools::PlanarEdgeIndex &original_edges,
        const BakerSliceTable<typename Problem::Value> &in,
        BakerSliceTable<typename Problem::Value> &out) const {
        auto x = out.boundary.left.front(), y = out.boundary.right.front();
        for (std::size_t i = 0; i < out.entries.size(); ++i) {
            auto states = decodeBakerStates(i, radix, out.boundary.size());
            std::vector<std::size_t> source;
            for (std::size_t t = 0; t < problem.adjustmentCount(); ++t) {
                if (!problem.adjustInputStates(
                        original_edges, in.boundary, x, y, states, t, source))
                    continue;
                auto key = encode(source);
                auto value = in.entries[key].value;
                if (problem.isInfeasible(value)) continue;
                value = problem.adjustValue(value, x, y, states);
                if (problem.isInfeasible(value)) continue;
                auto& entry = out.entries[i];
                if (problem.isInfeasible(entry.value) || problem.better(value, entry.value))
                    entry = {value, key};
            }
        }
    }

    /** Introduce the new vertex at both boundary heads and record feasible child entries. */
    void extend(
        const PlanarGraphTools::PlanarEdgeIndex &original_edges,
        const BakerSliceTable<typename Problem::Value> &in,
        BakerSliceTable<typename Problem::Value> &out) const {
        auto z = out.boundary.left.front();
        for (std::size_t i = 0; i < out.entries.size(); ++i) {
            auto states = decodeBakerStates(i, radix, out.boundary.size());
            std::vector<std::size_t> source;
            if (!problem.extendInputStates(original_edges, z, in.boundary, states, source))
                continue;
            auto key = encode(source);
            auto value = in.entries[key].value;
            if (problem.isInfeasible(value)) continue;
            value = problem.extendValue(value, z, states.front());
            if (problem.isInfeasible(value)) continue;
            auto& entry = out.entries[i];
            if (problem.isInfeasible(entry.value) || problem.better(value, entry.value))
                entry = {value, key};
        }
    }
};

/**
 * Evaluate the ordered face trees with the objective and solution types supplied by Problem.
 */
template <class Problem>
class BakerSliceProgram {
 public:
    /** Bind the graph, problem, and forest for the duration of table evaluation. */
    BakerSliceProgram(const NetworKit::Graph &graph, const Problem &p, const BakerForest &f)
        : G(graph), original_edges(graph), problem(p), operations(p), forest(f),
          radix(p.stateCount()) {}
    BakerSliceProgram(const NetworKit::Graph&&, const Problem&, const BakerForest&) = delete;
    BakerSliceProgram(const NetworKit::Graph&, const Problem&&, const BakerForest&) = delete;
    BakerSliceProgram(const NetworKit::Graph&, const Problem&, const BakerForest&&) = delete;

    /** Evaluate each component root and return the combined solution. */
    typename Problem::Solution run() {
        std::vector<bool> selected(G.upperNodeIdBound());
        for (auto root : forest.roots) {
            auto a = table(root);
            reconstruct_solution(a, find_optimal_entry(tables[a]), selected);
            tables.clear();
        }
        typename Problem::Solution solution;
        for (auto u : G.nodeRange())
            if (selected[u]) solution.insert(solution.end(), u);
        return solution;
    }

 private:
    static constexpr auto none = std::numeric_limits<std::size_t>::max();

    const NetworKit::Graph& G;
    PlanarGraphTools::PlanarEdgeIndex original_edges;
    const Problem& problem;
    // Use the adapter's table operations when supplied as a set.
    std::conditional_t<
        requires(
            const Problem &p, const PlanarGraphTools::PlanarEdgeIndex &edges,
            const BakerSliceTable<typename Problem::Value> &in,
            BakerSliceTable<typename Problem::Value> &out) {
            p.create(edges, out);
            p.adjust(edges, in, out);
            p.extend(edges, in, out);
        }, const Problem&, BakerSliceOperations<Problem>> operations;
    const BakerForest& forest;
    std::vector<BakerSliceTable<typename Problem::Value>> tables;
    const std::size_t radix;

    enum class Op { visit, create, merge, prepend, adjust, extend, contract };
    struct Task {
        Op op;
        NetworKit::index tree = 0, vertex = 0;
        NetworKit::node introduced = NetworKit::none;
    };

    // Figure 13 as a postfix evaluation. Both stacks live on the heap because
    // even a level-one path can have a face tree of linear height.
    std::size_t table(NetworKit::index root) {
        std::vector<Task> tasks{{Op::visit, root, forest.trees[root].root}};
        std::vector<std::size_t> values;
        while (!tasks.empty()) {
            auto [op, tree, vertex, introduced] = tasks.back();
            tasks.pop_back();
            const auto& t = forest.trees[tree];
            const auto& v = t.vertices[vertex];
            switch (op) {
                case Op::merge:
                case Op::prepend: {
                    auto b = values.back();
                    values.pop_back();
                    auto a = values.back();
                    values.back() = op == Op::merge ? merge(a, b) : merge(b, a);
                    break;
                }
                case Op::adjust: values.back() = adjust(values.back()); break;
                case Op::extend: values.back() = extend(introduced, values.back()); break;
                case Op::contract:
                    values.back() = contract(values.back(), v.boundary.nodes());
                    break;
                case Op::create: {
                    std::vector<NetworKit::node> cut;
                    if (t.enclosingTree) {
                        const auto& parent = forest.trees[*t.enclosingTree];
                        cut = parent.cut(*t.enclosingVertex, v.middleBoundaryIndex).nodes();
                    }
                    values.push_back(create(v.labelLeft, v.labelRight, cut));
                    break;
                }
                case Op::visit: {
                    if (v.enclosedTree || !v.children.empty()) {
                        table_face(tree, vertex, tasks);
                    } else {
                        table_leaf(tree, vertex, tasks);
                    }
                    break;
                }
                default: throw std::logic_error("Unknown Baker table operation");
            }
        }
        return values.back();
    }

    // Figure 13, S1 and S2. Schedule in reverse order for the evaluation stack.
    void table_face(
        NetworKit::index tree, NetworKit::index vertex, std::vector<Task> &tasks) const {
        const auto& v = forest.trees[tree].vertices[vertex];
        if (v.enclosedTree) {
            auto child = *v.enclosedTree;
            tasks.push_back({Op::adjust});
            tasks.push_back({Op::contract, tree, vertex});
            tasks.push_back({Op::visit, child, forest.trees[child].root});
        } else {
            tasks.push_back({Op::adjust});
            for (auto i = v.children.size(); i-- > 0;) {
                if (i) tasks.push_back({Op::merge});
                tasks.push_back({Op::visit, tree, v.children[i]});
            }
        }
    }

    // S3 and S4, including the (z,z) singleton. The triangulation supplies
    // middleBoundaryIndex, so the pivot already names its exact cut occurrence.
    void table_leaf(
        NetworKit::index tree, NetworKit::index vertex, std::vector<Task> &tasks) const {
        const auto& t = forest.trees[tree];
        const auto& v = t.vertices[vertex];
        if (t.enclosingTree) {
            auto parent = *t.enclosingTree;
            const auto& children =
                forest.trees[parent].vertices[*t.enclosingVertex].children;
            for (auto j = v.rightBoundaryIndex; j > v.middleBoundaryIndex; --j) {
                tasks.push_back({Op::merge});
                tasks.push_back({Op::extend, tree, vertex, v.labelRight});
                tasks.push_back({Op::visit, parent, children[j - 1]});
            }
            for (auto j = v.leftBoundaryIndex; j < v.middleBoundaryIndex; ++j) {
                tasks.push_back({Op::prepend});
                tasks.push_back({Op::extend, tree, vertex, v.labelLeft});
                tasks.push_back({Op::visit, parent, children[j]});
            }
        }
        tasks.push_back({Op::create, tree, vertex});
    }

    std::size_t power(std::size_t exponent) const {
        std::size_t result = 1;
        while (exponent--) {
            if (radix == 0 || result > none / radix)
                throw std::length_error("Baker state index overflow");
            result *= radix;
        }
        return result;
    }

    std::size_t allocate_table(
        BakerSliceBoundary boundary, std::size_t a = none, std::size_t b = none) {
        auto side = power(boundary.left.size());
        tables.emplace_back(std::move(boundary), side, problem.infeasibleValue(), a, b);
        return tables.size() - 1;
    }

    std::size_t create(
        NetworKit::node x, NetworKit::node y, const std::vector<NetworKit::node> &cut) {
        BakerSliceBoundary boundary{{x}, {y}};
        boundary.left.insert(boundary.left.end(), cut.begin(), cut.end());
        boundary.right.insert(boundary.right.end(), cut.begin(), cut.end());
        auto id = allocate_table(std::move(boundary));
        operations.create(original_edges, tables[id]);
        return id;
    }

    std::size_t adjust(std::size_t t_id) {
        auto id = allocate_table(tables[t_id].boundary, t_id);
        operations.adjust(original_edges, tables[t_id], tables[id]);
        return id;
    }

    std::size_t extend(NetworKit::node z, std::size_t t_id) {
        auto boundary = tables[t_id].boundary;
        boundary.left.insert(boundary.left.begin(), z);
        boundary.right.insert(boundary.right.begin(), z);
        auto id = allocate_table(std::move(boundary), t_id);
        operations.extend(original_edges, tables[t_id], tables[id]);
        return id;
    }

    std::size_t contract(std::size_t t_id, BakerSliceBoundary b) {
        const auto tails = power(b.left.size()), side = radix * tails;
        auto id = allocate_table(std::move(b), t_id);
        const auto& in = tables[t_id];
        for (std::size_t i = 0; i < in.entries.size(); ++i) {
            const auto& value = in.entries[i].value;
            if (problem.isInfeasible(value)) continue;
            auto left = i / side, right = i % side;
            auto state = left / tails;
            if (state != right / tails || !problem.canContract(in.boundary.left.front(), state))
                continue;
            auto& entry = tables[id].entries[(left % tails) * tails + right % tails];
            if (problem.isInfeasible(entry.value) || problem.better(value, entry.value))
                entry = {value, i};
        }
        return id;
    }

    // Figure 13: enumerate one routing state per shared occurrence. The adapter
    // maps each routing state to the two child states.
    std::size_t merge(std::size_t t1_id, std::size_t t2_id) {
        auto id = allocate_table(
            {tables[t1_id].boundary.left, tables[t2_id].boundary.right}, t1_id, t2_id);
        auto& out = tables[id];
        const auto& middle = tables[t1_id].boundary.right;
        auto h = middle.size();
        const auto limit = power(3 * h);
        std::size_t examined = 0;
        const auto side = power(h);
        std::vector<std::size_t> shared(h);
        std::vector<typename Problem::Value> corrections;
        if constexpr (
            requires(typename Problem::Value v) {
            problem.mergeCorrectedValues(v, v, v);
        }) {
            corrections.reserve(side);
            for (std::size_t key = 0; key < side; ++key)
                corrections.push_back(
                    problem.mergeValue(
                        problem.identityValue(), problem.identityValue(), middle,
                        decodeBakerStates(key, radix, h)));
        }
        // Build all three table addresses incrementally. Prefix enumeration
        // visits a geometric series of nodes, O(r^(3h)) even for variable h.
        auto enumerate = [&](
            auto &recurse, std::size_t j, std::size_t i1, std::size_t i2,
            std::size_t dst, std::size_t mid) -> void {
            if (j == h) {
                auto l = tables[t1_id].entries[i1].value, r = tables[t2_id].entries[i2].value;
                if (problem.isInfeasible(l) || problem.isInfeasible(r)) return;
                typename Problem::Value value;
                if constexpr (requires { problem.mergeCorrectedValues(l, r, l); })
                    value = problem.mergeCorrectedValues(l, r, corrections[mid]);
                else
                    value = problem.mergeValue(l, r, middle, shared);
                if (problem.isInfeasible(value)) return;
                auto& entry = out.entries[dst];
                if (problem.isInfeasible(entry.value) || problem.better(value, entry.value))
                    entry = {value, i1, i2};
                return;
            }
            auto x = out.boundary.left[j], y = out.boundary.right[j];
            for (std::size_t l = 0; l < radix; ++l) {
                for (std::size_t m = 0; m < radix; ++m) {
                    for (std::size_t r = 0; r < radix; ++r) {
                        if (j + 1 == h) ++examined;
                        std::size_t ll, lm, rm, rr, ol, oright;
                        if (!problem.mergeInputStates(x, middle[j], y, l, m, r, ll, lm, rm, rr)
                            || !problem.canonicalMergeOutputStates(x, y, l, r, ol, oright))
                            continue;
                        // The overlap correction uses the first child's shared state.
                        shared[j] = lm;
                        recurse(
                            recurse, j + 1, radix * i1 + side * ll + lm,
                            radix * i2 + side * rm + rr, radix * dst + side * ol + oright,
                            radix * mid + lm);
                    }
                }
            }
        };
        enumerate(enumerate, 0, 0, 0, 0, 0);
        if (examined > limit) throw std::logic_error("Baker merge exceeded its state bound");
        return id;
    }

    std::size_t find_optimal_entry(const BakerSliceTable<typename Problem::Value> &t) const {
        auto best = none;
        for (std::size_t i = 0; i < t.entries.size(); ++i) {
            if (!problem.isInfeasible(t.entries[i].value)
                && problem.isFinalAssignment(
                    t.boundary, decodeBakerStates(i, radix, t.boundary.size()))
                && (best == none || problem.better(t.entries[i].value, t.entries[best].value)))
                best = i;
        }
        if (best == none) throw std::logic_error("No feasible Baker root assignment");
        return best;
    }

    void reconstruct_solution(
        std::size_t root, std::size_t best, std::vector<bool> &selected) const {
        std::vector<std::pair<std::size_t, std::size_t>> work{{root, best}};
        while (!work.empty()) {
            auto [id, key] = work.back();
            work.pop_back();
            const auto& current = tables[id];
            auto s = decodeBakerStates(key, radix, current.boundary.size());
            const auto side = current.boundary.left.size();
            for (std::size_t i = 0; i < side; ++i) {
                if (problem.isSelectedState(s[i])) selected[current.boundary.left[i]] = true;
                if (problem.isSelectedState(s[side + i]))
                    selected[current.boundary.right[i]] = true;
            }
            const auto& decision = current.entries[key];
            if (current.first != none) work.emplace_back(current.first, decision.first);
            if (current.second != none) work.emplace_back(current.second, decision.second);
        }
    }
};

/**
 * Exact finite-state optimization on Baker's ordered slices (Sections 3 and 4).
 *
 * The solver accepts undirected planar graphs without parallel edges. Loops constrain the
 * optimization but do not enter the rotation. Peeling starts at one prescribed face per
 * component, or a longest face by default. A constructor-bound graph must outlive the solver.
 *
 * For the built-in adapters with \f$r\f$ states, create at level \f$h\f$ takes
 * \f$O(r^{2h}+h r^{h+1})\f$ time. Adjust, extend, and contract take \f$O(r^{2h})\f$ each.
 * On an \f$n\f$-vertex component of depth \f$k\f$, the total is \f$O(n r^{3k})\f$ time and
 * \f$O(n r^{2k})\f$ space. Boundary paths share \f$O(n)\f$ links. ID-indexed arrays also
 * require space proportional to upperNodeIdBound().
 *
 * @note Figure 13 can pick the wrong dividing point on a closed face walk. The incident
 * triangle corner identifies the correct occurrence.
 *
 * @tparam Problem Supplies the objective, boundary transitions, and isSelectedState().
 *         Reconstruction inserts each selected vertex once into Problem::Solution in graph
 *         node order. Adapters may implement create, adjust, and extend directly or supply
 *         the full-boundary transitions used by BakerSliceOperations.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
template <class Problem>
class BakerKOuterplanarScheme {
 public:
    /** Construct an unbound exact solver. */
    BakerKOuterplanarScheme() = default;

    /**
     * Bind the graph for solve().
     *
     * @param graph Undirected planar graph without parallel edges. It must outlive the solver.
     */
    explicit BakerKOuterplanarScheme(const NetworKit::Graph &graph)
        : input(&graph) {}
    explicit BakerKOuterplanarScheme(const NetworKit::Graph&&) = delete;

    /**
     * Construct an unbound solver.
     *
     * @param p Problem adapter to store.
     */
    explicit BakerKOuterplanarScheme(Problem p) : problem(std::move(p)) {}

    /**
     * Bind the graph and store its problem adapter.
     *
     * @param graph Undirected planar graph without parallel edges. It must outlive the solver.
     * @param p Problem adapter to store.
     */
    BakerKOuterplanarScheme(const NetworKit::Graph &graph, Problem p)
        : input(&graph), problem(std::move(p)) {}
    BakerKOuterplanarScheme(const NetworKit::Graph&&, Problem) = delete;

    /**
     * Solve the constructor-bound graph.
     *
     * @return An optimal solution in original vertex IDs.
     * @throws std::logic_error If the solver was constructed without a graph.
     */
    typename Problem::Solution solve() {
        if (!input) throw std::logic_error("Baker solve requires a graph");
        return solve(*input);
    }

    /**
     * Compute a planar embedding and solve on its ordered slices.
     *
     * @param graph Undirected planar graph without parallel edges.
     * @return An optimal solution in original vertex IDs.
     */
    typename Problem::Solution solve(const NetworKit::Graph &graph) {
        return evaluate(graph, buildBakerForest(graph));
    }

    /**
     * Solve using the given exterior vertices.
     *
     * @param graph Undirected planar graph without parallel edges.
     * @param outer Vertices of the chosen exterior face in each component.
     * @return An optimal solution in original vertex IDs.
     */
    typename Problem::Solution solve(
        const NetworKit::Graph &graph, const std::vector<NetworKit::node> &outer) {
        return evaluate(graph, buildBakerForest(graph, outer));
    }

    /**
     * Solve using the given rotation and exterior vertices.
     *
     * @param graph Undirected planar graph without parallel edges.
     * @param embedding Rotation system and exterior incidences for graph.
     * @param outer Vertices of the chosen exterior face in each component.
     * @return An optimal solution in original vertex IDs.
     */
    typename Problem::Solution solve(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding,
        const std::vector<NetworKit::node> &outer) {
        return evaluate(graph, buildBakerForest(graph, embedding, outer));
    }

    /**
     * Solve using the given embedding.
     *
     * @param graph Undirected planar graph without parallel edges.
     * @param embedding Rotation system and exterior incidences for graph.
     * @return An optimal solution in original vertex IDs.
     */
    typename Problem::Solution solve(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding) {
        return evaluate(graph, buildBakerForest(graph, embedding));
    }

    /**
     * @return The number of peeling levels in the stored forest.
     */
    NetworKit::count getOuterplanarity() const { return forest.outerplanarity(); }

    /**
     * @return The stored face trees and slice boundaries, replaced by the next evaluation.
     */
    const BakerForest& getBakerForest() const { return forest; }

 private:
    BakerKOuterplanarScheme(const BakerKOuterplanarScheme&) = delete;
    BakerKOuterplanarScheme(BakerKOuterplanarScheme&&) = delete;
    BakerKOuterplanarScheme& operator=(const BakerKOuterplanarScheme&) = delete;
    BakerKOuterplanarScheme& operator=(BakerKOuterplanarScheme&&) = delete;

    const NetworKit::Graph* input = nullptr;
    Problem problem;
    BakerForest forest;

    typename Problem::Solution evaluate(const NetworKit::Graph &graph, BakerForest f) {
        forest = std::move(f);
        return BakerSliceProgram<Problem>(graph, problem, forest).run();
    }
};

}  // namespace Koala
