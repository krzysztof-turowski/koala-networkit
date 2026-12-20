#pragma once

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <list>
#include <memory>
#include <utility>
#include <vector>

#include "./MstGraph.hpp"

namespace Koala {

// Stable handle for one G0 edge during a single execution of step 3.
struct MstBorder {
    const MstEdge* edge = nullptr;
    NetworKit::node inside = NetworKit::none, outside = NetworKit::none;
    bool removed = false;
    bool bad = false;
};

struct MstExtension {
    MstBorder* item = nullptr;
    const MstEdge* current = nullptr;
};

// Soft heap for Chazelle §1.3, fixed error rate 1/16. Equal-rank links form
// binary trees. A node stores a batch with one common raised key. Only the
// original owner of that key can still be clean, so a splice needs at most
// one corruption notification. Deletion by handle sets removed and is lazy.
class MstBorderHeap {
    struct Node {
        unsigned rank = 0;
        MstBorder* key = nullptr;
        std::list<MstBorder*> batch;
        std::unique_ptr<Node> left, right;
    };

    struct Root {
        std::unique_ptr<Node> tree;
        std::list<Root>::iterator best;
    };

    std::list<Root> roots;
    std::list<MstBorder*> members, changed;

    // At rank k there are at most I/2^k nodes for I insertions. Below
    // rank 8 all batches are singletons. At higher ranks the last splice
    // overshoots by at most the child capacity minus one. Hence at most
    // sum_{j=8..k} (s(j)-1) items are corrupt per node. Summing over k
    // gives <= 2I sum_{j>=8} s(j)/2^j = 3I/64, for s(j)=2^floor((j-6)/2).
    void fill(Node &x) {
        auto target = std::size_t{1} << ((std::max(6u, x.rank) - 6) / 2);
        while (x.batch.size() < target && (x.left || x.right)) {
            if (!x.left || (x.right && *x.right->key->edge < *x.left->key->edge)) {
                std::swap(x.left, x.right);
            }
            if (!x.batch.empty() && !x.key->removed) changed.push_back(x.key);
            x.key = x.left->key;
            x.batch.splice(x.batch.end(), x.left->batch);
            fill(*x.left);
            if (x.left->batch.empty()) x.left.reset();
        }
    }

    // Only the prefix preceding 'end' changed. A rank-k root is refilled
    // after consuming >= s(k) items or is exhausted. The total prefix work
    // is O(I) since sum (k+1)/s(k) converges for this fixed rate.
    void repair(std::list<Root>::iterator end) {
        while (end != roots.begin()) {
            auto here = std::prev(end);
            here->best = here;
            if (end != roots.end() && *end->best->tree->key->edge < *here->tree->key->edge) {
                here->best = end->best;
            }
            end = here;
        }
    }

 public:
    MstBorderHeap() = default;
    MstBorderHeap(MstBorderHeap&&) noexcept = default;
    MstBorderHeap& operator=(MstBorderHeap&&) noexcept = default;

    void insert(MstBorder *item) {
        MstBorderHeap singleton;
        singleton.members.push_back(item);
        auto node = std::make_unique<Node>();
        node->key = item;
        node->batch.push_back(item);
        singleton.roots.push_back({std::move(node), {}});
        singleton.repair(singleton.roots.end());
        meld(singleton);
    }

    void meld(MstBorderHeap &source) {
        members.splice(members.end(), source.members);
        changed.splice(changed.end(), source.changed);
        // Binary addition. Stop at the untouched suffix of the larger heap.
        // Each carry consumes a root, and the shorter rank range disappears.
        std::list<Root> prefix;
        std::unique_ptr<Node> carry;
        while (carry || (!roots.empty() && !source.roots.empty())) {
            if (roots.empty() || (!source.roots.empty() &&
                    roots.front().tree->rank > source.roots.front().tree->rank)) {
                roots.swap(source.roots);
            }
            if (carry && (roots.empty() || carry->rank < roots.front().tree->rank)) {
                prefix.push_back({std::move(carry), {}});
            } else if (carry && roots.front().tree->rank < carry->rank) {
                // Three addends at the preceding rank left one output bit.
                prefix.splice(prefix.end(), roots, roots.begin());
            } else if (carry) {
                auto parent = std::make_unique<Node>();
                parent->rank = carry->rank + 1;
                parent->left = std::move(carry);
                parent->right = std::move(roots.front().tree);
                roots.pop_front();
                fill(*parent);
                carry = std::move(parent);
            } else if (roots.front().tree->rank == source.roots.front().tree->rank) {
                carry = std::move(roots.front().tree);
                roots.pop_front();
            } else {
                prefix.splice(prefix.end(), roots, roots.begin());
            }
        }
        roots.splice(roots.end(), source.roots);
        auto suffix = roots.begin();
        roots.splice(suffix, prefix);
        repair(suffix);
    }

    MstExtension minimum() {
        while (!roots.empty()) {
            auto best = roots.front().best;
            auto& x = *best->tree;
            auto item = x.batch.front();
            if (!item->removed) return {item, x.key->edge};
            x.batch.pop_front();
            if (!x.batch.empty()) continue;
            fill(x);
            repair(x.batch.empty() ? roots.erase(best) : std::next(best));
        }
        return {};
    }

    void mark_bad(std::vector<NetworKit::edgeid> &bad) {
        for (auto item : changed) {
            if (item->removed) continue;
            item->bad = true;
            bad.push_back(item->edge->id);
        }
        changed.clear();
    }

    std::list<MstBorder*> drain() {
        roots.clear();
        return std::move(members);
    }
};

}  // namespace Koala
