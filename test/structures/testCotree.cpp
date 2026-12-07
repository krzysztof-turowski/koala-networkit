#include <gtest/gtest.h>

#include <ranges>
#include <utility>
#include <vector>

#include "structures/Cotree.hpp"

TEST(ConodeTest, initializes_defaults) {
    Koala::Conode node(1, 2, 3);

    EXPECT_EQ(node.first_child, 1);
    EXPECT_EQ(node.next_sibling, 2);
    EXPECT_EQ(node.previous_sibling, NetworKit::none);
    EXPECT_EQ(node.parent, 3);
    EXPECT_EQ(node.type, Koala::NodeType::UNKNOWN);
    EXPECT_EQ(node.size, 0);
}

TEST(CotreeTest, adds_nodes_and_maintains_child_sibling_links) {
    Koala::Cotree tree;
    auto root = tree.add(Koala::NodeType::UNION_NODE);
    auto first = tree.add(Koala::NodeType::LEAF, 1);
    auto second = tree.add(Koala::NodeType::LEAF, 2);
    tree.setRoot(root);

    tree.addChild(root, first);
    tree.addChild(root, second);

    EXPECT_EQ(tree.getRoot(), root);
    EXPECT_EQ(tree.getNode(root).first_child, second);
    EXPECT_EQ(tree.getNode(root).size, 2);
    EXPECT_EQ(tree.getNode(second).parent, root);
    EXPECT_EQ(tree.getNode(second).previous_sibling, NetworKit::none);
    EXPECT_EQ(tree.getNode(second).next_sibling, first);
    EXPECT_EQ(tree.getNode(first).parent, root);
    EXPECT_EQ(tree.getNode(first).previous_sibling, second);
    EXPECT_EQ(tree.getNode(first).next_sibling, NetworKit::none);
}

TEST(CotreeTest, removes_and_replaces_children_in_constant_time_shape) {
    Koala::Cotree tree;
    auto root = tree.add(Koala::NodeType::UNION_NODE);
    auto first = tree.add(Koala::NodeType::LEAF, 1);
    auto second = tree.add(Koala::NodeType::LEAF, 2);
    auto third = tree.add(Koala::NodeType::LEAF, 3);
    auto replacement = tree.add(Koala::NodeType::COMPLEMENT_NODE);
    tree.setRoot(root);

    tree.addChild(root, first);
    tree.addChild(root, second);
    tree.addChild(root, third);
    tree.removeChild(root, second);

    EXPECT_EQ(tree.getNode(root).first_child, third);
    EXPECT_EQ(tree.getNode(root).size, 2);
    EXPECT_EQ(tree.getNode(third).next_sibling, first);
    EXPECT_EQ(tree.getNode(first).previous_sibling, third);
    EXPECT_EQ(tree.getNode(second).parent, NetworKit::none);
    EXPECT_EQ(tree.getNode(second).next_sibling, NetworKit::none);
    EXPECT_EQ(tree.getNode(second).previous_sibling, NetworKit::none);

    tree.replaceChild(root, third, replacement);

    EXPECT_EQ(tree.getNode(root).first_child, replacement);
    EXPECT_EQ(tree.getNode(root).size, 2);
    EXPECT_EQ(tree.getNode(replacement).next_sibling, first);
    EXPECT_EQ(tree.getNode(first).previous_sibling, replacement);
    EXPECT_EQ(tree.getNode(third).parent, NetworKit::none);
}

TEST(CotreeTest, moves_existing_child_to_front_without_changing_size) {
    Koala::Cotree tree;
    auto root = tree.add(Koala::NodeType::UNION_NODE);
    auto first = tree.add(Koala::NodeType::LEAF, 1);
    auto second = tree.add(Koala::NodeType::LEAF, 2);
    auto third = tree.add(Koala::NodeType::LEAF, 3);
    tree.setRoot(root);
    tree.addChild(root, first);
    tree.addChild(root, second);
    tree.addChild(root, third);

    tree.moveChildToFront(root, first);

    EXPECT_EQ(tree.getNode(root).first_child, first);
    EXPECT_EQ(tree.getNode(root).size, 3);
    EXPECT_EQ(tree.getNode(first).next_sibling, third);
    EXPECT_EQ(tree.getNode(third).previous_sibling, first);
}

TEST(CotreeTest, clear_resets_storage_and_root) {
    Koala::Cotree tree;
    auto root = tree.add(Koala::NodeType::UNION_NODE);
    tree.setRoot(root);

    tree.clear();

    EXPECT_EQ(tree.getRoot(), NetworKit::none);
    EXPECT_EQ(tree.upperNodeIdBound(), 0);
}

TEST(CotreeTest, replaces_with_an_adjacent_sibling_in_either_direction) {
    for (bool replace_first : {false, true}) {
        Koala::Cotree tree;
        auto root = tree.add(Koala::NodeType::UNION_NODE);
        auto tail = tree.add(Koala::NodeType::LEAF, 0);
        auto head = tree.add(Koala::NodeType::LEAF, 1);
        tree.setRoot(root);
        tree.addChild(root, tail);
        tree.addChild(root, head);
        auto old_child = replace_first ? head : tail;
        auto replacement = replace_first ? tail : head;

        tree.replaceChild(root, old_child, replacement);

        EXPECT_EQ(tree.getNode(root).size, 1);
        EXPECT_EQ(tree.getNode(root).first_child, replacement);
        EXPECT_EQ(tree.getNode(replacement).parent, root);
        EXPECT_EQ(tree.getNode(replacement).previous_sibling, NetworKit::none);
        EXPECT_EQ(tree.getNode(replacement).next_sibling, NetworKit::none);
        EXPECT_EQ(tree.getNode(old_child).parent, NetworKit::none);
        EXPECT_EQ(tree.getNode(old_child).previous_sibling, NetworKit::none);
        EXPECT_EQ(tree.getNode(old_child).next_sibling, NetworKit::none);
    }
}

TEST(CotreeTest, preserves_links_on_self_replacement_and_parent_mismatch) {
    Koala::Cotree tree;
    auto root = tree.add(Koala::NodeType::UNION_NODE);
    auto group = tree.add(Koala::NodeType::COMPLEMENT_NODE);
    auto leaf = tree.add(Koala::NodeType::LEAF, 0);
    tree.setRoot(root);
    tree.addChild(root, group);
    tree.addChild(group, leaf);

    tree.replaceChild(group, leaf, leaf);
    tree.replaceChild(root, leaf, group);

    EXPECT_EQ(tree.getNode(root).first_child, group);
    EXPECT_EQ(tree.getNode(root).size, 1);
    EXPECT_EQ(tree.getNode(group).parent, root);
    EXPECT_EQ(tree.getNode(group).first_child, leaf);
    EXPECT_EQ(tree.getNode(group).size, 1);
    EXPECT_EQ(tree.getNode(leaf).parent, group);
}

TEST(CotreeTest, selecting_an_attached_root_detaches_its_subtree) {
    Koala::Cotree tree;
    auto root = tree.add(Koala::NodeType::UNION_NODE);
    auto tail = tree.add(Koala::NodeType::LEAF, 0);
    auto middle = tree.add(Koala::NodeType::COMPLEMENT_NODE);
    auto head = tree.add(Koala::NodeType::LEAF, 1);
    auto leaf = tree.add(Koala::NodeType::LEAF, 2);
    tree.setRoot(root);
    tree.addChild(root, tail);
    tree.addChild(root, middle);
    tree.addChild(root, head);
    tree.addChild(middle, leaf);

    tree.setRoot(middle);

    EXPECT_EQ(tree.getRoot(), middle);
    EXPECT_EQ(tree.getNode(middle).parent, NetworKit::none);
    EXPECT_EQ(tree.getNode(middle).previous_sibling, NetworKit::none);
    EXPECT_EQ(tree.getNode(middle).next_sibling, NetworKit::none);
    EXPECT_EQ(tree.getNode(middle).first_child, leaf);
    EXPECT_EQ(tree.getNode(middle).size, 1);
    EXPECT_EQ(tree.getNode(leaf).parent, middle);
    EXPECT_EQ(tree.getNode(root).size, 2);
    EXPECT_EQ(tree.getNode(root).first_child, head);
    EXPECT_EQ(tree.getNode(head).next_sibling, tail);
    EXPECT_EQ(tree.getNode(tail).previous_sibling, head);
}

TEST(CotreeTest, canonicalization_suppresses_unary_nodes_before_merging_operations) {
    Koala::Cotree tree;
    auto root = tree.addOperation(NetworKit::none, Koala::NodeType::JOIN_NODE);
    auto top = tree.addOperation(root, Koala::NodeType::UNION_NODE);
    EXPECT_EQ(tree.ensureOperation(top, Koala::NodeType::UNION_NODE), top);
    auto unary = tree.addOperation(top, Koala::NodeType::JOIN_NODE);
    auto same = tree.addOperation(unary, Koala::NodeType::UNION_NODE);
    tree.addLeaf(same, 4);
    tree.addLeaf(same, 2);
    tree.addLeaf(top, 7);

    tree.canonicalize();
    const auto& node = tree.getNode(tree.getRoot());
    EXPECT_EQ(tree.upperNodeIdBound(), 4);
    EXPECT_EQ(node.type, Koala::NodeType::UNION_NODE);
    EXPECT_EQ(node.size, 3);
    auto children = tree.children(tree.getRoot());
    static_assert(std::ranges::forward_range<decltype(children)>);
    EXPECT_EQ(std::ranges::distance(children), 3);
    std::vector<NetworKit::node> labels;
    for (auto v : children) {
        EXPECT_EQ(tree.getNode(v).parent, tree.getRoot());
        labels.push_back(tree.getNode(v).number);
    }
    EXPECT_EQ(labels, (std::vector<NetworKit::node>{7, 2, 4}));
}

TEST(CotreeTest, replaces_the_root_with_an_attached_subtree) {
    Koala::Cotree tree;
    auto root = tree.addOperation(NetworKit::none, Koala::NodeType::COMPLEMENT_NODE);
    EXPECT_EQ(tree.getNode(root).type, Koala::NodeType::JOIN_NODE);
    auto internal = tree.ensureOperation(root, Koala::NodeType::UNION_NODE);
    auto leaf = tree.addLeaf(internal, 9);
    tree.replaceSubtree(root, leaf);
    EXPECT_EQ(tree.getRoot(), leaf);
    EXPECT_EQ(tree.getNode(leaf).parent, NetworKit::none);
    EXPECT_EQ(tree.getNode(internal).size, 0);
    tree.canonicalize();
    EXPECT_EQ(tree.upperNodeIdBound(), 1);
    EXPECT_EQ(tree.getNode(tree.getRoot()).number, 9);
}

TEST(CotreeTest, child_iterators_follow_the_storage_on_move_construction) {
    Koala::Cotree tree;
    auto root = tree.addOperation(NetworKit::none, Koala::NodeType::JOIN_NODE);
    auto tail = tree.addLeaf(root, 10);
    auto head = tree.addLeaf(root, 20);
    auto children = tree.children(root);
    Koala::Cotree moved(std::move(tree));
    EXPECT_EQ(moved.getNode(head).next_sibling, tail);
    EXPECT_EQ(std::ranges::distance(children), 2);
    auto it = children.begin();
    EXPECT_EQ(*it++, head);
    EXPECT_EQ(*it++, tail);
    EXPECT_EQ(it, children.end());
}

TEST(CotreeTest, copied_cotrees_have_independent_sibling_links) {
    Koala::Cotree tree;
    auto root = tree.addOperation(NetworKit::none, Koala::NodeType::JOIN_NODE);
    tree.addLeaf(root, 10);
    auto head = tree.addLeaf(root, 20);
    auto children = tree.children(root);
    Koala::Cotree copy(tree), assigned;
    assigned = tree;
    copy.removeChild(root, head);
    assigned.clear();
    EXPECT_EQ(std::ranges::distance(copy.children(root)), 1);
    EXPECT_EQ(std::ranges::distance(children), 2);
    EXPECT_EQ(tree.getNode(head).parent, root);
}
