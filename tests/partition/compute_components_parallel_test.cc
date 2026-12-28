#include <algorithm>
#include <random>
#include <tbb/global_control.h>
#include "gtest/gtest.h"

#include "mt-kahypar/definitions.h"
#include "mt-kahypar/partition/parallel_connectivity/spanning_tree_connectivity_parallel.h"
#include "mt-kahypar/partition/refinement/gains/km1/km1_gain_cache.h"
#include "mt-kahypar/partition/parallel_connectivity/connected_components/compute_components_parallel.h"

namespace mt_kahypar {
namespace {

using Components = vec<connected_components::ConnectedComponent>;

vec<vec<HypernodeID>> canonicalComponents(Components components) {
  vec<vec<HypernodeID>> result;
  for (auto& component : components) {
    std::sort(component.nodes.begin(), component.nodes.end());
    result.push_back(std::move(component.nodes));
  }
  std::sort(result.begin(), result.end());
  return result;
}

template<typename PHG>
void checkForest(const PHG& phg, const vec<Components>& components) {
  parallel_connectivity::BFSSpanningTreeConnectivity<PHG> forest;
  forest.reset(phg);
  vec<size_t> children(phg.initialNumNodes(), 0);
  vec<HypernodeWeight> weights(phg.initialNumNodes(), 0);
  for (const auto& block : components) {
    for (const auto& component : block) {
      HypernodeID root = kInvalidHypernode;
      for (HypernodeID u : component.nodes) {
        const auto parent = forest.parent(u);
        ASSERT_LT(parent, phg.initialNumNodes());
        EXPECT_EQ(phg.partID(u), phg.partID(parent));
        if (parent != u) {
          ++children[parent];
          bool adjacent = false;
          for (HyperedgeID e : phg.incidentEdges(u)) {
            for (HypernodeID v : phg.pins(e)) adjacent |= v == parent;
            if (adjacent) break;
          }
          EXPECT_TRUE(adjacent);
        }
        HypernodeID v = u;
        weights[v] += phg.nodeWeight(u);
        size_t steps = 0;
        while (forest.parent(v) != v) {
          ASSERT_LT(++steps, component.nodes.size());
          v = forest.parent(v);
          ASSERT_LT(v, phg.initialNumNodes());
          weights[v] += phg.nodeWeight(u);
        }
        if (root == kInvalidHypernode) root = v;
        EXPECT_EQ(root, v);
      }
    }
  }
  for (HypernodeID u : phg.nodes()) {
    EXPECT_EQ(weights[u], forest.subtreeWeight(u));
    EXPECT_EQ(children[u], forest.numChildren(u));
    EXPECT_EQ(children[u], forest.childCapacity(u));
    size_t visited = 0;
    forest.forEachChild(u, [&](HypernodeID v) {
      ASSERT_LT(v, forest.size());
      EXPECT_EQ(forest.parent(v), u);
      ++visited;
    });
    EXPECT_EQ(visited, children[u]);
    EXPECT_EQ(forest.canMoveVertex(phg, u), phg.partID(u) != kInvalidPartition && children[u] == 0);
  }
}

template<typename Tree>
vec<HypernodeID> childrenOf(const Tree& tree, HypernodeID u) {
  vec<HypernodeID> result;
  tree.forEachChild(u, [&](HypernodeID v) { result.push_back(v); });
  EXPECT_EQ(result.size(), tree.numChildren(u));
  return result;
}

TEST(ParallelSpanningTree, BuildsDisjointChildSegmentsForInterleavedBlocks) {
  constexpr HypernodeID n = 8192;
  vec<vec<HypernodeID>> edges;
  for (HypernodeID u = 0; u < n; u += 2) edges.push_back({u, u + 1});
  auto hg = ds::StaticHypergraphFactory::construct(n, edges.size(), edges);
  StaticPartitionedHypergraph phg(8, hg);
  for (HypernodeID u : phg.nodes()) phg.setNodePart(u, (u / 2) % 8);
  parallel_connectivity::BFSSpanningTreeConnectivity<StaticPartitionedHypergraph> tree(1);
  tree.reset(phg);
  for (HypernodeID u = 0; u < n; u += 2) {
    const auto root = tree.parent(u);
    ASSERT_TRUE(root == u || root == u + 1);
    EXPECT_EQ(tree.childCapacity(root), 2u);
    EXPECT_EQ(childrenOf(tree, root), (vec<HypernodeID>{root ^ 1u}));
  }
}

TEST(ParallelSpanningTree, FillsReservedSlotsThenPromotesOverflowOnRemoval) {
  auto hg = ds::StaticHypergraphFactory::construct(7, 1, {{0, 1, 2, 3, 4, 5, 6}});
  StaticPartitionedHypergraph phg(2, hg);
  for (HypernodeID u : phg.nodes()) phg.setNodePart(u, u == 6 ? 1 : 0);
  parallel_connectivity::BFSSpanningTreeConnectivity<StaticPartitionedHypergraph> tree(2);
  tree.reset(phg);
  EXPECT_EQ(tree.childCapacity(0), 7u);
  EXPECT_EQ(tree.childCapacity(6), 2u);
  const auto move = [&](HypernodeID u, HypernodeID p) {
    const auto from = phg.partID(u);
    const auto to = phg.partID(p);
    tree.moveVertex(phg, u, to, p);
    EXPECT_EQ(tree.parent(u), p);
    ASSERT_TRUE(phg.changeNodePartNoSync(u, from, to, DynamicConnectivityStrategy::do_nothing));
  };
  for (HypernodeID u = 1; u <= 5; ++u) move(u, 6);
  EXPECT_EQ(childrenOf(tree, 6), (vec<HypernodeID>{1, 2, 3, 4, 5}));
  move(3, 0);  // Swap within overflow.
  EXPECT_EQ(childrenOf(tree, 6), (vec<HypernodeID>{1, 2, 5, 4}));
  move(1, 0);  // Promote an overflow child into CSR.
  EXPECT_EQ(childrenOf(tree, 6), (vec<HypernodeID>{4, 2, 5}));
  move(4, 0);
  EXPECT_EQ(childrenOf(tree, 6), (vec<HypernodeID>{5, 2}));
  move(5, 0);
  move(3, 6);  // Reuse the free CSR slot.
  EXPECT_EQ(childrenOf(tree, 6), (vec<HypernodeID>{2, 3}));
  move(1, 6);
  EXPECT_EQ(childrenOf(tree, 6), (vec<HypernodeID>{2, 3, 1}));
  // Vertex 2 moved to block 1 but still owns its original segment in block 0.
  move(4, 2);
  EXPECT_EQ(childrenOf(tree, 2), (vec<HypernodeID>{4}));
  EXPECT_EQ(childrenOf(tree, 0), (vec<HypernodeID>{5}));
  EXPECT_EQ(childrenOf(tree, 6), (vec<HypernodeID>{2, 3, 1}));
}

TEST(ParallelSpanningTree, MovesUseZeroCapacityOverflowButWeightsOnlyChangeOnReset) {
  const HypernodeWeight weights[] = {2, 3, 5, 7, 11};
  auto hg = ds::StaticHypergraphFactory::construct(5, 1, {{0, 1, 2, 3, 4}},
    nullptr, weights, true);
  StaticPartitionedHypergraph phg(2, hg);
  for (HypernodeID u : phg.nodes()) phg.setNodePart(u, u == 4 ? 1 : 0);
  parallel_connectivity::BFSSpanningTreeConnectivity<StaticPartitionedHypergraph> tree;
  tree.reset(phg);
  EXPECT_EQ(tree.subtreeWeight(0), 17);
  EXPECT_EQ(tree.subtreeWeight(4), 11);

  EXPECT_EQ(tree.childCapacity(4), 0u);
  const auto children = childrenOf(tree, 0);
  ASSERT_EQ(children.size(), 3u);
  const auto head = children[0], middle = children[1], tail = children[2];
  EXPECT_EQ(tree.moveVertex(phg, middle, 1, 4), kInvalidHypernode);
  EXPECT_EQ(childrenOf(tree, 0), (vec<HypernodeID>{head, tail}));
  EXPECT_EQ(tree.moveVertex(phg, tail, 1, 4), kInvalidHypernode);
  EXPECT_EQ(tree.moveVertex(phg, head, 1, 4), 0u);
  EXPECT_TRUE(childrenOf(tree, 0).empty());
  EXPECT_EQ(childrenOf(tree, 4), (vec<HypernodeID>{middle, tail, head}));
  EXPECT_EQ(tree.subtreeWeight(0), 17);
  EXPECT_EQ(tree.subtreeWeight(4), 11);

  // Rebuild the original partition, then overflow the same vertex again.
  tree.reset(phg);
  for (HypernodeID u : {head, middle, tail}) {
    tree.moveVertex(phg, u, 1, 4);
    ASSERT_TRUE(phg.changeNodePartNoSync(u, 0, 1, DynamicConnectivityStrategy::do_nothing));
  }
  EXPECT_EQ(childrenOf(tree, 4), (vec<HypernodeID>{head, middle, tail}));
  tree.reset(phg);
  EXPECT_EQ(tree.subtreeWeight(0), 2);
  HypernodeID root = tree.parent(4);
  EXPECT_EQ(tree.subtreeWeight(root), 26);
  EXPECT_EQ(tree.childCapacity(root), 3u);
  EXPECT_EQ(childrenOf(tree, root).size(), 3u);
}

TEST(ParallelSpanningTree, PrioritizesNewInteriorVerticesOverQueuedBoundaryVertices) {
  // 0 discovers boundary vertices 1 and 2. Expanding 1 discovers interior
  // vertex 3, which must reach 4 before the waiting boundary vertex 2.
  auto hg = ds::StaticHypergraphFactory::construct(7, 5,
    {{0, 1, 2}, {1, 2, 5, 6}, {1, 3}, {2, 4}, {3, 4}}, nullptr, nullptr, true);
  StaticPartitionedHypergraph phg(3, hg);
  for (HypernodeID u : phg.nodes()) phg.setNodePart(u, u < 5 ? 0 : 1);
  // The cut edge at 1 must not make 3 a boundary vertex via the internal edge {1, 3}.
  connected_components::BFSSpanningTreeConnectivity<StaticPartitionedHypergraph> sequential;
  sequential.reset(phg);
  EXPECT_TRUE(sequential.canMoveVertex(phg, 2));
  EXPECT_FALSE(sequential.canMoveVertex(phg, 3));

  parallel_connectivity::BFSSpanningTreeConnectivity<StaticPartitionedHypergraph> tree;
  tree.reset(phg);
  EXPECT_EQ(tree.parent(4), 3u);
  EXPECT_TRUE(tree.canMoveVertex(phg, 2));
  EXPECT_EQ(tree.parent(6), 5u);
  EXPECT_EQ(tree.moveVertex(phg, 6, 0, 2), 5u);
  EXPECT_TRUE(tree.canMoveVertex(phg, 5));
  EXPECT_FALSE(tree.canMoveVertex(phg, 2));
  tree.reset(phg);
  EXPECT_EQ(tree.parent(6), 5u);
  EXPECT_TRUE(tree.canMoveVertex(phg, 2));
}

TEST(ParallelSpanningTree, MatchesSequentialLeavesAndReattachesSingleton) {
  auto hg = ds::StaticHypergraphFactory::construct(5, 3, {{0, 1}, {1, 2}, {2, 3}});
  StaticPartitionedHypergraph phg(3, hg);
  for (HypernodeID u : phg.nodes()) phg.setNodePart(u, u < 3 ? 0 : 1);
  connected_components::BFSSpanningTreeConnectivity<StaticPartitionedHypergraph> sequential;
  parallel_connectivity::BFSSpanningTreeConnectivity<StaticPartitionedHypergraph> tree;
  sequential.reset(phg);
  tree.reset(phg);
  for (HypernodeID u : phg.nodes()) {
    EXPECT_EQ(tree.canMoveVertex(phg, u), sequential.canMoveVertex(phg, u));
  }
  EXPECT_EQ(tree.moveVertex(phg, 3, 0, 2), kInvalidHypernode);
  EXPECT_EQ(tree.parent(3), 2u);
  EXPECT_EQ(tree.numChildren(3), 0u);
  EXPECT_EQ(tree.numChildren(2), 1u);
}

template<typename PHG>
void checkMembership(const PHG& phg) {
  vec<vec<HypernodeID>> expected(phg.k());
  for (const HypernodeID u : phg.nodes()) {
    if (phg.partID(u) != kInvalidPartition) expected[phg.partID(u)].push_back(u);
  }
  auto actual = phg.nodesPerBlock();
  for (auto& block : actual) std::sort(block.begin(), block.end());
  EXPECT_EQ(expected, actual);

  Context context(false);
  vec<Components> sequential, concurrent;
  connected_components::compute_components_per_block(phg, context, sequential);
  parallel_connectivity::compute_components_per_block(phg, context, concurrent);
  checkForest(phg, sequential);
  ASSERT_EQ(sequential.size(), concurrent.size());
  for (size_t b = 0; b < sequential.size(); ++b) {
    EXPECT_EQ(canonicalComponents(sequential[b]), canonicalComponents(concurrent[b]));
  }
}

TEST(ParallelConnectedComponents, TracksMovesAndMultilevelProjection) {
  auto fine = ds::StaticHypergraphFactory::construct(6, 2, {{0, 1, 2}, {3, 4, 5}});
  auto coarse = ds::StaticHypergraphFactory::construct(3, 1, {{0, 1, 2}});
  StaticPartitionedHypergraph phg(2, fine);
  phg.setHypergraph(coarse);
  phg.resetData();
  phg.setNodePart(0, 0);
  phg.setNodePart(1, 0);
  checkMembership(phg);
  phg.setNodePart(2, 1);
  const auto strategy = DynamicConnectivityStrategy::do_nothing;
  EXPECT_FALSE(phg.changeNodePartNoSync(0, 0, 1, 1, [] {}, strategy));
  checkMembership(phg);
  ASSERT_TRUE(phg.changeNodePartNoSync(0, 0, 1, strategy));
  ASSERT_TRUE(phg.changeNodePartNoSync(1, 0, 1, strategy));
  ASSERT_TRUE(phg.changeNodePartNoSync(2, 1, 0, strategy));
  checkMembership(phg);

  phg.setHypergraph(fine);
  ds::Array<PartitionID> ids(6);
  phg.extractPartIDs(ids);
  phg.resetData();
  phg.doParallelForAllNodes([&](HypernodeID u) {
    phg.setOnlyNodePart(u, ids[u / 2]);
  });
  phg.initializePartition();
  checkMembership(phg);
  EXPECT_EQ(phg.nodesPerBlock()[1].size(), 4u);
}

#ifdef KAHYPAR_ENABLE_HIGHEST_QUALITY_FEATURES
TEST(ParallelConnectedComponents, TracksEveryUncontractionBatch) {
  auto hg = ds::DynamicHypergraphFactory::construct(
    7, 4, {{0, 2}, {0, 1, 3, 4}, {3, 4, 6}, {2, 5, 6}});
  DynamicPartitionedHypergraph phg(2, hg);
  hg.registerContraction(1, 2);
  hg.registerContraction(0, 1);
  hg.registerContraction(4, 5);
  hg.registerContraction(3, 4);
  hg.registerContraction(6, 3);
  hg.contract(2);
  hg.contract(5);
  auto hierarchy = hg.createBatchUncontractionHierarchy(2);
  for (HypernodeID u : phg.nodes()) phg.setNodePart(u, 0);
  checkMembership(phg);
  Km1GainCache cache;
  for (auto version = hierarchy.rbegin(); version != hierarchy.rend(); ++version) {
    for (auto batch = version->rbegin(); batch != version->rend(); ++batch) {
      phg.uncontract(*batch, cache);
      checkMembership(phg);
    }
  }
  EXPECT_EQ(phg.nodesPerBlock()[0].size(), 7u);
}
#endif

#ifdef KAHYPAR_ENABLE_GRAPH_PARTITIONING_FEATURES
TEST(ParallelConnectedComponents, TracksConcurrentGraphMoves) {
  auto graph = ds::StaticGraphFactory::construct(512, 2, {{0, 1}, {2, 3}});
  StaticPartitionedGraph phg(2, graph);
  checkMembership(phg);
  phg.doParallelForAllNodes([&](HypernodeID u) { phg.setOnlyNodePart(u, u % 2); });
  phg.initializePartition();
  checkMembership(phg);
  phg.doParallelForAllNodes([&](HypernodeID u) {
    phg.changeNodePart(u, u % 2, 1 - u % 2, DynamicConnectivityStrategy::do_nothing);
  });
  for (HypernodeID u : phg.nodes()) EXPECT_EQ(phg.partID(u), PartitionID(1 - u % 2));
  checkMembership(phg);
}
#endif

TEST(ParallelConnectedComponents, SeparatesBlocksButTraversesCutHyperedges) {
  auto hg = ds::StaticHypergraphFactory::construct(8, 3,
    {{0, 1, 2, 3}, {3, 4}, {5}}, nullptr, nullptr, true);
  StaticPartitionedHypergraph phg(4, hg);
  // Vertex 7 remains unassigned. Block 3 is empty.
  for (HypernodeID u = 0; u < 7; ++u) {
    phg.setOnlyNodePart(u, u < 2 ? 0 : (u < 5 ? 1 : 2));
  }
  Context context(false);
  vec<Components> blocks;
  parallel_connectivity::compute_components_per_block(phg, context, blocks);
  ASSERT_EQ(blocks.size(), 4u);
  EXPECT_EQ(canonicalComponents(blocks[0]), (vec<vec<HypernodeID>>{{0, 1}}));
  EXPECT_EQ(canonicalComponents(blocks[1]), (vec<vec<HypernodeID>>{{2, 3, 4}}));
  EXPECT_EQ(canonicalComponents(blocks[2]), (vec<vec<HypernodeID>>{{5}, {6}}));
  EXPECT_TRUE(blocks[3].empty());

  Components all;
  parallel_connectivity::compute_components(phg, context, all);
  EXPECT_EQ(canonicalComponents(all), (vec<vec<HypernodeID>>{{0, 1, 2, 3, 4}, {5}, {6}, {7}}));

  // Reusing the output must replace the old components, including empty blocks.
  phg.resetPartition();
  for (HypernodeID u = 0; u < 7; ++u) {
    phg.setOnlyNodePart(u, u < 5 ? 1 : 2);
  }
  parallel_connectivity::compute_components_per_block(phg, context, blocks);
  EXPECT_TRUE(blocks[0].empty());
  EXPECT_EQ(canonicalComponents(blocks[1]), (vec<vec<HypernodeID>>{{0, 1, 2, 3, 4}}));
  parallel_connectivity::compute_components(phg, context, all);
  EXPECT_EQ(all.size(), 4u);
}

TEST(ParallelConnectedComponents, ReusesEdgeMarksAcrossBlocksAndFindsDeepRoots) {
  tbb::global_control limit(tbb::global_control::max_allowed_parallelism, 1);
  // Descending pairs build a long parent chain. The last edge joins two pins
  // in each block, so a worker must clear its marks between traversals.
  vec<vec<HypernodeID>> edges;
  for (HypernodeID u = 127; u > 0; --u) edges.push_back({u, u - 1});
  edges.push_back({0, 128, 1, 129, 2, 130, 3, 131});
  auto hg = ds::StaticHypergraphFactory::construct(132, edges.size(), edges);
  StaticPartitionedHypergraph phg(4, hg);
  for (HypernodeID u = 0; u < 132; ++u) phg.setOnlyNodePart(u, u % 4);
  Context context(false);
  vec<Components> blocks;
  parallel_connectivity::compute_components_per_block(phg, context, blocks);
  ASSERT_EQ(blocks.size(), 4u);
  for (HypernodeID b = 0; b < 4; ++b) {
    ASSERT_EQ(blocks[b].size(), 32u);
    const auto sorted = canonicalComponents(blocks[b]);
    EXPECT_EQ(sorted.front(), (vec<HypernodeID>{b, 128 + b}));
  }
  Components all;
  parallel_connectivity::compute_components(phg, context, all);
  ASSERT_EQ(all.size(), 1u);
  EXPECT_EQ(all.front().nodes.size(), 132u);
}

TEST(ParallelConnectedComponents, MatchesSequentialAtDifferentWorkerCounts) {
  Context context(false);
  for (const size_t workers : {1, 2, 16}) {
    tbb::global_control control(tbb::global_control::max_allowed_parallelism, workers);
    for (unsigned seed = 0; seed < 30; ++seed) {
      std::mt19937 rng(seed);
      constexpr HypernodeID n = 128;
      vec<vec<HypernodeID>> edges;
      for (size_t e = 0; e < 64; ++e) {
        vec<HypernodeID> pins;
        for (size_t j = 1 + rng() % 8; j > 0; --j) pins.push_back(rng() % n);
        std::sort(pins.begin(), pins.end());
        pins.erase(std::unique(pins.begin(), pins.end()), pins.end());
        edges.push_back(std::move(pins));
      }
      if (seed % 2 == 0) {
        // A shared large hyperedge exercises concurrent pin iteration.
        vec<HypernodeID> pins;
        for (HypernodeID u = 0; u < n; ++u) pins.push_back(u);
        edges.push_back(std::move(pins));
      }
      auto hg = ds::StaticHypergraphFactory::construct(n, edges.size(), edges);
      StaticPartitionedHypergraph phg(32, hg);
      for (HypernodeID u = 0; u < n; ++u) {
        if (rng() % 10 != 0) phg.setNodePart(u, rng() % phg.k());
      }
      Components sequential, concurrent;
      connected_components::compute_components(phg, context, sequential);
      parallel_connectivity::compute_components(phg, context, concurrent);
      EXPECT_EQ(canonicalComponents(sequential), canonicalComponents(concurrent));
      vec<Components> sequential_blocks, concurrent_blocks;
      connected_components::compute_components_per_block(phg, context, sequential_blocks);
      parallel_connectivity::compute_components_per_block(phg, context, concurrent_blocks);
      checkForest(phg, sequential_blocks);
      ASSERT_EQ(sequential_blocks.size(), concurrent_blocks.size());
      for (size_t block = 0; block < sequential_blocks.size(); ++block) {
        EXPECT_EQ(canonicalComponents(sequential_blocks[block]), canonicalComponents(concurrent_blocks[block]));
      }
    }
  }
}

}  // namespace
}  // namespace mt_kahypar
