/*******************************************************************************
 * MIT License
 *
 * This file is part of Mt-KaHyPar.
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#include "mt-kahypar/partition/parallel_connectivity/spanning_tree_connectivity_parallel.h"

#include <queue>
#include <stdexcept>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>

#include "mt-kahypar/definitions.h"
#include "mt-kahypar/datastructures/bitset.h"
#include "mt-kahypar/parallel/atomic_wrapper.h"
#include "mt-kahypar/utils/connected_component_stats.h"

namespace mt_kahypar::parallel_connectivity {

template<typename PartitionedHypergraph>
void BFSSpanningTreeConnectivity<PartitionedHypergraph>::reset(const PartitionedHypergraph& phg) {
  const auto& blocks = phg.nodesPerBlock();
  const size_t n = phg.initialNumNodes();

  if (n > 0 && _extra_slots >= _children.max_size() / n) {
    throw std::length_error("Too many reserved child slots per vertex");
  }
  _overflow.clear();
  _tree.assign(n, TreeNode{});

  vec<size_t> block_offsets(phg.k() + 1, 0);
  for (PartitionID b = 0; b < phg.k(); ++b) {
    block_offsets[b + 1] = block_offsets[b] + blocks[b].size() * (1 + _extra_slots);
  }
  _children.resize(block_offsets.back());

  vec<parallel::AtomicWrapper<bool>> is_boundary(phg.initialNumNodes());
  phg.doParallelForAllEdges([&](HyperedgeID e) {
    if (phg.connectivity(e) > 1) {
      for (HypernodeID v : phg.pins(e)) {
        // Several cut edges may mark the same vertex concurrently.
        is_boundary[v].store(true, std::memory_order_relaxed);
      }
    }
  });

  struct Scratch {
    ds::Bitset visited_edge;
    std::queue<HypernodeID> interior;
    std::queue<HypernodeID> boundary;
    vec<HypernodeID> discovery_order;
    size_t external = 0;
    size_t blocked = 0;
  };

  tbb::enumerable_thread_specific<Scratch> scratch;
  tbb::parallel_for(PartitionID(0), phg.k(), [&](PartitionID block) {
    if (blocks[block].empty()) return;
    auto& local = scratch.local();
    size_t cursor = block_offsets[block];

    if (local.visited_edge.numBlocks() == 0) {
      local.visited_edge.resize(phg.initialNumEdges());
    }
    else {
      local.visited_edge.reset();
    }

    const auto discover = [&](HypernodeID v, HypernodeID p) {
      _tree[v].subtree_weight = phg.nodeWeight(v);
      _tree[v].parent = p;

      if (p != v) {
        _tree[v].position = _tree[p].num_children++;
        _children[cursor++] = v;
        local.discovery_order.push_back(v);
      }

      auto& queue = is_boundary[v].load(std::memory_order_relaxed) ? local.boundary : local.interior;
      queue.push(v);
    };

    for (HypernodeID root : blocks[block]) {

      if (parent(root) != kInvalidHypernode) continue;
      discover(root, root);

      while (!local.interior.empty() || !local.boundary.empty()) {

        const bool external = local.interior.empty();
        auto& queue = external ? local.boundary : local.interior;

        const HypernodeID u = queue.front();
        queue.pop();

        // BFS discovers all children of u consecutively during this expansion.
        _tree[u].offset = cursor;

        for (HyperedgeID e : phg.incidentEdges(u)) {

          if (local.visited_edge.isSet(e)) {
            continue;
          }
          local.visited_edge.set(e);

          for (HypernodeID v : phg.pins(e)) {

            if (phg.partID(v) != block || parent(v) != kInvalidHypernode) {
              continue;
            }

            discover(v, u);
          }
        }

        _tree[u].capacity = numChildren(u) + _extra_slots;
        cursor += _extra_slots;
        ASSERT(cursor <= block_offsets[block + 1]);

        // stats
        if (external) {
          ++local.external;
          if (numChildren(u) != 0) {
            ++local.blocked;
          }
        }
      }

      // calculating subtree weights
      while (!local.discovery_order.empty()) {
        const HypernodeID v = local.discovery_order.back();
        local.discovery_order.pop_back();
        _tree[parent(v)].subtree_weight += subtreeWeight(v);
      }
    }
  });

  // stats
  size_t blocked  = 0;
  size_t external = 0;

  for (const auto& local : scratch) {
    blocked   += local.blocked;
    external  += local.external;
  }

  utils::cc_debug.add_st_rebuild_stats(blocked, external);
}

template<typename PartitionedHypergraph>
void BFSSpanningTreeConnectivity<PartitionedHypergraph>::attachChild(HypernodeID p, HypernodeID u) {
  const HypernodeID pos = _tree[p].num_children;
  if (pos < childCapacity(p)) {
    _children[_tree[p].offset + pos] = u;
  } else {
    _overflow[p].push_back(u);
  }
  _tree[u].parent = p;
  _tree[u].position = pos;
  ++_tree[p].num_children;
}

template<typename PartitionedHypergraph>
void BFSSpanningTreeConnectivity<PartitionedHypergraph>::detachChild(HypernodeID u) {
  const HypernodeID p = parent(u);
  const HypernodeID pos = _tree[u].position;
  const HypernodeID last = --_tree[p].num_children;
  const size_t capacity = childCapacity(p);

  // Fill the hole with the last child, taking from overflow first.
  if (last >= capacity) {
    auto it = _overflow.find(p);
    auto& extra = it->second;

    const HypernodeID moved = extra.back();
    if (pos < capacity) {
      _children[_tree[p].offset + pos] = moved;
    } else {
      extra[pos - capacity] = moved;
    }

    _tree[moved].position = pos;
    extra.pop_back();
    if (extra.empty()) {
      _overflow.erase(it);
    }

  } else {
    const HypernodeID moved = _children[_tree[p].offset + last];
    _children[_tree[p].offset + pos] = moved;
    _tree[moved].position = pos;
  }

  _tree[u].parent = kInvalidHypernode;
  _tree[u].position = kInvalidHypernode;
}

template<typename PartitionedHypergraph>
HypernodeID BFSSpanningTreeConnectivity<PartitionedHypergraph>::moveVertex(
  const PartitionedHypergraph& phg,
  HypernodeID u,
  PartitionID to,
  HypernodeID node_to
) {
  if (!canMoveVertex(phg, u) || node_to >= size() || node_to == u) {
    return kInvalidHypernode;
  }

  const HypernodeID old_parent = parent(u);
  
  if (old_parent != u) detachChild(u);
  attachChild(node_to, u);

  return old_parent != u && numChildren(old_parent) == 0 ? old_parent : kInvalidHypernode;
}

INSTANTIATE_CLASS_WITH_PARTITIONED_HG(BFSSpanningTreeConnectivity)

}  // namespace mt_kahypar::parallel_connectivity
