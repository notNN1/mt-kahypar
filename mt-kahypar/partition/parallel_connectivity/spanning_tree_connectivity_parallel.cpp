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
  _parent.assign(phg.initialNumNodes(), kInvalidHypernode);
  _children.assign(phg.initialNumNodes(), 0);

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
    size_t external = 0;
    size_t blocked = 0;
  };

  tbb::enumerable_thread_specific<Scratch> scratch;
  tbb::parallel_for(PartitionID(0), phg.k(), [&](PartitionID block) {
    if (blocks[block].empty()) return;
    auto& local = scratch.local();

    if (local.visited_edge.numBlocks() == 0) {
      local.visited_edge.resize(phg.initialNumEdges());
    }
    else {
      local.visited_edge.reset();
    }

    const auto discover = [&](HypernodeID v, HypernodeID parent) {
      _parent[v] = parent;
      auto& queue = is_boundary[v].load(std::memory_order_relaxed) ? local.boundary : local.interior;
      queue.push(v);
    };

    for (HypernodeID root : blocks[block]) {

      if (_parent[root] != kInvalidHypernode) continue;
      discover(root, root);

      while (!local.interior.empty() || !local.boundary.empty()) {
        // Reconsider priority after every expansion, including boundary vertices.
        const bool external = local.interior.empty();
        auto& queue = external ? local.boundary : local.interior;

        const HypernodeID u = queue.front();
        queue.pop();

        for (HyperedgeID e : phg.incidentEdges(u)) {

          if (local.visited_edge.isSet(e)) {
            continue;
          }
          local.visited_edge.set(e);

          for (HypernodeID v : phg.pins(e)) {
            
            if (phg.partID(v) != block || _parent[v] != kInvalidHypernode) {
              continue;
            }

            discover(v, u);
            ++_children[u];
          }
        }

        // stats
        if (external) {
          ++local.external;
          if (_children[u] != 0) {
            ++local.blocked;
          }
        }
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
HypernodeID BFSSpanningTreeConnectivity<PartitionedHypergraph>::moveVertex(
  const PartitionedHypergraph& phg, 
  HypernodeID u, 
  PartitionID to, 
  HypernodeID node_to
) {
  if (!canMoveVertex(phg, u) || node_to >= size()) {
    return kInvalidHypernode;
  }

  const HypernodeID old_parent = _parent[u];
  _parent[u] = node_to;
  ++_children[node_to];
  
  // A singleton root points to itself but does not count itself as a child.
  if (old_parent != u && --_children[old_parent] == 0) return old_parent;
  return kInvalidHypernode;
}

INSTANTIATE_CLASS_WITH_PARTITIONED_HG(BFSSpanningTreeConnectivity)

}  // namespace mt_kahypar::parallel_connectivity
