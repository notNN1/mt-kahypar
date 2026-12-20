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

#include "mt-kahypar/partition/parallel_connectivity/connected_components/compute_components_parallel.h"
#include "mt-kahypar/definitions.h"
#include "mt-kahypar/parallel/atomic_wrapper.h"

#include <algorithm>
#include <tbb/enumerable_thread_specific.h>
#include <utility>
#include <tbb/parallel_for.h>

namespace mt_kahypar {
namespace parallel_connectivity {

template<typename PartitionedHypergraph>
void compute_components_per_block(const PartitionedHypergraph& phg,
                                  const Context& context,
                                  vec<vec<ConnectedComponent>>& result) {
  (void)context;
  result.clear();
  result.resize(phg.k());

  const auto& nodes_per_block = phg.nodesPerBlock();

  // Vertex sets are disjoint, so a worker can keep its marks across blocks.
  // Cut edges can occur in multiple blocks and need fresh marks for each one.
  tbb::enumerable_thread_specific<ds::Bitset> node_marks(
    [&] { return ds::Bitset(phg.initialNumNodes()); });
  tbb::enumerable_thread_specific<ds::Bitset> edge_marks;
  tbb::parallel_for(PartitionID(0), phg.k(), [&](const PartitionID block) {
    if (nodes_per_block[block].empty()) return;
    auto& visited = node_marks.local();
    auto& visited_edges = edge_marks.local();
    if (visited_edges.numBlocks() == 0) {
      visited_edges.resize(phg.initialNumEdges());
    } else {
      visited_edges.reset();
    }
    for (const HypernodeID root : nodes_per_block[block]) {
      if (visited.isSet(root)) continue;

      ConnectedComponent component;
      component.nodes.push_back(root);
      visited.set(root);
      // The output vector doubles as the FIFO queue.
      for (size_t head = 0; head < component.nodes.size(); ++head) {
        const HypernodeID u = component.nodes[head];
        for (const HyperedgeID e : phg.incidentEdges(u)) {
          if (visited_edges.isSet(e)) continue;
          visited_edges.set(e);
          for (const HypernodeID v : phg.pins(e)) {
            if (phg.partID(v) != block || visited.isSet(v)) continue;
            visited.set(v);
            component.nodes.push_back(v);
          }
        }
      }
      result[block].push_back(std::move(component));
    }
  });
}

template<typename PartitionedHypergraph>
void compute_components(const PartitionedHypergraph& phg,
                        const Context& context,
                        vec<ConnectedComponent>& result) {
  (void)context;
  result.clear();
  vec<parallel::IntegralAtomicWrapper<HypernodeID>> parent(phg.initialNumNodes());
  phg.doParallelForAllNodes([&](const HypernodeID u) {
    parent[u].store(u, std::memory_order_relaxed);
  });

  const auto find_root = [&](HypernodeID u) {
    HypernodeID next = parent[u].load(std::memory_order_relaxed);
    while (next != u) {
      const HypernodeID grandparent = parent[next].load(std::memory_order_relaxed);
      // Avoid writing a shared cache line when the path is already flat.
      if (grandparent == next) return next;
      parent[u].compare_exchange_weak(next, grandparent, std::memory_order_relaxed);
      u = next;
      next = parent[u].load(std::memory_order_relaxed);
    }
    return u;
  };

  phg.doParallelForAllEdges([&](const HyperedgeID e) {
    HypernodeID representative = kInvalidHypernode;
    for (const HypernodeID v : phg.pins(e)) {
      if (representative == kInvalidHypernode) {
        representative = find_root(v);
        continue;
      }
      HypernodeID a = representative;
      HypernodeID b = find_root(v);
      // A stale representative is safe: only a current root can be linked.
      while (a != b) {
        if (a < b) std::swap(a, b);
        // Always link the larger root to the smaller one. This prevents cycles
        // even when b stops being a root before the CAS succeeds.
        if (parent[a].compare_exchange_weak(a, b, std::memory_order_relaxed)) break;
        a = find_root(a);
        b = find_root(b);
      }
      representative = b;
    }
  });

  // No unions remain after the parallel loop returns. Relaxed atomics suffice:
  // parents publish no separate payload; TBB phase completion synchronizes work.
  phg.doParallelForAllNodes([&](const HypernodeID u) {
    parent[u].store(find_root(u), std::memory_order_relaxed);
  });

  // Assemble in active-node order to avoid concurrent growth of output vectors.
  vec<size_t> component_index(phg.initialNumNodes(), phg.initialNumNodes());
  for (const HypernodeID u : phg.nodes()) {
    size_t& index = component_index[parent[u].load(std::memory_order_relaxed)];
    if (index == phg.initialNumNodes()) {
      index = result.size();
      result.emplace_back();
    }
    result[index].nodes.push_back(u);
  }
}

#define COMPUTE_COMPONENTS_PER_BLOCK_PARALLEL(X) \
  void compute_components_per_block(const X&, const Context&, vec<vec<ConnectedComponent>>&)
#define COMPUTE_COMPONENTS_PARALLEL(X) \
  void compute_components(const X&, const Context&, vec<ConnectedComponent>&)

INSTANTIATE_FUNC_WITH_PARTITIONED_HG(COMPUTE_COMPONENTS_PER_BLOCK_PARALLEL)
INSTANTIATE_FUNC_WITH_PARTITIONED_HG(COMPUTE_COMPONENTS_PARALLEL)

#undef COMPUTE_COMPONENTS_PER_BLOCK_PARALLEL
#undef COMPUTE_COMPONENTS_PARALLEL

}  // namespace parallel_connectivity
}  // namespace mt_kahypar
