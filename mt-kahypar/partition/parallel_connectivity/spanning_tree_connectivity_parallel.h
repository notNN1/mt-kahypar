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

#pragma once

#include <algorithm>
#include <unordered_map>

#include "mt-kahypar/datastructures/hypergraph_common.h"
#include "mt-kahypar/parallel/stl/scalable_vector.h"

namespace mt_kahypar::parallel_connectivity {

// One rooted tree per connected component of each block. Keep topology and
// assignments fixed during reset(). Serialize moves and rebuilds on this object.
template<typename PartitionedHypergraph>
class BFSSpanningTreeConnectivity {
 public:
  explicit BFSSpanningTreeConnectivity(size_t extra_slots_per_vertex = 0) : _extra_slots(extra_slots_per_vertex) { }

  void reset(const PartitionedHypergraph& phg);

  size_t size() const {
    return _tree.size();
  }

  HypernodeID parent(HypernodeID u) const {
    return _tree[u].parent;
  }

  size_t numChildren(HypernodeID u) const {
    return _tree[u].num_children;
  }

  size_t childCapacity(HypernodeID u) const {
    return _tree[u].capacity;
  }

  // Snapshot from the last reset(). Moves only change the tree structure.
  HypernodeWeight subtreeWeight(HypernodeID u) const {
    return _tree[u].subtree_weight;
  }

  // Child order may change on removal. Do not mutate the tree during traversal.
  template<typename F>
  void forEachChild(HypernodeID u, F&& visit) const {
    const size_t count = numChildren(u);
    const size_t capacity = childCapacity(u);
    const size_t end = _tree[u].offset + std::min(count, capacity);

    for (size_t i = _tree[u].offset; i < end; ++i) {
      visit(_children[i]);
    }

    if (count > capacity) {
      for (HypernodeID v : _overflow.at(u)) visit(v);
    }
  }

  bool canMoveVertex(const PartitionedHypergraph&, HypernodeID u) const {
    return u < size() && parent(u) != kInvalidHypernode && numChildren(u) == 0;
  }

  // Reattach a leaf to an adjacent vertex in the destination block. Return
  // its old parent if the removal made that vertex a leaf.
  HypernodeID moveVertex(const PartitionedHypergraph& phg, HypernodeID u,
                         PartitionID to, HypernodeID node_to);

 private:
  struct TreeNode {
    // Absolute segment location stays fixed even if the vertex changes blocks.
    size_t offset = 0;
    size_t capacity = 0;
    HypernodeID parent = kInvalidHypernode;
    HypernodeID num_children = 0;
    // Index in the parent's logical list: CSR segment followed by overflow.
    HypernodeID position = kInvalidHypernode;
    HypernodeWeight subtree_weight = 0;
  };

  void attachChild(HypernodeID p, HypernodeID u);
  void detachChild(HypernodeID u);

  size_t _extra_slots;
  vec<TreeNode> _tree;
  vec<HypernodeID> _children;
  std::unordered_map<HypernodeID, vec<HypernodeID>> _overflow;
};

}  // namespace mt_kahypar::parallel_connectivity
