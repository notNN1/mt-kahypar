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

#include "mt-kahypar/datastructures/hypergraph_common.h"
#include "mt-kahypar/parallel/stl/scalable_vector.h"

namespace mt_kahypar::parallel_connectivity {

// One rooted tree per connected component of each block. Keep topology and
// assignments fixed during reset(). Serialize moves and rebuilds on this object.
template<typename PartitionedHypergraph>
class BFSSpanningTreeConnectivity {
 public:
  void reset(const PartitionedHypergraph& phg);

  size_t size() const { 
    return _parent.size(); 
  }

  HypernodeID parent(HypernodeID u) const { 
    return _parent[u]; 
  }

  size_t numChildren(HypernodeID u) const { 
    return _children[u]; 
  }

  bool canMoveVertex(
    const PartitionedHypergraph&, 
    HypernodeID u
  ) const {
    return u < size() && _parent[u] != kInvalidHypernode && _children[u] == 0;
  }

  // Reattach a leaf to an adjacent vertex in the destination block. Return
  // its old parent if the removal made that vertex a leaf.
  HypernodeID moveVertex(
    const PartitionedHypergraph& phg, 
    HypernodeID u,
    PartitionID to, 
    HypernodeID node_to
  );

 private:
  vec<HypernodeID> _parent;
  vec<HypernodeID> _children;
};

}  // namespace mt_kahypar::parallel_connectivity
