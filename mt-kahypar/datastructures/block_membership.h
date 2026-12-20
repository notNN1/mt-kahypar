#pragma once

#include <memory>
#include <mutex>

#include "mt-kahypar/datastructures/hypergraph_common.h"
#include "mt-kahypar/parallel/atomic_wrapper.h"
#include "mt-kahypar/parallel/stl/scalable_vector.h"

namespace mt_kahypar::ds {

// Materialized on first use. Readers must finish before the next update phase.
// Different vertices may be updated concurrently, including in the same block.
class BlockMembership {
  struct Index {
    Index(HypernodeID n, PartitionID k) : blocks(k), position(n), locks(k) { }

    void append(HypernodeID u, PartitionID b) {
      position[u] = blocks[b].size();
      blocks[b].push_back(u);
    }

    vec<vec<HypernodeID>> blocks;
    vec<HypernodeID> position;
    vec<SpinLock> locks;
  };

 public:
  template<typename Partitioned>
  const vec<vec<HypernodeID>>& get(const Partitioned& phg) const {
    std::lock_guard<SpinLock> guard(_build_lock);
    if (!_index) {
      auto index = std::make_unique<Index>(phg.initialNumNodes(), phg.k());
      for (const HypernodeID u : phg.nodes()) {
        const PartitionID b = phg.partID(u);
        if (b != kInvalidPartition) index->append(u, b);
      }
      _index = std::move(index);
    }
    return _index->blocks;
  }

  void reset() { _index.reset(); }
  bool active() const { return bool(_index); }

  void add(HypernodeID u, PartitionID b) {
    std::lock_guard<SpinLock> guard(_index->locks[b]);
    _index->append(u, b);
  }

  void remove(HypernodeID u, PartitionID b) {
    std::lock_guard<SpinLock> guard(_index->locks[b]);
    auto& nodes = _index->blocks[b];
    const HypernodeID pos = _index->position[u];
    ASSERT(pos < nodes.size() && nodes[pos] == u);
    nodes[pos] = nodes.back();
    _index->position[nodes[pos]] = pos;
    nodes.pop_back();
  }

  void move(HypernodeID u, PartitionID from, PartitionID to) {
    // No reader can observe the intermediate state. Hold only one lock at a time.
    if (_index) {
      remove(u, from);
      add(u, to);
    }
  }

 private:
  mutable SpinLock _build_lock;
  mutable std::unique_ptr<Index> _index;
};

}  // namespace mt_kahypar::ds
