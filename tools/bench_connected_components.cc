// Build BenchConnectedComponents in Release mode. For example, from the repo root:
// release/tools/BenchConnectedComponents tests/instances/ibm01.hgr tests/instances/ibm01.hgr.part8 8
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <tbb/global_control.h>

#include "mt-kahypar/definitions.h"
#include "mt-kahypar/io/hypergraph_io.h"
#include "mt-kahypar/partition/parallel_connectivity/connected_components/compute_components_parallel.h"

namespace mt_kahypar {
namespace {
using Components = vec<connected_components::ConnectedComponent>;

vec<vec<HypernodeID>> canonical(Components components) {
  vec<vec<HypernodeID>> result;
  for (auto& component : components) {
    std::sort(component.nodes.begin(), component.nodes.end());
    result.push_back(std::move(component.nodes));
  }
  std::sort(result.begin(), result.end());
  return result;
}

auto canonical(const vec<Components>& blocks) {
  vec<vec<vec<HypernodeID>>> result;
  for (const auto& block : blocks) result.push_back(canonical(block));
  return result;
}

template<class Result, class Sequential, class Parallel>
void benchmark(const char* scope, Sequential sequential, Parallel concurrent) {
  Result reference, actual;
  for (const int limit : {1, 2, 4, 8, 12, 16}) {
    tbb::global_control control(tbb::global_control::max_allowed_parallelism, limit);
    auto timed = [](auto& compute, Result& output) {
      using Clock = std::chrono::steady_clock;
      const auto start = Clock::now();
      compute(output);
      return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    };
    constexpr int repetitions = 21;
    std::vector<double> seq(repetitions), par(repetitions);
    for (int i = 0; i < 3; ++i) {
      sequential(reference);
      concurrent(actual);
    }
    // Alternate execution order and keep validation outside the timed region.
    for (int i = 0; i < repetitions; ++i) {
      if (i % 2 == 0) {
        seq[i] = timed(sequential, reference);
        par[i] = timed(concurrent, actual);
      } else {
        par[i] = timed(concurrent, actual);
        seq[i] = timed(sequential, reference);
      }
    }
    if (canonical(reference) != canonical(actual)) {
      throw std::runtime_error("Component membership differs from sequential BFS");
    }
    std::sort(seq.begin(), seq.end());
    std::sort(par.begin(), par.end());
    const double a = seq[repetitions / 2], b = par[repetitions / 2];
    std::cout << scope << ',' << limit << ',' << a << ',' << b << ',' << a / b << '\n';
  }
}
}  // namespace
}  // namespace mt_kahypar

int main(int argc, char** argv) {
  using namespace mt_kahypar;
  if (argc != 4) {
    std::cerr << "Usage: BenchConnectedComponents input.hgr partition_file k\n";
    return 1;
  }
  const PartitionID k = std::stoi(argv[3]);
  if (k <= 0) throw std::invalid_argument("Expected a positive block count");
  HypernodeID n = 0;
  HyperedgeID m = 0, removed = 0;
  io::HyperedgeVector edges;
  vec<HyperedgeWeight> edge_weights;
  vec<HypernodeWeight> node_weights;
  io::readHypergraphFile(argv[1], m, n, removed, edges, edge_weights, node_weights, false, false);
  auto hg = ds::StaticHypergraphFactory::construct(n, m, edges, nullptr, nullptr, true);
  StaticPartitionedHypergraph phg(k, hg);
  std::ifstream partition(argv[2]);
  for (HypernodeID u : phg.nodes()) {
    PartitionID block;
    if (!(partition >> block) || block < 0 || block >= k) {
      throw std::invalid_argument("Missing or invalid partition assignment");
    }
    phg.setOnlyNodePart(u, block);
  }
  Context context(false);
  std::cout << "scope,thread_limit,sequential_ms,parallel_ms,speedup\n";
  benchmark<vec<Components>>("block",
    [&](auto& out) { connected_components::compute_components_per_block(phg, context, out); },
    [&](auto& out) { parallel_connectivity::compute_components_per_block(phg, context, out); });
  benchmark<Components>("global",
    [&](auto& out) { connected_components::compute_components(phg, context, out); },
    [&](auto& out) { parallel_connectivity::compute_components(phg, context, out); });
}
