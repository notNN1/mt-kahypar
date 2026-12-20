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

#include "mt-kahypar/datastructures/bitset.h"
#include "mt-kahypar/partition/connected_components/compute_components.h"

namespace mt_kahypar {
namespace parallel_connectivity {

using connected_components::ConnectedComponent;

// The topology and partition assignments must remain fixed until these calls return.
// Output replaces the previous result. Component/node order need not match BFS order.

// One traversal task per block. Unassigned vertices are excluded.
template<typename PartitionedHypergraph>
void compute_components_per_block(const PartitionedHypergraph& phg,
                                  const Context& context,
                                  vec<vec<ConnectedComponent>>& result);

// Components of the entire hypergraph, including connections across blocks and
// unassigned vertices. Hyperedges are processed concurrently.
template<typename PartitionedHypergraph>
void compute_components(const PartitionedHypergraph& phg,
                        const Context& context,
                        vec<ConnectedComponent>& result);

}  // namespace parallel_connectivity
}  // namespace mt_kahypar
