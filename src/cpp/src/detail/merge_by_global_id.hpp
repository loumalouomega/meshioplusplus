// SPDX-License-Identifier: MIT
#pragma once

/**
 * @file detail/merge_by_global_id.hpp
 * @brief Core-private: the pieces of a decomposed file merged into one mesh by
 *        their global ids (roadmap 2.3.8.1), the way Nemesis families are read.
 *
 * A piece's node `i` is global node `global:node_id[i]` (`i + 1` when the piece
 * carries no such array, the identity a file without a number map means) and its
 * cell `c` (block-major) global cell `global:cell_id[c]` (`c + 1` likewise). The
 * merged mesh has:
 *
 * - one point per distinct global node id, in ascending id order, its
 *   coordinates and point data taken from the first piece that has it;
 * - its cells grouped by (cell type, the first cell region holding the block's
 *   first cell), groups in order of first appearance over the pieces, each
 *   group's cells in ascending global cell id, a cell two pieces share kept
 *   once (the first piece's);
 * - `global:node_id` and `global:cell_id` when they are not the identity
 *   `1..n`, and `partition:part`, the piece each cell came from;
 * - the point and cell data every piece carries (same dtype and row shape),
 *   others dropped with a warning naming them; the first piece's field data;
 * - every region of every piece, remapped and unioned by (kind, name, dim, tag).
 *
 * Twin of `meshioplusplus/_merge_by_global_id.py`.
 */

#include <vector>

#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus::detail {

/// Merge @p rPieces by their global ids; @p pWho prefixes warnings (`"Exodus"`).
Mesh merge_by_global_id(const std::vector<Mesh>& rPieces, const char* pWho);

}  // namespace meshioplusplus::detail
