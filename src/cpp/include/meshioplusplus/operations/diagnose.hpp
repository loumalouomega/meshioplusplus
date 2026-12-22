//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//
#pragma once

/**
 * @file operations/diagnose.hpp
 * @brief What is wrong with a mesh, in one read-only report: the defects of its
 * surface and of its volume cells, its quality, and whether meshio++ can repair
 * it.
 *
 * ### What is examined
 *
 * The 2-D cells as they are stored: quads and polygons are not triangulated,
 * nothing is welded, higher-order cells count by their corners. The soup an STL
 * reader returns is therefore reported as what it is, a set of loose triangles
 * with coincident points. The volume cells are examined on their own, so a mixed
 * mesh gets both sections; a section with no cells is absent.
 *
 * ### Tolerance
 *
 * One length: `mTolerance` times the diagonal of the box of the points cells
 * use, or `mTolerance` itself when `mRelative` is false. Points no farther apart
 * are duplicates (keep-first, the rule `clean` welds by), a cell no thicker has
 * zero area or volume, and a point no farther from an edge or face lies on it.
 *
 * ### Reused checks
 *
 * T-junctions, hanging nodes and non-conforming faces are `check_conformity`'s,
 * self-intersections `find_intersections`' (exact, no tolerance) and the quality
 * summary `compute_quality`'s, so each has one definition.
 *
 * ### Verdict
 *
 * `clean` when no defect was found, `repairable` when a meshio++ operation fixes
 * each kind that was, else `defective`. Unreferenced and duplicate points, needles
 * and caps are reported but are no defect by themselves. A check that was skipped or turned off
 * counts for nothing, and is listed in `mSkipped`.
 *
 * Deterministic: identical across mesh backends, parallel backends and thread
 * counts. The mesh is not changed.
 *
 * @see doc/diagnose.md
 */

// System includes
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/quality.hpp"

namespace meshioplusplus {

/// Options for `diagnose`.
struct DiagnoseOptions {
    /// The length below which two things coincide; see the file comment.
    double mTolerance = 1e-9;
    /// `mTolerance` is a fraction of the bounding-box diagonal.
    bool mRelative = true;
    /// Count self-intersections: the most expensive check.
    bool mCheckIntersections = true;
    /// Add `compute_quality`'s summary.
    bool mQuality = true;
    /// A triangle whose shortest edge is below this fraction of its longest is a needle.
    double mNeedleRatio = 0.01;
    /// A triangle that is no needle and has an angle above this, in degrees, is a cap.
    double mCapAngle = 177.0;
    /// Keep at most this many entries per list; the counts cover everything.
    std::int64_t mMaxListed = 100;
};

/// The verdict on a mesh; see the file comment.
enum class DiagnoseVerdict : std::int32_t {
    Clean = 0,
    Repairable = 1,
    Defective = 2,
};

/// The 2-D cells of the mesh.
struct DiagnoseSurface {
    std::int64_t mNumPoints = 0;              ///< every point of the mesh
    std::int64_t mNumCells = 0;               ///< every 2-D cell
    std::int64_t mNumUnreferencedPoints = 0;  ///< used by no cell of any dimension
    std::int64_t mNumDuplicatePoints = 0;     ///< within the tolerance of an earlier point
    std::int64_t mNumDegenerateCells = 0;     ///< naming a point twice
    std::int64_t mNumZeroAreaCells = 0;       ///< of the others, no thicker than the tolerance
    std::int64_t mNumNeedles = 0;             ///< of the other triangles, see `mNeedleRatio`
    std::int64_t mNumCaps = 0;                ///< of the other triangles, see `mCapAngle`
    std::int64_t mNumDuplicateCells = 0;      ///< on the points of an earlier cell of the block
    std::int64_t mNumEdges = 0;
    std::int64_t mNumBoundaryEdges = 0;  ///< used by one cell
    std::int64_t mNumBoundaryLoops = 0;
    std::vector<std::int64_t> mBoundaryLoopLengths;  ///< in edges, longest first, capped
    std::int64_t mNumNonManifoldEdges = 0;           ///< used by three or more cells
    std::int64_t mNumNonManifoldVertices = 0;        ///< whose cells form several fans
    std::int64_t mNumInconsistentEdges = 0;          ///< both cells walk the edge the same way
    std::int64_t mNumComponents = 0;                 ///< cells joined over manifold edges
    std::vector<std::int64_t> mComponentSizes;       ///< in cells, largest first, capped
    std::int64_t mNumUnorientableComponents = 0;     ///< e.g. a Moebius strip
    std::int64_t mEulerCharacteristic = 0;           ///< V - E + F
    /// Summed over the components; absent unless all are closed, manifold and orientable.
    std::optional<std::int64_t> mGenus;
    bool mIsManifold = false;    ///< no non-manifold edge or vertex
    bool mIsOriented = false;    ///< no inconsistent edge
    bool mIsWatertight = false;  ///< every edge has two cells, walking it opposite ways
    /// Of the closed, consistently wound components together; absent without one.
    std::optional<double> mSignedVolume;
    /// Closed components facing inward, or outward when they bound a cavity
    /// (inside an odd number of others).
    std::int64_t mNumInsideOutComponents = 0;
    std::optional<std::int64_t> mNumSelfIntersectingPairs;  ///< absent when not checked
    std::int64_t mNumTJunctions = 0;  ///< points inside an edge of a cell that does not use them
};

/// A number per cell type, in the order the types first appear in the mesh.
template <class T>
using DiagnoseByType = std::vector<std::pair<std::string, T>>;

/// The volume cells of the mesh.
struct DiagnoseVolume {
    std::int64_t mNumCells = 0;  ///< every volume cell
    /// Cells of negative volume; for a polyhedron, whose faces do not close.
    DiagnoseByType<std::int64_t> mNumInvertedCells;
    /// Cells with corners of both signs: tangled, not merely mirrored.
    std::int64_t mNumTangledCells = 0;
    std::int64_t mNumZeroVolumeCells = 0;  ///< no thicker than the tolerance
    /// Faces of three or more cells, and pairs that overlap without matching.
    std::int64_t mNumNonConformingFaces = 0;
    std::int64_t mNumUnweldedFaces = 0;  ///< pairs on coincident points with different ids
    std::int64_t mNumHangingNodes = 0;   ///< points on a face of a cell that does not use them
    /// The least over each type's corners; absent for a type without corner frames.
    DiagnoseByType<std::optional<double>> mMinScaledJacobian;
};

/// The offenders of one kind: rows of cell, point or (edge, pair) two ids.
struct DiagnoseExamples {
    std::string mName;
    std::int64_t mWidth = 1;         ///< ids per entry: 1, or 2 for edges and pairs
    std::vector<std::int64_t> mIds;  ///< the entries, ascending, concatenated and capped
};

/// A check that did not run, or cells it passed over.
struct DiagnoseSkipped {
    std::string mWhat;
    std::string mReason;
};

/// The report.
struct DiagnoseReport {
    std::optional<DiagnoseSurface> mSurface;
    std::optional<DiagnoseVolume> mVolume;
    /// The summary only: `mCellArrays` is empty.
    std::optional<QualityReport> mQuality;
    DiagnoseVerdict mVerdict = DiagnoseVerdict::Clean;
    /// One entry per kind, always all of them, in a fixed order. Cells by their
    /// global (block-major) id.
    std::vector<DiagnoseExamples> mExamples;
    std::vector<DiagnoseSkipped> mSkipped;
    std::vector<std::string> mWarnings;
};

/**
 * @brief Report the defects of @p rMesh.
 * @throws std::invalid_argument on an option out of range, a cell naming a point
 *         the mesh does not have, or a non-finite coordinate.
 */
MESHIOPLUSPLUS_API DiagnoseReport diagnose(const Mesh& rMesh, const DiagnoseOptions& rOptions = {});

/// `"clean"`, `"repairable"` or `"defective"`.
MESHIOPLUSPLUS_API const char* diagnose_verdict_name(DiagnoseVerdict Verdict);

/**
 * @brief The report as JSON, the one text every binding and both command lines
 * return: snake_case keys in a fixed order, `null` for what is absent.
 * @param Indent spaces per level; 0 writes one line.
 */
MESHIOPLUSPLUS_API std::string diagnose_report_json(const DiagnoseReport& rReport, int Indent = 4);

/**
 * @brief The report as text for a terminal: the verdict, then the counts that are
 * not zero under the keys the JSON has, what was skipped and the warnings.
 */
MESHIOPLUSPLUS_API std::string diagnose_summary(const DiagnoseReport& rReport);

/**
 * @brief The gate: which of the counts named by @p rKeys are not zero.
 * @param rKeys JSON keys of defect counts, e.g. `num_boundary_edges`; a count per
 *        type is summed. Empty asks for the verdict: `{"verdict"}` unless clean.
 * @return the failing keys, in the given order. A key of an absent section
 *         passes.
 * @throws std::invalid_argument on an unknown key, or one whose check did not run.
 */
MESHIOPLUSPLUS_API std::vector<std::string> diagnose_failures(
    const DiagnoseReport& rReport, const std::vector<std::string>& rKeys = {});

}  // namespace meshioplusplus
