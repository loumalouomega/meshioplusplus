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
 * @file brep.hpp
 * @brief `BrepInfo`: a NURBS boundary representation -- trimmed NURBS faces,
 * their trimming loops, edges and vertices -- kept beside the `Mesh` a reader
 * sampled it into (the `NurbsInfo`/`MdpaInfo` side-channel pattern).
 *
 * A `Mesh` holds linear and Lagrange polytopes only, so a reader of a B-rep
 * file samples it: Kratos CAD JSON (`formats/cad_json.hpp`, the IGA geometry
 * of Kratos Multiphysics) evaluates every knot span of every face, and STEP
 * and IGES (`formats/step.hpp`, `formats/iges.hpp`, through the optional
 * OpenCASCADE backend) are triangulated at a tolerance. The overloads that
 * take a `BrepInfo` also return the exact geometry the sampling drops; the
 * CAD JSON writer writes it back, so a CAD JSON file read and written keeps
 * every face, loop, edge and vertex. The shared registry passes none.
 *
 * Every patch is a `NurbsPatch` of parametric dimension 2 with its knot
 * vectors in the full form (`n + p + 1` knots); a file that writes them in
 * Kratos's reduced form (`n + p - 1`, without the outer knots) sets
 * `mReducedKnots` so the writer can restore it. Weights are carried as the
 * file writes them; a face or curve whose `mRational` is false is evaluated
 * as a polynomial B-spline whatever they are (as Kratos does).
 *
 * The members a format has that meshio++ does not model are kept, per object,
 * in `mExtra` as compact JSON object text (`{}` or empty for none), and
 * written back. Every index is 0-based. See doc/formats/cad_json.md.
 */

// System includes
#include <cstdint>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/ndarray.hpp"
#include "meshioplusplus/nurbs.hpp"

namespace meshioplusplus {

/// A NURBS curve: a 3-D edge curve or a trimming curve in a face's (u, v).
struct MESHIOPLUSPLUS_API BrepCurve {
    /// Polynomial degree.
    std::int32_t mDegree = 1;
    /// Full knot vector (`n + degree + 1` knots).
    std::vector<double> mKnots;
    /// Whether the file wrote the reduced form (without the two outer knots).
    bool mReducedKnots = false;
    /// Whether the curve is rational (weights used).
    bool mRational = false;
    /// Float64 `(n, 3)`: control points; a trimming curve's are `(u, v, 0)`.
    NDArray mControlPoints{DType::Float64, {0, 3}};
    /// Float64 `(n)`: the weights as written.
    NDArray mWeights{DType::Float64, {0}};
    /// Int64 `(n)`: the control points' ids (Kratos node ids); empty when the
    /// file gives none.
    NDArray mIds{DType::Int64, {0}};
    /// The active parameter range `[t0, t1]`, or empty for none.
    std::vector<double> mActiveRange;
    /// Members not modelled, as compact JSON object text.
    std::string mExtra;
};

/// One trimming curve of a loop (or an embedded edge of a face).
struct MESHIOPLUSPLUS_API BrepTrim {
    /// The trim index the edges refer to; -1 when the file gives none.
    std::int64_t mTrimIndex = -1;
    /// Whether the loop runs along the curve's direction (`curve_direction`).
    bool mDirection = true;
    /// The curve in the face's parameter space.
    BrepCurve mCurve;
    std::string mExtra;
};

/// A boundary loop of a face.
struct MESHIOPLUSPLUS_API BrepLoop {
    /// `"outer"` or `"inner"`.
    std::string mType = "outer";
    std::vector<BrepTrim> mTrims;
    std::string mExtra;
};

/// A reference from an edge or vertex to the face (and trim) it lies on.
struct MESHIOPLUSPLUS_API BrepRef {
    /// The referenced entity's id; -1 when it is named instead.
    std::int64_t mId = -1;
    /// The referenced entity's name (`brep_name`), or empty.
    std::string mName;
    /// The trim index on that face; -1 when absent.
    std::int64_t mTrimIndex = -1;
    /// `relative_direction`: 1 true, 0 false, -1 absent.
    std::int32_t mRelativeDirection = -1;
    /// A vertex's parametric position on the face, or empty.
    std::vector<double> mLocalCoordinates;
    std::string mExtra;
};

/// A trimmed NURBS face.
struct MESHIOPLUSPLUS_API BrepFace {
    /// `brep_id`; -1 when the face is named instead.
    std::int64_t mId = -1;
    /// `brep_name`, or empty.
    std::string mName;
    /// Its surface: an index into `BrepInfo::mPatches`.
    std::int64_t mPatch = -1;
    bool mSwappedNormal = false;
    /// Whether the surface is trimmed by `mLoops` (`is_trimmed`).
    bool mTrimmed = false;
    bool mRational = false;
    bool mReducedKnots = false;
    /// Int64 `(n)`: the surface's control-point ids, or empty.
    NDArray mControlPointIds{DType::Int64, {0}};
    std::vector<BrepLoop> mLoops;
    /// Curves embedded in the face (`embedded_edges`).
    std::vector<BrepTrim> mEmbeddedEdges;
    /// The surface object's members not modelled.
    std::string mSurfaceExtra;
    std::string mExtra;
};

/// An edge: an optional 3-D curve and the trims it is (its topology).
struct MESHIOPLUSPLUS_API BrepEdge {
    std::int64_t mId = -1;
    std::string mName;
    bool mHasCurve = false;
    /// The `3d_curve`, when `mHasCurve`.
    BrepCurve mCurve;
    std::vector<BrepRef> mTopology;
    std::string mExtra;
};

/// A vertex: the points on faces or edges it is.
struct MESHIOPLUSPLUS_API BrepVertex {
    std::int64_t mId = -1;
    std::string mName;
    std::vector<BrepRef> mTopology;
    std::string mExtra;
};

/// One `breps` entry: indices into `BrepInfo`'s face, edge and vertex lists.
struct MESHIOPLUSPLUS_API Brep {
    std::int64_t mId = -1;
    std::string mName;
    std::vector<std::int64_t> mFaces;
    std::vector<std::int64_t> mEdges;
    std::vector<std::int64_t> mVertices;
    std::string mExtra;
};

/**
 * @brief A B-rep's faces in all and by type, as `fit_cad` reports them
 * (`FitCadResult::mCounts`) and the native STEP writer returns them: one
 * spelling for both. Since ABI 42.
 */
struct BrepFaceCounts {
    /// B-rep faces in all, and by type.
    std::int64_t mNumFaces = 0;
    std::int64_t mNumPlane = 0;
    std::int64_t mNumSphere = 0;
    std::int64_t mNumCylinder = 0;
    std::int64_t mNumCone = 0;
    std::int64_t mNumTorus = 0;
    /// Planar facet faces (coplanar groups of skin facets).
    std::int64_t mNumFacetedFaces = 0;
    /// Patches in the skin (rows of the fit table).
    std::int64_t mNumPatches = 0;
    /// Accepted patches demoted to facets by the checks: the features dropped.
    std::int64_t mNumDemoted = 0;
};

/**
 * @brief The B-rep a sampled mesh came from. Empty (`mFaces`, `mEdges` and
 * `mVertices` empty) for a mesh that has none.
 *
 * The sampled mesh links its cells back through cell data: `cad:kind` (0 a
 * face cell, 1 an edge cell), `cad:index` (into `mFaces` or `mEdges`),
 * `cad:id` (that entity's id), `cad:span` (the knot span per direction,
 * counted over the spans of nonzero length, -1 for none) and `cad:trimmed`
 * (1 for a cell the trimming crossed).
 */
struct MESHIOPLUSPLUS_API BrepInfo {
    /// The face surfaces.
    std::vector<NurbsPatch> mPatches;
    std::vector<Brep> mBreps;
    std::vector<BrepFace> mFaces;
    std::vector<BrepEdge> mEdges;
    std::vector<BrepVertex> mVertices;
    /// The file's top-level members besides `breps` (Kratos: `tolerances`,
    /// `version_number`), as compact JSON object text.
    std::string mExtra;
};

/// Which geometry of a STEP file is read (`CadReadOptions::mGeometry`).
enum class CadGeometry : std::int32_t {
    /// The B-rep through the CAD kernel; the triangles an AP242 file stores when
    /// it holds no B-rep, or the build has no kernel.
    Auto = 0,
    /// The B-rep, which needs a CAD kernel.
    Brep = 1,
    /// The stored triangles, which need none.
    Tessellated = 2,
};

/// The geometry named `"auto"`, `"brep"` or `"tessellated"`.
/// @throws std::invalid_argument on any other name.
MESHIOPLUSPLUS_API CadGeometry cad_geometry_from_name(const std::string& rName);

/// How a STEP or IGES B-rep is triangulated (`read_step`, `read_iges`).
struct CadReadOptions {
    /// The chordal deflection, as a length; at most 0 takes 1e-3 of the
    /// bounding-box diagonal.
    double mDeflection = 0.0;
    /// The angular deflection, in radians.
    double mAngularDeflection = 0.5;
    /// Heal the shape before it is extracted: `ShapeFix_Shape`, then sewing
    /// (`BRepBuilderAPI_Sewing`) at `mSewTolerance`. What it did is reported as
    /// the `heal` member of `BrepInfo::mExtra`.
    bool mHeal = false;
    /// The sewing tolerance, as a length. At most 0 takes 1e-5 of the
    /// bounding-box diagonal (raised to the shape's own largest tolerance, at
    /// most 1e-3 of the diagonal) when `mHeal` is set; a positive value sews
    /// even without `mHeal`.
    double mSewTolerance = 0.0;
    /// STEP only: the B-rep, or the triangles the file stores.
    CadGeometry mGeometry = CadGeometry::Auto;
};

/// Whether this build reads STEP and IGES (it carries the OpenCASCADE backend,
/// `-DMESHIOPLUSPLUS_WITH_OCCT=ON`).
MESHIOPLUSPLUS_API bool cad_read_has_occt() noexcept;

}  // namespace meshioplusplus
