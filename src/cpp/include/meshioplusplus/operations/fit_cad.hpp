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
 * @file operations/fit_cad.hpp
 * @brief Turn the fitted patches of a closed triangle skin into a CAD solid --
 * plane, sphere, cylinder, cone and torus faces trimmed by the patch
 * boundaries, sewn, checked and optionally written as STEP -- through the
 * optional OpenCASCADE backend, or, without it, through the kernel-free
 * native backend.
 *
 * The last step of the skin-to-CAD chain `segment` -> `fit_primitives` ->
 * `fit_cad`. The input is the closed, consistently wound skin those two
 * annotated: `segment:patch` per cell and the `fit:patch_*` field data.
 * Without `segment:patch`, `segment` runs first with `SegmentMethod::Primitive`
 * (so a fillet comes apart from the planes it is tangent to) and
 * `fit_primitives` at the same absolute tolerance, `1e-3` of the
 * bounding-box diagonal; with the patches but without the fit table,
 * `fit_primitives` runs with its default options (a curvature test or a
 * tolerance of your own means running them yourself).
 *
 * ### How the solid is built
 *
 *  - **Patches.** A patch whose fit was accepted, and whose type is in
 *    `mTypes`, becomes one analytic face on its fitted surface. A patch no
 *    primitive explains becomes, with `mFreeform`, a B-spline face (roadmap
 *    6.3.2, below). Every other surface cell (a patch neither explains, a
 *    type left out, a cell with no patch) becomes planar faces: each group of
 *    edge-connected coplanar facets one face, its holes inner loops.
 *  - **Freeform faces.** The patch is flattened over its best-fit plane, or,
 *    when that folds it, unrolled around the axis its normals are most
 *    perpendicular to (a cylinder of the circle its points fit). A patch both
 *    fold is, with `mFreeformSplit`, split into pieces one of them does
 *    parametrise -- halved at the area-weighted median of `n . e`, `e` the
 *    direction its normals spread along most, up to four times -- and each
 *    piece becomes its own freeform face under a new patch label, numbered
 *    after the largest existing one; a piece under 16 triangles, or still
 *    folding, is left to facets. With `mFreeformGeneral`, a patch that
 *    flattens but that no single B-spline follows within the tolerance (a
 *    large organic surface, say a topology-optimised part's) is likewise
 *    halved across its longest extent, each half tried in turn, up to nine
 *    times: a tile under 24 triangles, or still unfitted at the last halving,
 *    stays facets. Its
 *    offset from that plane or cylinder is
 *    resampled on a grid (inside the patch by interpolation over its facets,
 *    outside it from the nearest boundary point), approximated by a C2
 *    B-spline of degree `mFreeformDegree` (`GeomAPI_PointsToBSplineSurface`)
 *    and kept once every patch vertex lies within the tolerance of it, the
 *    grid doubling up to `mFreeformMaxControl` points per direction. The
 *    face is then trimmed, sewn and checked like an analytic one.
 *  - **Fillets and threads** (roadmap 6.3.1). Before the freeform fit, a
 *    patch between two analytic faces is tried as a rolling-ball fillet
 *    (`mFillets`; a pipe of one radius, else a radius varying along it), and
 *    a patch as a helical thread face (`mThreads`; about a neighbouring
 *    cylinder's or cone's axis, else the screw the patch fits, with any
 *    profile). After it, a freeform patch between two fitted faces, one of
 *    them freeform, is tried as a rolling-ball blend.
 *  - **Chamfers, conic blends, tapered and variable-pitch threads, vertex
 *    blends** (roadmap 6.3, v17.2.0). A patch between two analytic faces that
 *    no rolling ball or thread explains is tried as a blend whose
 *    cross-section, in the plane normal to its rail on the first face, is a
 *    straight chord (a chamfer, `fit_cad:type` 10) or a conic arc tangent to
 *    both faces (a conic blend, type 7); a thread flank whose straight-flank
 *    or profile fit fails is refitted with a pitch that varies linearly along
 *    it and, for a profile, cut on a taper -- a flank beside a cone is
 *    reported tapered. Last, a patch that is one closed loop around three or
 *    more fitted neighbours (a corner where blends meet, a setback) is tried
 *    as a vertex blend (type 9): a plate surface through its vertices,
 *    tangent to every neighbour along the loop. These run only where the
 *    earlier fits failed, so a skin they do not concern builds the same
 *    solid as before. The first three ride on `mFillets` and `mThreads`, the
 *    vertex blend on `mFillets`.
 *  - **Edges.** Where two patches meet, the mesh edges between them form
 *    chains from one junction (a point three or more patches meet at) to the
 *    next; a closed chain is split in two. A chain between two analytic faces
 *    is, when `mExactEdges` is set, the branch of the two surfaces'
 *    intersection that lies within the tolerance of the chain, and otherwise
 *    a B-spline through the chain, smoothed and moved onto both surfaces,
 *    kept only within the tolerance of both. A chain beside a facet keeps the
 *    mesh's straight edges. Junctions between analytic faces
 *    only are moved onto those surfaces.
 *  - **Solid.** Each face gets parameter-space curves continuous around its
 *    loops (a boundary along a cylinder's seam or a torus's equator would
 *    otherwise fall apart); OpenCASCADE adds the seams, repairs and sews the
 *    faces and closes each shell into one solid per edge-connected piece of
 *    the skin. A patch with no boundary (a whole sphere or torus) is its
 *    surface's natural face.
 *  - **Checks, and demotion.** A face that the B-rep check rejects, or that
 *    lies further than the tolerance from the skin (or leaves part of its
 *    patch further than that from the solid), is not kept: its patch is
 *    demoted to facets and the solid is rebuilt. A failure is blamed on the
 *    faces the B-rep check names, or that a free edge after sewing touches,
 *    never on every patch at once; past `mMaxDemotionRounds` rounds each
 *    round demotes those patches and their neighbours, so the loop ends with
 *    the patches nothing blames still analytic. A face's distance allowance
 *    is the tolerance or, when larger, the skin's own chordal sag over its
 *    patch. So a feature the fitter cannot explain comes back faceted, never
 *    silently wrong.
 *  - **Merging.** With `mMergeFaces`, faces on one surface are merged and
 *    collinear edges joined (`ShapeUpgrade_UnifySameDomain`), kept only when
 *    the solid stays valid with the same volume, so the faceted remainder
 *    comes out as polygons rather than triangles.
 *
 * ### Output
 *
 * The solid re-meshed by OpenCASCADE at `mMeshDeflection`, as one `triangle`
 * block (points shared between faces are welded), with cell data
 * `fit_cad:face` (Int64, the B-rep face), `fit_cad:type` (Int64, the face's
 * type: 0 a facet, 1 plane, 2 sphere, 3 cylinder, 4 cone, 5 torus, as
 * `fit:type`, 6 a freeform B-spline, 7 a rolling-ball fillet, blend or conic
 * blend, 8 a helical thread face, 9 a vertex blend, 10 a chamfer) and
 * `fit_cad:patch` (Int64, the
 * `segment:patch` label it was built from, -1 for a facet of a cell with no
 * patch), the report below, and the solid as NURBS in `mBrep` (face `i` of
 * `fit_cad:face` is its face `i`, id `i + 1`), which `write_cad_json` writes
 * as Kratos CAD JSON.
 * With a non-empty path, the solid is also written as AP214 STEP in
 * millimetres, with the header timestamp pinned so the bytes are
 * reproducible.
 *
 * The OpenCASCADE backend is built only with `-DMESHIOPLUSPLUS_WITH_OCCT=ON`
 * (OpenCASCADE 7.6 or later, LGPL-2.1 with the OCCT exception, linked
 * dynamically); elsewhere `FitCadBackend::Occt` throws `Unsupported` naming
 * that flag, `fit_cad_has_occt` is false, and `Auto` runs the native backend.
 *
 * ### The native backend
 *
 * `FitCadBackend::Native` needs no CAD kernel: every accepted plane, sphere,
 * cylinder, cone and torus patch whose type is in `mTypes` becomes one
 * analytic STEP face, bounded by line, circle and polyline edges, and the
 * rest coplanar polygons -- the kernel-free `step` writer with
 * `StepFaces::Fitted`. A patch whose corners cannot be moved onto its
 * surface within the tolerance is demoted to polygons. There are no
 * freeform, fillet or thread faces and no re-meshing: the returned mesh is
 * the skin itself with the `fit_cad:*` cell data, `mBrep` is empty in the
 * legacy freeform mode (outside it, the solid as trimmed NURBS faces),
 * `mVolume` and `mVolumeRatio` are NaN (`mSkinVolume` is the skin's), and
 * `mValid` is the writer's topological check (a closed shell, every edge
 * used twice in opposite senses).
 *
 * The work is serial, so the output does not depend on the thread count.
 */

// System includes
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"

namespace meshioplusplus {

/// Cell data (Int64) of the re-meshed solid: the B-rep face each triangle lies on.
inline constexpr const char* kFitCadFaceName = "fit_cad:face";
/// Cell data (Int64): the type of that face; 0 a facet, else a `FitPrimitiveType`.
inline constexpr const char* kFitCadTypeName = "fit_cad:type";
/// Cell data (Int64): the `segment:patch` label the face was built from, or -1.
inline constexpr const char* kFitCadPatchName = "fit_cad:patch";
/// Field data, with `FitCadOptions::mFaceDeviation`: per face (`fit_cad:face`
/// order) the largest distance from the face's re-mesh to the skin and from
/// the skin it stands for to the solid, an `(n, 2)` float64 array (v17.11.0).
inline constexpr const char* kFitCadFaceHausdorffName = "fit_cad:face_hausdorff";
/// Field data, with `FitCadOptions::mFaceDeviation`: per face, the root mean
/// square of both sides' distances.
inline constexpr const char* kFitCadFaceRmsName = "fit_cad:face_rms";
/// `fit_cad:type` of a freeform B-spline face.
inline constexpr std::int64_t kFitCadBsplineType = 6;
/// `fit_cad:type` of a rolling-ball fillet or blend face, of constant or
/// varying radius, between analytic or freeform faces.
inline constexpr std::int64_t kFitCadFilletType = 7;
/// `fit_cad:type` of a helical thread face: a straight flank (a ruled
/// helicoid), or a profile of any shape (a rounded root or crest) swept by
/// the thread's screw motion; tapered or of varying pitch since v17.2.0.
inline constexpr std::int64_t kFitCadHelicalType = 8;
/// `fit_cad:type` of a vertex blend: the corner patch where three or more
/// blends meet, a plate surface tangent to its neighbours (v17.2.0).
inline constexpr std::int64_t kFitCadVertexBlendType = 9;
/// `fit_cad:type` of a chamfer: a blend of straight cross-sections, of
/// constant or varying width, that is no plane or cone (v17.2.0).
inline constexpr std::int64_t kFitCadChamferType = 10;
/// `fit_cad:type` of a surface of linear extrusion: a planar profile no line
/// or circle explains, swept along a direction (`mKinematicSurfaces`,
/// unreleased).
inline constexpr std::int64_t kFitCadExtrusionType = 11;
/// `fit_cad:type` of a surface of revolution: a planar profile no line or
/// circle explains, turned about an axis (`mKinematicSurfaces`, unreleased).
inline constexpr std::int64_t kFitCadRevolutionType = 12;
/// Field data outside `FitCadFreeformMode::Legacy`: one row per patch tried
/// as a surface, the columns of `FitCadFaceRecord` in declaration order as
/// float64 (`(n, 13)`, v17.12.0).
inline constexpr const char* kFitCadFaceTableName = "fit_cad:face_table";

/// How `fit_cad` treats the patches no primitive or feature fit explains
/// (v17.12.0). Every mode but `Legacy` implies `mFreeformGeneral`.
enum class FitCadFreeformMode : std::int32_t {
    /// The freeform stages as before the option existed (the default).
    Legacy = 0,
    /// The general freeform fit with the parametrisation ladder, surface
    /// sampling validation and the escalation ladder before demotion.
    Adaptive = 1,
    /// A quad-layout B-spline patch network for every residual region.
    Network = 2,
    /// `Adaptive` first, a network for the regions that still fail.
    Auto = 3,
};

/// The parametrisation a freeform face is fitted over (v17.12.0).
enum class FitCadParameterization : std::int32_t {
    /// Projection, then least-squares conformal maps, then mean-value
    /// coordinates, then a split.
    Auto = 0,
    /// The best-fit plane or the unrolled cylinder only.
    Projection = 1,
    /// Least-squares conformal maps only (Lévy et al. 2002).
    Lscm = 2,
    /// Mean-value coordinates with the boundary on a circle by chord length
    /// (Floater 2003): a harmonic-type map that is bijective on any disc.
    Harmonic = 3,
};

/// The continuity a patch network aims for at an extraordinary vertex, as
/// Rhino's ToNURBS `ExtraordinaryVertex` options (v17.12.0).
enum class FitCadExtraordinaryVertex : std::int32_t {
    G0 = 0,    ///< positions only
    G1 = 1,    ///< the first ring of poles in one tangent plane
    G1x = 2,   ///< G1 and a smoothed second ring (the default)
    G1xx = 3,  ///< G1x and a double knot next to the vertex
};

/// How a freeform patch is refined where its residual is large (v17.12.0).
enum class FitCadLocalRefine : std::int32_t {
    Knots = 0,  ///< full knot lines (tensor-product insertion)
    Thb = 1,    ///< truncated hierarchical B-splines, flattened (experimental)
};

/// Why a patch tried as a surface was demoted to facets (v17.12.0).
enum class FitCadDemotionReason : std::int32_t {
    None = 0,               ///< not demoted
    ParamNotInjective = 1,  ///< every parametrisation folds
    HausdorffExceeded = 2,  ///< the face or its patch lies beyond the tolerance
    TrimFailed = 3,         ///< an edge, a loop or the face itself could not be built
    SewFailed = 4,          ///< sewing left a free or multiple edge on it
    BRepCheckFailed = 5,    ///< the B-rep check rejects it
    TooSmall = 6,           ///< too few triangles to fit
    NonDisc = 7,            ///< not a topological disc, and no cut made it one
    KernelMeshCoarse = 8,   ///< the kernel could not mesh its face
    BudgetExceeded = 9,     ///< the pole or iteration budget ran out first
    Other = 10,             ///< a kernel exception, or a demoted neighbour
};

/// The parametrisation a freeform face was fitted over (v17.12.0).
enum class FitCadParamMethod : std::int32_t {
    None = 0,       ///< no parametrisation (an analytic or feature face)
    Plane = 1,      ///< the best-fit plane
    Cylinder = 2,   ///< the unrolled cylinder
    Lscm = 3,       ///< least-squares conformal maps
    MeanValue = 4,  ///< mean-value coordinates on a circle
    Square = 5,     ///< a quad-layout patch over the unit square
};

/// One patch `fit_cad` tried as a surface (v17.12.0); `FitCadResult::mFaces`.
struct FitCadFaceRecord {
    /// The `segment:patch` label (or the label a split gave it).
    std::int64_t mPatch = -1;
    /// Its first B-rep face (`fit_cad:face`), or -1 when it was demoted.
    std::int64_t mFace = -1;
    /// Its `fit_cad:type`: 0 when demoted.
    std::int64_t mKind = 0;
    FitCadParamMethod mParamMethod = FitCadParamMethod::None;
    FitCadDemotionReason mDemotionReason = FitCadDemotionReason::None;
    /// The freeform surface's poles (0 for an analytic or feature face).
    std::int64_t mNumControl = 0;
    std::int64_t mIterations = 0;
    std::int64_t mRefinements = 0;
    /// The rungs of the escalation ladder it climbed.
    std::int64_t mEscalationSteps = 0;
    /// The largest and root-mean-square distance of its patch from the
    /// surface, and the largest distance of the surface's samples from the
    /// skin (NaN where not measured).
    double mMaxDist = std::numeric_limits<double>::quiet_NaN();
    double mRmsDist = std::numeric_limits<double>::quiet_NaN();
    double mReverseMaxDist = std::numeric_limits<double>::quiet_NaN();
    /// The largest normal jump to a neighbouring network face, in degrees.
    double mMaxG1AngleDeg = std::numeric_limits<double>::quiet_NaN();
};

/// How a freeform face's B-spline fit spends its iterations (unreleased,
/// doc/fit_cad_freeform_plan.md step 3).
enum class FitCadFreeformFitSchedule : std::int32_t {
    /// The fit as before the option existed (the default).
    Legacy = 0,
    /// A thin-plate weight that starts high and falls two decades whenever
    /// parameter correction stalls, knots inserted at the residual-weighted
    /// median of a span's bad samples, and knots removed once the targets are
    /// met while they still are.
    Continuation = 1,
};

/// The error a freeform face's B-spline fit minimises (unreleased, step 4).
enum class FitCadFreeformObjective : std::int32_t {
    /// Point distance with parameter correction, a tangent-distance step
    /// when it stalls: as before the option existed (the default).
    Default = 0,
    /// Point distance with parameter correction only.
    Pdm = 1,
    /// A tangent-distance step first every iteration.
    Tdm = 2,
    /// A squared-distance step first every iteration (Wang, Pottmann and Liu
    /// 2006, by the principal curvatures at each foot point).
    Sdm = 3,
};

/// How the patch network makes its patches G1 across their shared edges
/// (unreleased, doc/fit_cad_freeform_plan.md step 7).
enum class FitCadNetworkG1Solve : std::int32_t {
    /// Each patch refitted against its neighbours' current surfaces in turn,
    /// the shared edge curves fixed: as before the option existed (the
    /// default).
    Sweeps = 0,
    /// One least-squares solve over each region per step: every interior
    /// pole and every free pole of the shared edge curves, the G1 rows
    /// linearised at the current surfaces; kept unless its accepted patches
    /// cover less of the region than the sweeps'.
    Coupled = 1,
};

/// Which engine `fit_cad` builds the solid with (since v17.9.0).
enum class FitCadBackend : std::int32_t {
    /// OpenCASCADE when the build carries it, else `Native`.
    Auto = 0,
    /// OpenCASCADE: analytic, freeform and feature faces, sewn and checked;
    /// throws `Unsupported` in a build without it.
    Occt = 1,
    /// No CAD kernel: the patches `fit_primitives` explains become analytic
    /// faces and the rest coplanar polygons, written by the kernel-free B-rep
    /// `step` writer (`StepFaces::Fitted`); no freeform or feature faces.
    Native = 2,
};

/// What `fit_cad` builds and how strictly it checks it.
struct FitCadOptions {
    /// The largest distance, as a length, a face may lie from the skin. At most
    /// 0 takes three times the largest `fit:patch_tolerance` of an accepted
    /// patch, or `1e-3` of the bounding-box diagonal when no patch was accepted.
    double mTolerance = 0.0;
    /// Whether an edge between two analytic faces is first tried as the exact
    /// intersection of their surfaces (true) or always approximated.
    bool mExactEdges = true;
    /// Which accepted types become analytic faces, as `1 << FitPrimitiveType`
    /// bits; must name nothing but those five. 0 facets everything.
    std::uint32_t mTypes = kFitAllTypes;
    /// The chordal deflection of the re-meshed solid; at most 0 takes a quarter
    /// of the tolerance.
    double mMeshDeflection = 0.0;
    /// How many times a failed face may be demoted and the solid rebuilt
    /// before every patch is faceted; at least 0.
    std::int64_t mMaxDemotionRounds = 8;
    /// Whether a patch no primitive explains is tried as a B-spline face.
    bool mFreeform = true;
    /// The freeform B-spline's highest degree per direction, 3 to 8.
    std::int32_t mFreeformDegree = 3;
    /// The most grid points per direction a freeform fit may sample, 4 to 1024.
    std::int64_t mFreeformMaxControl = 64;
    /// Whether a freeform patch that neither its best-fit plane nor an unrolled
    /// cylinder parametrises (it folds over both) is split into pieces that one
    /// does, each fitted as its own B-spline face under a new patch label.
    bool mFreeformSplit = true;
    /// Whether a patch no primitive explains, running between two fitted
    /// faces, is tried as a rolling-ball fillet: of constant or varying
    /// radius between two analytic faces, and as a blend beside a freeform one;
    /// then as a chamfer or a conic blend between two analytic faces, and a
    /// corner patch among three or more fitted faces as a vertex blend.
    bool mFillets = true;
    /// Whether a patch no primitive explains is tried as a helical thread
    /// face: about the axis of a cylinder or cone beside it, or of the screw
    /// the patch itself fits, with a straight or a rounded profile, of
    /// constant or varying pitch, and cut on a taper.
    bool mThreads = true;
    /// Whether faces on one surface are merged and collinear edges joined
    /// once the solid is built (`ShapeUpgrade_UnifySameDomain`), kept only
    /// when the solid stays valid with the same volume (since v17.9.0).
    bool mMergeFaces = true;
    /// The engine (since v17.9.0).
    FitCadBackend mBackend = FitCadBackend::Auto;
    /// Whether the patches are first refined by `refine_patches` (variational
    /// shape approximation), with `mRefine`, after any segmentation and fit
    /// `fit_cad` runs itself (v17.11.0). Off by default, so the output is
    /// what it was before the option existed.
    bool mRefineSegmentation = false;
    /// The refinement's options, used when `mRefineSegmentation` is set.
    RefinePatchesOptions mRefine;
    /// Whether a patch the plane and unrolled-cylinder freeform fit leaves
    /// unexplained is tried as a general freeform B-spline face: a disc
    /// parametrisation (least-squares conformal or mean-value) and an
    /// iterative least-squares fit with parameter correction and knot
    /// insertion, the patch halved up to `mMaxFreeformSplits` times when that
    /// fails (v17.11.0). Off by default.
    bool mFreeformGeneral = false;
    /// The general fit's target at the vertices (a facet centre is held to the
    /// larger of the tolerance and twice it); at most 0 takes a quarter of the
    /// tolerance, room for the face's edges and its re-mesh. The face is then
    /// accepted by the same test as any freeform face, half the tolerance at a
    /// vertex and the tolerance at a facet centre, so a larger target never
    /// loosens it.
    double mFreeformTolerance = 0.0;
    /// The thin-plate weight of the general fit, relative to the sample count
    /// on a unit parameter square; >= 0. It only holds poles no sample reaches.
    double mFreeformSmoothing = 1e-12;
    /// The most poles per direction of a general freeform face, 4 to 1024.
    std::int64_t mMaxFreeformPoles = 40;
    /// The general fit's iteration budget, >= 1.
    std::int64_t mMaxFreeformIterations = 30;
    /// How many times a patch the general fit cannot explain is halved, >= 0.
    std::int64_t mMaxFreeformSplits = 2;
    /// The tolerance the faces are sewn at; 0 sews at the tolerance itself,
    /// as before the option existed (v17.11.0). OpenCASCADE backend only.
    double mSewTolerance = 0.0;
    /// Whether a freeform B-spline face's surface, extended past its patch on
    /// every open side (`GeomLib::ExtendSurfByLength`, by a tenth of the
    /// patch's size), is intersected with a neighbour where the surfaces
    /// themselves give no branch along their shared chain, so an edge that runs
    /// just outside the fitted area is still exact. The face keeps its own
    /// surface. OpenCASCADE backend only; off by default (v17.11.0).
    bool mExtendSurfaces = false;
    /// Whether the B-rep vertices where analytic faces meet are placed by a
    /// least-squares solve on the surfaces' tangent planes (Gauss-Newton,
    /// OpenCASCADE-free) before the averaged alternating projection; the same
    /// acceptance applies. OpenCASCADE backend only; off by default (v17.11.0).
    bool mSnapJunctions = false;
    /// Whether the two-sided distance between each face and the skin is
    /// measured, as the `fit_cad:face_hausdorff` and `fit_cad:face_rms` field
    /// data and `FitCadResult::mHausdorffMax`/`mHausdorffRms` (v17.11.0).
    /// OpenCASCADE backend only; off by default.
    bool mFaceDeviation = false;
    /// How the patches no primitive or feature fit explains are treated
    /// (v17.12.0); `Legacy` keeps every output byte as it was.
    FitCadFreeformMode mFreeformMode = FitCadFreeformMode::Legacy;
    /// The freeform parametrisation outside `Legacy`.
    FitCadParameterization mFreeformParameterization = FitCadParameterization::Auto;
    /// The continuity a patch network aims for at an extraordinary vertex.
    FitCadExtraordinaryVertex mExtraordinaryVertex = FitCadExtraordinaryVertex::G1x;
    /// How a freeform patch is refined outside `Legacy`.
    FitCadLocalRefine mLocalRefine = FitCadLocalRefine::Knots;
    /// The largest normal jump, in degrees, across an edge between two
    /// network faces; > 0.
    double mFreeformG1ToleranceDeg = 1.0;
    /// The most poles of one freeform face outside `Legacy` (on top of
    /// `mMaxFreeformPoles` per direction), 16 to 1048576.
    std::int64_t mFreeformMaxControlPoints = 400;
    /// A quad-layout patch's target size, relative to the bounding-box
    /// diagonal; > 0.
    double mLayoutTargetPatchSize = 0.1;
    /// The largest departure from valence 4 of a layout vertex, 1 to 3.
    std::int64_t mLayoutMaxValenceDeviation = 2;
    /// Re-segmentation rounds of a residual region in the escalation
    /// ladder, >= 0.
    std::int64_t mResegmentRounds = 2;
    /// Whether layout edges snap to feature edges.
    bool mLayoutSnapToFeatures = true;
    /// Whether, outside `Legacy`, a freeform face is accepted only once
    /// samples of its surface lie within the tolerance of the skin too.
    bool mValidateBySurfaceSampling = true;
    /// Whether related primitives are fitted together before either backend
    /// builds a face: cylinders, cones, tori and spheres on one axis share it
    /// exactly, planes parallel or perpendicular to an axis or to another
    /// plane are made exactly so, and nearly equal radii are made equal, each
    /// change kept only where its patch still passes its fit (unreleased).
    /// Both backends; off by default.
    bool mConstrainPrimitives = false;
    /// Whether the built solid is measured against the skin (unreleased,
    /// doc/fit_cad_freeform_plan.md): the two-sided distance between its
    /// trimmed NURBS faces and the skin, by dense sampling of each face's
    /// trimmed domain and by projecting the skin's vertices and facet centres
    /// onto the faces, the normal deviation at those foot points, and, where
    /// a CAD kernel is available and a STEP file was written, the file read
    /// back and checked. Fills the `mValidation*`, `mCadToMesh*`,
    /// `mMeshToCad*`, `mNormalDeviation*` and `mStepRoundTrip*` members and
    /// the `fit_cad:face_deviation` field data. Measures only: the solid is
    /// the same either way. Both backends; off by default.
    bool mValidationReport = false;
    /// Whether a freeform face must also pass the validation measures before
    /// it is accepted (unreleased): every freeform fit is checked by sampling
    /// its surface inside its trim against the skin (as
    /// `mValidateBySurfaceSampling` does in the freeform modes, here in every
    /// mode), and its normal at the patch's facet centres must lie within
    /// `kFitCadValidationNormalDeg` of the facets' unless the patch shows
    /// noise. Both backends; off by default.
    bool mValidationAcceptance = false;
    /// The schedule of the adaptive and general freeform faces' B-spline fit
    /// (unreleased); `Legacy` keeps every output as it was. The patch
    /// network and the hierarchical refinement keep their own.
    FitCadFreeformFitSchedule mFreeformFitSchedule = FitCadFreeformFitSchedule::Legacy;
    /// The objective of that fit (unreleased); `Default` keeps every output
    /// as it was.
    FitCadFreeformObjective mFreeformObjective = FitCadFreeformObjective::Default;
    /// Whether a patch no primitive explains is first tried as a kinematic
    /// surface (unreleased, doc/fit_cad_freeform_plan.md step 5): a surface
    /// of linear extrusion (`kFitCadExtrusionType`), of revolution
    /// (`kFitCadRevolutionType`) or a helical surface (`kFitCadHelicalType`),
    /// each the sweep of a fitted planar profile; a patch closed round (a
    /// band) is cut into two discs first. The extrusion and the revolution
    /// are written exactly (`SURFACE_OF_LINEAR_EXTRUSION`,
    /// `SURFACE_OF_REVOLUTION`; a revolution's NURBS form is rational). Both
    /// backends; off by default.
    bool mKinematicSurfaces = false;
    /// How the patch network reaches G1 (unreleased): `Sweeps` keeps every
    /// output as it was.
    FitCadNetworkG1Solve mFreeformG1Solve = FitCadNetworkG1Solve::Sweeps;
};

/// With `FitCadOptions::mValidationAcceptance`: the largest angle, in degrees,
/// between a freeform face's normal and a facet's at the facet's centre
/// (unreleased).
inline constexpr double kFitCadValidationNormalDeg = 30.0;

/// Field data with `FitCadOptions::mValidationReport` (unreleased): per face
/// (`fit_cad:face` order) the largest and the 95th-percentile distance of the
/// face's samples from the skin, the largest distance of the skin's vertices
/// and facet centres it is nearest to from it, the largest normal deviation
/// there in degrees, and its sample count, an `(n, 5)` float64 array.
inline constexpr const char* kFitCadFaceDeviationName = "fit_cad:face_deviation";

/// The re-meshed solid and what was built.
struct FitCadResult {
    /// The solid re-meshed, with the `fit_cad:*` cell data.
    Mesh mMesh;
    /// Whether the solid passed OpenCASCADE's B-rep check.
    bool mValid = false;
    /// The tolerance applied.
    double mTolerance = 0.0;
    /// The solid's volume.
    double mVolume = 0.0;
    /// The volume the skin encloses.
    double mSkinVolume = 0.0;
    /// `mVolume / mSkinVolume`.
    double mVolumeRatio = 0.0;
    /// The symmetric Hausdorff distance between the skin and the re-meshed solid.
    double mMaxDeviation = 0.0;
    /// B-rep faces in all and by type, the skin's patches and the demoted ones
    /// (before ABI 42, nine members of this struct, at the same offsets).
    BrepFaceCounts mCounts;
    /// Edges between analytic faces built as exact intersections, and as B-splines.
    std::int64_t mNumExactEdges = 0;
    std::int64_t mNumApproxEdges = 0;
    /// Solids written (one per edge-connected piece of the skin).
    std::int64_t mNumSolids = 0;
    /// Freeform B-spline faces.
    std::int64_t mNumBspline = 0;
    /// Pieces that freeform patches folding over every flattening were split into.
    std::int64_t mNumSplitPatches = 0;
    /// Rolling-ball fillet faces.
    std::int64_t mNumFillet = 0;
    /// Thread faces (helical).
    std::int64_t mNumHelical = 0;
    /// Of the fillet faces, those whose radius varies along them.
    std::int64_t mNumVariableFillet = 0;
    /// Of the fillet faces, the blends beside a freeform B-spline face.
    std::int64_t mNumBlend = 0;
    /// Of the thread faces, those whose profile is not a straight line (a
    /// rounded root or crest).
    std::int64_t mNumRoundedThread = 0;
    /// Vertex blends: corner patches where three or more blends meet (v17.2.0).
    std::int64_t mNumVertexBlend = 0;
    /// Chamfers: blends of straight cross-sections (v17.2.0).
    std::int64_t mNumChamfer = 0;
    /// Of the fillet faces, the conic blends: cross-sections that are conic
    /// arcs other than the rolling ball's circle (v17.2.0).
    std::int64_t mNumConicBlend = 0;
    /// Of the thread faces, those cut on a taper (v17.2.0).
    std::int64_t mNumTaperedThread = 0;
    /// Of the thread faces, those whose pitch varies along them (v17.2.0).
    std::int64_t mNumVariablePitchThread = 0;
    /// The solid as NURBS faces, loops and edges (empty from `Native`).
    BrepInfo mBrep;
    /// The engine that built the solid: `Occt` or `Native` (since v17.9.0).
    FitCadBackend mBackend = FitCadBackend::Occt;
    /// Whether `mRefineSegmentation` refined the patches (v17.11.0); the
    /// counts below are zero when it did not.
    bool mRefined = false;
    /// Whether the solid was built from the refined patches (v17.11.0). The
    /// OpenCASCADE backend also builds it from the patches as given and keeps
    /// that one when it is better (valid where the other is not, then fewer
    /// facet faces, demotions and faces); the refinement's counts still
    /// describe what it did. False without `mRefineSegmentation`.
    bool mRefinementKept = false;
    /// The refinement's Lloyd steps kept, splits and merges.
    std::int64_t mRefineIterations = 0;
    std::int64_t mNumRefineSplits = 0;
    std::int64_t mNumRefineMerges = 0;
    /// The area share primitives explain before and after the refinement.
    double mInitialExplainedAreaFraction = 0.0;
    double mExplainedAreaFraction = 0.0;
    /// Of the B-spline faces, those the general freeform fit built (v17.11.0).
    std::int64_t mNumFreeformGeneral = 0;
    /// Their knot insertion rounds, summed.
    std::int64_t mNumFreeformRefinements = 0;
    /// Their mean pole count (0 without any).
    double mAvgFreeformPoles = 0.0;
    /// Exact edges found by intersecting the surfaces `mExtendSurfaces`
    /// extended, where the surfaces themselves gave no branch (v17.11.0).
    std::int64_t mNumExtendedEdges = 0;
    /// B-rep vertices `mSnapJunctions` placed by its least-squares solve.
    std::int64_t mNumSnappedJunctions = 0;
    /// With `mFaceDeviation`: the two-sided Hausdorff distance between the
    /// re-meshed solid and the skin, over the re-mesh's vertices and triangle
    /// centres and the skin's vertices and facet centres, and the root mean
    /// square of those distances; NaN when it was not measured.
    double mHausdorffMax = std::numeric_limits<double>::quiet_NaN();
    double mHausdorffRms = std::numeric_limits<double>::quiet_NaN();
    /// Whether every shell is closed: every edge borders two faces
    /// (v17.11.0). The native backend reports its writer's closed-loop check.
    bool mClosed = false;
    /// Whether OpenCASCADE's B-rep check ran on the solid (v17.12.0): false
    /// from the native backend, whose `mValid` is its writer's topology check.
    bool mBrepChecked = false;
    /// The freeform mode applied (v17.12.0).
    FitCadFreeformMode mFreeformMode = FitCadFreeformMode::Legacy;
    /// Freeform faces the adaptive stage built, and network patches, edges and
    /// extraordinary vertices (v17.12.0).
    std::int64_t mNumFreeformAdaptive = 0;
    std::int64_t mNumNetworkPatches = 0;
    std::int64_t mNumNetworkEdges = 0;
    std::int64_t mNumExtraordinaryVertices = 0;
    /// Residual regions re-segmented, and escalation rungs climbed in all.
    std::int64_t mNumResegmented = 0;
    std::int64_t mNumEscalations = 0;
    /// The share of the result's surface area on facet faces (`fit_cad:type`
    /// 0): the measure the freeform modes drive down.
    double mFacetAreaFraction = 0.0;
    /// The largest normal jump across an edge between network faces, in
    /// degrees (0 without any), and the largest and root-mean-square distance
    /// of a freeform face's patch from it (0 without any).
    double mMaxG1AngleDeg = 0.0;
    double mMaxFreeformDistance = 0.0;
    double mRmsFreeformDistance = 0.0;
    /// One record per patch tried as a surface, in patch-row order.
    std::vector<FitCadFaceRecord> mFaces;    /// With `mConstrainPrimitives`: the patches whose primitive took a shared
    /// axis, normal or radius, and the coaxial groups, parallel-normal
    /// families and equal-radius sets of two or more it formed (unreleased).
    std::int64_t mNumConstrainedPrimitives = 0;
    std::int64_t mNumConstraintGroups = 0;
    /// With `mValidationReport` (unreleased): whether the solid was measured
    /// (false when it was not asked for, or the solid had no face to sample).
    bool mValidationReported = false;
    /// The largest, 95th- and 99th-percentile distance of the faces' samples
    /// from the skin (CAD to mesh), NaN when not measured.
    double mCadToMeshMax = std::numeric_limits<double>::quiet_NaN();
    double mCadToMeshP95 = std::numeric_limits<double>::quiet_NaN();
    double mCadToMeshP99 = std::numeric_limits<double>::quiet_NaN();
    /// The same of the skin's vertices and facet centres from the solid
    /// (mesh to CAD).
    double mMeshToCadMax = std::numeric_limits<double>::quiet_NaN();
    double mMeshToCadP95 = std::numeric_limits<double>::quiet_NaN();
    double mMeshToCadP99 = std::numeric_limits<double>::quiet_NaN();
    /// The largest and the 95th-percentile angle, in degrees, between a
    /// facet's normal and the solid's at the facet centre's foot point.
    double mNormalDeviationMaxDeg = std::numeric_limits<double>::quiet_NaN();
    double mNormalDeviationP95Deg = std::numeric_limits<double>::quiet_NaN();
    /// Whether the written STEP file was read back and checked by a CAD kernel,
    /// whether it then was a valid closed solid, and its volume over the
    /// skin's (NaN when not checked).
    bool mStepRoundTripChecked = false;
    bool mStepRoundTripValid = false;
    double mStepRoundTripVolumeRatio = std::numeric_limits<double>::quiet_NaN();
    /// The control points of the faces that are not planes, spheres,
    /// cylinders, cones or tori, summed over the solid as NURBS.
    std::int64_t mTotalFreeformControlPoints = 0;
    /// With `mKinematicSurfaces` (unreleased): the surfaces of linear
    /// extrusion and of revolution, and the helical faces the kinematic stage
    /// built (also counted in `mNumHelical`).
    std::int64_t mNumExtrusion = 0;
    std::int64_t mNumRevolution = 0;
    std::int64_t mNumKinematicHelical = 0;
    /// The largest G1 angle between network faces away from the
    /// extraordinary vertices and next to them only, in degrees (0 without
    /// a network): tensor-product patches cannot be G1 at a vertex of valence
    /// other than four (unreleased). And, with `FitCadNetworkG1Solve::Coupled`,
    /// the regions whose coupled solve was kept.
    double mMaxG1AngleAwayDeg = 0.0;
    double mMaxG1AngleAtEvDeg = 0.0;
    std::int64_t mNumCoupledRegions = 0;
};

/**
 * @brief Build a CAD solid from the fitted patches of a closed skin.
 *
 * @param rMesh a closed, consistently wound surface mesh, normally the output
 *        of `fit_primitives`; lines and vertices are ignored.
 * @param rStepPath where to write the solid as STEP; empty writes nothing.
 * @param rOptions see `FitCadOptions`.
 * @throws Unsupported in a build without OpenCASCADE.
 * @throws std::invalid_argument on an option out of range, a volume block, or
 *         a surface that is not closed and consistently wound.
 * @throws WriteError when the STEP file cannot be written.
 */
MESHIOPLUSPLUS_API FitCadResult fit_cad(const Mesh& rMesh, const std::string& rStepPath = {},
                                        const FitCadOptions& rOptions = {});

/// Whether this build carries the OpenCASCADE backend `fit_cad` needs.
MESHIOPLUSPLUS_API bool fit_cad_has_occt() noexcept;

/**
 * @brief The OpenCASCADE version this build links (`"7.6.3"`, its
 * `OCC_VERSION_COMPLETE`), or `""` in a build without it. The backend's STEP
 * bytes depend on it, so golden digests are keyed by it (v17.11.0).
 */
MESHIOPLUSPLUS_API const char* fit_cad_occt_version() noexcept;

}  // namespace meshioplusplus
