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

// The runtime provider registry. The CAD kernel (OpenCASCADE) is reached through
// a registered provider rather than a compile-time switch, so a build that does
// not carry it can still gain it at run time: the Python add-on wheel
// `meshioplusplus-occt` registers one when it is imported. A monolithic build
// compiles its provider into the core and registers it with
// `register_builtin_providers()`, which every capability query calls first.
//
// Registration is explicit and lock-protected; there are no static
// initializers, so there is no initialization-order fragility. The core and a
// provider must come from the same release (the add-on wheels pin the base
// wheel's exact version), so the types here need only be stable within one.

// System includes
#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/mmg.hpp"

namespace meshioplusplus {

/// What reading a STEP file back and checking it found (`fit_cad`'s
/// validation report, unreleased).
struct CadStepCheck {
    /// Whether the file could be read into a shape.
    bool mRead = false;
    /// Whether the kernel's B-rep check passes on it.
    bool mValid = false;
    /// Whether every shell is closed (every edge borders two faces).
    bool mClosed = false;
    /// Its volume (NaN when not read).
    double mVolume = std::numeric_limits<double>::quiet_NaN();
    std::int64_t mNumSolids = 0;
    std::int64_t mNumFaces = 0;
};

/// A CAD kernel: STEP and IGES reading and `fit_cad`'s kernel backend.
struct CadKernelProvider {
    /// The kernel's name ("occt").
    std::string mName;
    /// The kernel's version string (`OCC_VERSION_COMPLETE`).
    std::string mVersion;
    /// `read_step` with a B-rep; throws `ReadError` on a bad file.
    std::function<Mesh(const std::string&, BrepInfo&, const CadReadOptions&)> mReadStep;
    /// `read_iges` with a B-rep.
    std::function<Mesh(const std::string&, BrepInfo&, const CadReadOptions&)> mReadIges;
    /// The kernel backend of `fit_cad`.
    std::function<FitCadResult(const Mesh&, const std::string&, const FitCadOptions&)> mFitCad;
    /// A STEP file read back and checked (unreleased); empty in a kernel
    /// without it.
    std::function<CadStepCheck(const std::string&)> mCheckStep;
    /// OpenSCAD `.csg` text read into a `Mesh` and `BrepInfo` (ABI 49); throws
    /// `ReadError` on a bad file.
    std::function<Mesh(const std::string&, std::int32_t, BrepInfo&, const CadReadOptions&,
                       std::vector<std::string>&)>
        mReadCsg;
};

/// One closed region handed to a tetrahedral mesher: its points and its
/// triangles (outward, 0-based indices into `mPoints`).
struct TetMeshRegionRequest {
    std::vector<std::array<double, 3>> mPoints;
    std::vector<std::array<std::int64_t, 3>> mTriangles;
    /// The target edge length; at most 0 lets the mesher choose.
    double mMaxSize = 0.0;
    double mGrading = 0.3;
    int mOptimizeSteps = 0;
};

/// What a tetrahedral mesher returns for one region.
struct TetMeshRegionResult {
    /// The request's points first, as the mesher holds them (so the caller can
    /// check they were kept), then the points it added.
    std::vector<std::array<double, 3>> mPoints;
    /// Tetrahedra, 0-based indices into `mPoints`.
    std::vector<std::array<std::int64_t, 4>> mTets;
    /// Whether the mesher kept the request's triangles as given.
    bool mBoundaryPreserved = true;
};

/// A tetrahedral mesher: `tetrahedralize`'s Netgen backend, or a named one.
struct TetMesherProvider {
    /// The mesher's name ("netgen"), reported as the backend.
    std::string mName;
    std::string mVersion;
    /// Meshes one region; throws `std::runtime_error` when the mesher fails.
    std::function<TetMeshRegionResult(const TetMeshRegionRequest&)> mMeshRegion;
    /// Whether the mesher keeps the request's triangles (checked, and refused
    /// when moved). False for one that fits its own boundary within a
    /// tolerance (fTetWild): its result's points are all its own, and
    /// `tetrahedralize` reports the boundary's distance to the surface.
    bool mKeepsBoundary = true;
};

/// A triangle surface handed to a quad remesher (roadmap 7.7.3): its points and
/// triangles (0-based) and what is asked of the quads.
struct QuadRemeshRequest {
    std::vector<std::array<double, 3>> mPoints;
    std::vector<std::array<std::int64_t, 3>> mTriangles;
    /// The number of faces asked for (the programs treat it as a target).
    std::int64_t mTargetFaces = 0;
    /// Align with and keep the surface's sharp edges.
    bool mSharp = false;
    /// Keep the surface's boundary.
    bool mBoundary = true;
    /// Let the face size follow the curvature.
    bool mAdaptive = false;
    /// Allow triangles where quads fit badly (quad-dominant).
    bool mDominant = false;
    /// The program's random seed, so a run repeats.
    std::int32_t mSeed = 0;
};

/// What a quad remesher returns: its own points, and quads and (dominant) triangles
/// into them, 0-based.
struct QuadRemeshResult {
    std::vector<std::array<double, 3>> mPoints;
    std::vector<std::array<std::int64_t, 4>> mQuads;
    std::vector<std::array<std::int64_t, 3>> mTriangles;
};

/// A field-aligned quad remesher: `remesh_quads`'s backend (QuadriFlow, Instant
/// Meshes). Registered by name only; see `add_quad_remesher`.
struct QuadRemesherProvider {
    std::string mName;
    std::string mVersion;
    /// Remeshes a surface; throws `std::runtime_error` when the remesher fails.
    std::function<QuadRemeshResult(const QuadRemeshRequest&)> mRemesh;
};

/// A remesher: `adapt`, `discretize_levelset`, `mesh_domain` and `move` (MMG).
struct RemesherProvider {
    std::string mName;
    std::string mVersion;
    /// Whether `move` is available (the library was built with ELAS).
    bool mElas = false;
    /// The width of the library's integer indices, 32 or 64.
    int mIndexBits = 32;
    std::function<AdaptResult(const Mesh&, const AdaptOptions&)> mAdapt;
    std::function<DiscretizeLevelsetResult(const Mesh&, const DiscretizeLevelsetOptions&)>
        mDiscretizeLevelset;
    std::function<MeshDomainResult(const Mesh&, const MeshDomainOptions&)> mMeshDomain;
    std::function<AdaptResult(const Mesh&, const MoveOptions&)> mMove;
};

/// Registers `Provider` as the tetrahedral mesher, replacing any earlier one.
MESHIOPLUSPLUS_API void register_tet_mesher(TetMesherProvider Provider);
/// Removes the registered tetrahedral mesher (the builtin is not re-registered).
MESHIOPLUSPLUS_API void unregister_tet_mesher() noexcept;
/// The registered tetrahedral mesher, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const TetMesherProvider> tet_mesher() noexcept;

// Named tetrahedral meshers (roadmap 7.7.2): besides the default one above, any
// number of meshers registered by name, which `tetrahedralize` picks with
// `TetrahedralizeBackend::Named`. The default is registered by name too. This
// build adds `tetgen` and `gmsh` when those programs are installed (it runs
// them as separate processes; never in WebAssembly), see `tetrahedralize.md`.

/// Registers `Provider` under its `mName` without making it the default,
/// replacing an earlier one of that name.
MESHIOPLUSPLUS_API void add_tet_mesher(TetMesherProvider Provider);
/// Removes the named tetrahedral mesher `rName` (the default stays).
MESHIOPLUSPLUS_API void remove_tet_mesher(const std::string& rName) noexcept;
/// The tetrahedral mesher named `rName`, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const TetMesherProvider> tet_mesher(
    const std::string& rName) noexcept;
/// The names of every registered tetrahedral mesher, sorted.
MESHIOPLUSPLUS_API std::vector<std::string> tet_mesher_names();

// Quad remeshers (roadmap 7.7.3), by name only: this build adds `quadriflow` and
// `instant_meshes` when those programs are installed (separate processes; never
// in WebAssembly), see `remesh_quads.md`.

/// Registers `Provider` under its `mName`, replacing an earlier one of that name.
MESHIOPLUSPLUS_API void add_quad_remesher(QuadRemesherProvider Provider);
/// Removes the quad remesher named `rName`.
MESHIOPLUSPLUS_API void remove_quad_remesher(const std::string& rName) noexcept;
/// The quad remesher named `rName`, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const QuadRemesherProvider> quad_remesher(
    const std::string& rName) noexcept;
/// The names of every registered quad remesher, sorted.
MESHIOPLUSPLUS_API std::vector<std::string> quad_remesher_names();

/// Input to a graph partitioner provider (roadmap 9.7.1): a symmetric CSR dual graph.
struct GraphPartitionerRequest {
    const std::int64_t* mpXadj = nullptr;    ///< Row offsets, length `mNumVertices + 1`.
    const std::int64_t* mpAdjncy = nullptr;  ///< Neighbour vertex ids.
    std::size_t mNumVertices = 0;            ///< Number of graph vertices (cells).
    int mNParts = 2;                         ///< Number of parts (>= 1).
    double mImbalance = 0.03;                ///< Allowed imbalance fraction in (0, 1).
    int mMode = 1;                           ///< Quality mode: 0 = Fast, 1 = Eco, 2 = Strong.
    int mSeed = 0;                           ///< Deterministic seed.
    const std::int64_t* mpWeights =
        nullptr;  ///< Optional positive vertex weights (length `mNumVertices`).
};

/// A graph partitioner provider (KaHIP, METIS, Scotch, or a plugin; roadmap 9.7.1).
struct GraphPartitionerProvider {
    std::string mName;
    std::string mVersion;
    /// Returns per-vertex part ids in `[0, rReq.mNParts)`.
    std::function<std::vector<std::int64_t>(const GraphPartitionerRequest&)> mPartition;
};

/// Registers a graph partitioner under its `mName`, replacing any earlier one of that name.
MESHIOPLUSPLUS_API void add_graph_partitioner(GraphPartitionerProvider Provider);
/// Removes the graph partitioner named `rName`.
MESHIOPLUSPLUS_API void remove_graph_partitioner(const std::string& rName) noexcept;
/// The graph partitioner named `rName`, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const GraphPartitionerProvider> graph_partitioner(
    const std::string& rName) noexcept;
/// The names of every registered graph partitioner, sorted.
MESHIOPLUSPLUS_API std::vector<std::string> graph_partitioner_names();

/// Input to a surface boolean provider (roadmap 9.1.3).
struct BooleanRequest {
    std::int32_t mOp = 0;  ///< 0 = Union, 1 = Difference, 2 = Intersection.
    std::vector<std::array<double, 3>> mPointsA;
    std::vector<std::array<std::int64_t, 3>> mTrianglesA;
    std::vector<std::array<double, 3>> mPointsB;
    std::vector<std::array<std::int64_t, 3>> mTrianglesB;
};

/// Output from a surface boolean provider.
struct BooleanReply {
    std::vector<std::array<double, 3>> mPoints;
    std::vector<std::array<std::int64_t, 3>> mTriangles;
};

/// A surface boolean provider (e.g. Manifold, Apache-2.0; roadmap 9.1.3).
struct BooleanProvider {
    std::string mName;
    std::string mVersion;
    std::function<BooleanReply(const BooleanRequest&)> mBoolean;
};

/// Registers `Provider` as the surface boolean backend, replacing any earlier one.
MESHIOPLUSPLUS_API void register_boolean_provider(BooleanProvider Provider);
/// Removes the registered surface boolean backend.
MESHIOPLUSPLUS_API void unregister_boolean_provider() noexcept;
/// The registered surface boolean backend, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const BooleanProvider> boolean_provider() noexcept;

/// Input to a coordinate reference system provider (roadmap 9.10.2): the
/// points, in the source CRS's axis order normalised for visualisation
/// (easting/longitude first), moved in place.
struct CrsRequest {
    std::string mSourceCrs;  ///< `EPSG:<code>`, WKT2 or a PROJ string.
    std::string mTargetCrs;  ///< Same forms as `mSourceCrs`.
    std::vector<std::array<double, 3>> mPoints;
};

/// A coordinate reference system provider (e.g. PROJ, MIT; roadmap 9.10.2).
/// `mTransform` returns the transformed points, in the order given; it throws
/// on a CRS it cannot resolve or a point it cannot transform.
struct CrsProvider {
    std::string mName;
    std::string mVersion;
    std::function<std::vector<std::array<double, 3>>(const CrsRequest&)> mTransform;
};

/// Registers `Provider` as the CRS backend, replacing any earlier one.
MESHIOPLUSPLUS_API void register_crs_provider(CrsProvider Provider);
/// Removes the registered CRS backend (the builtin is not re-registered).
MESHIOPLUSPLUS_API void unregister_crs_provider() noexcept;
/// The registered CRS backend, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const CrsProvider> crs_provider() noexcept;

/// An OpenVDB (.vdb) sparse-volume I/O provider (Apache-2.0 since OpenVDB 12.0.0;
/// roadmap 2.4.7). Registered by `meshioplusplus-openvdb` or compiled in when
/// `MESHIOPLUSPLUS_WITH_OPENVDB=ON`.
struct OpenVdbProvider {
    std::string mName;
    std::string mVersion;
    /// Reads a `.vdb` file into a uniform 3D hexahedral lattice `Mesh`.
    std::function<Mesh(const std::string&)> mRead;
    /// Writes a uniform 3D hexahedral lattice `Mesh` to a `.vdb` file.
    std::function<void(const std::string&, const Mesh&)> mWrite;
};

/// Registers `Provider` as the OpenVDB backend, replacing any earlier one.
MESHIOPLUSPLUS_API void register_openvdb_provider(OpenVdbProvider Provider);
/// Removes the registered OpenVDB backend (the builtin is not re-registered).
MESHIOPLUSPLUS_API void unregister_openvdb_provider() noexcept;
/// The registered OpenVDB backend, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const OpenVdbProvider> openvdb_provider() noexcept;

/// Registers `Provider` as the remesher, replacing any earlier one.
MESHIOPLUSPLUS_API void register_remesher(RemesherProvider Provider);
/// Removes the registered remesher (the builtin is not re-registered).
MESHIOPLUSPLUS_API void unregister_remesher() noexcept;
/// The registered remesher, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const RemesherProvider> remesher() noexcept;

/// Registers `Provider` as the CAD kernel, replacing any earlier one.
MESHIOPLUSPLUS_API void register_cad_kernel(CadKernelProvider Provider);

/// Removes the registered CAD kernel (builtin included; the builtin is not
/// re-registered afterwards). For tests and plugin teardown.
MESHIOPLUSPLUS_API void unregister_cad_kernel() noexcept;

/// The registered CAD kernel, or null when there is none. The returned
/// provider stays valid for as long as the caller holds it, whatever is
/// registered meanwhile.
MESHIOPLUSPLUS_API std::shared_ptr<const CadKernelProvider> cad_kernel() noexcept;

// Viewers (roadmap 4.8.2), by name only: what the native CLI's `view` and `screenshot`
// draw with. The core has none and never asks for one; the CLI registers Polyscope
// when it is linked in, and a plugin brings it otherwise.

/// How a viewer draws a mesh.
struct ViewerOptions {
    /// "auto" (by the highest cell dimension), "surface", "volume", "curve" or "points".
    std::string mKind = "auto";
    /// The data array to colour by; empty for none.
    std::string mColorBy;
    /// The name shown for the mesh.
    std::string mName = "mesh";
    /// The size of a screenshot, in pixels.
    int mWidth = 1280;
    int mHeight = 960;
    /// Whether a screenshot's background is transparent.
    bool mTransparent = false;
};

/// A window that shows a mesh. Registered by name only; see `add_viewer`.
struct ViewerProvider {
    std::string mName;
    std::string mVersion;
    /// Opens a window and returns when it is closed.
    std::function<void(const Mesh&, const ViewerOptions&)> mView;
    /// Draws a PNG file without a window.
    std::function<void(const Mesh&, const ViewerOptions&, const std::string& rPath)> mScreenshot;
};

/// Registers `Provider` under its `mName`, replacing an earlier one of that name.
MESHIOPLUSPLUS_API void add_viewer(ViewerProvider Provider);
/// Removes the viewer `rName`.
MESHIOPLUSPLUS_API void remove_viewer(const std::string& rName) noexcept;
/// The viewer named `rName`, or null.
MESHIOPLUSPLUS_API std::shared_ptr<const ViewerProvider> viewer(const std::string& rName) noexcept;
/// The names of every registered viewer, sorted.
MESHIOPLUSPLUS_API std::vector<std::string> viewer_names();

// --- plugins -----------------------------------------------------------------------
//
// A provider can also arrive as a shared library the native CLI, the C API or Python
// loads at run time (the Python add-ons register by import instead). One that exports
// `mio_plugin_init_v1` speaks the C contract of plugin_api.h: it shares no C++ type,
// exception or runtime with its host and works on every platform and with later
// releases. Write plugins for that one; the CAD kernel alone is not in it.
//
// Otherwise the library exports the C++ contract
//
//     extern "C" int  meshioplusplus_plugin_abi_version(void);  // MESHIOPLUSPLUS_ABI_VERSION
//     extern "C" void meshioplusplus_register_plugin(void);     // calls register_*
//
// and is built without linking the core: its calls into the core resolve from the
// host (the CLI is linked -rdynamic; the C API library is promoted to global scope
// on load). It therefore needs the host's compiler, C++ runtime and release, which
// the ABI version check makes explicit. A plugin never replaces a provider that is
// already registered, so a build's own OpenCASCADE wins over a plugin's.
//
// MESHIOPLUSPLUS_PLUGIN_PATH names the libraries and directories to load from, `:`
// separated (`;` on Windows); it is read once, when the first provider is asked for.

/// Loads one plugin. Returns whether it registered; on failure it returns false
/// and, when @p pError is given, says why. Never throws.
MESHIOPLUSPLUS_API bool load_plugin(const std::string& rPath,
                                    std::string* pError = nullptr) noexcept;

/// Loads every plugin named by @p rPaths (libraries, or directories searched for
/// `meshioplusplus_plugin_*` libraries). Returns how many registered.
MESHIOPLUSPLUS_API int load_plugins(const std::string& rPaths) noexcept;

/// Registers the providers this build compiled in (`-DMESHIOPLUSPLUS_WITH_OCCT`,
/// `_WITH_NETGEN`, `_WITH_MMG`, `_WITH_METIS`, `_WITH_SCOTCH`, `_WITH_MANIFOLD`,
/// `_WITH_PROJ`).
/// Idempotent, cheap after the first call, and called by every capability
/// query; it never overrides a provider that is already registered.
MESHIOPLUSPLUS_API void register_builtin_providers() noexcept;

}  // namespace meshioplusplus
