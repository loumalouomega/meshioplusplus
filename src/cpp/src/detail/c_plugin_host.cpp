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
// The host's half of the C plugin contract. See detail/c_plugin_host.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/providers.hpp"
#include "meshioplusplus/version.hpp"

// Project includes (private, not installed)
#include "c_plugin_host.hpp"
#include "plugin_mesh.hpp"

namespace meshioplusplus::detail {

namespace {

using PluginPoints = std::vector<std::array<double, 3>>;
template <std::size_t N>
using PluginCells = std::vector<std::array<std::int64_t, N>>;

// calloc, so a plugin's half-filled struct holds null pointers.
void* plugin_host_alloc(std::size_t Size) {
    return std::calloc(1, Size > 0 ? Size : 1);
}
void plugin_host_free(void* pPointer) {
    std::free(pPointer);
}

void plugin_host_log(std::int32_t Level, const char* pMessage) {
    const std::string text = pMessage ? pMessage : "";
    try {
        if (Level <= MIO_PLUGIN_LOG_DEBUG)
            log::debug("{}", text);
        else if (Level == MIO_PLUGIN_LOG_INFO)
            log::info("{}", text);
        else if (Level == MIO_PLUGIN_LOG_WARN)
            log::warn("{}", text);
        else
            log::error("{}", text);
    } catch (...) {
        // Ignored: a message that cannot be written is no reason to stop.
    }
}

/// Runs @p rCall with a buffer for its message and throws what it reports.
template <class F>
void plugin_run(const std::string& rName, F&& rCall) {
    std::array<char, 1024> message{};
    const std::int32_t status = rCall(message.data(), message.size());
    message.back() = '\0';
    if (status != MIO_PLUGIN_OK)
        throw_plugin_status(status, message[0] ? message.data()
                                               : rName + " failed with status " +
                                                     std::to_string(status));
}

/// A result struct, zeroed and sized, whose pointers are freed on every way out.
template <class T, class TFree>
class PluginResult {
public:
    explicit PluginResult(TFree Free) : mFree(Free) { mValue.struct_size = sizeof(T); }
    PluginResult(const PluginResult&) = delete;
    PluginResult& operator=(const PluginResult&) = delete;
    ~PluginResult() { mFree(mValue); }
    T* operator->() { return &mValue; }
    T* Get() { return &mValue; }

private:
    T mValue{};
    TFree mFree;
};

const double* plugin_flat(const PluginPoints& rPoints) {
    return rPoints.empty() ? nullptr : rPoints.front().data();
}
template <std::size_t N>
const std::int64_t* plugin_flat(const PluginCells<N>& rCells) {
    return rCells.empty() ? nullptr : rCells.front().data();
}

[[noreturn]] void plugin_result_bad(const std::string& rName, const char* pWhat) {
    throw std::runtime_error(rName + ": the plugin returned " + pWhat);
}

PluginPoints plugin_points(const std::string& rName, std::int64_t Count, const double* pPoints) {
    if (Count < 0 || (Count > 0 && !pPoints))
        plugin_result_bad(rName, "no points");
    PluginPoints out(static_cast<std::size_t>(Count));
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = {pPoints[3 * i], pPoints[3 * i + 1], pPoints[3 * i + 2]};
    return out;
}

template <std::size_t N>
PluginCells<N> plugin_cells(const std::string& rName, std::int64_t Count,
                            const std::int64_t* pCells, std::int64_t NumPoints) {
    if (Count < 0 || (Count > 0 && !pCells))
        plugin_result_bad(rName, "no cells");
    PluginCells<N> out(static_cast<std::size_t>(Count));
    for (std::size_t i = 0; i < out.size(); ++i)
        for (std::size_t k = 0; k < N; ++k) {
            const std::int64_t node = pCells[N * i + k];
            if (node < 0 || node >= NumPoints)
                plugin_result_bad(rName, "a cell that names a point it does not have");
            out[i][k] = node;
        }
    return out;
}

/// The part every provider's struct has. False when it cannot be registered.
template <class T>
bool plugin_describes(const T* pProvider) {
    return pProvider && pProvider->struct_size >= sizeof(T) && pProvider->name &&
           *pProvider->name;
}

std::string plugin_version(const char* pVersion) {
    return pVersion ? pVersion : "";
}

/// Registers through @p rCall; no exception may reach the plugin.
template <class F>
std::int32_t plugin_register(bool Valid, F&& rCall) {
    if (!Valid)
        return MIO_PLUGIN_ERR_INVALID_ARG;
    return plugin_call(nullptr, 0, rCall);
}

// --- the kinds that take arrays --------------------------------------------------------

std::int32_t plugin_register_tet(const mio_plugin_tet_mesher* pProvider) {
    return plugin_register(plugin_describes(pProvider) && pProvider->mesh_region, [&] {
        TetMesherProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mKeepsBoundary = pProvider->keeps_boundary != 0;
        provider.mMeshRegion = [name = provider.mName, user = pProvider->user_data,
                                call = pProvider->mesh_region](const TetMeshRegionRequest& rIn) {
            mio_plugin_tet_request request{};
            request.struct_size = sizeof(request);
            request.num_points = static_cast<std::int64_t>(rIn.mPoints.size());
            request.points = plugin_flat(rIn.mPoints);
            request.num_triangles = static_cast<std::int64_t>(rIn.mTriangles.size());
            request.triangles = plugin_flat(rIn.mTriangles);
            request.max_size = rIn.mMaxSize;
            request.grading = rIn.mGrading;
            request.optimize_steps = rIn.mOptimizeSteps;
            const auto release = [](mio_plugin_tet_result& rResult) {
                plugin_host_free(rResult.points);
                plugin_host_free(rResult.tets);
            };
            PluginResult<mio_plugin_tet_result, decltype(release)> result(release);
            plugin_run(name, [&](char* pError, std::size_t Size) {
                return call(user, &request, result.Get(), pError, Size);
            });
            TetMeshRegionResult out;
            out.mPoints = plugin_points(name, result->num_points, result->points);
            out.mTets = plugin_cells<4>(name, result->num_tets, result->tets, result->num_points);
            out.mBoundaryPreserved = result->boundary_preserved != 0;
            return out;
        };
        if (pProvider->is_default)
            register_tet_mesher(provider);
        add_tet_mesher(std::move(provider));
    });
}

std::int32_t plugin_register_quad(const mio_plugin_quad_remesher* pProvider) {
    return plugin_register(plugin_describes(pProvider) && pProvider->remesh, [&] {
        QuadRemesherProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mRemesh = [name = provider.mName, user = pProvider->user_data,
                            call = pProvider->remesh](const QuadRemeshRequest& rIn) {
            mio_plugin_quad_request request{};
            request.struct_size = sizeof(request);
            request.num_points = static_cast<std::int64_t>(rIn.mPoints.size());
            request.points = plugin_flat(rIn.mPoints);
            request.num_triangles = static_cast<std::int64_t>(rIn.mTriangles.size());
            request.triangles = plugin_flat(rIn.mTriangles);
            request.target_faces = rIn.mTargetFaces;
            request.sharp = rIn.mSharp;
            request.boundary = rIn.mBoundary;
            request.adaptive = rIn.mAdaptive;
            request.dominant = rIn.mDominant;
            request.seed = rIn.mSeed;
            const auto release = [](mio_plugin_quad_result& rResult) {
                plugin_host_free(rResult.points);
                plugin_host_free(rResult.quads);
                plugin_host_free(rResult.triangles);
            };
            PluginResult<mio_plugin_quad_result, decltype(release)> result(release);
            plugin_run(name, [&](char* pError, std::size_t Size) {
                return call(user, &request, result.Get(), pError, Size);
            });
            QuadRemeshResult out;
            out.mPoints = plugin_points(name, result->num_points, result->points);
            out.mQuads =
                plugin_cells<4>(name, result->num_quads, result->quads, result->num_points);
            out.mTriangles =
                plugin_cells<3>(name, result->num_triangles, result->triangles, result->num_points);
            return out;
        };
        add_quad_remesher(std::move(provider));
    });
}

std::int32_t plugin_register_partitioner(const mio_plugin_graph_partitioner* pProvider) {
    return plugin_register(plugin_describes(pProvider) && pProvider->partition, [&] {
        GraphPartitionerProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mPartition = [name = provider.mName, user = pProvider->user_data,
                               call = pProvider->partition](const GraphPartitionerRequest& rIn) {
            mio_plugin_graph_request request{};
            request.struct_size = sizeof(request);
            request.num_vertices = static_cast<std::int64_t>(rIn.mNumVertices);
            request.row_offsets = rIn.mpXadj;
            request.neighbours = rIn.mpAdjncy;
            request.weights = rIn.mpWeights;
            request.num_parts = rIn.mNParts;
            request.mode = rIn.mMode;
            request.imbalance = rIn.mImbalance;
            request.seed = rIn.mSeed;
            std::vector<std::int64_t> parts(rIn.mNumVertices, -1);
            plugin_run(name, [&](char* pError, std::size_t Size) {
                return call(user, &request, parts.data(), pError, Size);
            });
            for (const std::int64_t part : parts)
                if (part < 0 || part >= rIn.mNParts)
                    plugin_result_bad(name, "a part that was not asked for");
            return parts;
        };
        add_graph_partitioner(std::move(provider));
    });
}

std::int32_t plugin_register_boolean(const mio_plugin_boolean* pProvider) {
    return plugin_register(plugin_describes(pProvider) && pProvider->compute, [&] {
        BooleanProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mBoolean = [name = provider.mName, user = pProvider->user_data,
                             call = pProvider->compute](const BooleanRequest& rIn) {
            mio_plugin_boolean_request request{};
            request.struct_size = sizeof(request);
            request.op = rIn.mOp;
            request.num_points_a = static_cast<std::int64_t>(rIn.mPointsA.size());
            request.points_a = plugin_flat(rIn.mPointsA);
            request.num_triangles_a = static_cast<std::int64_t>(rIn.mTrianglesA.size());
            request.triangles_a = plugin_flat(rIn.mTrianglesA);
            request.num_points_b = static_cast<std::int64_t>(rIn.mPointsB.size());
            request.points_b = plugin_flat(rIn.mPointsB);
            request.num_triangles_b = static_cast<std::int64_t>(rIn.mTrianglesB.size());
            request.triangles_b = plugin_flat(rIn.mTrianglesB);
            const auto release = [](mio_plugin_surface& rResult) {
                plugin_host_free(rResult.points);
                plugin_host_free(rResult.triangles);
            };
            PluginResult<mio_plugin_surface, decltype(release)> result(release);
            plugin_run(name, [&](char* pError, std::size_t Size) {
                return call(user, &request, result.Get(), pError, Size);
            });
            BooleanReply out;
            out.mPoints = plugin_points(name, result->num_points, result->points);
            out.mTriangles =
                plugin_cells<3>(name, result->num_triangles, result->triangles, result->num_points);
            return out;
        };
        register_boolean_provider(std::move(provider));
    });
}

std::int32_t plugin_register_crs(const mio_plugin_crs* pProvider) {
    return plugin_register(plugin_describes(pProvider) && pProvider->transform, [&] {
        CrsProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mTransform = [name = provider.mName, user = pProvider->user_data,
                               call = pProvider->transform](const CrsRequest& rIn) {
            PluginPoints points = rIn.mPoints;
            plugin_run(name, [&](char* pError, std::size_t Size) {
                return call(user, rIn.mSourceCrs.c_str(), rIn.mTargetCrs.c_str(),
                            static_cast<std::int64_t>(points.size()),
                            points.empty() ? nullptr : points.front().data(), pError, Size);
            });
            return points;
        };
        register_crs_provider(std::move(provider));
    });
}

// --- the kinds that take a mesh -----------------------------------------------------------

std::vector<const char*> plugin_names(const std::vector<std::string>& rNames) {
    std::vector<const char*> out;
    out.reserve(rNames.size());
    for (const std::string& r_name : rNames)
        out.push_back(r_name.c_str());
    return out;
}

/// `MmgParameters` as the contract's struct, with the arrays it points to.
struct PluginRemeshParams {
    mio_plugin_remesh_params mParams{};
    std::vector<const char*> mRequired;
    std::vector<mio_plugin_local_size> mLocal;

    explicit PluginRemeshParams(const MmgParameters& rIn) : mRequired(plugin_names(rIn.mRequired)) {
        for (const MmgLocalParameter& r_local : rIn.mLocal)
            mLocal.push_back({sizeof(mio_plugin_local_size), r_local.mRegion.c_str(), r_local.mHmin,
                              r_local.mHmax, r_local.mHausd});
        mParams.struct_size = sizeof(mParams);
        mParams.hmin = rIn.mHmin;
        mParams.hmax = rIn.mHmax;
        mParams.hausd = rIn.mHausd;
        mParams.hgrad = rIn.mHgrad;
        mParams.hgradreq = rIn.mHgradreq;
        mParams.angle_detection = rIn.mAngleDetection;
        mParams.optim = rIn.mOptim;
        mParams.no_insert = rIn.mNoInsert;
        mParams.no_swap = rIn.mNoSwap;
        mParams.no_move = rIn.mNoMove;
        mParams.no_surf = rIn.mNoSurf;
        mParams.nreg = rIn.mNreg;
        mParams.opnbdy = rIn.mOpnbdy;
        mParams.verbose = rIn.mVerbose;
        mParams.mem_mb = rIn.mMem;
        mParams.num_frozen = static_cast<std::int64_t>(rIn.mFrozen.size());
        mParams.frozen = rIn.mFrozen.data();
        mParams.num_required = static_cast<std::int64_t>(mRequired.size());
        mParams.required = mRequired.data();
        mParams.num_local = static_cast<std::int64_t>(mLocal.size());
        mParams.local = mLocal.data();
    }
    PluginRemeshParams(const PluginRemeshParams&) = delete;
    PluginRemeshParams& operator=(const PluginRemeshParams&) = delete;
};

/// One call of a remesher: `rCall(mesh, params, result, report, error, size)`.
template <class F>
Mesh plugin_remesh(const std::string& rName, const Mesh& rMesh, const MmgParameters& rParameters,
                   MmgReport& rReport, std::int64_t (&rCounts)[2], F&& rCall) {
    const PluginMeshView mesh(rMesh);
    const PluginRemeshParams params(rParameters);
    const auto release_mesh = [](mio_plugin_mesh& rResult) {
        free_plugin_mesh(rResult, plugin_host_free);
    };
    const auto release_report = [](mio_plugin_remesh_report& rResult) {
        plugin_host_free(rResult.library);
        plugin_host_free(rResult.warnings);
    };
    PluginResult<mio_plugin_mesh, decltype(release_mesh)> result(release_mesh);
    PluginResult<mio_plugin_remesh_report, decltype(release_report)> report(release_report);
    plugin_run(rName, [&](char* pError, std::size_t Size) {
        return rCall(mesh.Get(), &params.mParams, result.Get(), report.Get(), pError, Size);
    });
    Mesh out = mesh_from_plugin(*result.Get());

    rReport.mStatus = report->low_failure ? MmgStatus::LowFailure : MmgStatus::Success;
    rReport.mLibrary = report->library ? report->library : rName;
    const std::string warnings = report->warnings ? report->warnings : "";
    for (std::size_t at = 0; at < warnings.size();) {
        const std::size_t end = std::min(warnings.find('\n', at), warnings.size());
        if (end > at)
            rReport.mWarnings.push_back(warnings.substr(at, end - at));
        at = end + 1;
    }
    rReport.mNumPointsIn = static_cast<std::int64_t>(rMesh.NumPoints());
    rReport.mNumPointsOut = static_cast<std::int64_t>(out.NumPoints());
    rReport.mNumElementsIn = report->num_elements_in;
    rReport.mNumElementsOut = report->num_elements_out;
    for (const auto& [r_metric, r_summary] : compute_quality(out).mMetrics)
        if (r_metric == "quality:aspect_ratio")
            rReport.mQuality = r_summary;
    rCounts[0] = report->num_subdomains;
    rCounts[1] = report->num_holes;
    return out;
}

std::int32_t plugin_register_remesher(const mio_plugin_remesher* pProvider) {
    return plugin_register(plugin_describes(pProvider), [&] {
        RemesherProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mElas = pProvider->move != nullptr;
        provider.mIndexBits = pProvider->index_bits;
        const std::string name = provider.mName;
        void* const p_user = pProvider->user_data;
        // What the plugin leaves out is refused by name, not reported as "no MMG".
        const auto missing = [&name](const char* pOp) {
            return [what = "the remesher '" + name + "' was built without " + pOp]() {
                throw Unsupported(what);
            };
        };
        provider.mAdapt = [refuse = missing("adapt")](auto&&...) -> AdaptResult {
            refuse();
            return {};
        };
        provider.mDiscretizeLevelset = [refuse = missing("discretize_levelset")](
                                           auto&&...) -> DiscretizeLevelsetResult {
            refuse();
            return {};
        };
        provider.mMeshDomain = [refuse = missing("mesh_domain")](auto&&...) -> MeshDomainResult {
            refuse();
            return {};
        };
        provider.mMove = [refuse = missing("move (for MMG: ELAS)")](auto&&...) -> AdaptResult {
            refuse();
            return {};
        };
        if (pProvider->adapt)
            provider.mAdapt = [name, p_user, call = pProvider->adapt](const Mesh& rMesh,
                                                                      const AdaptOptions& rIn) {
                const mio_plugin_adapt_opts opts{sizeof(opts), rIn.mHsiz, rIn.mSize.c_str(),
                                                 rIn.mMetric.c_str()};
                AdaptResult out;
                std::int64_t counts[2];
                out.mMesh = plugin_remesh(name, rMesh, rIn.mParameters, out.mReport, counts,
                                          [&](auto pMesh, auto pParams, auto... Rest) {
                                              return call(p_user, pMesh, pParams, &opts, Rest...);
                                          });
                return out;
            };
        if (pProvider->discretize_levelset)
            provider.mDiscretizeLevelset = [name, p_user, call = pProvider->discretize_levelset](
                                               const Mesh& rMesh,
                                               const DiscretizeLevelsetOptions& rIn) {
                std::vector<mio_plugin_material> materials;
                materials.reserve(rIn.mMaterials.size());
                for (const MmgMaterial& r_material : rIn.mMaterials)
                    materials.push_back({sizeof(mio_plugin_material), r_material.mRef,
                                         r_material.mRefInside, r_material.mRefOutside,
                                         r_material.mSplit, 0});
                const mio_plugin_levelset_opts opts{sizeof(opts),
                                                    rIn.mLevelSet.c_str(),
                                                    rIn.mIsovalue,
                                                    rIn.mRemoveSmallComponents,
                                                    static_cast<std::int64_t>(materials.size()),
                                                    materials.data()};
                DiscretizeLevelsetResult out;
                std::int64_t counts[2];
                out.mMesh = plugin_remesh(name, rMesh, rIn.mParameters, out.mReport, counts,
                                          [&](auto pMesh, auto pParams, auto... Rest) {
                                              return call(p_user, pMesh, pParams, &opts, Rest...);
                                          });
                return out;
            };
        if (pProvider->mesh_domain)
            provider.mMeshDomain = [name, p_user, call = pProvider->mesh_domain](
                                       const Mesh& rBoundary, const MeshDomainOptions& rIn) {
                const mio_plugin_domain_opts opts{
                    sizeof(opts), rIn.mHsiz, rIn.mSize.c_str(),
                    static_cast<std::int64_t>(rIn.mHoles.size() / 2), rIn.mHoles.data()};
                MeshDomainResult out;
                std::int64_t counts[2];
                out.mMesh = plugin_remesh(name, rBoundary, rIn.mParameters, out.mReport, counts,
                                          [&](auto pMesh, auto pParams, auto... Rest) {
                                              return call(p_user, pMesh, pParams, &opts, Rest...);
                                          });
                out.mNumSubdomains = counts[0];
                out.mNumHoles = counts[1];
                return out;
            };
        if (pProvider->move)
            provider.mMove = [name, p_user, call = pProvider->move](const Mesh& rMesh,
                                                                    const MoveOptions& rIn) {
                const std::vector<const char*> moving = plugin_names(rIn.mMoving);
                const mio_plugin_move_opts opts{sizeof(opts),
                                                rIn.mDisplacement.c_str(),
                                                static_cast<std::int64_t>(moving.size()),
                                                moving.data(),
                                                rIn.mLagrangian,
                                                0};
                AdaptResult out;
                std::int64_t counts[2];
                out.mMesh = plugin_remesh(name, rMesh, rIn.mParameters, out.mReport, counts,
                                          [&](auto pMesh, auto pParams, auto... Rest) {
                                              return call(p_user, pMesh, pParams, &opts, Rest...);
                                          });
                return out;
            };
        register_remesher(std::move(provider));
    });
}

std::int32_t plugin_register_openvdb(const mio_plugin_openvdb* pProvider) {
    return plugin_register(plugin_describes(pProvider) && pProvider->read && pProvider->write, [&] {
        OpenVdbProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mRead = [name = provider.mName, user = pProvider->user_data,
                          call = pProvider->read](const std::string& rPath) {
            const auto release = [](mio_plugin_mesh& rResult) {
                free_plugin_mesh(rResult, plugin_host_free);
            };
            PluginResult<mio_plugin_mesh, decltype(release)> result(release);
            plugin_run(name, [&](char* pError, std::size_t Size) {
                return call(user, rPath.c_str(), result.Get(), pError, Size);
            });
            return mesh_from_plugin(*result.Get());
        };
        provider.mWrite = [name = provider.mName, user = pProvider->user_data,
                           call = pProvider->write](const std::string& rPath, const Mesh& rMesh) {
            const PluginMeshView mesh(rMesh);
            plugin_run(name, [&](char* pError, std::size_t Size) {
                return call(user, rPath.c_str(), mesh.Get(), pError, Size);
            });
        };
        register_openvdb_provider(std::move(provider));
    });
}

/// @p rMesh as the contract can carry it: blocks of rows of many lengths become
/// triangles and tetrahedra, which look the same.
Mesh plugin_viewable(const Mesh& rMesh) {
    ConvertCellsOptions options;
    options.mMode = ConvertCellsMode::Simplexify;
    return convert_cells(rMesh, options).mMesh;
}
bool plugin_is_ragged(const Mesh& rMesh) {
    for (const auto cells : rMesh.CellRange())
        if (cells.IsRagged())
            return true;
    return false;
}

mio_plugin_view_opts plugin_view_opts(const ViewerOptions& rOptions) {
    return {sizeof(mio_plugin_view_opts),
            rOptions.mKind.c_str(),
            rOptions.mColorBy.c_str(),
            rOptions.mName.c_str(),
            rOptions.mWidth,
            rOptions.mHeight,
            rOptions.mTransparent,
            0};
}

/// Hands the mesh and the options of a viewer to @p rCall as the contract's structs.
template <class F>
void plugin_show(const std::string& rName, const Mesh& rMesh, const ViewerOptions& rOptions,
                 const F& rCall) {
    if (plugin_is_ragged(rMesh))
        return plugin_show(rName, plugin_viewable(rMesh), rOptions, rCall);
    const PluginMeshView mesh(rMesh);
    const mio_plugin_view_opts opts = plugin_view_opts(rOptions);
    plugin_run(rName, [&](char* pError, std::size_t Size) {
        return rCall(mesh.Get(), &opts, pError, Size);
    });
}

std::int32_t plugin_register_viewer(const mio_plugin_viewer* pProvider) {
    return plugin_register(plugin_describes(pProvider) && pProvider->view, [&] {
        ViewerProvider provider;
        provider.mName = pProvider->name;
        provider.mVersion = plugin_version(pProvider->version);
        provider.mView = [name = provider.mName, user = pProvider->user_data,
                          call = pProvider->view](const Mesh& rMesh, const ViewerOptions& rIn) {
            plugin_show(name, rMesh, rIn, [&](auto pMesh, auto pOpts, char* pError, auto Size) {
                return call(user, pMesh, pOpts, pError, Size);
            });
        };
        if (pProvider->screenshot)
            provider.mScreenshot = [name = provider.mName, user = pProvider->user_data,
                                    call = pProvider->screenshot](const Mesh& rMesh,
                                                                  const ViewerOptions& rIn,
                                                                  const std::string& rPath) {
                plugin_show(name, rMesh, rIn, [&](auto pMesh, auto pOpts, char* pError, auto Size) {
                    return call(user, pMesh, pOpts, rPath.c_str(), pError, Size);
                });
            };
        add_viewer(std::move(provider));
    });
}

}  // namespace

const mio_plugin_host& c_plugin_host() noexcept {
    static const mio_plugin_host s_host{sizeof(mio_plugin_host),
                                        MIO_PLUGIN_API_VERSION,
                                        0,
                                        MESHIOPLUSPLUS_VERSION_STRING,
                                        plugin_host_alloc,
                                        plugin_host_free,
                                        plugin_host_log,
                                        plugin_register_tet,
                                        plugin_register_quad,
                                        plugin_register_partitioner,
                                        plugin_register_boolean,
                                        plugin_register_crs,
                                        plugin_register_remesher,
                                        plugin_register_openvdb,
                                        plugin_register_viewer};
    return s_host;
}

}  // namespace meshioplusplus::detail
