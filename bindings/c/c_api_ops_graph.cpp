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
#include "c_api_internal.hpp"

#include "meshioplusplus/operations/multiscale_graph.hpp"

using namespace meshioplusplus::capi;

struct mio_multiscale_graph {
    meshioplusplus::MultiscaleGraph mGraph;
};

namespace {

/// One array of a level by its name; NULL when no array has it.
const meshioplusplus::NDArray* capi_msg_array(const mio_multiscale_graph& rGraph, int64_t Level,
                                              const std::string& rName) {
    const auto& r_levels = rGraph.mGraph.mLevels;
    if (Level < 0 || static_cast<std::size_t>(Level) >= r_levels.size())
        throw std::invalid_argument("meshio++: multiscale_graph: no level " +
                                    std::to_string(Level));
    const meshioplusplus::MultiscaleGraphLevel& r_level = r_levels[static_cast<std::size_t>(Level)];
    if (rName == "points")
        return &r_level.mPoints;
    if (rName == "edge_index")
        return &r_level.mEdgeIndex;
    if (rName == "edge_features")
        return &r_level.mEdgeFeatures;
    if (rName == "ids")
        return &r_level.mIds;
    if (rName == "indptr")
        return &r_level.mIndptr;
    if (rName == "indices")
        return &r_level.mIndices;
    if (rName == "weights")
        return &r_level.mWeights;
    if (rName == "world_edge_index" && Level == 0)
        return &rGraph.mGraph.mWorldEdgeIndex;
    if (rName == "world_edge_features" && Level == 0)
        return &rGraph.mGraph.mWorldEdgeFeatures;
    throw std::invalid_argument("meshio++: multiscale_graph: level " + std::to_string(Level) +
                                " has no array '" + rName + "'");
}

/// The array's data as @p T and its shape; `*rows` is -1 when it is absent, -2 on failure.
template <class T>
const T* capi_msg_data(const mio_multiscale_graph* pGraph, int64_t Level, const char* pName,
                       meshioplusplus::DType Type, int64_t* pRows, int64_t* pCols) {
    if (pRows)
        *pRows = -2;
    if (pCols)
        *pCols = 0;
    return capi_guarded_null<const T>([&]() -> const T* {
        capi_require(pGraph, "meshio++: the multiscale graph is NULL");
        capi_require(pName, "meshio++: the array name is NULL");
        const meshioplusplus::NDArray* p_array = capi_msg_array(*pGraph, Level, pName);
        const std::vector<std::size_t>& r_shape = p_array->Shape();
        if (r_shape.empty()) {  // absent
            if (pRows)
                *pRows = -1;
            return nullptr;
        }
        if (p_array->Dtype() != Type)
            throw std::invalid_argument("meshio++: multiscale_graph: '" + std::string(pName) +
                                        "' holds the other type");
        if (pRows)
            *pRows = static_cast<int64_t>(r_shape[0]);
        if (pCols)
            *pCols = r_shape.size() > 1 ? static_cast<int64_t>(r_shape[1]) : 1;
        return p_array->As<T>();
    });
}

}  // namespace

extern "C" {

mio_multiscale_graph* mio_multiscale_graph_create(const mio_mesh* mesh, const char* coarsening,
                                                  const char* kind, int64_t num_levels,
                                                  double ratio, int32_t edge_features,
                                                  double world_radius) {
    return capi_guarded_null<mio_multiscale_graph>([&]() -> mio_multiscale_graph* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::MultiscaleGraphOptions options;
        options.mNumLevels = num_levels;
        options.mCoarsening = meshioplusplus::multiscale_coarsening_from_name(
            coarsening && *coarsening ? coarsening : "bistride");
        if (kind && *kind)
            options.mKind = meshioplusplus::adjacency_kind_from_name(kind);
        else if (options.mCoarsening == meshioplusplus::MultiscaleCoarsening::Agglomerate)
            options.mKind = meshioplusplus::AdjacencyKind::Cell;
        options.mRatio = ratio;
        options.mEdgeFeatures = edge_features != 0;
        options.mWorldRadius = world_radius;
        return new mio_multiscale_graph{meshioplusplus::multiscale_graph(mesh->mMesh, options)};
    });
}

int64_t mio_multiscale_graph_num_levels(const mio_multiscale_graph* graph) {
    return graph ? static_cast<int64_t>(graph->mGraph.mLevels.size()) : 0;
}

const int64_t* mio_multiscale_graph_ints(const mio_multiscale_graph* graph, int64_t level,
                                         const char* name, int64_t* rows, int64_t* cols) {
    return capi_msg_data<int64_t>(graph, level, name, meshioplusplus::DType::Int64, rows, cols);
}

const double* mio_multiscale_graph_reals(const mio_multiscale_graph* graph, int64_t level,
                                         const char* name, int64_t* rows, int64_t* cols) {
    return capi_msg_data<double>(graph, level, name, meshioplusplus::DType::Float64, rows, cols);
}

void mio_multiscale_graph_free(mio_multiscale_graph* graph) {
    delete graph;
}

}  // extern "C"
