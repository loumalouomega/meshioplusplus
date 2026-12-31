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

// The Arrow C Data Interface entry points: see the section of that name in
// meshioplusplus.h, and arrow_c_data.hpp for the export itself.

// System includes
#include <cstdint>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "c_api_internal.hpp"
#include "meshioplusplus/arrow_c_data.hpp"

using namespace meshioplusplus::capi;

namespace {

using meshioplusplus::NDArray;

// What an export holds: the slot the mesh is moved into when its handle goes
// (or replaces an array) first. Exports of one mesh may run at once.
meshioplusplus::ArrowOwner capi_arrow_owner(const mio_mesh& rMesh) {
    static std::mutex mutex;
    const std::scoped_lock lock(mutex);
    if (!rMesh.mpExported)
        rMesh.mpExported = std::make_shared<meshioplusplus::Mesh>();
    return rMesh.mpExported;
}

NDArray capi_arrow_view(const NDArray& rArray) {
    // MakeView takes a writable pointer for the callers that write through it.
    return NDArray::MakeView(rArray.Dtype(), rArray.Shape(),
                             const_cast<std::byte*>(rArray.Data()));  // NOLINT(*-const-cast)
}

mio_status capi_arrow_no_rows() {
    return fail(MIO_ERR_UNSUPPORTED,
                "meshio++: Arrow: field data have no rows; use MIO_DATA_POINT or MIO_DATA_CELL");
}

}  // namespace

extern "C" {

mio_status mio_mesh_export_points_arrow(const mio_mesh* mesh, struct ArrowSchema* schema,
                                        struct ArrowArray* array) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && schema && array, "mesh/schema/array");
        meshioplusplus::export_ndarray_to_arrow(mesh->mMesh.Points(), capi_arrow_owner(*mesh),
                                                schema, array);
        return MIO_OK;
    });
}

mio_status mio_mesh_export_cells_arrow(const mio_mesh* mesh, int64_t block,
                                       struct ArrowSchema* schema, struct ArrowArray* array) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && schema && array, "mesh/schema/array");
        if (block < 0 || static_cast<std::size_t>(block) >= mesh->mMesh.NumCellBlocks())
            return fail(MIO_ERR_NOT_FOUND,
                        "meshio++: cell block " + std::to_string(block) + " out of range");
        meshioplusplus::export_cells_to_arrow(mesh->mMesh, static_cast<std::size_t>(block),
                                              capi_arrow_owner(*mesh), schema, array);
        return MIO_OK;
    });
}

mio_status mio_mesh_export_data_arrow(const mio_mesh* mesh, mio_data_location location,
                                      const char* name, int64_t block, struct ArrowSchema* schema,
                                      struct ArrowArray* array) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && schema && array, "mesh/schema/array");
        if (location != MIO_DATA_POINT && location != MIO_DATA_CELL)
            return capi_arrow_no_rows();
        const meshioplusplus::Mesh& r_mesh = mesh->mMesh;
        const bool points = location == MIO_DATA_POINT;
        const char* label = points ? "point_data" : "cell_data";
        if (!points && (block < 0 || static_cast<std::size_t>(block) >= r_mesh.NumCellBlocks()))
            return fail(MIO_ERR_NOT_FOUND,
                        "meshio++: cell block " + std::to_string(block) + " out of range");
        const auto b = static_cast<std::size_t>(points ? 0 : block);
        const auto has = [&](const std::string& rName) {
            return points ? r_mesh.HasPointData(rName)
                          : r_mesh.HasCellData(rName) && b < r_mesh.CellDataNumBlocks(rName);
        };
        const auto get = [&](const std::string& rName) -> const NDArray& {
            return points ? r_mesh.PointData(rName) : r_mesh.CellData(rName, b);
        };
        if (name) {
            if (!has(name))
                return fail(MIO_ERR_NOT_FOUND,
                            std::string("meshio++: no ") + label + " named '" + name + "'");
            meshioplusplus::export_ndarray_to_arrow(get(name), capi_arrow_owner(*mesh), schema,
                                                    array);
            return MIO_OK;
        }
        std::vector<meshioplusplus::ArrowColumn> columns;
        for (const std::string& r_name : points ? r_mesh.PointDataNames() : r_mesh.CellDataNames())
            if (has(r_name))
                columns.push_back({r_name, capi_arrow_view(get(r_name)), {}});
        meshioplusplus::export_columns_to_arrow(std::move(columns), {}, capi_arrow_owner(*mesh),
                                                schema, array);
        return MIO_OK;
    });
}

mio_status mio_mesh_import_data_arrow(mio_mesh* mesh, mio_data_location location, const char* name,
                                      struct ArrowSchema* schema, struct ArrowArray* array) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && schema && array, "mesh/schema/array");
        if (location != MIO_DATA_POINT && location != MIO_DATA_CELL)
            return capi_arrow_no_rows();
        const bool points = location == MIO_DATA_POINT;

        // The rows an array of this name needs, or -1 when there is no block
        // left to append to. Every name is checked before anything is consumed.
        const auto check = [&](const std::string& rName) -> mio_status {
            if (rName.empty())
                return fail(MIO_ERR_INVALID_ARG, "meshio++: Arrow: a field has no name");
            std::size_t rows = mesh->mMesh.NumPoints();
            if (!points) {
                const std::size_t next =
                    mesh->mMesh.HasCellData(rName) ? mesh->mMesh.CellDataNumBlocks(rName) : 0;
                if (next >= mesh->mMesh.NumCellBlocks())
                    return fail(MIO_ERR_INVALID_ARG, "meshio++: cell_data '" + rName +
                                                         "' already has one array per cell block");
                rows = mesh->mMesh.Cells(next).NumCells();
            }
            if (array->length != static_cast<std::int64_t>(rows))
                return fail(MIO_ERR_INVALID_ARG, "meshio++: Arrow: '" + rName + "' has " +
                                                     std::to_string(array->length) + " rows, not " +
                                                     std::to_string(rows));
            return MIO_OK;
        };
        const auto put = [&](const std::string& rName, NDArray Array) {
            if (points)
                capi_put_point_data(*mesh, rName, std::move(Array));
            else
                mesh->mMesh.AppendCellData(rName, std::move(Array));
        };

        if (name) {
            const mio_status status = check(name);
            if (status != MIO_OK)
                return status;
            put(name, meshioplusplus::import_ndarray_from_arrow(schema, array));
            return MIO_OK;
        }
        std::set<std::string> names;
        for (std::int64_t i = 0; schema->children && i < schema->n_children; ++i) {
            const char* p_name = schema->children[i]->name;
            const std::string field = p_name ? p_name : "";
            const mio_status status = check(field);
            if (status != MIO_OK)
                return status;
            if (!names.insert(field).second)
                return fail(MIO_ERR_INVALID_ARG,
                            "meshio++: Arrow: two fields are named '" + field + "'");
        }
        for (auto& [r_name, r_array] : meshioplusplus::import_columns_from_arrow(schema, array))
            put(r_name, std::move(r_array));
        return MIO_OK;
    });
}

}  // extern "C"
