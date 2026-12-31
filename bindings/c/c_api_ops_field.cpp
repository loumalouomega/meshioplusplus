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

using namespace meshioplusplus::capi;

extern "C" {
/* --- data operations ---------------------------------------------------- */

/* The C enums duplicate the C++ ones, so pin every value: drift becomes a
 * compile error rather than a silently wrong argument (the same discipline the
 * MIO_CELL_TYPES X-macro applies to the cell-type list). */
static_assert(static_cast<int>(meshioplusplus::DataLocation::Point) == MIO_DATA_POINT);
static_assert(static_cast<int>(meshioplusplus::DataLocation::Cell) == MIO_DATA_CELL);
static_assert(static_cast<int>(meshioplusplus::DataLocation::Field) == MIO_DATA_FIELD);
static_assert(static_cast<int>(meshioplusplus::CellPointWeight::Uniform) == MIO_WEIGHT_UNIFORM);
static_assert(static_cast<int>(meshioplusplus::CellPointWeight::Measure) == MIO_WEIGHT_MEASURE);
static_assert(static_cast<int>(meshioplusplus::ConditionMode::Clamp) == MIO_COND_CLAMP);
static_assert(static_cast<int>(meshioplusplus::ConditionMode::Normalize) == MIO_COND_NORMALIZE);
static_assert(static_cast<int>(meshioplusplus::ConditionMode::Standardize) == MIO_COND_STANDARDIZE);
static_assert(static_cast<int>(meshioplusplus::ConditionScope::Component) == MIO_SCOPE_COMPONENT);
static_assert(static_cast<int>(meshioplusplus::ConditionScope::Magnitude) == MIO_SCOPE_MAGNITUDE);
static_assert(static_cast<int>(meshioplusplus::NanPolicy::Ignore) == MIO_NAN_IGNORE);
static_assert(static_cast<int>(meshioplusplus::NanPolicy::Replace) == MIO_NAN_REPLACE);
static_assert(static_cast<int>(meshioplusplus::NanPolicy::Fail) == MIO_NAN_FAIL);

}  // extern "C"

namespace {

/* Turn the (names, count) pair the ABI uses into a vector, rejecting a NULL
 * entry rather than dereferencing it. */
static std::vector<std::string> data_name_list(const char* const* pNames, int64_t count) {
    if (count < 0)
        throw meshioplusplus::ReadError("meshio++: name count is negative");
    if (count > 0 && !pNames)
        throw meshioplusplus::ReadError("meshio++: names is NULL but count > 0");
    std::vector<std::string> out;
    out.reserve(static_cast<std::size_t>(count));
    for (int64_t i = 0; i < count; ++i) {
        if (!pNames[i])
            throw meshioplusplus::ReadError("meshio++: names[" + std::to_string(i) + "] is NULL");
        out.emplace_back(pNames[i]);
    }
    return out;
}

meshioplusplus::DataLocation data_location_of(mio_data_location loc) {
    switch (loc) {
        case MIO_DATA_POINT:
            return meshioplusplus::DataLocation::Point;
        case MIO_DATA_CELL:
            return meshioplusplus::DataLocation::Cell;
        case MIO_DATA_FIELD:
            return meshioplusplus::DataLocation::Field;
    }
    throw meshioplusplus::ReadError("meshio++: invalid data location");
}

}  // namespace

extern "C" {

mio_mesh* mio_data_drop(const mio_mesh* mesh, mio_data_location location, const char* const* names,
                        int64_t count, int ignore_missing) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_mesh{meshioplusplus::data_drop(mesh->mMesh, data_location_of(location),
                                                      data_name_list(names, count),
                                                      ignore_missing != 0)};
    });
}

mio_mesh* mio_data_keep(const mio_mesh* mesh, mio_data_location location, const char* const* names,
                        int64_t count, int ignore_missing) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_mesh{meshioplusplus::data_keep(mesh->mMesh, data_location_of(location),
                                                      data_name_list(names, count),
                                                      ignore_missing != 0)};
    });
}

mio_mesh* mio_data_rename(const mio_mesh* mesh, mio_data_location location, const char* from_name,
                          const char* to_name) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !from_name || !to_name)
            throw meshioplusplus::ReadError("meshio++: mesh/from_name/to_name is NULL");
        return new mio_mesh{meshioplusplus::data_rename(mesh->mMesh, data_location_of(location),
                                                        from_name, to_name)};
    });
}

mio_mesh* mio_sets_to_data(const mio_mesh* mesh, mio_data_location location, const char* data_name,
                           const char* join_char, const char* const* order, int64_t count) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh)
            throw std::invalid_argument("meshio++: sets_to_data: mesh is NULL");
        return new mio_mesh{meshioplusplus::sets_to_data(
            mesh->mMesh, data_location_of(location),
            data_name ? std::optional<std::string>(data_name) : std::nullopt,
            join_char ? join_char : "-", data_name_list(order, count))};
    });
}

mio_mesh* mio_data_to_sets(const mio_mesh* mesh, mio_data_location location, const char* key) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !key)
            throw std::invalid_argument("meshio++: data_to_sets: mesh/key is NULL");
        return new mio_mesh{
            meshioplusplus::data_to_sets(mesh->mMesh, data_location_of(location), key)};
    });
}

mio_mesh* mio_data_point_to_cell(const mio_mesh* mesh, const char* const* names, int64_t count,
                                 const char* suffix) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::DataAverageOptions opts;
        opts.names = data_name_list(names, count);
        opts.suffix = suffix ? suffix : "";
        return new mio_mesh{meshioplusplus::point_data_to_cell_data(mesh->mMesh, opts)};
    });
}

mio_mesh* mio_data_cell_to_point(const mio_mesh* mesh, const char* const* names, int64_t count,
                                 mio_cell_point_weight weight, const char* suffix) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::DataAverageOptions opts;
        opts.names = data_name_list(names, count);
        opts.weight = weight == MIO_WEIGHT_MEASURE ? meshioplusplus::CellPointWeight::Measure
                                                   : meshioplusplus::CellPointWeight::Uniform;
        opts.suffix = suffix ? suffix : "";
        return new mio_mesh{meshioplusplus::cell_data_to_point_data(mesh->mMesh, opts)};
    });
}

mio_mesh* mio_data_calc(const mio_mesh* mesh, const char* expression, mio_data_location location,
                        const char* output_name, int overwrite) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!mesh || !expression || !output_name)
            throw meshioplusplus::ReadError("meshio++: mesh/expression/output_name is NULL");
        meshioplusplus::DataCalcOptions opts;
        opts.location = data_location_of(location);
        opts.output = output_name;
        opts.overwrite = overwrite != 0;
        return new mio_mesh{meshioplusplus::data_calc(mesh->mMesh, expression, opts)};
    });
}

mio_mesh* mio_data_condition(const mio_mesh* mesh, mio_data_location location,
                             const char* const* names, int64_t count, mio_condition_mode mode,
                             double lo, double hi, mio_condition_scope scope,
                             mio_nan_policy nan_policy, double nan_replacement,
                             const char* suffix) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::DataConditionOptions opts;
        opts.location = data_location_of(location);
        opts.names = data_name_list(names, count);
        opts.mode = static_cast<meshioplusplus::ConditionMode>(mode);
        opts.scope = static_cast<meshioplusplus::ConditionScope>(scope);
        opts.lo = lo;
        opts.hi = hi;
        opts.nan_policy = static_cast<meshioplusplus::NanPolicy>(nan_policy);
        opts.nan_replacement = nan_replacement;
        opts.suffix = suffix ? suffix : "";
        return new mio_mesh{meshioplusplus::data_condition(mesh->mMesh, opts)};
    });
}

mio_mesh* mio_tensor_invariants(const mio_mesh* mesh, mio_data_location location,
                                const char* const* names, int64_t count, int outputs,
                                const char* prefix, const char* suffix, int overwrite) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::TensorInvariantsOptions opts;
        opts.location = data_location_of(location);
        opts.names = data_name_list(names, count);
        opts.outputs =
            static_cast<meshioplusplus::TensorInvariant>(outputs == 0 ? MIO_TINV_ALL : outputs);
        opts.prefix = prefix ? prefix : "";
        opts.suffix = suffix ? suffix : "";
        opts.overwrite = overwrite != 0;
        return new mio_mesh{meshioplusplus::tensor_invariants(mesh->mMesh, opts)};
    });
}

mio_data_info* mio_data_info_create(const mio_mesh* mesh) {
    return capi_guarded_null<mio_data_info>([&]() -> mio_data_info* {
        capi_require(mesh, "meshio++: mesh is NULL");
        return new mio_data_info{meshioplusplus::data_info(mesh->mMesh)};
    });
}

int64_t mio_data_info_count(const mio_data_info* info) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(info, "meshio++: info is NULL");
        return static_cast<int64_t>(info->mReport.mArrays.size());
    });
}

int64_t mio_data_info_name(const mio_data_info* info, int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(info, "meshio++: info is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= info->mReport.mArrays.size())
            throw meshioplusplus::ReadError("meshio++: data array index out of range");
        return copy_string(info->mReport.mArrays[static_cast<std::size_t>(index)].mName, buf,
                           buflen);
    });
}

mio_status mio_data_info_entry(const mio_data_info* info, int64_t index, mio_data_array_info* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(info, "info");
        capi_require_arg(out, "out");
        if (index < 0 || static_cast<std::size_t>(index) >= info->mReport.mArrays.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: data array index out of range");
        const meshioplusplus::DataArrayInfo& a =
            info->mReport.mArrays[static_cast<std::size_t>(index)];
        out->location = static_cast<int>(a.mLocation);
        out->dtype = static_cast<int>(a.mDtype);
        out->num_blocks = a.mNumBlocks;
        out->num_entries = a.mNumEntries;
        out->num_components = a.mNumComponents;
        out->num_values = a.mNumValues;
        out->min = a.mMin;
        out->max = a.mMax;
        out->mean = a.mMean;
        out->num_nan = a.mNumNan;
        out->num_inf = a.mNumInf;
        out->num_finite = a.mNumFinite;
        out->inconsistent_blocks = a.mInconsistentBlocks ? 1 : 0;
        return MIO_OK;
    });
}

mio_status mio_data_info_component(const mio_data_info* info, int64_t index, int64_t comp,
                                   double* min, double* max, double* mean) {
    return guarded([&]() -> mio_status {
        capi_require_arg(info, "info");
        if (index < 0 || static_cast<std::size_t>(index) >= info->mReport.mArrays.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: data array index out of range");
        const meshioplusplus::DataArrayInfo& a =
            info->mReport.mArrays[static_cast<std::size_t>(index)];
        if (comp < 0 || static_cast<std::size_t>(comp) >= a.mMinPerComponent.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: component index out of range");
        const std::size_t k = static_cast<std::size_t>(comp);
        if (min)
            *min = a.mMinPerComponent[k];
        if (max)
            *max = a.mMaxPerComponent[k];
        if (mean)
            *mean = a.mMeanPerComponent[k];
        return MIO_OK;
    });
}

void mio_data_info_free(mio_data_info* info) {
    delete info;
}

mio_data_integrate* mio_data_integrate_create(const mio_mesh* mesh, const char* const* names,
                                              int64_t count) {
    return capi_guarded_null<mio_data_integrate>([&]() -> mio_data_integrate* {
        capi_require(mesh, "meshio++: mesh is NULL");
        meshioplusplus::DataIntegrateOptions opts;
        if (names) {
            for (int64_t i = 0; i < count; ++i)
                opts.mArrayNames.emplace_back(names[i] ? names[i] : "");
        }
        return new mio_data_integrate{meshioplusplus::data_integrate(mesh->mMesh, opts)};
    });
}

int64_t mio_data_integrate_count(const mio_data_integrate* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return static_cast<int64_t>(result->mReport.mArrays.size());
    });
}

int64_t mio_data_integrate_name(const mio_data_integrate* result, int64_t index, char* buf,
                                int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mReport.mArrays.size())
            throw meshioplusplus::ReadError("meshio++: array index out of range");
        return copy_string(result->mReport.mArrays[static_cast<std::size_t>(index)].mName, buf,
                           buflen);
    });
}

}  // extern "C"

namespace {
mio_status fill_field_integral_info(const meshioplusplus::FieldIntegralRegion& rRegion,
                                    mio_field_integral_info* out) {
    capi_require_arg(out, "out");
    out->num_components = static_cast<int64_t>(rRegion.mTotalPerComponent.size());
    out->num_cells = rRegion.mNumCells;
    out->num_skipped = rRegion.mNumSkipped;
    return MIO_OK;
}

mio_status fill_field_integral_component(const meshioplusplus::FieldIntegralRegion& rRegion,
                                         int64_t comp, double* total, double* mean,
                                         double* domain_measure, int64_t* num_nan) {
    if (comp < 0 || static_cast<std::size_t>(comp) >= rRegion.mTotalPerComponent.size())
        return fail(MIO_ERR_INVALID_ARG, "meshio++: component index out of range");
    const std::size_t k = static_cast<std::size_t>(comp);
    if (total)
        *total = rRegion.mTotalPerComponent[k];
    if (mean)
        *mean = rRegion.mMeanPerComponent[k];
    if (domain_measure)
        *domain_measure = rRegion.mDomainMeasurePerComponent[k];
    if (num_nan)
        *num_nan = rRegion.mNumNanPerComponent[k];
    return MIO_OK;
}
}  // namespace

extern "C" {

mio_status mio_data_integrate_entry(const mio_data_integrate* result, int64_t index,
                                    mio_field_integral_info* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mReport.mArrays.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: array index out of range");
        return fill_field_integral_info(
            result->mReport.mArrays[static_cast<std::size_t>(index)].mDomain, out);
    });
}

mio_status mio_data_integrate_component(const mio_data_integrate* result, int64_t index,
                                        int64_t comp, double* total, double* mean,
                                        double* domain_measure, int64_t* num_nan) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mReport.mArrays.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: array index out of range");
        return fill_field_integral_component(
            result->mReport.mArrays[static_cast<std::size_t>(index)].mDomain, comp, total, mean,
            domain_measure, num_nan);
    });
}

int64_t mio_data_integrate_region_count(const mio_data_integrate* result, int64_t index) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mReport.mArrays.size())
            throw meshioplusplus::ReadError("meshio++: array index out of range");
        return static_cast<int64_t>(
            result->mReport.mArrays[static_cast<std::size_t>(index)].mRegions.size());
    });
}

int64_t mio_data_integrate_region_name(const mio_data_integrate* result, int64_t index,
                                       int64_t region, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mReport.mArrays.size())
            throw meshioplusplus::ReadError("meshio++: array index out of range");
        const auto& regions = result->mReport.mArrays[static_cast<std::size_t>(index)].mRegions;
        if (region < 0 || static_cast<std::size_t>(region) >= regions.size())
            throw meshioplusplus::ReadError("meshio++: region index out of range");
        return copy_string(regions[static_cast<std::size_t>(region)].mName, buf, buflen);
    });
}

mio_status mio_data_integrate_region_entry(const mio_data_integrate* result, int64_t index,
                                           int64_t region, mio_field_integral_info* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mReport.mArrays.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: array index out of range");
        const auto& regions = result->mReport.mArrays[static_cast<std::size_t>(index)].mRegions;
        if (region < 0 || static_cast<std::size_t>(region) >= regions.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: region index out of range");
        return fill_field_integral_info(regions[static_cast<std::size_t>(region)], out);
    });
}

mio_status mio_data_integrate_region_component(const mio_data_integrate* result, int64_t index,
                                               int64_t region, int64_t comp, double* total,
                                               double* mean, double* domain_measure,
                                               int64_t* num_nan) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (index < 0 || static_cast<std::size_t>(index) >= result->mReport.mArrays.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: array index out of range");
        const auto& regions = result->mReport.mArrays[static_cast<std::size_t>(index)].mRegions;
        if (region < 0 || static_cast<std::size_t>(region) >= regions.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: region index out of range");
        return fill_field_integral_component(regions[static_cast<std::size_t>(region)], comp, total,
                                             mean, domain_measure, num_nan);
    });
}

void mio_data_integrate_free(mio_data_integrate* result) {
    delete result;
}

mio_status mio_quality_counts(const mio_mesh* mesh, int64_t* num_cells, int64_t* num_inverted,
                              int64_t* num_degenerate) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        meshioplusplus::QualityReport rep = meshioplusplus::compute_quality(mesh->mMesh);
        if (num_cells)
            *num_cells = rep.mNumCells;
        if (num_inverted)
            *num_inverted = rep.mNumInverted;
        if (num_degenerate)
            *num_degenerate = rep.mNumDegenerate;
        return MIO_OK;
    });
}

int64_t mio_sniff_format(const char* path, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(path, "meshio++: path is NULL");
        return copy_string(meshioplusplus::sniff_format(path), buf, buflen);
    });
}

int64_t mio_detect(const char* path, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(path, "meshio++: path is NULL");
        return copy_string(meshioplusplus::detect_format_text(path), buf, buflen);
    });
}

mio_reorder_result* mio_reorder(const mio_mesh* mesh, const char* method) {
    return capi_guarded_null<mio_reorder_result>([&]() -> mio_reorder_result* {
        capi_require(mesh, "meshio++: mesh is NULL");
        capi_require(method, "meshio++: method is NULL");
        meshioplusplus::ReorderResult res =
            meshioplusplus::reorder(mesh->mMesh, meshioplusplus::reorder_method_from_name(method));
        auto* out =
            new mio_reorder_result{mio_mesh{std::move(res.mMesh)}, std::move(res.mNodePermutation),
                                   std::move(res.mCellPermutations)};
        return out;
    });
}

const mio_mesh* mio_reorder_result_mesh(const mio_reorder_result* result) {
    return result ? &result->mMesh : nullptr;
}

mio_status mio_reorder_result_node_perm(const mio_reorder_result* result, const void** data,
                                        mio_dtype* dtype, int64_t* n) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        const NDArray& a = result->mNodePerm;
        if (data)
            *data = a.Data();
        if (dtype)
            *dtype = from_dtype(a.Dtype());
        if (n)
            *n = a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
        return MIO_OK;
    });
}

int64_t mio_reorder_result_num_cell_perms(const mio_reorder_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return static_cast<int64_t>(result->mCellPerms.size());
    });
}

mio_status mio_reorder_result_cell_perm(const mio_reorder_result* result, int64_t block,
                                        const void** data, mio_dtype* dtype, int64_t* n) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (block < 0 || static_cast<std::size_t>(block) >= result->mCellPerms.size())
            return fail(MIO_ERR_NOT_FOUND, "meshio++: cell-permutation block index out of range");
        const NDArray& a = result->mCellPerms[static_cast<std::size_t>(block)];
        if (data)
            *data = a.Data();
        if (dtype)
            *dtype = from_dtype(a.Dtype());
        if (n)
            *n = a.Shape().empty() ? 0 : static_cast<int64_t>(a.Shape()[0]);
        return MIO_OK;
    });
}

mio_mesh* mio_reorder_result_take_mesh(mio_reorder_result* result) {
    return capi_result_take_mesh(result);
}

void mio_reorder_result_free(mio_reorder_result* result) {
    delete result;
}

int64_t mio_compute_bandwidth(const mio_mesh* mesh) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(mesh, "meshio++: mesh is NULL");
        return meshioplusplus::compute_bandwidth(mesh->mMesh);
    });
}

mio_status mio_diff(const mio_mesh* a, const mio_mesh* b, double atol, double rtol, int unordered,
                    mio_diff_result** out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(a && b, "mesh");
        capi_require_arg(out, "out");
        meshioplusplus::DiffOptions opts;
        opts.atol = atol;
        opts.rtol = rtol;
        opts.unordered = unordered != 0;
        *out = new mio_diff_result{meshioplusplus::diff(a->mMesh, b->mMesh, opts)};
        return MIO_OK;
    });
}

mio_status mio_meshes_equal(const mio_mesh* a, const mio_mesh* b, double atol, double rtol,
                            int unordered, int* out_equal) {
    return guarded([&]() -> mio_status {
        capi_require_arg(a && b, "mesh");
        meshioplusplus::DiffOptions opts;
        opts.atol = atol;
        opts.rtol = rtol;
        opts.unordered = unordered != 0;
        const bool eq = meshioplusplus::diff(a->mMesh, b->mMesh, opts).mVerdict !=
                        meshioplusplus::DiffVerdict::Different;
        if (out_equal)
            *out_equal = eq ? 1 : 0;
        return MIO_OK;
    });
}

mio_diff_verdict mio_diff_result_verdict(const mio_diff_result* result) {
    if (!result)
        return MIO_DIFF_DIFFERENT;
    switch (result->mReport.mVerdict) {
        case meshioplusplus::DiffVerdict::Identical:
            return MIO_DIFF_IDENTICAL;
        case meshioplusplus::DiffVerdict::EqualWithinTolerance:
            return MIO_DIFF_EQUAL_WITHIN_TOLERANCE;
        case meshioplusplus::DiffVerdict::Different:
            return MIO_DIFF_DIFFERENT;
    }
    return MIO_DIFF_DIFFERENT;
}

mio_status mio_diff_result_point_summary(const mio_diff_result* result, double* max_abs_error,
                                         double* max_rel_error, int64_t* worst_index,
                                         int64_t* num_exceeding) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        const meshioplusplus::ArrayDiff& p = result->mReport.mPoints;
        if (max_abs_error)
            *max_abs_error = p.mMaxAbsError;
        if (max_rel_error)
            *max_rel_error = p.mMaxRelError;
        if (worst_index)
            *worst_index = p.mWorstIndex;
        if (num_exceeding)
            *num_exceeding = p.mNumExceeding;
        return MIO_OK;
    });
}

int64_t mio_diff_result_num_block_diffs(const mio_diff_result* result) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(result, "meshio++: result is NULL");
        return static_cast<int64_t>(result->mReport.mBlocks.size());
    });
}

mio_status mio_diff_result_block(const mio_diff_result* result, int64_t block, int* type_mismatch,
                                 int* count_mismatch, int64_t* conn_mismatch_count) {
    return guarded([&]() -> mio_status {
        capi_require_arg(result, "result");
        if (block < 0 || static_cast<std::size_t>(block) >= result->mReport.mBlocks.size())
            return fail(MIO_ERR_NOT_FOUND, "meshio++: block index out of range");
        const meshioplusplus::BlockDiff& bd =
            result->mReport.mBlocks[static_cast<std::size_t>(block)];
        if (type_mismatch)
            *type_mismatch = bd.mTypeMismatch ? 1 : 0;
        if (count_mismatch)
            *count_mismatch = bd.mCountMismatch ? 1 : 0;
        if (conn_mismatch_count)
            *conn_mismatch_count = bd.mConnMismatchCount;
        return MIO_OK;
    });
}

void mio_diff_result_free(mio_diff_result* result) {
    delete result;
}

/* ------------------------------------------------------------------ */
/* Building a mesh (setters copy)                                      */
/* ------------------------------------------------------------------ */

mio_status mio_mesh_set_points(mio_mesh* mesh, mio_dtype dtype, int64_t num_points, int64_t dim,
                               const void* xyz) {
    return guarded([&]() -> mio_status {
        DType dt = DType::Float64;
        if (!mesh || num_points < 0 || dim <= 0 || (!xyz && num_points > 0))
            return fail(MIO_ERR_INVALID_ARG, "meshio++: bad mio_mesh_set_points argument");
        if (!to_dtype(dtype, dt) || (dt != DType::Float32 && dt != DType::Float64))
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: points dtype must be MIO_FLOAT32 or MIO_FLOAT64");
        mesh->BeforeReplace();
        mesh->mMesh.AssignPoints(copy_in(
            dt, {static_cast<std::size_t>(num_points), static_cast<std::size_t>(dim)}, xyz));
        return MIO_OK;
    });
}

mio_status mio_mesh_add_cell_block(mio_mesh* mesh, const char* cell_type, int64_t num_cells,
                                   int64_t nodes_per_cell, mio_dtype dtype,
                                   const void* connectivity) {
    return guarded([&]() -> mio_status {
        if (!mesh || !cell_type || num_cells < 0 || nodes_per_cell <= 0 ||
            (!connectivity && num_cells > 0))
            return fail(MIO_ERR_INVALID_ARG, "meshio++: bad mio_mesh_add_cell_block argument");
        if (dtype != MIO_INT32 && dtype != MIO_INT64)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: connectivity dtype must be MIO_INT32 or MIO_INT64");
        const auto ct = meshioplusplus::cell_type_from_name(cell_type);
        const int fixed = meshioplusplus::cell_type_num_nodes(ct);
        if (ct != meshioplusplus::CellType::Custom && fixed > 0 && fixed != nodes_per_cell)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: cell type '" + std::string(cell_type) +
                                                 "' has " + std::to_string(fixed) +
                                                 " nodes per cell, got " +
                                                 std::to_string(nodes_per_cell));
        // Widen to Int64 during the copy -- the core's connectivity type.
        NDArray conn = NDArray::Uninit(DType::Int64, {static_cast<std::size_t>(num_cells),
                                                      static_cast<std::size_t>(nodes_per_cell)});
        const std::size_t n = conn.Size();
        if (dtype == MIO_INT64) {
            if (n > 0)
                std::memcpy(conn.Data(), connectivity, conn.Nbytes());
        } else {
            const auto* src = static_cast<const std::int32_t*>(connectivity);
            std::int64_t* dst = conn.As<std::int64_t>();
            for (std::size_t i = 0; i < n; ++i)
                dst[i] = src[i];
        }
        mesh->mMesh.AddCellBlock(cell_type, std::move(conn));
        return MIO_OK;
    });
}

}  // extern "C"

namespace meshioplusplus::capi {

// Adding point data may replace an array of that name, which Arrow exports may
// point at. Nothing else a setter adds moves an array that is there.
void capi_put_point_data(mio_mesh& rMesh, const std::string& rName, meshioplusplus::NDArray Array) {
    if (rMesh.mMesh.HasPointData(rName))
        rMesh.BeforeReplace();
    rMesh.mMesh.AddPointData(rName, std::move(Array));
}

}  // namespace meshioplusplus::capi

namespace {

// Validate one CSR offsets array of `count + 1` entries spanning [0, total].
// A malformed offsets array is the one way a caller can make the ragged setters
// read out of bounds, so every property is checked rather than assumed.
mio_status poly_check_offsets(const std::int64_t* pOffsets, std::int64_t Count, std::int64_t Total,
                              const char* pWhat) {
    if (!pOffsets)
        return fail(MIO_ERR_INVALID_ARG, "meshio++: " + std::string(pWhat) + " is NULL (expected " +
                                             std::to_string(Count + 1) + " entries)");
    if (pOffsets[0] != 0)
        return fail(MIO_ERR_INVALID_ARG, "meshio++: " + std::string(pWhat) + "[0] must be 0, got " +
                                             std::to_string(pOffsets[0]));
    for (std::int64_t i = 0; i < Count; ++i)
        if (pOffsets[i + 1] < pOffsets[i])
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: " + std::string(pWhat) + " must be non-decreasing (entry " +
                            std::to_string(i + 1) + " is " + std::to_string(pOffsets[i + 1]) +
                            " after " + std::to_string(pOffsets[i]) + ")");
    if (pOffsets[Count] != Total)
        return fail(MIO_ERR_INVALID_ARG,
                    "meshio++: " + std::string(pWhat) + "[" + std::to_string(Count) + "] must be " +
                        std::to_string(Total) + ", got " + std::to_string(pOffsets[Count]));
    return MIO_OK;
}

// Node ids are checked non-negative but deliberately NOT range-checked against
// NumPoints(): points may legitimately be assigned after cells, and no other
// setter on this ABI range-checks either.
mio_status poly_check_nodes(const std::int64_t* pNodes, std::int64_t Count) {
    if (Count > 0 && !pNodes)
        return fail(MIO_ERR_INVALID_ARG, "meshio++: nodes is NULL");
    for (std::int64_t i = 0; i < Count; ++i)
        if (pNodes[i] < 0)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: node id at index " + std::to_string(i) +
                                                 " is negative (" + std::to_string(pNodes[i]) +
                                                 "); connectivity is 0-based");
    return MIO_OK;
}

}  // namespace

extern "C" {

mio_status mio_mesh_add_polygon_block(mio_mesh* mesh, const char* cell_type, int64_t num_cells,
                                      const int64_t* row_offsets, const int64_t* nodes,
                                      int64_t num_nodes) {
    return guarded([&]() -> mio_status {
        if (!mesh || !cell_type || num_cells < 0 || num_nodes < 0)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: bad mio_mesh_add_polygon_block argument");
        if (mio_status s = poly_check_offsets(row_offsets, num_cells, num_nodes, "row_offsets");
            s != MIO_OK)
            return s;
        if (mio_status s = poly_check_nodes(nodes, num_nodes); s != MIO_OK)
            return s;
        // The C arrays are already the CSR the mesh stores: copy them in whole.
        mesh->mMesh.AddPolygonBlock(
            cell_type, std::vector<std::int64_t>(nodes, nodes + num_nodes),
            std::vector<std::int64_t>(row_offsets, row_offsets + num_cells + 1));
        return MIO_OK;
    });
}

mio_status mio_mesh_add_polyhedron_block(mio_mesh* mesh, const char* cell_type, int64_t num_cells,
                                         const int64_t* cell_offsets, int64_t num_faces,
                                         const int64_t* face_offsets, const int64_t* nodes,
                                         int64_t num_nodes) {
    return guarded([&]() -> mio_status {
        if (!mesh || !cell_type || num_cells < 0 || num_faces < 0 || num_nodes < 0)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: bad mio_mesh_add_polyhedron_block argument");
        if (mio_status s = poly_check_offsets(cell_offsets, num_cells, num_faces, "cell_offsets");
            s != MIO_OK)
            return s;
        if (mio_status s = poly_check_offsets(face_offsets, num_faces, num_nodes, "face_offsets");
            s != MIO_OK)
            return s;
        if (mio_status s = poly_check_nodes(nodes, num_nodes); s != MIO_OK)
            return s;
        // The C arrays are already the CSR the mesh stores (face_offsets over
        // the nodes, cell_offsets over the faces): copy them in whole.
        mesh->mMesh.AddPolyhedronBlock(
            cell_type, std::vector<std::int64_t>(nodes, nodes + num_nodes),
            std::vector<std::int64_t>(face_offsets, face_offsets + num_faces + 1),
            std::vector<std::int64_t>(cell_offsets, cell_offsets + num_cells + 1));
        return MIO_OK;
    });
}

mio_status mio_mesh_add_point_data(mio_mesh* mesh, const char* name, mio_dtype dtype, int32_t ndim,
                                   const int64_t* shape, const void* data) {
    return guarded([&]() -> mio_status {
        const std::int64_t npoints = mesh ? static_cast<std::int64_t>(mesh->mMesh.NumPoints()) : -1;
        return add_named_array(mesh, name, dtype, ndim, shape, data, "mio_mesh_add_point_data",
                               npoints,
                               [&](NDArray a) { capi_put_point_data(*mesh, name, std::move(a)); });
    });
}

mio_status mio_mesh_append_cell_data(mio_mesh* mesh, const char* name, mio_dtype dtype,
                                     int32_t ndim, const int64_t* shape, const void* data) {
    return guarded([&]() -> mio_status {
        // The array being appended belongs to the next block in order: block
        // index = how many arrays this field already has.
        std::int64_t required = -1;
        if (mesh && name) {
            const std::size_t next =
                mesh->mMesh.HasCellData(name) ? mesh->mMesh.CellDataNumBlocks(name) : 0;
            if (next >= mesh->mMesh.NumCellBlocks())
                return fail(MIO_ERR_INVALID_ARG,
                            std::string("meshio++: cell_data '") + name + "' already has one " +
                                "array per cell block (add cell blocks before their data)");
            required = static_cast<std::int64_t>(mesh->mMesh.Cells(next).NumCells());
        }
        return add_named_array(mesh, name, dtype, ndim, shape, data, "mio_mesh_append_cell_data",
                               required,
                               [&](NDArray a) { mesh->mMesh.AppendCellData(name, std::move(a)); });
    });
}

mio_status mio_mesh_add_field_data(mio_mesh* mesh, const char* name, mio_dtype dtype, int32_t ndim,
                                   const int64_t* shape, const void* data) {
    return guarded([&]() -> mio_status {
        return add_named_array(mesh, name, dtype, ndim, shape, data, "mio_mesh_add_field_data",
                               /*required_dim0=*/-1,
                               [&](NDArray a) { mesh->mMesh.AddFieldData(name, std::move(a)); });
    });
}

/* ------------------------------------------------------------------ */
/* Reading a mesh back (getters are zero-copy)                         */
/* ------------------------------------------------------------------ */

int64_t mio_mesh_num_points(const mio_mesh* mesh) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(mesh, "meshio++: mesh is NULL");
        return static_cast<int64_t>(mesh->mMesh.NumPoints());
    });
}

int64_t mio_mesh_point_dim(const mio_mesh* mesh) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(mesh, "meshio++: mesh is NULL");
        return static_cast<int64_t>(mesh->mMesh.PointDim());
    });
}

mio_status mio_mesh_get_points(const mio_mesh* mesh, const void** data, mio_dtype* dtype) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        const NDArray& points = mesh->mMesh.Points();
        return array_out(points, data, dtype, nullptr, nullptr);
    });
}

int64_t mio_mesh_num_cell_blocks(const mio_mesh* mesh) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(mesh, "meshio++: mesh is NULL");
        return static_cast<int64_t>(mesh->mMesh.NumCellBlocks());
    });
}

mio_status mio_mesh_cell_block_info(const mio_mesh* mesh, int64_t block, int64_t* num_cells,
                                    int64_t* nodes_per_cell, int32_t* is_ragged) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        if (!block_in_range(mesh, block))
            return fail(MIO_ERR_NOT_FOUND,
                        "meshio++: cell block " + std::to_string(block) + " out of range");
        const auto view = mesh->mMesh.Cells(static_cast<std::size_t>(block));
        if (num_cells)
            *num_cells = static_cast<int64_t>(view.NumCells());
        if (nodes_per_cell)
            *nodes_per_cell = static_cast<int64_t>(view.NodesPerCell());
        if (is_ragged)
            *is_ragged = view.IsRagged() ? 1 : 0;
        return MIO_OK;
    });
}

}  // extern "C"

namespace {

// The one place a CellView is unrolled into flat CSR. Shared by
// mio_mesh_cell_block_info_ex (which needs the totals) and mio_poly_conn_create
// (which needs the arrays), so the two can never report different shapes.
// Goes through the uniform API only, hence it compiles under all three
// backends -- see the mio_poly_conn comment above.
void poly_flatten(const meshioplusplus::Mesh::CellView& rView, mio_poly_conn& rOut) {
    const std::size_t ncells = rView.NumCells();
    rOut.mIsPolyhedron = rView.IsPolyhedron();
    rOut.mNumCells = static_cast<std::int64_t>(ncells);
    rOut.mFaceOffsets.push_back(0);
    if (rOut.mIsPolyhedron) {
        rOut.mCellOffsets.push_back(0);
        for (std::size_t c = 0; c < ncells; ++c) {
            for (std::size_t f = 0; f < rView.NumFaces(c); ++f) {
                const auto face = rView.Face(c, f);
                rOut.mNodes.insert(rOut.mNodes.end(), face.first, face.first + face.second);
                rOut.mFaceOffsets.push_back(static_cast<std::int64_t>(rOut.mNodes.size()));
            }
            rOut.mCellOffsets.push_back(static_cast<std::int64_t>(rOut.mFaceOffsets.size() - 1));
        }
    } else {
        // 1-level: one face per cell, so face_offsets IS the row-offsets array
        // and cell_offsets stays empty (reported as NULL).
        for (std::size_t c = 0; c < ncells; ++c) {
            const std::int64_t* p_row = rView.Row(c);
            rOut.mNodes.insert(rOut.mNodes.end(), p_row, p_row + rView.RowSize(c));
            rOut.mFaceOffsets.push_back(static_cast<std::int64_t>(rOut.mNodes.size()));
        }
    }
}

}  // namespace

extern "C" {

mio_status mio_mesh_cell_block_info_ex(const mio_mesh* mesh, int64_t block,
                                       mio_cell_block_info* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && out, "mesh or out");
        if (!block_in_range(mesh, block))
            return fail(MIO_ERR_NOT_FOUND,
                        "meshio++: cell block " + std::to_string(block) + " out of range");
        const auto view = mesh->mMesh.Cells(static_cast<std::size_t>(block));
        *out = mio_cell_block_info{};
        out->num_cells = static_cast<int64_t>(view.NumCells());
        out->nodes_per_cell = static_cast<int64_t>(view.NodesPerCell());
        out->is_ragged = view.IsRagged() ? 1 : 0;
        out->is_polyhedron = view.IsPolyhedron() ? 1 : 0;
        if (!view.IsRagged()) {
            out->num_faces = out->num_cells;
            out->num_nodes = out->num_cells * out->nodes_per_cell;
        } else if (view.IsPolyhedron()) {
            for (std::size_t c = 0; c < view.NumCells(); ++c) {
                const std::size_t nf = view.NumFaces(c);
                out->num_faces += static_cast<int64_t>(nf);
                for (std::size_t f = 0; f < nf; ++f)
                    out->num_nodes += static_cast<int64_t>(view.Face(c, f).second);
            }
        } else {
            out->num_faces = out->num_cells;
            for (std::size_t c = 0; c < view.NumCells(); ++c)
                out->num_nodes += static_cast<int64_t>(view.RowSize(c));
        }
        return MIO_OK;
    });
}

int64_t mio_mesh_cell_block_type(const mio_mesh* mesh, int64_t block, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        if (!block_in_range(mesh, block))
            throw meshioplusplus::ReadError("meshio++: cell block " + std::to_string(block) +
                                            " out of range");
        // Bind through a std::string so per-backend Type() return categories
        // (reference vs temporary) both stay valid for the copy.
        const std::string type = mesh->mMesh.Cells(static_cast<std::size_t>(block)).Type();
        return copy_string(type, buf, buflen);
    });
}

mio_status mio_mesh_cell_block_conn(const mio_mesh* mesh, int64_t block, const void** conn,
                                    mio_dtype* dtype) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh, "mesh");
        if (!block_in_range(mesh, block))
            return fail(MIO_ERR_NOT_FOUND,
                        "meshio++: cell block " + std::to_string(block) + " out of range");
        const auto view = mesh->mMesh.Cells(static_cast<std::size_t>(block));
        if (view.IsRagged())
            return fail(MIO_ERR_UNSUPPORTED,
                        "meshio++: cell block " + std::to_string(block) +
                            " is ragged and has no rectangular connectivity to borrow; "
                            "read it with mio_poly_conn_create()");
        const NDArray& c = view.Conn();
        return array_out(c, conn, dtype, nullptr, nullptr);
    });
}

/* Ragged connectivity: an owning snapshot rather than a rule-3 borrow. See the
 * mio_poly_conn struct comment above and doc/polyhedra.md. */

mio_poly_conn* mio_poly_conn_create(const mio_mesh* mesh, int64_t block) {
    return capi_guarded_null<mio_poly_conn>([&]() -> mio_poly_conn* {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!block_in_range(mesh, block))
            throw meshioplusplus::ReadError("meshio++: cell block " + std::to_string(block) +
                                            " out of range");
        const auto view = mesh->mMesh.Cells(static_cast<std::size_t>(block));
        if (!view.IsRagged())
            throw meshioplusplus::ReadError(
                "meshio++: cell block " + std::to_string(block) +
                " is rectangular; borrow it with mio_mesh_cell_block_conn()");
        // Filled by value first, so a throw mid-flatten cannot leak the handle.
        mio_poly_conn poly;
        poly_flatten(view, poly);
        return new mio_poly_conn(std::move(poly));
    });
}

mio_status mio_poly_conn_get_shape(const mio_poly_conn* poly, mio_poly_conn_shape* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(poly && out, "poly or out");
        *out = mio_poly_conn_shape{};
        out->is_polyhedron = poly->mIsPolyhedron ? 1 : 0;
        out->num_cells = poly->mNumCells;
        out->num_faces = static_cast<int64_t>(poly->mFaceOffsets.size()) - 1;
        out->num_nodes = static_cast<int64_t>(poly->mNodes.size());
        return MIO_OK;
    });
}

}  // extern "C"

namespace {

const int64_t* poly_array_out(const mio_poly_conn* pPoly, const std::vector<std::int64_t>& rVec,
                              int64_t* pCount) {
    capi_require(pPoly, "meshio++: poly is NULL");
    if (pCount)
        *pCount = static_cast<int64_t>(rVec.size());
    return rVec.empty() ? nullptr : rVec.data();
}

}  // namespace

extern "C" {

const int64_t* mio_poly_conn_nodes(const mio_poly_conn* poly, int64_t* count) {
    return capi_guarded_null<const int64_t>(
        [&]() -> const int64_t* { return poly_array_out(poly, poly->mNodes, count); });
}

const int64_t* mio_poly_conn_face_offsets(const mio_poly_conn* poly, int64_t* count) {
    return capi_guarded_null<const int64_t>(
        [&]() -> const int64_t* { return poly_array_out(poly, poly->mFaceOffsets, count); });
}

const int64_t* mio_poly_conn_cell_offsets(const mio_poly_conn* poly, int64_t* count) {
    // Empty (so NULL, count 0) for a 1-level block: a NULL nobody can mistake
    // for data, rather than a synthesized identity that looks like information.
    return capi_guarded_null<const int64_t>(
        [&]() -> const int64_t* { return poly_array_out(poly, poly->mCellOffsets, count); });
}

void mio_poly_conn_free(mio_poly_conn* poly) {
    delete poly;
}

/* Named-data accessors: the three families (point/cell/field) share the same
 * shape, implemented once below over a traits type per family. Names are
 * returned in ascending lexicographic order -- the uniform API's *DataNames()
 * guarantee, identical on every backend. */

}  // extern "C"

namespace {

extern "C++" {

struct CapiPointDataTraits {
    static constexpr const char* kLabel = "point_data";
    static auto Num(const meshioplusplus::Mesh& rMesh) { return rMesh.NumPointData(); }
    static auto Names(const meshioplusplus::Mesh& rMesh) { return rMesh.PointDataNames(); }
    static bool Has(const meshioplusplus::Mesh& rMesh, const char* pName) {
        return rMesh.HasPointData(pName);
    }
    static decltype(auto) Get(const meshioplusplus::Mesh& rMesh, const char* pName) {
        return rMesh.PointData(pName);
    }
};

struct CapiCellDataTraits {
    static constexpr const char* kLabel = "cell_data";
    static auto Num(const meshioplusplus::Mesh& rMesh) { return rMesh.NumCellData(); }
    static auto Names(const meshioplusplus::Mesh& rMesh) { return rMesh.CellDataNames(); }
};

struct CapiFieldDataTraits {
    static constexpr const char* kLabel = "field_data";
    static auto Num(const meshioplusplus::Mesh& rMesh) { return rMesh.NumFieldData(); }
    static auto Names(const meshioplusplus::Mesh& rMesh) { return rMesh.FieldDataNames(); }
    static bool Has(const meshioplusplus::Mesh& rMesh, const char* pName) {
        return rMesh.HasFieldData(pName);
    }
    static decltype(auto) Get(const meshioplusplus::Mesh& rMesh, const char* pName) {
        return rMesh.FieldData(pName);
    }
};

template <class Traits>
int64_t capi_data_count(const mio_mesh* pMesh) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(pMesh, "meshio++: mesh is NULL");
        return static_cast<int64_t>(Traits::Num(pMesh->mMesh));
    });
}

template <class Traits>
int64_t capi_data_name(const mio_mesh* pMesh, int64_t index, char* pBuf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(pMesh, "meshio++: mesh is NULL");
        const auto names = Traits::Names(pMesh->mMesh);
        if (index < 0 || static_cast<std::size_t>(index) >= names.size())
            throw meshioplusplus::ReadError(std::string("meshio++: ") + Traits::kLabel + " index " +
                                            std::to_string(index) + " out of range");
        return copy_string(names[static_cast<std::size_t>(index)], pBuf, buflen);
    });
}

// The whole-array families only; cell_data adds a block index and is spelled out.
template <class Traits>
mio_status capi_data_get(const mio_mesh* pMesh, const char* pName, const void** ppData,
                         mio_dtype* pDtype, int32_t* pNdim, int64_t* pShape) {
    return guarded([&]() -> mio_status {
        capi_require_arg(pMesh && pName, "mesh/name");
        if (!Traits::Has(pMesh->mMesh, pName))
            return fail(MIO_ERR_NOT_FOUND, std::string("meshio++: no ") + Traits::kLabel +
                                               " named '" + std::string(pName) + "'");
        return array_out(Traits::Get(pMesh->mMesh, pName), ppData, pDtype, pNdim, pShape);
    });
}

}  // extern "C++"

}  // namespace

extern "C" {

int64_t mio_mesh_num_point_data(const mio_mesh* mesh) {
    return capi_data_count<CapiPointDataTraits>(mesh);
}

int64_t mio_mesh_point_data_name(const mio_mesh* mesh, int64_t index, char* buf, int64_t buflen) {
    return capi_data_name<CapiPointDataTraits>(mesh, index, buf, buflen);
}

mio_status mio_mesh_get_point_data(const mio_mesh* mesh, const char* name, const void** data,
                                   mio_dtype* dtype, int32_t* ndim, int64_t* shape) {
    return capi_data_get<CapiPointDataTraits>(mesh, name, data, dtype, ndim, shape);
}

int64_t mio_mesh_num_cell_data(const mio_mesh* mesh) {
    return capi_data_count<CapiCellDataTraits>(mesh);
}

int64_t mio_mesh_cell_data_name(const mio_mesh* mesh, int64_t index, char* buf, int64_t buflen) {
    return capi_data_name<CapiCellDataTraits>(mesh, index, buf, buflen);
}

int64_t mio_mesh_cell_data_num_blocks(const mio_mesh* mesh, const char* name) {
    return capi_guarded_count([&]() -> int64_t {
        if (!mesh || !name)
            throw meshioplusplus::ReadError("meshio++: mesh/name is NULL");
        if (!mesh->mMesh.HasCellData(name))
            throw meshioplusplus::ReadError("meshio++: no cell_data named '" + std::string(name) +
                                            "'");
        return static_cast<int64_t>(mesh->mMesh.CellDataNumBlocks(name));
    });
}

mio_status mio_mesh_get_cell_data(const mio_mesh* mesh, const char* name, int64_t block,
                                  const void** data, mio_dtype* dtype, int32_t* ndim,
                                  int64_t* shape) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && name, "mesh/name");
        if (!mesh->mMesh.HasCellData(name))
            return fail(MIO_ERR_NOT_FOUND,
                        "meshio++: no cell_data named '" + std::string(name) + "'");
        if (block < 0 || static_cast<std::size_t>(block) >= mesh->mMesh.CellDataNumBlocks(name))
            return fail(MIO_ERR_NOT_FOUND, "meshio++: cell_data '" + std::string(name) +
                                               "' block " + std::to_string(block) +
                                               " out of range");
        return array_out(mesh->mMesh.CellData(name, static_cast<std::size_t>(block)), data, dtype,
                         ndim, shape);
    });
}

int64_t mio_mesh_num_field_data(const mio_mesh* mesh) {
    return capi_data_count<CapiFieldDataTraits>(mesh);
}

int64_t mio_mesh_field_data_name(const mio_mesh* mesh, int64_t index, char* buf, int64_t buflen) {
    return capi_data_name<CapiFieldDataTraits>(mesh, index, buf, buflen);
}

mio_status mio_mesh_get_field_data(const mio_mesh* mesh, const char* name, const void** data,
                                   mio_dtype* dtype, int32_t* ndim, int64_t* shape) {
    return capi_data_get<CapiFieldDataTraits>(mesh, name, data, dtype, ndim, shape);
}

mio_status mio_mesh_set_field_string(mio_mesh* mesh, const char* name, const char* value) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && name && name[0] != '\0' && value, "mesh/name/value");
        meshioplusplus::detail::set_field_string(mesh->mMesh, name, value);
        return MIO_OK;
    });
}

int64_t mio_mesh_get_field_string(const mio_mesh* mesh, const char* name, char* buf,
                                  int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(mesh, "meshio++: mesh is NULL");
        if (!name || name[0] == '\0')
            throw meshioplusplus::ReadError("meshio++: field name is empty");
        auto s = meshioplusplus::detail::get_field_string(mesh->mMesh, name);
        if (!s)
            return -1;
        return copy_string(*s, buf, buflen);
    });
}

/* ---------------------------------------------------------------------
 * Named regions (see the header, and doc/regions.md)
 * --------------------------------------------------------------------- */

static_assert(static_cast<int>(meshioplusplus::RegionKind::Point) == MIO_REGION_POINT);
static_assert(static_cast<int>(meshioplusplus::RegionKind::Cell) == MIO_REGION_CELL);
static_assert(static_cast<int>(meshioplusplus::RegionKind::Side) == MIO_REGION_SIDE);

mio_regions* mio_regions_create(const mio_mesh* mesh) {
    return capi_guarded_null<mio_regions>([&]() -> mio_regions* {
        capi_require(mesh, "meshio++: mesh is NULL");
        auto* out = new mio_regions{};
        out->mRegions.reserve(mesh->mMesh.NumRegions());
        for (std::size_t i = 0; i < mesh->mMesh.NumRegions(); ++i)
            out->mRegions.push_back(mesh->mMesh.Region(i));
        return out;
    });
}

int64_t mio_regions_count(const mio_regions* regions) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(regions, "meshio++: regions is NULL");
        return static_cast<int64_t>(regions->mRegions.size());
    });
}

int64_t mio_regions_name(const mio_regions* regions, int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(regions, "meshio++: regions is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= regions->mRegions.size())
            throw meshioplusplus::ReadError("meshio++: region index " + std::to_string(index) +
                                            " out of range");
        return copy_string(regions->mRegions[static_cast<std::size_t>(index)].mName, buf, buflen);
    });
}

mio_status mio_regions_info(const mio_regions* regions, int64_t index, mio_region_info* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(regions && out, "regions/out");
        if (index < 0 || static_cast<std::size_t>(index) >= regions->mRegions.size())
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: region index " + std::to_string(index) + " out of range");
        const meshioplusplus::Region& r = regions->mRegions[static_cast<std::size_t>(index)];
        out->kind = static_cast<int32_t>(r.mKind);
        out->dim = static_cast<int32_t>(r.mDim);
        out->tag = r.mTag;
        out->num_entries = static_cast<int64_t>(r.NumEntries());
        out->stride = static_cast<int64_t>(r.Stride());
        return MIO_OK;
    });
}

const int64_t* mio_regions_entries(const mio_regions* regions, int64_t index, int64_t* count) {
    return capi_guarded_null<const int64_t>([&]() -> const int64_t* {
        capi_require(regions, "meshio++: regions is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= regions->mRegions.size())
            throw meshioplusplus::ReadError("meshio++: region index " + std::to_string(index) +
                                            " out of range");
        const meshioplusplus::Region& r = regions->mRegions[static_cast<std::size_t>(index)];
        if (count)
            *count = static_cast<int64_t>(r.mEntries.Size());
        return r.Entries();
    });
}

void mio_regions_free(mio_regions* regions) {
    delete regions;
}

mio_status mio_mesh_add_region(mio_mesh* mesh, const char* name, mio_region_kind kind, int32_t dim,
                               int64_t tag, const int64_t* entries, int64_t count) {
    return guarded([&]() -> mio_status {
        capi_require_arg(mesh && name, "mesh/name");
        if (count < 0 || (count > 0 && !entries))
            return fail(MIO_ERR_INVALID_ARG, "meshio++: region entries is NULL");
        const auto region_kind = static_cast<meshioplusplus::RegionKind>(kind);
        if (region_kind == meshioplusplus::RegionKind::Side && count % 2 != 0)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: a side region needs an even entry count "
                        "((cell, facet) pairs)");
        const auto n = static_cast<std::size_t>(count);
        std::vector<std::size_t> shape;
        if (region_kind == meshioplusplus::RegionKind::Side)
            shape = {n / 2, 2};
        else
            shape = {n};
        meshioplusplus::NDArray arr =
            meshioplusplus::NDArray::Uninit(meshioplusplus::DType::Int64, std::move(shape));
        for (std::size_t i = 0; i < n; ++i)
            arr.As<std::int64_t>()[i] = entries[i];
        mesh->mMesh.AddRegion(meshioplusplus::Region(name, region_kind, dim, tag, std::move(arr)));
        return MIO_OK;
    });
}

// ---- transient (time-series) XDMF ----------------------------------------

mio_exodus_series* mio_exodus_series_create(const char* path) {
    return capi_guarded_null<mio_exodus_series>([&]() -> mio_exodus_series* {
        if (!path)
            throw std::invalid_argument("meshio++: Exodus series path is NULL");
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        return new mio_exodus_series(path);
#else
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

mio_status mio_exodus_series_write_points_cells(mio_exodus_series* series, const mio_mesh* mesh) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series && mesh, "series/mesh");
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        series->mWriter.WritePointsCells(mesh->mMesh);
        return MIO_OK;
#else
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

mio_status mio_exodus_series_write_data(mio_exodus_series* series, double time,
                                        const mio_mesh* mesh) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series && mesh, "series/mesh");
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        series->mWriter.WriteData(time, mesh->mMesh);
        return MIO_OK;
#else
        (void)time;
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

mio_status mio_exodus_series_flush(mio_exodus_series* series) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series, "series");
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        series->mWriter.Flush();
        return MIO_OK;
#else
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

mio_status mio_exodus_series_finalize(mio_exodus_series* series) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series, "series");
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        series->mWriter.Finalize();
        return MIO_OK;
#else
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

int64_t mio_exodus_series_num_steps(const mio_exodus_series* series) {
    return capi_guarded_count([&]() -> std::int64_t {
        if (!series)
            throw std::invalid_argument("meshio++: series is NULL");
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        return static_cast<std::int64_t>(series->mWriter.NumSteps());
#else
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

int32_t mio_exodus_series_finalized(const mio_exodus_series* series) {
    return guarded_ptr(std::int32_t(-1), [&]() -> std::int32_t {
        if (!series)
            throw std::invalid_argument("meshio++: series is NULL");
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        return series->mWriter.Finalized();
#else
        throw meshioplusplus::WriteError("Exodus series requires -DMESHIOPLUSPLUS_WITH_NETCDF=ON");
#endif
    });
}

void mio_exodus_series_free(mio_exodus_series* series) {
    delete series;
}
//
// The one writer that is a handle rather than a (path, mesh) call: the mesh is
// written once and each step appended, so there is no single call for mio_write
// to be. The C++ object is held by value; every entry point stays inside
// guarded()/guarded_ptr() like the rest of this file.

mio_xdmf_series* mio_xdmf_series_create(const char* path, const char* data_format,
                                        int32_t gzip_level) {
    return capi_guarded_null<mio_xdmf_series>([&]() -> mio_xdmf_series* {
        if (!path)
            throw meshioplusplus::WriteError("meshio++: path is NULL");
        const std::string fmt = data_format ? data_format : "HDF";
        return new mio_xdmf_series{
            meshioplusplus::XdmfTimeSeriesWriter(path, fmt, static_cast<int>(gzip_level))};
    });
}

void mio_xdmf_series_opts_init(mio_xdmf_series_opts* opts) {
    if (!opts)
        return;
    *opts = mio_xdmf_series_opts{};  // value-initialized: HDF, truncate, no flush
}

mio_xdmf_series* mio_xdmf_series_create_ex(const char* path, const mio_xdmf_series_opts* opts) {
    return capi_guarded_null<mio_xdmf_series>([&]() -> mio_xdmf_series* {
        if (!path)
            throw meshioplusplus::WriteError("meshio++: path is NULL");
        mio_xdmf_series_opts defaults{};
        const mio_xdmf_series_opts& r_o = opts ? *opts : defaults;
        const std::string fmt = r_o.data_format ? r_o.data_format : "HDF";
        const auto mode = r_o.mode == MIO_XDMF_SERIES_APPEND
                              ? meshioplusplus::XdmfSeriesMode::Append
                              : meshioplusplus::XdmfSeriesMode::Truncate;
        auto* p_out = new mio_xdmf_series{meshioplusplus::XdmfTimeSeriesWriter(
            path, fmt, static_cast<int>(r_o.gzip_level), mode)};
        p_out->mWriter.SetAutoFlush(r_o.auto_flush != 0);
        return p_out;
    });
}

mio_status mio_xdmf_series_write_points_cells(mio_xdmf_series* series, const mio_mesh* mesh) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series && mesh, "series/mesh");
        series->mWriter.WritePointsCells(mesh->mMesh);
        return MIO_OK;
    });
}

mio_status mio_xdmf_series_write_data(mio_xdmf_series* series, double time, const mio_mesh* mesh) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series && mesh, "series/mesh");
        series->mWriter.WriteData(time, mesh->mMesh);
        return MIO_OK;
    });
}

mio_status mio_xdmf_series_finalize(mio_xdmf_series* series) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series, "series");
        series->mWriter.Finalize();
        return MIO_OK;
    });
}

mio_status mio_xdmf_series_write_data_arrays(mio_xdmf_series* series, double time,
                                             const mio_named_array* point_arrays,
                                             int64_t num_point_arrays,
                                             const mio_named_array* cell_arrays,
                                             int64_t num_cell_arrays) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series, "series");
        const auto convert = [](const mio_named_array* p_src, std::int64_t n) {
            std::vector<meshioplusplus::XdmfTimeSeriesWriter::NamedArray> out;
            for (std::int64_t i = 0; i < n; ++i) {
                if (!p_src)
                    throw meshioplusplus::WriteError("meshio++: array list is NULL");
                meshioplusplus::XdmfTimeSeriesWriter::NamedArray a;
                a.mName = p_src[i].name ? p_src[i].name : "";
                a.mNumComponents = p_src[i].num_components > 0
                                       ? static_cast<std::size_t>(p_src[i].num_components)
                                       : 1u;
                if (p_src[i].num_values < 0)
                    throw meshioplusplus::WriteError("meshio++: num_values is negative");
                // Copied during the call, per the ABI's "setters copy" rule.
                if (p_src[i].values)
                    a.mValues.assign(p_src[i].values, p_src[i].values + p_src[i].num_values);
                out.push_back(std::move(a));
            }
            return out;
        };
        series->mWriter.WriteData(time, convert(point_arrays, num_point_arrays),
                                  convert(cell_arrays, num_cell_arrays));
        return MIO_OK;
    });
}

mio_status mio_xdmf_series_flush(mio_xdmf_series* series) {
    return guarded([&]() -> mio_status {
        capi_require_arg(series, "series");
        series->mWriter.Flush();
        return MIO_OK;
    });
}

int32_t mio_xdmf_series_finalized(const mio_xdmf_series* series) {
    return guarded_ptr(static_cast<std::int32_t>(-1), [&]() -> std::int32_t {
        capi_require(series, "meshio++: series is NULL");
        return series->mWriter.Finalized() ? 1 : 0;
    });
}

int64_t mio_xdmf_series_num_steps(const mio_xdmf_series* series) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(series, "meshio++: series is NULL");
        return static_cast<std::int64_t>(series->mWriter.NumSteps());
    });
}

void mio_xdmf_series_free(mio_xdmf_series* series) {
    // ~XdmfTimeSeriesWriter finalizes and swallows any failure (it must not
    // throw); a caller wanting to see one calls mio_xdmf_series_finalize first.
    delete series;
}

// --------------------------------------------------------------------------
// Settings pipeline. JSON text only across the ABI -- the typed step model
// never crosses it. When the build has no JSON parser the core throws naming
// -DMESHIOPLUSPLUS_WITH_JSON=ON, which guarded() surfaces through
// mio_last_error() as usual.
// --------------------------------------------------------------------------

mio_status mio_pipeline_run_file(const char* settings_path) {
    return guarded([&]() -> mio_status {
        capi_require_arg(settings_path, "settings_path");
        meshioplusplus::run_pipeline_file(settings_path);
        return MIO_OK;
    });
}

int64_t mio_med_mesh_count(const char* path) {
    return capi_guarded_count([&]() -> int64_t {
        if (!path)
            throw std::invalid_argument("MED: path is NULL");
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        return static_cast<int64_t>(meshioplusplus::med_mesh_names(path).size());
#else
        throw std::runtime_error("MED requires HDF5");
#endif
    });
}

int64_t mio_med_mesh_name(const char* path, [[maybe_unused]] int64_t index,
                          // C API parameter names mirror the header
                          // NOLINTNEXTLINE(readability-identifier-naming)
                          [[maybe_unused]] char* buf, [[maybe_unused]] int64_t buflen) {
    return capi_guarded_count([&]() -> int64_t {
        if (!path)
            throw std::invalid_argument("MED: path is NULL");
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        auto names = meshioplusplus::med_mesh_names(path);
        if (index < 0 || static_cast<std::size_t>(index) >= names.size())
            throw std::invalid_argument("MED: mesh index out of range");
        return copy_string(names[static_cast<std::size_t>(index)], buf, buflen);
#else
        throw std::runtime_error("MED requires HDF5");
#endif
    });
}

// C API parameter names mirror the header
// NOLINTNEXTLINE(readability-identifier-naming)
mio_mesh* mio_med_read_named(const char* path, const char* name,
                             // C API parameter names mirror the header
                             // NOLINTNEXTLINE(readability-identifier-naming)
                             [[maybe_unused]] const mio_read_opts* opts) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!path || !name)
            throw std::invalid_argument("MED: path/name is NULL");
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        meshioplusplus::MedInfo info;
        return new mio_mesh{
            meshioplusplus::read_med_named(path, name, info, capi_read_options(opts))};
#else
        throw std::runtime_error("MED requires HDF5");
#endif
    });
}

// C API parameter names mirror the header
// NOLINTNEXTLINE(readability-identifier-naming)
mio_mesh* mio_openfoam_read_cloud(const char* path, const char* cloud,
                                  // C API parameter names mirror the header
                                  // NOLINTNEXTLINE(readability-identifier-naming)
                                  const mio_read_opts* opts) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!path || !cloud)
            throw std::invalid_argument("OpenFOAM: path/cloud is NULL");
        return new mio_mesh{
            meshioplusplus::read_openfoam_cloud(path, cloud, capi_read_options(opts))};
    });
}

mio_status mio_med_write_multi(const char* path, const mio_mesh* const* meshes,
                               // C API parameter names mirror the header
                               // NOLINTNEXTLINE(readability-identifier-naming)
                               const char* const* names, int64_t count,
                               // C API parameter names mirror the header
                               // NOLINTNEXTLINE(readability-identifier-naming)
                               [[maybe_unused]] const char* version) {
    return guarded([&]() -> mio_status {
        if (!path || !meshes || !names || count <= 0)
            return fail(MIO_ERR_INVALID_ARG, "MED: provide path, meshes, names and positive count");
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        std::vector<const meshioplusplus::Mesh*> inputs;
        std::vector<meshioplusplus::MedInfo> infos;
        for (int64_t i = 0; i < count; ++i) {
            if (!meshes[i] || !names[i])
                throw std::invalid_argument("MED: NULL mesh/name");
            inputs.push_back(&meshes[i]->mMesh);
            infos.emplace_back();
            infos.back().mMeshName = names[i];
        }
        meshioplusplus::write_med_multi(path, inputs, infos, version ? version : "4.1.0");
        return MIO_OK;
#else
        throw std::runtime_error("MED requires HDF5");
#endif
    });
}

mio_status mio_pipeline_run_json(const char* json_text) {
    return guarded([&]() -> mio_status {
        capi_require_arg(json_text, "json_text");
        meshioplusplus::run_pipeline_json(json_text);
        return MIO_OK;
    });
}

mio_pipeline_report* mio_pipeline_run_file_report(const char* settings_path) {
    return capi_guarded_null<mio_pipeline_report>([&]() {
        if (!settings_path)
            throw std::invalid_argument("meshio++: settings_path is NULL");
        return new mio_pipeline_report{
            meshioplusplus::pipeline_report_json(meshioplusplus::run_pipeline_file(settings_path))};
    });
}

mio_pipeline_report* mio_pipeline_run_json_report(const char* json_text) {
    return capi_guarded_null<mio_pipeline_report>([&]() {
        if (!json_text)
            throw std::invalid_argument("meshio++: json_text is NULL");
        return new mio_pipeline_report{
            meshioplusplus::pipeline_report_json(meshioplusplus::run_pipeline_json(json_text))};
    });
}

mio_pipeline_report* mio_sequence_pipeline_run_file_report(const char* settings_path) {
    return capi_guarded_null<mio_pipeline_report>([&]() {
        if (!settings_path)
            throw std::invalid_argument("meshio++: settings_path is NULL");
        return new mio_pipeline_report{
            meshioplusplus::pipeline_report_json(meshioplusplus::run_sequence_file(settings_path))};
    });
}

mio_pipeline_report* mio_sequence_pipeline_run_json_report(const char* json_text) {
    return capi_guarded_null<mio_pipeline_report>([&]() {
        if (!json_text)
            throw std::invalid_argument("meshio++: json_text is NULL");
        return new mio_pipeline_report{
            meshioplusplus::pipeline_report_json(meshioplusplus::run_sequence_json(json_text))};
    });
}

int64_t mio_pipeline_report_json(const mio_pipeline_report* report, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() {
        if (!report)
            throw std::invalid_argument("meshio++: pipeline report is NULL");
        if (buflen < 0)
            throw std::invalid_argument("meshio++: negative report buffer length");
        return copy_string(report->mJson, buf, buflen);
    });
}

void mio_pipeline_report_free(mio_pipeline_report* report) {
    delete report;
}

}  // extern "C"

namespace {

/// mio_sequence_opts -> SequenceInput, shared by the three open* entry points.
static meshioplusplus::SequenceInput seq_input_from_opts(const mio_sequence_opts* pOpts) {
    meshioplusplus::SequenceInput in;
    if (!pOpts)
        return in;
    if (pOpts->format)
        in.mFormat = pOpts->format;
    if (pOpts->times && pOpts->num_times > 0)
        in.mTimes.assign(pOpts->times, pOpts->times + pOpts->num_times);
    switch (pOpts->time_from) {
        case 1:
            in.mTimeFrom = meshioplusplus::SequenceTimeFrom::File;
            break;
        case 2:
            in.mTimeFrom = meshioplusplus::SequenceTimeFrom::Filename;
            break;
        case 3:
            in.mTimeFrom = meshioplusplus::SequenceTimeFrom::Index;
            break;
        default:
            in.mTimeFrom = meshioplusplus::SequenceTimeFrom::Auto;
            break;
    }
    in.mSortExplicit = pOpts->sort != 0;
    return in;
}

mio_sequence* seq_open(const meshioplusplus::SequenceInput& in) {
    // Owned until returned: sequence_expand throws on a pattern that matches
    // nothing, and the guard would otherwise leak the half-built handle.
    auto out = std::make_unique<mio_sequence>();
    out->mEntries = meshioplusplus::sequence_expand(in);
    out->mFormat = in.mFormat;
    out->mOptions = in.mOptions;
    return out.release();
}

static const meshioplusplus::SequenceEntry& seq_entry(const mio_sequence* pSeq, int64_t Index) {
    capi_require(pSeq, "meshio++: sequence is NULL");
    if (Index < 0 || static_cast<std::size_t>(Index) >= pSeq->mEntries.size())
        throw meshioplusplus::ReadError("meshio++: sequence entry index out of range");
    return pSeq->mEntries[static_cast<std::size_t>(Index)];
}

}  // namespace

extern "C" {

void mio_sequence_opts_init(mio_sequence_opts* opts) {
    if (opts)
        *opts = mio_sequence_opts{};
}

mio_sequence* mio_sequence_open(const char* pattern) {
    return mio_sequence_open_ex(pattern, nullptr);
}

mio_sequence* mio_sequence_open_ex(const char* pattern, const mio_sequence_opts* opts) {
    return capi_guarded_null<mio_sequence>([&]() -> mio_sequence* {
        capi_require(pattern, "meshio++: pattern is NULL");
        meshioplusplus::SequenceInput in = seq_input_from_opts(opts);
        in.mPattern = pattern;
        return seq_open(in);
    });
}

mio_sequence* mio_sequence_open_list(const char* const* paths, int64_t num_paths,
                                     const mio_sequence_opts* opts) {
    return capi_guarded_null<mio_sequence>([&]() -> mio_sequence* {
        if (!paths || num_paths <= 0)
            throw meshioplusplus::ReadError("meshio++: paths is NULL or empty");
        meshioplusplus::SequenceInput in = seq_input_from_opts(opts);
        for (int64_t i = 0; i < num_paths; ++i) {
            if (!paths[i])
                throw meshioplusplus::ReadError("meshio++: a path in the list is NULL");
            in.mPaths.emplace_back(paths[i]);
        }
        return seq_open(in);
    });
}

int64_t mio_sequence_count(const mio_sequence* seq) {
    return capi_guarded_count([&]() -> int64_t {
        capi_require(seq, "meshio++: sequence is NULL");
        return static_cast<int64_t>(seq->mEntries.size());
    });
}

int64_t mio_sequence_path(const mio_sequence* seq, int64_t index, char* buf, int64_t buflen) {
    return capi_guarded_count(
        [&]() -> int64_t { return copy_string(seq_entry(seq, index).mPath, buf, buflen); });
}

int64_t mio_sequence_step(const mio_sequence* seq, int64_t index) {
    return capi_guarded_count(
        [&]() -> int64_t { return static_cast<int64_t>(seq_entry(seq, index).mStep); });
}

mio_status mio_sequence_time(const mio_sequence* seq, int64_t index, double* out_time) {
    return guarded([&]() -> mio_status {
        capi_require_arg(out_time, "out_time");
        *out_time = seq_entry(seq, index).mTime;
        return MIO_OK;
    });
}

int32_t mio_sequence_time_source(const mio_sequence* seq, int64_t index) {
    return guarded_ptr(static_cast<int32_t>(-1), [&]() -> int32_t {
        return static_cast<int32_t>(seq_entry(seq, index).mTimeSource);
    });
}

mio_mesh* mio_sequence_read(mio_sequence* seq, int64_t index) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        seq_entry(seq, index);  // bounds/NULL check with the shared message
        return new mio_mesh{meshioplusplus::sequence_read_step(
            seq->mEntries, static_cast<std::size_t>(index), seq->mFormat, seq->mOptions)};
    });
}

void mio_sequence_free(mio_sequence* seq) {
    delete seq;
}

static_assert(sizeof(mio_agglomerate_opts) == 80,
              "mio_agglomerate_opts grew outside its reserved tail");
static_assert(sizeof(mio_tet_to_poly_opts) == 64,
              "mio_tet_to_poly_opts grew outside its reserved tail");
static_assert(sizeof(mio_resample_opts) == 80, "mio_resample_opts grew outside its reserved tail");

mio_mesh* mio_blend_steps(const mio_mesh* a, const mio_mesh* b, double w, int32_t blend_points) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!a || !b)
            throw meshioplusplus::ReadError("meshio++: blend_steps: a/b is NULL");
        meshioplusplus::BlendOptions options;
        options.mBlendPoints = blend_points != 0;
        return new mio_mesh{meshioplusplus::blend_steps(a->mMesh, b->mMesh, w, options)};
    });
}

void mio_resample_opts_init(mio_resample_opts* opts) {
    if (opts)
        *opts = mio_resample_opts{};
}

mio_status mio_sequence_resample(const mio_sequence* seq, const char* out_path,
                                 const char* out_format, const mio_resample_opts* opts) {
    return guarded([&]() -> mio_status {
        capi_require_arg(seq && out_path && opts, "resample: sequence/out_path/opts");
        if (opts->num_times < 1 || !opts->times)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: resample: no target times");
        if (opts->method < 0 || opts->method > 2 || opts->extrapolate < 0 || opts->extrapolate > 1)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: resample: method/extrapolate out of range");
        meshioplusplus::SequencePipeline p;
        for (const meshioplusplus::SequenceEntry& e : seq->mEntries) {
            p.mInput.mPaths.push_back(e.mPath);
            p.mInput.mTimes.push_back(e.mTime);
        }
        p.mInput.mFormat = seq->mFormat;
        p.mInput.mOptions = seq->mOptions;
        p.mOutput.mPath = out_path;
        if (out_format)
            p.mOutput.mFormat = out_format;
        meshioplusplus::SequenceResample rs;
        rs.mTimes.assign(opts->times, opts->times + opts->num_times);
        rs.mMethod = static_cast<meshioplusplus::ResampleMethod>(opts->method);
        rs.mExtrapolate = static_cast<meshioplusplus::ResampleExtrapolate>(opts->extrapolate);
        rs.mBlendPoints = opts->blend_points != 0;
        p.mResample = rs;
        meshioplusplus::run_sequence_pipeline(p);
        return MIO_OK;
    });
}

mio_status mio_sequence_to_timeseries(const mio_sequence* seq, const char* out_path,
                                      const char* out_format) {
    return mio_sequence_to_timeseries_ex(seq, out_path, out_format, nullptr);
}

mio_status mio_sequence_to_timeseries_ex(const mio_sequence* seq, const char* out_path,
                                         const char* out_format, const mio_write_opts* opts) {
    return guarded([&]() -> mio_status {
        capi_require_arg(seq && out_path, "sequence/out_path");
        // Rebuild the input from the plan rather than re-globbing: the handle's
        // entries (and their resolved times) are what the caller inspected.
        meshioplusplus::SequenceInput in;
        for (const meshioplusplus::SequenceEntry& e : seq->mEntries)
            in.mPaths.push_back(e.mPath);
        in.mFormat = seq->mFormat;
        in.mOptions = seq->mOptions;
        for (const meshioplusplus::SequenceEntry& e : seq->mEntries)
            in.mTimes.push_back(e.mTime);
        meshioplusplus::SequenceOutput out;
        out.mPath = out_path;
        if (out_format)
            out.mFormat = out_format;
        if (opts) {
            const mio_status opt_status = write_opts_to_cxx(*opts, out.mOptions);
            if (opt_status != MIO_OK)
                return opt_status;
        }
        meshioplusplus::sequence_to_timeseries(in, out);
        return MIO_OK;
    });
}

mio_status mio_timeseries_to_sequence(const char* in_path, const char* in_format,
                                      const char* out_pattern, const char* out_format) {
    return guarded([&]() -> mio_status {
        capi_require_arg(in_path && out_pattern, "in_path/out_pattern");
        meshioplusplus::SequenceOutput out;
        out.mPath = out_pattern;
        if (out_format)
            out.mFormat = out_format;
        meshioplusplus::timeseries_to_sequence(in_path, in_format ? in_format : "",
                                               meshioplusplus::ReadOptions{}, out);
        return MIO_OK;
    });
}

mio_status mio_sequence_pipeline_run_file(const char* settings_path) {
    return guarded([&]() -> mio_status {
        capi_require_arg(settings_path, "settings_path");
        meshioplusplus::run_sequence_file(settings_path);
        return MIO_OK;
    });
}

mio_status mio_sequence_pipeline_run_json(const char* json_text) {
    return guarded([&]() -> mio_status {
        capi_require_arg(json_text, "json_text");
        meshioplusplus::run_sequence_json(json_text);
        return MIO_OK;
    });
}

}  // extern "C"
