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

/* ------------------------------------------------------------------ */
/* Version / build introspection                                       */
/* ------------------------------------------------------------------ */

// The C header repeats the release version as preprocessor macros so consumers
// can feature-detect; these pin them to the C++ ones, so the two copies cannot
// drift. (CMake separately hard-fails if either disagrees with the project
// version.) Same technique as the mio_cell_type / CellType static_asserts.
// NOLINTBEGIN(misc-redundant-expression): equal operands whenever a component is 0
static_assert(MIO_VERSION_MAJOR == MESHIOPLUSPLUS_VERSION_MAJOR &&
                  MIO_VERSION_MINOR == MESHIOPLUSPLUS_VERSION_MINOR &&
                  MIO_VERSION_PATCH == MESHIOPLUSPLUS_VERSION_PATCH,
              "MIO_VERSION_* drifted from MESHIOPLUSPLUS_VERSION_*");
// NOLINTEND(misc-redundant-expression)

const char* mio_version(void) {
    return MIO_VERSION_STRING;
}

const char* mio_mesh_backend(void) {
    return meshioplusplus::mesh_backend_name();
}

int mio_format_readable(const char* format) {
    return guarded_ptr(0, [&]() -> int {
        return format && meshioplusplus::registry_readers().count(format) ? 1 : 0;
    });
}

int mio_load_plugins(const char* paths) {
    return guarded_ptr(0, [&]() -> int {
        // The scan of MESHIOPLUSPLUS_PLUGIN_PATH has happened or will, once; this
        // is the explicit form, for a path the caller holds.
        const char* p_list = paths ? paths : std::getenv("MESHIOPLUSPLUS_PLUGIN_PATH");
        return p_list ? meshioplusplus::load_plugins(p_list) : 0;
    });
}

int mio_format_writable(const char* format) {
    return guarded_ptr(0, [&]() -> int {
        return format && meshioplusplus::registry_writers().count(format) ? 1 : 0;
    });
}

const char* mio_last_error(void) {
    return capi_last_error().c_str();
}

/* ------------------------------------------------------------------ */
/* Cell-type metadata                                                  */
/* ------------------------------------------------------------------ */

const char* mio_cell_type_name(mio_cell_type t) {
    if (t < 0 || t > MIO_CELL_Custom)
        return "";
    return meshioplusplus::cell_type_name(static_cast<meshioplusplus::CellType>(t)).c_str();
}

mio_cell_type mio_cell_type_from_name(const char* name) {
    if (!name)
        return MIO_CELL_Custom;
    return static_cast<mio_cell_type>(meshioplusplus::cell_type_from_name(name));
}

int mio_cell_type_num_nodes(mio_cell_type t) {
    if (t < 0 || t > MIO_CELL_Custom)
        return -1;
    return meshioplusplus::cell_type_num_nodes(static_cast<meshioplusplus::CellType>(t));
}

int mio_cell_type_dimension(mio_cell_type t) {
    if (t < 0 || t > MIO_CELL_Custom)
        return -1;
    return meshioplusplus::cell_type_dimension(static_cast<meshioplusplus::CellType>(t));
}

/* ------------------------------------------------------------------ */
/* Lifecycle & file I/O                                                */
/* ------------------------------------------------------------------ */

mio_mesh* mio_mesh_create(void) {
    return capi_guarded_mesh([]() { return new mio_mesh(); });
}

void mio_mesh_free(mio_mesh* mesh) {
    delete mesh;
}

mio_mesh* mio_read(const char* path, const char* format) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(path, "meshio++: path is NULL");
        std::string fmt;
        try {
            fmt = meshioplusplus::resolve_format(path, format_or_empty(format));
        } catch (const meshioplusplus::ReadError&) {
            // Extension gave nothing: fall back to a conservative content sniff.
            fmt = meshioplusplus::sniff_format(path);
            if (fmt.empty())
                throw;
        }
        auto it = meshioplusplus::registry_readers().find(fmt);
        if (it == meshioplusplus::registry_readers().end())
            throw meshioplusplus::ReadError(unknown_format_message(fmt, /*for_write=*/false));
        return new mio_mesh{it->second(path)};
    });
}

}  // extern "C"

namespace {

/** @brief Resolve a read format, falling back to a content sniff. */
std::string capi_resolve_read_format(const char* pPath, const char* pFormat) {
    try {
        return meshioplusplus::resolve_format(pPath, format_or_empty(pFormat));
    } catch (const meshioplusplus::ReadError&) {
        // Extension gave nothing: fall back to a conservative content sniff.
        std::string sniffed = meshioplusplus::sniff_format(pPath);
        if (sniffed.empty())
            throw;
        return sniffed;
    }
}

/** @brief The name list for a `mio_data_location`. */
const std::vector<std::string>& capi_metadata_names(const meshioplusplus::MeshMetadata& rMeta,
                                                    int location) {
    switch (location) {
        case MIO_DATA_POINT:
            return rMeta.mPointDataNames;
        case MIO_DATA_CELL:
            return rMeta.mCellDataNames;
        case MIO_DATA_FIELD:
            return rMeta.mFieldDataNames;
        default:
            throw meshioplusplus::ReadError("meshio++: unknown data location");
    }
}

}  // namespace

namespace meshioplusplus::capi {

/** @brief `mio_read_opts` -> `ReadOptions`; NULL means the defaults. */
meshioplusplus::ReadOptions capi_read_options(const mio_read_opts* pOpts) {
    meshioplusplus::ReadOptions out;
    if (!pOpts)
        return out;
    out.mPointsOnly = pOpts->points_only != 0;
    out.mMetadataOnly = pOpts->metadata_only != 0;
    // A NULL array pointer means "every array"; a non-NULL pointer with count 0
    // means "no arrays". Collapsing the two here would silently turn an
    // explicit "none" into "everything".
    if (pOpts->arrays) {
        std::vector<std::string> names;
        names.reserve(static_cast<std::size_t>(pOpts->num_arrays));
        for (std::int64_t i = 0; i < pOpts->num_arrays; ++i)
            names.emplace_back(pOpts->arrays[i] ? pOpts->arrays[i] : "");
        out.mDataArrays = std::move(names);  // setters copy, per the ABI contract
    }
    switch (pOpts->mmap_mode) {
        case 1:
            out.mMmap = meshioplusplus::MmapMode::On;
            break;
        case 2:
            out.mMmap = meshioplusplus::MmapMode::Off;
            break;
        default:
            out.mMmap = meshioplusplus::MmapMode::Auto;
            break;
    }
    // int64 on the ABI (the reserved slots are int64) but int in the core: a
    // step index beyond int range cannot name a real step, so reject it here
    // rather than let the narrowing wrap into a valid-looking one.
    if (pOpts->time_step > INT_MAX || pOpts->time_step < INT_MIN)
        throw meshioplusplus::ReadError("meshio++: time_step is out of range");
    out.mTimeStep = static_cast<int>(pOpts->time_step);
    out.mLenient = pOpts->lenient != 0;
    out.mPiece = pOpts->piece;
    out.mPieceSet = pOpts->piece_set != 0;
    out.mGhosts = pOpts->drop_ghosts != 0 ? meshioplusplus::GhostPolicy::Drop
                                          : meshioplusplus::GhostPolicy::Keep;
    return out;
}

}  // namespace meshioplusplus::capi

extern "C" {

// The layout the Fortran (`mio_read_opts_t`) and Julia (`_CReadOpts`, which also
// checks it at load time) mirrors are written against: every field added since
// the struct shipped took a former `reserved` slot, so it has never moved.
static_assert(sizeof(mio_read_opts) == 80, "mio_read_opts grew outside its reserved tail");

void mio_read_opts_init(mio_read_opts* opts) {
    if (!opts)
        return;
    *opts = mio_read_opts{};  // value-initialized: all zero == read everything
}

mio_mesh* mio_read_ex(const char* path, const char* format, const mio_read_opts* opts) {
    return capi_guarded_mesh([&]() -> mio_mesh* {
        capi_require(path, "meshio++: path is NULL");
        const std::string fmt = capi_resolve_read_format(path, format);
        if (!meshioplusplus::registry_readers().count(fmt) &&
            !meshioplusplus::registry_reader_supports_options(fmt))
            throw meshioplusplus::ReadError(unknown_format_message(fmt, /*for_write=*/false));
        return new mio_mesh{meshioplusplus::registry_read(path, fmt, capi_read_options(opts))};
    });
}

mio_read_metadata* mio_read_metadata_create(const char* path, const char* format) {
    return capi_guarded_null<mio_read_metadata>([&]() -> mio_read_metadata* {
        capi_require(path, "meshio++: path is NULL");
        const std::string fmt = capi_resolve_read_format(path, format);
        return new mio_read_metadata{
            meshioplusplus::registry_read_metadata(path, fmt, meshioplusplus::ReadOptions{})};
    });
}

int64_t mio_read_metadata_num_points(const mio_read_metadata* meta) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(meta->mMeta.mNumPoints);
    });
}

int64_t mio_read_metadata_point_dim(const mio_read_metadata* meta) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(meta->mMeta.mPointDim);
    });
}

int64_t mio_read_metadata_num_cells(const mio_read_metadata* meta) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(meta->mMeta.NumCells());
    });
}

int64_t mio_read_metadata_num_cell_blocks(const mio_read_metadata* meta) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(meta->mMeta.mCellBlocks.size());
    });
}

mio_status mio_read_metadata_cell_block(const mio_read_metadata* meta, int64_t index,
                                        int64_t* num_cells, int64_t* num_nodes_per_cell,
                                        int* is_ragged) {
    return guarded([&]() -> mio_status {
        capi_require_arg(meta, "metadata handle");
        if (index < 0 || static_cast<std::size_t>(index) >= meta->mMeta.mCellBlocks.size())
            return fail(MIO_ERR_INVALID_ARG, "meshio++: cell block index out of range");
        const meshioplusplus::CellBlockInfo& block =
            meta->mMeta.mCellBlocks[static_cast<std::size_t>(index)];
        if (num_cells)
            *num_cells = static_cast<std::int64_t>(block.mNumCells);
        if (num_nodes_per_cell)
            *num_nodes_per_cell = static_cast<std::int64_t>(block.mNodesPerCell);
        if (is_ragged)
            *is_ragged = block.mRagged ? 1 : 0;
        return MIO_OK;
    });
}

int64_t mio_read_metadata_cell_block_type(const mio_read_metadata* meta, int64_t index, char* buf,
                                          int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        if (index < 0 || static_cast<std::size_t>(index) >= meta->mMeta.mCellBlocks.size())
            throw meshioplusplus::ReadError("meshio++: cell block index out of range");
        return copy_string(meta->mMeta.mCellBlocks[static_cast<std::size_t>(index)].mType, buf,
                           buflen);
    });
}

int64_t mio_read_metadata_num_time_values(const mio_read_metadata* meta) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(meta->mMeta.mTimeValues.size());
    });
}

int64_t mio_read_metadata_time_values(const mio_read_metadata* meta, double* out, int64_t count) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        const std::vector<double>& values = meta->mMeta.mTimeValues;
        const std::int64_t n =
            std::min<std::int64_t>(count < 0 ? 0 : count, static_cast<std::int64_t>(values.size()));
        if (out)
            for (std::int64_t i = 0; i < n; ++i)
                out[i] = values[static_cast<std::size_t>(i)];
        return n;
    });
}

int64_t mio_read_metadata_num_regions(const mio_read_metadata* meta) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(meta->mMeta.mRegions.size());
    });
}

int64_t mio_read_metadata_region_name(const mio_read_metadata* meta, int64_t index, char* buf,
                                      int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        const std::vector<meshioplusplus::RegionSummary>& regions = meta->mMeta.mRegions;
        if (index < 0 || static_cast<std::size_t>(index) >= regions.size())
            throw meshioplusplus::ReadError("meshio++: region index " + std::to_string(index) +
                                            " out of range");
        return copy_string(regions[static_cast<std::size_t>(index)].mName, buf, buflen);
    });
}

mio_status mio_read_metadata_region_info(const mio_read_metadata* meta, int64_t index,
                                         mio_region_info* out) {
    return guarded([&]() -> mio_status {
        capi_require_arg(meta && out, "metadata/out");
        const std::vector<meshioplusplus::RegionSummary>& regions = meta->mMeta.mRegions;
        if (index < 0 || static_cast<std::size_t>(index) >= regions.size())
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: region index " + std::to_string(index) + " out of range");
        const meshioplusplus::RegionSummary& r = regions[static_cast<std::size_t>(index)];
        out->kind = static_cast<int32_t>(r.mKind);
        out->dim = static_cast<int32_t>(r.mDim);
        out->tag = r.mTag;
        out->num_entries = static_cast<int64_t>(r.mNumEntries);
        out->stride = 0;  // no entries are carried by a summary
        return MIO_OK;
    });
}

int64_t mio_read_metadata_num_names(const mio_read_metadata* meta, int location) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(capi_metadata_names(meta->mMeta, location).size());
    });
}

int64_t mio_read_metadata_name(const mio_read_metadata* meta, int location, int64_t index,
                               char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        const std::vector<std::string>& names = capi_metadata_names(meta->mMeta, location);
        if (index < 0 || static_cast<std::size_t>(index) >= names.size())
            throw meshioplusplus::ReadError("meshio++: name index out of range");
        return copy_string(names[static_cast<std::size_t>(index)], buf, buflen);
    });
}

mio_status mio_read_metadata_bbox(const mio_read_metadata* meta, double* min, double* max) {
    return guarded([&]() -> mio_status {
        capi_require_arg(meta, "metadata handle");
        if (!meta->mMeta.mHasBBox)
            return fail(MIO_ERR_NOT_FOUND,
                        "meshio++: no bounding box in this summary (a native metadata path "
                        "does not decode the point coordinates)");
        for (int d = 0; d < 3; ++d) {
            if (min)
                min[d] = meta->mMeta.mBBoxMin[d];
            if (max)
                max[d] = meta->mMeta.mBBoxMax[d];
        }
        return MIO_OK;
    });
}

int mio_read_metadata_fell_back(const mio_read_metadata* meta) {
    return guarded_ptr(-1, [&]() -> int {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return meta->mMeta.mFellBackToFullRead ? 1 : 0;
    });
}

int64_t mio_read_metadata_num_provenance_lines(const mio_read_metadata* meta) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return static_cast<std::int64_t>(meta->mMeta.mProvenance.size());
    });
}

int64_t mio_read_metadata_provenance_line(const mio_read_metadata* meta, int64_t index, char* out,
                                          int64_t cap) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_require(meta, "meshio++: metadata handle is NULL");
        const std::vector<std::string>& lines = meta->mMeta.mProvenance;
        if (index < 0 || static_cast<std::size_t>(index) >= lines.size())
            throw meshioplusplus::ReadError("meshio++: provenance line index " +
                                            std::to_string(index) + " out of range");
        return copy_string(lines[static_cast<std::size_t>(index)], out, cap);
    });
}

int mio_read_metadata_provenance_recognised(const mio_read_metadata* meta) {
    return guarded_ptr(-1, [&]() -> int {
        capi_require(meta, "meshio++: metadata handle is NULL");
        return meta->mMeta.mProvenanceRecognised ? 1 : 0;
    });
}

void mio_read_metadata_free(mio_read_metadata* meta) {
    delete meta;
}

int mio_reader_supports_options(const char* format) {
    return guarded_ptr(-1, [&]() -> int {
        capi_require(format, "meshio++: format is NULL");
        return meshioplusplus::registry_reader_supports_options(format) ? 1 : 0;
    });
}

mio_status mio_write(const char* path, const mio_mesh* mesh, const char* format) {
    return guarded([&]() -> mio_status {
        capi_require_arg(path && mesh, "path/mesh");
        std::string fmt = meshioplusplus::resolve_write_format(path, format_or_empty(format));
        meshioplusplus::detail::provenance_begin_write();
        auto it = meshioplusplus::registry_writers().find(fmt);
        if (it == meshioplusplus::registry_writers().end())
            return fail(MIO_ERR_NOT_FOUND, unknown_format_message(fmt, /*for_write=*/true));
        it->second(path, mesh->mMesh);
        return MIO_OK;
    });
}

void mio_write_opts_init(mio_write_opts* opts) {
    if (!opts)
        return;
    *opts = mio_write_opts{};  // value-initialized: all zero == mio_write()
}

void mio_gltf_opts_init(mio_gltf_opts* opts) {
    if (!opts)
        return;
    *opts = mio_gltf_opts{};
    opts->normals = opts->fields = opts->recenter = opts->by_region = opts->unlit = 1;
    opts->split_angle = 30.0;
    opts->scale = 1.0;
}

mio_status mio_write_gltf(const char* path, const mio_mesh* mesh, const mio_gltf_opts* opts) {
    return guarded([&]() -> mio_status {
        capi_require_arg(path && mesh, "path/mesh");
        meshioplusplus::GltfWriteOptions out;
        if (opts) {
            if (opts->container < 0 || opts->container > 2 || opts->up_axis < 0 ||
                opts->up_axis > 3 || opts->normal_weight < 0 || opts->normal_weight > 1 ||
                opts->compression < 0 || opts->compression > 1)
                return fail(MIO_ERR_INVALID_ARG,
                            "meshio++: invalid glTF container, axis, weight or compression");
            out.mCompression = static_cast<meshioplusplus::GltfCompression>(opts->compression);
            out.mContainer = static_cast<meshioplusplus::GltfContainer>(opts->container);
            out.mUpAxis = static_cast<meshioplusplus::GltfUpAxis>(opts->up_axis);
            out.mNormalWeight =
                static_cast<meshioplusplus::SdfPseudonormalWeight>(opts->normal_weight);
            out.mNormals = opts->normals != 0;
            out.mFields = opts->fields != 0;
            out.mRecenter = opts->recenter != 0;
            out.mByRegion = opts->by_region != 0;
            out.mUnlit = opts->unlit != 0;
            out.mSplitAngle = opts->split_angle;
            out.mScale = opts->scale;
            if (opts->component_set)
                out.mComponent = opts->component;
            if (opts->vmin_set)
                out.mVMin = opts->vmin;
            if (opts->vmax_set)
                out.mVMax = opts->vmax;
            if (opts->color_by)
                out.mColorBy = opts->color_by;
            if (opts->cmap)
                out.mCmap = opts->cmap;
            if (opts->nan_color)
                out.mNanColor = opts->nan_color;
        }
        meshioplusplus::detail::provenance_begin_write();
        meshioplusplus::write_gltf(path, mesh->mMesh, out);
        return MIO_OK;
    });
}

static_assert(sizeof(mio_gltf_opts) == 168, "mio_gltf_opts layout changed");

}  // extern "C"

namespace meshioplusplus::capi {

/// mio_write_opts -> WriteOptions, shared by mio_write_ex and
/// mio_sequence_to_timeseries_ex. Returns MIO_ERR_INVALID_ARG (via fail(),
/// which sets the thread-local message) on a bad enum value; MIO_OK otherwise.
mio_status write_opts_to_cxx(const mio_write_opts& rOpts, meshioplusplus::WriteOptions& rOut) {
    switch (rOpts.encoding) {
        case MIO_ENCODING_DEFAULT:
            break;
        case MIO_ENCODING_ASCII:
            rOut.mEncoding = meshioplusplus::WriteEncoding::Ascii;
            break;
        case MIO_ENCODING_BINARY:
            rOut.mEncoding = meshioplusplus::WriteEncoding::Binary;
            break;
        case MIO_ENCODING_RAW_APPENDED:
            rOut.mEncoding = meshioplusplus::WriteEncoding::RawAppended;
            break;
        default:
            return fail(MIO_ERR_INVALID_ARG, "meshio++: bad mio_write_opts.encoding");
    }
    switch (rOpts.codec) {
        case MIO_CODEC_DEFAULT:
            break;
        case MIO_CODEC_NONE:
            rOut.mCodec = meshioplusplus::detail::VtkCodec::None;
            rOut.mCodecSet = true;
            break;
        case MIO_CODEC_ZLIB:
            rOut.mCodec = meshioplusplus::detail::VtkCodec::Zlib;
            rOut.mCodecSet = true;
            break;
        case MIO_CODEC_LZ4:
            rOut.mCodec = meshioplusplus::detail::VtkCodec::LZ4;
            rOut.mCodecSet = true;
            break;
        case MIO_CODEC_ZSTD:
            rOut.mCodec = meshioplusplus::detail::VtkCodec::ZSTD;
            rOut.mCodecSet = true;
            break;
        case MIO_CODEC_LZF:
            rOut.mCodec = meshioplusplus::detail::VtkCodec::LZF;
            rOut.mCodecSet = true;
            break;
        default:
            return fail(MIO_ERR_INVALID_ARG, "meshio++: bad mio_write_opts.codec");
    }
    if (rOpts.float_format)
        rOut.mFloatFormat = rOpts.float_format;
    rOut.mShareFaces = rOpts.share_faces != 0;
    return MIO_OK;
}

}  // namespace meshioplusplus::capi

extern "C" {

mio_status mio_write_ex(const char* path, const mio_mesh* mesh, const char* format,
                        const mio_write_opts* opts) {
    return guarded([&]() -> mio_status {
        capi_require_arg(path && mesh, "path/mesh");
        if (!opts)
            return mio_write(path, mesh, format);

        meshioplusplus::WriteOptions w;
        const mio_status opt_status = write_opts_to_cxx(*opts, w);
        if (opt_status != MIO_OK)
            return opt_status;

        meshioplusplus::registry_write_ex(path, mesh->mMesh, format_or_empty(format), w);
        return MIO_OK;
    });
}

}  // extern "C"

namespace meshioplusplus::capi {

// Flatten a B-rep handle's nested lists for the accessors (see CapiBrepIndex).
void capi_index_brep(mio_format_info& rHandle) {
    const auto& b = std::get<meshioplusplus::BrepInfo>(rHandle.mInfo);
    auto idx = std::make_unique<CapiBrepIndex>();
    for (std::size_t f = 0; f < b.mFaces.size(); ++f) {
        const auto& face = b.mFaces[f];
        const auto fi = static_cast<std::int64_t>(f);
        const auto first_loop = static_cast<std::int64_t>(idx->mLoops.size());
        const auto first_trim = static_cast<std::int64_t>(idx->mTrims.size());
        for (const auto& loop : face.mLoops) {
            idx->mLoops.push_back({fi, static_cast<std::int64_t>(idx->mTrims.size()), &loop});
            for (const auto& t : loop.mTrims)
                idx->mTrims.push_back({fi, static_cast<std::int64_t>(idx->mLoops.size() - 1), &t});
        }
        for (const auto& t : face.mEmbeddedEdges)
            idx->mTrims.push_back({fi, -1, &t});
        idx->mFaces.push_back({first_loop, static_cast<std::int64_t>(face.mLoops.size()),
                               first_trim,
                               static_cast<std::int64_t>(idx->mTrims.size()) - first_trim});
    }
    for (const auto& e : b.mEdges) {
        idx->mEdgeRefs.push_back({static_cast<std::int64_t>(idx->mRefs.size()),
                                  static_cast<std::int64_t>(e.mTopology.size())});
        for (const auto& r : e.mTopology)
            idx->mRefs.push_back(&r);
    }
    for (const auto& v : b.mVertices) {
        idx->mVertexRefs.push_back({static_cast<std::int64_t>(idx->mRefs.size()),
                                    static_cast<std::int64_t>(v.mTopology.size())});
        for (const auto& r : v.mTopology)
            idx->mRefs.push_back(&r);
    }
    rHandle.mBrepIndex = std::move(idx);
}

}  // namespace meshioplusplus::capi

extern "C" {

static_assert(sizeof(mio_cad_read_opts) == 64, "mio_cad_read_opts layout");
static_assert(offsetof(mio_cad_read_opts, heal) == 16, "mio_cad_read_opts layout");
static_assert(offsetof(mio_cad_read_opts, geometry) == 20, "mio_cad_read_opts layout");
static_assert(offsetof(mio_cad_read_opts, sew_tolerance) == 24, "mio_cad_read_opts layout");
static_assert(offsetof(mio_cad_read_opts, reserved) == 32, "mio_cad_read_opts layout");

void mio_cad_read_opts_init(mio_cad_read_opts* opts) {
    if (!opts)
        return;
    *opts = mio_cad_read_opts{};
    opts->angular_deflection = 0.5;
}

mio_mesh* mio_read_with_info(const char* path, const char* format, const mio_read_opts* opts,
                             mio_format_info** info) {
    return mio_read_with_info2(path, format, opts, nullptr, info);
}

mio_mesh* mio_read_with_info2(const char* path, const char* format, const mio_read_opts* opts,
                              const mio_cad_read_opts* cad_opts, mio_format_info** info) {
    if (info)
        *info = nullptr;
    return capi_guarded_mesh([&]() -> mio_mesh* {
        if (!path || !info)
            throw std::invalid_argument("meshio++: path/info is NULL");
        const std::string fmt = capi_resolve_read_format(path, format);
        // The info readers below are called directly, not through the
        // registry, so a compressed file is decompressed here (registry_read
        // at the end decompresses its own). A compound extension a format owns
        // (`.vol.gz`) never reaches these branches.
        std::unique_ptr<meshioplusplus::detail::DecompressedFile> plain;
        const meshioplusplus::detail::Compression kind =
            meshioplusplus::detail::compression_from_suffix(path);
        if (kind != meshioplusplus::detail::Compression::None &&
            (fmt == "gmsh" || fmt == "mfem" || fmt == "cad_json" || fmt == "step" ||
             fmt == "iges" || fmt == "mdpa" || fmt == "exodus")) {
            plain = std::make_unique<meshioplusplus::detail::DecompressedFile>(path, kind);
            path = plain->Path().c_str();
        }
        if (fmt == "gmsh") {
            auto handle = std::make_unique<mio_format_info>();
            handle->mFormat = fmt;
            meshioplusplus::GmshInfo gmsh;
            auto mesh = std::make_unique<mio_mesh>(
                mio_mesh{meshioplusplus::read_gmsh(path, gmsh, capi_read_options(opts))});
            handle->mInfo = std::move(gmsh);
            *info = handle.release();
            return mesh.release();
        }
        if (fmt == "mfem") {
            auto handle = std::make_unique<mio_format_info>();
            handle->mFormat = fmt;
            meshioplusplus::NurbsInfo nurbs;
            auto mesh = std::make_unique<mio_mesh>(
                mio_mesh{meshioplusplus::read_mfem(path, {}, capi_read_options(opts), nurbs)});
            handle->mInfo = std::move(nurbs);
            *info = handle.release();
            return mesh.release();
        }
        if (fmt == "cad_json" || fmt == "step" || fmt == "iges" || fmt == "openscad") {
            auto handle = std::make_unique<mio_format_info>();
            handle->mFormat = fmt;
            meshioplusplus::BrepInfo brep;
            meshioplusplus::CadReadOptions cad;
            if (cad_opts) {
                cad.mDeflection = cad_opts->deflection;
                cad.mAngularDeflection = cad_opts->angular_deflection;
                cad.mHeal = cad_opts->heal != 0;
                cad.mSewTolerance = cad_opts->sew_tolerance;
                if (cad_opts->geometry < MIO_CAD_GEOMETRY_AUTO ||
                    cad_opts->geometry > MIO_CAD_GEOMETRY_TESSELLATED)
                    throw std::invalid_argument(
                        "meshio++: mio_cad_read_opts.geometry is no mio_cad_geometry");
                cad.mGeometry = static_cast<meshioplusplus::CadGeometry>(cad_opts->geometry);
            }
            meshioplusplus::OpenScadReadOptions scad_opts;
            scad_opts.mCad = cad;
            auto mesh = std::make_unique<mio_mesh>(
                mio_mesh{fmt == "cad_json" ? meshioplusplus::read_cad_json(path, brep)
                         : fmt == "step"   ? meshioplusplus::read_step(path, brep, cad)
                         : fmt == "iges"   ? meshioplusplus::read_iges(path, brep, cad)
                                           : meshioplusplus::read_openscad(path, brep, scad_opts)});
            handle->mInfo = std::move(brep);
            capi_index_brep(*handle);
            *info = handle.release();
            return mesh.release();
        }
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        if (fmt == "exodus") {
            auto handle = std::make_unique<mio_format_info>();
            handle->mFormat = fmt;
            meshioplusplus::ExodusInfo exodus;
            auto mesh = std::make_unique<mio_mesh>(
                mio_mesh{meshioplusplus::read_exodus(path, exodus, capi_read_options(opts))});
            handle->mInfo = std::move(exodus);
            *info = handle.release();
            return mesh.release();
        }
#endif
        if (fmt == "mdpa") {
            auto handle = std::make_unique<mio_format_info>();
            handle->mFormat = fmt;
            meshioplusplus::MdpaInfo mdpa;
            auto mesh = std::make_unique<mio_mesh>(
                mio_mesh{meshioplusplus::read_mdpa(path, mdpa, capi_read_options(opts))});
            handle->mInfo = std::move(mdpa);
            *info = handle.release();
            return mesh.release();
        }
        if (!meshioplusplus::registry_readers().count(fmt) &&
            !meshioplusplus::registry_reader_supports_options(fmt))
            throw meshioplusplus::ReadError(unknown_format_message(fmt, /*for_write=*/false));
        return new mio_mesh{meshioplusplus::registry_read(path, fmt, capi_read_options(opts))};
    });
}

mio_status mio_write_with_info(const char* path, const mio_mesh* mesh, const char* format,
                               const mio_format_info* info) {
    return guarded([&]() -> mio_status {
        capi_require_arg(path && mesh, "path/mesh");
        if (!info)
            return mio_write(path, mesh, format);
        const std::string fmt = meshioplusplus::resolve_write_format(path, format_or_empty(format));
        const bool brep_as_cad_json =
            fmt == "cad_json" && std::holds_alternative<meshioplusplus::BrepInfo>(info->mInfo);
        if (fmt != info->mFormat && !(fmt == "gmsh22" && info->mFormat == "gmsh") &&
            !brep_as_cad_json)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: a '" + info->mFormat +
                                                 "' side channel cannot be written as '" + fmt +
                                                 "'");
        meshioplusplus::detail::provenance_begin_write();
        if (const auto* p_gmsh = std::get_if<meshioplusplus::GmshInfo>(&info->mInfo)) {
            if (fmt == "gmsh22")
                meshioplusplus::write_gmsh22(path, mesh->mMesh, true, *p_gmsh);
            else
                meshioplusplus::write_gmsh41(path, mesh->mMesh, true, *p_gmsh);
            return MIO_OK;
        }
        if (const auto* p_mdpa = std::get_if<meshioplusplus::MdpaInfo>(&info->mInfo)) {
            meshioplusplus::write_mdpa(path, mesh->mMesh, *p_mdpa);
            return MIO_OK;
        }
        if (const auto* p_nurbs = std::get_if<meshioplusplus::NurbsInfo>(&info->mInfo)) {
            meshioplusplus::write_mfem(path, mesh->mMesh, false, *p_nurbs);
            return MIO_OK;
        }
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
        if (const auto* p_exodus = std::get_if<meshioplusplus::ExodusInfo>(&info->mInfo)) {
            meshioplusplus::write_exodus(path, mesh->mMesh, *p_exodus);
            return MIO_OK;
        }
#endif
        if (const auto* p_brep = std::get_if<meshioplusplus::BrepInfo>(&info->mInfo)) {
            if (fmt == "cad_json") {
                meshioplusplus::write_cad_json(path, mesh->mMesh, *p_brep);
                return MIO_OK;
            }
        }
        return mio_write(path, mesh, format);
    });
}

int64_t mio_format_info_format(const mio_format_info* info, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        if (!info)
            throw std::invalid_argument("meshio++: format info handle is NULL");
        return copy_string(info->mFormat, buf, buflen);
    });
}

void mio_format_info_free(mio_format_info* info) {
    delete info;
}

}  // extern "C"

namespace {
static const meshioplusplus::GmshInfo& capi_gmsh(const mio_format_info* pInfo) {
    if (!pInfo)
        throw std::invalid_argument("meshio++: format info handle is NULL");
    const auto* info = std::get_if<meshioplusplus::GmshInfo>(&pInfo->mInfo);
    if (!info)
        throw std::invalid_argument("meshio++: not a gmsh side channel");
    return *info;
}
std::size_t capi_gmsh_count(const meshioplusplus::GmshInfo& rInfo, int section) {
    if (section == MIO_GMSH_BOUNDING_ENTITIES)
        return rInfo.mBoundingEntities.size();
    if (section == MIO_GMSH_PERIODIC)
        return rInfo.mPeriodic.size();
    throw std::invalid_argument("meshio++: unknown gmsh side-channel section");
}
}  // namespace

extern "C" {

int64_t mio_gmsh_info_count(const mio_format_info* info, int32_t section) {
    return capi_guarded_count([&]() -> std::int64_t {
        return static_cast<std::int64_t>(capi_gmsh_count(capi_gmsh(info), section));
    });
}

mio_status mio_gmsh_info_array(const mio_format_info* info, int32_t section, int64_t index,
                               int32_t field, const void** data, mio_dtype* dtype, int32_t* ndim,
                               int64_t* shape) {
    return guarded([&]() -> mio_status {
        const auto& gmsh = capi_gmsh(info);
        if (index < 0 || static_cast<std::size_t>(index) >= capi_gmsh_count(gmsh, section))
            return fail(MIO_ERR_INVALID_ARG, "meshio++: gmsh side-channel index out of range");
        if (section == MIO_GMSH_BOUNDING_ENTITIES && field == 0) {
            const auto& tags = gmsh.mBoundingEntities[static_cast<std::size_t>(index)];
            return array_out(
                meshioplusplus::NDArray::MakeView(
                    meshioplusplus::DType::Int32, {tags.size()},
                    reinterpret_cast<std::byte*>(const_cast<std::int32_t*>(tags.data()))),
                data, dtype, ndim, shape);
        }
        if (section == MIO_GMSH_PERIODIC) {
            const auto& link = gmsh.mPeriodic[static_cast<std::size_t>(index)];
            if (field == 0)
                return array_out(meshioplusplus::NDArray::MakeView(
                                     meshioplusplus::DType::Int32, {3},
                                     reinterpret_cast<std::byte*>(
                                         const_cast<std::int32_t*>(link.mEntityTags.data()))),
                                 data, dtype, ndim, shape);
            if (field == 1)
                return array_out(
                    meshioplusplus::NDArray::MakeView(
                        meshioplusplus::DType::Float64, {link.mAffine.size()},
                        reinterpret_cast<std::byte*>(const_cast<double*>(link.mAffine.data()))),
                    data, dtype, ndim, shape);
            if (field == 2)
                return array_out(link.mNodePairs, data, dtype, ndim, shape);
        }
        return fail(MIO_ERR_INVALID_ARG, "meshio++: unknown gmsh side-channel array field");
    });
}

}  // extern "C"

namespace {

/// The ExodusInfo behind a handle, or a throw naming what it is instead.
const meshioplusplus::ExodusInfo& capi_exodus(const mio_format_info* pInfo) {
    if (!pInfo)
        throw std::invalid_argument("meshio++: format info handle is NULL");
    const auto* info = std::get_if<meshioplusplus::ExodusInfo>(&pInfo->mInfo);
    if (!info)
        throw std::invalid_argument("meshio++: not an exodus side channel");
    return *info;
}

std::size_t capi_exodus_count(const meshioplusplus::ExodusInfo& rInfo, int Section) {
    switch (Section) {
        case MIO_EXODUS_INFO_RECORDS:
            return rInfo.mInfoRecords.size();
        case MIO_EXODUS_QA_RECORDS:
            return rInfo.mQaRecords.size();
        case MIO_EXODUS_ASSEMBLIES:
            return rInfo.mAssemblies.size();
        default:
            throw std::invalid_argument("meshio++: unknown exodus side-channel section");
    }
}

/// Item @p Index of @p Section, checked.
std::size_t capi_exodus_item(const meshioplusplus::ExodusInfo& rInfo, int Section,
                             std::int64_t Index) {
    if (Index < 0 || static_cast<std::size_t>(Index) >= capi_exodus_count(rInfo, Section))
        throw std::invalid_argument("meshio++: exodus side-channel index out of range");
    return static_cast<std::size_t>(Index);
}

}  // namespace

extern "C" {

int64_t mio_exodus_info_count(const mio_format_info* info, int32_t section) {
    return capi_guarded_count([&]() -> std::int64_t {
        return static_cast<std::int64_t>(capi_exodus_count(capi_exodus(info), section));
    });
}

mio_status mio_exodus_info_int(const mio_format_info* info, int32_t section, int64_t index,
                               int32_t field, int64_t* value) {
    return guarded([&]() -> mio_status {
        const auto& exodus = capi_exodus(info);
        const std::size_t i = capi_exodus_item(exodus, section, index);
        capi_require_arg(value, "value");
        if (section != MIO_EXODUS_ASSEMBLIES || field < 0 || field > 2)
            return fail(MIO_ERR_INVALID_ARG, "meshio++: unknown exodus side-channel integer field");
        const auto& assembly = exodus.mAssemblies[i];
        *value = field == 0   ? assembly.mId
                 : field == 1 ? static_cast<std::int64_t>(assembly.mType)
                              : static_cast<std::int64_t>(assembly.mMembers.size());
        return MIO_OK;
    });
}

int64_t mio_exodus_info_string(const mio_format_info* info, int32_t section, int64_t index,
                               int64_t field, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        const auto& exodus = capi_exodus(info);
        const std::size_t i = capi_exodus_item(exodus, section, index);
        const auto f = static_cast<std::size_t>(field);
        if (section == MIO_EXODUS_INFO_RECORDS && field == 0)
            return copy_string(exodus.mInfoRecords[i], buf, buflen);
        if (section == MIO_EXODUS_QA_RECORDS && field >= 0 && f < 4)
            return copy_string(exodus.mQaRecords[i][f], buf, buflen);
        if (section == MIO_EXODUS_ASSEMBLIES) {
            const auto& assembly = exodus.mAssemblies[i];
            if (field == 0)
                return copy_string(assembly.mName, buf, buflen);
            if (field > 0 && f <= assembly.mMembers.size())
                return copy_string(assembly.mMembers[f - 1], buf, buflen);
        }
        throw std::invalid_argument("meshio++: unknown exodus side-channel string field");
    });
}

}  // extern "C"

namespace {

/// The NurbsInfo behind a handle, or a throw naming what it is instead.
static const meshioplusplus::NurbsInfo& capi_nurbs(const mio_format_info* pInfo) {
    if (!pInfo)
        throw std::invalid_argument("meshio++: format info handle is NULL");
    const auto* info = std::get_if<meshioplusplus::NurbsInfo>(&pInfo->mInfo);
    if (!info)
        throw std::invalid_argument("meshio++: not an mfem (NURBS) side channel");
    return *info;
}

std::size_t capi_nurbs_count(const meshioplusplus::NurbsInfo& rInfo, int Section) {
    switch (Section) {
        case MIO_NURBS_PATCHES:
            return rInfo.mPatches.size();
        case MIO_NURBS_FIELDS:
            return rInfo.mFieldNames.size();
        case MIO_NURBS_TOPOLOGY:
            return rInfo.mTopology.mDimension ? 1 : 0;
        case MIO_NURBS_CELL_MAP:
            return rInfo.mPatches.empty() ? 0 : 1;
        default:
            throw std::invalid_argument("meshio++: unknown NURBS side-channel section");
    }
}

bool capi_nurbs_in_range(const meshioplusplus::NurbsInfo& rInfo, int Section, std::int64_t Index) {
    return Section >= MIO_NURBS_PATCHES && Section <= MIO_NURBS_CELL_MAP && Index >= 0 &&
           static_cast<std::size_t>(Index) < capi_nurbs_count(rInfo, Section);
}

static std::string capi_nurbs_bad_field(int Section, int Field) {
    return "meshio++: NURBS side-channel section " + std::to_string(Section) +
           " has no such field " + std::to_string(Field);
}

}  // namespace

extern "C" {

int64_t mio_nurbs_info_count(const mio_format_info* info, int32_t section) {
    return capi_guarded_count([&]() -> std::int64_t {
        return static_cast<std::int64_t>(capi_nurbs_count(capi_nurbs(info), section));
    });
}

mio_status mio_nurbs_info_int(const mio_format_info* info, int32_t section, int64_t index,
                              int32_t field, int64_t* value) {
    return guarded([&]() -> mio_status {
        const meshioplusplus::NurbsInfo& r_info = capi_nurbs(info);
        if (!capi_nurbs_in_range(r_info, section, index))
            return fail(MIO_ERR_INVALID_ARG, "meshio++: NURBS side-channel index out of range");
        const auto i = static_cast<std::size_t>(index);
        std::int64_t v = 0;
        if (section == MIO_NURBS_PATCHES && field == 0)
            v = static_cast<std::int64_t>(r_info.mPatches[i].mDegrees.size());
        else if (section == MIO_NURBS_PATCHES && field == 1)
            v = r_info.mPatches[i].mControlPoints.Shape().size() == 2
                    ? static_cast<std::int64_t>(r_info.mPatches[i].mControlPoints.Shape()[1])
                    : 0;
        else if (section == MIO_NURBS_TOPOLOGY && field == 0)
            v = r_info.mTopology.mDimension;
        else if (section == MIO_NURBS_TOPOLOGY && field == 1)
            v = r_info.mTopology.mNumVertices;
        else
            return fail(MIO_ERR_INVALID_ARG, capi_nurbs_bad_field(section, field));
        if (value)
            *value = v;
        return MIO_OK;
    });
}

mio_status mio_nurbs_info_array(const mio_format_info* info, int32_t section, int64_t index,
                                int32_t field, const void** data, mio_dtype* dtype, int32_t* ndim,
                                int64_t* shape) {
    return guarded([&]() -> mio_status {
        const meshioplusplus::NurbsInfo& r_info = capi_nurbs(info);
        if (!capi_nurbs_in_range(r_info, section, index))
            return fail(MIO_ERR_INVALID_ARG, "meshio++: NURBS side-channel index out of range");
        const auto i = static_cast<std::size_t>(index);
        if (section == MIO_NURBS_PATCHES) {
            const meshioplusplus::NurbsPatch& p = r_info.mPatches[i];
            if (field == 0)
                return array_out(
                    meshioplusplus::NDArray::MakeView(
                        meshioplusplus::DType::Int32, {p.mDegrees.size()},
                        reinterpret_cast<std::byte*>(const_cast<std::int32_t*>(p.mDegrees.data()))),
                    data, dtype, ndim, shape);
            if (field == 1)
                return array_out(p.mControlPoints, data, dtype, ndim, shape);
            if (field == 2)
                return array_out(p.mWeights, data, dtype, ndim, shape);
            if (field >= 3 && field < 6 && static_cast<std::size_t>(field - 3) < p.mKnots.size()) {
                const std::vector<double>& k = p.mKnots[static_cast<std::size_t>(field - 3)];
                return array_out(meshioplusplus::NDArray::MakeView(
                                     meshioplusplus::DType::Float64, {k.size()},
                                     reinterpret_cast<std::byte*>(const_cast<double*>(k.data()))),
                                 data, dtype, ndim, shape);
            }
            if (field >= 6 && static_cast<std::size_t>(field - 6) < p.mFields.size())
                return array_out(p.mFields[static_cast<std::size_t>(field - 6)], data, dtype, ndim,
                                 shape);
        } else if (section == MIO_NURBS_TOPOLOGY) {
            const meshioplusplus::NurbsTopology& t = r_info.mTopology;
            const meshioplusplus::NDArray* arrays[] = {&t.mPatchVertices, &t.mPatchAttributes,
                                                       &t.mBoundaryVertices, &t.mBoundaryAttributes,
                                                       &t.mEdges};
            if (field >= 0 && field < 5)
                return array_out(*arrays[field], data, dtype, ndim, shape);
        } else if (section == MIO_NURBS_CELL_MAP) {
            const meshioplusplus::NDArray* arrays[] = {&r_info.mCellPatch, &r_info.mCellSpan,
                                                       &r_info.mBoundaryCellPatch};
            if (field >= 0 && field < 3)
                return array_out(*arrays[field], data, dtype, ndim, shape);
        }
        return fail(MIO_ERR_INVALID_ARG, capi_nurbs_bad_field(section, field));
    });
}

int64_t mio_nurbs_info_string(const mio_format_info* info, int32_t section, int64_t index,
                              int32_t field, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        const meshioplusplus::NurbsInfo& r_info = capi_nurbs(info);
        if (!capi_nurbs_in_range(r_info, section, index))
            throw std::invalid_argument("meshio++: NURBS side-channel index out of range");
        if (section == MIO_NURBS_FIELDS && field == 0)
            return copy_string(r_info.mFieldNames[static_cast<std::size_t>(index)], buf, buflen);
        throw std::invalid_argument(capi_nurbs_bad_field(section, field));
    });
}

}  // extern "C"

namespace {

/// The BrepInfo (and its index) behind a handle, or a throw naming what it is.
static const meshioplusplus::BrepInfo& capi_brep(const mio_format_info* pInfo) {
    if (!pInfo)
        throw std::invalid_argument("meshio++: format info handle is NULL");
    const auto* info = std::get_if<meshioplusplus::BrepInfo>(&pInfo->mInfo);
    if (!info || !pInfo->mBrepIndex)
        throw std::invalid_argument("meshio++: not a B-rep side channel ('" + pInfo->mFormat +
                                    "')");
    return *info;
}

std::size_t capi_brep_count(const mio_format_info* pInfo, int Section) {
    const meshioplusplus::BrepInfo& b = capi_brep(pInfo);
    const CapiBrepIndex& idx = *pInfo->mBrepIndex;
    switch (Section) {
        case MIO_BREP_FILE:
            return 1;
        case MIO_BREP_BREPS:
            return b.mBreps.size();
        case MIO_BREP_PATCHES:
            return b.mPatches.size();
        case MIO_BREP_FACES:
            return b.mFaces.size();
        case MIO_BREP_LOOPS:
            return idx.mLoops.size();
        case MIO_BREP_TRIMS:
            return idx.mTrims.size();
        case MIO_BREP_EDGES:
            return b.mEdges.size();
        case MIO_BREP_VERTICES:
            return b.mVertices.size();
        case MIO_BREP_REFS:
            return idx.mRefs.size();
        default:
            throw std::invalid_argument("meshio++: unknown B-rep side-channel section");
    }
}

void capi_brep_check(const mio_format_info* pInfo, int Section, std::int64_t Index) {
    if (Index < 0 || static_cast<std::size_t>(Index) >= capi_brep_count(pInfo, Section))
        throw std::invalid_argument("meshio++: B-rep side-channel index out of range");
}

[[noreturn]] void capi_brep_bad_field(int Section, int Field) {
    throw std::invalid_argument("meshio++: B-rep side-channel section " + std::to_string(Section) +
                                " has no such field " + std::to_string(Field));
}

/// The curve an item's curve fields describe (a trim's parameter curve, an
/// edge's 3-D curve), or null.
const meshioplusplus::BrepCurve* capi_brep_curve(const mio_format_info* pInfo, int Section,
                                                 std::size_t Index) {
    const meshioplusplus::BrepInfo& b = capi_brep(pInfo);
    if (Section == MIO_BREP_TRIMS)
        return &pInfo->mBrepIndex->mTrims[Index].mpTrim->mCurve;
    if (Section == MIO_BREP_EDGES && b.mEdges[Index].mHasCurve)
        return &b.mEdges[Index].mCurve;
    return nullptr;
}

static meshioplusplus::NDArray capi_doubles_view(const std::vector<double>& rV) {
    return meshioplusplus::NDArray::MakeView(
        meshioplusplus::DType::Float64, {rV.size()},
        reinterpret_cast<std::byte*>(const_cast<double*>(rV.data())));
}

static meshioplusplus::NDArray capi_int64s_view(const std::vector<std::int64_t>& rV) {
    return meshioplusplus::NDArray::MakeView(
        meshioplusplus::DType::Int64, {rV.size()},
        reinterpret_cast<std::byte*>(const_cast<std::int64_t*>(rV.data())));
}

// guarded(), with a bad handle, section, index or field reported as
// MIO_ERR_INVALID_ARG rather than an internal error.
extern "C++" {
template <class F>
mio_status capi_brep_guarded(F&& f) {
    return guarded([&]() -> mio_status {
        try {
            return f();
        } catch (const std::invalid_argument& e) {
            return fail(MIO_ERR_INVALID_ARG, e.what());
        }
    });
}
}  // extern "C++"

}  // namespace

extern "C" {

int64_t mio_brep_info_count(const mio_format_info* info, int32_t section) {
    return capi_guarded_count([&]() -> std::int64_t {
        return static_cast<std::int64_t>(capi_brep_count(info, section));
    });
}

mio_status mio_brep_info_int(const mio_format_info* info, int32_t section, int64_t index,
                             int32_t field, int64_t* value) {
    return capi_brep_guarded([&]() -> mio_status {
        capi_brep_check(info, section, index);
        const meshioplusplus::BrepInfo& b = capi_brep(info);
        const CapiBrepIndex& idx = *info->mBrepIndex;
        const auto i = static_cast<std::size_t>(index);
        std::int64_t v = 0;
        bool found = true;
        if (field >= 10) {
            const meshioplusplus::BrepCurve* c = capi_brep_curve(info, section, i);
            if (!c)
                capi_brep_bad_field(section, field);
            if (field == 10)
                v = c->mDegree;
            else if (field == 11)
                v = c->mRational;
            else if (field == 12)
                v = c->mReducedKnots;
            else
                found = false;
        } else if (section == MIO_BREP_BREPS && field == 0) {
            v = b.mBreps[i].mId;
        } else if (section == MIO_BREP_PATCHES && (field == 0 || field == 1)) {
            const auto& d = b.mPatches[i].mDegrees;
            v = static_cast<std::size_t>(field) < d.size() ? d[static_cast<std::size_t>(field)] : 0;
        } else if (section == MIO_BREP_FACES) {
            const auto& f = b.mFaces[i];
            const std::int64_t fields[] = {f.mId,
                                           f.mPatch,
                                           f.mSwappedNormal,
                                           f.mTrimmed,
                                           f.mRational,
                                           f.mReducedKnots,
                                           idx.mFaces[i][0],
                                           idx.mFaces[i][1],
                                           idx.mFaces[i][2],
                                           idx.mFaces[i][3]};
            if (field >= 0 && field < 10)
                v = fields[field];
            else
                found = false;
        } else if (section == MIO_BREP_LOOPS && field >= 0 && field <= 2) {
            const auto& l = idx.mLoops[i];
            v = field == 0   ? l.mFace
                : field == 1 ? l.mFirstTrim
                             : static_cast<std::int64_t>(l.mpLoop->mTrims.size());
        } else if (section == MIO_BREP_TRIMS && field >= 0 && field <= 3) {
            const auto& t = idx.mTrims[i];
            v = field == 0   ? t.mFace
                : field == 1 ? t.mLoop
                : field == 2 ? t.mpTrim->mTrimIndex
                             : static_cast<std::int64_t>(t.mpTrim->mDirection);
        } else if (section == MIO_BREP_EDGES && field >= 0 && field <= 3) {
            const auto& e = b.mEdges[i];
            v = field == 0   ? e.mId
                : field == 1 ? static_cast<std::int64_t>(e.mHasCurve)
                             : idx.mEdgeRefs[i][static_cast<std::size_t>(field - 2)];
        } else if (section == MIO_BREP_VERTICES && field >= 0 && field <= 2) {
            v = field == 0 ? b.mVertices[i].mId
                           : idx.mVertexRefs[i][static_cast<std::size_t>(field - 1)];
        } else if (section == MIO_BREP_REFS && field >= 0 && field <= 2) {
            const auto* r = idx.mRefs[i];
            v = field == 0 ? r->mId : field == 1 ? r->mTrimIndex : r->mRelativeDirection;
        } else {
            found = false;
        }
        if (!found)
            capi_brep_bad_field(section, field);
        if (value)
            *value = v;
        return MIO_OK;
    });
}

mio_status mio_brep_info_array(const mio_format_info* info, int32_t section, int64_t index,
                               int32_t field, const void** data, mio_dtype* dtype, int32_t* ndim,
                               int64_t* shape) {
    return capi_brep_guarded([&]() -> mio_status {
        capi_brep_check(info, section, index);
        const meshioplusplus::BrepInfo& b = capi_brep(info);
        const auto i = static_cast<std::size_t>(index);
        if (field >= 10) {
            const meshioplusplus::BrepCurve* c = capi_brep_curve(info, section, i);
            if (c) {
                if (field == 10)
                    return array_out(c->mControlPoints, data, dtype, ndim, shape);
                if (field == 11)
                    return array_out(c->mWeights, data, dtype, ndim, shape);
                if (field == 12)
                    return array_out(capi_doubles_view(c->mKnots), data, dtype, ndim, shape);
                if (field == 13)
                    return array_out(c->mIds, data, dtype, ndim, shape);
                if (field == 14)
                    return array_out(capi_doubles_view(c->mActiveRange), data, dtype, ndim, shape);
            }
        } else if (section == MIO_BREP_BREPS && field >= 0 && field <= 2) {
            const auto& br = b.mBreps[i];
            const std::vector<std::int64_t>* lists[] = {&br.mFaces, &br.mEdges, &br.mVertices};
            return array_out(capi_int64s_view(*lists[field]), data, dtype, ndim, shape);
        } else if (section == MIO_BREP_PATCHES) {
            const auto& p = b.mPatches[i];
            if (field == 0)
                return array_out(p.mControlPoints, data, dtype, ndim, shape);
            if (field == 1)
                return array_out(p.mWeights, data, dtype, ndim, shape);
            if ((field == 2 || field == 3) && static_cast<std::size_t>(field - 2) < p.mKnots.size())
                return array_out(capi_doubles_view(p.mKnots[static_cast<std::size_t>(field - 2)]),
                                 data, dtype, ndim, shape);
        } else if (section == MIO_BREP_FACES && field == 0) {
            return array_out(b.mFaces[i].mControlPointIds, data, dtype, ndim, shape);
        } else if (section == MIO_BREP_REFS && field == 0) {
            return array_out(capi_doubles_view(info->mBrepIndex->mRefs[i]->mLocalCoordinates), data,
                             dtype, ndim, shape);
        }
        capi_brep_bad_field(section, field);
    });
}

int64_t mio_brep_info_string(const mio_format_info* info, int32_t section, int64_t index,
                             int32_t field, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        capi_brep_check(info, section, index);
        const meshioplusplus::BrepInfo& b = capi_brep(info);
        const CapiBrepIndex& idx = *info->mBrepIndex;
        const auto i = static_cast<std::size_t>(index);
        const std::string* text = nullptr;
        if (field == 10) {
            if (const meshioplusplus::BrepCurve* c = capi_brep_curve(info, section, i))
                text = &c->mExtra;
        } else if (section == MIO_BREP_FILE && field == 0) {
            text = &b.mExtra;
        } else if (section == MIO_BREP_BREPS && (field == 0 || field == 1)) {
            text = field == 0 ? &b.mBreps[i].mName : &b.mBreps[i].mExtra;
        } else if (section == MIO_BREP_FACES && field >= 0 && field <= 2) {
            const auto& f = b.mFaces[i];
            text = field == 0 ? &f.mName : field == 1 ? &f.mExtra : &f.mSurfaceExtra;
        } else if (section == MIO_BREP_LOOPS && (field == 0 || field == 1)) {
            text = field == 0 ? &idx.mLoops[i].mpLoop->mType : &idx.mLoops[i].mpLoop->mExtra;
        } else if (section == MIO_BREP_TRIMS && field == 0) {
            text = &idx.mTrims[i].mpTrim->mExtra;
        } else if (section == MIO_BREP_EDGES && (field == 0 || field == 1)) {
            text = field == 0 ? &b.mEdges[i].mName : &b.mEdges[i].mExtra;
        } else if (section == MIO_BREP_VERTICES && (field == 0 || field == 1)) {
            text = field == 0 ? &b.mVertices[i].mName : &b.mVertices[i].mExtra;
        } else if (section == MIO_BREP_REFS && (field == 0 || field == 1)) {
            text = field == 0 ? &idx.mRefs[i]->mName : &idx.mRefs[i]->mExtra;
        }
        if (!text)
            capi_brep_bad_field(section, field);
        return copy_string(*text, buf, buflen);
    });
}

}  // extern "C"

namespace {

/// The MdpaInfo behind a handle, or a throw naming what it is instead.
static const meshioplusplus::MdpaInfo& capi_mdpa(const mio_format_info* pInfo) {
    if (!pInfo)
        throw std::invalid_argument("meshio++: format info handle is NULL");
    const auto* p_mdpa = std::get_if<meshioplusplus::MdpaInfo>(&pInfo->mInfo);
    if (!p_mdpa)
        throw std::invalid_argument("meshio++: not an mdpa side channel ('" + pInfo->mFormat +
                                    "')");
    return *p_mdpa;
}

std::size_t capi_mdpa_count(const meshioplusplus::MdpaInfo& rInfo, int32_t Section) {
    switch (Section) {
        case MIO_MDPA_PROPERTIES:
            return rInfo.mProperties.size();
        case MIO_MDPA_ENTITY_NAMES:
            return rInfo.mEntityNames.size();
        case MIO_MDPA_SKIPPED:
            return rInfo.mSkippedConstructs.size();
        case MIO_MDPA_MODEL_PART_DATA:
            return 1;
        case MIO_MDPA_TABLES:
            return rInfo.mTables.size();
        case MIO_MDPA_GEOMETRIES:
            return rInfo.mGeometries.size();
        case MIO_MDPA_MESH_BLOCKS:
            return rInfo.mMeshBlocks.size();
        case MIO_MDPA_SUBMODELPARTS:
            return rInfo.mSubModelParts.size();
        case MIO_MDPA_RAW_BLOCKS:
            return rInfo.mRawBlocks.size();
        default:
            throw std::invalid_argument("meshio++: unknown mdpa section " +
                                        std::to_string(Section));
    }
}

std::size_t capi_mdpa_index(const meshioplusplus::MdpaInfo& rInfo, int32_t Section, int64_t Index) {
    const std::size_t n = capi_mdpa_count(rInfo, Section);
    if (Index < 0 || static_cast<std::size_t>(Index) >= n)
        throw std::out_of_range("meshio++: mdpa section " + std::to_string(Section) + " index " +
                                std::to_string(Index) + " out of range (" + std::to_string(n) +
                                " items)");
    return static_cast<std::size_t>(Index);
}

[[noreturn]] void capi_mdpa_bad_field(int32_t Section, int32_t Field) {
    throw std::invalid_argument("meshio++: mdpa section " + std::to_string(Section) +
                                " has no such field " + std::to_string(Field));
}

/// The key/value entries of item @p Index of a section that has them.
static const std::vector<meshioplusplus::PropertyValue>& capi_mdpa_data(
    const meshioplusplus::MdpaInfo& rInfo, int32_t Section, int64_t Index) {
    const std::size_t i = capi_mdpa_index(rInfo, Section, Index);
    switch (Section) {
        case MIO_MDPA_PROPERTIES:
            return rInfo.mProperties[i].mValues;
        case MIO_MDPA_MODEL_PART_DATA:
            return rInfo.mModelPartData;
        case MIO_MDPA_MESH_BLOCKS:
            return rInfo.mMeshBlocks[i].mData;
        case MIO_MDPA_SUBMODELPARTS:
            return rInfo.mSubModelParts[i].mData;
        default:
            throw std::invalid_argument("meshio++: mdpa section " + std::to_string(Section) +
                                        " has no data entries");
    }
}

static const meshioplusplus::PropertyValue& capi_mdpa_entry(const meshioplusplus::MdpaInfo& rInfo,
                                                            int32_t Section, int64_t Index,
                                                            int64_t Entry) {
    const auto& data = capi_mdpa_data(rInfo, Section, Index);
    if (Entry < 0 || static_cast<std::size_t>(Entry) >= data.size())
        throw std::out_of_range("meshio++: mdpa data entry " + std::to_string(Entry) +
                                " out of range (" + std::to_string(data.size()) + " entries)");
    return data[static_cast<std::size_t>(Entry)];
}

/// Borrow a std::vector<int64_t> as a 1-D Int64 array.
mio_status capi_ids_out(const std::vector<std::int64_t>& rIds, const void** ppData,
                        mio_dtype* pDtype, int32_t* pNdim, int64_t* pShape) {
    if (ppData)
        *ppData = rIds.data();
    if (pDtype)
        *pDtype = MIO_INT64;
    if (pNdim)
        *pNdim = 1;
    if (pShape)
        pShape[0] = static_cast<int64_t>(rIds.size());
    return MIO_OK;
}

}  // namespace

extern "C" {

int64_t mio_mdpa_info_count(const mio_format_info* info, int32_t section) {
    return capi_guarded_count([&]() -> std::int64_t {
        return static_cast<std::int64_t>(capi_mdpa_count(capi_mdpa(info), section));
    });
}

int64_t mio_mdpa_info_string(const mio_format_info* info, int32_t section, int64_t index,
                             int32_t field, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        const meshioplusplus::MdpaInfo& r_info = capi_mdpa(info);
        const std::size_t i = capi_mdpa_index(r_info, section, index);
        switch (section) {
            case MIO_MDPA_ENTITY_NAMES:
                if (field == 0)
                    return copy_string(r_info.mEntityNames[i].mName, buf, buflen);
                break;
            case MIO_MDPA_SKIPPED:
                if (field == 0)
                    return copy_string(r_info.mSkippedConstructs[i], buf, buflen);
                break;
            case MIO_MDPA_TABLES:
                if (field == 0)
                    return copy_string(r_info.mTables[i].mKey, buf, buflen);
                break;
            case MIO_MDPA_GEOMETRIES:
                if (field == 0)
                    return copy_string(r_info.mGeometries[i].mName, buf, buflen);
                if (field == 1)
                    return copy_string(r_info.mGeometries[i].mType, buf, buflen);
                break;
            case MIO_MDPA_SUBMODELPARTS:
                if (field == 0)
                    return copy_string(r_info.mSubModelParts[i].mName, buf, buflen);
                break;
            case MIO_MDPA_RAW_BLOCKS:
                if (field == 0)
                    return copy_string(r_info.mRawBlocks[i].mHeader, buf, buflen);
                if (field == 1)
                    return copy_string(r_info.mRawBlocks[i].mBody, buf, buflen);
                if (field == 2)
                    return copy_string(r_info.mRawBlocks[i].mEnd, buf, buflen);
                break;
            default:
                break;
        }
        capi_mdpa_bad_field(section, field);
    });
}

mio_status mio_mdpa_info_int(const mio_format_info* info, int32_t section, int64_t index,
                             int32_t field, int64_t* value) {
    return guarded([&]() -> mio_status {
        capi_require_arg(value, "value");
        const meshioplusplus::MdpaInfo& r_info = capi_mdpa(info);
        const std::size_t i = capi_mdpa_index(r_info, section, index);
        if (field == 0) {
            switch (section) {
                case MIO_MDPA_PROPERTIES:
                    *value = r_info.mProperties[i].mId;
                    return MIO_OK;
                case MIO_MDPA_ENTITY_NAMES:
                    *value = r_info.mEntityNames[i].mIsCondition ? 1 : 0;
                    return MIO_OK;
                case MIO_MDPA_MESH_BLOCKS:
                    *value = r_info.mMeshBlocks[i].mId;
                    return MIO_OK;
                default:
                    break;
            }
        }
        capi_mdpa_bad_field(section, field);
    });
}

mio_status mio_mdpa_info_array(const mio_format_info* info, int32_t section, int64_t index,
                               int32_t field, const void** data, mio_dtype* dtype, int32_t* ndim,
                               int64_t* shape) {
    return guarded([&]() -> mio_status {
        const meshioplusplus::MdpaInfo& r_info = capi_mdpa(info);
        const std::size_t i = capi_mdpa_index(r_info, section, index);
        switch (section) {
            case MIO_MDPA_TABLES:
                if (field == 0)
                    return array_out(r_info.mTables[i].mValues, data, dtype, ndim, shape);
                break;
            case MIO_MDPA_GEOMETRIES:
                if (field == 0)
                    return array_out(r_info.mGeometries[i].mConn, data, dtype, ndim, shape);
                if (field == 1)
                    return capi_ids_out(r_info.mGeometries[i].mIds, data, dtype, ndim, shape);
                break;
            case MIO_MDPA_MESH_BLOCKS:
                if (field == 0)
                    return capi_ids_out(r_info.mMeshBlocks[i].mNodes, data, dtype, ndim, shape);
                if (field == 1)
                    return capi_ids_out(r_info.mMeshBlocks[i].mElementIds, data, dtype, ndim,
                                        shape);
                if (field == 2)
                    return capi_ids_out(r_info.mMeshBlocks[i].mConditionIds, data, dtype, ndim,
                                        shape);
                break;
            case MIO_MDPA_SUBMODELPARTS:
                if (field == 0)
                    return capi_ids_out(r_info.mSubModelParts[i].mTables, data, dtype, ndim, shape);
                if (field == 1)
                    return capi_ids_out(r_info.mSubModelParts[i].mGeometryIds, data, dtype, ndim,
                                        shape);
                if (field == 2)
                    return capi_ids_out(r_info.mSubModelParts[i].mConstraintIds, data, dtype, ndim,
                                        shape);
                break;
            default:
                break;
        }
        capi_mdpa_bad_field(section, field);
    });
}

int64_t mio_mdpa_info_data_count(const mio_format_info* info, int32_t section, int64_t index) {
    return capi_guarded_count([&]() -> std::int64_t {
        return static_cast<std::int64_t>(capi_mdpa_data(capi_mdpa(info), section, index).size());
    });
}

int32_t mio_mdpa_info_data_kind(const mio_format_info* info, int32_t section, int64_t index,
                                int64_t entry) {
    return guarded_ptr(std::int32_t(-1), [&]() -> std::int32_t {
        const auto& r_v = capi_mdpa_entry(capi_mdpa(info), section, index, entry);
        if (r_v.mIsTable)
            return MIO_MDPA_VALUE_TABLE;
        return r_v.IsText() ? MIO_MDPA_VALUE_TEXT : MIO_MDPA_VALUE_NUMBER;
    });
}

int64_t mio_mdpa_info_data_string(const mio_format_info* info, int32_t section, int64_t index,
                                  int64_t entry, int32_t field, char* buf, int64_t buflen) {
    return capi_guarded_count([&]() -> std::int64_t {
        const auto& r_v = capi_mdpa_entry(capi_mdpa(info), section, index, entry);
        if (field == 0)
            return copy_string(r_v.mKey, buf, buflen);
        if (field == 1)
            return copy_string(r_v.mText, buf, buflen);
        capi_mdpa_bad_field(section, field);
    });
}

mio_status mio_mdpa_info_data_array(const mio_format_info* info, int32_t section, int64_t index,
                                    int64_t entry, const void** data, mio_dtype* dtype,
                                    int32_t* ndim, int64_t* shape) {
    return guarded([&]() -> mio_status {
        const auto& r_v = capi_mdpa_entry(capi_mdpa(info), section, index, entry);
        if (r_v.mValues.Size() == 0) {
            // Text: an empty Float64 array, so a caller can size-check first.
            static const std::vector<std::int64_t> none;
            capi_ids_out(none, data, dtype, ndim, shape);
            if (dtype)
                *dtype = MIO_FLOAT64;
            return MIO_OK;
        }
        return array_out(r_v.mValues, data, dtype, ndim, shape);
    });
}

}  // extern "C"

namespace {

/// The thread-local stack of open provenance scopes -- the exact twin of the
/// pybind bridge's `provenance_scope_stack()` (bindings/python/_core.cpp),
/// needed for the identical reason: a C caller's begin/end calls are two
/// separate ABI crossings, so something has to keep the scope alive between
/// them rather than relying on C++ RAII across the boundary.
static std::vector<std::unique_ptr<meshioplusplus::detail::ProvenanceScope>>&
provenance_scope_stack() {
    thread_local std::vector<std::unique_ptr<meshioplusplus::detail::ProvenanceScope>> stack;
    return stack;
}

}  // namespace

extern "C" {

mio_status mio_provenance_scope_begin(int mode) {
    return guarded([&]() -> mio_status {
        if (mode < 0 || mode > 2)
            return fail(MIO_ERR_INVALID_ARG,
                        "meshio++: unknown mio_provenance_mode " + std::to_string(mode));
        provenance_scope_stack().push_back(
            std::make_unique<meshioplusplus::detail::ProvenanceScope>(
                static_cast<meshioplusplus::detail::ProvenanceMode>(mode)));
        return MIO_OK;
    });
}

void mio_provenance_scope_end(void) {
    auto& stack = provenance_scope_stack();
    if (!stack.empty())
        stack.pop_back();
}

void mio_provenance_note(const char* category, const char* detail) {
    if (!category || !detail)
        return;
    meshioplusplus::detail::provenance_note(category, detail);
}

void mio_provenance_set_source(const char* path, const char* format) {
    meshioplusplus::detail::provenance_set_source(path ? path : "", format ? format : "");
}

void mio_provenance_set_target(const char* format, const char* encoding, const char* codec,
                               const char* float_format) {
    meshioplusplus::detail::provenance_set_target(format ? format : "", encoding ? encoding : "",
                                                  codec ? codec : "",
                                                  float_format ? float_format : "");
}

mio_status mio_convert(const char* in_path, const char* in_format, const char* out_path,
                       const char* out_format) {
    return guarded([&]() -> mio_status {
        capi_require_arg(in_path && out_path, "path");
        std::string rfmt = meshioplusplus::resolve_format(in_path, format_or_empty(in_format));
        std::string wfmt =
            meshioplusplus::resolve_write_format(out_path, format_or_empty(out_format));
        auto rit = meshioplusplus::registry_readers().find(rfmt);
        if (rit == meshioplusplus::registry_readers().end())
            return fail(MIO_ERR_NOT_FOUND, unknown_format_message(rfmt, /*for_write=*/false));
        auto wit = meshioplusplus::registry_writers().find(wfmt);
        if (wit == meshioplusplus::registry_writers().end())
            return fail(MIO_ERR_NOT_FOUND, unknown_format_message(wfmt, /*for_write=*/true));
        wit->second(out_path, rit->second(in_path));
        return MIO_OK;
    });
}

}  // extern "C"
