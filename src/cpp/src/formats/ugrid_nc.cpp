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
// UGRID-conventions NetCDF meshes. See formats/ugrid_nc.hpp.

#ifdef MESHIOPLUSPLUS_HAS_NETCDF

// External includes
#include <netcdf.h>

// System includes
#include <algorithm>
#include <cctype>
#include <cstring>
#include <optional>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <sstream>
#include <set>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/formats/ugrid_nc.hpp"
#include "meshioplusplus/detail/crs.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "../detail/library_lock.hpp"
#include "../detail/netcdf_util.hpp"
#include "../detail/side_of_tagging.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kUgWho = "UGRID netCDF";
constexpr const char* kUgNameAtt = "meshioplusplus_name";

void ug_check(int Status, const char* pWhat, bool Writing = false) {
    detail::nc::check(Status, pWhat, Writing, kUgWho);
}

bool ug_has_att(int Ncid, int Varid, const char* pName) {
    std::size_t len = 0;
    return nc_inq_attlen(Ncid, Varid, pName, &len) == NC_NOERR;
}

std::string ug_att(int Ncid, int Varid, const char* pName) {
    if (!ug_has_att(Ncid, Varid, pName))
        return {};
    nc_type t = 0;
    ug_check(nc_inq_atttype(Ncid, Varid, pName, &t), pName);
    if (t != NC_CHAR)
        return {};
    return detail::nc::read_att_text(Ncid, Varid, pName, kUgWho);
}

std::optional<long long> ug_att_int(int Ncid, int Varid, const char* pName) {
    if (!ug_has_att(Ncid, Varid, pName))
        return std::nullopt;
    nc_type t = 0;
    ug_check(nc_inq_atttype(Ncid, Varid, pName, &t), pName);
    if (t == NC_CHAR) {
        const std::string text = ug_att(Ncid, Varid, pName);
        try {
            return std::stoll(text);
        } catch (const std::exception&) {
            return std::nullopt;
        }
    }
    long long v = 0;
    ug_check(nc_get_att_longlong(Ncid, Varid, pName, &v), pName);
    return v;
}

std::vector<std::string> ug_split(const std::string& rText) {
    std::vector<std::string> out;
    std::string word;
    for (const char c : rText) {
        if (c == ' ' || c == '\t' || c == '\n') {
            if (!word.empty())
                out.push_back(word);
            word.clear();
        } else {
            word += c;
        }
    }
    if (!word.empty())
        out.push_back(word);
    return out;
}

int ug_varid(int Ncid, const std::string& rName) {
    int id = -1;
    if (nc_inq_varid(Ncid, rName.c_str(), &id) != NC_NOERR)
        throw ReadError("meshio++: ugrid_nc: the mesh names a variable '" + rName +
                        "' the file does not have");
    return id;
}

// The CRS a CF `grid_mapping` variable states (roadmap 9.10.2): its `crs_wkt`
// or `spatial_ref` WKT, else `EPSG:<code>` from `epsg_code`/`EPSG_code` text or
// an `epsg` integer, else "".
std::string ug_grid_mapping_crs(int Ncid, int CoordVar) {
    const std::string name = ug_att(Ncid, CoordVar, "grid_mapping");
    int gm = -1;
    if (name.empty() || nc_inq_varid(Ncid, name.c_str(), &gm) != NC_NOERR)
        return {};
    for (const char* key : {"crs_wkt", "spatial_ref"}) {
        const std::string wkt = ug_att(Ncid, gm, key);
        if (!wkt.empty())
            return wkt;
    }
    for (const char* key : {"epsg_code", "EPSG_code"}) {
        const std::string code = ug_att(Ncid, gm, key);
        if (!code.empty())
            return code;
    }
    if (const auto code = ug_att_int(Ncid, gm, "epsg"); code && *code > 0)
        return "EPSG:" + std::to_string(*code);
    return {};
}

std::vector<int> ug_dimids(int Ncid, int Varid) {
    // Every read below is preceded by this lookup: a variable on a netCDF-invented dimension
    // is refused here, before the library can dereference its missing dimension (fuzz).
    detail::nc::require_named_dims(Ncid, Varid, kUgWho);
    int nd = 0;
    ug_check(nc_inq_varndims(Ncid, Varid, &nd), "inq_varndims");
    std::vector<int> ids(static_cast<std::size_t>(nd));
    if (nd > 0)
        ug_check(nc_inq_vardimid(Ncid, Varid, ids.data()), "inq_vardimid");
    return ids;
}

/// The number of values a whole-variable read of @p Varid returns (the product of its dimension
/// lengths). A buffer sized from some other dimension must be checked against it first: a
/// corrupt file names a variable longer than the dimension it claims, and the read would run
/// past the buffer.
std::size_t ug_var_count(int Ncid, int Varid) {
    std::size_t count = 1;
    for (const int dim : ug_dimids(Ncid, Varid)) {
        std::size_t len = 0;
        ug_check(nc_inq_dimlen(Ncid, dim, &len), "inq_dimlen");
        count *= len;
    }
    return count;
}

void ug_require_count(int Ncid, int Varid, const std::string& rName, std::size_t Want) {
    const std::size_t have = ug_var_count(Ncid, Varid);
    if (have != Want)
        throw ReadError("meshio++: ugrid_nc: '" + rName + "' holds " + std::to_string(have) +
                        " values, the mesh needs " + std::to_string(Want));
}

int ug_dimid(int Ncid, const std::string& rName) {
    int id = -1;
    return nc_inq_dimid(Ncid, rName.c_str(), &id) == NC_NOERR ? id : -1;
}

/// A connectivity variable's rows (0-based, fill entries dropped) along @p Along.
std::vector<std::vector<std::int64_t>> ug_connectivity(int Ncid, const std::string& rName,
                                                       int Along, std::size_t NumNodes) {
    const int varid = ug_varid(Ncid, rName);
    const std::vector<int> dims = ug_dimids(Ncid, varid);
    if (dims.size() != 2)
        throw ReadError("meshio++: ugrid_nc: '" + rName + "' must be two-dimensional");
    const bool transposed = Along >= 0 && dims[1] == Along && dims[0] != Along;
    std::size_t a = 0, b = 0;
    ug_check(nc_inq_dimlen(Ncid, dims[0], &a), "inq_dimlen");
    ug_check(nc_inq_dimlen(Ncid, dims[1], &b), "inq_dimlen");
    std::vector<long long> raw(a * b, 0);
    if (!raw.empty())
        ug_check(nc_get_var_longlong(Ncid, varid, raw.data()), rName.c_str());
    const long long start = ug_att_int(Ncid, varid, "start_index").value_or(0);
    const std::optional<long long> fill = ug_att_int(Ncid, varid, "_FillValue");
    const std::size_t rows = transposed ? b : a, width = transposed ? a : b;
    std::vector<std::vector<std::int64_t>> out(rows);
    for (std::size_t r = 0; r < rows; ++r)
        for (std::size_t c = 0; c < width; ++c) {
            const long long v = transposed ? raw[c * b + r] : raw[r * b + c];
            if ((fill && v == *fill) || v == NC_FILL_INT || v == NC_FILL_INT64 || v < start)
                continue;
            const long long node = v - start;
            if (node >= static_cast<long long>(NumNodes))
                throw ReadError("meshio++: ugrid_nc: '" + rName + "' names node " +
                                std::to_string(v) + " of " + std::to_string(NumNodes));
            out[r].push_back(node);
        }
    return out;
}

/// An array with @p Rows rows of @p rLike's dtype and row shape, NaN (or 0) filled.
NDArray ug_padding(const NDArray& rLike, std::size_t Rows) {
    std::vector<std::size_t> shape = rLike.Shape();
    shape[0] = Rows;
    NDArray out(rLike.Dtype(), shape);
    detail::dispatch_dtype(rLike.Dtype(), [&]<class T>() {
        T* p = out.As<T>();
        const T value = std::is_floating_point_v<T> ? static_cast<T>(std::nan("")) : T{};
        std::fill(p, p + out.Size(), value);
    });
    return out;
}

/// Rows @p rIndex of @p rIn (rows along the first axis).
NDArray ug_take(const NDArray& rIn, const std::vector<std::size_t>& rIndex) {
    std::vector<std::size_t> shape = rIn.Shape();
    const std::size_t width = shape[0] ? rIn.Size() / shape[0] : 0;
    shape[0] = rIndex.size();
    NDArray out(rIn.Dtype(), shape);
    detail::dispatch_dtype(rIn.Dtype(), [&]<class T>() {
        const T* src = rIn.As<T>();
        T* dst = out.As<T>();
        for (std::size_t r = 0; r < rIndex.size(); ++r)
            std::copy_n(src + rIndex[r] * width, width, dst + r * width);
    });
    return out;
}

struct UgFile {
    int mNcid = -1;
    std::string mTopology;
    int mNodeDim = -1, mVolumeDim = -1, mFaceDim = -1, mEdgeDim = -1, mTimeDim = -1;
    std::vector<double> mTimes;

    int LocationDim(const std::string& rLocation) const {
        if (rLocation == "node")
            return mNodeDim;
        if (rLocation == "volume")
            return mVolumeDim;
        if (rLocation == "face")
            return mFaceDim;
        return rLocation == "edge" ? mEdgeDim : -1;
    }
};

/// Whether variable @p Varid is the mesh's own coordinates (or their CF `bounds`) or
/// connectivity, not data: Delft3D-FM and MDAL give those `mesh` and `location` attributes too.
bool ug_is_mesh_part(int Ncid, int Topology, int Varid) {
    if (!ug_att(Ncid, Varid, "cf_role").empty())
        return true;
    char name[NC_MAX_NAME + 1] = {0};
    ug_check(nc_inq_varname(Ncid, Varid, name), "inq_varname");
    for (const char* p_att :
         {"node_coordinates", "edge_coordinates", "face_coordinates", "volume_coordinates"}) {
        for (const std::string& r_coord : ug_split(ug_att(Ncid, Topology, p_att))) {
            int coord = -1;
            if (r_coord == name || (nc_inq_varid(Ncid, r_coord.c_str(), &coord) == NC_NOERR &&
                                    ug_att(Ncid, coord, "bounds") == name))
                return true;
        }
    }
    return false;
}

/// The location (`node`, `volume`, `face`, `edge`) of data variable @p Varid of the topology
/// of @p rFile, "" for any other. A variable that names no mesh, as MDAL's results do, is told
/// by the dimension of its location being one of its first two.
std::string ug_location(const UgFile& rFile, int Topology, int Varid) {
    const std::string location = ug_att(rFile.mNcid, Varid, "location");
    const std::string mesh = ug_att(rFile.mNcid, Varid, "mesh");
    if (location.empty() || (mesh != rFile.mTopology && !mesh.empty()) ||
        ug_is_mesh_part(rFile.mNcid, Topology, Varid))
        return {};
    if (mesh.empty()) {
        const std::vector<int> dims = ug_dimids(rFile.mNcid, Varid);
        const int dim = rFile.LocationDim(location);
        const auto end = dims.begin() + std::min<std::ptrdiff_t>(2, std::ssize(dims));
        if (dim < 0 || std::find(dims.begin(), end, dim) == end)
            return {};
    }
    return location;
}

/// The topology to read: the one `ReadOptions::mPiece` counts to, in the file's order, else the
/// first of the highest dimension (the 2-D mesh of a 1-D/2-D Delft3D-FM model), with a warning
/// when there are more and @p Warn; -1 when the file has none.
int ug_select_topology(int Ncid, int NumVars, const ReadOptions& rOptions, bool Warn) {
    std::vector<int> topologies;
    for (int v = 0; v < NumVars; ++v)
        if (ug_att(Ncid, v, "cf_role") == "mesh_topology")
            topologies.push_back(v);
    if (topologies.empty())
        return -1;
    if (rOptions.mPieceSet)
        return topologies[rOptions.ResolvePiece(topologies.size())];
    int best = topologies[0];
    std::string names;
    for (const int v : topologies) {
        const auto dimension = [&](int Var) {
            return ug_att_int(Ncid, Var, "topology_dimension").value_or(0);
        };
        if (dimension(v) > dimension(best))
            best = v;
        char name[NC_MAX_NAME + 1] = {0};
        ug_check(nc_inq_varname(Ncid, v, name), "inq_varname");
        names += (names.empty() ? "'" : ", '") + std::string(name) + "'";
    }
    if (Warn && topologies.size() > 1) {
        char name[NC_MAX_NAME + 1] = {0};
        ug_check(nc_inq_varname(Ncid, best, name), "inq_varname");
        log::warn(
            "ugrid_nc: the file has the meshes {}; only '{}' is read; select a piece (its "
            "position, from 0) to read another.",
            names, std::string(name));
    }
    return best;
}

/// The topology variable, its dimensions, and the time axis of its data.
UgFile ug_scan(int Ncid, const ReadOptions& rOptions, bool Warn) {
    UgFile f;
    f.mNcid = Ncid;
    int nvars = 0;
    ug_check(nc_inq_nvars(Ncid, &nvars), "inq_nvars");
    const int topo = ug_select_topology(Ncid, nvars, rOptions, Warn);
    if (topo < 0) {
        const bool exodus = ug_dimid(Ncid, "num_nodes") >= 0 && ug_dimid(Ncid, "num_dim") >= 0;
        throw ReadError(exodus ? "meshio++: ugrid_nc: this netCDF file is an Exodus mesh; read "
                                 "it with file_format='exodus'"
                               : "meshio++: ugrid_nc: no variable has cf_role = "
                                 "\"mesh_topology\"; this netCDF file is not a UGRID mesh");
    }
    char name[NC_MAX_NAME + 1] = {0};
    ug_check(nc_inq_varname(Ncid, topo, name), "inq_varname");
    f.mTopology = name;
    const std::vector<std::string> coords = ug_split(ug_att(Ncid, topo, "node_coordinates"));
    if (coords.size() < 2)
        throw ReadError("meshio++: ugrid_nc: '" + f.mTopology +
                        "' needs at least two node_coordinates");
    f.mNodeDim = ug_dimids(Ncid, ug_varid(Ncid, coords[0])).at(0);
    const std::string vol_dim = ug_att(Ncid, topo, "volume_dimension");
    const std::string vols = ug_att(Ncid, topo, "volume_node_connectivity");
    if (!vols.empty())
        f.mVolumeDim =
            vol_dim.empty() ? ug_dimids(Ncid, ug_varid(Ncid, vols)).at(0) : ug_dimid(Ncid, vol_dim);
    const std::string face_dim = ug_att(Ncid, topo, "face_dimension");
    const std::string faces = ug_att(Ncid, topo, "face_node_connectivity");
    if (!faces.empty())
        f.mFaceDim = face_dim.empty() ? ug_dimids(Ncid, ug_varid(Ncid, faces)).at(0)
                                      : ug_dimid(Ncid, face_dim);
    const std::string edge_dim = ug_att(Ncid, topo, "edge_dimension");
    const std::string edges = ug_att(Ncid, topo, "edge_node_connectivity");
    if (!edges.empty())
        f.mEdgeDim = edge_dim.empty() ? ug_dimids(Ncid, ug_varid(Ncid, edges)).at(0)
                                      : ug_dimid(Ncid, edge_dim);
    // The time axis: the leading extra dimension of the first data variable that has one.
    for (int v = 0; v < nvars && f.mTimeDim < 0; ++v) {
        if (ug_location(f, topo, v).empty())
            continue;
        const std::vector<int> dims = ug_dimids(Ncid, v);
        if (dims.size() >= 2 && dims[0] != f.mNodeDim && dims[0] != f.mVolumeDim &&
            dims[0] != f.mFaceDim && dims[0] != f.mEdgeDim)
            f.mTimeDim = dims[0];
    }
    if (f.mTimeDim >= 0) {
        std::size_t n = 0;
        ug_check(nc_inq_dimlen(Ncid, f.mTimeDim, &n), "inq_dimlen");
        char dname[NC_MAX_NAME + 1] = {0};
        ug_check(nc_inq_dimname(Ncid, f.mTimeDim, dname), "inq_dimname");
        f.mTimes.assign(n, 0.0);
        int tv = -1;
        if (nc_inq_varid(Ncid, dname, &tv) == NC_NOERR && n > 0) {
            ug_require_count(Ncid, tv, dname, n);
            ug_check(nc_get_var_double(Ncid, tv, f.mTimes.data()), "time");
        } else
            for (std::size_t k = 0; k < n; ++k)
                f.mTimes[k] = static_cast<double>(k);
    }
    return f;
}

/// Values of a real array equal to the variable's `_FillValue` or `missing_value` become NaN.
void ug_blank_missing(int Ncid, int Varid, NDArray& rData) {
    if (rData.Dtype() != DType::Float64 && rData.Dtype() != DType::Float32)
        return;
    for (const char* p_name : {"_FillValue", "missing_value"}) {
        nc_type type = NC_NAT;
        std::size_t len = 0;
        if (nc_inq_att(Ncid, Varid, p_name, &type, &len) != NC_NOERR || type == NC_CHAR ||
            type == NC_STRING || len != 1)
            continue;
        double fill = 0.0;
        ug_check(nc_get_att_double(Ncid, Varid, p_name, &fill), p_name);
        detail::dispatch_dtype(rData.Dtype(), [&]<class T>() {
            if constexpr (std::is_floating_point_v<T>)
                std::replace(rData.As<T>(), rData.As<T>() + rData.Size(), static_cast<T>(fill),
                             static_cast<T>(std::nan("")));
        });
    }
}

struct UgOpen {
    int mId = -1;
    explicit UgOpen(const std::string& rPath) : mId(detail::nc::open_read(rPath, kUgWho)) {}
    ~UgOpen() {
        if (mId >= 0)
            nc_close(mId);
    }
    UgOpen(const UgOpen&) = delete;
    UgOpen& operator=(const UgOpen&) = delete;
};

/// Map UGRID 3-D volume_shape_type flag value (0..3) or node count to meshio++ cell type.
std::string ug_volume_cell_type(std::size_t NodeCount, std::optional<int> ShapeCode,
                                std::size_t RowIndex) {
    if (ShapeCode.has_value()) {
        switch (*ShapeCode) {
            case 0:
                if (NodeCount != 4)
                    throw ReadError("meshio++: ugrid_nc: tetrahedron volume " +
                                    std::to_string(RowIndex) + " has " + std::to_string(NodeCount) +
                                    " nodes");
                return "tetra";
            case 1:
                if (NodeCount != 6)
                    throw ReadError("meshio++: ugrid_nc: wedge volume " + std::to_string(RowIndex) +
                                    " has " + std::to_string(NodeCount) + " nodes");
                return "wedge";
            case 2:
                if (NodeCount != 8)
                    throw ReadError("meshio++: ugrid_nc: hexahedron volume " +
                                    std::to_string(RowIndex) + " has " + std::to_string(NodeCount) +
                                    " nodes");
                return "hexahedron";
            case 3:
                if (NodeCount != 5)
                    throw ReadError("meshio++: ugrid_nc: pyramid volume " +
                                    std::to_string(RowIndex) + " has " + std::to_string(NodeCount) +
                                    " nodes");
                return "pyramid";
            default:
                throw ReadError("meshio++: ugrid_nc: unsupported volume_shape_type " +
                                std::to_string(*ShapeCode) + " at volume " +
                                std::to_string(RowIndex));
        }
    }
    switch (NodeCount) {
        case 4:
            return "tetra";
        case 5:
            return "pyramid";
        case 6:
            return "wedge";
        case 8:
            return "hexahedron";
        default:
            throw ReadError("meshio++: ugrid_nc: volume " + std::to_string(RowIndex) + " has " +
                            std::to_string(NodeCount) +
                            " nodes (expected 4, 5, 6, or 8 for tetra/pyramid/wedge/hexahedron)");
    }
}

}  // namespace

Mesh read_ugrid_nc(const std::string& rPath, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    const UgOpen file(rPath);
    const int ncid = file.mId;
    const UgFile f = ug_scan(ncid, rOptions, true);
    const int topo = ug_varid(ncid, f.mTopology);
    const std::vector<std::string> coords = ug_split(ug_att(ncid, topo, "node_coordinates"));
    std::size_t nn = 0;
    ug_check(nc_inq_dimlen(ncid, f.mNodeDim, &nn), "inq_dimlen");
    NDArray pts(DType::Float64, {nn, 3});
    for (std::size_t c = 0; c < std::min<std::size_t>(coords.size(), 3); ++c) {
        std::vector<double> col(nn, 0.0);
        if (nn > 0) {
            const int var = ug_varid(ncid, coords[c]);
            ug_require_count(ncid, var, coords[c], nn);
            ug_check(nc_get_var_double(ncid, var, col.data()), coords[c].c_str());
        }
        for (std::size_t i = 0; i < nn; ++i)
            pts.As<double>()[i * 3 + c] = col[i];
    }
    Mesh mesh;
    mesh.AssignPoints(std::move(pts));
    if (!coords.empty()) {
        const std::string crs = ug_grid_mapping_crs(ncid, ug_varid(ncid, coords[0]));
        if (!crs.empty())
            detail::set_mesh_crs(mesh, crs);
    }

    // 3-D volumes grouped in canonical order: tetra, pyramid, wedge, hexahedron.
    std::vector<std::vector<std::size_t>> vol_blocks;
    const std::string vol_var = ug_att(ncid, topo, "volume_node_connectivity");
    if (!vol_var.empty()) {
        const auto vols = ug_connectivity(ncid, vol_var, f.mVolumeDim, nn);
        std::vector<int> shape_codes;
        const std::string shape_var = ug_att(ncid, topo, "volume_shape_type");
        if (!shape_var.empty() && !vols.empty()) {
            const int sv = ug_varid(ncid, shape_var);
            ug_require_count(ncid, sv, shape_var, vols.size());
            shape_codes.resize(vols.size());
            ug_check(nc_get_var_int(ncid, sv, shape_codes.data()), shape_var.c_str());
        }
        std::map<std::string, std::vector<std::size_t>> by_type;
        for (std::size_t r = 0; r < vols.size(); ++r) {
            std::optional<int> code;
            if (!shape_codes.empty())
                code.emplace(shape_codes[r]);
            const std::string ctype = ug_volume_cell_type(vols[r].size(), code, r);
            by_type[ctype].push_back(r);
        }
        for (const char* ctype : {"tetra", "pyramid", "wedge", "hexahedron"}) {
            const auto it = by_type.find(ctype);
            if (it == by_type.end())
                continue;
            const auto& rows = it->second;
            const std::size_t width = vols[rows[0]].size();
            NDArray conn(DType::Int64, {rows.size(), width});
            for (std::size_t k = 0; k < rows.size(); ++k)
                std::copy(vols[rows[k]].begin(), vols[rows[k]].end(),
                          conn.As<std::int64_t>() + k * width);
            mesh.AddCellBlock(ctype, std::move(conn));
            vol_blocks.push_back(rows);
        }
    }

    // Faces grouped by node count: triangle, quad, then each larger count.
    std::vector<std::vector<std::int64_t>> faces;
    const std::string face_var = ug_att(ncid, topo, "face_node_connectivity");
    if (!face_var.empty())
        faces = ug_connectivity(ncid, face_var, f.mFaceDim, nn);
    std::map<std::size_t, std::vector<std::size_t>> by_count;
    for (std::size_t r = 0; r < faces.size(); ++r) {
        if (faces[r].size() < 3)
            throw ReadError("meshio++: ugrid_nc: face " + std::to_string(r) + " has " +
                            std::to_string(faces[r].size()) + " nodes");
        by_count[faces[r].size()].push_back(r);
    }
    std::vector<std::vector<std::size_t>> face_blocks;  // file face indices per block
    for (const auto& [count, rows] : by_count) {
        NDArray conn(DType::Int64, {rows.size(), count});
        for (std::size_t k = 0; k < rows.size(); ++k)
            std::copy(faces[rows[k]].begin(), faces[rows[k]].end(),
                      conn.As<std::int64_t>() + k * count);
        mesh.AddCellBlock(count == 3   ? "triangle"
                          : count == 4 ? "quad"
                                       : "polygon",
                          std::move(conn));
        face_blocks.push_back(rows);
    }
    std::size_t num_edges = 0;
    const std::string edge_var = ug_att(ncid, topo, "edge_node_connectivity");
    if (!edge_var.empty()) {
        const auto edges = ug_connectivity(ncid, edge_var, f.mEdgeDim, nn);
        num_edges = edges.size();
        if (num_edges > 0) {
            NDArray conn(DType::Int64, {num_edges, 2});
            for (std::size_t r = 0; r < num_edges; ++r) {
                if (edges[r].size() != 2)
                    throw ReadError("meshio++: ugrid_nc: edge " + std::to_string(r) +
                                    " does not have two nodes");
                conn.As<std::int64_t>()[r * 2] = edges[r][0];
                conn.As<std::int64_t>()[r * 2 + 1] = edges[r][1];
            }
            mesh.AddCellBlock("line", std::move(conn));
        }
    }

    const std::size_t step = rOptions.ResolveTimeStep(f.mTimes.size());
    if (!f.mTimes.empty()) {
        NDArray t(DType::Float64, {1});
        t.As<double>()[0] = f.mTimes[step];
        mesh.AddFieldData("meshio:time", std::move(t));
    }
    if (!rOptions.WantsAnyData())
        return mesh;

    // Data variables: node -> point data, volume/face/edge -> cell data (merged by name).
    std::map<std::string, NDArray> vol_data, face_data, edge_data;
    int nvars = 0;
    ug_check(nc_inq_nvars(ncid, &nvars), "inq_nvars");
    for (int v = 0; v < nvars; ++v) {
        const std::string location = ug_location(f, topo, v);
        if (location.empty())
            continue;
        const int loc_dim = f.LocationDim(location);
        char vname[NC_MAX_NAME + 1] = {0};
        ug_check(nc_inq_varname(ncid, v, vname), "inq_varname");
        std::string name = ug_att(ncid, v, kUgNameAtt);
        if (name.empty())
            name = vname;
        if (loc_dim < 0 || !rOptions.WantsArray(name))
            continue;
        const std::vector<int> dims = ug_dimids(ncid, v);
        std::vector<std::size_t> start(dims.size(), 0), count(dims.size(), 1);
        std::vector<std::size_t> shape;
        std::size_t k = 0;
        if (!dims.empty() && dims[0] == f.mTimeDim && f.mTimeDim >= 0) {
            start[0] = step;
            k = 1;
        }
        if (k >= dims.size() || dims[k] != loc_dim) {
            log::warn("ugrid_nc: '{}' is not laid out as ([time,] {}[, components]); skipped",
                      std::string(vname), location);
            continue;
        }
        for (std::size_t d = k; d < dims.size(); ++d) {
            ug_check(nc_inq_dimlen(ncid, dims[d], &count[d]), "inq_dimlen");
            shape.push_back(count[d]);
        }
        NDArray data = detail::nc::read_var(ncid, v, start, count, kUgWho, kUgWho);
        ug_blank_missing(ncid, v, data);
        std::size_t width = 1;
        for (std::size_t d = 1; d < shape.size(); ++d)
            width *= shape[d];
        data.Reshape(width == 1 ? std::vector<std::size_t>{shape[0]}
                                : std::vector<std::size_t>{shape[0], width});
        if (location == "node")
            mesh.AddPointData(name, std::move(data));
        else if (location == "volume")
            vol_data.insert_or_assign(name, std::move(data));
        else if (location == "face")
            face_data.insert_or_assign(name, std::move(data));
        else
            edge_data.insert_or_assign(name, std::move(data));
    }
    std::vector<std::string> names;
    auto push_names = [&](const std::map<std::string, NDArray>& rMap) {
        for (const auto& kv : rMap)
            if (std::find(names.begin(), names.end(), kv.first) == names.end())
                names.push_back(kv.first);
    };
    push_names(vol_data);
    push_names(face_data);
    push_names(edge_data);
    std::sort(names.begin(), names.end());
    for (const std::string& name : names) {
        const auto vit = vol_data.find(name);
        const auto fit = face_data.find(name);
        const auto eit = edge_data.find(name);
        const NDArray& like = vit != vol_data.end()    ? vit->second
                              : fit != face_data.end() ? fit->second
                                                       : eit->second;
        std::vector<NDArray> blocks;
        blocks.reserve(vol_blocks.size() + face_blocks.size() + 1);
        for (const auto& rows : vol_blocks)
            blocks.push_back(vit != vol_data.end() ? ug_take(vit->second, rows)
                                                   : ug_padding(like, rows.size()));
        for (const auto& rows : face_blocks)
            blocks.push_back(fit != face_data.end() ? ug_take(fit->second, rows)
                                                    : ug_padding(like, rows.size()));
        if (num_edges > 0)
            blocks.push_back(eit != edge_data.end() ? eit->second : ug_padding(like, num_edges));
        if (!blocks.empty())
            mesh.AddCellData(name, std::move(blocks));
    }
    // Data on the facets of the topology's cells (roadmap 8.4): faces of a volume topology,
    // edges of a face topology carry meshio:side_of.
    std::set<std::size_t> facet_blocks;
    if (!vol_blocks.empty() && !face_data.empty())
        for (std::size_t b = 0; b < face_blocks.size(); ++b)
            facet_blocks.insert(vol_blocks.size() + b);
    if (vol_blocks.empty() && !face_blocks.empty() && !edge_data.empty() && num_edges > 0)
        facet_blocks.insert(face_blocks.size());
    if (const std::size_t missing = detail::attach_side_of(mesh, facet_blocks))
        log::warn(
            "ugrid_nc: {} face(s) or edge(s) carrying data bound no cell; their "
            "meshio:side_of is (-1, -1).",
            missing);
    return mesh;
}

MeshMetadata read_ugrid_nc_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    MeshMetadata meta = metadata_from_mesh(read_ugrid_nc(rPath, rOptions));
    meta.mFellBackToFullRead = true;
    const UgOpen file(rPath);
    meta.mTimeValues = ug_scan(file.mId, rOptions, false).mTimes;
    return meta;
}

namespace {

std::string ug_sanitize(const std::string& rName) {
    std::string out;
    for (const char c : rName)
        out += (std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == '.')
                   ? c
                   : '_';
    if (out.empty() || !(std::isalpha(static_cast<unsigned char>(out[0])) || out[0] == '_'))
        out = "_" + out;
    return out;
}

/// Define one data variable over @p LocDim (and a component dimension when the array is
/// wider than one), queued in @p rPending for its values after `nc_enddef`.
void ug_define_data(int Ncid, const std::string& rName, const std::string& rVarName,
                    const std::string& rLocation, int LocDim, const NDArray& rArray,
                    std::vector<std::pair<int, NDArray>>& rPending) {
    std::vector<int> dims = {LocDim};
    const std::size_t rows = rArray.Shape().empty() ? 1 : rArray.Shape()[0];
    std::size_t loc_len = 0;
    ug_check(nc_inq_dimlen(Ncid, LocDim, &loc_len), rVarName.c_str(), true);
    if (rows != loc_len)
        throw WriteError("meshio++: ugrid_nc: '" + rName + "' holds " + std::to_string(rows) +
                         " rows, its " + rLocation + " dimension has " + std::to_string(loc_len));
    const std::size_t width = rows ? rArray.Size() / rows : 0;
    if (width != 1) {
        int comp = -1;
        ug_check(nc_def_dim(Ncid, ("n" + rVarName + "_comp").c_str(), width, &comp), "def_dim",
                 true);
        dims.push_back(comp);
    }
    int varid = -1;
    ug_check(nc_def_var(Ncid, rVarName.c_str(), detail::nc::nc_type_of(rArray.Dtype()),
                        static_cast<int>(dims.size()), dims.data(), &varid),
             rVarName.c_str(), true);
    ug_check(nc_put_att_text(Ncid, varid, "mesh", 4, "mesh"), "mesh", true);
    ug_check(nc_put_att_text(Ncid, varid, "location", rLocation.size(), rLocation.c_str()),
             "location", true);
    if (rVarName != rName)
        ug_check(nc_put_att_text(Ncid, varid, kUgNameAtt, rName.size(), rName.c_str()), kUgNameAtt,
                 true);
    rPending.emplace_back(varid, rArray);
}

NDArray ug_concat(const std::vector<NDArray>& rParts) {
    std::size_t rows = 0;
    for (const auto& p : rParts)
        rows += p.Shape().empty() ? 1 : p.Shape()[0];
    std::vector<std::size_t> shape = rParts.front().Shape();
    if (shape.empty())
        shape = {1};
    shape[0] = rows;
    NDArray out(rParts.front().Dtype(), shape);
    std::size_t at = 0;
    for (const auto& p : rParts) {
        if (p.Dtype() != out.Dtype())
            throw WriteError("meshio++: ugrid_nc: a cell data array changes dtype between blocks");
        std::memcpy(out.Data() + at, p.Data(), p.Nbytes());
        at += p.Nbytes();
    }
    return out;
}

int ug_volume_shape_code(const std::string& rType) {
    if (rType == "tetra")
        return 0;
    if (rType == "wedge")
        return 1;
    if (rType == "hexahedron")
        return 2;
    if (rType == "pyramid")
        return 3;
    return -1;
}

struct UgWriteTopo {
    int mNodeDim = -1, mVolumeDim = -1, mFaceDim = -1, mEdgeDim = -1;
    std::vector<std::size_t> mVolumeBlocks, mFaceBlocks, mLineBlocks;
    std::size_t mNumPoints = 0;
    std::size_t mNumBlocks = 0;
};

/// Define and write nodes, CRS, and volume/face/edge topology into an open NetCDF-4 file.
UgWriteTopo ug_write_topology(int Ncid, const Mesh& rMesh) {
    UgWriteTopo out;
    out.mNumPoints = rMesh.NumPoints();
    out.mNumBlocks = rMesh.NumCellBlocks();
    std::size_t max_vol_nodes = 0, num_volumes = 0;
    std::size_t max_face_nodes = 0, num_faces = 0, num_edges = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::string& type = cb.Type();
        if (ug_volume_shape_code(type) >= 0) {
            out.mVolumeBlocks.push_back(b);
            num_volumes += cb.NumCells();
            max_vol_nodes = std::max(max_vol_nodes, cb.NodesPerCell());
        } else if (type == "triangle" || type == "quad" || type == "polygon") {
            out.mFaceBlocks.push_back(b);
            num_faces += cb.NumCells();
            for (std::size_t r = 0; r < cb.NumCells(); ++r)
                max_face_nodes =
                    std::max(max_face_nodes, cb.IsRagged() ? cb.RowSize(r) : cb.NodesPerCell());
        } else if (type == "line") {
            out.mLineBlocks.push_back(b);
            num_edges += cb.NumCells();
        } else {
            throw WriteError("meshio++: ugrid_nc: a '" + type +
                             "' block has no UGRID topology; write tetra/pyramid/wedge/"
                             "hexahedron, triangles, quads, polygons and lines");
        }
    }
    constexpr std::string_view conv = "CF-1.8 UGRID-1.0";
    ug_check(nc_put_att_text(Ncid, NC_GLOBAL, "Conventions", conv.size(), conv.data()),
             "Conventions", true);
    const std::size_t nn = rMesh.NumPoints();
    int max_vol_dim = -1, max_face_dim = -1, two_dim = -1;
    ug_check(nc_def_dim(Ncid, "nmesh_node", nn, &out.mNodeDim), "def_dim", true);
    const detail::DoubleView pv(rMesh.Points());
    const std::size_t pd = rMesh.PointDim();
    bool with_z = !out.mVolumeBlocks.empty();
    for (std::size_t i = 0; pd > 2 && i < nn && !with_z; ++i)
        with_z = pv[i * pd + 2] != 0.0;
    int topo = -1;
    ug_check(nc_def_var(Ncid, "mesh", NC_INT, 0, nullptr, &topo), "def_var", true);
    const auto text = [&](int Var, const char* pName, const std::string& rValue) {
        ug_check(nc_put_att_text(Ncid, Var, pName, rValue.size(), rValue.c_str()), pName, true);
    };
    text(topo, "cf_role", "mesh_topology");
    text(topo, "long_name", "Topology data of the mesh");
    const int tdim = !out.mVolumeBlocks.empty() ? 3 : !out.mFaceBlocks.empty() ? 2 : 1;
    ug_check(nc_put_att_int(Ncid, topo, "topology_dimension", NC_INT, 1, &tdim),
             "topology_dimension", true);
    text(topo, "node_coordinates",
         with_z ? "mesh_node_x mesh_node_y mesh_node_z" : "mesh_node_x mesh_node_y");
    std::vector<int> coord_vars;
    for (const char* axis : {"x", "y", "z"}) {
        if (std::string(axis) == "z" && !with_z)
            break;
        int v = -1;
        ug_check(nc_def_var(Ncid, (std::string("mesh_node_") + axis).c_str(), NC_DOUBLE, 1,
                            &out.mNodeDim, &v),
                 "def_var", true);
        text(v, "standard_name", std::string("projection_") + axis + "_coordinate");
        coord_vars.push_back(v);
    }
    // The mesh's CRS as a CF grid_mapping variable the coordinates name.
    if (const std::string crs = detail::mesh_crs(rMesh); !crs.empty()) {
        int gm = -1;
        ug_check(nc_def_var(Ncid, "mesh_crs", NC_INT, 0, nullptr, &gm), "def_var", true);
        if (crs.find('[') != std::string::npos) {
            text(gm, "crs_wkt", crs);
        } else {
            text(gm, "epsg_code", crs);
            if (crs.starts_with("EPSG:")) {
                try {
                    const int code = std::stoi(crs.substr(5));
                    ug_check(nc_put_att_int(Ncid, gm, "epsg", NC_INT, 1, &code), "epsg", true);
                } catch (const std::exception&) {
                    // Ignored: a code that is no number stays in `epsg_code` alone.
                }
            }
        }
        for (const int v : coord_vars)
            text(v, "grid_mapping", "mesh_crs");
    }
    int vol_var = -1, shape_var = -1, face_var = -1, edge_var = -1;
    const int fill = -1, zero = 0;
    if (!out.mVolumeBlocks.empty()) {
        ug_check(nc_def_dim(Ncid, "nmesh_volume", num_volumes, &out.mVolumeDim), "def_dim", true);
        ug_check(nc_def_dim(Ncid, "nmesh_volume_max_nodes", max_vol_nodes, &max_vol_dim), "def_dim",
                 true);
        const int vdims[2] = {out.mVolumeDim, max_vol_dim};
        ug_check(nc_def_var(Ncid, "mesh_volume_nodes", NC_INT, 2, vdims, &vol_var), "def_var",
                 true);
        ug_check(nc_def_var_fill(Ncid, vol_var, 0, &fill), "def_var_fill", true);
        text(vol_var, "cf_role", "volume_node_connectivity");
        ug_check(nc_put_att_int(Ncid, vol_var, "start_index", NC_INT, 1, &zero), "start_index",
                 true);
        ug_check(nc_def_var(Ncid, "mesh_volume_shape_type", NC_INT, 1, &out.mVolumeDim, &shape_var),
                 "def_var", true);
        const int flag_vals[4] = {0, 1, 2, 3};
        ug_check(nc_put_att_int(Ncid, shape_var, "flag_values", NC_INT, 4, flag_vals),
                 "flag_values", true);
        text(shape_var, "flag_meanings", "tetrahedron wedge hexahedron pyramid");
        text(topo, "volume_node_connectivity", "mesh_volume_nodes");
        text(topo, "volume_dimension", "nmesh_volume");
        text(topo, "volume_shape_type", "mesh_volume_shape_type");
    }
    if (!out.mFaceBlocks.empty()) {
        ug_check(nc_def_dim(Ncid, "nmesh_face", num_faces, &out.mFaceDim), "def_dim", true);
        ug_check(nc_def_dim(Ncid, "nmesh_face_max_nodes", max_face_nodes, &max_face_dim), "def_dim",
                 true);
        const int fdims[2] = {out.mFaceDim, max_face_dim};
        ug_check(nc_def_var(Ncid, "mesh_face_nodes", NC_INT, 2, fdims, &face_var), "def_var", true);
        ug_check(nc_def_var_fill(Ncid, face_var, 0, &fill), "def_var_fill", true);
        text(face_var, "cf_role", "face_node_connectivity");
        ug_check(nc_put_att_int(Ncid, face_var, "start_index", NC_INT, 1, &zero), "start_index",
                 true);
        text(topo, "face_node_connectivity", "mesh_face_nodes");
        text(topo, "face_dimension", "nmesh_face");
    }
    if (!out.mLineBlocks.empty()) {
        ug_check(nc_def_dim(Ncid, "nmesh_edge", num_edges, &out.mEdgeDim), "def_dim", true);
        ug_check(nc_def_dim(Ncid, "Two", 2, &two_dim), "def_dim", true);
        const int edims[2] = {out.mEdgeDim, two_dim};
        ug_check(nc_def_var(Ncid, "mesh_edge_nodes", NC_INT, 2, edims, &edge_var), "def_var", true);
        text(edge_var, "cf_role", "edge_node_connectivity");
        ug_check(nc_put_att_int(Ncid, edge_var, "start_index", NC_INT, 1, &zero), "start_index",
                 true);
        text(topo, "edge_node_connectivity", "mesh_edge_nodes");
        text(topo, "edge_dimension", "nmesh_edge");
    }
    for (std::size_t c = 0; c < coord_vars.size(); ++c) {
        std::vector<double> col(nn);
        for (std::size_t i = 0; i < nn; ++i)
            col[i] = c < pd ? pv[i * pd + c] : 0.0;
        if (nn)
            ug_check(nc_put_var_double(Ncid, coord_vars[c], col.data()), "put coordinates", true);
    }
    if (vol_var >= 0) {
        std::vector<int> conn(num_volumes * max_vol_nodes, fill);
        std::vector<int> shapes(num_volumes, 0);
        std::size_t r0 = 0;
        for (std::size_t b : out.mVolumeBlocks) {
            const auto cb = rMesh.Cells(b);
            const int code = ug_volume_shape_code(cb.Type());
            const detail::Int64View cv(cb.Conn());
            const std::size_t npc = cb.NodesPerCell();
            for (std::size_t r = 0; r < cb.NumCells(); ++r, ++r0) {
                shapes[r0] = code;
                for (std::size_t k = 0; k < npc; ++k)
                    conn[r0 * max_vol_nodes + k] = static_cast<int>(cv[r * npc + k]);
            }
        }
        if (!conn.empty()) {
            ug_check(nc_put_var_int(Ncid, vol_var, conn.data()), "put volumes", true);
            ug_check(nc_put_var_int(Ncid, shape_var, shapes.data()), "put volume shapes", true);
        }
    }
    if (face_var >= 0) {
        std::vector<int> conn(num_faces * max_face_nodes, fill);
        std::size_t r0 = 0;
        for (std::size_t b : out.mFaceBlocks) {
            const auto cb = rMesh.Cells(b);
            for (std::size_t r = 0; r < cb.NumCells(); ++r, ++r0) {
                if (cb.IsRagged()) {
                    const auto row = cb.Row(r);
                    for (std::size_t k = 0; k < cb.RowSize(r); ++k)
                        conn[r0 * max_face_nodes + k] = static_cast<int>(row[k]);
                } else {
                    const detail::Int64View cv(cb.Conn());
                    for (std::size_t k = 0; k < cb.NodesPerCell(); ++k)
                        conn[r0 * max_face_nodes + k] =
                            static_cast<int>(cv[r * cb.NodesPerCell() + k]);
                }
            }
        }
        if (!conn.empty())
            ug_check(nc_put_var_int(Ncid, face_var, conn.data()), "put faces", true);
    }
    if (edge_var >= 0) {
        std::vector<int> conn;
        for (std::size_t b : out.mLineBlocks) {
            const detail::Int64View cv(rMesh.Cells(b).Conn());
            for (std::size_t k = 0; k < rMesh.Cells(b).NumCells() * 2; ++k)
                conn.push_back(static_cast<int>(cv[k]));
        }
        if (!conn.empty())
            ug_check(nc_put_var_int(Ncid, edge_var, conn.data()), "put edges", true);
    }
    return out;
}

}  // namespace

void write_ugrid_nc(const std::string& rPath, const Mesh& rMesh) {
    detail::LibraryLock lock;
    int ncid = -1;
    ug_check(nc_create(rPath.c_str(), NC_CLOBBER | NC_NETCDF4, &ncid), "create", true);
    struct Closer {
        int mId;
        ~Closer() { nc_close(mId); }
    } closer{ncid};
    const UgWriteTopo topo = ug_write_topology(ncid, rMesh);

    std::vector<std::pair<int, NDArray>> pending;
    for (const std::string& name : rMesh.PointDataNames())
        ug_define_data(ncid, name, ug_sanitize(name), "node", topo.mNodeDim, rMesh.PointData(name),
                       pending);
    for (const std::string& name : rMesh.CellDataNames()) {
        if (rMesh.CellDataNumBlocks(name) != rMesh.NumCellBlocks())
            continue;
        std::vector<NDArray> vparts, fparts, eparts;
        for (std::size_t b : topo.mVolumeBlocks)
            vparts.push_back(rMesh.CellData(name, b));
        for (std::size_t b : topo.mFaceBlocks)
            fparts.push_back(rMesh.CellData(name, b));
        for (std::size_t b : topo.mLineBlocks)
            eparts.push_back(rMesh.CellData(name, b));
        if (!vparts.empty())
            ug_define_data(ncid, name, ug_sanitize(name), "volume", topo.mVolumeDim,
                           ug_concat(vparts), pending);
        if (!fparts.empty())
            ug_define_data(ncid, name, ug_sanitize(name) + (vparts.empty() ? "" : "_face"), "face",
                           topo.mFaceDim, ug_concat(fparts), pending);
        if (!eparts.empty())
            ug_define_data(ncid, name,
                           ug_sanitize(name) + ((vparts.empty() && fparts.empty()) ? "" : "_edge"),
                           "edge", topo.mEdgeDim, ug_concat(eparts), pending);
    }
    for (const auto& [varid, data] : pending)
        if (data.Size() > 0)
            ug_check(nc_put_var(ncid, varid, data.Data()), "put data", true);
}

struct UgridNcSeriesWriter::Impl {
    std::string mPath;
    int mNcid = -1;
    int mTimeDim = -1;
    int mTimeVar = -1;
    std::size_t mStep = 0;
    bool mTopologyWritten = false;
    UgWriteTopo mTopo;
    std::map<std::string, int> mVars;

    explicit Impl(std::string Path) : mPath(std::move(Path)) {}
    ~Impl() { Close(); }

    void Close() {
        if (mNcid >= 0) {
            detail::LibraryLock lock;
            nc_close(mNcid);
            mNcid = -1;
        }
    }

    int GetOrDefineStepVar(const std::string& rName, const std::string& rVarName,
                           const std::string& rLocation, int LocDim, const NDArray& rArray) {
        const auto it = mVars.find(rVarName);
        if (it != mVars.end())
            return it->second;
        std::vector<int> dims = {mTimeDim, LocDim};
        const std::size_t rows = rArray.Shape().empty() ? 1 : rArray.Shape()[0];
        const std::size_t width = rows ? rArray.Size() / rows : 0;
        if (width != 1) {
            int comp = -1;
            ug_check(nc_def_dim(mNcid, ("n" + rVarName + "_comp").c_str(), width, &comp), "def_dim",
                     true);
            dims.push_back(comp);
        }
        int varid = -1;
        ug_check(nc_def_var(mNcid, rVarName.c_str(), detail::nc::nc_type_of(rArray.Dtype()),
                            static_cast<int>(dims.size()), dims.data(), &varid),
                 rVarName.c_str(), true);
        ug_check(nc_put_att_text(mNcid, varid, "mesh", 4, "mesh"), "mesh", true);
        ug_check(nc_put_att_text(mNcid, varid, "location", rLocation.size(), rLocation.c_str()),
                 "location", true);
        if (rVarName != rName)
            ug_check(nc_put_att_text(mNcid, varid, kUgNameAtt, rName.size(), rName.c_str()),
                     kUgNameAtt, true);
        mVars.emplace(rVarName, varid);
        return varid;
    }

    void WriteStepSlice(int VarId, std::size_t Step, const NDArray& rArray) {
        if (rArray.Size() == 0)
            return;
        const std::size_t rows = rArray.Shape().empty() ? 1 : rArray.Shape()[0];
        const std::size_t width = rows ? rArray.Size() / rows : 0;
        std::vector<std::size_t> start = {Step, 0};
        std::vector<std::size_t> count = {1, rows};
        if (width != 1) {
            start.push_back(0);
            count.push_back(width);
        }
        ug_check(nc_put_vara(mNcid, VarId, start.data(), count.data(), rArray.Data()),
                 "put step data", true);
    }
};

UgridNcSeriesWriter::UgridNcSeriesWriter(const std::string& rPath)
    : mImpl(std::make_unique<Impl>(rPath)) {}

UgridNcSeriesWriter::~UgridNcSeriesWriter() = default;
UgridNcSeriesWriter::UgridNcSeriesWriter(UgridNcSeriesWriter&&) noexcept = default;
UgridNcSeriesWriter& UgridNcSeriesWriter::operator=(UgridNcSeriesWriter&&) noexcept = default;

void UgridNcSeriesWriter::WritePointsCells(const Mesh& rMesh) {
    detail::LibraryLock lock;
    if (mImpl->mTopologyWritten)
        throw WriteError("meshio++: ugrid_nc: WritePointsCells has already been called");
    ug_check(nc_create(mImpl->mPath.c_str(), NC_CLOBBER | NC_NETCDF4, &mImpl->mNcid), "create",
             true);
    ug_check(nc_def_dim(mImpl->mNcid, "time", NC_UNLIMITED, &mImpl->mTimeDim), "def_dim time",
             true);
    ug_check(nc_def_var(mImpl->mNcid, "time", NC_DOUBLE, 1, &mImpl->mTimeDim, &mImpl->mTimeVar),
             "def_var time", true);
    ug_check(nc_put_att_text(mImpl->mNcid, mImpl->mTimeVar, "standard_name", 4, "time"),
             "standard_name", true);
    mImpl->mTopo = ug_write_topology(mImpl->mNcid, rMesh);
    mImpl->mTopologyWritten = true;
}

void UgridNcSeriesWriter::WriteData(double Time, const Mesh& rMesh) {
    detail::LibraryLock lock;
    if (!mImpl->mTopologyWritten || mImpl->mNcid < 0)
        throw WriteError("meshio++: ugrid_nc: call WritePointsCells before WriteData");
    const std::size_t step = mImpl->mStep++;
    ug_check(nc_put_var1_double(mImpl->mNcid, mImpl->mTimeVar, &step, &Time), "put time", true);
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& arr = rMesh.PointData(name);
        const int vid =
            mImpl->GetOrDefineStepVar(name, ug_sanitize(name), "node", mImpl->mTopo.mNodeDim, arr);
        mImpl->WriteStepSlice(vid, step, arr);
    }
    for (const std::string& name : rMesh.CellDataNames()) {
        if (rMesh.CellDataNumBlocks(name) != mImpl->mTopo.mNumBlocks)
            continue;
        std::vector<NDArray> vparts, fparts, eparts;
        for (std::size_t b : mImpl->mTopo.mVolumeBlocks)
            vparts.push_back(rMesh.CellData(name, b));
        for (std::size_t b : mImpl->mTopo.mFaceBlocks)
            fparts.push_back(rMesh.CellData(name, b));
        for (std::size_t b : mImpl->mTopo.mLineBlocks)
            eparts.push_back(rMesh.CellData(name, b));
        if (!vparts.empty()) {
            const NDArray arr = ug_concat(vparts);
            const int vid = mImpl->GetOrDefineStepVar(name, ug_sanitize(name), "volume",
                                                      mImpl->mTopo.mVolumeDim, arr);
            mImpl->WriteStepSlice(vid, step, arr);
        }
        if (!fparts.empty()) {
            const NDArray arr = ug_concat(fparts);
            const int vid =
                mImpl->GetOrDefineStepVar(name, ug_sanitize(name) + (vparts.empty() ? "" : "_face"),
                                          "face", mImpl->mTopo.mFaceDim, arr);
            mImpl->WriteStepSlice(vid, step, arr);
        }
        if (!eparts.empty()) {
            const NDArray arr = ug_concat(eparts);
            const int vid = mImpl->GetOrDefineStepVar(
                name, ug_sanitize(name) + ((vparts.empty() && fparts.empty()) ? "" : "_edge"),
                "edge", mImpl->mTopo.mEdgeDim, arr);
            mImpl->WriteStepSlice(vid, step, arr);
        }
    }
}

void UgridNcSeriesWriter::WriteStep(double Time, const Mesh& rMesh) {
    if (!mImpl->mTopologyWritten)
        WritePointsCells(rMesh);
    WriteData(Time, rMesh);
}

void UgridNcSeriesWriter::Write(double Time, const Mesh& rMesh) {
    WriteStep(Time, rMesh);
}

void UgridNcSeriesWriter::Finalize() {
    Close();
}

void UgridNcSeriesWriter::Close() {
    mImpl->Close();
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_NETCDF
