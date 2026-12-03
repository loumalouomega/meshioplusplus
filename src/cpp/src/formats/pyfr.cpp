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
// PyFR HDF5 mesh (.pyfrm) and solution (.pyfrs) format. See formats/pyfr.hpp.

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// External includes
#include <hdf5.h>

// System includes
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/pyfr.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/library_lock.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

struct PyfrPointKey {
    std::uint64_t mX, mY, mZ;
    bool operator==(const PyfrPointKey& rOther) const noexcept {
        return mX == rOther.mX && mY == rOther.mY && mZ == rOther.mZ;
    }
};

struct PyfrPointHash {
    std::size_t operator()(const PyfrPointKey& rK) const noexcept {
        std::size_t h = std::hash<std::uint64_t>{}(rK.mX);
        h ^= std::hash<std::uint64_t>{}(rK.mY) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<std::uint64_t>{}(rK.mZ) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

std::uint64_t pyfr_double_bits(double V) noexcept {
    if (V == 0.0)
        V = 0.0;  // normalize -0.0 -> +0.0
    std::uint64_t bits = 0;
    std::memcpy(&bits, &V, sizeof(bits));
    return bits;
}

int pyfr_etype_rank(const std::string& rEtype) {
    if (rEtype == "tri")
        return 0;
    if (rEtype == "quad")
        return 1;
    if (rEtype == "tet")
        return 2;
    if (rEtype == "pyr")
        return 3;
    if (rEtype == "pri")
        return 4;
    if (rEtype == "hex")
        return 5;
    return -1;
}

std::string pyfr_cell_type_from_spt(const std::string& rEtype, std::size_t NSpts) {
    if (rEtype == "tri") {
        if (NSpts == 3)
            return "triangle";
        if (NSpts == 6)
            return "triangle6";
        if (NSpts > 3)
            return "vtk_lagrange_triangle";
    } else if (rEtype == "quad") {
        if (NSpts == 4)
            return "quad";
        if (NSpts == 9)
            return "quad9";
        if (NSpts > 4)
            return "vtk_lagrange_quadrilateral";
    } else if (rEtype == "tet") {
        if (NSpts == 4)
            return "tetra";
        if (NSpts == 10)
            return "tetra10";
        if (NSpts > 4)
            return "vtk_lagrange_tetra";
    } else if (rEtype == "hex") {
        if (NSpts == 8)
            return "hexahedron";
        if (NSpts == 27)
            return "hexahedron27";
        if (NSpts > 8)
            return "vtk_lagrange_hexahedron";
    } else if (rEtype == "pri") {
        if (NSpts == 6)
            return "wedge";
        if (NSpts == 15)
            return "wedge15";
        if (NSpts == 18)
            return "wedge18";
        if (NSpts > 6)
            return "vtk_lagrange_wedge";
    } else if (rEtype == "pyr") {
        if (NSpts == 5)
            return "pyramid";
        if (NSpts == 13)
            return "pyramid13";
    }
    throw ReadError("meshio++: pyfr: unsupported element '" + rEtype + "' with " +
                    std::to_string(NSpts) + " shape points");
}

std::string pyfr_etype_from_cell(const std::string& rCellType) {
    if (rCellType == "triangle" || rCellType == "triangle6" || rCellType == "vtk_lagrange_triangle")
        return "tri";
    if (rCellType == "quad" || rCellType == "quad9" || rCellType == "vtk_lagrange_quadrilateral")
        return "quad";
    if (rCellType == "tetra" || rCellType == "tetra10" || rCellType == "vtk_lagrange_tetra")
        return "tet";
    if (rCellType == "pyramid" || rCellType == "pyramid13")
        return "pyr";
    if (rCellType == "wedge" || rCellType == "wedge15" || rCellType == "wedge18" ||
        rCellType == "vtk_lagrange_wedge")
        return "pri";
    if (rCellType == "hexahedron" || rCellType == "hexahedron27" ||
        rCellType == "vtk_lagrange_hexahedron")
        return "hex";
    throw WriteError("meshio++: pyfr: unsupported cell type '" + rCellType +
                     "' (expected triangle/quad/tetra/pyramid/wedge/hexahedron)");
}

bool pyfr_parse_spt_name(const std::string& rName, std::string& rEtype, int& rPart) {
    if (!rName.starts_with("spt_"))
        return false;
    const std::size_t ppos = rName.rfind("_p");
    if (ppos == std::string::npos || ppos <= 4 || ppos + 2 >= rName.size())
        return false;
    const std::string etype = rName.substr(4, ppos - 4);
    if (pyfr_etype_rank(etype) < 0)
        return false;
    const std::string pstr = rName.substr(ppos + 2);
    for (char c : pstr)
        if (!std::isdigit(static_cast<unsigned char>(c)))
            return false;
    rEtype = etype;
    rPart = std::stoi(pstr);
    return true;
}

bool pyfr_parse_bcon_name(const std::string& rName, std::string& rBcName, int& rPart) {
    if (!rName.starts_with("bcon_"))
        return false;
    const std::size_t ppos = rName.rfind("_p");
    if (ppos == std::string::npos || ppos <= 5 || ppos + 2 >= rName.size())
        return false;
    const std::string pstr = rName.substr(ppos + 2);
    for (char c : pstr)
        if (!std::isdigit(static_cast<unsigned char>(c)))
            return false;
    rBcName = rName.substr(5, ppos - 5);
    rPart = std::stoi(pstr);
    return true;
}

std::string pyfr_read_scalar_string(hid_t File, const std::string& rName) {
    if (!h5::exists(File, rName))
        return {};
    h5::Hid dset(H5Dopen2(File, rName.c_str(), H5P_DEFAULT), H5Dclose);
    if (!dset.Valid())
        return {};
    h5::Hid dtype(H5Dget_type(dset), H5Tclose);
    if (!dtype.Valid() || H5Tget_class(dtype) != H5T_STRING)
        return {};
    if (H5Tis_variable_str(dtype) > 0) {
        h5::Hid mem(H5Tcopy(H5T_C_S1), H5Tclose);
        H5Tset_size(mem, H5T_VARIABLE);
        char* raw = nullptr;
        if (H5Dread(dset, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, static_cast<void*>(&raw)) < 0 || !raw)
            return {};
        std::string out(raw);
        H5free_memory(raw);
        return out;
    }
    const std::size_t sz = H5Tget_size(dtype);
    if (sz == 0)
        return {};
    std::string buf(sz, '\0');
    if (H5Dread(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) < 0)
        return {};
    const std::size_t nul = buf.find('\0');
    if (nul != std::string::npos)
        buf.resize(nul);
    return buf;
}

void pyfr_write_scalar_string(hid_t File, const std::string& rName, const std::string& rText) {
    h5::Hid dtype(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(dtype, std::max<std::size_t>(1, rText.size()));
    H5Tset_strpad(dtype, H5T_STR_NULLPAD);
    h5::Hid space(H5Screate(H5S_SCALAR), H5Sclose);
    h5::Hid dset(
        H5Dcreate2(File, rName.c_str(), dtype, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
        H5Dclose);
    if (!dset.Valid())
        throw WriteError("meshio++: pyfr: cannot create string dataset '" + rName + "'");
    const std::string padded = rText.empty() ? std::string(1, '\0') : rText;
    if (H5Dwrite(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, padded.data()) < 0)
        throw WriteError("meshio++: pyfr: cannot write string dataset '" + rName + "'");
}

struct PyfrBconRow {
    std::string mEtype;
    std::int64_t mElem = 0;
    std::int64_t mFace = 0;
};

std::vector<PyfrBconRow> pyfr_read_bcon(hid_t File, const std::string& rName) {
    std::vector<PyfrBconRow> rows;
    h5::Hid dset(H5Dopen2(File, rName.c_str(), H5P_DEFAULT), H5Dclose);
    if (!dset.Valid())
        return rows;
    h5::Hid space(H5Dget_space(dset), H5Sclose);
    const int ndim = H5Sget_simple_extent_ndims(space);
    if (ndim != 1)
        return rows;
    hsize_t n = 0;
    H5Sget_simple_extent_dims(space, &n, nullptr);
    if (n == 0)
        return rows;
    h5::Hid ftype(H5Dget_type(dset), H5Tclose);
    if (!ftype.Valid() || H5Tget_class(ftype) != H5T_COMPOUND)
        return rows;
    const int nmem = H5Tget_nmembers(ftype);
    if (nmem < 3)
        return rows;

    // Build a portable memory compound layout reading the first 3 members:
    // member 0 = etype (string), member 1 = eidx (int64), member 2 = fidx (int64).
    const auto member_name = [&](int idx) {
        char* raw = H5Tget_member_name(ftype, static_cast<unsigned>(idx));
        std::string s = raw ? raw : "";
        if (raw)
            H5free_memory(raw);
        return s;
    };
    const std::string m0 = member_name(0);
    const std::string m1 = member_name(1);
    const std::string m2 = member_name(2);

    // A damaged file can declare members that overlap, run past the record or
    // carry other classes; HDF5's compound conversion reads out of bounds on those.
    const std::size_t record = H5Tget_size(ftype);
    for (int k = 0; k < 3; ++k) {
        h5::Hid mt(H5Tget_member_type(ftype, static_cast<unsigned>(k)), H5Tclose);
        if (!mt.Valid() || H5Tget_class(mt) != (k == 0 ? H5T_STRING : H5T_INTEGER) ||
            H5Tget_member_offset(ftype, static_cast<unsigned>(k)) + H5Tget_size(mt) > record)
            return rows;
    }
    if (m0 == m1 || m0 == m2 || m1 == m2)
        return rows;

    h5::Hid t0(H5Tget_member_type(ftype, 0), H5Tclose);
    const bool vlen0 = (H5Tget_class(t0) == H5T_STRING && H5Tis_variable_str(t0) > 0);

    if (vlen0) {
        struct RowVlen {
            char* etype;
            std::int64_t elem;
            std::int64_t face;
        };
        h5::Hid str_t(H5Tcopy(H5T_C_S1), H5Tclose);
        H5Tset_size(str_t, H5T_VARIABLE);
        h5::Hid mem(H5Tcreate(H5T_COMPOUND, sizeof(RowVlen)), H5Tclose);
        H5Tinsert(mem, m0.c_str(), HOFFSET(RowVlen, etype), str_t);
        H5Tinsert(mem, m1.c_str(), HOFFSET(RowVlen, elem), H5T_NATIVE_INT64);
        H5Tinsert(mem, m2.c_str(), HOFFSET(RowVlen, face), H5T_NATIVE_INT64);
        std::vector<RowVlen> buf(static_cast<std::size_t>(n));
        if (H5Dread(dset, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) >= 0) {
            rows.reserve(buf.size());
            for (const auto& r : buf) {
                std::string et = r.etype ? r.etype : "";
                if (r.etype)
                    H5free_memory(r.etype);
                rows.push_back({std::move(et), r.elem, r.face});
            }
        }
    } else {
        struct RowFixed {
            char etype[16];
            std::int64_t elem;
            std::int64_t face;
        };
        h5::Hid str_t(H5Tcopy(H5T_C_S1), H5Tclose);
        H5Tset_size(str_t, 16);
        H5Tset_strpad(str_t, H5T_STR_NULLTERM);
        h5::Hid mem(H5Tcreate(H5T_COMPOUND, sizeof(RowFixed)), H5Tclose);
        H5Tinsert(mem, m0.c_str(), HOFFSET(RowFixed, etype), str_t);
        H5Tinsert(mem, m1.c_str(), HOFFSET(RowFixed, elem), H5T_NATIVE_INT64);
        H5Tinsert(mem, m2.c_str(), HOFFSET(RowFixed, face), H5T_NATIVE_INT64);
        std::vector<RowFixed> buf(static_cast<std::size_t>(n));
        if (H5Dread(dset, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) >= 0) {
            rows.reserve(buf.size());
            for (const auto& r : buf) {
                std::string et(r.etype, strnlen(r.etype, 16));
                rows.push_back({std::move(et), r.elem, r.face});
            }
        }
    }
    return rows;
}

std::string pyfr_trim(std::string s) {
    auto not_ws = [](unsigned char c) { return !std::isspace(c); };
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), not_ws));
    s.erase(std::find_if(s.rbegin(), s.rend(), not_ws).base(), s.end());
    return s;
}

void pyfr_parse_stats(const std::string& rStats, std::vector<std::string>& rFields, bool& rHasTime,
                      double& rTime) {
    rFields.clear();
    rHasTime = false;
    rTime = 0.0;
    std::size_t pos = 0;
    while (pos < rStats.size()) {
        std::size_t nl = rStats.find('\n', pos);
        if (nl == std::string::npos)
            nl = rStats.size();
        const std::string line = pyfr_trim(rStats.substr(pos, nl - pos));
        pos = nl + 1;
        const std::size_t eq = line.find('=');
        if (eq == std::string::npos)
            continue;
        const std::string key = pyfr_trim(line.substr(0, eq));
        const std::string val = pyfr_trim(line.substr(eq + 1));
        if (key == "fields") {
            std::size_t f0 = 0;
            while (f0 < val.size()) {
                std::size_t comma = val.find(',', f0);
                if (comma == std::string::npos)
                    comma = val.size();
                const std::string f = pyfr_trim(val.substr(f0, comma - f0));
                if (!f.empty())
                    rFields.push_back(f);
                f0 = comma + 1;
            }
        } else if (key == "tcurr") {
            const char* p = val.c_str();
            const char* end = p;
            const double t = detail::parse_double(p, end);
            if (end != p) {
                rHasTime = true;
                rTime = t;
            }
        }
    }
}

}  // namespace

Mesh read_pyfr(const std::string& rPath, const PyfrReadOptions& rPyfrOptions,
               const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    h5::Hid file = h5::open_file_read(rPath);

    struct SptEntry {
        int mRank;
        int mPart;
        std::string mEtype;
        std::string mName;
    };
    std::vector<SptEntry> spts;
    std::vector<std::tuple<std::string, int, std::string>> bcons;
    for (const std::string& link : h5::link_names(file)) {
        std::string etype;
        int part = 0;
        if (pyfr_parse_spt_name(link, etype, part)) {
            spts.push_back({pyfr_etype_rank(etype), part, etype, link});
        } else if (pyfr_parse_bcon_name(link, etype, part)) {
            bcons.emplace_back(etype, part, link);
        }
    }
    if (spts.empty())
        throw ReadError("meshio++: pyfr: no 'spt_<type>_p<n>' datasets found in '" + rPath + "'");
    std::sort(spts.begin(), spts.end(), [](const SptEntry& a, const SptEntry& b) {
        return std::tie(a.mRank, a.mPart, a.mName) < std::tie(b.mRank, b.mPart, b.mName);
    });
    std::sort(bcons.begin(), bcons.end());

    std::vector<double> coords;
    std::unordered_map<PyfrPointKey, std::int64_t, PyfrPointHash> pt_map;
    auto intern_point = [&](double x, double y, double z) -> std::int64_t {
        const PyfrPointKey k{pyfr_double_bits(x), pyfr_double_bits(y), pyfr_double_bits(z)};
        const auto it = pt_map.find(k);
        if (it != pt_map.end())
            return it->second;
        const std::int64_t id = static_cast<std::int64_t>(coords.size() / 3);
        coords.push_back(x);
        coords.push_back(y);
        coords.push_back(z);
        pt_map.emplace(k, id);
        return id;
    };

    struct BlockInfo {
        std::string mEtype;
        int mPart = 0;
        std::size_t mNumElems = 0;
        std::size_t mGlobalOffset = 0;
    };
    std::vector<BlockInfo> blocks;
    std::map<std::pair<std::string, int>, std::pair<std::size_t, std::size_t>> lookup;
    std::vector<std::pair<std::string, NDArray>> cell_blocks;
    std::size_t global_cell = 0;

    for (const auto& entry : spts) {
        const NDArray arr = h5::read_dataset(file, entry.mName);
        if (arr.Shape().size() != 3)
            throw ReadError("meshio++: pyfr: dataset '" + entry.mName +
                            "' must have shape (n_spts, n_elems, ndims)");
        const std::size_t n_spts = arr.Shape()[0];
        const std::size_t n_elems = arr.Shape()[1];
        const std::size_t ndims = arr.Shape()[2];
        if (ndims != 2 && ndims != 3)
            throw ReadError("meshio++: pyfr: dataset '" + entry.mName +
                            "' has invalid spatial dimension " + std::to_string(ndims));
        const std::string ctype = pyfr_cell_type_from_spt(entry.mEtype, n_spts);
        const detail::DoubleView dv(arr);
        NDArray conn(DType::Int64, {n_elems, n_spts});
        auto* cptr = conn.As<std::int64_t>();
        for (std::size_t e = 0; e < n_elems; ++e) {
            for (std::size_t s = 0; s < n_spts; ++s) {
                const std::size_t base = (s * n_elems + e) * ndims;
                const double x = dv[base];
                const double y = dv[base + 1];
                const double z = ndims == 3 ? dv[base + 2] : 0.0;
                cptr[e * n_spts + s] = intern_point(x, y, z);
            }
        }
        blocks.push_back({entry.mEtype, entry.mPart, n_elems, global_cell});
        lookup.emplace(std::make_pair(entry.mEtype, entry.mPart),
                       std::make_pair(global_cell, n_elems));
        global_cell += n_elems;
        cell_blocks.emplace_back(ctype, std::move(conn));
    }

    Mesh mesh;
    const std::size_t npts = coords.size() / 3;
    NDArray pts(DType::Float64, {npts, 3});
    if (!coords.empty())
        std::memcpy(pts.Data(), coords.data(), coords.size() * sizeof(double));
    mesh.AssignPoints(std::move(pts));
    for (auto& [ctype, conn] : cell_blocks)
        mesh.AddCellBlock(ctype, std::move(conn));

    // Boundary conditions -> RegionKind::Side regions.
    std::map<std::string, std::vector<std::array<std::int64_t, 2>>> bc_sides;
    for (const auto& [bc_name, part, dname] : bcons) {
        auto& sides = bc_sides[bc_name];
        for (const auto& row : pyfr_read_bcon(file, dname)) {
            const auto it = lookup.find({row.mEtype, part});
            if (it == lookup.end())
                continue;
            if (row.mElem < 0 || static_cast<std::size_t>(row.mElem) >= it->second.second)
                continue;
            sides.push_back({static_cast<std::int64_t>(it->second.first) + row.mElem, row.mFace});
        }
    }
    for (const auto& [bc_name, sides] : bc_sides) {
        NDArray idx(DType::Int64, {sides.size(), 2});
        auto* p = idx.As<std::int64_t>();
        for (std::size_t i = 0; i < sides.size(); ++i) {
            p[i * 2] = sides[i][0];
            p[i * 2 + 1] = sides[i][1];
        }
        Region reg;
        reg.mName = bc_name;
        reg.mKind = RegionKind::Side;
        reg.mEntries = std::move(idx);
        mesh.AddRegion(std::move(reg));
    }

    // Optional companion .pyfrs solution file.
    if (!rPyfrOptions.mSolution.empty() && rOptions.WantsAnyData()) {
        h5::Hid sfile = h5::open_file_read(rPyfrOptions.mSolution);
        std::vector<std::string> field_names;
        bool has_time = false;
        double tcurr = 0.0;
        pyfr_parse_stats(pyfr_read_scalar_string(sfile, "stats"), field_names, has_time, tcurr);
        if (has_time) {
            NDArray t(DType::Float64, {1});
            t.As<double>()[0] = tcurr;
            mesh.AddFieldData("meshio:time", std::move(t));
        }

        // Inspect all matching soln_<etype>_p<part> datasets.
        std::size_t n_vars_global = field_names.size();
        std::vector<NDArray> solns(blocks.size());
        std::vector<bool> has_soln(blocks.size(), false);
        for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
            const std::string sname =
                "soln_" + blocks[bi].mEtype + "_p" + std::to_string(blocks[bi].mPart);
            if (!h5::exists(sfile, sname))
                continue;
            NDArray s = h5::read_dataset(sfile, sname);
            if (s.Shape().size() != 3 || s.Shape()[2] != blocks[bi].mNumElems)
                throw ReadError("meshio++: pyfr: solution dataset '" + sname +
                                "' shape does not match mesh element count");
            if (n_vars_global == 0)
                n_vars_global = s.Shape()[1];
            solns[bi] = std::move(s);
            has_soln[bi] = true;
        }
        if (field_names.empty()) {
            for (std::size_t v = 0; v < n_vars_global; ++v)
                field_names.push_back("field_" + std::to_string(v));
        }
        for (std::size_t v = 0; v < n_vars_global && v < field_names.size(); ++v) {
            if (!rOptions.WantsArray(field_names[v]))
                continue;
            std::vector<NDArray> per_block;
            per_block.reserve(blocks.size());
            for (std::size_t bi = 0; bi < blocks.size(); ++bi) {
                const std::size_t ne = blocks[bi].mNumElems;
                NDArray arr(DType::Float64, {ne});
                double* out = arr.As<double>();
                if (!has_soln[bi] || v >= solns[bi].Shape()[1]) {
                    std::fill(out, out + ne, std::numeric_limits<double>::quiet_NaN());
                } else {
                    const std::size_t nupts = solns[bi].Shape()[0];
                    const std::size_t nvars = solns[bi].Shape()[1];
                    const detail::DoubleView dv(solns[bi]);
                    for (std::size_t e = 0; e < ne; ++e) {
                        double sum = 0.0;
                        for (std::size_t u = 0; u < nupts; ++u)
                            sum += dv[(u * nvars + v) * ne + e];
                        out[e] = nupts > 0 ? sum / static_cast<double>(nupts) : 0.0;
                    }
                }
                per_block.push_back(std::move(arr));
            }
            if (!per_block.empty())
                mesh.AddCellData(field_names[v], std::move(per_block));
        }
    }

    return mesh;
}

void write_pyfr(const std::string& rPath, const Mesh& rMesh) {
    detail::LibraryLock lock;
    h5::SilenceErrors silence;

    const detail::DoubleView pv(rMesh.Points());
    const std::size_t nn = rMesh.NumPoints();
    const std::size_t pd = rMesh.PointDim();

    bool is_3d = false;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const std::string etype = pyfr_etype_from_cell(rMesh.Cells(b).Type());
        if (etype == "tet" || etype == "pyr" || etype == "pri" || etype == "hex")
            is_3d = true;
    }
    for (std::size_t i = 0; pd > 2 && i < nn && !is_3d; ++i)
        if (pv[i * pd + 2] != 0.0)
            is_3d = true;
    const std::size_t ndims = is_3d ? 3 : 2;

    h5::Hid file = h5::create_file(rPath);
    pyfr_write_scalar_string(file, "mesh_uuid", "meshioplusplus-pyfr-mesh");

    struct WrittenBlock {
        std::string mEtype;
        int mPart = 0;
        std::size_t mGlobalStart = 0;
        std::size_t mNumElems = 0;
    };
    std::vector<WrittenBlock> written;
    std::map<std::string, int> next_part;
    std::size_t global_cell = 0;

    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::string etype = pyfr_etype_from_cell(cb.Type());
        const int part = next_part[etype]++;
        const std::size_t ne = cb.NumCells();
        const std::size_t nspts = cb.NodesPerCell();
        NDArray spt(DType::Float64, {nspts, ne, ndims});
        double* out = spt.As<double>();
        const detail::Int64View cv(cb.Conn());
        for (std::size_t e = 0; e < ne; ++e) {
            for (std::size_t s = 0; s < nspts; ++s) {
                const std::size_t nid = static_cast<std::size_t>(cv[e * nspts + s]);
                const std::size_t dst = (s * ne + e) * ndims;
                out[dst] = pv[nid * pd];
                out[dst + 1] = pd > 1 ? pv[nid * pd + 1] : 0.0;
                if (ndims == 3)
                    out[dst + 2] = pd > 2 ? pv[nid * pd + 2] : 0.0;
            }
        }
        const std::string dname = "spt_" + etype + "_p" + std::to_string(part);
        h5::write_dataset(file, dname, spt);
        written.push_back({etype, part, global_cell, ne});
        global_cell += ne;
    }

    // Write Side regions as bcon_<name>_p<part> compound datasets.
    struct BconDiskRow {
        char f0[4];
        std::int32_t f1;
        std::int8_t f2;
        std::int16_t f3;
    };
    h5::Hid str4(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(str4, 4);
    H5Tset_strpad(str4, H5T_STR_NULLPAD);
    h5::Hid bcon_type(H5Tcreate(H5T_COMPOUND, sizeof(BconDiskRow)), H5Tclose);
    H5Tinsert(bcon_type, "f0", HOFFSET(BconDiskRow, f0), str4);
    H5Tinsert(bcon_type, "f1", HOFFSET(BconDiskRow, f1), H5T_NATIVE_INT32);
    H5Tinsert(bcon_type, "f2", HOFFSET(BconDiskRow, f2), H5T_NATIVE_INT8);
    H5Tinsert(bcon_type, "f3", HOFFSET(BconDiskRow, f3), H5T_NATIVE_INT16);

    for (std::size_t ri = 0; ri < rMesh.NumRegions(); ++ri) {
        const Region& reg = rMesh.Region(ri);
        if (reg.mKind != RegionKind::Side || reg.mEntries.Shape().size() != 2 ||
            reg.mEntries.Shape()[1] != 2)
            continue;
        std::map<int, std::vector<BconDiskRow>> by_part;
        const std::size_t n = reg.mEntries.Shape()[0];
        const detail::Int64View iv(reg.mEntries);
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t gcid = static_cast<std::size_t>(iv[i * 2]);
            const std::int64_t fidx = iv[i * 2 + 1];
            for (const auto& wb : written) {
                if (gcid >= wb.mGlobalStart && gcid < wb.mGlobalStart + wb.mNumElems) {
                    BconDiskRow row{};
                    std::memcpy(row.f0, wb.mEtype.data(),
                                std::min(wb.mEtype.size(), sizeof(row.f0)));
                    row.f1 = static_cast<std::int32_t>(gcid - wb.mGlobalStart);
                    row.f2 = static_cast<std::int8_t>(fidx);
                    row.f3 = 0;
                    by_part[wb.mPart].push_back(row);
                    break;
                }
            }
        }
        for (const auto& [part, rows] : by_part) {
            const hsize_t dim = rows.size();
            h5::Hid space(H5Screate_simple(1, &dim, nullptr), H5Sclose);
            const std::string dname = "bcon_" + reg.mName + "_p" + std::to_string(part);
            h5::Hid dset(H5Dcreate2(file, dname.c_str(), bcon_type, space, H5P_DEFAULT, H5P_DEFAULT,
                                    H5P_DEFAULT),
                         H5Dclose);
            if (!dset.Valid() ||
                H5Dwrite(dset, bcon_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, rows.data()) < 0)
                throw WriteError("meshio++: pyfr: cannot write '" + dname + "'");
        }
    }
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
