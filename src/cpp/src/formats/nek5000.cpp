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
// Nek5000 / NekRS binary .re2 mesh and #std .fld spectral-element field format.

// System includes
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/nek5000.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

struct NekPointKey {
    std::uint64_t mX, mY, mZ;
    bool operator==(const NekPointKey& rOther) const noexcept {
        return mX == rOther.mX && mY == rOther.mY && mZ == rOther.mZ;
    }
};

struct NekPointHash {
    std::size_t operator()(const NekPointKey& rK) const noexcept {
        std::size_t h = std::hash<std::uint64_t>{}(rK.mX);
        h ^= std::hash<std::uint64_t>{}(rK.mY) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<std::uint64_t>{}(rK.mZ) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

std::uint64_t nek_double_bits(double V) noexcept {
    if (V == 0.0)
        V = 0.0;
    std::uint64_t bits = 0;
    std::memcpy(&bits, &V, sizeof(bits));
    return bits;
}

void nek_read_exact(std::ifstream& rIn, void* pDst, std::size_t N, const char* pWhat) {
    if (N == 0)
        return;
    rIn.read(static_cast<char*>(pDst), static_cast<std::streamsize>(N));
    if (static_cast<std::size_t>(rIn.gcount()) != N)
        throw ReadError(std::string("meshio++: nek5000: unexpected EOF reading ") + pWhat);
}

bool nek_detect_swap(std::ifstream& rIn) {
    std::uint32_t raw = 0;
    nek_read_exact(rIn, &raw, 4, "endianness tag");
    float f = 0.0f;
    std::memcpy(&f, &raw, 4);
    if (std::fabs(f - 6.54321f) < 1e-3f)
        return false;
    const std::uint32_t swapped = detail::bswap32(raw);
    std::memcpy(&f, &swapped, 4);
    if (std::fabs(f - 6.54321f) < 1e-3f)
        return true;
    throw ReadError("meshio++: nek5000: invalid endianness tag (expected 6.54321)");
}

std::int32_t nek_read_i32(std::ifstream& rIn, bool Swap, const char* pWhat) {
    std::uint32_t raw = 0;
    nek_read_exact(rIn, &raw, 4, pWhat);
    if (Swap)
        raw = detail::bswap32(raw);
    std::int32_t out = 0;
    std::memcpy(&out, &raw, 4);
    return out;
}

std::int64_t nek_read_i64(std::ifstream& rIn, bool Swap, const char* pWhat) {
    std::uint64_t raw = 0;
    nek_read_exact(rIn, &raw, 8, pWhat);
    if (Swap)
        raw = detail::bswap64(raw);
    std::int64_t out = 0;
    std::memcpy(&out, &raw, 8);
    return out;
}

double nek_read_f64(std::ifstream& rIn, bool Swap, const char* pWhat) {
    std::uint64_t raw = 0;
    nek_read_exact(rIn, &raw, 8, pWhat);
    if (Swap)
        raw = detail::bswap64(raw);
    double out = 0.0;
    std::memcpy(&out, &raw, 8);
    return out;
}

void nek_read_reals(std::ifstream& rIn, double* pDst, std::size_t Count, int WordSize, bool Swap,
                    const char* pWhat) {
    if (WordSize == 8) {
        nek_read_exact(rIn, pDst, Count * 8, pWhat);
        if (Swap) {
            for (std::size_t i = 0; i < Count; ++i) {
                std::uint64_t bits = 0;
                std::memcpy(&bits, pDst + i, 8);
                bits = detail::bswap64(bits);
                std::memcpy(pDst + i, &bits, 8);
            }
        }
    } else if (WordSize == 4) {
        std::vector<std::uint32_t> tmp(Count);
        nek_read_exact(rIn, tmp.data(), Count * 4, pWhat);
        for (std::size_t i = 0; i < Count; ++i) {
            std::uint32_t bits = Swap ? detail::bswap32(tmp[i]) : tmp[i];
            float f = 0.0f;
            std::memcpy(&f, &bits, 4);
            pDst[i] = static_cast<double>(f);
        }
    } else {
        throw ReadError("meshio++: nek5000: unsupported float word size " +
                        std::to_string(WordSize));
    }
}

std::vector<std::string> nek_split_ws(const std::string& rText) {
    std::vector<std::string> tokens;
    std::size_t i = 0;
    while (i < rText.size()) {
        while (i < rText.size() &&
               (std::isspace(static_cast<unsigned char>(rText[i])) || rText[i] == '\0'))
            ++i;
        const std::size_t j = i;
        while (i < rText.size() && !std::isspace(static_cast<unsigned char>(rText[i])) &&
               rText[i] != '\0')
            ++i;
        if (i > j)
            tokens.push_back(rText.substr(j, i - j));
    }
    return tokens;
}

std::string nek_trim_bc(const char* pRaw, std::size_t Len) {
    std::string s(pRaw, strnlen(pRaw, Len));
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back())))
        s.pop_back();
    std::size_t first = 0;
    while (first < s.size() && std::isspace(static_cast<unsigned char>(s[first])))
        ++first;
    return s.substr(first);
}

Mesh nek_read_re2(std::ifstream& rIn, const std::string& rHeader, bool IsV4) {
    const auto toks = nek_split_ws(rHeader);
    if (toks.size() < 4)
        throw ReadError("meshio++: nek5000: malformed .re2 header");
    const std::int64_t nelgt = std::stoll(toks[1]);
    const int ndim = std::stoi(toks[2]);
    if (nelgt < 0 || (ndim != 2 && ndim != 3))
        throw ReadError("meshio++: nek5000: invalid .re2 element count or dimension");
    const bool swap = nek_detect_swap(rIn);

    const std::size_t nverts = (ndim == 2) ? 4u : 8u;
    const std::size_t ne = static_cast<std::size_t>(nelgt);

    std::vector<double> coords;
    std::unordered_map<NekPointKey, std::int64_t, NekPointHash> pt_map;
    auto intern_point = [&](double x, double y, double z) -> std::int64_t {
        const NekPointKey k{nek_double_bits(x), nek_double_bits(y), nek_double_bits(z)};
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

    NDArray conn(DType::Int64, {ne, nverts});
    auto* cptr = conn.As<std::int64_t>();
    std::vector<double> xbuf(nverts), ybuf(nverts), zbuf(nverts, 0.0);
    for (std::size_t e = 0; e < ne; ++e) {
        if (IsV4)
            (void)nek_read_i32(rIn, swap, "element group");
        else
            (void)nek_read_f64(rIn, swap, "element group");
        nek_read_reals(rIn, xbuf.data(), nverts, 8, swap, "element x");
        nek_read_reals(rIn, ybuf.data(), nverts, 8, swap, "element y");
        if (ndim == 3)
            nek_read_reals(rIn, zbuf.data(), nverts, 8, swap, "element z");
        for (std::size_t v = 0; v < nverts; ++v)
            cptr[e * nverts + v] = intern_point(xbuf[v], ybuf[v], ndim == 3 ? zbuf[v] : 0.0);
    }

    // Curved sides section.
    std::int64_t ncurve = 0;
    if (rIn.peek() != std::char_traits<char>::eof()) {
        ncurve = IsV4 ? nek_read_i64(rIn, swap, "ncurve")
                      : static_cast<std::int64_t>(std::llround(nek_read_f64(rIn, swap, "ncurve")));
        if (ncurve < 0)
            throw ReadError("meshio++: nek5000: negative curved-side count");
        const std::size_t rec_bytes = IsV4 ? (4 + 4 + 5 * 8 + 8) : (8 + 8 + 5 * 8 + 8);
        std::vector<char> skip(rec_bytes);
        for (std::int64_t c = 0; c < ncurve; ++c)
            nek_read_exact(rIn, skip.data(), rec_bytes, "curved side record");
    }

    // Boundary condition section -> RegionKind::Side regions.
    std::map<std::string, std::vector<std::array<std::int64_t, 2>>> bc_sides;
    if (rIn.peek() != std::char_traits<char>::eof()) {
        const std::int64_t nbc =
            IsV4 ? nek_read_i64(rIn, swap, "nbc")
                 : static_cast<std::int64_t>(std::llround(nek_read_f64(rIn, swap, "nbc")));
        if (nbc < 0)
            throw ReadError("meshio++: nek5000: negative boundary condition count");
        for (std::int64_t i = 0; i < nbc; ++i) {
            std::int64_t e1 = 0, f1 = 0;
            if (IsV4) {
                e1 = nek_read_i32(rIn, swap, "bc element");
                f1 = nek_read_i32(rIn, swap, "bc face");
            } else {
                e1 = static_cast<std::int64_t>(std::llround(nek_read_f64(rIn, swap, "bc element")));
                f1 = static_cast<std::int64_t>(std::llround(nek_read_f64(rIn, swap, "bc face")));
            }
            double params[5];
            nek_read_reals(rIn, params, 5, 8, swap, "bc params");
            char bctype[8] = {0};
            nek_read_exact(rIn, bctype, 8, "bc type");
            const std::string tag = nek_trim_bc(bctype, 8);
            if (!tag.empty() && e1 >= 1 && static_cast<std::size_t>(e1) <= ne && f1 >= 1)
                bc_sides[tag].push_back({e1 - 1, f1 - 1});
        }
    }

    Mesh mesh;
    const std::size_t npts = coords.size() / 3;
    NDArray pts(DType::Float64, {npts, 3});
    if (!coords.empty())
        std::memcpy(pts.Data(), coords.data(), coords.size() * sizeof(double));
    mesh.AssignPoints(std::move(pts));
    mesh.AddCellBlock(ndim == 2 ? "quad" : "hexahedron", std::move(conn));
    if (ncurve > 0) {
        NDArray nc(DType::Int64, {1});
        nc.As<std::int64_t>()[0] = ncurve;
        mesh.AddFieldData("nek5000:num_curved", std::move(nc));
    }
    for (const auto& [tag, sides] : bc_sides) {
        NDArray idx(DType::Int64, {sides.size(), 2});
        auto* p = idx.As<std::int64_t>();
        for (std::size_t i = 0; i < sides.size(); ++i) {
            p[i * 2] = sides[i][0];
            p[i * 2 + 1] = sides[i][1];
        }
        Region reg;
        reg.mName = tag;
        reg.mKind = RegionKind::Side;
        reg.mEntries = std::move(idx);
        mesh.AddRegion(std::move(reg));
    }
    return mesh;
}

Mesh nek_read_fld(std::ifstream& rIn, const std::string& rHeader, const ReadOptions& rOptions) {
    const auto toks = nek_split_ws(rHeader);
    // #std wdsizo nx ny nz nel nelgt time istep fid nfileo rdcode
    if (toks.size() < 12)
        throw ReadError("meshio++: nek5000: malformed #std .fld header");
    const int wdsizo = std::stoi(toks[1]);
    const int nx = std::stoi(toks[2]);
    const int ny = std::stoi(toks[3]);
    const int nz = std::stoi(toks[4]);
    const std::int64_t nel_i = std::stoll(toks[5]);
    const char* tptr = toks[7].c_str();
    const char* tend = tptr;
    const double sim_time = detail::parse_double(tptr, tend);
    const std::string& rdcode = toks[11];

    if (nx < 2 || ny < 2 || nz < 1 || nel_i <= 0)
        throw ReadError("meshio++: nek5000: invalid #std dimensions or element count");
    const int ndim = (nz == 1) ? 2 : 3;
    const std::size_t nel = static_cast<std::size_t>(nel_i);
    const std::size_t npts_el =
        static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz);

    const bool has_x = rdcode.find('X') != std::string::npos;
    const bool has_u = rdcode.find('U') != std::string::npos;
    const bool has_p = rdcode.find('P') != std::string::npos;
    const bool has_t = rdcode.find('T') != std::string::npos;
    int num_scalars = 0;
    const std::size_t spos = rdcode.find('S');
    if (spos != std::string::npos && spos + 2 < rdcode.size() &&
        std::isdigit(static_cast<unsigned char>(rdcode[spos + 1])) &&
        std::isdigit(static_cast<unsigned char>(rdcode[spos + 2]))) {
        num_scalars = (rdcode[spos + 1] - '0') * 10 + (rdcode[spos + 2] - '0');
    }
    if (!has_x)
        throw ReadError(
            "meshio++: nek5000: .fld file does not contain coordinates ('X' absent "
            "from rdcode)");

    const bool swap = nek_detect_swap(rIn);
    // Skip element mapping (int32[nel]).
    std::vector<std::uint32_t> elmap(nel);
    nek_read_exact(rIn, elmap.data(), nel * 4, "element map");

    // Precompute lexicographic -> VTK Lagrange index map for this (nx, ny, nz).
    std::vector<std::size_t> lex_to_vtk(npts_el);
    if (nx == ny && (ndim == 2 || nx == nz)) {
        const int order = nx - 1;
        for (std::size_t idx = 0; idx < npts_el; ++idx)
            lex_to_vtk[idx] = static_cast<std::size_t>(
                lagrange::vtk_tensor_index(static_cast<int>(idx), order, ndim));
    } else {
        for (std::size_t idx = 0; idx < npts_el; ++idx)
            lex_to_vtk[idx] = idx;
    }

    const std::size_t total_pts = nel * npts_el;
    NDArray pts(DType::Float64, {total_pts, 3});
    double* pptr = pts.As<double>();
    NDArray conn(DType::Int64, {nel, npts_el});
    auto* cptr = conn.As<std::int64_t>();
    std::vector<double> buf(npts_el);
    for (std::size_t e = 0; e < nel; ++e) {
        const std::size_t base = e * npts_el;
        for (int c = 0; c < ndim; ++c) {
            nek_read_reals(rIn, buf.data(), npts_el, wdsizo, swap, "fld coordinates");
            for (std::size_t k = 0; k < npts_el; ++k)
                pptr[(base + lex_to_vtk[k]) * 3 + static_cast<std::size_t>(c)] = buf[k];
        }
        if (ndim == 2) {
            for (std::size_t k = 0; k < npts_el; ++k)
                pptr[(base + k) * 3 + 2] = 0.0;
        }
        for (std::size_t k = 0; k < npts_el; ++k)
            cptr[e * npts_el + k] = static_cast<std::int64_t>(base + k);
    }

    Mesh mesh;
    mesh.AssignPoints(std::move(pts));
    const std::string ctype =
        (ndim == 2)
            ? (npts_el == 4 ? std::string("quad") : "quad" + std::to_string(npts_el))
            : (npts_el == 8 ? std::string("hexahedron") : "hexahedron" + std::to_string(npts_el));
    mesh.AddCellBlock(ctype, std::move(conn));

    NDArray t_arr(DType::Float64, {1});
    t_arr.As<double>()[0] = sim_time;
    mesh.AddFieldData("meshio:time", std::move(t_arr));

    if (!rOptions.WantsAnyData())
        return mesh;

    if (has_u) {
        NDArray vel(DType::Float64, {total_pts, 3});
        double* vptr = vel.As<double>();
        std::fill(vptr, vptr + total_pts * 3, 0.0);
        for (std::size_t e = 0; e < nel; ++e) {
            const std::size_t base = e * npts_el;
            for (int c = 0; c < ndim; ++c) {
                nek_read_reals(rIn, buf.data(), npts_el, wdsizo, swap, "fld velocity");
                for (std::size_t k = 0; k < npts_el; ++k)
                    vptr[(base + lex_to_vtk[k]) * 3 + static_cast<std::size_t>(c)] = buf[k];
            }
        }
        if (rOptions.WantsArray("velocity"))
            mesh.AddPointData("velocity", std::move(vel));
    }
    if (has_p) {
        NDArray pres(DType::Float64, {total_pts});
        double* dst = pres.As<double>();
        for (std::size_t e = 0; e < nel; ++e) {
            const std::size_t base = e * npts_el;
            nek_read_reals(rIn, buf.data(), npts_el, wdsizo, swap, "fld pressure");
            for (std::size_t k = 0; k < npts_el; ++k)
                dst[base + lex_to_vtk[k]] = buf[k];
        }
        if (rOptions.WantsArray("pressure"))
            mesh.AddPointData("pressure", std::move(pres));
    }
    if (has_t) {
        NDArray temp(DType::Float64, {total_pts});
        double* dst = temp.As<double>();
        for (std::size_t e = 0; e < nel; ++e) {
            const std::size_t base = e * npts_el;
            nek_read_reals(rIn, buf.data(), npts_el, wdsizo, swap, "fld temperature");
            for (std::size_t k = 0; k < npts_el; ++k)
                dst[base + lex_to_vtk[k]] = buf[k];
        }
        if (rOptions.WantsArray("temperature"))
            mesh.AddPointData("temperature", std::move(temp));
    }
    for (int s = 0; s < num_scalars; ++s) {
        NDArray sc(DType::Float64, {total_pts});
        double* dst = sc.As<double>();
        for (std::size_t e = 0; e < nel; ++e) {
            const std::size_t base = e * npts_el;
            nek_read_reals(rIn, buf.data(), npts_el, wdsizo, swap, "fld scalar");
            for (std::size_t k = 0; k < npts_el; ++k)
                dst[base + lex_to_vtk[k]] = buf[k];
        }
        const std::string sname = "scalar_" + std::to_string(s);
        if (rOptions.WantsArray(sname))
            mesh.AddPointData(sname, std::move(sc));
    }
    return mesh;
}

}  // namespace

Mesh read_nek5000(const std::string& rPath, const ReadOptions& rOptions) {
    auto in = detail::make_classic_ifstream(rPath, std::ios::binary);
    if (!in)
        throw ReadError("meshio++: nek5000: cannot open '" + rPath + "'");
    char magic[5] = {0};
    nek_read_exact(in, magic, 5, "header magic");
    const std::string tag(magic, 5);
    if (tag == "#v002" || tag == "#v004") {
        char rest[75] = {0};
        nek_read_exact(in, rest, 75, ".re2 header");
        return nek_read_re2(in, tag + std::string(rest, 75), tag == "#v004");
    }
    if (tag == "#std ") {
        char rest[127] = {0};
        nek_read_exact(in, rest, 127, ".fld header");
        return nek_read_fld(in, tag + std::string(rest, 127), rOptions);
    }
    throw ReadError("meshio++: nek5000: unrecognized header magic '" + tag +
                    "' (expected #v002, #v004, or #std)");
}

void write_nek5000(const std::string& rPath, const Mesh& rMesh) {
    int ndim = 0;
    std::vector<std::size_t> blocks;
    std::size_t nel = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const std::string& t = cb.Type();
        if (t == "quad") {
            if (ndim == 3)
                throw WriteError(
                    "meshio++: nek5000: cannot mix 2-D quad and 3-D hexahedron blocks");
            ndim = 2;
        } else if (t == "hexahedron") {
            if (ndim == 2)
                throw WriteError(
                    "meshio++: nek5000: cannot mix 2-D quad and 3-D hexahedron blocks");
            ndim = 3;
        } else {
            throw WriteError("meshio++: nek5000: unsupported cell type '" + t +
                             "' (write quad or hexahedron)");
        }
        blocks.push_back(b);
        nel += cb.NumCells();
    }
    if (ndim == 0)
        throw WriteError("meshio++: nek5000: mesh has no quad or hexahedron cells");

    auto out = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!out)
        throw WriteError("meshio++: nek5000: cannot open '" + rPath + "' for writing");

    // 80-byte #v002 ASCII header.
    char hdr[80];
    std::memset(hdr, ' ', sizeof(hdr));
    const std::string htxt =
        "#v002 " + std::to_string(nel) + " " + std::to_string(ndim) + " " + std::to_string(nel);
    std::memcpy(hdr,
                htxt.data(),  // NOLINT(bugprone-not-null-terminated-result): space-padded field
                std::min<std::size_t>(htxt.size(), sizeof(hdr)));
    out.write(hdr, sizeof(hdr));

    // Endianness test float32 = 6.54321f.
    const float etag = 6.54321f;
    out.write(reinterpret_cast<const char*>(&etag), 4);

    const detail::DoubleView pv(rMesh.Points());
    const std::size_t pd = rMesh.PointDim();
    const std::size_t nverts = (ndim == 2) ? 4u : 8u;
    std::vector<double> xbuf(nverts), ybuf(nverts), zbuf(nverts, 0.0);
    const double group = 0.0;
    for (std::size_t b : blocks) {
        const auto cb = rMesh.Cells(b);
        const detail::Int64View cv(cb.Conn());
        for (std::size_t e = 0; e < cb.NumCells(); ++e) {
            for (std::size_t v = 0; v < nverts; ++v) {
                const std::size_t nid = static_cast<std::size_t>(cv[e * nverts + v]);
                xbuf[v] = pv[nid * pd];
                ybuf[v] = pd > 1 ? pv[nid * pd + 1] : 0.0;
                if (ndim == 3)
                    zbuf[v] = pd > 2 ? pv[nid * pd + 2] : 0.0;
            }
            out.write(reinterpret_cast<const char*>(&group), 8);
            out.write(reinterpret_cast<const char*>(xbuf.data()),
                      static_cast<std::streamsize>(nverts * 8));
            out.write(reinterpret_cast<const char*>(ybuf.data()),
                      static_cast<std::streamsize>(nverts * 8));
            if (ndim == 3)
                out.write(reinterpret_cast<const char*>(zbuf.data()),
                          static_cast<std::streamsize>(nverts * 8));
        }
    }

    // 0 curved sides.
    const double ncurve = 0.0;
    out.write(reinterpret_cast<const char*>(&ncurve), 8);

    // Side regions -> BC records.
    struct BcOut {
        double mElem;
        double mFace;
        char mTag[8];
    };
    std::vector<BcOut> bcs;
    for (std::size_t ri = 0; ri < rMesh.NumRegions(); ++ri) {
        const Region& reg = rMesh.Region(ri);
        if (reg.mKind != RegionKind::Side || reg.mEntries.Shape().size() != 2 ||
            reg.mEntries.Shape()[1] != 2)
            continue;
        const std::size_t n = reg.mEntries.Shape()[0];
        const detail::Int64View iv(reg.mEntries);
        for (std::size_t i = 0; i < n; ++i) {
            BcOut rec{};
            rec.mElem = static_cast<double>(iv[i * 2] + 1);
            rec.mFace = static_cast<double>(iv[i * 2 + 1] + 1);
            std::memset(rec.mTag, ' ', sizeof(rec.mTag));
            std::memcpy(rec.mTag, reg.mName.data(),
                        std::min<std::size_t>(reg.mName.size(), sizeof(rec.mTag)));
            bcs.push_back(rec);
        }
    }
    const double nbc = static_cast<double>(bcs.size());
    out.write(reinterpret_cast<const char*>(&nbc), 8);
    const double zeros[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    for (const auto& rec : bcs) {
        out.write(reinterpret_cast<const char*>(&rec.mElem), 8);
        out.write(reinterpret_cast<const char*>(&rec.mFace), 8);
        out.write(reinterpret_cast<const char*>(zeros), sizeof(zeros));
        out.write(rec.mTag, 8);
    }
}

}  // namespace meshioplusplus
