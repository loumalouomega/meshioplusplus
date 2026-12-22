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
// FreeSurfer surfaces, curv overlays and annot parcellations. See
// formats/freesurfer.hpp.

// System includes
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <vector>

// Project includes
#include "meshioplusplus/formats/freesurfer.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/open_source.hpp"

namespace meshioplusplus {

namespace {

/// Big-endian reads over a file, bounds-checked.
struct FsCursor {
    std::string mData;
    std::size_t mAt = 0;
    std::string mWhat;

    void Need(std::size_t N) const {
        if (mData.size() - mAt < N)
            throw ReadError("meshio++: freesurfer: " + mWhat + " is truncated");
    }
    std::int32_t I32() {
        Need(4);
        std::uint32_t u;
        std::memcpy(&u, mData.data() + mAt, 4);
        mAt += 4;
        if constexpr (std::endian::native == std::endian::little)
            u = detail::bswap32(u);
        return static_cast<std::int32_t>(u);
    }
    float F32() {
        const std::int32_t i = I32();
        return std::bit_cast<float>(i);
    }
    std::uint32_t Magic() {
        Need(3);
        const auto* b = reinterpret_cast<const unsigned char*>(mData.data() + mAt);
        mAt += 3;
        return (std::uint32_t{b[0]} << 16) | (std::uint32_t{b[1]} << 8) | b[2];
    }
};

FsCursor fs_open(const std::string& rPath, const std::string& rWhat) {
    const detail::FileSource source =
        detail::open_source(rPath, "meshio++: freesurfer: could not open file: " + rPath);
    FsCursor c;
    c.mData.assign(source.View());
    c.mWhat = rWhat + " '" + rPath + "'";
    return c;
}

NDArray fs_bytes(std::string_view Text) {
    NDArray out(DType::UInt8, {Text.size()});
    if (!Text.empty())
        std::memcpy(out.Data(), Text.data(), Text.size());
    return out;
}

std::string fs_overlay_name(const std::string& rPath) {
    std::string base = std::filesystem::path(rPath).filename().string();
    if (base.rfind("lh.", 0) == 0 || base.rfind("rh.", 0) == 0)
        base = base.substr(3);
    return base.empty() ? std::string("curv") : base;
}

void fs_add_curv(Mesh& rMesh, const std::string& rPath) {
    FsCursor c = fs_open(rPath, "curv file");
    if (c.Magic() != 0xFFFFFFu)
        throw ReadError("meshio++: freesurfer: '" + rPath +
                        "' is not a new-format curv file (old-format curv is not read)");
    const std::int32_t nv = c.I32();
    c.I32();  // faces
    const std::int32_t per = c.I32();
    if (nv < 0 || static_cast<std::size_t>(nv) != rMesh.NumPoints())
        throw ReadError("meshio++: freesurfer: '" + rPath + "' has " + std::to_string(nv) +
                        " values but the surface has " + std::to_string(rMesh.NumPoints()) +
                        " vertices");
    if (per != 1)
        throw ReadError("meshio++: freesurfer: '" + rPath + "' has " + std::to_string(per) +
                        " values per vertex; meshio++ reads one");
    NDArray values(DType::Float32, {static_cast<std::size_t>(nv)});
    for (std::int32_t k = 0; k < nv; ++k)
        values.As<float>()[k] = c.F32();
    rMesh.AddPointData(fs_overlay_name(rPath), std::move(values));
}

std::string fs_string(FsCursor& rC) {
    const std::int32_t len = rC.I32();
    if (len < 0)
        throw ReadError("meshio++: freesurfer: a negative string length in " + rC.mWhat);
    rC.Need(static_cast<std::size_t>(len));
    std::string s(rC.mData.data() + rC.mAt, static_cast<std::size_t>(len));
    rC.mAt += static_cast<std::size_t>(len);
    const auto nul = s.find('\0');
    return nul == std::string::npos ? s : s.substr(0, nul);
}

void fs_add_annot(Mesh& rMesh, const std::string& rPath) {
    FsCursor c = fs_open(rPath, "annot file");
    const std::int32_t nv = c.I32();
    if (nv < 0 || static_cast<std::size_t>(nv) != rMesh.NumPoints())
        throw ReadError("meshio++: freesurfer: '" + rPath + "' labels " + std::to_string(nv) +
                        " vertices but the surface has " + std::to_string(rMesh.NumPoints()));
    std::vector<std::int32_t> colour(static_cast<std::size_t>(nv), 0);
    for (std::int32_t k = 0; k < nv; ++k) {
        const std::int32_t v = c.I32();
        const std::int32_t label = c.I32();
        if (v < 0 || v >= nv)
            throw ReadError("meshio++: freesurfer: '" + rPath + "' names vertex " +
                            std::to_string(v));
        colour[static_cast<std::size_t>(v)] = label;
    }
    struct Entry {
        std::int32_t mIndex;
        std::string mName;
        std::int32_t mColour;
        std::int32_t mR;
        std::int32_t mG;
        std::int32_t mB;
        std::int32_t mT;
    };
    std::vector<Entry> entries;
    std::string lut_name;
    if (c.mAt < c.mData.size() && c.I32() == 1) {
        const std::int32_t n = c.I32();
        const auto rgba = [&] {
            const std::int32_t r = c.I32(), g = c.I32(), b = c.I32(), t = c.I32();
            return std::tuple<std::int32_t, std::int32_t, std::int32_t, std::int32_t, std::int32_t>(
                r + g * 256 + b * 65536, r, g, b, t);
        };
        if (n > 0) {
            lut_name = fs_string(c);  // the colour table's file name
            const std::size_t count =
                detail::checked_count(n, c.mData.size(), "freesurfer", "entry");
            for (std::size_t k = 0; k < count; ++k) {
                const std::string name = fs_string(c);
                const auto [col, r, g, b, t] = rgba();
                entries.push_back({static_cast<std::int32_t>(k), name, col, r, g, b, t});
            }
        } else {
            if (-n != 2)
                throw ReadError("meshio++: freesurfer: colour table version " + std::to_string(-n) +
                                " is not read");
            c.I32();                  // the largest structure index
            lut_name = fs_string(c);  // the colour table's file name
            const std::size_t count =
                detail::checked_count(c.I32(), c.mData.size(), "freesurfer", "entry");
            for (std::size_t k = 0; k < count; ++k) {
                const std::int32_t index = c.I32();
                const std::string name = fs_string(c);
                const auto [col, r, g, b, t] = rgba();
                entries.push_back({index, name, col, r, g, b, t});
            }
        }
    }
    std::unordered_map<std::int32_t, std::int32_t> by_colour;
    for (const Entry& e : entries)
        by_colour.emplace(e.mColour, e.mIndex);
    NDArray index(DType::Int32, {static_cast<std::size_t>(nv)});
    for (std::int32_t k = 0; k < nv; ++k) {
        const auto it = by_colour.find(colour[static_cast<std::size_t>(k)]);
        index.As<std::int32_t>()[k] = it == by_colour.end() ? -1 : it->second;
    }
    if (!entries.empty()) {
        NDArray ctab(DType::Int32, {entries.size(), 5});
        for (std::size_t k = 0; k < entries.size(); ++k) {
            ctab.As<std::int32_t>()[k * 5 + 0] = entries[k].mIndex;
            ctab.As<std::int32_t>()[k * 5 + 1] = entries[k].mR;
            ctab.As<std::int32_t>()[k * 5 + 2] = entries[k].mG;
            ctab.As<std::int32_t>()[k * 5 + 3] = entries[k].mB;
            ctab.As<std::int32_t>()[k * 5 + 4] = entries[k].mT;
        }
        rMesh.AddFieldData("freesurfer:annot_ctab", std::move(ctab));
        if (!lut_name.empty())
            rMesh.AddFieldData("freesurfer:annot_lut_name", fs_bytes(lut_name));
    }
    for (const Entry& e : entries) {
        std::vector<std::int64_t> ids;
        for (std::int32_t k = 0; k < nv; ++k)
            if (index.As<std::int32_t>()[k] == e.mIndex)
                ids.push_back(k);
        NDArray arr(DType::Int64, {ids.size()});
        std::copy(ids.begin(), ids.end(), arr.As<std::int64_t>());
        rMesh.AddRegion(Region(e.mName, RegionKind::Point, -1, e.mIndex, std::move(arr)));
    }
    rMesh.AddPointData("freesurfer:annot", std::move(index));
}

}  // namespace

Mesh read_freesurfer(const std::string& rPath, const FreesurferReadOptions& rOptions) {
    FsCursor c = fs_open(rPath, "surface");
    const std::uint32_t magic = c.Magic();
    if (magic == 0xFFFFFFu || magic == 0xFFFFFDu)
        throw ReadError("meshio++: freesurfer: '" + rPath +
                        "' is a quad surface; meshio++ reads triangle surfaces");
    if (magic != 0xFFFFFEu)
        throw ReadError("meshio++: freesurfer: '" + rPath + "' is not a FreeSurfer surface");
    const std::size_t end = c.mData.find("\n\n", c.mAt);
    if (end == std::string::npos)
        throw ReadError("meshio++: freesurfer: '" + rPath + "' has no creator line");
    const std::string created = c.mData.substr(c.mAt, end - c.mAt);
    c.mAt = end + 2;
    const std::int32_t nv = c.I32(), nf = c.I32();
    const std::size_t limit = c.mData.size();
    const std::size_t np = detail::checked_count(nv, limit / 12, "freesurfer", "vertex");
    const std::size_t nc = detail::checked_count(nf, limit / 12, "freesurfer", "face");
    NDArray pts(DType::Float64, {np, 3});
    for (std::size_t k = 0; k < np * 3; ++k)
        pts.As<double>()[k] = static_cast<double>(c.F32());
    NDArray tri(DType::Int64, {nc, 3});
    for (std::size_t k = 0; k < nc * 3; ++k) {
        const std::int32_t v = c.I32();
        if (v < 0 || static_cast<std::size_t>(v) >= np)
            throw ReadError("meshio++: freesurfer: a face names vertex " + std::to_string(v));
        tri.As<std::int64_t>()[k] = v;
    }
    Mesh mesh;
    mesh.AssignPoints(std::move(pts));
    if (nc > 0)
        mesh.AddCellBlock("triangle", std::move(tri));
    mesh.AddFieldData("freesurfer:created_by", fs_bytes(created));
    if (c.mAt < c.mData.size())
        mesh.AddFieldData("freesurfer:tail", fs_bytes(std::string_view(c.mData).substr(c.mAt)));
    for (const std::string& curv : rOptions.mCurv)
        fs_add_curv(mesh, curv);
    if (!rOptions.mAnnot.empty())
        fs_add_annot(mesh, rOptions.mAnnot);
    return mesh;
}

Mesh read_freesurfer(const std::string& rPath) {
    return read_freesurfer(rPath, FreesurferReadOptions{});
}

void write_freesurfer(const std::string& rPath, const Mesh& rMesh) {
    if (rMesh.NumCellBlocks() != 1 || std::string(rMesh.Cells(0).Type()) != "triangle")
        throw WriteError("meshio++: freesurfer: a FreeSurfer surface is one triangle block");
    const auto cb = rMesh.Cells(0);
    std::string out = "\xFF\xFF\xFE";
    std::string created = "created by meshio++";
    if (rMesh.HasFieldData("freesurfer:created_by")) {
        const NDArray& t = rMesh.FieldData("freesurfer:created_by");
        created.assign(reinterpret_cast<const char*>(t.Data()), t.Size());
    }
    out += created + "\n\n";
    const auto put = [&](std::uint32_t u) {
        if constexpr (std::endian::native == std::endian::little)
            u = detail::bswap32(u);
        out.append(reinterpret_cast<const char*>(&u), 4);
    };
    const std::size_t np = rMesh.NumPoints(), pd = rMesh.PointDim();
    put(static_cast<std::uint32_t>(np));
    put(static_cast<std::uint32_t>(cb.NumCells()));
    for (std::size_t i = 0; i < np; ++i)
        for (std::size_t c = 0; c < 3; ++c)
            put(std::bit_cast<std::uint32_t>(static_cast<float>(
                c < pd ? detail::read_double(rMesh.Points(), i * pd + c) : 0.0)));
    for (std::size_t k = 0; k < cb.NumCells() * 3; ++k)
        put(static_cast<std::uint32_t>(detail::read_int(cb.Conn(), k)));
    if (rMesh.HasFieldData("freesurfer:tail")) {
        const NDArray& t = rMesh.FieldData("freesurfer:tail");
        out.append(reinterpret_cast<const char*>(t.Data()), t.Size());
    }
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("meshio++: freesurfer: could not open file for writing: " + rPath);
    os.write(out.data(), static_cast<std::streamsize>(out.size()));
    if (!os)
        throw WriteError("meshio++: freesurfer: failed writing " + rPath);
}

namespace {

void fs_put_be32(std::string& rOut, std::uint32_t U) {
    if constexpr (std::endian::native == std::endian::little)
        U = detail::bswap32(U);
    rOut.append(reinterpret_cast<const char*>(&U), 4);
}

void fs_put_string(std::string& rOut, std::string_view Text) {
    fs_put_be32(rOut, static_cast<std::uint32_t>(Text.size() + 1));
    rOut.append(Text.data(), Text.size());
    rOut.push_back('\0');
}

void fs_write_all(const std::string& rPath, const std::string& rOut) {
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("meshio++: freesurfer: could not open file for writing: " + rPath);
    os.write(rOut.data(), static_cast<std::streamsize>(rOut.size()));
    if (!os)
        throw WriteError("meshio++: freesurfer: failed writing " + rPath);
}

}  // namespace

void write_freesurfer_curv(const std::string& rPath, const Mesh& rMesh,
                           const std::string& rArrayName) {
    if (!rMesh.HasPointData(rArrayName))
        throw WriteError("meshio++: freesurfer: point_data has no array '" + rArrayName + "'");
    const NDArray& arr = rMesh.PointData(rArrayName);
    const std::size_t np = rMesh.NumPoints();
    if (arr.Size() != np)
        throw WriteError("meshio++: freesurfer: curv array '" + rArrayName + "' has " +
                         std::to_string(arr.Size()) + " values, expected " + std::to_string(np));
    std::size_t nf = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        if (std::string(rMesh.Cells(b).Type()) == "triangle")
            nf += rMesh.Cells(b).NumCells();
    }
    std::string out = "\xFF\xFF\xFF";
    fs_put_be32(out, static_cast<std::uint32_t>(np));
    fs_put_be32(out, static_cast<std::uint32_t>(nf));
    fs_put_be32(out, 1u);
    for (std::size_t i = 0; i < np; ++i)
        fs_put_be32(out, std::bit_cast<std::uint32_t>(
                             static_cast<float>(detail::read_double(arr, i))));
    fs_write_all(rPath, out);
}

void write_freesurfer_annot(const std::string& rPath, const Mesh& rMesh,
                            const std::string& rArrayName) {
    if (!rMesh.HasPointData(rArrayName))
        throw WriteError("meshio++: freesurfer: point_data has no array '" + rArrayName + "'");
    const NDArray& labels_arr = rMesh.PointData(rArrayName);
    const std::size_t np = rMesh.NumPoints();
    if (labels_arr.Size() != np)
        throw WriteError("meshio++: freesurfer: annot array '" + rArrayName + "' has " +
                         std::to_string(labels_arr.Size()) + " values, expected " +
                         std::to_string(np));

    struct AnnotEntry {
        std::int32_t mIndex;
        std::string mName;
        std::int32_t mR;
        std::int32_t mG;
        std::int32_t mB;
        std::int32_t mT;
    };

    // Map point region tag -> name for lookup.
    std::unordered_map<std::int32_t, std::string> region_names;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const Region& r = rMesh.Region(i);
        if (r.mKind == RegionKind::Point && r.mTag >= 0)
            region_names.emplace(static_cast<std::int32_t>(r.mTag), r.mName);
    }

    std::vector<AnnotEntry> entries;
    std::unordered_map<std::int32_t, std::int32_t> id_to_colour;

    if (rMesh.HasFieldData("freesurfer:annot_ctab")) {
        const NDArray& ctab = rMesh.FieldData("freesurfer:annot_ctab");
        if (ctab.Shape().size() == 2 && ctab.Shape()[1] == 5) {
            const std::size_t n_entries = ctab.Shape()[0];
            for (std::size_t k = 0; k < n_entries; ++k) {
                const auto id = static_cast<std::int32_t>(detail::read_int(ctab, k * 5 + 0));
                const auto r = static_cast<std::int32_t>(detail::read_int(ctab, k * 5 + 1));
                const auto g = static_cast<std::int32_t>(detail::read_int(ctab, k * 5 + 2));
                const auto b = static_cast<std::int32_t>(detail::read_int(ctab, k * 5 + 3));
                const auto t = static_cast<std::int32_t>(detail::read_int(ctab, k * 5 + 4));
                const auto it = region_names.find(id);
                std::string name =
                    it != region_names.end() ? it->second : ("region_" + std::to_string(id));
                entries.push_back({id, std::move(name), r, g, b, t});
                id_to_colour.emplace(id, r + g * 256 + b * 65536);
            }
        }
    }

    if (entries.empty()) {
        std::set<std::int32_t> ids;
        for (std::size_t i = 0; i < np; ++i) {
            const auto id = static_cast<std::int32_t>(detail::read_int(labels_arr, i));
            if (id >= 0)
                ids.insert(id);
        }
        std::size_t seq = 0;
        for (std::int32_t id : ids) {
            const auto r = static_cast<std::int32_t>((seq * 53u + 37u) & 0xFFu);
            const auto g = static_cast<std::int32_t>((seq * 97u + 113u) & 0xFFu);
            const auto b = static_cast<std::int32_t>((seq * 193u + 61u) & 0xFFu);
            ++seq;
            const auto it = region_names.find(id);
            std::string name =
                it != region_names.end() ? it->second : ("region_" + std::to_string(id));
            entries.push_back({id, std::move(name), r, g, b, 0});
            id_to_colour.emplace(id, r + g * 256 + b * 65536);
        }
    }

    std::string lut_name = "meshio++";
    if (rMesh.HasFieldData("freesurfer:annot_lut_name")) {
        const NDArray& lut = rMesh.FieldData("freesurfer:annot_lut_name");
        if (lut.Size() > 0)
            lut_name.assign(reinterpret_cast<const char*>(lut.Data()), lut.Size());
    }

    std::string out;
    fs_put_be32(out, static_cast<std::uint32_t>(np));
    for (std::size_t i = 0; i < np; ++i) {
        const auto id = static_cast<std::int32_t>(detail::read_int(labels_arr, i));
        const auto it = id_to_colour.find(id);
        const std::int32_t colour = it == id_to_colour.end() ? 0 : it->second;
        fs_put_be32(out, static_cast<std::uint32_t>(i));
        fs_put_be32(out, static_cast<std::uint32_t>(colour));
    }

    fs_put_be32(out, 1u);
    fs_put_be32(out, static_cast<std::uint32_t>(-2));
    std::int32_t max_id = 0;
    for (const AnnotEntry& e : entries)
        if (e.mIndex > max_id)
            max_id = e.mIndex;
    fs_put_be32(out, static_cast<std::uint32_t>(max_id + 1));
    fs_put_string(out, lut_name);
    fs_put_be32(out, static_cast<std::uint32_t>(entries.size()));
    for (const AnnotEntry& e : entries) {
        fs_put_be32(out, static_cast<std::uint32_t>(e.mIndex));
        fs_put_string(out, e.mName);
        fs_put_be32(out, static_cast<std::uint32_t>(e.mR));
        fs_put_be32(out, static_cast<std::uint32_t>(e.mG));
        fs_put_be32(out, static_cast<std::uint32_t>(e.mB));
        fs_put_be32(out, static_cast<std::uint32_t>(e.mT));
    }

    fs_write_all(rPath, out);
}

}  // namespace meshioplusplus
