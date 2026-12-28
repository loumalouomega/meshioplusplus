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
// ASPRS LAS point clouds. See formats/las.hpp.

// System includes
#include <algorithm>
#ifdef MESHIOPLUSPLUS_HAS_LAZ
#include <lazperf/readers.hpp>
#include <lazperf/writers.hpp>
#endif
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/formats/las.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/crs.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "../detail/little_endian.hpp"
#include "../detail/open_source.hpp"

namespace meshioplusplus {

namespace {

template <class T>
T las_get(std::string_view Data, std::size_t At) {
    if (At + sizeof(T) > Data.size())
        throw ReadError("meshio++: las: the file is truncated");
    std::array<unsigned char, sizeof(T)> b{};
    std::memcpy(b.data(), Data.data() + At, sizeof(T));
    if constexpr (std::endian::native == std::endian::big)
        std::reverse(b.begin(), b.end());
    T v;
    std::memcpy(&v, b.data(), sizeof(T));
    return v;
}

// The georeferencing VLRs (roadmap 9.10.2): `LASF_Projection` record 2112 holds
// OGC WKT, 34735 the GeoTIFF key directory of LAS <= 1.3.
constexpr std::string_view kLasProjectionUser = "LASF_Projection";

bool las_is_projection(std::string_view Vlrs, std::size_t At) {
    const std::string_view user = Vlrs.substr(At + 2, 16);
    return user.substr(0, std::min(user.find('\0'), user.size())) == kLasProjectionUser;
}

// The CRS the VLRs state: the WKT text of a 2112 record, else "EPSG:<code>"
// from a GeoTIFF ProjectedCSType (3072) or GeographicType (2048) key, else "".
std::string las_crs_from_vlrs(std::string_view Vlrs) {
    std::string epsg;
    for (std::size_t at = 0; at + 54 <= Vlrs.size();) {
        const std::size_t len = las_get<std::uint16_t>(Vlrs, at + 20);
        if (at + 54 + len > Vlrs.size())
            break;
        if (las_is_projection(Vlrs, at)) {
            const std::uint16_t id = las_get<std::uint16_t>(Vlrs, at + 18);
            const std::string_view body = Vlrs.substr(at + 54, len);
            if (id == 2112) {
                std::string wkt(body.substr(0, std::min(body.find('\0'), body.size())));
                if (!wkt.empty())
                    return wkt;
            } else if (id == 34735 && len >= 8) {
                const std::size_t nkeys = las_get<std::uint16_t>(body, 6);
                for (std::size_t k = 0; k < nkeys && 8 + 8 * k + 8 <= len; ++k) {
                    const std::size_t o = 8 + 8 * k;
                    const std::uint16_t key = las_get<std::uint16_t>(body, o);
                    const std::uint16_t where = las_get<std::uint16_t>(body, o + 2);
                    const std::uint16_t value = las_get<std::uint16_t>(body, o + 6);
                    if (where != 0 || value == 0 || value == 32767)
                        continue;
                    if (key == 3072 || (key == 2048 && epsg.empty()))
                        epsg = "EPSG:" + std::to_string(value);
                }
            }
        }
        at += 54 + len;
    }
    return epsg;
}

// OGC WKT CRS from a LAS 1.4 EVLR (60-byte header: reserved[2], user[16],
// record_id[2], len[8], description[32]) when none was in the standard VLRs.
std::string las_crs_from_evlrs(std::string_view Evlrs) {
    for (std::size_t at = 0; at + 60 <= Evlrs.size();) {
        const std::uint64_t len = las_get<std::uint64_t>(Evlrs, at + 20);
        if (len > Evlrs.size() - (at + 60))
            break;
        if (las_is_projection(Evlrs, at) && las_get<std::uint16_t>(Evlrs, at + 18) == 2112) {
            const std::string_view body = Evlrs.substr(at + 60, static_cast<std::size_t>(len));
            std::string wkt(body.substr(0, std::min(body.find('\0'), body.size())));
            if (!wkt.empty())
                return wkt;
        }
        at += 60U + static_cast<std::size_t>(len);
    }
    return {};
}

// The VLRs to write for a mesh whose CRS is @p rCrs: verbatim when they
// already state it, else without their projection records and, for a WKT
// CRS, with a 2112 record of it (an `EPSG:<code>` CRS is warned about: LAS 1.4
// point formats 6 to 10 take WKT only).
std::string las_vlrs_for_crs(const std::string& rVlrs, const std::string& rCrs) {
    if (rCrs.empty() || las_crs_from_vlrs(rVlrs) == rCrs)
        return rVlrs;
    std::string out;
    for (std::size_t at = 0; at + 54 <= rVlrs.size();) {
        const std::size_t len = las_get<std::uint16_t>(rVlrs, at + 20);
        if (!las_is_projection(rVlrs, at))
            out.append(rVlrs, at, 54 + len);
        at += 54 + len;
    }
    if (rCrs.find('[') == std::string::npos) {
        log::warn(
            "las: meshio:crs '{}' is not WKT, which LAS 1.4 point formats 6 to 10 "
            "require; it is not written (convert it to WKT first)",
            rCrs);
        return out;
    }
    std::string body = rCrs;
    body += '\0';
    if (body.size() > 65535)
        throw WriteError("meshio++: las: meshio:crs is longer than a VLR can hold");
    detail::append_le<std::uint16_t>(out, 0);  // reserved
    std::string user(kLasProjectionUser);
    user.resize(16, '\0');
    out += user;
    detail::append_le<std::uint16_t>(out, 2112);
    detail::append_le<std::uint16_t>(out, static_cast<std::uint16_t>(body.size()));
    std::string desc = "OGC WKT";
    desc.resize(32, '\0');
    out += desc;
    out += body;
    return out;
}

/// The standard record length of each point format.
constexpr std::array<std::size_t, 11> kLasRecord = {20, 28, 26, 34, 57, 63, 30, 36, 38, 59, 67};

/// One point-data field: its name, dtype and how to take it from a record.
struct LasField {
    const char* mName;
    DType mType;
    std::function<double(const char*)> mGet;
};

std::vector<LasField> las_fields(int Format) {
    const auto u8 = [](std::size_t Off) {
        return [Off](const char* p) {
            return static_cast<double>(static_cast<unsigned char>(p[Off]));
        };
    };
    const auto bits = [](std::size_t Off, int Shift, int Width) {
        return [=](const char* p) {
            return static_cast<double>((static_cast<unsigned char>(p[Off]) >> Shift) &
                                       ((1 << Width) - 1));
        };
    };
    const auto u16 = [](std::size_t Off) {
        return [Off](const char* p) {
            return static_cast<double>(las_get<std::uint16_t>(std::string_view(p, Off + 2), Off));
        };
    };
    std::vector<LasField> f;
    f.push_back({"intensity", DType::UInt16, u16(12)});
    const bool modern = Format >= 6;
    if (!modern) {
        f.push_back({"return_number", DType::UInt8, bits(14, 0, 3)});
        f.push_back({"number_of_returns", DType::UInt8, bits(14, 3, 3)});
        f.push_back({"scan_direction_flag", DType::UInt8, bits(14, 6, 1)});
        f.push_back({"edge_of_flight_line", DType::UInt8, bits(14, 7, 1)});
        f.push_back({"classification", DType::UInt8, bits(15, 0, 5)});
        f.push_back({"synthetic", DType::UInt8, bits(15, 5, 1)});
        f.push_back({"key_point", DType::UInt8, bits(15, 6, 1)});
        f.push_back({"withheld", DType::UInt8, bits(15, 7, 1)});
        f.push_back({"scan_angle_rank", DType::Int8, [](const char* p) {
                         return static_cast<double>(static_cast<std::int8_t>(p[16]));
                     }});
        f.push_back({"user_data", DType::UInt8, u8(17)});
        f.push_back({"point_source_id", DType::UInt16, u16(18)});
    } else {
        f.push_back({"return_number", DType::UInt8, bits(14, 0, 4)});
        f.push_back({"number_of_returns", DType::UInt8, bits(14, 4, 4)});
        f.push_back({"synthetic", DType::UInt8, bits(15, 0, 1)});
        f.push_back({"key_point", DType::UInt8, bits(15, 1, 1)});
        f.push_back({"withheld", DType::UInt8, bits(15, 2, 1)});
        f.push_back({"overlap", DType::UInt8, bits(15, 3, 1)});
        f.push_back({"scanner_channel", DType::UInt8, bits(15, 4, 2)});
        f.push_back({"scan_direction_flag", DType::UInt8, bits(15, 6, 1)});
        f.push_back({"edge_of_flight_line", DType::UInt8, bits(15, 7, 1)});
        f.push_back({"classification", DType::UInt8, u8(16)});
        f.push_back({"user_data", DType::UInt8, u8(17)});
        f.push_back({"scan_angle", DType::Int16, [](const char* p) {
                         return static_cast<double>(
                             las_get<std::int16_t>(std::string_view(p, 20), 18));
                     }});
        f.push_back({"point_source_id", DType::UInt16, u16(20)});
    }
    std::size_t gps = 0, rgb = 0, nir = 0;
    switch (Format) {
        case 1:
        case 4:
            gps = 20;
            break;
        case 2:
            rgb = 20;
            break;
        case 3:
        case 5:
            gps = 20;
            rgb = 28;
            break;
        case 6:
        case 9:
            gps = 22;
            break;
        case 7:
            gps = 22;
            rgb = 30;
            break;
        case 8:
        case 10:
            gps = 22;
            rgb = 30;
            nir = 36;
            break;
        default:
            break;
    }
    if (gps)
        f.push_back({"gps_time", DType::Float64, [gps](const char* p) {
                         return las_get<double>(std::string_view(p, gps + 8), gps);
                     }});
    if (rgb) {
        f.push_back({"red", DType::UInt16, u16(rgb)});
        f.push_back({"green", DType::UInt16, u16(rgb + 2)});
        f.push_back({"blue", DType::UInt16, u16(rgb + 4)});
    }
    if (nir)
        f.push_back({"nir", DType::UInt16, u16(nir)});
    return f;
}

NDArray las_bytes(std::string_view Text) {
    NDArray out(DType::UInt8, {Text.size()});
    if (!Text.empty())
        std::memcpy(out.Data(), Text.data(), Text.size());
    return out;
}

// A byte blob field-data entry as a string: read through the element accessor,
// because a backend may hold its uint8 arrays widened (NATIVE keeps int64).
std::string las_blob(const NDArray& rArray) {
    std::string out(rArray.Size(), '\0');
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = static_cast<char>(static_cast<unsigned char>(detail::read_int(rArray, i)));
    return out;
}

}  // namespace

Mesh read_las(const std::string& rPath, const ReadOptions& rOptions, const LasReadOptions& rLas) {
    const detail::FileSource source =
        detail::open_source(rPath, "meshio++: las: could not open file: " + rPath);
    const std::string_view d = source.View();
    if (d.size() < 227 || d.substr(0, 4) != "LASF")
        throw ReadError("meshio++: las: '" + rPath + "' is not a LAS file (no LASF signature)");
    const int major = static_cast<unsigned char>(d[24]), minor = static_cast<unsigned char>(d[25]);
    if (major != 1 || minor > 4)
        throw ReadError("meshio++: las: version " + std::to_string(major) + "." +
                        std::to_string(minor) + " is not read (1.0 to 1.4)");
    const std::size_t header = las_get<std::uint16_t>(d, 94);
    const std::size_t offset = las_get<std::uint32_t>(d, 96);
    const std::size_t nvlr = las_get<std::uint32_t>(d, 100);
    const int format = static_cast<unsigned char>(d[104]) & 0x3F;  // bits 6-7: LAZ compression
    const bool compressed = (static_cast<unsigned char>(d[104]) & 0xC0) != 0;
#ifndef MESHIOPLUSPLUS_HAS_LAZ
    if (compressed)
        throw Unsupported("meshio++: las: '" + rPath +
                          "' is LAZ-compressed; rebuild with -DMESHIOPLUSPLUS_WITH_LAZ=ON "
                          "(lazperf) or install meshioplusplus[laz]");
#endif
    if (format > 10)
        throw ReadError("meshio++: las: point format " + std::to_string(format) + " is not read");
    const std::size_t record = las_get<std::uint16_t>(d, 105);
    if (record < kLasRecord[static_cast<std::size_t>(format)])
        throw ReadError("meshio++: las: point record length " + std::to_string(record) +
                        " is shorter than format " + std::to_string(format) + " needs");
    std::uint64_t count = las_get<std::uint32_t>(d, 107);
    if (minor >= 4 && header >= 375 && count == 0)
        count = las_get<std::uint64_t>(d, 247);
    std::array<double, 3> scale{}, origin{};
    for (std::size_t c = 0; c < 3; ++c) {
        scale[c] = las_get<double>(d, 131 + 8 * c);
        origin[c] = las_get<double>(d, 155 + 8 * c);
    }
    if (header > d.size() || offset > d.size() || offset < header)
        throw ReadError("meshio++: las: the header size or point offset is out of range");
    std::string
        decompressed;  // NOLINT(bugprone-unused-local-non-trivial-variable): LAZ builds only
    const char* point_base = d.data() + offset;
    if (compressed) {
#ifdef MESHIOPLUSPLUS_HAS_LAZ
        try {
            lazperf::reader::named_file reader(rPath);
            count = reader.pointCount();
            decompressed.resize(static_cast<std::size_t>(count) * record);
            for (std::uint64_t i = 0; i < count; ++i)
                reader.readPoint(decompressed.data() + static_cast<std::size_t>(i) * record);
            point_base = decompressed.data();
        } catch (const std::exception& rEx) {
            throw ReadError("meshio++: laz: failed decoding '" + rPath + "': " + rEx.what());
        }
#endif
    } else if (count > (d.size() - offset) / record) {
        throw ReadError("meshio++: las: the header promises " + std::to_string(count) +
                        " points but the file holds " +
                        std::to_string((d.size() - offset) / record));
    }
    // The VLRs, verbatim.
    std::size_t at = header;
    for (std::size_t k = 0; k < nvlr; ++k) {
        if (at + 54 > offset)
            throw ReadError("meshio++: las: a VLR runs past the point data");
        at += 54U + las_get<std::uint16_t>(d, at + 20);
    }
    if (at > offset)
        throw ReadError("meshio++: las: the VLRs run past the point data");
    const std::string_view vlrs = d.substr(header, at - header);

    const std::size_t every = std::max<std::size_t>(rLas.mEvery, 1);
    const std::size_t n = static_cast<std::size_t>((count + every - 1) / every);
    NDArray pts(DType::Float64, {n, 3});
    const std::vector<LasField> fields = las_fields(format);
    std::vector<NDArray> values;
    std::vector<bool> wanted;
    for (const LasField& f : fields) {
        wanted.push_back(rOptions.WantsAnyData() && rOptions.WantsArray(f.mName));
        values.emplace_back(f.mType, std::vector<std::size_t>{wanted.back() ? n : 0});
    }
    for (std::size_t i = 0; i < n; ++i) {
        const char* p = point_base + i * every * record;
        for (std::size_t c = 0; c < 3; ++c)
            pts.As<double>()[i * 3 + c] =
                las_get<std::int32_t>(std::string_view(p, 12), 4 * c) * scale[c] + origin[c];
        for (std::size_t k = 0; k < fields.size(); ++k)
            if (wanted[k])
                detail::write_double(values[k], i, fields[k].mGet(p));
    }
    Mesh mesh;
    mesh.AssignPoints(std::move(pts));
    NDArray cells(DType::Int64, {n, 1});
    for (std::size_t i = 0; i < n; ++i)
        cells.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
    if (n > 0)
        mesh.AddCellBlock("vertex", std::move(cells));
    for (std::size_t k = 0; k < fields.size(); ++k)
        if (wanted[k])
            mesh.AddPointData(fields[k].mName, std::move(values[k]));
    NDArray s(DType::Float64, {3}), o(DType::Float64, {3}), v(DType::Int64, {2}),
        f(DType::Int64, {1});
    for (std::size_t c = 0; c < 3; ++c) {
        s.As<double>()[c] = scale[c];
        o.As<double>()[c] = origin[c];
    }
    v.As<std::int64_t>()[0] = major;
    v.As<std::int64_t>()[1] = minor;
    f.As<std::int64_t>()[0] = format;
    mesh.AddFieldData("las:scale", std::move(s));
    mesh.AddFieldData("las:offset", std::move(o));
    mesh.AddFieldData("las:version", std::move(v));
    mesh.AddFieldData("las:point_format", std::move(f));
    if (!vlrs.empty())
        mesh.AddFieldData("las:vlrs", las_bytes(vlrs));
    std::string_view evlrs;
    if (minor >= 4 && header >= 375) {
        const std::uint64_t evlr_off = las_get<std::uint64_t>(d, 235);
        const std::uint32_t nevlr = las_get<std::uint32_t>(d, 243);
        if (nevlr > 0) {
            if (evlr_off > d.size())
                throw ReadError("meshio++: las: extended VLR offset is past end of file");
            std::size_t eat = static_cast<std::size_t>(evlr_off);
            for (std::uint32_t k = 0; k < nevlr; ++k) {
                if (eat + 60 > d.size())
                    throw ReadError("meshio++: las: an extended VLR header runs past end of file");
                const std::uint64_t elen = las_get<std::uint64_t>(d, eat + 20);
                if (elen > d.size() - (eat + 60))
                    throw ReadError("meshio++: las: an extended VLR payload runs past end of file");
                eat += 60U + static_cast<std::size_t>(elen);
            }
            evlrs = d.substr(static_cast<std::size_t>(evlr_off),
                             eat - static_cast<std::size_t>(evlr_off));
            mesh.AddFieldData("las:evlrs", las_bytes(evlrs));
        }
    }
    std::string crs = las_crs_from_vlrs(vlrs);
    if (crs.empty() && !evlrs.empty())
        crs = las_crs_from_evlrs(evlrs);
    if (!crs.empty())
        detail::set_mesh_crs(mesh, crs);
    return mesh;
}

Mesh read_las(const std::string& rPath, const ReadOptions& rOptions) {
    return read_las(rPath, rOptions, LasReadOptions{});
}

void write_las(const std::string& rPath, const Mesh& rMesh) {
    const std::size_t n = rMesh.NumPoints(), pd = rMesh.PointDim();
    const auto has = [&](const char* pName) {
        return rMesh.HasPointData(pName) && rMesh.PointData(pName).Size() == n;
    };
    const bool rgb = has("red") && has("green") && has("blue");
    const int format = rgb ? (has("nir") ? 8 : 7) : 6;
    const std::size_t record = kLasRecord[static_cast<std::size_t>(format)];
    std::array<double, 3> scale = {0.001, 0.001, 0.001}, origin{}, lo{}, hi{};
    const auto coord = [&](std::size_t i, std::size_t c) {
        return c < pd ? detail::read_double(rMesh.Points(), i * pd + c) : 0.0;
    };
    for (std::size_t c = 0; c < 3; ++c) {
        lo[c] = n ? coord(0, c) : 0.0;
        hi[c] = lo[c];
        for (std::size_t i = 1; i < n; ++i) {
            lo[c] = std::min(lo[c], coord(i, c));
            hi[c] = std::max(hi[c], coord(i, c));
        }
        origin[c] = std::floor(lo[c]);
    }
    if (rMesh.HasFieldData("las:scale") && rMesh.FieldData("las:scale").Size() == 3)
        for (std::size_t c = 0; c < 3; ++c)
            scale[c] = detail::read_double(rMesh.FieldData("las:scale"), c);
    if (rMesh.HasFieldData("las:offset") && rMesh.FieldData("las:offset").Size() == 3)
        for (std::size_t c = 0; c < 3; ++c)
            origin[c] = detail::read_double(rMesh.FieldData("las:offset"), c);
    for (const double s : scale)
        if (!(s > 0.0) || !std::isfinite(s))
            throw WriteError("meshio++: las: las:scale must be three positive numbers");
    std::string vlrs;
    std::uint16_t encoding = 16;  // WKT, which point formats 6 to 10 require
    if (rMesh.HasFieldData("las:vlrs")) {
        vlrs = las_blob(rMesh.FieldData("las:vlrs"));
    }
    vlrs = las_vlrs_for_crs(vlrs, detail::mesh_crs(rMesh));
    std::size_t nvlr = 0;
    for (std::size_t at = 0; at + 54 <= vlrs.size(); ++nvlr)
        at += 54U + las_get<std::uint16_t>(vlrs, at + 20);
    const auto field = [&](const char* pName, double Default, std::size_t I) {
        return has(pName) ? detail::read_double(rMesh.PointData(pName), I) : Default;
    };
    std::array<std::uint64_t, 15> by_return{};
    std::string points;
    points.reserve(n * record);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t c = 0; c < 3; ++c) {
            const double q = std::round((coord(i, c) - origin[c]) / scale[c]);
            if (!(q >= std::numeric_limits<std::int32_t>::min() &&
                  q <= std::numeric_limits<std::int32_t>::max()))
                throw WriteError(
                    "meshio++: las: a coordinate does not fit the int32 grid of "
                    "las:scale and las:offset");
            detail::append_le(points, static_cast<std::int32_t>(q));
        }
        detail::append_le(points, static_cast<std::uint16_t>(field("intensity", 0, i)));
        const auto ret = static_cast<unsigned>(field("return_number", 1, i)) & 15u;
        const auto nret = static_cast<unsigned>(field("number_of_returns", 1, i)) & 15u;
        if (ret >= 1)
            ++by_return[ret - 1];
        points += static_cast<char>(ret | (nret << 4));
        const auto flag = [&](const char* pName, int Shift, unsigned Mask) {
            return (static_cast<unsigned>(field(pName, 0, i)) & Mask) << Shift;
        };
        points += static_cast<char>(
            flag("synthetic", 0, 1) | flag("key_point", 1, 1) | flag("withheld", 2, 1) |
            flag("overlap", 3, 1) | flag("scanner_channel", 4, 3) |
            flag("scan_direction_flag", 6, 1) | flag("edge_of_flight_line", 7, 1));
        points += static_cast<char>(static_cast<unsigned>(field("classification", 0, i)) & 255u);
        points += static_cast<char>(static_cast<unsigned>(field("user_data", 0, i)) & 255u);
        const double angle = has("scan_angle") ? field("scan_angle", 0, i)
                                               : std::round(field("scan_angle_rank", 0, i) / 0.006);
        detail::append_le(points, static_cast<std::int16_t>(angle));
        detail::append_le(points, static_cast<std::uint16_t>(field("point_source_id", 0, i)));
        detail::append_le(points, field("gps_time", 0, i));
        if (format >= 7) {
            detail::append_le(points, static_cast<std::uint16_t>(field("red", 0, i)));
            detail::append_le(points, static_cast<std::uint16_t>(field("green", 0, i)));
            detail::append_le(points, static_cast<std::uint16_t>(field("blue", 0, i)));
        }
        if (format == 8)
            detail::append_le(points, static_cast<std::uint16_t>(field("nir", 0, i)));
    }
    std::string out = "LASF";
    detail::append_le<std::uint16_t>(out, 0);  // file source id
    detail::append_le<std::uint16_t>(out, encoding);
    out.append(16, '\0');  // GUID
    out += '\1';
    out += '\4';
    std::string ident = "meshio++";
    ident.resize(32, '\0');
    out += ident;                    // system identifier
    out += ident;                    // generating software
    detail::append_le<std::uint16_t>(out, 0);  // creation day
    detail::append_le<std::uint16_t>(out, 0);  // creation year
    detail::append_le<std::uint16_t>(out, 375);
    detail::append_le<std::uint32_t>(out, static_cast<std::uint32_t>(375 + vlrs.size()));
    detail::append_le<std::uint32_t>(out, static_cast<std::uint32_t>(nvlr));
    out += static_cast<char>(format);
    detail::append_le<std::uint16_t>(out, static_cast<std::uint16_t>(record));
    detail::append_le<std::uint32_t>(out, 0);  // legacy count: 0 for formats 6 to 10
    for (int k = 0; k < 5; ++k)
        detail::append_le<std::uint32_t>(out, 0);
    for (const double s : scale)
        detail::append_le(out, s);
    for (const double o : origin)
        detail::append_le(out, o);
    for (std::size_t c = 0; c < 3; ++c) {
        detail::append_le(out, hi[c]);
        detail::append_le(out, lo[c]);
    }
    std::string evlrs;
    std::uint32_t nevlr = 0;
    if (rMesh.HasFieldData("las:evlrs")) {
        evlrs = las_blob(rMesh.FieldData("las:evlrs"));
        std::size_t eat = 0;
        while (eat + 60 <= evlrs.size()) {
            const std::uint64_t elen = las_get<std::uint64_t>(evlrs, eat + 20);
            if (elen > evlrs.size() - (eat + 60))
                throw WriteError("meshio++: las: las:evlrs contains a truncated extended VLR");
            eat += 60U + static_cast<std::size_t>(elen);
            ++nevlr;
        }
        evlrs.resize(eat);
    }
    const std::uint64_t evlr_off =
        nevlr > 0 ? static_cast<std::uint64_t>(375 + vlrs.size() + points.size()) : 0;
    detail::append_le<std::uint64_t>(out, 0);         // waveform data
    detail::append_le<std::uint64_t>(out, evlr_off);  // first EVLR
    detail::append_le<std::uint32_t>(out, nevlr);     // EVLR count
    detail::append_le<std::uint64_t>(out, n);
    for (const std::uint64_t c : by_return)
        detail::append_le(out, c);
    out += vlrs;
    out += points;
    out += evlrs;
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("meshio++: las: could not open file for writing: " + rPath);
    os.write(out.data(), static_cast<std::streamsize>(out.size()));
    if (!os)
        throw WriteError("meshio++: las: failed writing " + rPath);
}

void write_laz(const std::string& rPath, const Mesh& rMesh) {
#ifdef MESHIOPLUSPLUS_HAS_LAZ
    // Encode uncompressed LAS 1.4 bytes first, then compress through lazperf.
    const std::string tmp = rPath + ".tmp.las";
    write_las(tmp, rMesh);
    try {
        const detail::FileSource src =
            detail::open_source(tmp, "meshio++: laz: could not reopen temp LAS: " + tmp);
        const std::string_view d = src.View();
        const int format = static_cast<unsigned char>(d[104]) & 0x3F;
        const std::size_t record = las_get<std::uint16_t>(d, 105);
        const std::size_t offset = las_get<std::uint32_t>(d, 96);
        const std::uint64_t count = las_get<std::uint64_t>(d, 247);
        lazperf::writer::named_file::config cfg;
        cfg.scale = {las_get<double>(d, 131), las_get<double>(d, 139), las_get<double>(d, 147)};
        cfg.offset = {las_get<double>(d, 155), las_get<double>(d, 163), las_get<double>(d, 171)};
        cfg.pdrf = format;
        lazperf::writer::named_file writer(rPath, cfg);
        for (std::uint64_t i = 0; i < count; ++i)
            writer.writePoint(d.data() + offset + static_cast<std::size_t>(i) * record);
        writer.close();
        std::remove(tmp.c_str());
    } catch (const std::exception& rEx) {
        std::remove(tmp.c_str());
        throw WriteError("meshio++: laz: failed encoding '" + rPath + "': " + rEx.what());
    }
#else
    (void)rPath;
    (void)rMesh;
    throw Unsupported(
        "meshio++: laz: writing LAZ requires lazperf (-DMESHIOPLUSPLUS_WITH_LAZ=ON) "
        "or meshioplusplus[laz]");
#endif
}

}  // namespace meshioplusplus
