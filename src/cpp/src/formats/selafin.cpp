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
// TELEMAC Selafin results. See formats/selafin.hpp.

// System includes
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <exception>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/formats/selafin.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/fortran_records.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/units.hpp"
#include "../detail/open_source.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

constexpr const char* kSlfUnitPrefix = "selafin:unit:";

struct SlfRecords {
    std::string mBytes;
    std::vector<detail::FortranRecord> mRecords;
    std::size_t mAt = 0;

    std::string_view Next(const char* pWhat) {
        if (mAt >= mRecords.size())
            throw ReadError(std::string("meshio++: selafin: the file ends before its ") + pWhat);
        const auto& r = mRecords[mAt++];
        return std::string_view(mBytes.data() + r.mOffset, r.mSize);
    }
};

std::int32_t slf_i32(std::string_view Rec, std::size_t K) {
    std::uint32_t u = 0;
    std::memcpy(&u, Rec.data() + K * 4, 4);
    if constexpr (std::endian::native == std::endian::little)
        u = detail::bswap32(u);
    return static_cast<std::int32_t>(u);
}

double slf_real(std::string_view Rec, std::size_t K, std::size_t W) {
    if (W == 4) {
        std::uint32_t u = 0;
        std::memcpy(&u, Rec.data() + K * 4, 4);
        if constexpr (std::endian::native == std::endian::little)
            u = detail::bswap32(u);
        return static_cast<double>(std::bit_cast<float>(u));
    }
    std::uint64_t u = 0;
    std::memcpy(&u, Rec.data() + K * 8, 8);
    if constexpr (std::endian::native == std::endian::little)
        u = detail::bswap64(u);
    return std::bit_cast<double>(u);
}

std::string slf_trim(std::string_view Text) {
    std::size_t e = Text.size();
    while (e > 0 && (Text[e - 1] == ' ' || Text[e - 1] == '\0'))
        --e;
    std::size_t b = 0;
    while (b < e && Text[b] == ' ')
        ++b;
    return std::string(Text.substr(b, e - b));
}

NDArray slf_bytes(const std::string& rText) {
    NDArray out(DType::UInt8, {rText.size()});
    if (!rText.empty())
        std::memcpy(out.Data(), rText.data(), rText.size());
    return out;
}

struct SlfHeader {
    std::string mTitle;
    std::vector<std::string> mNames, mUnits;
    std::int64_t mNplan = 0;
    std::size_t mNelem = 0, mNpoin = 0, mNdp = 0, mW = 4;
    std::vector<std::int64_t> mIkle;
    std::vector<std::int32_t> mIpobo;
    std::vector<double> mX, mY;
    std::size_t mFirstStep = 0;  ///< record index of the first step's time
    std::vector<double> mTimes;
};

SlfRecords slf_load(const std::string& rPath) {
    const detail::FileSource source =
        detail::open_source(rPath, "meshio++: selafin: could not open file: " + rPath);
    SlfRecords s;
    s.mBytes.assign(source.View());
    const detail::FortranRecordLayout layout{4, true};
    s.mRecords = detail::fortran_records(s.mBytes.data(), s.mBytes.size(), layout, "selafin",
                                         /*Lenient=*/true);
    return s;
}

SlfHeader slf_header(SlfRecords& rS) {
    SlfHeader h;
    const std::string_view title = rS.Next("title");
    if (title.size() != 80)
        throw ReadError(
            "meshio++: selafin: the title record is not 80 characters (not a Selafin "
            "file, or not big-endian)");
    h.mTitle = slf_trim(title);
    const std::string_view nbv = rS.Next("variable counts");
    if (nbv.size() != 8)
        throw ReadError("meshio++: selafin: the NBV1 NBV2 record is malformed");
    const std::size_t nvar = detail::checked_count(slf_i32(nbv, 0) + std::int64_t{slf_i32(nbv, 1)},
                                                   rS.mRecords.size(), "selafin", "variable");
    for (std::size_t v = 0; v < nvar; ++v) {
        const std::string_view rec = rS.Next("variable name");
        if (rec.size() != 32)
            throw ReadError("meshio++: selafin: a variable record is not 32 characters");
        h.mNames.push_back(slf_trim(rec.substr(0, 16)));
        h.mUnits.push_back(slf_trim(rec.substr(16, 16)));
    }
    const std::string_view iparam = rS.Next("IPARAM");
    if (iparam.size() != 40)
        throw ReadError("meshio++: selafin: IPARAM is not ten integers");
    // The origin of the mesh, whole metres the X and Y records leave out.
    const double origin_x = slf_i32(iparam, 2), origin_y = slf_i32(iparam, 3);
    h.mNplan = slf_i32(iparam, 6);
    if (slf_i32(iparam, 9) == 1)
        rS.Next("date");
    const std::string_view counts = rS.Next("NELEM NPOIN NDP");
    if (counts.size() != 16)
        throw ReadError("meshio++: selafin: the NELEM NPOIN NDP 1 record is malformed");
    const std::size_t limit = rS.mBytes.size();
    h.mNelem = detail::checked_count(slf_i32(counts, 0), limit, "selafin", "element");
    h.mNpoin = detail::checked_count(slf_i32(counts, 1), limit, "selafin", "point");
    h.mNdp = detail::checked_count(slf_i32(counts, 2), 64, "selafin", "node-per-element");
    const std::string_view ikle = rS.Next("IKLE");
    if (ikle.size() != h.mNelem * h.mNdp * 4)
        throw ReadError("meshio++: selafin: IKLE does not hold NELEM * NDP integers");
    h.mIkle.resize(h.mNelem * h.mNdp);
    for (std::size_t k = 0; k < h.mIkle.size(); ++k) {
        const std::int64_t v = slf_i32(ikle, k);
        if (v < 1 || static_cast<std::size_t>(v) > h.mNpoin)
            throw ReadError("meshio++: selafin: IKLE names point " + std::to_string(v));
        h.mIkle[k] = v - 1;
    }
    const std::string_view ipobo = rS.Next("IPOBO");
    if (ipobo.size() != h.mNpoin * 4)
        throw ReadError("meshio++: selafin: IPOBO does not hold NPOIN integers");
    h.mIpobo.resize(h.mNpoin);
    for (std::size_t k = 0; k < h.mNpoin; ++k)
        h.mIpobo[k] = slf_i32(ipobo, k);
    const std::string_view x = rS.Next("X");
    if (h.mNpoin > 0 && x.size() == h.mNpoin * 8)
        h.mW = 8;
    else if (x.size() != h.mNpoin * 4)
        throw ReadError("meshio++: selafin: X does not hold NPOIN reals");
    const std::string_view y = rS.Next("Y");
    if (y.size() != x.size())
        throw ReadError("meshio++: selafin: Y does not match X");
    h.mX.resize(h.mNpoin);
    h.mY.resize(h.mNpoin);
    for (std::size_t k = 0; k < h.mNpoin; ++k) {
        h.mX[k] = slf_real(x, k, h.mW) + origin_x;
        h.mY[k] = slf_real(y, k, h.mW) + origin_y;
    }
    h.mFirstStep = rS.mAt;
    // Every complete step: a time record and one record per variable.
    for (std::size_t r = rS.mAt; r < rS.mRecords.size(); r += 1 + nvar) {
        if (rS.mRecords[r].mSize != h.mW)
            break;
        bool complete = true;
        for (std::size_t v = 0; v < nvar && complete; ++v)
            complete =
                r + 1 + v < rS.mRecords.size() && rS.mRecords[r + 1 + v].mSize == h.mNpoin * h.mW;
        if (!complete)
            break;
        h.mTimes.push_back(
            slf_real(std::string_view(rS.mBytes.data() + rS.mRecords[r].mOffset, h.mW), 0, h.mW));
    }
    return h;
}

}  // namespace

Mesh read_selafin(const std::string& rPath, const ReadOptions& rOptions) {
    SlfRecords s = slf_load(rPath);
    const SlfHeader h = slf_header(s);
    const std::size_t step = rOptions.ResolveTimeStep(h.mTimes.size());
    NDArray pts(DType::Float64, {h.mNpoin, 3});
    for (std::size_t k = 0; k < h.mNpoin; ++k) {
        pts.As<double>()[k * 3] = h.mX[k];
        pts.As<double>()[k * 3 + 1] = h.mY[k];
        pts.As<double>()[k * 3 + 2] = 0.0;
    }
    std::string type;
    if (h.mNdp == 3)
        type = "triangle";
    else if (h.mNdp == 4)
        type = h.mNplan > 1 ? "tetra" : "quad";
    else if (h.mNdp == 6)
        type = "wedge";
    else
        throw ReadError("meshio++: selafin: elements of " + std::to_string(h.mNdp) +
                        " nodes are not a TELEMAC element");
    std::vector<NDArray> values;
    if (!h.mTimes.empty()) {
        const std::size_t base = h.mFirstStep + step * (1 + h.mNames.size()) + 1;
        for (std::size_t v = 0; v < h.mNames.size(); ++v) {
            const auto& r = s.mRecords[base + v];
            const std::string_view rec(s.mBytes.data() + r.mOffset, r.mSize);
            NDArray a(DType::Float64, {h.mNpoin});
            for (std::size_t k = 0; k < h.mNpoin; ++k)
                a.As<double>()[k] = slf_real(rec, k, h.mW);
            values.push_back(std::move(a));
        }
        // TELEMAC-3D keeps the plane elevations as its first variable.
        if (h.mNplan > 1) {
            const auto z = std::find_if(h.mNames.begin(), h.mNames.end(), [](const auto& r_name) {
                return r_name.starts_with("ELEVATION Z") || r_name.starts_with("COTE Z");
            });
            if (z == h.mNames.end())
                log::warn(
                    "selafin: the 3-D file holds no 'ELEVATION Z' variable; the points of its {} "
                    "planes all have z = 0.",
                    h.mNplan);
            else
                for (std::size_t k = 0; k < h.mNpoin; ++k)
                    pts.As<double>()[k * 3 + 2] =
                        values[static_cast<std::size_t>(z - h.mNames.begin())].As<double>()[k];
        }
    }
    Mesh mesh;
    mesh.AssignPoints(std::move(pts));
    if (h.mNelem > 0) {
        NDArray conn(DType::Int64, {h.mNelem, h.mNdp});
        std::copy(h.mIkle.begin(), h.mIkle.end(), conn.As<std::int64_t>());
        mesh.AddCellBlock(type, std::move(conn));
    }
    mesh.AddFieldData("selafin:title", slf_bytes(h.mTitle));
    if (!h.mTimes.empty()) {
        NDArray t(DType::Float64, {1});
        t.As<double>()[0] = h.mTimes[step];
        mesh.AddFieldData("meshio:time", std::move(t));
    }
    if (!rOptions.WantsAnyData())
        return mesh;
    for (std::size_t v = 0; v < values.size(); ++v) {
        if (!rOptions.WantsArray(h.mNames[v]))
            continue;
        mesh.AddPointData(h.mNames[v], std::move(values[v]));
        mesh.AddFieldData(kSlfUnitPrefix + h.mNames[v], slf_bytes(h.mUnits[v]));
        // The unit, when it names one, as the shared meshio:unit:<array> too
        // (roadmap 9.10.1), so convert_units sees it.
        FieldUnit unit;
        if (field_unit_from_text(h.mUnits[v], unit))
            set_field_unit(mesh, h.mNames[v], unit);
    }
    if (rOptions.WantsArray("selafin:ipobo")) {
        NDArray ipobo(DType::Int32, {h.mNpoin});
        std::copy(h.mIpobo.begin(), h.mIpobo.end(), ipobo.As<std::int32_t>());
        mesh.AddPointData("selafin:ipobo", std::move(ipobo));
    }
    return mesh;
}

MeshMetadata read_selafin_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    MeshMetadata meta = metadata_from_mesh(read_selafin(rPath, rOptions));
    meta.mFellBackToFullRead = true;
    SlfRecords s = slf_load(rPath);
    meta.mTimeValues = slf_header(s).mTimes;
    return meta;
}

namespace {

std::string slf_padded(const std::string& rText, std::size_t Width) {
    std::string out = rText.substr(0, Width);
    out.resize(Width, ' ');
    return out;
}

void slf_encode_header(std::string& rOut, const Mesh& rMesh, std::vector<std::string>& rNames,
                       std::size_t& rNpoin) {
    if (rMesh.NumCellBlocks() != 1 || (std::string(rMesh.Cells(0).Type()) != "triangle" &&
                                       std::string(rMesh.Cells(0).Type()) != "quad"))
        throw WriteError(
            "meshio++: selafin: the writer takes one triangle or quad block (a 2-D "
            "TELEMAC mesh)");
    const auto cb = rMesh.Cells(0);
    rNpoin = rMesh.NumPoints();
    const std::size_t nelem = cb.NumCells(), ndp = cb.NodesPerCell();
    rNames.clear();
    for (const std::string& name : rMesh.PointDataNames()) {
        const NDArray& a = rMesh.PointData(name);
        if (name == "selafin:ipobo" || a.Size() != rNpoin ||
            !(a.Dtype() == DType::Float64 || a.Dtype() == DType::Float32))
            continue;
        rNames.push_back(name);
    }
    const detail::FortranRecordLayout layout{4, true};
    std::string rec;
    const auto flush = [&] {
        detail::fortran_append_record(rOut, rec.data(), rec.size(), layout);
        rec.clear();
    };
    std::string title = "meshio++";
    if (rMesh.HasFieldData("selafin:title")) {
        const NDArray& t = rMesh.FieldData("selafin:title");
        title.assign(reinterpret_cast<const char*>(t.Data()), t.Size());
    }
    rec = slf_padded(title, 72) + "SERAFIND";
    flush();
    detail::fortran_put_int32(rec, static_cast<std::int32_t>(rNames.size()), true);
    detail::fortran_put_int32(rec, 0, true);
    flush();
    for (const std::string& name : rNames) {
        std::string unit;
        const std::string key = kSlfUnitPrefix + name;
        FieldUnit declared;
        if (rMesh.HasFieldData(key)) {
            const NDArray& u = rMesh.FieldData(key);
            unit.assign(reinterpret_cast<const char*>(u.Data()), u.Size());
        } else if (get_field_unit(rMesh, name, declared)) {
            // No Selafin unit of its own: the shared meshio:unit:<array>, by name.
            unit = field_unit_name(declared);
        }
        rec = slf_padded(name, 16) + slf_padded(unit, 16);
        flush();
    }
    for (int k = 0; k < 10; ++k)
        detail::fortran_put_int32(rec, k == 0 ? 1 : 0, true);
    flush();
    for (const std::size_t v : {nelem, rNpoin, ndp, std::size_t{1}})
        detail::fortran_put_int32(rec, static_cast<std::int32_t>(v), true);
    flush();
    const detail::Int64View conn(cb.Conn());
    for (std::size_t k = 0; k < nelem * ndp; ++k)
        detail::fortran_put_int32(rec, static_cast<std::int32_t>(conn[k] + 1), true);
    flush();
    const NDArray* ipobo =
        rMesh.HasPointData("selafin:ipobo") ? &rMesh.PointData("selafin:ipobo") : nullptr;
    for (std::size_t k = 0; k < rNpoin; ++k)
        detail::fortran_put_int32(rec,
                                  ipobo && ipobo->Size() == rNpoin
                                      ? static_cast<std::int32_t>(detail::read_int(*ipobo, k))
                                      : 0,
                                  true);
    flush();
    const std::size_t pd = rMesh.PointDim();
    for (std::size_t c = 0; c < 2; ++c) {
        for (std::size_t k = 0; k < rNpoin; ++k)
            detail::fortran_put_float64(
                rec, c < pd ? detail::read_double(rMesh.Points(), k * pd + c) : 0.0, true);
        flush();
    }
}

void slf_encode_step(std::string& rOut, double Time, const Mesh& rMesh,
                     const std::vector<std::string>& rNames, std::size_t Npoin) {
    if (rMesh.NumPoints() != Npoin)
        throw WriteError(
            "meshio++: selafin: every step of a series must share the first step's "
            "point count");
    const detail::FortranRecordLayout layout{4, true};
    std::string rec;
    detail::fortran_put_float64(rec, Time, true);
    detail::fortran_append_record(rOut, rec.data(), rec.size(), layout);
    rec.clear();
    for (const std::string& name : rNames) {
        const bool has = rMesh.HasPointData(name) && rMesh.PointData(name).Size() == Npoin;
        const NDArray* p_arr = has ? &rMesh.PointData(name) : nullptr;
        for (std::size_t k = 0; k < Npoin; ++k)
            detail::fortran_put_float64(rec, p_arr ? detail::read_double(*p_arr, k) : 0.0, true);
        detail::fortran_append_record(rOut, rec.data(), rec.size(), layout);
        rec.clear();
    }
}

}  // namespace

void write_selafin(const std::string& rPath, const Mesh& rMesh) {
    const double time = rMesh.HasFieldData("meshio:time") && rMesh.FieldData("meshio:time").Size()
                            ? detail::read_double(rMesh.FieldData("meshio:time"), 0)
                            : 0.0;
    SelafinSeriesWriter writer(rPath);
    writer.Write(time, rMesh);
    writer.Close();
}

struct SelafinSeriesWriter::Impl {
    std::string mPath;
    // Classic-locale from construction (opened later in Write).
    decltype(detail::make_classic_ofstream()) mStream = detail::make_classic_ofstream();
    std::vector<std::string> mNames;
    std::size_t mNpoin = 0;
    std::size_t mSteps = 0;
    bool mClosed = false;
};

SelafinSeriesWriter::SelafinSeriesWriter(const std::string& rPath)
    : mImpl(std::make_unique<Impl>()) {
    mImpl->mPath = rPath;
}

SelafinSeriesWriter::~SelafinSeriesWriter() {
    try {
        Close();
    } catch (const std::exception& e) {
        // A destructor must not throw; an explicit Close() is how a caller learns of it.
        log::error("{}", e.what());
    }
}

SelafinSeriesWriter::SelafinSeriesWriter(SelafinSeriesWriter&&) noexcept = default;
SelafinSeriesWriter& SelafinSeriesWriter::operator=(SelafinSeriesWriter&&) noexcept = default;

void SelafinSeriesWriter::Write(double Time, const Mesh& rMesh) {
    if (mImpl->mClosed)
        throw WriteError("meshio++: selafin: cannot write to a closed SelafinSeriesWriter");
    std::string buf;
    if (mImpl->mSteps == 0) {
        slf_encode_header(buf, rMesh, mImpl->mNames, mImpl->mNpoin);
        mImpl->mStream = detail::make_classic_ofstream(mImpl->mPath, std::ios::binary);
        if (!mImpl->mStream)
            throw WriteError("meshio++: selafin: could not open file for writing: " + mImpl->mPath);
    }
    slf_encode_step(buf, Time, rMesh, mImpl->mNames, mImpl->mNpoin);
    mImpl->mStream.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    if (!mImpl->mStream)
        throw WriteError("meshio++: selafin: failed writing " + mImpl->mPath);
    ++mImpl->mSteps;
}

void SelafinSeriesWriter::Close() {
    if (!mImpl || mImpl->mClosed)
        return;
    mImpl->mClosed = true;
    if (mImpl->mStream.is_open()) {
        mImpl->mStream.close();
        if (!mImpl->mStream)
            throw WriteError("meshio++: selafin: failed writing " + mImpl->mPath);
    }
}

std::size_t SelafinSeriesWriter::NumSteps() const {
    return mImpl ? mImpl->mSteps : 0;
}

}  // namespace meshioplusplus
