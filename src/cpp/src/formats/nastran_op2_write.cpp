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
// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <numbers>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/nastran_op2.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/file_source.hpp"
#include "meshioplusplus/detail/fortran_records.hpp"
#include "meshioplusplus/detail/nastran_model.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "../detail/nastran_write_common.hpp"
#include "../detail/text_utils.hpp"
#include "../detail/thread_annotations.hpp"
#include "../detail/typed_view.hpp"
#include "nastran_op2_internal.hpp"

namespace meshioplusplus::detail::op2_detail {

constexpr detail::FortranRecordLayout kOp2wLayout{4, false};
constexpr const char* kOp2wVersion = "XXXXXXXX";
constexpr const char* kOp2wTapeId = "NASTRAN FORT TAPE ID CODE - ";

[[noreturn]] void op2w_fail(const std::string& rMessage) {
    throw WriteError(std::string(kOp2Who) + ": " + rMessage);
}

/// A double as the file's single precision, rounded like numpy's cast (an
/// overflow is an infinity).
float op2w_float(double V) {
    if (std::isnan(V))
        return std::numeric_limits<float>::quiet_NaN();
    if (std::fabs(V) >= 3.4028235677973366e38)
        return V < 0 ? -std::numeric_limits<float>::infinity()
                     : std::numeric_limits<float>::infinity();
    return static_cast<float>(V);
}

void op2w_i32(std::string& rBuf, std::int64_t V) {
    detail::fortran_put_int32(rBuf, static_cast<std::int32_t>(V), false);
}

void op2w_f32(std::string& rBuf, double V) {
    detail::fortran_put_float32(rBuf, op2w_float(V), false);
}

/// A row of @p Size words, filled by index.

void op2w_marker(std::string& rOut, std::int32_t V) {
    std::string payload;
    detail::fortran_put_int32(payload, V, false);
    detail::fortran_append_record(rOut, payload.data(), payload.size(), kOp2wLayout);
}

void op2w_record(std::string& rOut, const std::string& rPayload) {
    op2w_marker(rOut, static_cast<std::int32_t>(rPayload.size() / 4));
    detail::fortran_append_record(rOut, rPayload.data(), rPayload.size(), kOp2wLayout);
}

std::string op2w_text(const std::string& rText) {
    std::string t = rText.substr(0, 8);
    t.resize(8, ' ');
    return t;
}

std::string op2w_key(std::int32_t K1, std::int32_t K2, std::int32_t K3) {
    std::string key;
    op2w_i32(key, K1);
    op2w_i32(key, K2);
    op2w_i32(key, K3);
    return key;
}

/// A named table: its name, the 7-word header, then every record behind a marker
/// triple, and the closing triple and 0.
std::string op2w_table(const std::string& rName, const std::vector<std::string>& rRecords) {
    std::string out;
    op2w_record(out, op2w_text(rName));
    op2w_marker(out, -1);
    std::string head;
    op2w_i32(head, 101);
    for (int i = 0; i < 6; ++i)
        op2w_i32(head, 0);
    op2w_record(out, head);
    std::int32_t k = -2;
    const auto triple = [&] {
        op2w_marker(out, k);
        op2w_marker(out, 1);
        op2w_marker(out, 0);
    };
    triple();
    op2w_record(out, op2w_text(rName));
    for (const std::string& r : rRecords) {
        --k;
        triple();
        op2w_record(out, r);
    }
    --k;
    triple();
    op2w_marker(out, 0);
    return out;
}

std::string op2w_file_header() {
    std::string out;
    op2w_marker(out, 3);
    std::string date;
    op2w_i32(date, 1);
    op2w_i32(date, 1);
    op2w_i32(date, 0);
    detail::fortran_append_record(out, date.data(), date.size(), kOp2wLayout);
    op2w_marker(out, 7);
    const std::string tape = kOp2wTapeId;
    detail::fortran_append_record(out, tape.data(), tape.size(), kOp2wLayout);
    op2w_record(out, op2w_text(kOp2wVersion));
    op2w_marker(out, -1);
    op2w_marker(out, 0);
    return out;
}

// -- the element cards ---------------------------------------------------------------

// The property cards' names, in the order of `Op2wProp`.

// In card-name order: the order of the GEOM2 records.

/// The columns of a row's card fields: a CONM1's 21 mass terms are the widest.
constexpr std::size_t kOp2wBarWidth = 21;

Op2wValues op2w_property_values(const Mesh& rMesh) {
    return detail::nastran_property_values(rMesh, op2w_value_cards(), kOp2Who);
}

/// A PBEAM's scalar (MID, NSEG or CCF) from the beams' field data, or @p Default.
double op2w_array_scalar(const Op2wArrays& rArrays, std::int64_t Pid, const char* pMember,
                         double Default) {
    const auto beam = rArrays.find(Pid);
    if (beam == rArrays.end())
        return Default;
    const auto it = beam->second.find(pMember);
    if (it == beam->second.end() || it->second.empty())
        return Default;
    return it->second[0];
}

/// A station member the field data leaves out: the defaults of a unit section, and XXB
/// spaced evenly from 0 to 1 (as numpy's linspace spaces it).
std::vector<double> op2w_beam_default(const std::string& rMember, std::size_t N) {
    if (rMember == "XXB") {
        std::vector<double> out(N);
        const double step = 1.0 / static_cast<double>(N - 1);
        for (std::size_t i = 0; i < N; ++i)
            out[i] = static_cast<double>(i) * step;
        out.back() = 1.0;
        return out;
    }
    const bool unit =
        rMember == "SO" || rMember == "A" || rMember == "I1" || rMember == "I2" || rMember == "J";
    return std::vector<double>(N, unit ? 1.0 : 0.0);
}

/// The 197-word PBEAM record of one id: the header (pid, MID, segments, CCF and a zero), then
/// the stations in the slots `op2_pbeam_slot` names, from the id's field data.
std::string op2w_pbeam_row(std::int64_t Pid, const Op2wArrays& rArrays) {
    const auto mid = static_cast<std::int64_t>(op2w_array_scalar(rArrays, Pid, "MID", 1));
    const auto nseg = static_cast<std::int64_t>(op2w_array_scalar(rArrays, Pid, "NSEG", 1));
    const auto ccf = static_cast<std::int64_t>(op2w_array_scalar(rArrays, Pid, "CCF", 1));
    if (nseg < 1 || nseg > 10)
        op2w_fail("PBEAM " + std::to_string(Pid) + " has " + std::to_string(nseg) +
                  " segments; a PBEAM holds 1 to 10");
    const auto n = static_cast<std::size_t>(nseg) + 1;
    static const char* const station_names[] = {"SO", "XXB", "A", "I1", "I2", "I12", "J", "NSM"};
    static const char* const point_names[] = {"C1", "C2", "D1", "D2"};
    static const std::map<std::string, std::vector<double>> none_vec;
    const auto beam = rArrays.find(Pid);
    const auto& given = beam == rArrays.end() ? none_vec : beam->second;
    const auto given_values = [&](const char* pName, std::size_t Count,
                                  std::vector<double> Default) {
        const auto it = given.find(pName);
        if (it == given.end())
            return Default;
        if (it->second.size() != Count)
            op2w_fail("'nastran:PBEAM_" + std::to_string(Pid) + ":" + pName + "' must have " +
                      std::to_string(Count) + " value(s)");
        return it->second;
    };
    std::vector<std::vector<double>> stations;
    for (const char* name : station_names)
        stations.push_back(given_values(name, n, op2w_beam_default(name, n)));
    std::vector<std::vector<double>> points;
    for (const char* name : point_names)
        points.push_back(given_values(name, 2 * n, std::vector<double>(2 * n, 0.0)));
    Op2wRowBuf w(197);
    w.I(0, Pid);
    w.I(1, mid);
    w.I(2, nseg);
    w.I(3, ccf);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t at = 5 + 16 * op2_pbeam_slot(i, n);
        for (std::size_t m = 0; m < 8; ++m)
            w.F(at + m, stations[m][i]);
        for (std::size_t p = 0; p < 4; ++p) {
            w.F(at + 8 + 2 * p, points[p][2 * i]);
            w.F(at + 9 + 2 * p, points[p][2 * i + 1]);
        }
    }
    std::string out;
    w.Append(out);
    return out;
}

/// The 23-word PBUSH record of one id: the id, K, B and GE (six each) and SA, ST, EA and ET,
/// from the id's field data. An id with none gets K of 1, B of 0 and GE of 0, and stress and
/// strain coefficients of 1. A K, B or GE given as one value is written to all six.
std::string op2w_pbush_row(std::int64_t Pid, const Op2wArrays& rArrays) {
    static const std::map<std::string, std::vector<double>> none_vec;
    const auto bush = rArrays.find(Pid);
    const auto& given = bush == rArrays.end() ? none_vec : bush->second;
    Op2wRowBuf w(23);
    w.I(0, Pid);
    const auto six = [&](const char* pMember, double Default, std::size_t First) {
        const auto it = given.find(pMember);
        std::vector<double> values = it == given.end() ? std::vector<double>{Default} : it->second;
        if (values.size() == 1) {
            // Copy the value first: assign() would read it from a buffer it may free.
            const double value = values[0];
            values.assign(6, value);
        }
        if (values.size() != 6)
            op2w_fail("'nastran:PBUSH_" + std::to_string(Pid) + ":" + pMember +
                      "' must have 1 or 6 value(s)");
        for (std::size_t k = 0; k < 6; ++k)
            w.F(First + k, values[k]);
    };
    six("K", 1.0, 1);
    six("B", 0.0, 7);
    six("GE", 0.0, 13);
    const char* const scalar_names[] = {"SA", "ST", "EA", "ET"};
    for (std::size_t k = 0; k < 4; ++k) {
        const auto it = given.find(scalar_names[k]);
        const std::vector<double> value = it == given.end() ? std::vector<double>{1.0} : it->second;
        if (value.size() != 1)
            op2w_fail(std::string("'nastran:PBUSH_") + std::to_string(Pid) + ":" + scalar_names[k] +
                      "' must have 1 value");
        w.F(19 + k, value[0]);
    }
    std::string out;
    w.Append(out);
    return out;
}

// Degrees to radians: the reader's constant, so both engines round the same way.
constexpr double kOp2wDegree = std::numbers::pi / 180.0;

/// The basic point @p pBasic in the local coordinates of system @p rC: the inverse of the
/// reader's transform, in the operation order of the Python twin.
void op2w_to_local(const Op2wCord& rC, const double* pBasic, double* pOut) {
    const double d0 = pBasic[0] - rC.mA[0];
    const double d1 = pBasic[1] - rC.mA[1];
    const double d2 = pBasic[2] - rC.mA[2];
    const double xl = d0 * rC.mX[0] + d1 * rC.mX[1] + d2 * rC.mX[2];
    const double yl = d0 * rC.mY[0] + d1 * rC.mY[1] + d2 * rC.mY[2];
    const double zl = d0 * rC.mZ[0] + d1 * rC.mZ[1] + d2 * rC.mZ[2];
    if (rC.mType == 1) {
        pOut[0] = xl;
        pOut[1] = yl;
        pOut[2] = zl;
    } else if (rC.mType == 2) {
        pOut[0] = std::sqrt(xl * xl + yl * yl);
        pOut[1] = std::atan2(yl, xl) / kOp2wDegree;
        pOut[2] = zl;
    } else {
        const double r = std::sqrt(xl * xl + yl * yl + zl * zl);
        pOut[0] = r;
        pOut[1] = r > 0.0 ? std::acos(std::min(1.0, std::max(-1.0, zl / r))) / kOp2wDegree : 0.0;
        pOut[2] = std::atan2(yl, xl) / kOp2wDegree;
    }
}

/// The basic vector @p pV at the basic point @p pPoint in the components of system @p rC: the
/// inverse of the reader's rotation, in the operation order of the Python twin.
void op2w_vector_to_local(const Op2wCord& rC, const double* pPoint, const double* pV,
                          double* pOut) {
    const double w0 = rC.mX[0] * pV[0] + rC.mX[1] * pV[1] + rC.mX[2] * pV[2];
    const double w1 = rC.mY[0] * pV[0] + rC.mY[1] * pV[1] + rC.mY[2] * pV[2];
    const double w2 = rC.mZ[0] * pV[0] + rC.mZ[1] * pV[1] + rC.mZ[2] * pV[2];
    if (rC.mType == 1) {
        pOut[0] = w0;
        pOut[1] = w1;
        pOut[2] = w2;
        return;
    }
    const double d0 = pPoint[0] - rC.mA[0];
    const double d1 = pPoint[1] - rC.mA[1];
    const double d2 = pPoint[2] - rC.mA[2];
    const double l0 = rC.mX[0] * d0 + rC.mX[1] * d1 + rC.mX[2] * d2;
    const double l1 = rC.mY[0] * d0 + rC.mY[1] * d1 + rC.mY[2] * d2;
    const double l2 = rC.mZ[0] * d0 + rC.mZ[1] * d1 + rC.mZ[2] * d2;
    const double ph = std::atan2(l1, l0);
    const double cp = std::cos(ph);
    const double sp = std::sin(ph);
    if (rC.mType == 2) {
        pOut[0] = w0 * cp + w1 * sp;
        pOut[1] = -w0 * sp + w1 * cp;
        pOut[2] = w2;
        return;
    }
    const double th = std::atan2(std::sqrt(l0 * l0 + l1 * l1), l2);
    const double ct = std::cos(th);
    const double st = std::sin(th);
    const double er[3] = {st * cp, st * sp, ct};
    const double et[3] = {ct * cp, ct * sp, -st};
    const double ep[3] = {-sp, cp, 0.0};
    pOut[0] = w0 * er[0] + w1 * er[1] + w2 * er[2];
    pOut[1] = w0 * et[0] + w1 * et[1] + w2 * et[2];
    pOut[2] = w0 * ep[0] + w1 * ep[1] + w2 * ep[2];
}

/// System @p Cid's type, origin and axes, from its `nastran:CORD2_<id>:*` field data.
Op2wCord op2w_cord(const Mesh& rMesh, std::int64_t Cid) {
    const std::string p = "nastran:CORD2_" + std::to_string(Cid) + ":";
    for (const char* member : {"TYPE", "A", "X", "Y", "Z"})
        if (!rMesh.HasFieldData(p + member))
            op2w_fail("GRIDs are in coordinate system " + std::to_string(Cid) + ", which has no '" +
                      p + "*' field data");
    Op2wCord c;
    c.mCid = Cid;
    const NDArray& t = rMesh.FieldData(p + "TYPE");
    if (t.Size() != 1)
        op2w_fail("'" + p + "TYPE' must have one value");
    const detail::DoubleView kind(t);
    if (kind.Data()[0] != 1.0 && kind.Data()[0] != 2.0 && kind.Data()[0] != 3.0)
        op2w_fail("'" + p + "TYPE' must be 1, 2 or 3");
    c.mType = static_cast<int>(kind.Data()[0]);
    const auto vector = [&](const char* pMember, double* pOut) {
        const NDArray& a = rMesh.FieldData(p + pMember);
        if (a.Size() != 3)
            op2w_fail("'" + p + pMember + "' must have 3 values");
        const detail::DoubleView view(a);
        std::copy(view.Data(), view.Data() + 3, pOut);
    };
    vector("A", c.mA);
    vector("X", c.mX);
    vector("Y", c.mY);
    vector("Z", c.mZ);
    return c;
}

/// Each point's coordinates in its own system (basic for CP 0), each point's CP and CD
/// (the system its results are in) and the systems they name, by id: what GEOM1 holds.
void op2w_local_points(const Mesh& rMesh, std::size_t N, const std::vector<double>& rBasic,
                       std::vector<std::int64_t>& rCp, std::vector<std::int64_t>& rCd,
                       std::vector<Op2wCord>& rCords, std::vector<double>& rLocal) {
    rCp.assign(N, 0);
    if (rMesh.HasPointData("nastran:cp")) {
        const NDArray& a = rMesh.PointData("nastran:cp");
        if (a.Size() != N)
            op2w_fail("'nastran:cp' must hold one integer per point");
        const detail::Int64View view(a);
        rCp.assign(view.Data(), view.Data() + N);
    }
    rCd.assign(N, 0);
    if (rMesh.HasPointData("nastran:cd")) {
        const NDArray& a = rMesh.PointData("nastran:cd");
        if (a.Size() != N)
            op2w_fail("'nastran:cd' must hold one integer per point");
        const detail::Int64View view(a);
        rCd.assign(view.Data(), view.Data() + N);
    }
    std::set<std::int64_t> ids;
    for (const std::int64_t cid : rCp) {
        if (cid < 0)
            op2w_fail("coordinate system ids must be positive");
        if (cid != 0)
            ids.insert(cid);
    }
    for (const std::int64_t cid : rCd) {
        if (cid < 0)
            op2w_fail("coordinate system ids must be positive");
        if (cid != 0)
            ids.insert(cid);
    }
    rCords.clear();
    std::map<std::int64_t, std::size_t> at;
    for (const std::int64_t cid : ids) {
        at[cid] = rCords.size();
        rCords.push_back(op2w_cord(rMesh, cid));
    }
    rLocal = rBasic;
    for (std::size_t i = 0; i < N; ++i)
        if (rCp[i] != 0)
            op2w_to_local(rCords[at[rCp[i]]], rBasic.data() + 3 * i, rLocal.data() + 3 * i);
}

/// The characters of a text member of the field data, without its padding.
std::string op2w_text_of(const std::vector<double>& rChars) {
    std::string t;
    for (const double c : rChars)
        t.push_back(static_cast<char>(static_cast<int>(c)));
    const std::size_t first = t.find_first_not_of(std::string(" \0", 2));
    if (first == std::string::npos)
        return {};
    return t.substr(first, t.find_last_not_of(std::string(" \0", 2)) - first + 1);
}

/// The id, MID, GROUP and TYPE of a PBARL or PBEAML (six words), and the section's number of
/// dimensions.
std::size_t op2w_section_header(const char* pCard, std::int64_t Pid,
                                const std::map<std::string, std::vector<double>>& rGiven,
                                Op2wRowBuf& rW) {
    std::string section = op2w_text_of(rGiven.at("TYPE"));
    for (char& c : section)
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    const auto it = op2_section_dims().find(section);
    if (it == op2_section_dims().end())
        op2w_fail(std::string(pCard) + " " + std::to_string(Pid) + ": the section type '" +
                  section + "' is not one of the cards'");
    std::string group = "MSCBML0";
    if (const auto g = rGiven.find("GROUP"); g != rGiven.end())
        group = op2w_text_of(g->second);
    rW.I(0, Pid);
    const auto mid = rGiven.find("MID");
    rW.I(1, mid != rGiven.end() && !mid->second.empty() ? static_cast<std::int64_t>(mid->second[0])
                                                        : 1);
    const auto text_word = [](const std::string& rText, std::size_t K) {
        std::string t = rText.substr(0, 8);
        t.resize(8, ' ');
        std::uint32_t w = 0;
        std::memcpy(&w, t.data() + 4 * K, 4);
        return w;
    };
    rW.mWords[2] = text_word(group, 0);
    rW.mWords[3] = text_word(group, 1);
    rW.mWords[4] = text_word(section, 0);
    rW.mWords[5] = text_word(section, 1);
    return it->second;
}

/// A PBARL record: the header, the section's dimensions, NSM and a -1.
std::string op2w_pbarl_row(std::int64_t Pid,
                           const std::map<std::string, std::vector<double>>& rGiven) {
    Op2wRowBuf head(6);
    const std::size_t ndim = op2w_section_header("PBARL", Pid, rGiven, head);
    const auto dim = rGiven.find("DIM");
    const std::size_t have = dim == rGiven.end() ? 0 : dim->second.size();
    if (have != ndim)
        op2w_fail("'nastran:PBARL_" + std::to_string(Pid) + ":DIM' must have " +
                  std::to_string(ndim) + " value(s) for a '" + op2w_text_of(rGiven.at("TYPE")) +
                  "' section");
    Op2wRowBuf body(ndim + 2);
    for (std::size_t k = 0; k < ndim; ++k)
        body.F(k, dim->second[k]);
    const auto nsm = rGiven.find("NSM");
    body.F(ndim, nsm != rGiven.end() && !nsm->second.empty() ? nsm->second[0] : 0.0);
    body.I(ndim + 1, -1);
    std::string out;
    head.Append(out);
    body.Append(out);
    return out;
}

/// A PBEAML record: the header, per station SO, X/XB, the section's dimensions and NSM, and a -1.
std::string op2w_pbeaml_row(std::int64_t Pid,
                            const std::map<std::string, std::vector<double>>& rGiven) {
    Op2wRowBuf head(6);
    const std::size_t ndim = op2w_section_header("PBEAML", Pid, rGiven, head);
    const auto dim = rGiven.find("DIM");
    const std::size_t have = dim == rGiven.end() ? 0 : dim->second.size();
    if (have == 0 || have % ndim != 0)
        op2w_fail("'nastran:PBEAML_" + std::to_string(Pid) + ":DIM' must hold (stations, " +
                  std::to_string(ndim) + ") rows for a '" + op2w_text_of(rGiven.at("TYPE")) +
                  "' section");
    const std::size_t n = have / ndim;
    const auto column = [&](const char* pMember, std::vector<double> Default) {
        const auto it = rGiven.find(pMember);
        if (it == rGiven.end())
            return Default;
        if (it->second.size() != n)
            op2w_fail("'nastran:PBEAML_" + std::to_string(Pid) + ":" + pMember + "' must have " +
                      std::to_string(n) + " value(s)");
        return it->second;
    };
    std::vector<double> xxb(n, 0.0);
    if (n > 1)
        xxb = op2w_beam_default("XXB", n);
    const std::vector<double> so = column("SO", std::vector<double>(n, 0.0));
    const std::vector<double> x = column("XXB", xxb);
    const std::vector<double> nsm = column("NSM", std::vector<double>(n, 0.0));
    Op2wRowBuf body(n * (ndim + 3) + 1);
    for (std::size_t j = 0; j < n; ++j) {
        const std::size_t at = j * (ndim + 3);
        body.F(at, so[j]);
        body.F(at + 1, x[j]);
        for (std::size_t k = 0; k < ndim; ++k)
            body.F(at + 2 + k, dim->second[j * ndim + k]);
        body.F(at + 2 + ndim, nsm[j]);
    }
    body.I(n * (ndim + 3), -1);
    std::string out;
    head.Append(out);
    body.Append(out);
    return out;
}

/// A PCOMPG record: the header (pid, LAMOPT, Z0, NSM, SB, FT, TREF, GE), the plies (GPLYID, MID,
/// T, THETA, SOUT) and five -1.
std::string op2w_pcompg_row(std::int64_t Pid,
                            const std::map<std::string, std::vector<double>>& rGiven) {
    const std::vector<double>& flat = rGiven.at("PLY");
    if (flat.empty() || flat.size() % 5 != 0)
        op2w_fail("'nastran:PCOMPG_" + std::to_string(Pid) +
                  ":PLY' must hold (plies, 5) rows of GPLYID, MID, T, THETA and SOUT");
    const std::size_t count = flat.size() / 5;
    const auto value = [&](const char* pMember) {
        const auto it = rGiven.find(pMember);
        return it != rGiven.end() && !it->second.empty() ? it->second[0] : 0.0;
    };
    Op2wRowBuf w(8 + 5 * count + 5);
    w.I(0, Pid);
    w.I(1, static_cast<std::int64_t>(value("LAMOPT")));
    w.F(2, value("Z0"));
    w.F(3, value("NSM"));
    w.F(4, value("SB"));
    w.I(5, static_cast<std::int64_t>(value("FT")));
    w.F(6, value("TREF"));
    w.F(7, value("GE"));
    for (std::size_t j = 0; j < count; ++j) {
        const std::size_t at = 8 + 5 * j;
        w.I(at, static_cast<std::int64_t>(flat[5 * j]));
        w.I(at + 1, static_cast<std::int64_t>(flat[5 * j + 1]));
        w.F(at + 2, flat[5 * j + 2]);
        w.F(at + 3, flat[5 * j + 3]);
        w.I(at + 4, static_cast<std::int64_t>(flat[5 * j + 4]));
    }
    for (std::size_t j = 0; j < 5; ++j)
        w.I(8 + 5 * count + j, -1);
    std::string out;
    w.Append(out);
    return out;
}

Op2wModel::Op2wModel(const Mesh& rMesh) {
    mSignature = detail::nastran_signature(rMesh);
    mValues = op2w_property_values(rMesh);
    mPlies = detail::nastran_plies(rMesh, kOp2Who);
    mArrays = detail::nastran_named_arrays(rMesh, "PBEAM");
    mBushes = detail::nastran_named_arrays(rMesh, "PBUSH");
    mPbarl = detail::nastran_named_arrays(rMesh, "PBARL");
    mPbeaml = detail::nastran_named_arrays(rMesh, "PBEAML");
    mPcompg = detail::nastran_named_arrays(rMesh, "PCOMPG");
    mNpoints = rMesh.NumPoints();
    mNodeIds = detail::nastran_node_ids(rMesh, mNpoints, kOp2Who);
    {
        const NDArray& pts = rMesh.Points();
        const std::size_t dim = rMesh.PointDim();
        const detail::DoubleView view(pts);
        mPoints.assign(mNpoints * 3, 0.0);
        for (std::size_t i = 0; i < mNpoints; ++i)
            for (std::size_t k = 0; k < 3 && k < dim; ++k)
                mPoints[3 * i + k] = view.Data()[i * dim + k];
    }
    op2w_local_points(rMesh, mNpoints, mPoints, mCp, mCd, mCords, mLocal);
    for (std::size_t k = 0; k < mCords.size(); ++k)
        mCordAt[mCords[k].mCid] = k;
    const std::set<std::int64_t> ptube = detail::nastran_region_pids(rMesh, "PTUBE");
    const bool have_card = rMesh.HasCellData("nastran:card");
    std::int64_t sequential = 1;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        const detail::NastranTypeSpec* spec = detail::nastran_type_spec(cb.Type());
        if (spec == nullptr) {
            if (cb.NumCells() > 0)
                mSkipped.insert(cb.Type());
            continue;
        }
        Op2wBlock blk;
        detail::nastran_fill_block(rMesh, b, *spec, mNpoints, sequential, kOp2Who, blk);
        blk.mCards.resize(blk.mCount);
        // A line or vertex takes the card its `nastran:card` number names; a card the
        // writer does not write yet leaves its elements out.
        const bool line_or_vertex = cb.Type() == "line" || cb.Type() == "vertex";
        std::vector<std::int64_t> codes(blk.mCount, 0);
        if (have_card) {
            const NDArray& a = rMesh.CellData("nastran:card", b);
            if (a.Size() != blk.mCount)
                op2w_fail("'nastran:card' must have one value per cell");
            const detail::Int64View view(a);
            codes.assign(view.Data(), view.Data() + blk.mCount);
        }
        std::vector<bool> keep(blk.mCount, true);
        for (std::size_t i = 0; i < blk.mCount; ++i) {
            if (have_card && line_or_vertex) {
                const char* name = detail::nastran_line_card(codes[i]);
                if (name == nullptr) {
                    keep[i] = false;
                    mUnwritten.insert(detail::nastran_card_name(codes[i]));
                } else if (!detail::nastran_block_holds(cb.Type(), name)) {
                    op2w_fail("a '" + cb.Type() + "' block cannot hold " + name + " cards");
                } else {
                    blk.mCards[i] = detail::nastran_card_index(kOp2wCards, name);
                }
            } else if (have_card && codes[i] == 31) {
                // A quad is a CSHEAR; no other cell type holds one.
                if (cb.Type() == "quad") {
                    blk.mCards[i] = detail::nastran_card_index(kOp2wCards, "CSHEAR");
                } else {
                    keep[i] = false;
                    mUnwritten.insert("CSHEAR");
                }
            } else if (spec->mCard != nullptr) {
                blk.mCards[i] = detail::nastran_card_index(kOp2wCards, spec->mCard);
            } else {
                const std::int64_t pid = blk.mPids[i];
                blk.mCards[i] =
                    detail::nastran_card_index(kOp2wCards, pid <= 0                ? "CONROD"
                                                           : ptube.count(pid) != 0 ? "CTUBE"
                                                                                   : "CROD");
            }
        }
        const std::size_t cbar = detail::nastran_card_index(kOp2wCards, "CBAR");
        for (std::size_t i = 0; i < blk.mCount; ++i)
            if (keep[i] && blk.mCards[i] == cbar && !rMesh.HasCellData("nastran:x") &&
                !rMesh.HasCellData("nastran:g0"))
                op2w_fail("a CBAR needs its orientation: nastran:x, or nastran:g0 for a G0");
        const std::size_t cbeam = detail::nastran_card_index(kOp2wCards, "CBEAM");
        for (std::size_t i = 0; i < blk.mCount; ++i)
            if (keep[i] && blk.mCards[i] == cbeam && !rMesh.HasCellData("nastran:x") &&
                !rMesh.HasCellData("nastran:g0"))
                op2w_fail("a CBEAM needs its orientation: nastran:x, or nastran:g0 for a G0");
        const std::size_t cbush = detail::nastran_card_index(kOp2wCards, "CBUSH");
        for (std::size_t i = 0; i < blk.mCount; ++i)
            if (keep[i] && blk.mCards[i] == cbush && !rMesh.HasCellData("nastran:x") &&
                !rMesh.HasCellData("nastran:g0"))
                op2w_fail("a CBUSH needs its orientation: nastran:x, or nastran:g0 for a G0");
        const std::size_t cgap = detail::nastran_card_index(kOp2wCards, "CGAP");
        for (std::size_t i = 0; i < blk.mCount; ++i)
            if (keep[i] && blk.mCards[i] == cgap && !rMesh.HasCellData("nastran:x") &&
                !rMesh.HasCellData("nastran:g0"))
                op2w_fail("a CGAP needs its orientation: nastran:x, or nastran:g0 for a G0");
        const std::size_t celas2 = detail::nastran_card_index(kOp2wCards, "CELAS2");
        const std::size_t cdamp2 = detail::nastran_card_index(kOp2wCards, "CDAMP2");
        const std::size_t cmass2 = detail::nastran_card_index(kOp2wCards, "CMASS2");
        const std::size_t conm1 = detail::nastran_card_index(kOp2wCards, "CONM1");
        for (std::size_t i = 0; i < blk.mCount; ++i) {
            if (keep[i] && blk.mCards[i] == celas2 && !rMesh.HasCellData("nastran:k"))
                op2w_fail("a CELAS2 needs its value: nastran:k");
            if (keep[i] && blk.mCards[i] == cdamp2 && !rMesh.HasCellData("nastran:b"))
                op2w_fail("a CDAMP2 needs its value: nastran:b");
            if (keep[i] && blk.mCards[i] == cmass2 && !rMesh.HasCellData("nastran:m"))
                op2w_fail("a CMASS2 needs its value: nastran:m");
            if (keep[i] && blk.mCards[i] == conm1 && !rMesh.HasCellData("nastran:conm1"))
                op2w_fail("a CONM1 needs its value: nastran:conm1");
        }
        std::size_t kept = 0;
        for (const bool k : keep)
            kept += k ? 1 : 0;
        if (kept == 0)
            continue;
        // A spring's or damper's components (mComps).
        detail::nastran_read_components(rMesh, b, kOp2Who, blk);
        // The card fields of each row, from the cell data of its own card only: a CBAR's
        // X1..X3, G0, PA and PB, W1A..W3A and W1B..W3B; a CELAS2's K, GE and S; a CDAMP2's B.
        // A CELAS2's K and a CDAMP2's B share column 0, so a row takes only its own card's.
        blk.mBar.assign(blk.mCount * kOp2wBarWidth, 0.0);
        const auto read_field = [&](const char* pName, std::initializer_list<std::size_t> Cards,
                                    std::size_t Lo, std::size_t Width) {
            detail::nastran_read_field(rMesh, b, pName, Cards, Lo, Width, kOp2wBarWidth, kOp2Who,
                                       blk);
        };
        // A CBAR and a CBEAM share the orientation, G0, pin and offset fields.
        read_field("nastran:x", {cbar, cbeam, cbush, cgap}, 0, 3);
        read_field("nastran:g0", {cbar, cbeam, cbush, cgap}, 3, 1);
        read_field("nastran:pin", {cbar, cbeam}, 4, 2);
        read_field("nastran:w", {cbar, cbeam}, 6, 6);
        read_field("nastran:k", {celas2}, 0, 1);
        read_field("nastran:ge", {celas2}, 1, 1);
        read_field("nastran:s", {celas2}, 2, 1);
        read_field("nastran:b", {cdamp2}, 0, 1);
        read_field("nastran:m", {cmass2}, 0, 1);
        read_field("nastran:conm1", {conm1}, 0, 21);
        if (kept < blk.mCount)
            detail::nastran_compact_block(keep, kept, kOp2wBarWidth, blk);
        mBlocks.push_back(std::move(blk));
    }
    std::vector<std::int64_t> every;
    for (const Op2wBlock& blk : mBlocks) {
        for (const std::int64_t e : blk.mEids)
            if (e <= 0)
                op2w_fail("element ids must be positive");
        every.insert(every.end(), blk.mEids.begin(), blk.mEids.end());
    }
    std::sort(every.begin(), every.end());
    if (std::adjacent_find(every.begin(), every.end()) != every.end())
        op2w_fail("element ids are not unique");
    // Cards in name order, each one's rows by element id.
    mRows = detail::nastran_rows_by_card(mBlocks, kOp2wNumCards);
    // Property ids by family.
    for (const Op2wBlock& blk : mBlocks)
        for (std::size_t r = 0; r < blk.mCount; ++r) {
            const Op2wProp prop = kOp2wCards[blk.mCards[r]].mProp;
            if (prop != kOp2wNoProp)
                mProps[prop].insert(blk.mPids[r]);
        }
    const char* const* const names = kOp2wPropNames;
    // A shell whose property has plies is a PCOMP, not a PSHELL.
    for (auto it = mProps[kOp2wPshell].begin(); it != mProps[kOp2wPshell].end();) {
        if (mPlies.count(*it) != 0) {
            mProps[kOp2wPcomp].insert(*it);
            it = mProps[kOp2wPshell].erase(it);
        } else {
            ++it;
        }
    }
    // A bar, beam or shell whose id has the line-property field data is a PBARL, PBEAML or
    // PCOMPG, not a PBAR, PBEAM, PCOMP or PSHELL.
    const auto replace = [&](const Op2wArrays& rArrays, const char* pKey, Op2wProp To,
                             std::initializer_list<Op2wProp> From) {
        for (const auto& [pid, members] : rArrays) {
            if (members.count(pKey) == 0)
                continue;
            bool any = false;
            for (const Op2wProp f : From)
                any = any || mProps[f].count(pid) != 0;
            if (!any)
                continue;
            for (const Op2wProp f : From)
                mProps[f].erase(pid);
            mProps[To].insert(pid);
        }
    };
    replace(mPbarl, "TYPE", kOp2wPbarl, {kOp2wPbar});
    replace(mPbeaml, "TYPE", kOp2wPbeaml, {kOp2wPbeam});
    replace(mPcompg, "PLY", kOp2wPcompg, {kOp2wPshell, kOp2wPcomp});
    std::map<std::int64_t, int> used;
    for (const int prop : {kOp2wPshell, kOp2wPsolid, kOp2wProd, kOp2wPtube, kOp2wPbar, kOp2wPelas,
                           kOp2wPdamp, kOp2wPcomp, kOp2wPbeam, kOp2wPbush, kOp2wPvisc, kOp2wPshear,
                           kOp2wPgap, kOp2wPmass, kOp2wPbarl, kOp2wPbeaml, kOp2wPcompg})
        for (const std::int64_t p : mProps[prop]) {
            const auto it = used.find(p);
            if (it != used.end())
                op2w_fail("property id " + std::to_string(p) + " is used by " + names[it->second] +
                          " and " + names[prop] +
                          " elements: shells, solids and rods need ids of their own");
            used[p] = prop;
        }
    for (const auto& [pid, prop] : used)
        if (pid <= 0)
            op2w_fail("property ids must be positive");
    MaterialCards();  // refuses a material id given as two cards
}

/// The `(points, 3)` basic vectors in @p rValues, rotated in place into each point's
/// output system CD.
void Op2wModel::ToOutput(std::vector<double>& rValues) const {
    for (std::size_t i = 0; i < mNpoints; ++i)
        if (mCd[i] != 0) {
            double out[3];
            op2w_vector_to_local(mCords[mCordAt.at(mCd[i])], mPoints.data() + 3 * i,
                                 rValues.data() + 3 * i, out);
            std::copy(out, out + 3, rValues.data() + 3 * i);
        }
}
bool Op2wModel::HasProperties() const {
    for (const auto& s : mProps)
        if (!s.empty())
            return true;
    return false;
}

std::string Op2wModel::Geom1() const {
    // The coordinate systems the GRIDs are in: CORD2C, then CORD2R, then CORD2S, by id.
    static const struct {
        int mType;
        std::int32_t mK1, mK2, mK3;
    } cords[] = {{2, 2001, 20, 9}, {1, 2101, 21, 8}, {3, 2201, 22, 10}};
    std::vector<std::string> records;
    for (const auto& k : cords) {
        std::string rows;
        for (const Op2wCord& c : mCords) {
            if (c.mType != k.mType)
                continue;
            Op2wRowBuf w(13);
            w.I(0, c.mCid);
            w.I(1, c.mType);
            w.I(2, 2);
            w.I(3, 0);  // RID 0: the points are in basic coordinates
            for (std::size_t j = 0; j < 3; ++j) {
                w.F(4 + j, c.mA[j]);
                w.F(7 + j, c.mA[j] + c.mZ[j]);   // B: a point on +z
                w.F(10 + j, c.mA[j] + c.mX[j]);  // C: a point in the xz plane
            }
            w.Append(rows);
        }
        if (!rows.empty())
            records.push_back(op2w_key(k.mK1, k.mK2, k.mK3) + rows);
    }
    std::string rows;
    std::vector<std::size_t> order(mNpoints);  // GEOM1 holds the GRIDs by id
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(),
                     [this](std::size_t A, std::size_t B) { return mNodeIds[A] < mNodeIds[B]; });
    for (const std::size_t i : order) {
        Op2wRowBuf w(8);
        w.I(0, mNodeIds[i]);
        w.I(1, mCp[i]);  // CP: the system the coordinates are in
        w.I(5, mCd[i]);  // CD: the system the results are in
        for (std::size_t k = 0; k < 3; ++k)
            w.F(2 + k, mLocal[3 * i + k]);
        w.Append(rows);
    }
    records.push_back(op2w_key(4501, 45, 1) + rows);
    records.push_back(op2w_key(65535, 65535, 65535));
    return op2w_table("GEOM1", records);
}

std::string Op2wModel::Geom2() const {
    std::vector<std::string> records;
    for (std::size_t c = 0; c < kOp2wNumCards; ++c) {
        if (mRows[c].empty())
            continue;
        const Op2wCard& card = kOp2wCards[c];
        std::string rows;
        for (const Op2wRow& row : mRows[c]) {
            const Op2wBlock& blk = mBlocks[row.mBlock];
            Op2wRowBuf w(card.mSize);
            w.I(0, row.mEid);
            std::vector<std::int64_t> nodes(blk.mNodes);
            const std::int64_t* conn = blk.mConn.data() + row.mRow * blk.mNodes;
            for (std::size_t k = 0; k < blk.mNodes; ++k) {
                const std::size_t at = (blk.mNodes > card.mLinear && card.mPerm != nullptr)
                                           ? static_cast<std::size_t>(card.mPerm[k])
                                           : k;
                nodes[at] = mNodeIds[static_cast<std::size_t>(conn[k])];
            }
            if (std::string_view(card.mName) == "CONM1") {
                // GRID, the coordinate system CID (0) and the 21 mass terms
                w.I(1, nodes[0]);
                for (std::size_t k = 0; k < 21; ++k)
                    w.F(3 + k, blk.mBar[row.mRow * kOp2wBarWidth + k]);
            } else if (std::string_view(card.mName) == "CONM2") {
                w.I(1, nodes[0]);
            } else if (std::string_view(card.mName) == "PLOTEL") {
                w.I(1, nodes[0]);  // no property: the two nodes at words 1 and 2
                w.I(2, nodes[1]);
            } else if (std::string_view(card.mName) == "CONROD") {
                w.I(1, nodes[0]);
                w.I(2, nodes[1]);
                w.I(3, 1);    // MID
                w.F(4, 1.0);  // A
            } else {
                w.I(1, blk.mPids[row.mRow]);
                for (std::size_t k = 0; k < nodes.size(); ++k)
                    w.I(2 + k, nodes[k]);
                if (std::string_view(card.mName) == "CBAR") {
                    // X1..X3 at 4 to 6, or the G0 at 4 with the flag 2; the flag at 7;
                    // PA and PB at 8 and 9; the offsets at 10 to 15.
                    const double* f = blk.mBar.data() + row.mRow * kOp2wBarWidth;
                    const auto g0 = static_cast<std::int64_t>(f[3]);
                    if (g0 != 0) {
                        w.I(4, g0);
                    } else {
                        w.F(4, f[0]);
                        w.F(5, f[1]);
                        w.F(6, f[2]);
                    }
                    w.I(7, g0 != 0 ? 2 : 0);
                    w.I(8, static_cast<std::int64_t>(f[4]));
                    w.I(9, static_cast<std::int64_t>(f[5]));
                    for (std::size_t k = 0; k < 6; ++k)
                        w.F(10 + k, f[6 + k]);
                }
                if (std::string_view(card.mName) == "CBEAM") {
                    // X1..X3 at 6 to 8 (flag 1: global) or the G0 at 6 with zero 7 and 8
                    // (flag 2), the flag at 9, PA and PB at 10 and 11, the offsets at 12 to
                    // 17; the scalar ends SA and SB stay zero.
                    const double* f = blk.mBar.data() + row.mRow * kOp2wBarWidth;
                    const auto g0 = static_cast<std::int64_t>(f[3]);
                    if (g0 != 0) {
                        w.I(6, g0);
                    } else {
                        for (std::size_t k = 0; k < 3; ++k)
                            w.F(6 + k, f[k]);
                    }
                    w.I(9, g0 != 0 ? 2 : 1);
                    w.I(10, static_cast<std::int64_t>(f[4]));
                    w.I(11, static_cast<std::int64_t>(f[5]));
                    for (std::size_t k = 0; k < 6; ++k)
                        w.F(12 + k, f[6 + k]);
                }
                if (std::string_view(card.mName) == "CBUSH") {
                    // X1..X3 at 4 to 6, or the G0 at 4 (flag 2); the flag at 7; the element
                    // system 0 and the stress coefficient 0.5; output system -1.
                    const double* f = blk.mBar.data() + row.mRow * kOp2wBarWidth;
                    const auto g0 = static_cast<std::int64_t>(f[3]);
                    if (g0 != 0) {
                        w.I(4, g0);
                    } else {
                        w.F(4, f[0]);
                        w.F(5, f[1]);
                        w.F(6, f[2]);
                    }
                    w.I(7, g0 != 0 ? 2 : 0);
                    w.F(9, 0.5);
                    w.I(10, -1);
                }
                if (std::string_view(card.mName) == "CGAP") {
                    // X1..X3 at 4 to 6, or the G0 at 4 (flag 2); the flag at 7 (1 for a
                    // vector); the coordinate system CID (8) stays 0.
                    const double* f = blk.mBar.data() + row.mRow * kOp2wBarWidth;
                    const auto g0 = static_cast<std::int64_t>(f[3]);
                    if (g0 != 0) {
                        w.I(4, g0);
                    } else {
                        w.F(4, f[0]);
                        w.F(5, f[1]);
                        w.F(6, f[2]);
                    }
                    w.I(7, g0 != 0 ? 2 : 1);
                }
                if (std::string_view(card.mName) == "CELAS1" ||
                    std::string_view(card.mName) == "CDAMP1" ||
                    std::string_view(card.mName) == "CELAS2" ||
                    std::string_view(card.mName) == "CDAMP2" ||
                    std::string_view(card.mName) == "CMASS1" ||
                    std::string_view(card.mName) == "CMASS2") {
                    w.I(4, blk.mComps[2 * row.mRow]);
                    w.I(5, blk.mComps[2 * row.mRow + 1]);
                }
                if (std::string_view(card.mName) == "CELAS2") {
                    // K at 1, in place of the property id; GE at 6 and S at 7.
                    const double* f = blk.mBar.data() + row.mRow * kOp2wBarWidth;
                    w.F(1, f[0]);
                    w.F(6, f[1]);
                    w.F(7, f[2]);
                } else if (std::string_view(card.mName) == "CDAMP2" ||
                           std::string_view(card.mName) == "CMASS2") {
                    // B (a damper's) or M (a mass's), in place of the property id
                    w.F(1, blk.mBar[row.mRow * kOp2wBarWidth]);
                }
            }
            w.Append(rows);
        }
        records.push_back(op2w_key(card.mK1, card.mK2, card.mK3) + rows);
    }
    records.push_back(op2w_key(65535, 65535, 65535));
    return op2w_table("GEOM2", records);
}

std::string Op2wModel::Ept() const {
    struct Prop {
        Op2wProp mProp;
        const char* mCard;
        std::int32_t mK1, mK2, mK3;
        std::size_t mSize;
    };
    static const Prop props[] = {
        {kOp2wProd, "PROD", 902, 9, 29, 6},        {kOp2wPshell, "PSHELL", 2302, 23, 283, 11},
        {kOp2wPsolid, "PSOLID", 2402, 24, 281, 7}, {kOp2wPtube, "PTUBE", 1602, 16, 30, 5},
        {kOp2wPbar, "PBAR", 52, 20, 181, 19},      {kOp2wPelas, "PELAS", 302, 3, 46, 4},
        {kOp2wPdamp, "PDAMP", 202, 2, 45, 2},      {kOp2wPvisc, "PVISC", 1802, 18, 31, 3},
        {kOp2wPgap, "PGAP", 2102, 21, 121, 11},    {kOp2wPshear, "PSHEAR", 1002, 10, 42, 6},
        {kOp2wPmass, "PMASS", 402, 4, 44, 2}};
    std::vector<std::string> records;
    for (const Prop& p : props) {
        if (mProps[p.mProp].empty())
            continue;
        std::string rows;
        for (const std::int64_t pid : mProps[p.mProp]) {
            Op2wRowBuf w(p.mSize);
            w.I(0, pid);
            const auto given = mValues.find({p.mCard, pid});
            for (const Op2wValueCard& c : op2w_value_cards()) {
                if (std::string_view(c.mCard) != p.mCard)
                    continue;
                for (const Op2wValueMember& m : c.mMembers) {
                    double v = m.mDefault;
                    if (given != mValues.end()) {
                        const auto it = given->second.find(m.mName);
                        if (it != given->second.end())
                            v = it->second;
                    }
                    if (m.mInt)
                        w.I(m.mWord, static_cast<std::int64_t>(v));
                    else
                        w.F(m.mWord, v);
                }
            }
            if (p.mProp == kOp2wPsolid)
                w.I(6, 0x43454D53);  // FCTN 'SMEC'
            w.Append(rows);
        }
        records.push_back(op2w_key(p.mK1, p.mK2, p.mK3) + rows);
    }
    if (!mProps[kOp2wPcomp].empty()) {
        std::string rows;
        for (const std::int64_t pid : mProps[kOp2wPcomp]) {
            const auto given = mValues.find({"PCOMP", pid});
            const auto value = [&](const char* pMember, double Default) {
                if (given != mValues.end()) {
                    const auto it = given->second.find(pMember);
                    if (it != given->second.end())
                        return it->second;
                }
                return Default;
            };
            const auto& plies = mPlies.at(pid);
            const auto count = static_cast<std::int64_t>(plies.size());
            op2w_i32(rows, pid);
            op2w_i32(rows, value("SYM", 0) != 0 ? -count : count);
            op2w_f32(rows, value("Z0", 0.0));
            op2w_f32(rows, value("NSM", 0.0));
            op2w_f32(rows, value("SB", 0.0));
            op2w_i32(rows, static_cast<std::int64_t>(value("FT", 0.0)));
            op2w_f32(rows, value("TREF", 0.0));
            op2w_f32(rows, value("GE", 0.0));
            for (const std::array<double, 4>& ply : plies) {
                op2w_i32(rows, static_cast<std::int64_t>(ply[0]));
                op2w_f32(rows, ply[1]);
                op2w_f32(rows, ply[2]);
                op2w_i32(rows, static_cast<std::int64_t>(ply[3]));
            }
        }
        records.push_back(op2w_key(2706, 27, 287) + rows);
    }
    if (!mProps[kOp2wPbeam].empty()) {
        std::string rows;
        for (const std::int64_t pid : mProps[kOp2wPbeam])
            rows += op2w_pbeam_row(pid, mArrays);
        records.push_back(op2w_key(5402, 54, 262) + rows);
    }
    if (!mProps[kOp2wPbush].empty()) {
        std::string rows;
        for (const std::int64_t pid : mProps[kOp2wPbush])
            rows += op2w_pbush_row(pid, mBushes);
        records.push_back(op2w_key(1402, 14, 37) + rows);
    }
    if (!mProps[kOp2wPbarl].empty()) {
        std::string rows;
        for (const std::int64_t pid : mProps[kOp2wPbarl])
            rows += op2w_pbarl_row(pid, mPbarl.at(pid));
        records.push_back(op2w_key(9102, 91, 52) + rows);
    }
    if (!mProps[kOp2wPbeaml].empty()) {
        std::string rows;
        for (const std::int64_t pid : mProps[kOp2wPbeaml])
            rows += op2w_pbeaml_row(pid, mPbeaml.at(pid));
        records.push_back(op2w_key(9202, 92, 53) + rows);
    }
    if (!mProps[kOp2wPcompg].empty()) {
        std::string rows;
        for (const std::int64_t pid : mProps[kOp2wPcompg])
            rows += op2w_pcompg_row(pid, mPcompg.at(pid));
        records.push_back(op2w_key(15006, 150, 604) + rows);
    }
    records.push_back(op2w_key(65535, 65535, 65535));
    return op2w_table("EPT", records);
}

/// The card of each material id the field data gives (`nastran:MAT1_<id>:*`, `MAT2` or
/// `MAT8`); an id given as two cards is an error. An id with none is a MAT1.
std::map<std::int64_t, std::string> Op2wModel::MaterialCards() const {
    std::map<std::int64_t, std::string> cards;
    for (const auto& [key, members] : mValues) {
        if (key.first != "MAT1" && key.first != "MAT2" && key.first != "MAT4" &&
            key.first != "MAT5" && key.first != "MAT8" && key.first != "MAT9")
            continue;
        const auto [it, added] = cards.emplace(key.second, key.first);
        if (!added)
            op2w_fail("material id " + std::to_string(key.second) + " is given as both " +
                      it->second + " and " + key.first + " field data");
    }
    return cards;
}

/// A MAT1 per material the properties name (unit modulus unless the field data gives
/// its values), and per `nastran:MAT1_<id>:*` given; a material given as `nastran:MAT2_<id>:*`
/// or `nastran:MAT8_<id>:*` is written as that card instead.
std::string Op2wModel::Mpt() const {
    const std::map<std::int64_t, std::string> given_cards = MaterialCards();
    std::set<std::int64_t> ids;
    for (const auto& [pid, plies] : mPlies)
        if (mProps[kOp2wPcomp].count(pid) != 0)
            for (const std::array<double, 4>& ply : plies)
                ids.insert(static_cast<std::int64_t>(ply[0]));
    for (const int prop :
         {kOp2wPshell, kOp2wPsolid, kOp2wProd, kOp2wPtube, kOp2wPbar, kOp2wPshear}) {
        for (const std::int64_t pid : mProps[prop]) {
            std::int64_t mid = 1;
            const auto given = mValues.find({kOp2wPropNames[prop], pid});
            if (given != mValues.end()) {
                const auto it = given->second.find(prop == kOp2wPshell ? "MID1" : "MID");
                if (it != given->second.end())
                    mid = static_cast<std::int64_t>(it->second);
            }
            ids.insert(mid);
        }
    }
    for (const std::int64_t pid : mProps[kOp2wPbeam])
        ids.insert(static_cast<std::int64_t>(op2w_array_scalar(mArrays, pid, "MID", 1)));
    for (const std::int64_t pid : mProps[kOp2wPbarl])
        ids.insert(static_cast<std::int64_t>(op2w_array_scalar(mPbarl, pid, "MID", 1)));
    for (const std::int64_t pid : mProps[kOp2wPbeaml])
        ids.insert(static_cast<std::int64_t>(op2w_array_scalar(mPbeaml, pid, "MID", 1)));
    for (const std::int64_t pid : mProps[kOp2wPcompg]) {
        const std::vector<double>& plies = mPcompg.at(pid).at("PLY");
        for (std::size_t j = 1; j < plies.size(); j += 5)
            ids.insert(static_cast<std::int64_t>(plies[j]));
    }
    for (const auto& [mid, card] : given_cards)
        ids.insert(mid);
    if (ids.empty())
        ids.insert(1);
    static const struct {
        const char* mCard;
        std::int32_t mK1, mK2, mK3;
        std::size_t mSize;
    } materials[] = {{"MAT1", 103, 1, 77, 12},    {"MAT2", 203, 2, 78, 17},
                     {"MAT4", 2103, 21, 234, 11}, {"MAT5", 2203, 22, 235, 10},
                     {"MAT8", 2503, 25, 288, 19}, {"MAT9", 2603, 26, 300, 35}};
    std::vector<std::string> records;
    for (const auto& k : materials) {
        std::string rows;
        for (const std::int64_t mid : ids) {
            const auto at = given_cards.find(mid);
            if ((at == given_cards.end() ? "MAT1" : at->second) != k.mCard)
                continue;
            Op2wRowBuf w(k.mSize);
            w.I(0, mid);
            const auto given = mValues.find({k.mCard, mid});
            for (const Op2wValueMember& m : op2w_value_card(k.mCard).mMembers) {
                double v = m.mDefault;
                if (given != mValues.end()) {
                    const auto it = given->second.find(m.mName);
                    if (it != given->second.end())
                        v = it->second;
                }
                if (m.mInt)
                    w.I(m.mWord, static_cast<std::int64_t>(v));
                else
                    w.F(m.mWord, v);
            }
            w.Append(rows);
        }
        if (!rows.empty())
            records.push_back(op2w_key(k.mK1, k.mK2, k.mK3) + rows);
    }
    records.push_back(op2w_key(65535, 65535, 65535));
    return op2w_table("MPT", records);
}

}  // namespace meshioplusplus::detail::op2_detail
