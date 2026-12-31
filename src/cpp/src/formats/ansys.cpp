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
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <optional>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/ansys.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/face_mesh.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/text_cursor.hpp"
#include "face_cells_common.hpp"
#include "../detail/fluent_case.hpp"
#include "../detail/fluent_variables.hpp"
#include "../detail/open_source.hpp"
#include "../detail/typed_view.hpp"

// ANSYS Fluent `.msh` (also TGrid and GAMBIT meshes). A face row lists its
// nodes and the two cells it separates, `n0 .. nk c0 c1` (hexadecimal in
// ASCII), and a cell zone normally declares only a range of cell ids, so volume
// cells are rebuilt from their faces: the right-hand normal of `n0 .. nk`
// points into c0 (in 2-D, walking n0 -> n1 leaves c0 on the left), so a face is
// outward for c1 and reversed for c0. Twin of ansys/_ansys.py.

namespace meshioplusplus {

namespace {

// Cell element types with a fixed node count.
bool fluent_cell_type(std::int64_t ElementType, std::string& rType, int& rNodes) {
    switch (ElementType) {
        case 1:
            rType = "triangle";
            rNodes = 3;
            return true;
        case 2:
            rType = "tetra";
            rNodes = 4;
            return true;
        case 3:
            rType = "quad";
            rNodes = 4;
            return true;
        case 4:
            rType = "hexahedron";
            rNodes = 8;
            return true;
        case 5:
            rType = "pyramid";
            rNodes = 5;
            return true;
        case 6:
            rType = "wedge";
            rNodes = 6;
            return true;
        default:
            return false;
    }
}

// Face element types with a fixed node count; 0 (mixed) and 5 (polygonal)
// rows lead with their node count.
int fluent_face_nodes(std::int64_t FaceType) {
    return (FaceType >= 2 && FaceType <= 4) ? static_cast<int>(FaceType) : 0;
}

using detail::fluent_id_span;
using detail::fluent_offset;
using detail::FluentCellZone;
using detail::FluentFace;
using detail::kFluentInterior;

bool fluent_is_space(char c) {
    return c == ' ' || c == '\t' || c == '\r' || c == '\n';
}

// A Fluent file opens with a section: '(' and its index. Any other file is
// refused from its first bytes, with the message the full read gives, before
// it is read whole -- every `.msh` a Gmsh or FreeFEM file is is offered to this
// reader first (roadmap §3). Undecided while the head is all blanks.
void fluent_refuse_early(const std::string& rPath) {
    auto in = detail::make_classic_ifstream(rPath, std::ios::binary);
    if (!in)
        return;  // the full read reports it
    char head[256];
    in.read(head, sizeof head);
    const std::size_t n = static_cast<std::size_t>(in.gcount());
    std::size_t p = 0;
    while (p < n && fluent_is_space(head[p]))
        ++p;
    if (p == n)
        return;
    std::size_t q = p + 1;
    while (q < n && fluent_is_space(head[q]))
        ++q;
    if (head[p] != '(' || (q < n && !std::isdigit(static_cast<unsigned char>(head[q]))))
        throw ReadError("Fluent: expected a section at byte " + std::to_string(p));
}

struct FluentReader {
    std::string_view mD;
    std::size_t mP = 0;

    explicit FluentReader(std::string_view rD) : mD(rD) {}

    bool Eof() const { return mP >= mD.size(); }
    char At() const { return mD[mP]; }

    void SkipWs() {
        while (mP < mD.size() && fluent_is_space(mD[mP]))
            ++mP;
    }

    // Past `Depth` unmatched closing brackets; quoted text is skipped whole.
    void SkipBalanced(int Depth) {
        while (Depth > 0 && mP < mD.size()) {
            const char c = mD[mP++];
            if (c == '(') {
                ++Depth;
            } else if (c == ')') {
                --Depth;
            } else if (c == '"') {
                const std::size_t q = mD.find('"', mP);
                mP = q == std::string::npos ? mD.size() : q + 1;
            }
        }
    }

    // Past `End of Binary Section NNNN)` if it follows, else past the section's
    // own closing bracket.
    void SkipBinaryTrailer() {
        SkipWs();
        if (mD.compare(mP, 21, "End of Binary Section") == 0) {
            const std::size_t q = mD.find(')', mP);
            mP = q == std::string::npos ? mD.size() : q + 1;
        } else if (mP < mD.size() && mD[mP] == ')') {
            ++mP;
        }
    }

    // Past the two closing brackets after a binary body, the body's and the
    // section's. A case writes `End of Binary Section NNNN` between them, a data
    // file before both.
    void SkipBinaryEnd() {
        SkipWs();
        const bool body_closed = !Eof() && At() == ')';
        if (body_closed)
            ++mP;
        SkipBinaryTrailer();
        if (!body_closed) {
            SkipWs();
            if (!Eof() && At() == ')')
                ++mP;
        }
    }

    // The `(a b c ...)` group after a section index, as hex integers; returns
    // whether a body follows.
    bool Header(std::vector<std::int64_t>& rValues, int Base = 16) {
        SkipWs();
        if (Eof() || At() != '(')
            throw ReadError("Fluent: expected a section header");
        const std::size_t q = mD.find(')', mP);
        if (q == std::string::npos)
            throw ReadError("Fluent: unterminated section header");
        rValues.clear();
        for (std::size_t i = mP + 1; i < q;) {
            while (i < q && fluent_is_space(mD[i]))
                ++i;
            const std::size_t j = i;
            while (i < q && !fluent_is_space(mD[i]))
                ++i;
            if (i > j)
                rValues.push_back(
                    std::strtoll(std::string(mD.substr(j, i - j)).c_str(), nullptr, Base));
        }
        mP = q + 1;
        // A body opens with '(' after nothing but blanks; anything else (a
        // closing bracket, `End of Binary Section`) makes a declaration.
        const std::size_t start = mP;
        SkipWs();
        if (!Eof() && At() == '(') {
            const bool newline_before = mD.find('\n', start) < mP;
            ++mP;
            // meshio's writer puts the body's '(' last on the header line and
            // starts the data on the next line.
            if (!newline_before) {
                if (mD.compare(mP, 2, "\r\n") == 0)
                    mP += 2;
                else if (mP < mD.size() && mD[mP] == '\n')
                    ++mP;
            }
            return true;
        }
        mP = start;
        SkipBinaryTrailer();
        return false;
    }

    std::vector<std::string_view> AsciiBody() {
        const std::size_t q = mD.find(')', mP);
        if (q == std::string::npos)
            throw ReadError("Fluent: unterminated section body");
        std::vector<std::string_view> tokens;
        const std::string_view body(mD.data() + mP, q - mP);
        for (std::size_t i = 0; i < body.size();) {
            while (i < body.size() && fluent_is_space(body[i]))
                ++i;
            const std::size_t j = i;
            while (i < body.size() && !fluent_is_space(body[i]))
                ++i;
            if (i > j)
                tokens.push_back(body.substr(j, i - j));
        }
        mP = q + 1;
        SkipWs();
        if (!Eof() && At() == ')')
            ++mP;
        return tokens;
    }

    // `Count` little-endian values of `Size` bytes (floats when `Float`).
    template <class T>
    std::vector<T> Binary(std::size_t Count) {
        const std::size_t size = Count * sizeof(T);
        if (mP > mD.size() || Count > (mD.size() - mP) / sizeof(T))  // no wrap
            throw ReadError("Fluent: binary section runs past the end of the file");
        std::vector<T> out(Count);
        if (size)
            std::memcpy(out.data(), mD.data() + mP, size);
        mP += size;
        SkipBinaryEnd();
        return out;
    }

    // A mixed binary face body: each row leads with its node count.
    template <class T>
    std::vector<std::int64_t> BinaryMixedFaces(std::size_t Count) {
        std::vector<std::int64_t> values;
        for (std::size_t r = 0; r < Count; ++r) {
            if (mP + sizeof(T) > mD.size())
                throw ReadError("Fluent: binary section runs past the end of the file");
            T n;
            std::memcpy(&n, mD.data() + mP, sizeof(T));
            const std::size_t row = static_cast<std::size_t>(n) + 3;
            // Compared by division: row * sizeof(T) wraps for a corrupt n.
            if (n < 0 || row > (mD.size() - mP) / sizeof(T))
                throw ReadError("Fluent: binary section runs past the end of the file");
            for (std::size_t k = 0; k < row; ++k) {
                T v;
                std::memcpy(&v, mD.data() + mP + k * sizeof(T), sizeof(T));
                values.push_back(static_cast<std::int64_t>(v));
            }
            mP += row * sizeof(T);
        }
        SkipBinaryEnd();
        return values;
    }
};

std::int64_t fluent_hex(std::string_view Tok) {
    return std::strtoll(std::string(Tok).c_str(), nullptr, 16);
}

struct FluentNodeZone {
    std::int64_t mFirst, mLast;
    std::size_t mDim;
    std::vector<double> mPoints;
};

// (nodes, c0, c1) rows of a face body.
void fluent_face_rows(const std::vector<std::int64_t>& rValues, std::size_t Count,
                      std::int64_t FaceType, std::int64_t Zone, std::int64_t Bc,
                      std::vector<FluentFace>& rFaces) {
    const int k = fluent_face_nodes(FaceType);
    std::size_t i = 0;
    for (std::size_t r = 0; r < Count; ++r) {
        const std::size_t n = k ? static_cast<std::size_t>(k)
                                : (i < rValues.size() ? static_cast<std::size_t>(rValues[i++]) : 0);
        // `n` comes from the file (a negative count wraps to a huge size_t), so
        // compare it with what is left rather than adding to `i`.
        const std::size_t left = rValues.size() - i;
        if (n > left || left - n < 2)
            throw ReadError("Fluent: face section shorter than its header");
        FluentFace f{Zone, Bc, rValues[i + n], rValues[i + n + 1], {}};
        f.mNodes.assign(rValues.begin() + static_cast<std::ptrdiff_t>(i),
                        rValues.begin() + static_cast<std::ptrdiff_t>(i + n));
        rFaces.push_back(std::move(f));
        i += n + 2;
    }
}

}  // namespace

namespace {

/// One `.dat` data section: `(300 (sub zone size ntime nphase first last) (values))`.
struct FluentDataSection {
    std::int64_t mSub, mZone, mSize, mFirst, mLast;
    std::vector<double> mValues;
};

/// The data sections of a Fluent `.dat` file (`300` ASCII, `2300` float32, `3300` float64;
/// the header integers are decimal). Every other section is skipped.
std::vector<FluentDataSection> fluent_read_dat(const std::string& rPath) {
    const detail::FileSource source =
        detail::open_source(rPath, "Fluent: could not open data file " + rPath);
    const std::string_view data = source.View();
    FluentReader rd(data);
    std::vector<FluentDataSection> out;
    std::vector<std::int64_t> head;
    while (true) {
        rd.SkipWs();
        if (rd.Eof())
            break;
        if (rd.At() != '(')
            throw ReadError("Fluent: expected a section in the data file at byte " +
                            std::to_string(rd.mP));
        ++rd.mP;
        rd.SkipWs();
        const std::size_t idx0 = rd.mP;
        while (!rd.Eof() && std::isdigit(static_cast<unsigned char>(rd.At())))
            ++rd.mP;
        const std::string index(data.substr(idx0, rd.mP - idx0));
        if (index == "300" || index == "2300" || index == "3300") {
            const bool has_body = rd.Header(head, 10);
            if (head.size() < 7)
                throw ReadError("Fluent: a data section header needs seven integers");
            FluentDataSection s{head[0], head[1], head[2], head[5], head[6], {}};
            const std::size_t count = fluent_id_span(s.mFirst, s.mLast);
            if (s.mSize < 1 || count > data.size() ||
                static_cast<std::uint64_t>(s.mSize) > data.size() / std::max<std::size_t>(count, 1))
                throw ReadError("Fluent: a data section declares more values than the file holds");
            const std::size_t n = count * static_cast<std::size_t>(s.mSize);
            if (has_body) {
                if (index == "300") {
                    for (std::string_view t : rd.AsciiBody())
                        s.mValues.push_back(detail::parse_double(std::string(t)));
                } else if (index == "2300") {
                    for (float x : rd.Binary<float>(n))
                        s.mValues.push_back(x);
                } else {
                    s.mValues = rd.Binary<double>(n);
                }
                if (s.mValues.size() != n)
                    throw ReadError("Fluent: a data section holds " +
                                    std::to_string(s.mValues.size()) + " values, not " +
                                    std::to_string(n));
                out.push_back(std::move(s));
            }
        } else if (index.size() > 2 && (index.rfind("20", 0) == 0 || index.rfind("30", 0) == 0)) {
            std::size_t q = data.find("End of Binary Section", rd.mP);
            q = q == std::string::npos ? q : data.find(')', q);
            rd.mP = q == std::string::npos ? data.size() : q + 1;
        } else {
            rd.SkipBalanced(1);
        }
    }
    return out;
}

}  // namespace

Mesh read_ansys(const std::string& rPath) {
    return read_ansys(rPath, AnsysReadOptions{});
}

Mesh read_ansys(const std::string& rPath, const AnsysReadOptions& rOptions) {
    fluent_refuse_early(rPath);
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    const std::string_view data = source.View();
    FluentReader rd(data);

    std::int64_t dim = 0;
    std::vector<FluentNodeZone> node_zones;
    std::vector<FluentFace> faces;
    std::vector<FluentCellZone> cell_zones;
    struct Legacy {
        std::string mType;
        std::size_t mRows, mCols;
        std::vector<std::int64_t> mConn;
    };
    std::vector<Legacy> legacy;
    std::map<std::int64_t, std::string> names;
    std::map<std::string, std::string> zone_types;
    std::vector<std::int64_t> head;

    while (true) {
        rd.SkipWs();
        if (rd.Eof())
            break;
        const std::size_t start = rd.mP;
        if (rd.At() != '(')
            throw ReadError("Fluent: expected a section at byte " + std::to_string(start));
        ++rd.mP;
        rd.SkipWs();
        const std::size_t idx0 = rd.mP;
        while (!rd.Eof() && std::isdigit(static_cast<unsigned char>(rd.At())))
            ++rd.mP;
        const std::string index(data.substr(idx0, rd.mP - idx0));
        if (index.empty())
            throw ReadError("Fluent: expected a section at byte " + std::to_string(start));
        const std::string prefix = index.size() <= 2 ? "" : index.substr(0, index.size() - 2);
        const std::string core = index.size() <= 2 ? index : index.substr(index.size() - 2);

        if (index == "2") {
            rd.SkipWs();
            const std::size_t q = data.find(')', rd.mP);
            dim = std::strtoll(std::string(data.substr(rd.mP, q - rd.mP)).c_str(), nullptr, 10);
            rd.mP = q == std::string::npos ? data.size() : q + 1;
        } else if (index == "39" || index == "45") {
            // (45 (id type name)(...)): the id is decimal here.
            rd.SkipWs();
            if (!rd.Eof() && rd.At() == '(') {
                const std::size_t q = data.find_first_of("()", rd.mP + 1);
                if (q != std::string::npos) {
                    detail::TextStream iss(data.substr(rd.mP + 1, q - rd.mP - 1));
                    std::int64_t id = 0;
                    std::string type, name;
                    if (iss >> id >> type >> name) {
                        names[id] = name;
                        zone_types[name] = type;
                    }
                }
            }
            rd.SkipBalanced(1);
        } else if ((core == "10" || core == "12" || core == "13") &&
                   (prefix.empty() || prefix == "20" || prefix == "30")) {
            const bool has_body = rd.Header(head);
            if (head.size() < 4)
                continue;
            const std::int64_t zone = head[0], first = head[1], last = head[2];
            const std::size_t count = fluent_id_span(first, last);
            if (has_body && count > data.size())
                throw ReadError("Fluent: a section declares more entries than the file holds");
            auto ints = [&](std::size_t n) {
                std::vector<std::int64_t> v;
                if (prefix == "20") {
                    for (std::int32_t x : rd.Binary<std::int32_t>(n))
                        v.push_back(x);
                } else {
                    v = rd.Binary<std::int64_t>(n);
                }
                return v;
            };
            if (core == "10") {
                if (!has_body)
                    continue;
                const std::size_t nd = head.size() > 4 ? static_cast<std::size_t>(head[4])
                                                       : (dim ? static_cast<std::size_t>(dim) : 3);
                FluentNodeZone z{first, last, nd, {}};
                if (prefix.empty()) {
                    for (std::string_view t : rd.AsciiBody())
                        z.mPoints.push_back(detail::parse_double(std::string(t)));
                } else if (prefix == "20") {
                    for (float x : rd.Binary<float>(count * nd))
                        z.mPoints.push_back(x);
                } else {
                    z.mPoints = rd.Binary<double>(count * nd);
                }
                if (z.mPoints.size() != count * nd)
                    throw ReadError("Fluent: node section size mismatch");
                node_zones.push_back(std::move(z));
            } else if (core == "13") {
                if (!has_body || zone == 0)
                    continue;
                const std::int64_t bc = head[3];
                const std::int64_t face_type = head.size() > 4 ? head[4] : 0;
                std::vector<std::int64_t> values;
                const int k = fluent_face_nodes(face_type);
                if (prefix.empty()) {
                    for (std::string_view t : rd.AsciiBody())
                        values.push_back(fluent_hex(t));
                } else if (k) {
                    values = ints(count * static_cast<std::size_t>(k + 2));
                } else if (prefix == "20") {
                    values = rd.BinaryMixedFaces<std::int32_t>(count);
                } else {
                    values = rd.BinaryMixedFaces<std::int64_t>(count);
                }
                const std::size_t before = faces.size();
                fluent_face_rows(values, count, face_type, zone, bc, faces);
                for (std::size_t inner_k = before; inner_k < faces.size(); ++inner_k)
                    faces[inner_k].mId = first + static_cast<std::int64_t>(inner_k - before);
            } else {
                const std::int64_t zone_type = head[3];
                const std::int64_t element_type = head.size() > 4 ? head[4] : 0;
                std::string type;
                int npc = 1;
                const bool fixed = fluent_cell_type(element_type, type, npc);
                std::vector<std::int64_t> body;
                if (has_body) {
                    if (prefix.empty()) {
                        for (std::string_view t : rd.AsciiBody())
                            body.push_back(fluent_hex(t));
                    } else {
                        body = ints(count * static_cast<std::size_t>(npc));
                    }
                }
                if (zone == 0 || zone_type == 0)
                    continue;  // the global declaration, or a dead zone
                if (has_body && fixed) {
                    if (body.size() != count * static_cast<std::size_t>(npc))
                        throw ReadError("Fluent: cell section size mismatch");
                    legacy.push_back({type, count, static_cast<std::size_t>(npc), std::move(body)});
                } else {
                    cell_zones.push_back({zone, first, last, zone_type});
                }
            }
        } else if (prefix == "20" || prefix == "30") {
            // An unknown binary section: its body is not bracket-balanced.
            std::size_t q = data.find("End of Binary Section", rd.mP);
            q = q == std::string::npos ? q : data.find(')', q);
            rd.mP = q == std::string::npos ? data.size() : q + 1;
        } else {
            rd.SkipBalanced(1);
        }
    }

    if (node_zones.empty())
        throw ReadError("Fluent: no nodes");
    std::int64_t base = node_zones[0].mFirst, top = node_zones[0].mLast;
    std::size_t nd = 0;
    for (const auto& z : node_zones) {
        base = std::min(base, z.mFirst);
        top = std::max(top, z.mLast);
        nd = std::max(nd, z.mDim);
    }
    // Every node, cell and face id range is a count the file declares; none
    // can exceed the file's size in bytes, which bounds the allocations and
    // the loops over the ranges below.
    const std::size_t bytes = detail::file_bytes(rPath);
    const std::size_t npoints =
        detail::checked_count(fluent_id_span(base, top), bytes, "Fluent", "node");
    for (const auto& z : node_zones)
        if (z.mLast < z.mFirst || fluent_id_span(z.mFirst, z.mLast) * z.mDim > z.mPoints.size())
            throw ReadError("Fluent: a node zone holds fewer coordinates than its id range");
    for (const auto& z : cell_zones)
        detail::checked_count(fluent_id_span(z.mFirst, z.mLast), bytes, "Fluent", "cell");
    NDArray pts(DType::Float64, {npoints, nd});
    double* pp = pts.As<double>();
    std::fill(pp, pp + npoints * nd, 0.0);
    for (const auto& z : node_zones)
        for (std::size_t r = 0; r < fluent_id_span(z.mFirst, z.mLast); ++r)
            for (std::size_t c = 0; c < z.mDim; ++c)
                pp[(static_cast<std::size_t>(fluent_offset(z.mFirst, base)) + r) * nd + c] =
                    z.mPoints[r * z.mDim + c];

    if (!legacy.empty()) {
        Mesh mesh;
        mesh.AssignPoints(std::move(pts));
        if (!faces.empty())
            log::warn("Fluent: cells with connectivity bodies; the face sections are ignored");
        for (auto& rc : legacy) {
            NDArray conn(DType::Int64, {rc.mRows, rc.mCols});
            std::int64_t* dp = conn.As<std::int64_t>();
            for (std::size_t k = 0; k < rc.mConn.size(); ++k)
                dp[k] = fluent_offset(rc.mConn[k], base);
            mesh.AddCellBlock(rc.mType, std::move(conn));
        }
        return mesh;
    }
    if (dim == 0)
        dim = static_cast<std::int64_t>(nd);

    detail::FluentCase fluent;
    fluent.mDim = dim;
    fluent.mBase = base;
    fluent.mPoints = std::move(pts);
    fluent.mFaces = std::move(faces);
    fluent.mCellZones = std::move(cell_zones);
    fluent.mNames = std::move(names);
    fluent.mZoneTypes = std::move(zone_types);
    detail::FluentIds ids;
    Mesh mesh = detail::build_fluent_mesh(std::move(fluent), ids);

    // The solution data of a `.dat`: by cell id on the cell zones, by face id on the
    // face zones' boundary faces.
    std::string dat = rOptions.mData;
    if (dat.empty() && rOptions.mSiblingData && rPath.size() > 4 &&
        rPath.compare(rPath.size() - 4, 4, ".cas") == 0) {
        const std::string sibling = rPath.substr(0, rPath.size() - 4) + ".dat";
        std::error_code ec;
        if (std::filesystem::is_regular_file(sibling, ec))
            dat = sibling;
    }
    if (!dat.empty()) {
        std::map<std::string, detail::FluentField> fields;
        for (const FluentDataSection& s : fluent_read_dat(dat)) {
            detail::FluentField& f = fields[detail::fluent_variable_name(s.mSub)];
            if (!f.mValues.empty() && f.mWidth != static_cast<std::size_t>(s.mSize))
                throw ReadError("Fluent: data sub-section " + std::to_string(s.mSub) +
                                " changes its number of components");
            f.mWidth = static_cast<std::size_t>(s.mSize);
            const bool on_cells = ids.mCellZones.count(s.mZone) > 0;
            (on_cells ? f.mCell : f.mFace).push_back({s.mFirst, s.mLast, f.mValues.size()});
            f.mValues.insert(f.mValues.end(), s.mValues.begin(), s.mValues.end());
        }
        detail::add_fluent_fields(mesh, ids, fields);
    }
    return mesh;
}

namespace {

std::string fl_hex(std::int64_t V) {
    char buf[24];
    std::snprintf(buf, sizeof(buf), "%llx", static_cast<unsigned long long>(V));
    return buf;
}

// The solution of a case: one section per variable and zone that has values.
void fl_write_dat(const std::string& rPath, const Mesh& rMesh, const detail::FluentOut& rOut,
                  const std::vector<std::string>& rNames, bool Binary) {
    auto fh = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!fh)
        throw WriteError("Could not open file for writing: " + rPath);
    fh << "(0 \"" << detail::provenance_lines(detail::SlotTier::SingleLine)[0] << "\")\n\n";
    fh << "(0 \"Machine Config:\")\n(4 (60 0 0 1 2 4 4 4 8 4 4))\n\n";
    fh << "(0 \"Grid size:\")\n(33 (" << rOut.mCells.size() << " " << rOut.mFaces.size() << " "
       << rMesh.NumPoints() << "))\n\n(0 \"Data:\")\n";
    for (const std::string& name : rNames) {
        const std::int64_t id = detail::fluent_variable_id(name);
        const detail::FluentOutField field = detail::fluent_out_field(rMesh, rOut, name);
        const char* const key = Binary ? (field.mSingle ? "2300" : "3300") : "300";
        for (const bool cells : {true, false}) {
            const std::vector<double>& values = cells ? field.mCells : field.mFaces;
            for (const detail::FluentOutZone& z : cells ? rOut.mCellZones : rOut.mFaceZones) {
                if (!field.Holds(values, z))
                    continue;
                fh << "\n(0 \"" << name << ", " << z.mType << " zone " << z.mId << ", "
                   << z.mLast - z.mFirst + 1 << (cells ? " cells" : " faces") << ":\")\n";
                fh << "(" << key << " (" << id << " " << z.mId << " " << field.mWidth << " 0 1 "
                   << z.mFirst << " " << z.mLast << ")\n(";
                const std::size_t from = static_cast<std::size_t>(z.mFirst - 1) * field.mWidth;
                const std::size_t to = static_cast<std::size_t>(z.mLast) * field.mWidth;
                if (!Binary) {
                    char buf[32];
                    fh << "\n";
                    for (std::size_t k = from; k < to; ++k) {
                        detail::snprintf_c(buf, sizeof(buf), "%.16e", values[k]);
                        fh << buf << ((k + 1 - from) % field.mWidth == 0 ? "\n" : " ");
                    }
                    fh << "))\n";
                    continue;
                }
                for (std::size_t k = from; k < to; ++k) {
                    const double v = values[k];
                    const float f = static_cast<float>(v);
                    if (field.mSingle)
                        fh.write(reinterpret_cast<const char*>(&f), 4);
                    else
                        fh.write(reinterpret_cast<const char*>(&v), 8);
                }
                fh << "\nEnd of Binary Section   " << key << "))\n";
            }
        }
    }
    if (!fh)
        throw WriteError("Fluent: failed writing " + rPath);
}

}  // namespace

void write_ansys(const std::string& rPath, const Mesh& rMesh, bool binary) {
    const detail::FluentOut out = detail::fluent_case_of(rMesh);
    const std::size_t npoints = rMesh.NumPoints(), pdim = rMesh.PointDim();
    const std::size_t odim = static_cast<std::size_t>(out.mDim);
    const detail::DoubleView point_values(rMesh.Points());

    // A case (`.cas`) has its solution in the `.dat` beside it, a `.msh` none.
    std::string data = detail::fluent_data_beside(rPath, "");
    std::vector<std::string> names, unknown;
    if (!data.empty())
        for (const std::string& name : detail::fluent_out_names(rMesh))
            (detail::fluent_variable_id(name) > 0 ? names : unknown).push_back(name);
    detail::fluent_out_report(rMesh, !data.empty(), unknown,
                              "a Fluent data file numbers its variables");
    if (names.empty()) {
        detail::fluent_out_stale(data);
        data.clear();
    }

    // ---- write -------------------------------------------------------------------
    auto fh = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!fh)
        throw WriteError("Could not open file for writing: " + rPath);
    fh << "(1 \"" << detail::provenance_lines(detail::SlotTier::SingleLine)[0] << "\")\n";
    fh << "(2 " << odim << ")\n";
    fh << "(10 (0 1 " << fl_hex(static_cast<std::int64_t>(npoints)) << " 0 " << odim << "))\n";
    fh << "(13 (0 1 " << fl_hex(static_cast<std::int64_t>(out.mFaces.size())) << " 0))\n";
    fh << "(12 (0 1 " << fl_hex(static_cast<std::int64_t>(out.mCells.size())) << " 0))\n";

    // Nodes.
    fh << "(" << (binary ? "3010" : "10") << " (" << fl_hex(out.mNodeZone) << " 1 "
       << fl_hex(static_cast<std::int64_t>(npoints)) << " 1 " << odim << ")"
       << (binary ? "\n(" : "(");
    if (binary) {
        for (std::size_t i = 0; i < npoints; ++i)
            for (std::size_t c = 0; c < odim; ++c) {
                const double v = point_values[i * pdim + c];
                fh.write(reinterpret_cast<const char*>(&v), 8);
            }
        fh << ")\nEnd of Binary Section 3010)\n";
    } else {
        fh << "\n";
        char buf[32];
        for (std::size_t i = 0; i < npoints; ++i) {
            for (std::size_t c = 0; c < odim; ++c) {
                detail::snprintf_c(buf, sizeof(buf), "%.16e", point_values[i * pdim + c]);
                fh << buf << (c + 1 == odim ? "\n" : " ");
            }
        }
        fh << "))\n";
    }

    auto write_ints = [&](const char* pKey, const std::string& rHead,
                          const std::vector<std::vector<std::int64_t>>& rRows) {
        fh << "(" << (binary ? std::string("20") + pKey : std::string(pKey)) << " (" << rHead << ")"
           << (binary ? "\n(" : "(");
        if (binary) {
            for (const auto& row : rRows)
                for (std::int64_t v : row) {
                    if (v > std::numeric_limits<std::int32_t>::max())
                        throw WriteError("Fluent: an id does not fit a binary 32-bit section");
                    const std::int32_t w = static_cast<std::int32_t>(v);
                    fh.write(reinterpret_cast<const char*>(&w), 4);
                }
            fh << ")\nEnd of Binary Section 20" << pKey << ")\n";
            return;
        }
        fh << "\n";
        for (const auto& row : rRows) {
            for (std::size_t k = 0; k < row.size(); ++k)
                fh << fl_hex(row[k]) << (k + 1 == row.size() ? "\n" : " ");
        }
        fh << "))\n";
    };

    for (const detail::FluentOutZone& z : out.mCellZones) {
        const int type = out.ElementType(z);
        const std::string head = fl_hex(z.mId) + " " + fl_hex(z.mFirst) + " " + fl_hex(z.mLast) +
                                 " 1 " + fl_hex(type);
        if (type != 0) {
            fh << "(12 (" << head << "))\n";
            continue;
        }
        std::vector<std::vector<std::int64_t>> rows;
        for (std::int64_t c = z.mFirst; c <= z.mLast; ++c)
            rows.push_back({out.mCellTypes[static_cast<std::size_t>(c - 1)]});
        write_ints("12", head, rows);
    }

    // Face zones: interior (bc 2) first, then the boundary. A zone of one face size
    // lists bare nodes; a mixed one leads each face with its size.
    for (const detail::FluentOutZone& z : out.mFaceZones) {
        const int ftype = out.FaceType(z);
        const std::string head = fl_hex(z.mId) + " " + fl_hex(z.mFirst) + " " + fl_hex(z.mLast) +
                                 " " + fl_hex(z.mCode) + " " + fl_hex(ftype);
        std::vector<std::vector<std::int64_t>> rows;
        for (std::int64_t f = z.mFirst; f <= z.mLast; ++f) {
            const detail::FluentOutFace& face = out.mFaces[static_cast<std::size_t>(f - 1)];
            std::vector<std::int64_t> row;
            if (ftype == 0 || ftype == 5)
                row.push_back(static_cast<std::int64_t>(face.mNodes.size()));
            for (std::int64_t n : face.mNodes)
                row.push_back(n + 1);
            row.push_back(face.mC0);
            row.push_back(face.mC1);
            rows.push_back(std::move(row));
        }
        write_ints("13", head, rows);
    }

    for (const auto* zones : {&out.mCellZones, &out.mFaceZones})
        for (const detail::FluentOutZone& z : *zones)
            fh << "(45 (" << z.mId << " " << z.mType << " " << z.mName << ")())\n";
    if (!fh)
        throw WriteError("Fluent: failed writing " + rPath);
    fh.close();
    if (!data.empty())
        fl_write_dat(data, rMesh, out, names, binary);
}

}  // namespace meshioplusplus
