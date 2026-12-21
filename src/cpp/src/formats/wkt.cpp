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
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/formats/wkt.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/exact_weld.hpp"
#include "../detail/open_source.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

inline bool wkt_is_space(char c) noexcept {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\f' || c == '\v';
}

// Parse whitespace-separated coordinates from [pBegin, pEnd) directly into
// rCoords (padded to 4 doubles) without allocating a stream or token string.
// Returns the number of coordinates parsed (0 if blank).
std::size_t wkt_parse_point(const char* pBegin, const char* pEnd, std::array<double, 4>& rOut) {
    rOut = {0.0, 0.0, 0.0, 0.0};
    std::size_t count = 0;
    const char* p = pBegin;
    while (p < pEnd) {
        while (p < pEnd && wkt_is_space(*p))
            ++p;
        if (p >= pEnd)
            break;
        const char* tok_start = p;
        while (p < pEnd && !wkt_is_space(*p))
            ++p;
        if (count >= 4)
            throw ReadError("WKT point has more than four coordinates");
        const std::size_t len = static_cast<std::size_t>(p - tok_start);
        if (len < 64) {
            char buf[64];
            std::copy(tok_start, p, buf);
            buf[len] = '\0';
            const char* end = nullptr;
            rOut[count++] = detail::parse_double(buf, end);
        } else {
            const std::string tok(tok_start, len);
            rOut[count++] = detail::parse_double(tok);
        }
    }
    return count;
}

}  // namespace

Mesh read_wkt(const std::string& rPath) {
    const detail::FileSource s_source = detail::open_source(rPath, "Could not open file: " + rPath);
    const std::string_view s = s_source.View();

    // Must be a TIN.
    const std::size_t tin = s.find("TIN");
    if (tin == std::string::npos)
        throw ReadError("Invalid WKT TIN");

    // Every vertex tuple as written (at most four coordinates, XYZM, padded),
    // its dimensionality, and how many each triangle's linestring holds; the
    // weld that numbers them runs once all are read.
    std::vector<double> coords;
    std::vector<std::uint8_t> dims;
    std::vector<std::size_t> ring_sizes;
    std::vector<std::array<std::int64_t, 3>> tris;

    // Each triangle's linestring lives at parenthesis depth 3
    // (TIN -> depth 1, triangle -> depth 2, linestring -> depth 3); parse
    // directly from spans of `s` without copying substrings or allocating
    // per-point vectors/streams (roadmap 5.44.1).
    {
        int depth = 0;
        std::size_t span_begin = 0;
        bool capturing = false;
        std::array<double, 4> pt{};
        const char* base = s.data();
        for (std::size_t i = tin; i < s.size(); ++i) {
            const char c = s[i];
            if (c == '(') {
                ++depth;
                if (depth == 3) {
                    capturing = true;
                    span_begin = i + 1;
                }
            } else if (c == ')') {
                if (depth == 3 && capturing) {
                    capturing = false;
                    std::size_t count = 0;
                    std::size_t start = span_begin;
                    while (start <= i) {
                        std::size_t comma = start;
                        while (comma < i && s[comma] != ',')
                            ++comma;
                        const std::size_t dim = wkt_parse_point(base + start, base + comma, pt);
                        if (dim > 0) {
                            dims.push_back(static_cast<std::uint8_t>(dim));
                            coords.insert(coords.end(), pt.begin(), pt.end());
                            ++count;
                        }
                        if (comma == i)
                            break;
                        start = comma + 1;
                    }
                    ring_sizes.push_back(count);
                }
                --depth;
            }
        }
    }

    // Exact-value weld (`==`: -0.0 meets +0.0, a NaN meets nothing), first
    // appearance first -- the numbering the per-vertex hash map gave.
    const std::size_t nverts = dims.size();
    std::vector<detail::ExactWeldKey> keys(nverts);
    for (std::size_t i = 0; i < nverts; ++i)
        keys[i] = detail::exact_weld_key(coords.data() + i * 4, dims[i],
                                         detail::ExactWeldMode::Values, i);
    const detail::ExactWeld weld = detail::exact_weld_keys(keys);

    tris.reserve(ring_sizes.size());
    std::size_t at = 0;
    for (const std::size_t count : ring_sizes) {
        const std::int64_t* idxs = weld.mIdOfRow.data() + at;
        at += count;
        if (count != 4 || idxs[0] != idxs[3])
            throw ReadError("WKT triangle is not a closed linestring");
        tris.push_back({idxs[0], idxs[1], idxs[2]});
    }

    // Points: all must share a dimensionality.
    const std::size_t npts = weld.NumIds();
    const std::size_t dim = npts == 0 ? 3 : dims[weld.mFirstRow[0]];
    for (std::size_t id = 0; id < npts; ++id)
        if (dims[weld.mFirstRow[id]] != dim)
            throw ReadError("WKT points have mixed dimensionality");

    Mesh mesh;
    NDArray pts(DType::Float64, {npts, dim});
    double* pp = pts.As<double>();
    for (std::size_t id = 0; id < npts; ++id) {
        const std::size_t row = weld.mFirstRow[id];
        for (std::size_t j = 0; j < dim; ++j)
            pp[id * dim + j] = coords[row * 4 + j];  // NOSONAR(cpp:S3519)
    }
    mesh.AssignPoints(std::move(pts));

    NDArray data(DType::Int64, {tris.size(), 3});
    std::int64_t* dp = data.As<std::int64_t>();
    for (std::size_t i = 0; i < tris.size(); ++i)
        for (int j = 0; j < 3; ++j)
            dp[i * 3 + static_cast<std::size_t>(j)] =
                tris[i][static_cast<std::size_t>(j)];  // NOSONAR(cpp:S3519)
    mesh.AddCellBlock("triangle", std::move(data));

    return mesh;
}

void write_wkt(const std::string& rPath, const Mesh& rMesh) {
    auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + rPath);

    const NDArray& points = rMesh.Points();
    const std::size_t dim = rMesh.PointDim();
    const detail::DoubleView point_values(points);

    auto point_str = [&](std::int64_t p) {
        std::string out;
        char buf[32];
        for (std::size_t j = 0; j < dim; ++j) {
            detail::snprintf_c(buf, sizeof(buf), "%.17g",
                               point_values[static_cast<std::size_t>(p) * dim + j]);
            if (j)
                out += " ";
            out += buf;
        }
        return out;
    };

    f << "TIN (";
    std::string joiner;
    for (const auto cb : rMesh.CellRange()) {
        if (cb.Type() != "triangle")
            continue;
        const NDArray& conn_array = cb.Conn();
        const std::size_t ncols = detail::cols(conn_array);
        const std::size_t n = cb.NumCells();
        const detail::Int64View conn(conn_array);
        for (std::size_t r = 0; r < n; ++r) {
            std::int64_t a = conn[r * ncols + 0];
            std::int64_t b = conn[r * ncols + 1];
            std::int64_t c = conn[r * ncols + 2];
            std::string sa = point_str(a);
            f << joiner << "((" << sa << ", " << point_str(b) << ", " << point_str(c) << ", " << sa
              << "))";
            joiner = ", ";
        }
    }
    f << ")";
}

}  // namespace meshioplusplus
