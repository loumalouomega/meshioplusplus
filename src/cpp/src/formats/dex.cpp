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
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/formats/dex.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/open_source.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/fortran_number.hpp"

namespace meshioplusplus {

namespace {

constexpr int kDim = 3;  // DEX coordinates are always x y z

// Extract `KEY = value` from a header string.
std::string header_value(const std::string& rText, const std::string& rKey) {
    std::size_t p = rText.find(rKey);
    if (p == std::string::npos)
        return {};
    p = rText.find('=', p);
    if (p == std::string::npos)
        return {};
    ++p;
    while (p < rText.size() && (rText[p] == ' ' || rText[p] == '\t'))
        ++p;
    std::size_t e = p;
    while (e < rText.size() && rText[e] != ' ' && rText[e] != '\t' && rText[e] != '#' &&
           rText[e] != '\r' && rText[e] != '\n')
        ++e;
    return rText.substr(p, e - p);
}

// Preserve the reader's lenient numeric prefix and D-exponent normalization
// without copying each ordinary numeric token into an owning string.
double dex_real_token(std::string_view Text) {
    if (Text.find_first_of("Dd") == std::string_view::npos)
        return detail::parse_double_prefix(Text);
    char text_buf[96];
    std::string large;
    char* first = nullptr;
    if (Text.size() < sizeof text_buf) {
        Text.copy(text_buf, Text.size());
        text_buf[Text.size()] = '\0';
        first = text_buf;
    } else {
        large.assign(Text);
        first = large.data();
    }
    detail::fortran_exponent_to_e(first, Text.size());
    const char* end = nullptr;
    return detail::parse_double(first, end);
}

}  // namespace

Mesh read_dex(const std::string& rPath) {
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    auto lines = detail::split_lines(source.View());
    for (auto& line : lines) {
        // Files written in text mode on Windows use CRLF; the file is opened
        // in binary mode here (no newline translation) and std::getline only
        // splits on '\n', so strip a trailing '\r' explicitly.
        if (!line.empty() && line.back() == '\r')
            line.remove_suffix(1);
    }

    // header = first two non-empty lines
    std::vector<std::string_view> header;
    std::size_t body_start = 0;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (lines[i].find_first_not_of(" \t\r") != std::string::npos)
            header.push_back(lines[i]);
        if (header.size() == 2) {
            body_start = i + 1;
            break;
        }
    }
    std::string head(header.empty() ? std::string_view() : header[0]);
    if (header.size() > 1)
        head += " " + std::string(header[1]);

    std::string field = header_value(head, "FORMULA");
    if (field.empty())
        field = "dex:field";
    std::string ncomp_s = header_value(head, "NB_COMP");
    std::string npoint_s = header_value(head, "NB_POINT");
    int ncomp = ncomp_s.empty() ? 1 : static_cast<int>(detail::strtoll_token(ncomp_s));
    if (ncomp < 1)
        ncomp = 1;
    std::size_t npoint =
        npoint_s.empty() ? 0 : static_cast<std::size_t>(detail::strtoll_token(npoint_s));

    std::vector<std::vector<double>> rows;
    std::vector<std::string_view> tokens;
    for (std::size_t i = body_start; i < lines.size(); ++i) {
        detail::split_blanks(lines[i], tokens);
        std::vector<double> r;
        for (const auto token : tokens) {
            // The numeric prefix is lenient (`1.5e3,` reads), but a token that
            // does not start like a number is not a DEX row: refused, as the
            // Python twin's float() refuses it, rather than read as 0.
            // `nan` and `inf` (signed or not) are what the writers emit for those.
            const std::string_view body =
                token.front() == '-' || token.front() == '+' ? token.substr(1) : token;
            const char lead = body.empty() ? '\0' : body.front();
            const auto starts_with_ci = [&body](std::string_view Word) {
                if (body.size() < Word.size())
                    return false;
                for (std::size_t k = 0; k < Word.size(); ++k)
                    if ((body[k] | 0x20) != Word[k])
                        return false;
                return true;
            };
            const bool special = starts_with_ci("nan") || starts_with_ci("inf");
            if (!((lead >= '0' && lead <= '9') || lead == '.' || special))
                throw ReadError("DEX: line " + std::to_string(i + 1) +
                                ": not a number: " + std::string(token.substr(0, 32)));
            r.push_back(dex_real_token(token));
        }
        if (!r.empty())
            rows.push_back(std::move(r));
        if (npoint && rows.size() >= npoint)
            break;
    }
    std::size_t n = rows.size();

    Mesh mesh;
    NDArray pts(DType::Float64, {n, static_cast<std::size_t>(kDim)});
    for (std::size_t r = 0; r < n; ++r)
        for (int c = 0; c < kDim; ++c)
            pts.As<double>()[r * kDim + static_cast<std::size_t>(c)] =  // NOSONAR(cpp:S3519)
                c < static_cast<int>(rows[r].size()) ? rows[r][static_cast<std::size_t>(c)] : 0.0;
    mesh.AssignPoints(std::move(pts));

    std::size_t nc = static_cast<std::size_t>(ncomp);
    // Components beyond the widest row would be all zeros: a corrupt count,
    // and one that would otherwise size the array.
    std::size_t widest = 0;
    for (const auto& r : rows)
        widest = std::max(widest, r.size());
    if (n > 0 && nc > std::max<std::size_t>(widest, kDim) - kDim && nc > 1)
        throw ReadError("DEX: NB_COMP exceeds the values on any row");
    NDArray vals = nc == 1 ? NDArray(DType::Float64, {n}) : NDArray(DType::Float64, {n, nc});
    for (std::size_t r = 0; r < n; ++r)
        for (std::size_t c = 0; c < nc; ++c) {
            std::size_t src = kDim + c;
            vals.As<double>()[r * nc + c] = src < rows[r].size() ? rows[r][src] : 0.0;
        }
    mesh.AddPointData(field, std::move(vals));
    return mesh;
}

void write_dex(const std::string& rPath, const Mesh& rMesh) {
    auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + rPath);

    auto names = rMesh.PointDataNames();
    if (names.empty())
        throw WriteError("DEX write needs a nodal field in point_data");
    const std::string& field = names.front();
    const NDArray& arr = rMesh.PointData(field);

    const std::size_t n = rMesh.NumPoints();
    const std::size_t pdim = rMesh.PointDim();
    const NDArray& points = rMesh.Points();
    std::size_t ncomp = n ? arr.Size() / n : 0;
    if (ncomp == 0)
        ncomp = 1;

    f << "# NAME = PIECE FORMULA = " << field << "\n";
    f << "NB_REAL = 1 NB_COMP = " << ncomp << " NB_POINT = " << n << " #\n";
    char buf[64];
    const detail::DoubleView point_values(points);
    const detail::DoubleView arr_values(arr);
    for (std::size_t r = 0; r < n; ++r) {
        for (int c = 0; c < kDim; ++c) {
            double v = c < static_cast<int>(pdim)
                           ? point_values[r * pdim + static_cast<std::size_t>(c)]
                           : 0.0;
            detail::snprintf_c(buf, sizeof(buf), "%.16g", v);
            f << buf << (c + 1 < kDim ? " " : "");
        }
        for (std::size_t c = 0; c < ncomp; ++c) {
            detail::snprintf_c(buf, sizeof(buf), " %.16g", arr_values[r * ncomp + c]);
            f << buf;
        }
        f << "\n";
    }
}

}  // namespace meshioplusplus
