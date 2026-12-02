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
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/formats/ip.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_utils.hpp"

namespace meshioplusplus {

namespace {

std::string ip_strip(const std::string& s) {
    return meshioplusplus::detail::TextUtils::Trim(s, meshioplusplus::detail::TextUtils::kSpaceTabCr);
}

}  // namespace

Mesh read_ip(const std::string& rPath) {
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    const auto lines = detail::split_lines(source.View());

    // header: first four non-empty lines -> version, dim, npoint, ncomp
    std::vector<int> ints;
    std::size_t idx = 0;
    while (ints.size() < 4 && idx < lines.size()) {
        std::string s = ip_strip(std::string(lines[idx++]));
        if (!s.empty()) {
            detail::TextStream iss(s);
            int v = 0;
            iss >> v;
            ints.push_back(v);
        }
    }
    if (ints.size() < 4)
        throw ReadError("IP: malformed header");
    int dim = ints[1];
    int ncomp = ints[3];
    if (dim < 1 || dim > 3)
        throw ReadError("IP: dimension must be 1, 2 or 3");
    if (ncomp < 0)
        throw ReadError("IP: negative component count");

    std::vector<std::string> names;
    while (static_cast<int>(names.size()) < ncomp && idx < lines.size()) {
        std::string s = ip_strip(std::string(lines[idx++]));
        if (!s.empty())
            names.push_back(s);
    }

    // remaining tokens (treat '(' ')' as whitespace) form (dim + ncomp)
    // column-major sections of npoint reals each.
    std::vector<double> flat;
    for (; idx < lines.size(); ++idx) {
        std::string s(lines[idx]);
        for (char& c : s)
            if (c == '(' || c == ')')
                c = ' ';
            else if (c == 'D' || c == 'd')
                c = 'E';
        detail::TextStream iss(s);
        std::string tok;
        while (iss >> tok)
            flat.push_back(detail::parse_double(tok));
    }

    if (static_cast<int>(names.size()) != ncomp)
        throw ReadError("IP: fewer component names than components");
    // The coordinates at least must be there: dim sections of npoint reals.
    const std::size_t npoint =
        detail::checked_count(ints[2], flat.size() / static_cast<std::size_t>(dim), "IP", "point");
    std::size_t nsec = static_cast<std::size_t>(dim + ncomp);
    auto section = [&](std::size_t s, std::size_t i) -> double {
        std::size_t p = s * npoint + i;
        return p < flat.size() ? flat[p] : 0.0;
    };

    Mesh mesh;
    NDArray pts(DType::Float64, {npoint, static_cast<std::size_t>(dim)});
    for (std::size_t i = 0; i < npoint; ++i)
        for (int d = 0; d < dim; ++d) {
            const double v = section(static_cast<std::size_t>(d), i);
            pts.As<double>()[i * static_cast<std::size_t>(dim) + static_cast<std::size_t>(d)] =
                v;  // NOSONAR(cpp:S3519)
        }
    mesh.AssignPoints(std::move(pts));

    for (int c = 0; c < ncomp; ++c) {
        NDArray vals(DType::Float64, {npoint});
        for (std::size_t i = 0; i < npoint; ++i)
            vals.As<double>()[i] = section(static_cast<std::size_t>(dim + c), i);
        mesh.AddPointData(names[static_cast<std::size_t>(c)], std::move(vals));
    }
    (void)nsec;
    return mesh;
}

void write_ip(const std::string& rPath, const Mesh& rMesh) {
    auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + rPath);

    const std::size_t n = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();
    const NDArray& points = rMesh.Points();

    // flatten point_data into scalar component columns
    std::vector<std::string> names;
    std::vector<std::vector<double>> columns;
    for (const auto& name : rMesh.PointDataNames()) {
        const NDArray& arr = rMesh.PointData(name);
        const detail::DoubleView values(arr);
        std::size_t nc = n ? arr.Size() / n : 0;
        if (nc <= 1) {
            names.push_back(name);
            std::vector<double> col(n);
            for (std::size_t i = 0; i < n; ++i)
                col[i] = values[i];
            columns.push_back(std::move(col));
        } else {
            for (std::size_t c = 0; c < nc; ++c) {
                names.push_back(name + "_" + std::to_string(c));
                std::vector<double> col(n);
                for (std::size_t i = 0; i < n; ++i)
                    col[i] = values[i * nc + c];
                columns.push_back(std::move(col));
            }
        }
    }

    f << "3\n" << dim << "\n" << n << "\n" << columns.size() << "\n";
    for (const auto& name : names)
        f << name << "\n";
    char buf[64];
    auto write_section = [&](const std::vector<double>& col) {
        f << "(";
        for (std::size_t i = 0; i < col.size(); ++i) {
            detail::snprintf_c(buf, sizeof(buf), "%.16g", col[i]);
            f << (i ? "\n" : "") << buf;
        }
        f << "\n)\n";
    };
    const detail::DoubleView point_values(points);
    for (std::size_t d = 0; d < dim; ++d) {
        std::vector<double> col(n);
        for (std::size_t i = 0; i < n; ++i)
            col[i] = point_values[i * dim + d];
        write_section(col);
    }
    for (const auto& col : columns)
        write_section(col);
}

}  // namespace meshioplusplus
