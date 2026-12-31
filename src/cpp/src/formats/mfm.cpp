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
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/formats/mfm.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

// meshio linear type -> (lnv, lne, lnf)
const std::vector<std::pair<std::string, std::array<int, 3>>>& topology() {
    static const std::vector<std::pair<std::string, std::array<int, 3>>> m = {
        {"line", {2, 1, 0}},  {"triangle", {3, 3, 1}},    {"quad", {4, 4, 1}},
        {"tetra", {4, 6, 4}}, {"hexahedron", {8, 12, 6}}, {"wedge", {6, 9, 5}}};
    return m;
}

std::string type_from_dims(int lnv, int lne, int lnf, int lnn) {
    for (const auto& kv : topology())
        if (kv.second[0] == lnv && kv.second[1] == lne && kv.second[2] == lnf &&
            kv.second[0] == lnn)
            return kv.first;
    throw ReadError("MFM: unsupported (non-linear) element");
}

}  // namespace

Mesh read_mfm(const std::string& rPath) {
    const detail::FileSource source = detail::open_source(rPath, "Could not open file: " + rPath);
    const std::string_view text = source.View();

    // The first line yielding integers is the header, as with stream extraction.
    std::size_t body_pos = 0;
    std::vector<long long> header;
    while (body_pos < text.size()) {
        const std::size_t end = text.find('\n', body_pos);
        const std::size_t stop = end == std::string_view::npos ? text.size() : end;
        detail::TextStream iss(text.substr(body_pos, stop - body_pos));
        body_pos = stop < text.size() ? stop + 1 : stop;
        long long v = 0;
        while (iss >> v)
            header.push_back(v);
        if (!header.empty())
            break;
    }
    if (header.size() < 8)
        throw ReadError("MFM: expected a header of 8 integers");
    const long long nel = header[0], nnod = header[1], nver = header[2];
    const int dim = static_cast<int>(header[3]);
    const int lnn = static_cast<int>(header[4]), lnv = static_cast<int>(header[5]);
    const int lne = static_cast<int>(header[6]), lnf = static_cast<int>(header[7]);

    std::string cell_type = type_from_dims(lnv, lne, lnf, lnn);
    if (lnn != lnv || nnod != nver)
        throw ReadError("MFM: only linear (P1) elements are supported");

    // Views into the source; even discarded reference tokens need no owned string.
    const std::vector<std::string_view> tok = detail::split_blanks(text.substr(body_pos));
    std::size_t pos = 0;
    auto need = [&](std::size_t n) {
        if (n > tok.size() - pos)
            throw ReadError("MFM: unexpected end of file");
    };

    // Sizes from the header are checked against the tokens that follow before
    // any of them sizes an allocation.
    if (nel < 0 || lnv < 1 || nver < 0 || dim < 1 || dim > 3 ||
        static_cast<unsigned long long>(nel) > tok.size() / static_cast<std::size_t>(lnv))
        throw ReadError("MFM: header counts do not match the file");
    need(static_cast<std::size_t>(nel) * static_cast<std::size_t>(lnv));
    NDArray data(DType::Int64, {static_cast<std::size_t>(nel), static_cast<std::size_t>(lnv)});
    for (long long i = 0; i < nel * lnv; ++i) {
        const std::int64_t v = detail::zero_based(detail::strtoll_token(tok[pos++]));
        data.As<std::int64_t>()[i] = v;  // NOSONAR(cpp:S3519)
    }

    // reference arrays (discarded): nrc (dim==3), nra (dim>=2), nrv
    if (dim == 3) {
        need(static_cast<std::size_t>(nel) * static_cast<std::size_t>(lnf));
        pos += static_cast<std::uint64_t>(nel * lnf);
    }
    if (dim >= 2) {
        need(static_cast<std::size_t>(nel) * static_cast<std::size_t>(lne));
        pos += static_cast<std::uint64_t>(nel * lne);
    }
    need(static_cast<std::size_t>(nel) * static_cast<std::size_t>(lnv));
    pos += static_cast<std::uint64_t>(nel * lnv);

    Mesh mesh;
    if (static_cast<unsigned long long>(nver) > tok.size())
        throw ReadError("MFM: vertex count larger than the file");
    need(static_cast<std::size_t>(nver) * static_cast<std::size_t>(dim));
    NDArray pts(DType::Float64, {static_cast<std::size_t>(nver), static_cast<std::size_t>(dim)});
    for (long long i = 0; i < nver * dim; ++i)
        pts.As<double>()[i] = detail::parse_double_prefix(tok[pos++]);  // NOSONAR(cpp:S3519)
    mesh.AssignPoints(std::move(pts));

    NDArray ref(DType::Int64, {static_cast<std::size_t>(nel)});
    need(static_cast<std::size_t>(nel));
    for (long long i = 0; i < nel; ++i)
        ref.As<std::int64_t>()[i] = detail::strtoll_token(tok[pos++]);  // NOSONAR(cpp:S3519)

    mesh.AddCellBlock(cell_type, std::move(data));
    std::vector<NDArray> refs;
    refs.push_back(std::move(ref));
    mesh.AddCellData("mfm:ref", std::move(refs));
    return mesh;
}

void write_mfm(const std::string& rPath, const Mesh& rMesh, const std::string& rFloatFmt) {
    // Single element type only.
    std::string cell_type;
    for (const auto cb : rMesh.CellRange()) {
        if (cell_type.empty())
            cell_type = cb.Type();
        else if (cb.Type() != cell_type)
            throw WriteError("MFM can only write a single element type");
    }
    if (cell_type.empty())
        throw WriteError("MFM: empty mesh");

    const std::array<int, 3>* topo = nullptr;
    for (const auto& kv : topology())
        if (kv.first == cell_type) {
            topo = &kv.second;
            break;
        }
    if (!topo)
        throw WriteError("MFM does not support '" + cell_type + "' cells");
    const int lnv = (*topo)[0], lne = (*topo)[1], lnf = (*topo)[2], lnn = lnv;

    std::size_t nel = 0;
    for (const auto cb : rMesh.CellRange())
        nel += cb.NumCells();
    const std::size_t nver = rMesh.NumPoints();
    const int dim = static_cast<int>(rMesh.PointDim());

    // subdomain
    std::vector<std::int64_t> nsd(nel, 1);
    if (rMesh.HasCellData("mfm:ref")) {
        std::size_t p = 0;
        for (std::size_t b = 0; b < rMesh.CellDataNumBlocks("mfm:ref"); ++b) {
            const NDArray& blk = rMesh.CellData("mfm:ref", b);
            const detail::Int64View blk_values(blk);
            for (std::size_t i = 0; i < blk.Size() && p < nel; ++i)
                nsd[p++] = blk_values[i];
        }
    }

    auto f = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!f)
        throw WriteError("Could not open file for writing: " + rPath);
    f << nel << " " << nver << " " << nver << " " << dim << " " << lnn << " " << lnv << " " << lne
      << " " << lnf << "\n";

    // connectivity (1-based)
    for (const auto cb : rMesh.CellRange()) {
        const NDArray& conn_array = cb.Conn();
        std::size_t n = cb.NumCells();
        std::size_t k = detail::cols(conn_array);
        const detail::Int64View conn(conn_array);
        for (std::size_t r = 0; r < n; ++r) {
            for (std::size_t j = 0; j < k; ++j)
                f << (conn[r * k + j] + 1) << (j + 1 == k ? '\n' : ' ');
        }
    }
    // zero reference arrays
    auto zeros = [&](int cols) {
        for (std::size_t r = 0; r < nel; ++r)
            for (int j = 0; j < cols; ++j)
                f << 0 << (j + 1 == cols ? '\n' : ' ');
    };
    if (dim == 3)
        zeros(lnf);
    if (dim >= 2)
        zeros(lne);
    zeros(lnv);
    // coordinates
    const NDArray& points = rMesh.Points();
    std::string fmt = "%" + rFloatFmt;
    char buf[64];
    const detail::DoubleView point_values(points);
    for (std::size_t i = 0; i < nver; ++i)
        for (int c = 0; c < dim; ++c) {
            detail::snprintf_c(
                buf, sizeof(buf), fmt.c_str(),
                point_values[i * static_cast<std::size_t>(dim) + static_cast<std::size_t>(c)]);
            f << buf << (c + 1 == dim ? '\n' : ' ');
        }
    // subdomain
    for (std::size_t i = 0; i < nel; ++i)
        f << nsd[i] << "\n";
}

}  // namespace meshioplusplus
