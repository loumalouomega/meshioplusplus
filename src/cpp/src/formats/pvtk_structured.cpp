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
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <map>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// External includes
#include "pugixml.hpp"

// Project includes
#include "pindex_common.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/vtk_xml_pieces.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/grid_lattice.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/pvtk_structured.hpp"
#include "meshioplusplus/formats/vti.hpp"
#include "meshioplusplus/formats/vtr.hpp"
#include "meshioplusplus/formats/vts.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;

struct PvsKind {
    const char* mFormat;    ///< "pvti", "pvtr" or "pvts"
    const char* mRoot;      ///< the index's root element and VTKFile type
    const char* mPieceTag;  ///< "ImageData", "RectilinearGrid" or "StructuredGrid"
    const char* mPieceExt;  ///< ".vti", ".vtr" or ".vts"
    Mesh (*mRead)(const std::string&, const ReadOptions&);
    void (*mWrite)(const std::string&, const Mesh&, bool, bool);
};

constexpr PvsKind kPvsImage{"pvti", "PImageData", "ImageData", ".vti", &read_vti, &write_vti};
constexpr PvsKind kPvsRectilinear{"pvtr", "PRectilinearGrid", "RectilinearGrid",
                                  ".vtr", &read_vtr,          &write_vtr};
constexpr PvsKind kPvsStructured{"pvts", "PStructuredGrid", "StructuredGrid",
                                 ".vts", &read_vts,         &write_vts};

using PvsExtent = std::array<std::int64_t, 6>;

PvsExtent pvs_extent(const char* pText, const char* pWhat, const PvsKind& rKind) {
    PvsExtent out{};
    std::size_t n = 0;
    const std::string_view text(pText ? pText : "");
    std::size_t at = 0;
    while (at < text.size()) {
        while (at < text.size() &&
               (text[at] == ' ' || text[at] == '\t' || text[at] == '\n' || text[at] == '\r'))
            ++at;
        if (at >= text.size())
            break;
        std::int64_t v = 0;
        const auto [ptr, ec] = std::from_chars(text.data() + at, text.data() + text.size(), v);
        if (ec != std::errc() || n == 6)
            throw ReadError(std::string("meshio++: ") + rKind.mFormat + ": " + pWhat +
                            " needs six integers");
        out[n++] = v;
        at = static_cast<std::size_t>(ptr - text.data());
    }
    if (n != 6)
        throw ReadError(std::string("meshio++: ") + rKind.mFormat + ": " + pWhat +
                        " needs six integers");
    return out;
}

struct PvsIndex {
    PvsExtent mWhole{};
    std::vector<std::pair<PvsExtent, fs::path>> mPieces;
};

PvsIndex pvs_parse(const PvsKind& rKind, const std::string& rPath) {
    const std::string head = std::string("meshio++: ") + rKind.mFormat + ": ";
    pugi::xml_document doc;
    const pugi::xml_parse_result parsed = doc.load_file(rPath.c_str());
    if (!parsed)
        throw ReadError(head + "could not parse " + rPath + ": " + parsed.description());
    const pugi::xml_node root = doc.child("VTKFile");
    if (!root || std::string(root.attribute("type").as_string()) != rKind.mRoot)
        throw ReadError(head + "expected a VTKFile of type " + rKind.mRoot + ": " + rPath);
    const pugi::xml_node body = root.child(rKind.mRoot);
    if (!body)
        throw ReadError(head + "expected tag '" + rKind.mRoot + "': " + rPath);
    PvsIndex index;
    index.mWhole =
        pvs_extent(body.attribute("WholeExtent").as_string(nullptr), "WholeExtent", rKind);
    for (const pugi::xml_node piece : body.children("Piece")) {
        const fs::path path = pidx::resolve_path(rPath, piece.attribute("Source").as_string(""),
                                                 rKind.mFormat, "Source");
        index.mPieces.emplace_back(
            pvs_extent(piece.attribute("Extent").as_string(nullptr), "a piece's Extent", rKind),
            path);
    }
    return index;
}

/// Global lattice indices of a piece's points (or, @p Cells, its cells), `i`
/// fastest. Twin of `_local_to_global`.
std::vector<std::int64_t> pvs_local_to_global(const PvsExtent& rExt, const PvsExtent& rWhole,
                                              bool Cells) {
    std::array<std::int64_t, 3> n{}, count{}, off{};
    for (std::size_t a = 0; a < 3; ++a) {
        n[a] = rWhole[(2 * a) + 1] - rWhole[2 * a] + 1;
        count[a] = rExt[(2 * a) + 1] - rExt[2 * a] + 1;
        off[a] = rExt[2 * a] - rWhole[2 * a];
        if (Cells) {
            n[a] = std::max<std::int64_t>(n[a] - 1, 1);
            count[a] = std::max<std::int64_t>(count[a] - 1, 1);
        }
    }
    std::vector<std::int64_t> out;
    if (count[0] < 1 || count[1] < 1 || count[2] < 1)
        return out;
    out.reserve(static_cast<std::size_t>(count[0] * count[1] * count[2]));
    for (std::int64_t k = 0; k < count[2]; ++k)
        for (std::int64_t j = 0; j < count[1]; ++j)
            for (std::int64_t i = 0; i < count[0]; ++i)
                out.push_back((i + off[0]) + (n[0] * ((j + off[1]) + (n[1] * (k + off[2])))));
    return out;
}

/// Rows of @p rSrc scattered into @p rDst at @p rRows (same dtype and row shape).
void pvs_scatter(NDArray& rDst, const NDArray& rSrc, const std::vector<std::int64_t>& rRows) {
    const std::size_t rows = rSrc.Shape().empty() ? 0 : rSrc.Shape()[0];
    const std::size_t width = rows ? rSrc.Nbytes() / rows : 0;
    const std::byte* src = rSrc.Data();
    std::byte* dst = rDst.Data();
    for (std::size_t r = 0; r < rows && r < rRows.size(); ++r)
        std::memcpy(dst + (static_cast<std::size_t>(rRows[r]) * width), src + (r * width), width);
}

/// A zero array of @p Rows rows shaped and typed as @p rLike's rows.
NDArray pvs_zeros_like(const NDArray& rLike, std::size_t Rows) {
    std::vector<std::size_t> shape = rLike.Shape();
    if (shape.empty())
        shape.push_back(Rows);
    else
        shape[0] = Rows;
    return {rLike.Dtype(), shape};
}

Mesh pvs_read(const PvsKind& rKind, const std::string& rPath, const ReadOptions& rOpts) {
    const std::string head = std::string("meshio++: ") + rKind.mFormat + ": ";
    const PvsIndex index = pvs_parse(rKind, rPath);
    const ReadOptions child = pidx::child_options(rOpts);
    std::array<std::int64_t, 3> n{};
    for (std::size_t a = 0; a < 3; ++a)
        n[a] = index.mWhole[(2 * a) + 1] - index.mWhole[2 * a] + 1;
    if (n[0] < 1 || n[1] < 1 || n[2] < 1)
        throw ReadError(head + "WholeExtent holds no points");
    if (rOpts.mPieceSet) {
        if (index.mPieces.empty())
            throw ReadError(head + "piece " + std::to_string(rOpts.mPiece) +
                            " is out of range; the index has 0 piece(s)");
        return rKind.mRead(index.mPieces[rOpts.ResolvePiece(index.mPieces.size())].second.string(),
                           child);
    }

    const auto num_points = static_cast<std::size_t>(n[0] * n[1] * n[2]);
    NDArray points(DType::Float64, {num_points, 3});
    std::vector<char> placed(num_points, 0);
    std::map<std::string, NDArray> point_data, cell_data;

    std::vector<std::int64_t> conn, offsets, types;
    detail::vtk_structured_cells(n, conn, offsets, types, /*VolumeOnly=*/false);
    const std::size_t num_cells = types.size();
    int axes = 0;
    for (const std::int64_t v : n)
        axes += v > 1 ? 1 : 0;
    static constexpr const char* cell_type_names[] = {"vertex", "line", "quad", "hexahedron"};
    const std::size_t width = std::size_t{1} << axes;

    Mesh out;
    std::vector<Region> regions;
    for (std::size_t number = 0; number < index.mPieces.size(); ++number) {
        const auto& [ext, path] = index.mPieces[number];
        const Mesh piece = rKind.mRead(path.string(), child);
        const std::vector<std::int64_t> gp = pvs_local_to_global(ext, index.mWhole, false);
        if (piece.NumPoints() != gp.size())
            throw ReadError(head + "piece '" + path.string() + "' has " +
                            std::to_string(piece.NumPoints()) + " points but its Extent holds " +
                            std::to_string(gp.size()));
        for (const std::int64_t g : gp)
            if (g < 0 || static_cast<std::size_t>(g) >= num_points)
                throw ReadError(head + "piece '" + path.string() +
                                "' has an Extent outside WholeExtent");
        {
            const detail::DoubleView pv(piece.Points());
            const std::size_t dim = piece.PointDim();
            double* dst = points.As<double>();
            for (std::size_t r = 0; r < gp.size(); ++r) {
                const auto g = static_cast<std::size_t>(gp[r]);
                for (std::size_t c = 0; c < 3; ++c)
                    dst[(g * 3) + c] = c < dim ? pv[(r * dim) + c] : 0.0;
                placed[g] = 1;
            }
        }
        for (const std::string& name : piece.PointDataNames()) {
            const NDArray& arr = piece.PointData(name);
            auto it = point_data.find(name);
            if (it == point_data.end())
                it = point_data.emplace(name, pvs_zeros_like(arr, num_points)).first;
            if (it->second.Dtype() == arr.Dtype() &&
                it->second.Nbytes() / num_points == (gp.empty() ? 0 : arr.Nbytes() / gp.size()))
                pvs_scatter(it->second, arr, gp);
        }
        if (piece.NumCellBlocks() == 0)
            continue;
        const std::vector<std::int64_t> gc = pvs_local_to_global(ext, index.mWhole, true);
        if (gc.size() != piece.Cells(0).NumCells())
            continue;
        for (const std::string& name : piece.CellDataNames()) {
            if (piece.CellDataNumBlocks(name) == 0)
                continue;
            const NDArray& arr = piece.CellData(name, 0);
            auto it = cell_data.find(name);
            if (it == cell_data.end())
                it = cell_data.emplace(name, pvs_zeros_like(arr, num_cells)).first;
            if (it->second.Dtype() == arr.Dtype() &&
                it->second.Nbytes() / std::max<std::size_t>(num_cells, 1) ==
                    (gc.empty() ? 0 : arr.Nbytes() / gc.size()))
                pvs_scatter(it->second, arr, gc);
        }
        NDArray entries(DType::Int64, {gc.size()});
        std::vector<std::int64_t> sorted = gc;
        std::sort(sorted.begin(), sorted.end());
        std::memcpy(entries.Data(), sorted.data(), sorted.size() * sizeof(std::int64_t));
        regions.emplace_back("piece_" + std::to_string(number), RegionKind::Cell, -1,
                             static_cast<std::int64_t>(number), std::move(entries));
    }
    for (const char p : placed)
        if (!p)
            throw ReadError(head + "the pieces do not cover WholeExtent");

    out.AssignPoints(std::move(points));
    for (auto& [name, arr] : point_data)
        out.AddPointData(name, std::move(arr));
    if (num_cells) {
        NDArray cells(DType::Int64, {num_cells, width});
        std::memcpy(cells.Data(), conn.data(), conn.size() * sizeof(std::int64_t));
        out.AddCellBlock(cell_type_names[axes], std::move(cells));
        for (auto& [name, arr] : cell_data) {
            std::vector<NDArray> blocks;
            blocks.push_back(std::move(arr));
            out.AddCellData(name, std::move(blocks));
        }
    }
    for (Region& region : regions)
        out.AddRegion(std::move(region));
    return out;
}

NDArray pvs_gather(const NDArray& rSrc, const std::vector<std::int64_t>& rRows) {
    const std::size_t src_rows = rSrc.Shape().empty() ? 0 : rSrc.Shape()[0];
    const std::size_t width = src_rows ? rSrc.Nbytes() / src_rows : 0;
    NDArray out = pvs_zeros_like(rSrc, rRows.size());
    const std::byte* src = rSrc.Data();
    std::byte* dst = out.Data();
    for (std::size_t r = 0; r < rRows.size(); ++r) {
        const auto sr = static_cast<std::size_t>(rRows[r]);
        if (sr < src_rows && width > 0)
            std::memcpy(dst + (r * width), src + (sr * width), width);
    }
    return out;
}

/// If `rMesh` carries `cell_data["partition:part"]` with >= 2 parts where every part is a
/// complete axis-aligned cell box of `rSpec`, return each part's point extent in `WholeExtent`
/// coordinates (sorted by part id); otherwise return empty (caller writes one piece).
std::vector<PvsExtent> pvs_part_boxes(const Mesh& rMesh, const detail::LatticeSpec& rSpec) {
    if (!rMesh.HasCellData(detail::kPartitionPart) || rMesh.NumCellBlocks() != 1 ||
        rMesh.CellDataNumBlocks(detail::kPartitionPart) == 0)
        return {};
    const std::int64_t cx = std::max<std::int64_t>(rSpec.mDims[0], 1);
    const std::int64_t cy = std::max<std::int64_t>(rSpec.mDims[1], 1);
    const std::int64_t cz = std::max<std::int64_t>(rSpec.mDims[2], 1);
    const auto n_cells = static_cast<std::size_t>(cx * cy * cz);
    const NDArray& part_arr = rMesh.CellData(detail::kPartitionPart, 0);
    if (rMesh.Cells(0).NumCells() != n_cells || part_arr.Size() != n_cells)
        return {};

    struct Box {
        std::int64_t mLo[3]{INT64_MAX, INT64_MAX, INT64_MAX};
        std::int64_t mHi[3]{INT64_MIN, INT64_MIN, INT64_MIN};
        std::int64_t mCount = 0;
    };
    std::map<std::int64_t, Box> boxes;
    const detail::Int64View parts(part_arr);
    for (std::int64_t k = 0; k < cz; ++k) {
        for (std::int64_t j = 0; j < cy; ++j) {
            for (std::int64_t i = 0; i < cx; ++i) {
                const auto idx = static_cast<std::size_t>(i + (cx * (j + (cy * k))));
                Box& b = boxes[parts[idx]];
                b.mLo[0] = std::min(b.mLo[0], i);
                b.mHi[0] = std::max(b.mHi[0], i);
                b.mLo[1] = std::min(b.mLo[1], j);
                b.mHi[1] = std::max(b.mHi[1], j);
                b.mLo[2] = std::min(b.mLo[2], k);
                b.mHi[2] = std::max(b.mHi[2], k);
                ++b.mCount;
            }
        }
    }
    if (boxes.size() < 2)
        return {};
    std::vector<PvsExtent> out;
    out.reserve(boxes.size());
    for (const auto& [pid, b] : boxes) {
        (void)pid;
        const std::int64_t vol =
            (b.mHi[0] - b.mLo[0] + 1) * (b.mHi[1] - b.mLo[1] + 1) * (b.mHi[2] - b.mLo[2] + 1);
        if (vol != b.mCount)
            return {};
        out.push_back(PvsExtent{b.mLo[0], rSpec.mDims[0] > 0 ? b.mHi[0] + 1 : 0, b.mLo[1],
                                rSpec.mDims[1] > 0 ? b.mHi[1] + 1 : 0, b.mLo[2],
                                rSpec.mDims[2] > 0 ? b.mHi[2] + 1 : 0});
    }
    return out;
}

Mesh pvs_extract_box(const Mesh& rMesh, const PvsExtent& rExt, const PvsExtent& rWhole) {
    const std::vector<std::int64_t> gp = pvs_local_to_global(rExt, rWhole, false);
    const std::vector<std::int64_t> gc = pvs_local_to_global(rExt, rWhole, true);
    std::array<std::int64_t, 3> n{};
    int axes = 0;
    for (std::size_t a = 0; a < 3; ++a) {
        n[a] = rExt[(2 * a) + 1] - rExt[2 * a] + 1;
        axes += n[a] > 1 ? 1 : 0;
    }
    static constexpr const char* cell_type_names[] = {"vertex", "line", "quad", "hexahedron"};
    const std::size_t width = std::size_t{1} << axes;

    Mesh sub;
    sub.AssignPoints(pvs_gather(rMesh.Points(), gp));
    for (const std::string& name : rMesh.PointDataNames())
        sub.AddPointData(name, pvs_gather(rMesh.PointData(name), gp));

    std::vector<std::int64_t> conn, offsets, types;
    detail::vtk_structured_cells(n, conn, offsets, types, /*VolumeOnly=*/false);
    if (!types.empty()) {
        NDArray cells(DType::Int64, {types.size(), width});
        std::memcpy(cells.Data(), conn.data(), conn.size() * sizeof(std::int64_t));
        sub.AddCellBlock(cell_type_names[axes], std::move(cells));
        for (const std::string& name : rMesh.CellDataNames()) {
            if (rMesh.CellDataNumBlocks(name) == 0)
                continue;
            std::vector<NDArray> blocks;
            blocks.push_back(pvs_gather(rMesh.CellData(name, 0), gc));
            sub.AddCellData(name, std::move(blocks));
        }
    }
    return sub;
}

std::string pvs_extent_str(const PvsExtent& rExt) {
    return std::to_string(rExt[0]) + " " + std::to_string(rExt[1]) + " " + std::to_string(rExt[2]) +
           " " + std::to_string(rExt[3]) + " " + std::to_string(rExt[4]) + " " +
           std::to_string(rExt[5]);
}

void pvs_write(const PvsKind& rKind, const std::string& rPath, const Mesh& rMesh, bool Binary) {
    const fs::path index_path(rPath);
    const std::string stem = index_path.stem().string();
    const fs::path parent = index_path.parent_path();
    const fs::path piece_dir = parent.empty() ? fs::path(stem) : parent / stem;
    std::error_code ec;
    fs::create_directories(piece_dir, ec);

    detail::LatticeSpec spec;
    const bool is_lattice = detail::lattice_from_mesh(rMesh, spec);
    const std::vector<PvsExtent> boxes =
        is_lattice ? pvs_part_boxes(rMesh, spec) : std::vector<PvsExtent>{};

    std::vector<std::pair<std::string, std::string>> written;  // (extent_str, relative_source)
    fs::path first_piece;

    if (boxes.size() >= 2) {
        const PvsExtent whole{0, spec.mDims[0], 0, spec.mDims[1], 0, spec.mDims[2]};
        const std::vector<std::string> names =
            pidx::piece_names(stem, boxes.size(), rKind.mPieceExt);
        for (std::size_t i = 0; i < boxes.size(); ++i) {
            const fs::path p = piece_dir / names[i];
            const Mesh sub = pvs_extract_box(rMesh, boxes[i], whole);
            rKind.mWrite(p.string(), sub, Binary, /*zlib=*/true);
            if (i == 0)
                first_piece = p;
            written.emplace_back(pvs_extent_str(boxes[i]), stem + "/" + names[i]);
        }
    } else {
        const std::vector<std::string> names = pidx::piece_names(stem, 1, rKind.mPieceExt);
        first_piece = piece_dir / names[0];
        rKind.mWrite(first_piece.string(), rMesh, Binary, /*zlib=*/true);
        written.emplace_back("", stem + "/" + names[0]);
    }

    pugi::xml_document pdoc;
    if (!pdoc.load_file(first_piece.c_str()))
        throw WriteError(std::string("meshio++: ") + rKind.mFormat +
                         ": failed to inspect written piece " + first_piece.string());
    const pugi::xml_node grid = pdoc.child("VTKFile").child(rKind.mPieceTag);
    const pugi::xml_node first = grid.child("Piece");
    const std::string whole_str =
        boxes.size() >= 2
            ? pvs_extent_str(PvsExtent{0, spec.mDims[0], 0, spec.mDims[1], 0, spec.mDims[2]})
            : std::string(grid.attribute("WholeExtent").as_string(""));
    if (boxes.size() < 2)
        written[0].first = whole_str;

    pugi::xml_document out_doc;
    pugi::xml_node decl = out_doc.prepend_child(pugi::node_declaration);
    decl.append_attribute("version") = "1.0";
    decl.append_attribute("encoding") = "utf-8";
    pugi::xml_node root = out_doc.append_child("VTKFile");
    root.append_attribute("type") = rKind.mRoot;
    root.append_attribute("version") = "1.0";
    root.append_attribute("byte_order") = "LittleEndian";
    pugi::xml_node body = root.append_child(rKind.mRoot);
    body.append_attribute("WholeExtent") = whole_str.c_str();
    if (boxes.size() >= 2 && std::string_view(rKind.mFormat) == "pvti") {
        char origin_buf[128];
        char spacing_buf[128];
        detail::snprintf_c(origin_buf, sizeof(origin_buf), "%.17g %.17g %.17g", spec.mOrigin[0],
                           spec.mOrigin[1], spec.mOrigin[2]);
        detail::snprintf_c(spacing_buf, sizeof(spacing_buf), "%.17g %.17g %.17g", spec.mSpacing[0],
                           spec.mSpacing[1], spec.mSpacing[2]);
        body.append_attribute("Origin") = origin_buf;
        body.append_attribute("Spacing") = spacing_buf;
    } else {
        for (const pugi::xml_attribute attr : grid.attributes()) {
            if (std::string_view(attr.name()) != "WholeExtent")
                body.append_attribute(attr.name()) = attr.value();
        }
    }

    auto copy_parrays = [&](const char* pPtag, const char* pSrcTag, bool WithName) {
        const pugi::xml_node src = first.child(pSrcTag);
        if (!src)
            return;
        pugi::xml_node dst = body.append_child(pPtag);
        for (const pugi::xml_node da : src.children("DataArray")) {
            pugi::xml_node pda = dst.append_child("PDataArray");
            if (const pugi::xml_attribute a = da.attribute("type"))
                pda.append_attribute("type") = a.value();
            if (WithName) {
                if (const pugi::xml_attribute a = da.attribute("Name"))
                    pda.append_attribute("Name") = a.value();
            }
            if (const pugi::xml_attribute a = da.attribute("NumberOfComponents"))
                pda.append_attribute("NumberOfComponents") = a.value();
        }
    };
    copy_parrays("PPointData", "PointData", true);
    copy_parrays("PCellData", "CellData", true);
    copy_parrays("PPoints", "Points", false);
    copy_parrays("PCoordinates", "Coordinates", false);

    for (const auto& [ext_s, src_s] : written) {
        pugi::xml_node piece = body.append_child("Piece");
        piece.append_attribute("Extent") = ext_s.c_str();
        piece.append_attribute("Source") = src_s.c_str();
    }
    if (!out_doc.save_file(rPath.c_str()))
        throw WriteError(std::string("meshio++: ") + rKind.mFormat + ": could not write " + rPath);
}

}  // namespace

Mesh read_pvti(const std::string& rPath, const ReadOptions& rOpts) {
    return pvs_read(kPvsImage, rPath, rOpts);
}

Mesh read_pvtr(const std::string& rPath, const ReadOptions& rOpts) {
    return pvs_read(kPvsRectilinear, rPath, rOpts);
}

Mesh read_pvts(const std::string& rPath, const ReadOptions& rOpts) {
    return pvs_read(kPvsStructured, rPath, rOpts);
}

void write_pvti(const std::string& rPath, const Mesh& rMesh, bool binary) {
    pvs_write(kPvsImage, rPath, rMesh, binary);
}

void write_pvtr(const std::string& rPath, const Mesh& rMesh, bool binary) {
    pvs_write(kPvsRectilinear, rPath, rMesh, binary);
}

void write_pvts(const std::string& rPath, const Mesh& rMesh, bool binary) {
    pvs_write(kPvsStructured, rPath, rMesh, binary);
}

}  // namespace meshioplusplus
