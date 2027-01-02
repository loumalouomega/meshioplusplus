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
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/geometry.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "corner_point.hpp"
#include "structured_grid.hpp"

namespace meshioplusplus::detail {

namespace {

using CpDims = std::array<std::int64_t, 3>;

constexpr const char* kCpDims = "eclipse:dims";
constexpr const char* kCpCoord = "eclipse:coord";
constexpr const char* kCpMapAxes = "eclipse:mapaxes";
constexpr const char* kCpNnc = "eclipse:nnc";
constexpr const char* kCpNncTrans = "eclipse:nnc_trans";
constexpr const char* kCpActnum = "eclipse:actnum";
constexpr const char* kCpCell = "eclipse:cell";

/// The (A, B) of the four corners of a cell's top face, for each handedness.
constexpr std::array<std::array<std::array<std::size_t, 2>, 4>, 2> kCpCorners = {
    {{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}}, {{{0, 0}, {0, 1}, {1, 1}, {1, 0}}}}};

[[noreturn]] void cp_read_error(const char* pFormat, const std::string& rWhat) {
    throw ReadError(std::string("meshio++: ") + pFormat + ": " + rWhat);
}

[[noreturn]] void cp_write_error(const char* pFormat, const std::string& rWhat) {
    throw WriteError(std::string("meshio++: ") + pFormat + ": " + rWhat);
}

/// Move the pillars from the grid's own axes to the map's.
void cp_apply_mapaxes(std::vector<double>& rCoord, const std::vector<double>& rAxes,
                      const char* pFormat) {
    const double x0 = rAxes[2], y0 = rAxes[3];
    const double ux = rAxes[4] - x0, uy = rAxes[5] - y0;
    const double vx = rAxes[0] - x0, vy = rAxes[1] - y0;
    const double nu = std::sqrt(ux * ux + uy * uy);
    const double nv = std::sqrt(vx * vx + vy * vy);
    if (!(nu > 0.0) || !(nv > 0.0))
        cp_read_error(pFormat, "MAPAXES has an axis of zero length");
    for (std::size_t i = 0; i + 2 < rCoord.size(); i += 3) {
        const double x = rCoord[i], y = rCoord[i + 1];
        rCoord[i] = x0 + x * (ux / nu) + y * (vx / nv);
        rCoord[i + 1] = y0 + x * (uy / nu) + y * (vy / nv);
    }
}

/// The point of a pillar at a depth.
void cp_on_pillar(const double* pLine, double Z, double* pOut) {
    const double dz = pLine[5] - pLine[2];
    const double t = dz != 0.0 ? (Z - pLine[2]) / dz : 0.0;
    pOut[0] = pLine[0] + t * (pLine[3] - pLine[0]);
    pOut[1] = pLine[1] + t * (pLine[4] - pLine[1]);
    pOut[2] = Z;
}

/// The depths of each pillar, ascending and unique within the tolerance.
struct CpDepths {
    std::vector<double> mZ;            ///< each pillar's slots, its depths first
    std::vector<std::size_t> mSlot;    ///< where a pillar's slots start in `mZ`
    std::vector<std::size_t> mOffset;  ///< the first point of a pillar
};

CpDepths cp_depths(const CornerPointGrid& rGrid, double Tolerance) {
    const auto nx = static_cast<std::size_t>(rGrid.mDims[0]);
    const auto ny = static_cast<std::size_t>(rGrid.mDims[1]);
    const auto nz = static_cast<std::size_t>(rGrid.mDims[2]);
    const std::size_t pillars = rGrid.NumPillars();
    CpDepths out;
    out.mSlot.resize(pillars + 1);
    std::size_t at = 0;
    for (std::size_t p = 0; p < pillars; ++p) {
        const std::size_t i = p % (nx + 1), j = p / (nx + 1);
        out.mSlot[p] = at;
        at += 2 * nz * ((i > 0 ? 1U : 0U) + (i < nx ? 1U : 0U)) *
              ((j > 0 ? 1U : 0U) + (j < ny ? 1U : 0U));
    }
    out.mSlot[pillars] = at;
    out.mZ.resize(at);
    std::vector<std::size_t> count(pillars);
    parallel_for(pillars, [&](std::size_t p) {
        const std::size_t i = p % (nx + 1), j = p / (nx + 1);
        double* first = out.mZ.data() + out.mSlot[p];
        double* last = first;
        for (std::size_t b = 0; b < 2; ++b)
            for (std::size_t a = 0; a < 2; ++a) {
                if (i < a || i - a >= nx || j < b || j - b >= ny)
                    continue;
                for (std::size_t k = 0; k < nz; ++k)
                    for (std::size_t c = 0; c < 2; ++c)
                        // + 0.0: a depth of -0 is the depth 0.
                        *last++ = rGrid.mZcorn[rGrid.Corner(i - a, j - b, k, a, b, c)] + 0.0;
            }
        std::sort(first, last);
        double* keep = first;
        for (const double* z = first + 1; z < last; ++z)
            if (*z - *keep > Tolerance)
                *++keep = *z;
        count[p] = static_cast<std::size_t>(keep - first) + 1;
    });
    out.mOffset.resize(pillars + 1);
    std::size_t total = 0;
    for (std::size_t p = 0; p < pillars; ++p) {
        out.mOffset[p] = total;
        total += count[p];
    }
    out.mOffset[pillars] = total;
    return out;
}

/// Whether the axes of the cells, i then j then depth, turn left in most of the grid.
bool cp_left_handed(const std::vector<double>& rPoints, const std::vector<std::int64_t>& rConn) {
    double sum = 0.0;
    for (std::size_t c = 0; c + 8 <= rConn.size(); c += 8) {
        std::array<double, 3> u{}, v{}, w{};
        for (std::size_t n = 0; n < 8; ++n) {
            const double* p = rPoints.data() + 3 * static_cast<std::size_t>(rConn[c + n]);
            const std::size_t corner = n % 4;
            const double su = corner == 1 || corner == 2 ? 1.0 : -1.0;
            const double sv = corner >= 2 ? 1.0 : -1.0;
            const double sw = n >= 4 ? 1.0 : -1.0;
            for (std::size_t d = 0; d < 3; ++d) {
                u[d] += su * p[d];
                v[d] += sv * p[d];
                w[d] += sw * p[d];
            }
        }
        sum += triple_product(u, v, w);
    }
    return sum < 0.0;
}

template <class T>
NDArray cp_array(const std::vector<T>& rValues, std::vector<std::size_t> Shape, DType Type) {
    NDArray out(Type, std::move(Shape));
    std::copy(rValues.begin(), rValues.end(), out.As<T>());
    return out;
}

/// Eclipse keywords: up to eight capitals, digits, `_`, `-` and `+`, a capital first.
bool cp_is_keyword(std::string_view Name) {
    if (Name.empty() || Name.size() > 8 || Name[0] < 'A' || Name[0] > 'Z')
        return false;
    return std::all_of(Name.begin(), Name.end(), [](char c) {
        return (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '+';
    });
}

CpDims cp_write_dims(const Mesh& rMesh, const std::optional<CpDims>& rDims, const char* pFormat) {
    if (rDims)
        return *rDims;
    if (rMesh.HasFieldData(kCpDims) && rMesh.FieldData(kCpDims).Size() == 3) {
        const NDArray& a = rMesh.FieldData(kCpDims);
        return {read_int(a, 0), read_int(a, 1), read_int(a, 2)};
    }
    if (const auto points = get_structured_dims(rMesh, 0))
        return {(*points)[0] - 1, (*points)[1] - 1, (*points)[2] - 1};
    cp_write_error(pFormat,
                   "the mesh does not say how many cells it has along each axis; pass dims "
                   "or set field_data[\"eclipse:dims\"]");
}

/// The cells' corner points in the order of `ZCORN`'s cells, eight each.
std::vector<std::int64_t> cp_hexahedra(const Mesh& rMesh, std::size_t Cells, const char* pFormat) {
    std::vector<std::int64_t> conn;
    conn.reserve(8 * Cells);
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto block = rMesh.Cells(b);
        if (block.Type() != "hexahedron")
            cp_write_error(pFormat, "a '" + std::string(block.Type()) +
                                        "' block; a corner-point grid holds hexahedra only");
        const std::size_t n = block.NumCells() * 8;
        for (std::size_t i = 0; i < n; ++i)
            conn.push_back(read_int(block.Conn(), i));
    }
    if (conn.size() != 8 * Cells)
        cp_write_error(pFormat, "the mesh has " + std::to_string(conn.size() / 8) +
                                    " hexahedra but its dimensions make " + std::to_string(Cells));
    return conn;
}

/// The pillars of the hexahedra read with one handedness, or nothing when a pillar's
/// points are not on one line. @p rGiven are the pillars to try first.
std::optional<std::vector<double>> cp_pillars(const CornerPointGrid& rGrid,
                                              const std::vector<double>& rPoints,
                                              const std::vector<std::int64_t>& rConn,
                                              std::size_t Hand, const std::vector<double>& rGiven,
                                              double Tolerance) {
    const auto nx = static_cast<std::size_t>(rGrid.mDims[0]);
    const std::size_t pillars = rGrid.NumPillars();
    const auto visit = [&](auto&& rVisit) {
        for (std::size_t c = 0; c < rGrid.NumCells(); ++c) {
            const std::size_t i = c % nx;
            const std::size_t j = c / nx % static_cast<std::size_t>(rGrid.mDims[1]);
            for (std::size_t n = 0; n < 8; ++n) {
                const auto& ab = kCpCorners[Hand][n % 4];
                rVisit((j + ab[1]) * (nx + 1) + i + ab[0],
                       rPoints.data() + 3 * static_cast<std::size_t>(rConn[8 * c + n]));
            }
        }
    };
    const auto fits = [&](const std::vector<double>& rLines) {
        bool ok = true;
        visit([&](std::size_t p, const double* pPoint) {
            std::array<double, 3> on{};
            cp_on_pillar(rLines.data() + 6 * p, pPoint[2], on.data());
            ok = ok && std::abs(on[0] - pPoint[0]) <= Tolerance &&
                 std::abs(on[1] - pPoint[1]) <= Tolerance;
        });
        return ok;
    };
    if (rGiven.size() == 6 * pillars && fits(rGiven))
        return rGiven;
    // The highest and the deepest point of each pillar.
    std::vector<double> lines(6 * pillars);
    for (std::size_t p = 0; p < pillars; ++p) {
        lines[6 * p + 2] = std::numeric_limits<double>::infinity();
        lines[6 * p + 5] = -std::numeric_limits<double>::infinity();
    }
    visit([&](std::size_t p, const double* pPoint) {
        double* line = lines.data() + 6 * p;
        if (pPoint[2] < line[2])
            std::copy_n(pPoint, 3, line);
        if (pPoint[2] > line[5])
            std::copy_n(pPoint, 3, line + 3);
    });
    if (!fits(lines))
        return std::nullopt;
    for (std::size_t p = 0; p < pillars; ++p)
        if (double* line = lines.data() + 6 * p; line[2] == line[5])
            line[5] += 1.0;  // one depth only: a vertical pillar
    return lines;
}

std::vector<double> cp_field_doubles(const Mesh& rMesh, const char* pName) {
    std::vector<double> out;
    if (!rMesh.HasFieldData(pName))
        return out;
    const NDArray& a = rMesh.FieldData(pName);
    out.resize(a.Size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = read_double(a, i);
    return out;
}

/// The blocks of one cell array as one array.
NDArray cp_join_cell_data(const Mesh& rMesh, const std::string& rName, std::size_t Cells) {
    bool integer = true;
    DType type = rMesh.CellData(rName, 0).Dtype();
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const DType t = rMesh.CellData(rName, b).Dtype();
        integer = integer && t != DType::Float32 && t != DType::Float64;
        if (t != type)
            type = DType::Float64;
    }
    if (integer)
        type = DType::Int64;
    else if (type != DType::Float32)
        type = DType::Float64;
    NDArray out(type, {Cells});
    std::size_t at = 0;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const NDArray& a = rMesh.CellData(rName, b);
        for (std::size_t i = 0; i < a.Size(); ++i, ++at) {
            if (type == DType::Int64)
                out.As<std::int64_t>()[at] = read_int(a, i);
            else if (type == DType::Float32)
                out.As<float>()[at] = a.As<float>()[i];
            else
                out.As<double>()[at] = read_double(a, i);
        }
    }
    return out;
}

bool cp_is_scalar_cell_data(const Mesh& rMesh, const std::string& rName) {
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        if (rMesh.CellData(rName, b).Shape().size() != 1)
            return false;
    return rMesh.NumCellBlocks() > 0;
}

void cp_collect_cell_data(const Mesh& rMesh, CornerPointGrid& rGrid, const char* pFormat) {
    const std::size_t cells = rGrid.NumCells();
    std::string dropped;
    for (const std::string& name : rMesh.CellDataNames()) {
        const bool scalar = cp_is_scalar_cell_data(rMesh, name);
        if (scalar && name == kCpActnum) {
            const NDArray a = cp_join_cell_data(rMesh, name, cells);
            rGrid.mActnum.resize(cells);
            for (std::size_t c = 0; c < cells; ++c)
                rGrid.mActnum[c] = static_cast<std::int32_t>(read_int(a, c));
        } else if (scalar && cp_is_keyword(name)) {
            rGrid.mProperties.emplace_back(name, cp_join_cell_data(rMesh, name, cells));
        } else {
            dropped += (dropped.empty() ? "'" : ", '") + name + "'";
        }
    }
    if (!dropped.empty()) {
        provenance_note("data-dropped", std::string(pFormat) +
                                            " cell data needs one value per cell and an "
                                            "Eclipse keyword for a name: " +
                                            dropped);
        log::warn(
            "{}: cell data {} not written: an array needs one value per cell and a name "
            "of up to 8 capitals and digits",
            pFormat, dropped);
    }
    if (!rMesh.PointDataNames().empty())
        provenance_note("data-dropped",
                        std::string(pFormat) + " has no values on the points of a grid");
}

void cp_collect_nnc(const Mesh& rMesh, CornerPointGrid& rGrid, const char* pFormat) {
    if (!rMesh.HasFieldData(kCpNnc))
        return;
    const NDArray& a = rMesh.FieldData(kCpNnc);
    if (a.Size() % 2 != 0)
        cp_write_error(pFormat, "field data 'eclipse:nnc' does not hold pairs of cells");
    for (std::size_t i = 0; i < a.Size(); ++i) {
        const std::int64_t c = read_int(a, i);
        if (c < 0 || static_cast<std::size_t>(c) >= rGrid.NumCells())
            cp_write_error(pFormat, "field data 'eclipse:nnc' names cell " + std::to_string(c) +
                                        ", which the grid does not have");
        rGrid.mNnc.push_back(c);
    }
    rGrid.mNncTrans = cp_field_doubles(rMesh, kCpNncTrans);
    if (2 * rGrid.mNncTrans.size() != rGrid.mNnc.size())
        rGrid.mNncTrans.clear();
}

/// The field data every grid carries, whatever cells are kept.
void cp_add_field_data(Mesh& rMesh, const CornerPointGrid& rGrid) {
    NDArray dims(DType::Int64, {3});
    std::copy(rGrid.mDims.begin(), rGrid.mDims.end(), dims.As<std::int64_t>());
    rMesh.AddFieldData(kCpDims, std::move(dims));
    rMesh.AddFieldData(kCpCoord,
                       cp_array(rGrid.mCoord, {rGrid.mCoord.size() / 6, 6}, DType::Float64));
    if (!rGrid.mMapAxes.empty())
        rMesh.AddFieldData(kCpMapAxes, cp_array(rGrid.mMapAxes, {6}, DType::Float64));
    if (rGrid.mNnc.empty())
        return;
    const std::size_t pairs = rGrid.mNnc.size() / 2;
    rMesh.AddFieldData(kCpNnc, cp_array(rGrid.mNnc, {pairs, 2}, DType::Int64));
    if (std::any_of(rGrid.mNncTrans.begin(), rGrid.mNncTrans.end(),
                    [](double t) { return t != 0.0; }))
        rMesh.AddFieldData(kCpNncTrans, cp_array(rGrid.mNncTrans, {pairs}, DType::Float64));
}

}  // namespace

void corner_point_check_dims(const CpDims& rDims, const char* pFormat) {
    constexpr std::int64_t kMax = std::numeric_limits<std::int32_t>::max();
    std::int64_t cells = 1;
    for (const std::int64_t n : rDims) {
        if (n < 1 || n >= kMax || cells > (std::numeric_limits<std::int64_t>::max() >> 8) / n)
            cp_read_error(pFormat, "a grid of " + std::to_string(rDims[0]) + " x " +
                                       std::to_string(rDims[1]) + " x " + std::to_string(rDims[2]) +
                                       " cells is out of range");
        cells *= n;
    }
}

bool corner_point_is_integer(std::string_view Keyword) {
    return Keyword.size() > 3 && Keyword.ends_with("NUM");
}

Mesh corner_point_mesh(CornerPointGrid&& rGrid, const EclipseReadOptions& rOptions,
                       const char* pFormat) {
    if (!(rOptions.mPinchTolerance >= 0.0))
        cp_read_error(pFormat, "the pinch tolerance must not be negative");
    const std::size_t cells = rGrid.NumCells();
    const auto finite = [](const std::vector<double>& rValues) {
        return std::all_of(rValues.begin(), rValues.end(),
                           [](double v) { return std::isfinite(v); });
    };
    if (!finite(rGrid.mCoord) || !finite(rGrid.mZcorn))
        cp_read_error(pFormat, "COORD or ZCORN has a value that is missing or not finite");
    if (rOptions.mMapAxes && !rGrid.mMapAxes.empty()) {
        cp_apply_mapaxes(rGrid.mCoord, rGrid.mMapAxes, pFormat);
        rGrid.mMapAxes.clear();
    }

    const CpDepths depths = cp_depths(rGrid, rOptions.mPinchTolerance);
    const std::size_t pillars = rGrid.NumPillars();
    std::vector<double> points(3 * depths.mOffset[pillars]);
    parallel_for(pillars, [&](std::size_t p) {
        for (std::size_t n = depths.mOffset[p]; n < depths.mOffset[p + 1]; ++n)
            cp_on_pillar(rGrid.mCoord.data() + 6 * p,
                         depths.mZ[depths.mSlot[p] + n - depths.mOffset[p]], points.data() + 3 * n);
    });

    std::vector<std::int64_t> kept;
    const bool drop = rOptions.mDropInactive && !rGrid.mActnum.empty();
    if (drop)
        for (std::size_t c = 0; c < cells; ++c)
            if (rGrid.mActnum[c] != 0)
                kept.push_back(static_cast<std::int64_t>(c));
    const std::size_t rows = drop ? kept.size() : cells;

    const auto nx = static_cast<std::size_t>(rGrid.mDims[0]);
    const auto ny = static_cast<std::size_t>(rGrid.mDims[1]);
    std::vector<std::int64_t> conn(8 * rows);
    parallel_for(rows, [&](std::size_t r) {
        const std::size_t c = drop ? static_cast<std::size_t>(kept[r]) : r;
        const std::size_t i = c % nx, j = c / nx % ny, k = c / nx / ny;
        for (std::size_t n = 0; n < 8; ++n) {
            const auto [a, b] = kCpCorners[0][n % 4];
            const std::size_t p = (j + b) * (nx + 1) + i + a;
            const double z = rGrid.mZcorn[rGrid.Corner(i, j, k, a, b, n / 4)];
            const double* first = depths.mZ.data() + depths.mSlot[p];
            const double* last = first + (depths.mOffset[p + 1] - depths.mOffset[p]);
            conn[8 * r + n] = static_cast<std::int64_t>(depths.mOffset[p]) +
                              (std::upper_bound(first, last, z) - first) - 1;
        }
    });
    if (cp_left_handed(points, conn))
        for (std::size_t c = 0; c < conn.size(); c += 4)
            std::swap(conn[c + 1], conn[c + 3]);

    if (drop) {
        // The points of the cells left, in their order.
        std::vector<std::int64_t> place(points.size() / 3, -1);
        for (const std::int64_t n : conn)
            place[static_cast<std::size_t>(n)] = 0;
        std::size_t next = 0;
        for (std::size_t n = 0; n < place.size(); ++n)
            if (place[n] == 0) {
                std::copy_n(points.data() + 3 * n, 3, points.data() + 3 * next);
                place[n] = static_cast<std::int64_t>(next++);
            }
        points.resize(3 * next);
        for (std::int64_t& r_n : conn)
            r_n = place[static_cast<std::size_t>(r_n)];
    }

    Mesh mesh;
    mesh.AssignPoints(cp_array(points, {points.size() / 3, 3}, DType::Float64));
    if (rows > 0)
        mesh.AddCellBlock("hexahedron", cp_array(conn, {rows, 8}, DType::Int64));
    const auto add = [&](const std::string& rName, NDArray Values) {
        if (rows == 0 || !rOptions.mRead.WantsAnyData() || !rOptions.mRead.WantsArray(rName))
            return;
        std::vector<NDArray> blocks;
        blocks.push_back(drop ? subset_gather_rows(Values, kept) : std::move(Values));
        mesh.AddCellData(rName, std::move(blocks));
    };
    if (!rGrid.mActnum.empty())
        add(kCpActnum, cp_array(rGrid.mActnum, {cells}, DType::Int32));
    for (auto& [r_name, r_values] : rGrid.mProperties)
        add(r_name, std::move(r_values));
    if (drop && rows > 0) {
        std::vector<NDArray> blocks;
        blocks.push_back(cp_array(kept, {rows}, DType::Int64));
        mesh.AddCellData(kCpCell, std::move(blocks));
    }
    cp_add_field_data(mesh, rGrid);
    return mesh;
}

CornerPointGrid corner_point_grid(const Mesh& rMesh, const std::optional<CpDims>& rDims,
                                  const char* pFormat) {
    CornerPointGrid grid;
    grid.mDims = cp_write_dims(rMesh, rDims, pFormat);
    for (const std::int64_t n : grid.mDims)
        if (n < 1 || n >= std::numeric_limits<std::int32_t>::max())
            cp_write_error(pFormat, "the grid needs at least one cell along each axis");
    if (rMesh.PointDim() != 3)
        cp_write_error(pFormat, "the points need three coordinates");
    const std::vector<std::int64_t> conn = cp_hexahedra(rMesh, grid.NumCells(), pFormat);

    const std::size_t num_points = rMesh.NumPoints();
    std::vector<double> points(3 * num_points);
    std::array<double, 3> low{}, high{};
    for (std::size_t i = 0; i < points.size(); ++i) {
        points[i] = read_double(rMesh.Points(), i);
        if (!std::isfinite(points[i]))
            cp_write_error(pFormat, "a point is not finite");
        low[i % 3] = i < 3 ? points[i] : std::min(low[i % 3], points[i]);
        high[i % 3] = i < 3 ? points[i] : std::max(high[i % 3], points[i]);
    }
    for (const std::int64_t n : conn)
        if (n < 0 || static_cast<std::size_t>(n) >= num_points)
            cp_write_error(pFormat, "a cell names a point the mesh does not have");
    const double tolerance = 1e-6 * std::max({high[0] - low[0], high[1] - low[1], 1e-300});

    const std::vector<double> given = cp_field_doubles(rMesh, kCpCoord);
    std::size_t hand = 0;
    std::optional<std::vector<double>> coord = cp_pillars(grid, points, conn, 0, given, tolerance);
    if (!coord) {
        hand = 1;
        coord = cp_pillars(grid, points, conn, 1, given, tolerance);
    }
    if (!coord)
        cp_write_error(pFormat,
                       "the cells are not in the order of a corner-point grid (i fastest, then "
                       "j, then k), or a pillar's points are not on one straight line");
    grid.mCoord = std::move(*coord);

    const auto nx = static_cast<std::size_t>(grid.mDims[0]);
    const auto ny = static_cast<std::size_t>(grid.mDims[1]);
    grid.mZcorn.resize(8 * grid.NumCells());
    for (std::size_t c = 0; c < grid.NumCells(); ++c)
        for (std::size_t n = 0; n < 8; ++n) {
            const auto [a, b] = kCpCorners[hand][n % 4];
            grid.mZcorn[grid.Corner(c % nx, c / nx % ny, c / nx / ny, a, b, n / 4)] =
                points[3 * static_cast<std::size_t>(conn[8 * c + n]) + 2];
        }

    cp_collect_cell_data(rMesh, grid, pFormat);
    cp_collect_nnc(rMesh, grid, pFormat);
    grid.mMapAxes = cp_field_doubles(rMesh, kCpMapAxes);
    if (grid.mMapAxes.size() != 6)
        grid.mMapAxes.clear();
    return grid;
}

}  // namespace meshioplusplus::detail
