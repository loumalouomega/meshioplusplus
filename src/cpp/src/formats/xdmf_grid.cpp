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

// An XDMF <Grid> as a mesh. See xdmf_grid.hpp.

// System includes
#include <algorithm>
#include <array>
#include <bit>
#include <cctype>
#include <cstring>
#include <fstream>
#include <limits>
#include <string_view>
#include <type_traits>
#include <unordered_set>

// Project includes (private, not installed)
#include "xdmf_doc.hpp"
#include "xdmf_grid.hpp"

// Project includes
#include "../detail/lattice_cells.hpp"
#include "../detail/library_lock.hpp"
#include "../detail/polyhedron_groups.hpp"
#include "../detail/read_limits.hpp"
#include "../detail/structured_grid.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/vtk_split.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/byteswap.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/xdmf_common.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"

#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/detail/hdf5_util.hpp"
#endif

namespace meshioplusplus::xdmfdetail {

namespace {

std::string xg_trim(const std::string& rText) {
    const std::size_t first = rText.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";
    return rText.substr(first, rText.find_last_not_of(" \t\r\n") - first + 1);
}

std::string xg_upper(std::string Text) {
    for (char& r_c : Text)
        r_c = static_cast<char>(std::toupper(static_cast<unsigned char>(r_c)));
    return Text;
}

/// The product of extents; a ReadError when it does not fit.
std::size_t xg_product(const std::vector<std::size_t>& rDims) {
    std::size_t total = 1;
    for (const std::size_t d : rDims) {
        if (d != 0 && total > std::numeric_limits<std::size_t>::max() / d)
            throw ReadError("XDMF: DataItem Dimensions overflow");
        total *= d;
    }
    return total;
}

DType xg_dtype(const std::string& rType, const std::string& rPrecision) {
    const std::string type = xg_upper(rType);
    if (type == "CHAR")
        return DType::Int8;
    if (type == "UCHAR")
        return DType::UInt8;
    if (type == "SHORT")
        return DType::Int16;
    if (type == "USHORT")
        return DType::UInt16;
    const auto bytes = detail::strtoll_token(rPrecision);
    if (type == "FLOAT" && (bytes == 4 || bytes == 8))
        return bytes == 4 ? DType::Float32 : DType::Float64;
    if (type == "INT" || type == "UINT") {
        const bool is_signed = type == "INT";
        if (bytes == 1)
            return is_signed ? DType::Int8 : DType::UInt8;
        if (bytes == 2)
            return is_signed ? DType::Int16 : DType::UInt16;
        if (bytes == 4)
            return is_signed ? DType::Int32 : DType::UInt32;
        if (bytes == 8)
            return is_signed ? DType::Int64 : DType::UInt64;
    }
    throw ReadError("XDMF: unknown number type '" + rType + "' of precision " + rPrecision);
}

DType xg_item_dtype(const pugi::xml_node& rItem) {
    std::string type = "Float";
    if (rItem.attribute("DataType"))
        type = rItem.attribute("DataType").value();
    else if (rItem.attribute("NumberType"))
        type = rItem.attribute("NumberType").value();
    return xg_dtype(type,
                    rItem.attribute("Precision") ? rItem.attribute("Precision").value() : "4");
}

// The element's text read in place, token by token, and parsed straight into the
// typed buffer with the dtype switch taken once. An item cannot hold more values
// than characters of text, so a larger count is refused before the buffer is sized
// from it.
NDArray xg_read_text(const pugi::xml_node& rItem, const std::vector<std::size_t>& rDims,
                     std::size_t Total) {
    const std::string_view text = rItem.text().get();
    if (Total > text.size())
        throw ReadError("XDMF: DataItem declares more values than its text holds");
    const DType dt = xg_item_dtype(rItem);
    NDArray a = NDArray::Uninit(dt, rDims);
    detail::dispatch_dtype(dt, [&]<class T>() {
        T* out = a.As<T>();
        std::size_t i = 0;
        std::size_t pos = 0;
        while (i < Total) {
            while (pos < text.size() && detail::text_is_blank(text[pos]))
                ++pos;
            if (pos >= text.size())
                throw ReadError("XDMF: DataItem holds " + std::to_string(i) + " values, not the " +
                                std::to_string(Total) + " its Dimensions declare");
            const std::size_t b = pos;
            while (pos < text.size() && !detail::text_is_blank(text[pos]))
                ++pos;
            const std::string_view tok = text.substr(b, pos - b);
            if constexpr (std::is_floating_point_v<T>)
                out[i++] = static_cast<T>(detail::parse_double_prefix(tok));
            else if constexpr (std::is_signed_v<T>)
                out[i++] = static_cast<T>(detail::strtoll_token(tok));
            else
                out[i++] = static_cast<T>(detail::strtoull_token(tok));
        }
    });
    return a;
}

/// An item's text with the document's entities put in: pugixml leaves `&name;`.
std::string xg_expand(std::string Text, const XdmfSource& rSource) {
    for (const auto& [name, value] : rSource.mEntities) {
        const std::string token = "&" + name + ";";
        const std::size_t at = Text.find(token);
        if (at != std::string::npos)
            Text.replace(at, token.size(), value);
    }
    return Text;
}

NDArray xg_read_binary(const pugi::xml_node& rItem, const std::vector<std::size_t>& rDims,
                       std::size_t Total, const XdmfSource& rSource) {
    const std::string compression = xg_upper(rItem.attribute("Compression").value());
    if (!compression.empty() && compression != "RAW")
        throw ReadError("XDMF: a Binary DataItem compressed with " + compression +
                        " is not supported");
    const DType dt = xg_item_dtype(rItem);
    const std::string path = xg_expand(xg_trim(rItem.text().get()), rSource);
    auto bin = detail::make_classic_ifstream(path, std::ios::binary);
    if (!bin) {  // try relative to the xdmf file
        bin.open((rSource.mBaseDir / path).string(), std::ios::binary);
        if (!bin)
            throw ReadError("XDMF: could not open binary file " + path);
    }
    // The file must hold the declared values: a count beyond its bytes is a
    // header the payload cannot back, refused before the buffer is sized.
    bin.seekg(0, std::ios::end);
    const std::streamoff file_bytes = bin.tellg();
    const std::string seek = xg_trim(rItem.attribute("Seek").value());
    const std::streamoff start = seek.empty() ? 0 : detail::strtoll_token(seek);
    if (start < 0 || file_bytes < start ||
        Total > static_cast<std::size_t>(file_bytes - start) / dtype_size(dt))
        throw ReadError("XDMF: binary file " + path +
                        " holds fewer values than its DataItem declares");
    bin.seekg(start, std::ios::beg);
    NDArray a(dt, rDims);
    bin.read(reinterpret_cast<char*>(a.Data()), static_cast<std::streamsize>(a.Nbytes()));
    const std::string endian = xg_upper(rItem.attribute("Endian").value());
    const bool native_little = std::endian::native == std::endian::little;
    if ((endian == "BIG" && native_little) || (endian == "LITTLE" && !native_little)) {
        const std::size_t width = dtype_size(dt);
        for (std::size_t i = 0; i < a.Size(); ++i)
            detail::bswap_inplace(reinterpret_cast<char*>(a.Data()) + i * width,
                                  static_cast<int>(width));
    }
    return a;
}

NDArray xg_read_hdf(const pugi::xml_node& rItem, const std::vector<std::size_t>& rDims,
                    std::size_t Total, const XdmfSource& rSource) {
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    // "<file>.h5:/path/to/dataset", file path relative to the xdmf file.
    const std::string info = xg_expand(xg_trim(rItem.text().get()), rSource);
    const std::size_t colon = info.find(':');
    if (colon == std::string::npos)
        throw ReadError("XDMF: malformed HDF reference '" + info + "'");
    const std::string h5file = info.substr(0, colon);
    const std::string h5path = info.substr(colon + 1);

    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    h5::Hid f = h5::open_file_read((rSource.mBaseDir / h5file).string());
    if (!rDims.empty()) {
        // read_dataset allocates and reads the file's own extent, which the
        // XML does not bound: a corrupt dataset declaring millions of unwritten
        // chunks makes H5Dread crawl (HDF5 1.10 walks every chunk). A dataset
        // larger than its DataItem says is refused before it is read; a smaller
        // one is read as before.
        std::size_t stored = 1;
        bool too_big = false;
        for (const std::size_t d : h5::dataset_shape(f, h5path)) {
            if (d != 0 && stored > std::numeric_limits<std::size_t>::max() / d) {
                too_big = true;
                break;
            }
            stored *= d;
        }
        if (too_big || stored > Total)
            throw ReadError("XDMF: HDF dataset '" + h5path +
                            "' is larger than the Dimensions its DataItem declares");
    }
    NDArray a = h5::read_dataset(f, h5path);
    a.Reshape(rDims);  // stored shape is authoritative in the XML
    return a;
#else
    (void)rItem;
    (void)rDims;
    (void)Total;
    (void)rSource;
    throw ReadError("XDMF: HDF data format handled by Python fallback");
#endif
}

NDArray xg_read_item(const pugi::xml_node& rItem, const XdmfSource& rSource, int Depth);

/// `ItemType="HyperSlab"`: an item of starts, strides and counts, one row each, and
/// the item they select from.
NDArray xg_read_hyperslab(const pugi::xml_node& rItem, const XdmfSource& rSource, int Depth) {
    const std::vector<pugi::xml_node> items = xdmf_items(rItem);
    if (items.size() != 2)
        throw ReadError("XDMF: a HyperSlab needs a selection and a source DataItem");
    const NDArray selection = xg_read_item(items[0], rSource, Depth + 1);
    const NDArray source = xg_read_item(items[1], rSource, Depth + 1);
    const std::vector<std::size_t>& r_extent = source.Shape();
    const std::size_t rank = r_extent.size();
    if (rank == 0 || selection.Size() != 3 * rank)
        throw ReadError("XDMF: a HyperSlab of a source with " + std::to_string(rank) +
                        " dimensions needs as many starts, strides and counts");
    const detail::Int64View select(selection);
    std::vector<std::size_t> start(rank);
    std::vector<std::size_t> stride(rank);
    std::vector<std::size_t> count(rank);
    for (std::size_t d = 0; d < rank; ++d) {
        const std::int64_t s = select[d];
        const std::int64_t t = select[rank + d];
        const std::int64_t n = select[2 * rank + d];
        const auto extent = static_cast<std::int64_t>(r_extent[d]);
        if (s < 0 || t < 1 || n < 0 || (n > 0 && (s >= extent || n - 1 > (extent - 1 - s) / t)))
            throw ReadError("XDMF: a HyperSlab selects outside its source");
        start[d] = static_cast<std::size_t>(s);
        stride[d] = static_cast<std::size_t>(t);
        count[d] = static_cast<std::size_t>(n);
    }
    NDArray out = NDArray::Uninit(source.Dtype(), count);
    const std::size_t width = dtype_size(source.Dtype());
    std::vector<std::size_t> index(rank, 0);
    for (std::size_t i = 0; i < out.Size(); ++i) {
        std::size_t at = 0;
        for (std::size_t d = 0; d < rank; ++d)
            at = at * r_extent[d] + start[d] + index[d] * stride[d];
        std::memcpy(out.Data() + i * width, source.Data() + at * width, width);
        for (std::size_t d = rank; d-- > 0;) {
            if (++index[d] < count[d])
                break;
            index[d] = 0;
        }
    }
    const std::vector<std::size_t> dims = xdmf_item_dims(rItem);
    if (!dims.empty() && xg_product(dims) == out.Size())
        out.Reshape(dims);
    return out;
}

NDArray xg_read_item(const pugi::xml_node& rItem, const XdmfSource& rSource, int Depth) {
    if (Depth > 16)
        throw ReadError("XDMF: DataItems are nested too deep");
    const pugi::xml_node item = xdmf_follow_reference(rItem);
    if (!xdmf_is_item(item))
        throw ReadError("XDMF: missing DataItem");
    if (item.attribute("DataType") && item.attribute("NumberType"))
        throw ReadError("XDMF: DataItem has both DataType and NumberType");
    std::string kind = xg_upper(item.attribute("ItemType").value());
    if (kind.empty())
        kind = xg_upper(item.attribute("Type").value());
    if (kind == "HYPERSLAB")
        return xg_read_hyperslab(item, rSource, Depth);
    if (!kind.empty() && kind != "UNIFORM")
        throw ReadError("XDMF: a DataItem of ItemType " + kind + " is not supported");

    const std::vector<std::size_t> dims = xdmf_item_dims(item);
    const std::size_t total = dims.empty() ? 0 : xg_product(dims);
    const std::string format = xg_upper(item.attribute("Format").value());
    if (format.empty() || format == "XML")
        return xg_read_text(item, dims, total);
    if (format == "BINARY")
        return xg_read_binary(item, dims, total, rSource);
    if (format == "HDF" || format == "HDF5" || format == "H5")
        return xg_read_hdf(item, dims, total, rSource);
    throw ReadError("XDMF: unknown data format " + format);
}

// ---- topology ----

/// The elements of a `<Topology>`: how many it has, and where the cells read from
/// them came from when one element gives several cells or the order changed.
struct XdmfElements {
    std::size_t mCount = 0;
    std::vector<std::size_t> mParents;           ///< per cell, empty when they are the elements
    std::array<std::int64_t, 3> mDims{0, 0, 0};  ///< points of a structured grid
    bool mStructured = false;
};

/// The type of a `Mixed` index; empty when unknown.
std::string xg_index_type(std::int64_t Index) {
    static const std::unordered_map<std::int64_t, std::string> types = {
        {0x1, "vertex"},         {0x2, "line"},
        {0x4, "triangle"},       {0x5, "quad"},
        {0x6, "tetra"},          {0x7, "pyramid"},
        {0x8, "wedge"},          {0x9, "hexahedron"},
        {0x22, "line3"},         {0x23, "quad9"},
        {0x24, "triangle6"},     {0x25, "quad8"},
        {0x26, "tetra10"},       {0x27, "pyramid13"},
        {0x28, "wedge15"},       {0x29, "wedge18"},
        {0x30, "hexahedron20"},  {0x31, "hexahedron24"},
        {0x32, "hexahedron27"},  {0x33, "hexahedron64"},
        {0x34, "hexahedron125"}, {0x35, "hexahedron216"},
        {0x36, "hexahedron343"}, {0x37, "hexahedron512"},
        {0x38, "hexahedron729"}, {0x39, "hexahedron1000"},
        {0x40, "hexahedron1331"}};
    const auto it = types.find(Index);
    return it == types.end() ? std::string() : it->second;
}

constexpr std::int64_t kXgVertex = 1;
constexpr std::int64_t kXgLine = 2;
constexpr std::int64_t kXgPolygon = 3;
constexpr std::int64_t kXgPolyhedron = 16;

/// One element of a `Mixed` topology: its index, its first node and how many.
struct XdmfMixedCell {
    std::int64_t mType = 0;
    std::size_t mFirst = 0;
    std::size_t mNodes = 0;  ///< faces, for a polyhedron
    std::size_t mEnd = 0;
};

std::vector<XdmfMixedCell> xg_scan_mixed(const detail::Int64View& rFlat, std::size_t N) {
    std::vector<XdmfMixedCell> cells;
    std::size_t at = 0;
    const auto count_at = [&](std::size_t I) {
        if (I >= N)
            throw ReadError("XDMF: mixed topology ends inside a cell");
        if (rFlat[I] < 1 || static_cast<std::uint64_t>(rFlat[I]) > N)
            throw ReadError("XDMF: mixed topology has a cell of " + std::to_string(rFlat[I]) +
                            " nodes or faces");
        return static_cast<std::size_t>(rFlat[I]);
    };
    while (at < N) {
        XdmfMixedCell cell;
        cell.mType = rFlat[at];
        if (cell.mType >= kXgVertex && cell.mType <= kXgPolygon) {
            // The writers put the node count after the type of these three.
            cell.mNodes = count_at(at + 1);
            cell.mFirst = at + 2;
            cell.mEnd = cell.mFirst + cell.mNodes;
        } else if (cell.mType == kXgPolyhedron) {
            cell.mNodes = count_at(at + 1);
            cell.mFirst = at + 2;
            cell.mEnd = cell.mFirst;
            for (std::size_t f = 0; f < cell.mNodes; ++f)
                cell.mEnd += 1 + count_at(cell.mEnd);
        } else {
            const std::string type = xg_index_type(cell.mType);
            if (type.empty())
                throw ReadError("XDMF: unknown mixed topology index " + std::to_string(cell.mType));
            cell.mNodes = static_cast<std::size_t>(cell_type_num_nodes(cell_type_from_name(type)));
            cell.mFirst = at + 1;
            cell.mEnd = cell.mFirst + cell.mNodes;
        }
        if (cell.mEnd > N)
            throw ReadError("XDMF: mixed topology ends inside a cell");
        at = cell.mEnd;
        cells.push_back(cell);
    }
    return cells;
}

/// The cells `[Begin, End)` of a run of polyhedra, grouped by their node count.
void xg_add_polyhedra(const detail::Int64View& rFlat, const std::vector<XdmfMixedCell>& rCells,
                      std::size_t Begin, std::size_t End, Mesh& rMesh,
                      std::vector<std::size_t>& rParents) {
    std::vector<std::int64_t> flat;
    std::vector<std::int64_t> rows{0};
    std::vector<std::int64_t> faces{0};
    for (std::size_t c = Begin; c < End; ++c) {
        std::size_t at = rCells[c].mFirst;
        for (std::size_t f = 0; f < rCells[c].mNodes; ++f) {
            const auto n = static_cast<std::size_t>(rFlat[at]);
            for (std::size_t i = 0; i < n; ++i)
                flat.push_back(rFlat[at + 1 + i]);
            rows.push_back(static_cast<std::int64_t>(flat.size()));
            at += n + 1;
        }
        faces.push_back(static_cast<std::int64_t>(rows.size() - 1));
    }
    for (detail::PolyhedronGroup& r_group : detail::group_polyhedra_by_node_count(
             std::move(flat), std::move(rows), std::move(faces))) {
        for (const std::size_t c : r_group.mCells)
            rParents.push_back(Begin + c);
        rMesh.AddPolyhedronBlock("polyhedron" + std::to_string(r_group.mNodeCount),
                                 std::move(r_group.mFlat), std::move(r_group.mRowOffsets),
                                 std::move(r_group.mFaceOffsets));
    }
}

/// Polylines and polyvertices, as the lines and vertices they are made of.
void xg_add_split(const detail::Int64View& rFlat, const std::vector<XdmfMixedCell>& rCells,
                  std::size_t Begin, std::size_t End, Mesh& rMesh,
                  std::vector<std::size_t>& rParents) {
    const std::size_t nodes = rCells[Begin].mType == kXgLine ? 2 : 1;
    std::vector<std::int64_t> conn;
    for (std::size_t c = Begin; c < End; ++c)
        for (std::size_t i = 0; i + nodes <= rCells[c].mNodes; ++i) {
            for (std::size_t j = 0; j < nodes; ++j)
                conn.push_back(rFlat[rCells[c].mFirst + i + j]);
            rParents.push_back(c);
        }
    NDArray data = NDArray::Uninit(DType::Int64, {conn.size() / nodes, nodes});
    std::copy(conn.begin(), conn.end(), data.As<std::int64_t>());
    rMesh.AddCellBlock(nodes == 2 ? "line" : "vertex", std::move(data));
}

void xg_add_polygons(const detail::Int64View& rFlat, const std::vector<XdmfMixedCell>& rCells,
                     std::size_t Begin, std::size_t End, Mesh& rMesh) {
    std::vector<std::int64_t> flat;
    std::vector<std::int64_t> rows{0};
    for (std::size_t c = Begin; c < End; ++c) {
        for (std::size_t i = 0; i < rCells[c].mNodes; ++i)
            flat.push_back(rFlat[rCells[c].mFirst + i]);
        rows.push_back(static_cast<std::int64_t>(flat.size()));
    }
    rMesh.AddPolygonBlock("polygon", std::move(flat), std::move(rows));
}

/// A `Mixed` topology: one block per run of equal types.
void xg_translate_mixed(const NDArray& rData, Mesh& rMesh, XdmfElements& rOut) {
    const detail::Int64View flat(rData);
    const std::vector<XdmfMixedCell> cells = xg_scan_mixed(flat, rData.Size());
    rOut.mCount = cells.size();
    bool identity = true;
    std::vector<std::size_t> parents;
    std::size_t begin = 0;
    while (begin < cells.size()) {
        const std::int64_t type = cells[begin].mType;
        std::size_t end = begin + 1;
        while (end < cells.size() && cells[end].mType == type)
            ++end;
        if (type == kXgVertex || type == kXgLine) {
            xg_add_split(flat, cells, begin, end, rMesh, parents);
        } else if (type == kXgPolyhedron) {
            xg_add_polyhedra(flat, cells, begin, end, rMesh, parents);
        } else {
            for (std::size_t c = begin; c < end; ++c)
                parents.push_back(c);
            if (type == kXgPolygon) {
                xg_add_polygons(flat, cells, begin, end, rMesh);
            } else {
                const std::size_t nodes = cells[begin].mNodes;
                NDArray data = NDArray::Uninit(DType::Int64, {end - begin, nodes});
                auto* p = data.As<std::int64_t>();
                // Rows are independent: copy them in parallel.
                parallel_for_bw(end - begin, [&](std::size_t r) {
                    for (std::size_t j = 0; j < nodes; ++j)
                        p[r * nodes + j] = flat[cells[begin + r].mFirst + j];
                });
                rMesh.AddCellBlock(xg_index_type(type), std::move(data));
            }
        }
        begin = end;
    }
    for (std::size_t c = 0; identity && c < parents.size(); ++c)
        identity = parents[c] == c;
    if (!identity || parents.size() != cells.size())
        rOut.mParents = std::move(parents);
}

/// The dimensions of a structured topology (`3DSMESH`, `2DRECTMESH`, ...), which the
/// file gives slowest first, or false for any other type.
bool xg_structured_dims(const pugi::xml_node& rTopology, const std::string& rType,
                        std::array<std::int64_t, 3>& rDims) {
    if (rType.size() < 7 || !rType.ends_with("MESH") || rType[1] != 'D' ||
        (rType[0] != '2' && rType[0] != '3'))
        return false;
    const std::size_t rank = rType[0] == '2' ? 2 : 3;
    std::vector<std::size_t> dims = xdmf_parse_dims(rTopology.attribute("Dimensions").value());
    if (dims.empty())
        dims = xdmf_parse_dims(rTopology.attribute("NumberOfElements").value());
    if (dims.size() != rank || xg_product(dims) == 0 ||
        xg_product(dims) > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max() / 64))
        throw ReadError("XDMF: a " + rType + " topology needs " + std::to_string(rank) +
                        " Dimensions");
    rDims = {1, 1, 1};
    for (std::size_t i = 0; i < rank; ++i)
        rDims[i] = static_cast<std::int64_t>(dims[rank - 1 - i]);
    return true;
}

/// The integer attribute @p pName, or @p Default.
std::int64_t xg_int_attribute(const pugi::xml_node& rNode, const char* pName,
                              std::int64_t Default) {
    const std::string text = xg_trim(rNode.attribute(pName).value());
    return text.empty() ? Default : detail::strtoll_token(text);
}

/// How many elements the `<Topology>` says it has, or -1.
std::int64_t xg_declared_elements(const pugi::xml_node& rTopology) {
    const std::int64_t n = xg_int_attribute(rTopology, "NumberOfElements", -1);
    return n >= 0 ? n : xg_int_attribute(rTopology, "Dimensions", -1);
}

/// Connectivity with the topology's `BaseOffset` taken off and its `Order` applied:
/// node `i` of a cell is the one in column `Order[i]`.
NDArray xg_normalize_conn(const pugi::xml_node& rTopology, NDArray Data) {
    const std::int64_t base = xg_int_attribute(rTopology, "BaseOffset", 0);
    std::vector<std::size_t> order = xdmf_parse_dims(rTopology.attribute("Order").value());
    const std::size_t cols = detail::cols(Data);
    std::vector<std::size_t> sorted = order;
    std::sort(sorted.begin(), sorted.end());
    for (std::size_t i = 0; i < sorted.size(); ++i)
        if (sorted.size() != cols || sorted[i] != i)
            throw ReadError("XDMF: the Order of a topology does not permute its nodes");
    if (base == 0 && order.empty())
        return Data;
    for (std::size_t i = order.size(); i < cols; ++i)
        order.push_back(i);
    const detail::Int64View in(Data);
    NDArray out = NDArray::Uninit(DType::Int64, Data.Shape());
    auto* p = out.As<std::int64_t>();
    const std::size_t rows = cols == 0 ? 0 : Data.Size() / cols;
    for (std::size_t r = 0; r < rows; ++r)
        for (std::size_t c = 0; c < cols; ++c)
            p[r * cols + c] = in[r * cols + order[c]] - base;
    return out;
}

/// `<Topology TopologyType="Polyvertex">` without a list of points: the first ones.
NDArray xg_first_points(const pugi::xml_node& rTopology, std::size_t PerElement,
                        std::size_t NumPoints) {
    const std::int64_t n = xg_declared_elements(rTopology);
    std::size_t count = NumPoints;
    if (n >= 0) {
        if (static_cast<std::uint64_t>(n) > NumPoints / PerElement)
            throw ReadError("XDMF: a Polyvertex topology has more elements than points");
        count = static_cast<std::size_t>(n) * PerElement;
    }
    NDArray out = NDArray::Uninit(DType::Int64, {count / PerElement, PerElement});
    for (std::size_t i = 0; i < out.Size(); ++i)
        out.As<std::int64_t>()[i] = static_cast<std::int64_t>(i);
    return out;
}

/// A topology whose elements all have the same type and node count.
void xg_add_uniform(const pugi::xml_node& rTopology, const std::string& rType,
                    const XdmfSource& rSource, Mesh& rMesh, XdmfElements& rOut) {
    const bool poly = rType == "POLYVERTEX" || rType == "POLYLINE" || rType == "POLYGON";
    const std::string type = rType == "POLYGON" ? "polygon" : xdmf_cell_type(rType);
    if (type.empty())
        throw ReadError("XDMF: unknown topology type '" + rType + "'");
    std::int64_t nodes =
        poly ? xg_int_attribute(rTopology, "NodesPerElement", 0)
             : static_cast<std::int64_t>(cell_type_num_nodes(cell_type_from_name(type)));
    if (nodes < 0)
        throw ReadError("XDMF: a topology has a negative NodesPerElement");
    const std::vector<pugi::xml_node> items = xdmf_items(rTopology);
    NDArray data;
    if (items.empty() && rType == "POLYVERTEX") {
        data = xg_first_points(rTopology, std::max<std::size_t>(1, static_cast<std::size_t>(nodes)),
                               rMesh.NumPoints());
    } else {
        if (items.size() != 1)
            throw ReadError("XDMF: a " + rType + " topology needs one DataItem, not " +
                            std::to_string(items.size()));
        data = xdmf_read_item(items[0], rSource);
    }
    const std::vector<std::size_t> shape = data.Shape();
    if (poly && nodes == 0) {
        if (shape.size() == 2)
            nodes = static_cast<std::int64_t>(shape[1]);
        else if (rType != "POLYGON")
            nodes = rType == "POLYLINE" ? 2 : 1;
    }
    const auto cols = static_cast<std::size_t>(nodes);
    if (cols == 0 || data.Size() % cols != 0 || (shape.size() == 2 && shape[1] != cols))
        throw ReadError("XDMF: " + std::to_string(data.Size()) + " values do not make cells of " +
                        std::to_string(cols) + " nodes");
    data.Reshape({data.Size() / cols, cols});
    data = xg_normalize_conn(rTopology, std::move(data));
    rOut.mCount = data.Shape()[0];
    const std::size_t own = rType == "POLYLINE" ? 2 : 1;
    if (rType == "POLYGON" || !poly || cols == own) {
        rMesh.AddCellBlock(type, std::move(data));
        return;
    }
    // A polyline or polyvertex of more nodes has no type of its own.
    std::vector<XdmfMixedCell> cells(rOut.mCount);
    for (std::size_t c = 0; c < cells.size(); ++c)
        cells[c] = {own == 2 ? kXgLine : kXgVertex, c * cols, cols, (c + 1) * cols};
    if (cells.empty()) {
        rMesh.AddCellBlock(type, NDArray(DType::Int64, {0, own}));
        return;
    }
    xg_add_split(detail::Int64View(data), cells, 0, cells.size(), rMesh, rOut.mParents);
    if (cols < own)
        throw ReadError("XDMF: a polyline of one node");
}

// ---- geometry ----

/// The arrays of a geometry given one component per array, or one after the other.
std::vector<NDArray> xg_components(const pugi::xml_node& rGeometry, const XdmfSource& rSource,
                                   std::size_t Dim) {
    std::vector<NDArray> parts;
    for (const pugi::xml_node& r_item : xdmf_items(rGeometry))
        parts.push_back(xdmf_read_item(r_item, rSource));
    return parts.size() == Dim || parts.size() == 1 ? std::move(parts) : std::vector<NDArray>();
}

NDArray xg_interleave(const std::vector<NDArray>& rParts, std::size_t Dim) {
    std::size_t total = 0;
    for (const NDArray& r_part : rParts)
        total += r_part.Size();
    const std::size_t n = total / Dim;
    bool even = !rParts.empty() && n * Dim == total;
    for (const NDArray& r_part : rParts)
        even = even && (rParts.size() == 1 || r_part.Size() == n);
    if (!even)
        throw ReadError("XDMF: the components of a geometry differ in length");
    NDArray out = NDArray::Uninit(DType::Float64, {n, Dim});
    auto* p = out.As<double>();
    for (std::size_t c = 0; c < Dim; ++c) {
        const detail::DoubleView in(rParts.size() == 1 ? rParts[0] : rParts[c]);
        const std::size_t base = rParts.size() == 1 ? c * n : 0;
        for (std::size_t i = 0; i < n; ++i)
            p[i * Dim + c] = in[base + i];
    }
    return out;
}

/// The points of a lattice from the coordinates along its axes, `i` fastest.
NDArray xg_lattice_points(const std::vector<std::vector<double>>& rAxes) {
    const std::size_t dim = rAxes.size();
    std::size_t n = 1;
    for (const auto& r_axis : rAxes)
        n *= r_axis.size();
    NDArray out = NDArray::Uninit(DType::Float64, {n, dim});
    auto* p = out.As<double>();
    std::size_t below = 1;
    for (std::size_t c = 0; c < dim; ++c) {
        const std::size_t len = rAxes[c].size();
        for (std::size_t i = 0; i < n; ++i)
            p[i * dim + c] = rAxes[c][(i / below) % len];
        below *= len;
    }
    return out;
}

/// The points of a structured grid given by its axes: `VXVYVZ` and `ORIGIN_DXDYDZ`.
NDArray xg_axis_points(const pugi::xml_node& rGeometry, const std::string& rType,
                       const XdmfSource& rSource, const XdmfElements& rElements) {
    const bool uniform = rType.starts_with("ORIGIN");
    const std::size_t dim = rType == "VXVY" || rType == "ORIGIN_DXDY" ? 2 : 3;
    if (!rElements.mStructured)
        throw ReadError("XDMF: a " + rType + " geometry needs a structured topology");
    std::vector<NDArray> parts;
    for (const pugi::xml_node& r_item : xdmf_items(rGeometry))
        parts.push_back(xdmf_read_item(r_item, rSource));
    std::vector<std::vector<double>> axes(dim);
    bool fits = parts.size() == (uniform ? 2 : dim);
    for (std::size_t c = 0; fits && c < dim; ++c) {
        const auto n = static_cast<std::size_t>(rElements.mDims[c]);
        if (uniform) {
            // The origin and the spacing are given slowest axis first, as the
            // dimensions are.
            fits = parts[0].Size() == dim && parts[1].Size() == dim;
            if (!fits)
                break;
            const double origin = detail::read_double(parts[0], dim - 1 - c);
            const double step = detail::read_double(parts[1], dim - 1 - c);
            for (std::size_t i = 0; i < n; ++i)
                axes[c].push_back(origin + step * static_cast<double>(i));
        } else {
            fits = parts[c].Size() == n;
            const detail::DoubleView in(parts[c]);
            for (std::size_t i = 0; fits && i < n; ++i)
                axes[c].push_back(in[i]);
        }
    }
    if (!fits || (dim == 2 && rElements.mDims[2] != 1))
        throw ReadError("XDMF: a " + rType + " geometry does not fit its topology");
    return xg_lattice_points(axes);
}

NDArray xg_read_points(const pugi::xml_node& rGeometry, const XdmfSource& rSource,
                       const XdmfElements& rElements) {
    const std::string type = xdmf_type_of(rGeometry, "GeometryType");
    if (type == "NONE")
        return NDArray::Uninit(DType::Float64, {0, 3});
    if (type == "VXVYVZ" || type == "VXVY" || type == "ORIGIN_DXDYDZ" || type == "ORIGIN_DXDY")
        return xg_axis_points(rGeometry, type, rSource, rElements);
    if (type == "X_Y_Z" || type == "X_Y")
        return xg_interleave(xg_components(rGeometry, rSource, type == "X_Y" ? 2 : 3),
                             type == "X_Y" ? 2 : 3);
    if (!type.empty() && type != "XYZ" && type != "XY" && type != "X")
        throw ReadError("XDMF: unknown geometry type '" + type + "'");
    const std::vector<pugi::xml_node> items = xdmf_items(rGeometry);
    if (items.size() != 1)
        throw ReadError("XDMF: a geometry needs one DataItem, not " + std::to_string(items.size()));
    NDArray points = xdmf_read_item(items[0], rSource);
    const std::vector<std::size_t>& r_shape = points.Shape();
    if (r_shape.size() == 2 && r_shape[1] >= 1 && r_shape[1] <= 3)
        return points;
    const std::size_t dim = type == "XY" ? 2 : type == "X" ? 1 : 3;
    if (points.Size() % dim != 0)
        throw ReadError("XDMF: " + std::to_string(points.Size()) +
                        " coordinates do not make points of " + std::to_string(dim));
    points.Reshape({points.Size() / dim, dim});
    return points;
}

// ---- attributes ----

/// An attribute's values as one row per point or cell. Files often declare them
/// flat, or with a structured grid's own dimensions.
NDArray xg_entity_rows(NDArray Data, std::size_t Count, bool Structured, const std::string& rName) {
    const std::vector<std::size_t>& r_shape = Data.Shape();
    if (!Structured && !r_shape.empty() && r_shape[0] == Count)
        return Data;
    const std::size_t total = Data.Size();
    if (Count == 0 ? total != 0 : total == 0 || total % Count != 0)
        throw ReadError("XDMF: attribute '" + rName + "' holds " + std::to_string(total) +
                        " values for " + std::to_string(Count) + " points or cells");
    const std::size_t width = Count == 0 ? 1 : total / Count;
    if (width == 1)
        Data.Reshape({Count});
    else
        Data.Reshape({Count, width});
    return Data;
}

struct XdmfAttribute {
    std::string mName;
    std::string mCenter;
    NDArray mData;
};

/// The attributes of the leaf's grids that @p rOpts wants; the first of a name wins.
std::vector<XdmfAttribute> xg_read_attributes(const XdmfLeaf& rLeaf, const XdmfSource& rSource,
                                              const ReadOptions& rOpts) {
    std::vector<XdmfAttribute> out;
    std::unordered_set<std::string> seen;
    if (!rOpts.WantsAnyData())
        return out;
    for (const pugi::xml_node& r_grid : rLeaf.mGrids)
        for (const pugi::xml_node& r_child : r_grid.children("Attribute")) {
            const pugi::xml_node node = xdmf_follow_reference(r_child);
            const std::string name = node.attribute("Name").value();
            // Name/Center are attributes, so an unwanted attribute is skipped
            // before its DataItem is touched: an HDF dataset is never opened.
            if (!rOpts.WantsArray(name))
                continue;
            std::string center = xg_upper(node.attribute("Center").value());
            if (center.empty())
                center = "NODE";
            if (center == "FACE" || center == "EDGE") {
                log::warn("xdmf: skipping attribute '{}', which belongs to {}s", name,
                          center == "FACE" ? "face" : "edge");
                continue;
            }
            if (center != "NODE" && center != "CELL" && center != "GRID")
                throw ReadError("XDMF: unknown attribute center " + center);
            const std::vector<pugi::xml_node> items = xdmf_items(node);
            if (items.size() != 1)
                throw ReadError("XDMF: attribute '" + name + "' needs one DataItem");
            if (seen.insert(center + name).second)
                out.push_back({name, center, xdmf_read_item(items[0], rSource)});
        }
    return out;
}

/// What the grid's own data takes in the file, for the bound on a lattice that a
/// few digits declare.
std::size_t xg_stored_bytes(const XdmfLeaf& rLeaf, const XdmfSource& rSource,
                            const std::vector<XdmfAttribute>& rAttributes,
                            const ReadOptions& rOpts) {
    std::size_t bytes = rSource.mDocumentBytes;
    for (const XdmfAttribute& r_attribute : rAttributes)
        bytes += r_attribute.mData.Nbytes();
    if (!rOpts.WantsAnyData() || rOpts.mDataArrays.has_value())
        for (const pugi::xml_node& r_grid : rLeaf.mGrids)
            for (const pugi::xml_node& r_child : r_grid.children("Attribute"))
                for (const pugi::xml_node& r_item : xdmf_items(xdmf_follow_reference(r_child)))
                    bytes += xg_product(xdmf_item_dims(r_item));
    return bytes;
}

}  // namespace

XdmfSource xdmf_load(const std::string& rPath, pugi::xml_document& rDoc) {
    if (!rDoc.load_file(rPath.c_str(), pugi::parse_default | pugi::parse_doctype))
        throw ReadError("XDMF: could not parse " + rPath);
    XdmfSource source;
    const std::filesystem::path path(rPath);
    source.mBaseDir = path.has_parent_path() ? path.parent_path() : std::filesystem::path(".");
    std::error_code ec;
    const auto bytes = std::filesystem::file_size(path, ec);
    source.mDocumentBytes = ec ? 0 : static_cast<std::size_t>(bytes);
    for (const pugi::xml_node& r_node : rDoc.children()) {
        if (r_node.type() != pugi::node_doctype)
            continue;
        const std::string text = r_node.value();
        std::size_t at = 0;
        while ((at = text.find("<!ENTITY", at)) != std::string::npos) {
            at += 8;
            const std::size_t open = text.find_first_of("\"'>", at);
            if (open == std::string::npos || text[open] == '>')
                continue;
            const std::size_t close = text.find(text[open], open + 1);
            if (close == std::string::npos)
                break;
            source.mEntities[xg_trim(text.substr(at, open - at))] =
                text.substr(open + 1, close - open - 1);
            at = close;
        }
    }
    return source;
}

// References are document-local. Resolve iteratively so cycles never recurse
// into the parser, and share this with metadata reads (which need the target's
// Dimensions rather than the reference node's usually absent attributes).
pugi::xml_node xdmf_follow_reference(pugi::xml_node Node) {
    const std::string name = Node.name();
    std::unordered_set<const void*> visited;
    while (Node.attribute("Reference")) {
        if (!visited.insert(Node.internal_object()).second)
            throw ReadError("XDMF: cyclic " + name + " reference");
        const std::string ref = Node.attribute("Reference").value();
        const std::string xpath = xg_trim(ref == "XML" ? Node.text().get() : ref);
        if (xpath.empty() || xpath[0] != '/')
            throw ReadError("XDMF: " + name + " reference must be an absolute XPath");
        try {
            const auto targets = Node.root().select_nodes(xpath.c_str());
            if (targets.size() != 1 || std::string(targets[0].node().name()) != name)
                throw ReadError("XDMF: reference must select exactly one " + name + ": " + xpath);
            Node = targets[0].node();
        } catch (const pugi::xpath_exception& exc) {
            throw ReadError("XDMF: invalid reference XPath '" + xpath + "': " + exc.what());
        }
    }
    return Node;
}

bool xdmf_is_item(const pugi::xml_node& rNode) {
    const std::string_view name = rNode.name();
    return name == "DataItem" || name == "DataStructure";
}

std::vector<pugi::xml_node> xdmf_items(const pugi::xml_node& rNode) {
    std::vector<pugi::xml_node> out;
    for (const pugi::xml_node& r_child : rNode.children())
        if (xdmf_is_item(r_child))
            out.push_back(r_child);
    return out;
}

std::vector<std::size_t> xdmf_item_dims(const pugi::xml_node& rItem) {
    return xdmf_parse_dims(xdmf_follow_reference(rItem).attribute("Dimensions").value());
}

NDArray xdmf_read_item(const pugi::xml_node& rItem, const XdmfSource& rSource) {
    return xg_read_item(rItem, rSource, 0);
}

std::string xdmf_type_of(const pugi::xml_node& rNode, const char* pLongName) {
    const pugi::xml_attribute type = rNode.attribute("Type");
    const pugi::xml_attribute by_long_name = rNode.attribute(pLongName);
    if (type && by_long_name)
        throw ReadError("XDMF: both Type and " + std::string(pLongName) + " are given");
    return xg_upper(type ? type.value() : by_long_name.value());
}

pugi::xml_node XdmfLeaf::Child(const char* pTag) const {
    pugi::xml_node node = mGrids.front().child(pTag);
    if (!node)
        node = mFallback.child(pTag);
    return node ? xdmf_follow_reference(node) : node;
}

std::string xdmf_cell_type(const std::string& rUpper) {
    static const std::unordered_map<std::string, std::string> types = [] {
        std::unordered_map<std::string, std::string> out;
        for (const char* p_name :
             {"Polyvertex",      "Polyline",   "Edge_3",          "Quadrilateral",
              "Quadrilateral_8", "Quad_8",     "Quadrilateral_9", "Quad_9",
              "Pyramid",         "Pyramid_13", "Tetrahedron",     "Triangle",
              "Triangle_6",      "Tri_6",      "Tetrahedron_10",  "Tet_10",
              "Wedge",           "Wedge_15",   "Wedge_18",        "Hexahedron",
              "Hexahedron_20",   "Hex_20",     "Hexahedron_24",   "Hex_24",
              "Hexahedron_27",   "Hex_27",     "Hexahedron_64",   "Hex_64",
              "Hexahedron_125",  "Hex_125",    "Hexahedron_216",  "Hex_216",
              "Hexahedron_343",  "Hex_343",    "Hexahedron_512",  "Hex_512",
              "Hexahedron_729",  "Hex_729",    "Hexahedron_1000", "Hex_100",
              "Hexahedron_1331", "Hex_1331"})
            out.emplace(xg_upper(p_name), xdmfcommon::xdmf_to_meshio(p_name));
        out.emplace("HEX_1000", "hexahedron1000");
        return out;
    }();
    const auto it = types.find(rUpper);
    return it == types.end() ? std::string() : it->second;
}

bool xdmf_leaf_is_plain(const XdmfLeaf& rLeaf) {
    const pugi::xml_node topology = rLeaf.Child("Topology");
    const pugi::xml_node geometry = rLeaf.Child("Geometry");
    const std::string type = xdmf_type_of(topology, "TopologyType");
    const std::string points = xdmf_type_of(geometry, "GeometryType");
    const std::vector<pugi::xml_node> cells = xdmf_items(topology);
    const std::vector<pugi::xml_node> coords = xdmf_items(geometry);
    if (cells.size() != 1 || coords.size() != 1 || xdmf_cell_type(type).empty() ||
        (points != "XYZ" && points != "XY" && points != "X" && !points.empty()))
        return false;
    const std::vector<std::size_t> shape = xdmf_item_dims(cells[0]);
    if (shape.size() != 2 || xdmf_item_dims(coords[0]).size() != 2)
        return false;
    return (type != "POLYLINE" || shape[1] == 2) && (type != "POLYVERTEX" || shape[1] == 1);
}

Mesh xdmf_read_leaf(const XdmfLeaf& rLeaf, const XdmfSource& rSource, const ReadOptions& rOpts) {
    Mesh mesh;
    std::vector<XdmfAttribute> attributes = xg_read_attributes(rLeaf, rSource, rOpts);

    const pugi::xml_node topology = rLeaf.Child("Topology");
    const pugi::xml_node geometry = rLeaf.Child("Geometry");
    const std::string type = topology ? xdmf_type_of(topology, "TopologyType") : "NOTOPOLOGY";
    XdmfElements elements;
    elements.mStructured = xg_structured_dims(topology, type, elements.mDims);
    const std::array<std::int64_t, 3>& r_dims = elements.mDims;
    if (elements.mStructured) {
        const auto n = static_cast<std::uint64_t>(r_dims[0] * r_dims[1] * r_dims[2]);
        detail::check_expansion(n * 64, xg_stored_bytes(rLeaf, rSource, attributes, rOpts),
                                "an XDMF structured grid");
    }
    mesh.AssignPoints(geometry ? xg_read_points(geometry, rSource, elements)
                               : NDArray::Uninit(DType::Float64, {0, 3}));

    if (elements.mStructured) {
        if (mesh.NumPoints() != static_cast<std::size_t>(r_dims[0] * r_dims[1] * r_dims[2]))
            throw ReadError("XDMF: a " + type + " topology does not fit its " +
                            std::to_string(mesh.NumPoints()) + " points");
        std::string cell_type;
        std::vector<std::int64_t> conn;
        std::size_t nodes = 1;
        detail::lattice_cells(r_dims[0], r_dims[1], r_dims[2], cell_type, conn, nodes);
        elements.mCount = conn.size() / nodes;
        NDArray data = NDArray::Uninit(DType::Int64, {elements.mCount, nodes});
        std::copy(conn.begin(), conn.end(), data.As<std::int64_t>());
        mesh.AddCellBlock(cell_type, std::move(data));
        detail::set_structured_dims(mesh, 0, r_dims[0], r_dims[1], r_dims[2]);
    } else if (type == "MIXED") {
        const std::vector<pugi::xml_node> items = xdmf_items(topology);
        if (items.size() != 1)
            throw ReadError("XDMF: a Mixed topology needs one DataItem");
        xg_translate_mixed(xdmf_read_item(items[0], rSource), mesh, elements);
    } else if (type != "NOTOPOLOGY") {
        xg_add_uniform(topology, type, rSource, mesh, elements);
    }

    std::vector<std::size_t> sizes;
    for (const auto cb : mesh.CellRange())
        sizes.push_back(cb.NumCells());
    for (XdmfAttribute& r_attribute : attributes) {
        const bool cells = r_attribute.mCenter == "CELL";
        if (r_attribute.mCenter == "GRID") {
            mesh.AddFieldData(r_attribute.mName, std::move(r_attribute.mData));
            continue;
        }
        NDArray data =
            xg_entity_rows(std::move(r_attribute.mData), cells ? elements.mCount : mesh.NumPoints(),
                           elements.mStructured, r_attribute.mName);
        if (!cells) {
            mesh.AddPointData(r_attribute.mName, std::move(data));
            continue;
        }
        if (!elements.mParents.empty())
            data = detail::vtk_gather_rows(data, elements.mParents);
        mesh.AddCellData(r_attribute.mName, xdmfcommon::split_raw_cell_data(data, sizes));
    }
    return mesh;
}

}  // namespace meshioplusplus::xdmfdetail
