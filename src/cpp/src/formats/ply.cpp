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
#include <cctype>
#include <cstdint>
#include <limits>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/ply.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/vtk_xml.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/parse_guard.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/skin.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/dtype_table.hpp"
#include "../detail/text_utils.hpp"

namespace meshioplusplus {

namespace {

DType ply_to_dtype(const std::string& rS) {
    if (rS == "char" || rS == "int8")
        return DType::Int8;
    if (rS == "uchar" || rS == "uint8")
        return DType::UInt8;
    if (rS == "short" || rS == "int16")
        return DType::Int16;
    if (rS == "ushort" || rS == "uint16")
        return DType::UInt16;
    if (rS == "int" || rS == "int32")
        return DType::Int32;
    if (rS == "uint" || rS == "uint32")
        return DType::UInt32;
    if (rS == "int64")
        return DType::Int64;
    if (rS == "uint64")
        return DType::UInt64;
    if (rS == "float" || rS == "float32")
        return DType::Float32;
    if (rS == "double" || rS == "float64")
        return DType::Float64;
    throw ReadError("PLY: unknown property type '" + rS + "'");
}

const char* dtype_to_ply(DType dt) {
    return detail::DTypeUtils::Pick<const char*>(
        dt, {"float", "double", "int8", "int16", "int32", "int64", "uint8", "uint16", "uint32",
             "uint64"});
}

std::string cell_type_from_count(std::size_t n) {
    switch (n) {
        case 1:
            return "vertex";
        case 2:
            return "line";
        case 3:
            return "triangle";
        case 4:
            return "quad";
        default:
            return "polygon";
    }
}

std::string ply_trim(const std::string& rS) {
    return meshioplusplus::detail::TextUtils::Trim(rS, meshioplusplus::detail::TextUtils::kClassicSpace);
}

struct VProp {
    std::string mName;
    DType mDtype;
};

// One property of an element, in header order: a scalar, or a list with the
// dtype of its count.
struct FProp {
    std::string mName;
    DType mDtype;
    bool mIsList;
    DType mCountDtype = DType::UInt8;
};

// An element neither "vertex" nor "face", whose rows are skipped.
struct PlyOther {
    std::string mName;
    std::size_t mCount;
    std::vector<FProp> mProps;
};

// Read one scalar of `dt` from the buffer at pos into NDArray element idx,
// byte-swapping when the file is big-endian.
void rd_into(NDArray& rA, std::size_t idx, std::string_view rBuf, std::size_t& rPos, bool big) {
    std::size_t isz = dtype_size(rA.Dtype());
    unsigned char* dst = reinterpret_cast<unsigned char*>(rA.Data()) + idx * isz;
    if (rPos + isz > rBuf.size())
        throw ReadError("PLY binary truncated");
    if (big)
        for (std::size_t b = 0; b < isz; ++b)
            dst[b] = static_cast<unsigned char>(rBuf[rPos + isz - 1 - b]);
    else
        std::memcpy(dst, rBuf.data() + rPos, isz);
    rPos += isz;
}

std::int64_t rd_int_val(std::string_view rBuf, std::size_t& rPos, DType dt, bool big) {
    NDArray t(dt, {1});
    rd_into(t, 0, rBuf, rPos, big);
    return detail::read_int(t, 0);
}

}  // namespace

Mesh read_ply(const std::string& rPath) {
    const detail::FileSource buf_source =
        detail::open_source(rPath, "Could not open file: " + rPath);
    const std::string_view buf = buf_source.View();
    std::size_t pos = 0;

    auto read_line = [&]() -> std::string {
        std::size_t start = pos;
        while (pos < buf.size() && buf[pos] != '\n')
            ++pos;
        std::string line(buf.substr(start, pos - start));
        if (pos < buf.size())
            ++pos;
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        return line;
    };
    auto next_sig = [&]() -> std::string {
        while (true) {
            if (pos >= buf.size())
                throw ReadError("PLY: the file ends inside its header");
            std::string l = ply_trim(read_line());
            if (!l.empty() && !l.starts_with("comment"))
                return l;
        }
    };

    if (ply_trim(read_line()) != "ply")
        throw ReadError("Expected 'ply'");
    std::string fmt = next_sig();
    bool is_binary = false, big = false;
    if (fmt == "format ascii 1.0")
        is_binary = false;
    else if (fmt == "format binary_big_endian 1.0") {
        is_binary = true;
        big = true;
    } else if (fmt == "format binary_little_endian 1.0")
        is_binary = true;
    else
        throw ReadError("PLY: unknown format line");

    std::size_t num_verts = 0, num_faces = 0;
    std::vector<VProp> vprops;
    bool have_vertex = false, have_face = false;
    std::vector<FProp> fprops;
    std::size_t index_list = SIZE_MAX;  // the property of `fprops` that is the connectivity
    std::vector<PlyOther> before_vertex, before_face;

    const auto read_props = [&](std::string& rLine, std::vector<FProp>& rProps) {
        rLine = next_sig();
        while (rLine.starts_with("property")) {
            detail::TextStream ps(rLine);
            std::string p, kind, count, type, name;
            ps >> p >> kind;
            if (kind == "list") {
                ps >> count >> type >> name;
                rProps.push_back({name, ply_to_dtype(type), true, ply_to_dtype(count)});
                if (detail::is_float_dtype(rProps.back().mCountDtype))
                    throw ReadError("PLY: a list with a fractional count");
            } else {
                ps >> name;
                rProps.push_back({name, ply_to_dtype(kind), false});
            }
            rLine = next_sig();
        }
    };

    std::string line = next_sig();
    while (line != "end_header") {
        detail::TextStream iss(line);
        std::string tok;
        iss >> tok;
        if (tok == "obj_info") {
            line = next_sig();
        } else if (tok == "element") {
            std::string ename;
            std::size_t count = 0;
            iss >> ename >> count;
            // Every element takes at least a byte of the file.
            detail::checked_count(count, buf.size(), "PLY", "element");
            if (ename == "vertex") {
                num_verts = count;
                have_vertex = true;
                line = next_sig();
                while (line.starts_with("property")) {
                    detail::TextStream ps(line);
                    std::string p, type, name;
                    ps >> p >> type >> name;
                    if (type == "list")
                        throw ReadError("PLY: list vertex property not supported by C++");
                    vprops.push_back({name, ply_to_dtype(type)});
                    line = next_sig();
                }
            } else if (ename == "face") {
                num_faces = count;
                have_face = true;
                if (!have_vertex)
                    throw ReadError("PLY: the faces come before the vertices");
                read_props(line, fprops);
                // The connectivity: the list of the usual name, or the first.
                for (std::size_t k = 0; k < fprops.size(); ++k) {
                    if (!fprops[k].mIsList)
                        continue;
                    const bool usual =
                        fprops[k].mName == "vertex_indices" || fprops[k].mName == "vertex_index";
                    if (index_list == SIZE_MAX || usual)
                        index_list = k;
                    if (usual)
                        break;
                }
                if (index_list == SIZE_MAX && num_faces > 0)
                    throw ReadError("PLY: face element without vertex index list");
            } else {
                PlyOther other{ename, count, {}};
                read_props(line, other.mProps);
                if (count > 0)
                    log::warn("PLY: skipping the {} row(s) of the element '{}'", count, ename);
                // Nothing is read after the faces.
                if (!have_face)
                    (have_vertex ? before_face : before_vertex).push_back(std::move(other));
            }
        } else {
            throw ReadError("PLY: unexpected header line '" + line + "'");
        }
    }

    const auto skip = [&](const std::vector<PlyOther>& rOthers) {
        for (const PlyOther& r_other : rOthers)
            for (std::size_t i = 0; i < r_other.mCount && pos < buf.size(); ++i) {
                if (!is_binary) {
                    read_line();
                    continue;
                }
                for (const FProp& r_prop : r_other.mProps) {
                    std::size_t n = 1;
                    if (r_prop.mIsList)
                        n = detail::checked_count(rd_int_val(buf, pos, r_prop.mCountDtype, big),
                                                  buf.size() - std::min(pos, buf.size()), "PLY",
                                                  "list");
                    pos += n * dtype_size(r_prop.mDtype);
                }
            }
        pos = std::min(pos, buf.size());
    };
    skip(before_vertex);

    // Vertex properties -> per-property arrays.
    std::vector<NDArray> vcols;
    vcols.reserve(vprops.size());
    for (const auto& vp : vprops)
        vcols.emplace_back(vp.mDtype, std::vector<std::size_t>{num_verts});

    if (is_binary) {
        // Fixed-width records: property c of vertex i sits at a closed-form
        // byte offset -> decode + byteswap in parallel over vertices.
        std::size_t stride = 0;
        std::vector<std::size_t> coff(vprops.size());
        for (std::size_t c = 0; c < vprops.size(); ++c) {
            coff[c] = stride;
            stride += dtype_size(vprops[c].mDtype);
        }
        if (stride != 0 && num_verts > (buf.size() - pos) / stride)
            throw ReadError("PLY binary truncated");
        const std::size_t start = pos;
        parallel_for(num_verts, [&](std::size_t i) {
            for (std::size_t c = 0; c < vprops.size(); ++c) {
                const std::size_t isz = dtype_size(vcols[c].Dtype());
                unsigned char* dst = reinterpret_cast<unsigned char*>(vcols[c].Data()) + i * isz;
                const std::size_t src = start + i * stride + coff[c];
                if (big)
                    for (std::size_t b = 0; b < isz; ++b)
                        dst[b] = static_cast<unsigned char>(buf[src + isz - 1 - b]);
                else
                    std::memcpy(dst, buf.data() + src, isz);
            }
        });
        pos = start + num_verts * stride;
    } else {
        for (std::size_t i = 0; i < num_verts; ++i) {
            std::string row = read_line();
            detail::TextStream rs(row);
            for (std::size_t c = 0; c < vprops.size(); ++c) {
                std::string t;
                rs >> t;
                if (detail::is_float_dtype(vcols[c].Dtype()))
                    detail::vtu_store(vcols[c], i, detail::parse_double(t), 0);
                else
                    detail::vtu_store(vcols[c], i, 0.0, std::strtoll(t.c_str(), nullptr, 10));
            }
        }
    }

    Mesh mesh;
    // Assemble points from x/y/z; the rest become point_data.
    std::vector<std::size_t> xyz(3, SIZE_MAX);
    for (std::size_t c = 0; c < vprops.size(); ++c) {
        if (vprops[c].mName == "x")
            xyz[0] = c;
        else if (vprops[c].mName == "y")
            xyz[1] = c;
        else if (vprops[c].mName == "z")
            xyz[2] = c;
    }
    // The coordinate columns present, in x, y, z order (a file may lack x).
    std::vector<std::size_t> coord_cols;
    for (std::size_t k = 0; k < 3; ++k)
        if (xyz[k] != SIZE_MAX)
            coord_cols.push_back(xyz[k]);
    const std::size_t ndim = coord_cols.size();
    DType pdt = ndim ? vcols[coord_cols[0]].Dtype() : DType::Float64;
    NDArray pts(pdt, {num_verts, ndim});
    for (std::size_t i = 0; i < num_verts; ++i)
        for (std::size_t k = 0; k < ndim; ++k)
            detail::vtu_store(pts, i * ndim + k, detail::read_double(vcols[coord_cols[k]], i),
                              detail::read_int(vcols[coord_cols[k]], i));
    mesh.AssignPoints(std::move(pts));
    for (std::size_t c = 0; c < vprops.size(); ++c) {
        const std::string& nm = vprops[c].mName;
        if (nm == "x" || nm == "y" || nm == "z")
            continue;
        mesh.AddPointData(nm, std::move(vcols[c]));
    }

    skip(before_face);

    // Faces -> cell blocks grouped by consecutive vertex count; the other
    // face properties become one cell-data array per block, a list as long as
    // every face's one row per face.
    if (have_face) {
        std::size_t cur_n = SIZE_MAX;
        std::vector<std::int64_t> cur_conn;
        std::size_t cur_count = 0;
        // Raw bytes of each other property for the block being collected,
        // and everything flushed so far (one array per block).
        std::vector<std::size_t> data_props;
        for (std::size_t k = 0; k < fprops.size(); ++k)
            if (k != index_list)
                data_props.push_back(k);
        // A list's length: of the first face, and 0 once a face differs.
        std::vector<std::size_t> widths(data_props.size(), SIZE_MAX);
        std::vector<std::vector<unsigned char>> cur_bytes(data_props.size());
        std::vector<std::vector<NDArray>> face_data(data_props.size());
        auto flush = [&]() {
            if (cur_count == 0)
                return;
            NDArray data(DType::Int64, {cur_count, cur_n});
            if (!cur_conn.empty())  // zero-vertex faces: nothing to copy, and no buffer
                std::memcpy(data.Data(), cur_conn.data(), cur_conn.size() * sizeof(std::int64_t));
            mesh.AddCellBlock(cell_type_from_count(cur_n), std::move(data));
            for (std::size_t s = 0; s < data_props.size(); ++s) {
                const FProp& r_prop = fprops[data_props[s]];
                if (r_prop.mIsList && widths[s] == 0)
                    continue;
                NDArray col(r_prop.mDtype, r_prop.mIsList
                                               ? std::vector<std::size_t>{cur_count, widths[s]}
                                               : std::vector<std::size_t>{cur_count});
                std::memcpy(col.Data(), cur_bytes[s].data(), cur_bytes[s].size());
                face_data[s].push_back(std::move(col));
                cur_bytes[s].clear();
            }
            cur_conn.clear();
            cur_count = 0;
        };
        for (std::size_t f = 0; f < num_faces; ++f) {
            std::size_t n = 0;
            std::vector<std::int64_t> idx;
            // The other values of this face, held until its vertex count is known.
            std::vector<NDArray> vals;
            vals.reserve(data_props.size());
            std::optional<detail::TextStream> rs;
            std::string row;
            if (!is_binary) {
                row = read_line();
                rs.emplace(row);
            }
            const auto read_value = [&](NDArray& rTo, std::size_t At, const FProp& rProp) {
                if (is_binary) {
                    rd_into(rTo, At, buf, pos, big);
                    return;
                }
                std::string t;
                if (!(*rs >> t))
                    throw ReadError("PLY: a face row is missing the property '" + rProp.mName +
                                    "'");
                if (detail::is_float_dtype(rProp.mDtype))
                    detail::vtu_store(rTo, At, detail::parse_double(t), 0);
                else
                    detail::vtu_store(rTo, At, 0.0, std::strtoll(t.c_str(), nullptr, 10));
            };
            for (std::size_t k = 0; k < fprops.size(); ++k) {
                const FProp& fp = fprops[k];
                std::size_t count = 1;
                if (fp.mIsList) {
                    long long cnt = 0;
                    if (is_binary)
                        cnt = rd_int_val(buf, pos, fp.mCountDtype, big);
                    else if (!(*rs >> cnt))
                        throw ReadError("PLY: a face row without the count of '" + fp.mName + "'");
                    count = detail::checked_count(
                        cnt, buf.size() - std::min(pos, buf.size()) + row.size(), "PLY",
                        "face vertex");
                }
                if (k == index_list) {
                    n = count;
                    idx.resize(n);
                    for (std::size_t j = 0; j < n; ++j)
                        if (is_binary)
                            idx[j] = rd_int_val(buf, pos, fp.mDtype, big);
                        else
                            *rs >> idx[j];
                    continue;
                }
                NDArray v(fp.mDtype, {count});
                for (std::size_t j = 0; j < count; ++j)
                    read_value(v, j, fp);
                if (fp.mIsList) {
                    std::size_t& r_width = widths[vals.size()];
                    if (r_width == SIZE_MAX) {
                        r_width = count;
                    } else if (r_width != 0 && r_width != count) {
                        log::warn("PLY: the list '{}' is not of one length on every face; not read",
                                  fp.mName);
                        r_width = 0;
                    }
                }
                vals.push_back(std::move(v));
            }
            if (n != cur_n) {
                flush();
                cur_n = n;
            }
            cur_conn.insert(cur_conn.end(), idx.begin(), idx.end());
            for (std::size_t s = 0; s < vals.size(); ++s) {
                const unsigned char* b = reinterpret_cast<const unsigned char*>(vals[s].Data());
                if (widths[s] != 0)
                    cur_bytes[s].insert(cur_bytes[s].end(), b,
                                        b + vals[s].Size() * dtype_size(vals[s].Dtype()));
            }
            ++cur_count;
        }
        flush();
        for (std::size_t s = 0; s < data_props.size(); ++s)
            if (!face_data[s].empty() && widths[s] != 0)
                mesh.AddCellData(fprops[data_props[s]].mName, std::move(face_data[s]));
    }

    return mesh;
}

void write_ply(const std::string& rPath, const Mesh& rMesh, bool binary, bool skin) {
    if (skin && has_skinnable_cells(rMesh)) {
        std::size_t dropped = 0;
        for (const auto cb : rMesh.CellRange())
            if (cell_type_dimension(cell_type_from_name(cb.Type())) != 3)
                ++dropped;
        if (dropped > 0) {
            log::warn(
                "PLY: writing the extracted skin of the volume cells; {} pre-existing "
                "non-volume cell block(s) dropped (pass skin=false for the legacy behavior).",
                dropped);
            detail::provenance_note("cells-dropped",
                                    std::to_string(dropped) +
                                        " non-volume cell block(s) dropped in favour of the "
                                        "extracted skin of the volume cells");
        }
        write_ply(rPath, extract_skin(rMesh, /*linearize=*/true), binary, /*skin=*/false);
        return;
    }

    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);

    const std::size_t num_points = rMesh.NumPoints();
    const NDArray& points = rMesh.Points();
    const std::size_t dim = points.Shape().size() >= 2 ? points.Shape()[1] : 0;
    const std::size_t ncoord = std::min<std::size_t>(dim, 3);

    // Scalar point data only (PLY can't store multidimensional vertex data here).
    std::vector<std::pair<std::string, const NDArray*>> pd;
    for (const auto& name : rMesh.PointDataNames()) {
        const NDArray& d = rMesh.PointData(name);
        if (d.Shape().size() <= 1)
            pd.emplace_back(name, &d);
    }

    const char* legal[] = {"vertex", "line", "triangle", "quad", "polygon"};
    auto is_legal = [&](const std::string& t) {
        for (auto* l : legal)
            if (t == l)
                return true;
        return false;
    };
    std::size_t num_cells = 0;
    for (const auto cb : rMesh.CellRange())
        if (is_legal(cb.Type()))
            num_cells += cb.NumCells();

    os << "ply\n";
    os << (binary ? "format binary_little_endian 1.0\n" : "format ascii 1.0\n");
    os << detail::provenance_render_lines(detail::SlotTier::Block, "comment ");
    os << "element vertex " << num_points << "\n";
    const char* dim_names[3] = {"x", "y", "z"};
    for (std::size_t k = 0; k < ncoord; ++k)
        os << "property " << dtype_to_ply(points.Dtype()) << " " << dim_names[k] << "\n";
    for (auto& p : pd)
        os << "property " << dtype_to_ply(p.second->Dtype()) << " " << p.first << "\n";
    if (num_cells > 0) {
        os << "element face " << num_cells << "\n";
        os << "property list uint8 int32 vertex_indices\n";
        for (const auto cb : rMesh.CellRange()) {
            if (is_legal(cb.Type()) && cb.NumCells() > 0 && cb.Conn().Dtype() == DType::Int64) {
                // The header says int32: an id above 2^31 - 1 would wrap, so refuse it.
                const detail::Int64View ids(cb.Conn());
                const std::size_t total = cb.Conn().Size();
                for (std::size_t q = 0; q < total; ++q)
                    if (ids[q] > std::numeric_limits<std::int32_t>::max())
                        throw WriteError("PLY: a point index exceeds the int32 range of the "
                                         "vertex_indices list");
                detail::provenance_note("dtype",
                                        "connectivity cast from int64 to int32 -- PLY has no "
                                        "64-bit integer type");
                break;
            }
        }
    }
    os << "end_header\n";

    const std::size_t pisz = dtype_size(points.Dtype());
    if (binary) {
        // Interleaved vertex records: coords then scalar point data.
        for (std::size_t i = 0; i < num_points; ++i) {
            for (std::size_t k = 0; k < ncoord; ++k)
                os.write(reinterpret_cast<const char*>(points.Data()) + (i * dim + k) * pisz,
                         static_cast<std::streamsize>(pisz));
            for (auto& p : pd) {
                std::size_t isz = dtype_size(p.second->Dtype());
                os.write(reinterpret_cast<const char*>(p.second->Data()) + i * isz,
                         static_cast<std::streamsize>(isz));
            }
        }
        for (const auto cb : rMesh.CellRange()) {
            if (!is_legal(cb.Type()))
                continue;
            const NDArray& conn_array = cb.Conn();
            std::size_t n = conn_array.Shape().size() >= 2 ? conn_array.Shape()[1] : 1;
            const detail::Int64View conn(conn_array);
            for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                std::uint8_t cnt = static_cast<std::uint8_t>(n);
                os.write(reinterpret_cast<const char*>(&cnt), 1);
                for (std::size_t j = 0; j < n; ++j) {
                    std::int32_t v = static_cast<std::int32_t>(conn[r * n + j]);
                    os.write(reinterpret_cast<const char*>(&v), 4);
                }
            }
        }
    } else {
        char buf[40];
        const detail::DoubleView point_values(points);
        // One view per scalar property, of the kind its dtype is written as.
        std::vector<std::optional<detail::DoubleView>> pd_reals(pd.size());
        std::vector<std::optional<detail::Int64View>> pd_ints(pd.size());
        for (std::size_t q = 0; q < pd.size(); ++q) {
            if (detail::is_float_dtype(pd[q].second->Dtype()))
                pd_reals[q].emplace(*pd[q].second);
            else
                pd_ints[q].emplace(*pd[q].second);
        }
        for (std::size_t i = 0; i < num_points; ++i) {
            std::string row;
            for (std::size_t k = 0; k < ncoord; ++k) {
                if (k)
                    row += " ";
                detail::snprintf_c(buf, sizeof(buf), "%.17g", point_values[i * dim + k]);
                row += buf;
            }
            for (std::size_t q = 0; q < pd.size(); ++q) {
                row += " ";
                if (pd_reals[q]) {
                    detail::snprintf_c(buf, sizeof(buf), "%.17g", (*pd_reals[q])[i]);
                    row += buf;
                } else {
                    row += std::to_string((*pd_ints[q])[i]);
                }
            }
            os << row << "\n";
        }
        for (const auto cb : rMesh.CellRange()) {
            if (!is_legal(cb.Type()))
                continue;
            const NDArray& conn_array = cb.Conn();
            std::size_t n = conn_array.Shape().size() >= 2 ? conn_array.Shape()[1] : 1;
            const detail::Int64View conn(conn_array);
            for (std::size_t r = 0; r < cb.NumCells(); ++r) {
                os << n;
                for (std::size_t j = 0; j < n; ++j)
                    os << " " << conn[r * n + j];
                os << "\n";
            }
        }
    }
}

}  // namespace meshioplusplus
