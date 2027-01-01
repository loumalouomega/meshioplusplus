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
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/vtu.hpp"
#include "../detail/region_field_data.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/detail/vtk_xml.hpp"
#include "meshioplusplus/detail/vtu_binary.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/vtk_common.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "../detail/block_sink.hpp"
#include "../detail/row_writer.hpp"
#include "../detail/text_utils.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/vtk_xml_write.hpp"
#include "../detail/vtu_decode.hpp"
#include "../detail/vtk_hex_order.hpp"
#include "../detail/vtk_polyhedron.hpp"
#include "../detail/vtk_write_cell.hpp"
#include "../detail/ghost_names.hpp"

namespace meshioplusplus {

namespace {

using detail::cols;
using detail::vtu_ascii_ndarray;
using detail::vtu_type_str;

// Bytes [Offset, Offset + N) of an array of `Isz`-byte items into pDst, for
// the streaming encoders (detail::VtuFill): `rItems(First, Last, pOut)` writes
// the items [First, Last) to pOut. The encoders ask for whole 32 KiB blocks
// and every item is 1, 2, 4 or 8 bytes, so a window never cuts an item.
template <class F>
void vtu_fill_items(std::size_t Offset, std::size_t N, unsigned char* pDst, std::size_t Isz,
                    const F& rItems) {
    if (Offset % Isz != 0 || N % Isz != 0)
        throw WriteError("VTU: a streamed window cuts an item of " + std::to_string(Isz) +
                         " bytes");
    rItems(Offset / Isz, (Offset + N) / Isz, pDst);
}

// One fixed-size cell block of a VTU piece: where its cells and connectivity
// start in the piece's arrays, and how a row maps to VTK's node order.
struct VtuBlockRun {
    std::size_t mCellBase = 0;
    std::size_t mConnBase = 0;
    std::size_t mNumCells = 0;
    std::size_t mK = 0;
    std::int64_t mType = 0;
    std::vector<int> mOrder;
    std::unique_ptr<detail::Int64View> mpConn;
};

// The int64 items [First, Last) of a piece-wide array whose items belong to
// blocks by the range [Base(b), Base(b) + Count(b)), as `rValue(b, i)` (i local
// to the block), written to pOut -- each block's share in parallel.
template <class B, class C, class V>
void vtu_fill_block_items(const std::vector<VtuBlockRun>& rRuns, std::size_t First,
                          std::size_t Last, unsigned char* pOut, const B& rBase, const C& rCount,
                          const V& rValue) {
    for (const VtuBlockRun& run : rRuns) {
        const std::size_t base = rBase(run);
        const std::size_t lo = std::max(First, base);
        const std::size_t hi = std::min(Last, base + rCount(run));
        if (lo >= hi)
            continue;
        parallel_for_bw(hi - lo, [&](std::size_t t) {
            const std::int64_t v = rValue(run, lo + t - base);
            std::memcpy(pOut + (lo + t - First) * sizeof(std::int64_t), &v, sizeof(v));
        });
    }
}

// Where the arrays of a file with an `<AppendedData>` section go: each one's
// size header and payload (or block header and compressed blocks), unencoded,
// its `offset` counted from the byte after the section's leading underscore.
class VtuAppended {
public:
    virtual ~VtuAppended() = default;
    /// The offset of the array the next `Put` takes.
    virtual std::size_t Offset() const = 0;
    /// `rFill` may only be called when the values are there (`HasValues`).
    virtual void Put(std::size_t N, const detail::VtuFill& rFill, bool HasValues) = 0;
};

// The payload of a whole mesh, held until the XML before it is written.
class VtuAppendedBuffer final : public VtuAppended {
public:
    VtuAppendedBuffer(detail::VtkCodec Codec, std::size_t Hsz) : mCodec(Codec), mHsz(Hsz) {}
    std::size_t Offset() const override { return mBytes.size(); }
    void Put(std::size_t N, const detail::VtuFill& rFill, bool) override {
        detail::vtu_encode_raw_stream(N, mCodec, mHsz, rFill, mBytes);
    }
    std::vector<unsigned char> mBytes;

private:
    detail::VtkCodec mCodec;
    std::size_t mHsz;
};

const NDArray& vtu_doc_array(const std::string& rName, const NDArray& rArray, NDArray& rScratch) {
    if (!detail::is_declared_only(rArray))
        return detail::vtu_disk_array(rName, rArray, rScratch);
    rScratch =
        detail::declared_array(detail::vtu_disk_dtype(rName, rArray.Dtype()), rArray.Shape());
    return rScratch;
}

std::vector<std::pair<std::string, NDArray>> vtu_region_arrays(const Mesh& rMesh) {
    return detail::regions_to_field_arrays(rMesh, nullptr);
}

std::vector<std::pair<std::string, NDArray>> vtu_region_arrays(const detail::BlockShell& rShell) {
    return detail::regions_to_field_arrays(rShell);
}

// The document up to `</UnstructuredGrid>`, of a mesh or of the shell of one
// (`detail/block_sink.hpp`). With `pAppended` every array is written as
// `format="appended"` and its payload handed over; otherwise it goes inline.
template <class M>
void vtu_write_doc(std::ostream& os, const M& rMesh, bool binary, detail::VtkCodec codec,
                   std::size_t hsz, VtuAppended* pAppended, bool ShareFaces = false) {
    const bool is_appended = pAppended != nullptr;
    const NDArray& points = rMesh.Points();
    const std::size_t num_points = rMesh.NumPoints();
    const std::size_t dim = rMesh.PointDim();
    const std::size_t pt_isz = dtype_size(points.Dtype());

    std::size_t total_cells = 0;
    for (const auto cb : rMesh.CellRange())
        total_cells += cb.NumCells();

    const char* fmt = is_appended ? "appended" : (binary ? "binary" : "ascii");

    auto da_header = [&](const char* pType, const std::string& name, int ncomp) {
        os << "<DataArray type=\"" << pType << "\" Name=\"" << detail::TextUtils::XmlEscape(name)
           << "\"";
        if (ncomp > 0)
            os << " NumberOfComponents=\"" << ncomp << "\"";
        os << " format=\"" << fmt << "\"";
        if (is_appended)
            os << " offset=\"" << pAppended->Offset() << "\"";
        os << ">\n";
    };
    // Every binary array goes out through the streaming encoders, which ask
    // `rFill` for its bytes a fixed batch at a time: an array generated on
    // the fly (the padded points, the cell arrays) is never held whole, nor
    // are its compressed blocks' copies or its base64 text (roadmap §6.1).
    auto emit_stream = [&](std::size_t n, const detail::VtuFill& rFill, bool HasValues = false) {
        if (is_appended) {
            pAppended->Put(n, rFill, HasValues);
        } else {
            detail::vtu_write_binary_stream(os, n, binary ? codec : detail::VtkCodec::None, hsz,
                                            rFill);
            os << "\n";
        }
    };
    auto emit_bin = [&](const unsigned char* pD, std::size_t n) {
        emit_stream(
            n,
            [pD](std::size_t Off, std::size_t N, unsigned char* pDst) {
                std::memcpy(pDst, pD + Off, N);
            },
            reinterpret_cast<const std::byte*>(pD) != detail::declared_only_tag());
    };

    // VTK XML 2.2 (VTK 9.1) is the first version whose higher-order hexahedra
    // list edges 10 and 11 in the order meshio++ holds; an older one tells VTK to
    // swap them (detail/vtk_hex_order.hpp), so a mesh with such cells says 2.2.
    // Shared polyhedron faces need 2.5, the first with -(n + 1) face ids.
    bool hex_order = false, share_faces = false;
    for (const auto cb : rMesh.CellRange()) {
        const auto vtk_type = detail::vtk_type_for_write(cb.Type());
        hex_order = hex_order || (vtk_type && detail::vtk_hex_order_applies(*vtk_type));
        share_faces = share_faces || (ShareFaces && cb.IsPolyhedron());
    }
    const char* version = share_faces ? "2.5" : (hex_order ? "2.2" : "0.1");
    detail::vtk_xml_prolog(os, "UnstructuredGrid", version, binary, codec, hsz);
    os << "<UnstructuredGrid>\n";
    // Field data belongs to the dataset, not to a piece: VTK writes it on the grid,
    // before the <Piece>. Guarded, so a mesh without any writes the bytes it always did.
    // Named regions ride here too (detail/region_field_data.hpp); a VTU's file
    // cell order is block-major, so no cell translation is needed.
    const std::vector<std::pair<std::string, NDArray>> region_arrays = vtu_region_arrays(rMesh);
    std::vector<std::pair<std::string, const NDArray*>> field_arrays;
    for (const auto& name : rMesh.FieldDataNames()) {
        if (detail::is_region_field_name(name)) {
            log::warn("vtu: field_data '{}' uses the region naming convention; not written", name);
            continue;
        }
        const auto& array = rMesh.FieldData(name);
        const auto& shape = array.Shape();
        if (shape.size() > 1 && std::find(shape.begin() + 1, shape.end(), 0) != shape.end()) {
            log::warn("vtu: field_data '{}' has zero components; not written", name);
            continue;
        }
        field_arrays.emplace_back(name, &array);
    }
    for (const auto& [name, arr] : region_arrays)
        field_arrays.emplace_back(name, &arr);
    if (!field_arrays.empty()) {
        os << "<FieldData>\n";
        for (const auto& [name, p_arr] : field_arrays) {
            const NDArray& arr = *p_arr;
            if (!is_appended) {
                detail::vtu_write_field_array(os, name, arr, binary,
                                              binary ? codec : detail::VtkCodec::None, hsz);
                continue;
            }
            // vtu_write_field_array's element, with the payload appended.
            const std::vector<std::size_t>& shape = arr.Shape();
            os << "<DataArray type=\"" << vtu_type_str(arr.Dtype()) << "\" Name=\""
               << detail::TextUtils::XmlEscape(name) << "\" NumberOfTuples=\""
               << (shape.empty() ? 1 : shape[0]) << "\"";
            if (shape.size() >= 2) {
                std::size_t components = 1;
                for (std::size_t d = 1; d < shape.size(); ++d)
                    components *= shape[d];
                os << " NumberOfComponents=\"" << components << "\"";
            }
            os << R"( format="appended" offset=")" << pAppended->Offset() << "\">\n";
            emit_bin(reinterpret_cast<const unsigned char*>(arr.Data()), arr.Nbytes());
            os << "</DataArray>\n";
        }
        os << "</FieldData>\n";
    }
    os << "<Piece NumberOfPoints=\"" << num_points << "\" NumberOfCells=\"" << total_cells
       << "\">\n";

    // Points (3 components; pad 2D with zero z).
    os << "<Points>\n";
    da_header(vtu_type_str(points.Dtype()), "Points", 3);
    if (binary) {
        // Three components per point, generated a window at a time: a 3-D
        // array streams as it is, a 2-D one with a zero z per point.
        const auto* src = reinterpret_cast<const unsigned char*>(points.Data());
        if (dim == 3) {
            emit_bin(src, num_points * 3 * pt_isz);
        } else {
            emit_stream(
                num_points * 3 * pt_isz, [&](std::size_t Off, std::size_t N, unsigned char* pDst) {
                    vtu_fill_items(Off, N, pDst, pt_isz,
                                   [&](std::size_t First, std::size_t Last, unsigned char* pOut) {
                                       parallel_for(Last - First, [&](std::size_t t) {
                                           const std::size_t i = First + t;
                                           const std::size_t r = i / 3, c = i % 3;
                                           unsigned char* o = pOut + t * pt_isz;
                                           if (c < dim)
                                               std::memcpy(o, src + (r * dim + c) * pt_isz, pt_isz);
                                           else
                                               std::memset(o, 0, pt_isz);
                                       });
                                   });
                });
        }
    } else {
        const detail::DoubleView pv(points);
        const detail::CNumber num;
        detail::write_row_chunks(
            os, num_points, [&](std::size_t First, std::size_t Last, std::string& rBuf) {
                for (std::size_t r = First; r < Last; ++r)
                    for (std::size_t c = 0; c < 3; ++c) {
                        num.Append(rBuf, "%.11e", (c < dim) ? pv[r * dim + c] : 0.0);
                        rBuf += '\n';
                    }
            });
    }
    os << "</DataArray>\n</Points>\n";

    if (rMesh.NumCellBlocks() != 0) {
        // Build connectivity / offsets / types (Int64) into pre-sized arrays.
        // Per-block offsets are closed-form (conn_base + (r+1)*k), so rows are
        // independent and each block fills in parallel.
        std::size_t ncells = 0;
        bool any_polyhedron = false, any_ragged = false;
        for (const auto cb : rMesh.CellRange()) {
            ncells += cb.NumCells();
            if (cb.IsPolyhedron())
                any_polyhedron = true;
            else if (cb.IsRagged())
                any_ragged = true;
        }
        if (binary && !any_polyhedron && !any_ragged) {
            // Fixed-size blocks only: every item of connectivity, offsets and
            // types is closed-form in its block, so the three arrays are
            // generated a window at a time by the streaming encoder rather
            // than built whole (they are 3 x 8 bytes per cell plus 8 per node).
            std::vector<VtuBlockRun> runs;
            std::size_t cell_base = 0, conn_base = 0;
            for (const auto cb : rMesh.CellRange()) {
                const auto vtk_type = detail::vtk_type_for_write(cb.Type());
                if (!vtk_type)
                    throw WriteError("Unknown cell type for VTU: " + cb.Type());
                VtuBlockRun run;
                run.mCellBase = cell_base;
                run.mConnBase = conn_base;
                run.mNumCells = cb.NumCells();
                run.mK = cols(cb.Conn());
                run.mType = *vtk_type;
                run.mOrder = detail::vtk_order_for_write(cb.Type());
                // A declared array (`BlockWriter`) has no values to read or convert.
                if (!detail::is_declared_only(cb.Conn()))
                    run.mpConn = std::make_unique<detail::Int64View>(cb.Conn());
                cell_base += run.mNumCells;
                conn_base += run.mNumCells * run.mK;
                runs.push_back(std::move(run));
            }
            const auto cell_of = [](const VtuBlockRun& rRun) { return rRun.mCellBase; };
            const auto cells_in = [](const VtuBlockRun& rRun) { return rRun.mNumCells; };
            const auto stream_i64 = [&](const char* pName, std::size_t count, const auto& rItems) {
                da_header("Int64", pName, 0);
                emit_stream(count * sizeof(std::int64_t),
                            [&](std::size_t Off, std::size_t N, unsigned char* pDst) {
                                vtu_fill_items(Off, N, pDst, sizeof(std::int64_t), rItems);
                            });
                os << "</DataArray>\n";
            };
            os << "<Cells>\n";
            stream_i64(
                "connectivity", conn_base,
                [&](std::size_t First, std::size_t Last, unsigned char* pOut) {
                    vtu_fill_block_items(
                        runs, First, Last, pOut,
                        [](const VtuBlockRun& rRun) { return rRun.mConnBase; },
                        [](const VtuBlockRun& rRun) { return rRun.mNumCells * rRun.mK; },
                        [](const VtuBlockRun& rRun, std::size_t i) {
                            const std::size_t r = i / rRun.mK, j = i % rRun.mK;
                            const std::size_t col =
                                rRun.mOrder.empty() ? j : static_cast<std::size_t>(rRun.mOrder[j]);
                            return (*rRun.mpConn)[r * rRun.mK + col];
                        });
                });
            stream_i64("offsets", cell_base,
                       [&](std::size_t First, std::size_t Last, unsigned char* pOut) {
                           vtu_fill_block_items(runs, First, Last, pOut, cell_of, cells_in,
                                                [](const VtuBlockRun& rRun, std::size_t r) {
                                                    return static_cast<std::int64_t>(
                                                        rRun.mConnBase + (r + 1) * rRun.mK);
                                                });
                       });
            stream_i64("types", cell_base,
                       [&](std::size_t First, std::size_t Last, unsigned char* pOut) {
                           vtu_fill_block_items(
                               runs, First, Last, pOut, cell_of, cells_in,
                               [](const VtuBlockRun& rRun, std::size_t) { return rRun.mType; });
                       });
            os << "</Cells>\n";
        } else {
            std::vector<std::int64_t> connectivity, offsets, types;
            offsets.reserve(ncells);
            types.reserve(ncells);
            // VTK_POLYHEDRON's face stream, and one END offset per cell into it.
            // A NON-polyhedral cell carries -1 -- that is exactly how VTU expresses
            // a mesh mixing polyhedra with other types, which is why meshio++
            // supports mixing where the Python reference historically did not (an
            // OpenFOAM mesh always mixes hexahedra, polyhedra and boundary faces).
            // With shared faces the stream gives way to a face table and the ids of
            // each cell's faces, an empty span for a non-polyhedral cell.
            std::vector<std::int64_t> faces, face_offsets;
            detail::VtkFaceTable table(/*Share=*/true);
            std::vector<std::int64_t> faces_per_cell;
            if (any_polyhedron)
                face_offsets.reserve(ncells);

            for (const auto cb : rMesh.CellRange()) {
                const std::size_t nc = cb.NumCells();
                if (cb.IsPolyhedron()) {
                    for (std::size_t r = 0; r < nc; ++r) {
                        // The cell-node connectivity VTK wants is the SORTED UNIQUE
                        // node set of the cell; the face structure lives entirely
                        // in `faces`. Sorted-unique matches the Python reference
                        // exactly -- a different order would give ParaView a
                        // different point set for the same cell.
                        std::vector<std::int64_t> uniq;
                        if (!share_faces)
                            faces.push_back(static_cast<std::int64_t>(cb.NumFaces(r)));
                        for (std::size_t f = 0; f < cb.NumFaces(r); ++f) {
                            const auto face = cb.Face(r, f);
                            uniq.insert(uniq.end(), face.first, face.first + face.second);
                            if (share_faces) {
                                table.Add(face.first, face.second);
                                continue;
                            }
                            faces.push_back(static_cast<std::int64_t>(face.second));
                            faces.insert(faces.end(), face.first, face.first + face.second);
                        }
                        if (share_faces) {
                            faces_per_cell.resize(types.size(), 0);
                            faces_per_cell.push_back(static_cast<std::int64_t>(cb.NumFaces(r)));
                        }
                        std::sort(uniq.begin(), uniq.end());
                        uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
                        connectivity.insert(connectivity.end(), uniq.begin(), uniq.end());
                        offsets.push_back(static_cast<std::int64_t>(connectivity.size()));
                        types.push_back(42);
                        face_offsets.push_back(static_cast<std::int64_t>(faces.size()));
                    }
                    continue;
                }
                if (cb.IsRagged()) {
                    // A jagged polygon block: VTK_POLYGON with a per-cell size.
                    for (std::size_t r = 0; r < nc; ++r) {
                        for (std::size_t j = 0; j < cb.RowSize(r); ++j)
                            connectivity.push_back(cb.Row(r)[j]);
                        offsets.push_back(static_cast<std::int64_t>(connectivity.size()));
                        types.push_back(7);  // VTK_POLYGON
                        if (any_polyhedron)
                            face_offsets.push_back(-1);
                    }
                    continue;
                }
                const NDArray& conn = cb.Conn();
                const std::size_t k = cols(conn);
                std::vector<int> order = detail::vtk_order_for_write(cb.Type());
                const auto found = detail::vtk_type_for_write(cb.Type());
                if (!found)
                    throw WriteError("Unknown cell type for VTU: " + cb.Type());
                const std::int64_t vtk_type = *found;
                // Rows are independent: each one's slots and offset are closed-form.
                const detail::Int64View cv(conn);
                const std::size_t cbase = connectivity.size();
                const std::size_t rbase = offsets.size();
                connectivity.resize(cbase + nc * k);
                offsets.resize(rbase + nc);
                types.resize(rbase + nc, vtk_type);
                if (any_polyhedron)
                    face_offsets.resize(face_offsets.size() + nc, -1);
                parallel_for_bw(nc, [&](std::size_t r) {
                    for (std::size_t j = 0; j < k; ++j) {
                        const std::size_t col =
                            order.empty() ? j : static_cast<std::size_t>(order[j]);
                        connectivity[cbase + r * k + j] = cv[r * k + col];
                    }
                    offsets[rbase + r] = static_cast<std::int64_t>(cbase + (r + 1) * k);
                });
            }

            auto emit_i64 = [&](const char* pName, const std::vector<std::int64_t>& v) {
                detail::vtk_xml_emit_i64(os, binary, da_header, emit_bin, pName, v);
            };

            os << "<Cells>\n";
            emit_i64("connectivity", connectivity);
            emit_i64("offsets", offsets);
            emit_i64("types", types);
            if (share_faces) {
                faces_per_cell.resize(types.size(), 0);
                emit_i64("face_connectivity", table.mConnectivity);
                emit_i64("face_offsets", detail::vtk_span_ends(table.mSizes));
                emit_i64("polyhedron_to_faces", table.mToFaces);
                emit_i64("polyhedron_offsets", detail::vtk_span_ends(faces_per_cell));
            } else if (any_polyhedron) {
                emit_i64("faces", faces);
                emit_i64("faceoffsets", face_offsets);
            }
            os << "</Cells>\n";
        }
    }

    // A `RationalWeights` point array and a `HigherOrderDegrees` cell array are
    // marked as such (since v16.40.0), which is how VTK finds the weights and
    // degrees of Bezier cells; a mesh without them writes the same bytes.
    if (rMesh.NumPointData() != 0) {
        os << (rMesh.HasPointData("RationalWeights")
                   ? "<PointData RationalWeights=\"RationalWeights\">\n"
                   : "<PointData>\n");
        for (const auto& name : rMesh.PointDataNames()) {
            NDArray scratch;
            const NDArray& d = vtu_doc_array(name, rMesh.PointData(name), scratch);
            int ncomp = (d.Shape().size() >= 2) ? static_cast<int>(cols(d)) : 0;
            da_header(vtu_type_str(d.Dtype()), name, ncomp);
            if (binary)
                emit_bin(reinterpret_cast<const unsigned char*>(d.Data()), d.Nbytes());
            else
                vtu_ascii_ndarray(os, d);
            os << "</DataArray>\n";
        }
        os << "</PointData>\n";
    }

    if (rMesh.NumCellData() != 0) {
        os << (rMesh.HasCellData("HigherOrderDegrees")
                   ? "<CellData HigherOrderDegrees=\"HigherOrderDegrees\">\n"
                   : "<CellData>\n");
        for (const auto& name : rMesh.CellDataNames()) {
            const std::size_t nblocks = rMesh.CellDataNumBlocks(name);
            if (nblocks == 0)
                continue;
            NDArray scratch;
            const NDArray& first = rMesh.CellData(name, 0);
            int ncomp = (first.Shape().size() >= 2) ? static_cast<int>(cols(first)) : 0;
            da_header(vtu_type_str(detail::vtu_disk_dtype(name, first.Dtype())), name, ncomp);
            if (binary && nblocks == 1) {
                // One block: its bytes go out as they are, with no copy.
                const NDArray& blk = vtu_doc_array(name, first, scratch);
                emit_bin(reinterpret_cast<const unsigned char*>(blk.Data()), blk.Nbytes());
            } else if (binary) {
                // The blocks' bytes in turn, streamed from each block in
                // place rather than concatenated into one buffer first.
                std::vector<NDArray> scratches(nblocks);
                std::vector<const NDArray*> blks(nblocks);
                std::vector<std::size_t> starts(nblocks + 1, 0);
                for (std::size_t bi = 0; bi < nblocks; ++bi) {
                    blks[bi] = &vtu_doc_array(name, rMesh.CellData(name, bi), scratches[bi]);
                    starts[bi + 1] = starts[bi] + blks[bi]->Nbytes();
                }
                emit_stream(starts[nblocks], [&](std::size_t Off, std::size_t N,
                                                 unsigned char* pDst) {
                    for (std::size_t bi = 0; bi < nblocks; ++bi) {
                        const std::size_t lo = std::max(Off, starts[bi]);
                        const std::size_t hi = std::min(Off + N, starts[bi + 1]);
                        if (lo < hi)
                            std::memcpy(pDst + (lo - Off),
                                        reinterpret_cast<const unsigned char*>(blks[bi]->Data()) +
                                            (lo - starts[bi]),
                                        hi - lo);
                    }
                });
            } else {
                for (std::size_t bi = 0; bi < nblocks; ++bi)
                    vtu_ascii_ndarray(os, vtu_doc_array(name, rMesh.CellData(name, bi), scratch));
            }
            os << "</DataArray>\n";
        }
        os << "</CellData>\n";
    }

    os << "</Piece>\n</UnstructuredGrid>\n";
}

constexpr const char* kVtuAppendedOpen = "<AppendedData encoding=\"raw\">\n_";
constexpr const char* kVtuAppendedClose = "\n</AppendedData>\n";
constexpr const char* kVtuClose = "</VTKFile>\n";

// The writer behind write_vtu_codec and write_vtu_appended.
void vtu_write_impl(const std::string& rPath, const Mesh& rMesh, bool binary,
                    detail::VtkCodec codec, bool Appended, bool ShareFaces) {
    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open file for writing: " + rPath);
    // UInt64 size headers only where an uncompressed array could pass 4 GiB
    // (compressed ones count 32 KiB blocks); everything else keeps its bytes.
    const std::size_t hsz = detail::vtk_xml_size_header_bytes(rMesh, binary, codec);
    VtuAppendedBuffer appended(codec, hsz);
    vtu_write_doc(os, rMesh, binary, codec, hsz, Appended ? &appended : nullptr, ShareFaces);
    if (Appended) {
        os << kVtuAppendedOpen;
        os.write(reinterpret_cast<const char*>(appended.mBytes.data()),
                 static_cast<std::streamsize>(appended.mBytes.size()));
        os << kVtuAppendedClose;
    }
    os << kVtuClose;
}

// What a declared mesh's appended arrays are, in file order: a first pass over
// the document finds their sizes and keeps the values there are (field data and
// regions); a second one, given the offsets, writes the XML.
class VtuAppendedPlan final : public VtuAppended {
public:
    struct Item {
        std::size_t mBytes = 0;
        bool mHasValues = false;
        std::vector<unsigned char> mValues;
    };
    std::size_t Offset() const override {
        return mAt < mOffsets.size() ? mOffsets[mAt] : std::size_t{0};
    }
    void Put(std::size_t N, const detail::VtuFill& rFill, bool HasValues) override {
        ++mAt;
        if (!mOffsets.empty())
            return;
        Item item{N, HasValues, {}};
        if (HasValues) {
            item.mValues.resize(N);
            rFill(0, N, item.mValues.data());
        }
        mItems.push_back(std::move(item));
    }
    void SetOffsets(std::vector<std::size_t> Offsets) {
        mOffsets = std::move(Offsets);
        mAt = 0;
    }
    std::vector<Item> mItems;

private:
    std::vector<std::size_t> mOffsets;
    std::size_t mAt = 0;
};

// `BlockWriter`'s VTU. Uncompressed, every offset is known from the header, so
// the XML goes first and the values straight after it. Compressed, the values go
// to a spool file beside the output until their sizes, and so the offsets, are.
class VtuBlockSink final : public detail::BlockSink {
public:
    VtuBlockSink(std::string Path, const detail::BlockShell& rShell, detail::VtkCodec Codec)
        : mPath(std::move(Path)),
          mSpool(mPath + ".appended"),
          mrShell(rShell),
          mCodec(Codec),
          mCompressed(Codec != detail::VtkCodec::None),
          mHsz(mCompressed ? 4 : detail::vtk_xml_header_bytes(rShell)) {
        if (mCompressed)
            detail::vtk_codec_require_write(Codec);
        auto dry = detail::make_classic_ostringstream();
        WriteDoc(dry);
        mOs =
            std::make_unique<std::ofstream>(detail::make_classic_ofstream(mPath, std::ios::binary));
        if (!*mOs)
            throw WriteError("Could not open file for writing: " + mPath);
        if (mCompressed) {
            mPayload = std::make_unique<std::ofstream>(
                detail::make_classic_ofstream(mSpool, std::ios::binary));
            if (!*mPayload) {
                Abandon();
                throw WriteError("Could not open file for writing: " + mSpool);
            }
        } else {
            std::vector<std::size_t> offsets;
            for (const VtuAppendedPlan::Item& r_item : mPlan.mItems) {
                offsets.push_back(mOffset);
                mOffset += mHsz + r_item.mBytes;
            }
            mPlan.SetOffsets(std::move(offsets));
            WriteDoc(*mOs);
            *mOs << kVtuAppendedOpen;
        }
        for (; mItem < mPlan.mItems.size() && mPlan.mItems[mItem].mHasValues;) {
            BeginArray();
            Put(mPlan.mItems[mItem].mValues.data(), mPlan.mItems[mItem].mBytes);
            EndArray();
        }
    }

    void Begin(const detail::BlockSlot& rSlot) override {
        if (rSlot.mBlock == 0)
            BeginArray();
    }

    void Write(const detail::BlockSlot& rSlot, const NDArray& rRows) override {
        const std::size_t n = rRows.Shape()[0];
        switch (rSlot.mKind) {
            case detail::BlockSlot::Kind::Points:
                PutPoints(rRows, n);
                return;
            case detail::BlockSlot::Kind::Cells:
                PutCells(rSlot.mBlock, rRows, n);
                return;
            default: {
                const bool point = rSlot.mKind == detail::BlockSlot::Kind::PointData;
                const BlockWriterHeader& h = mrShell.Header();
                const std::string& name = (point ? h.mPointData : h.mCellData)[rSlot.mArray].mName;
                NDArray scratch;
                const NDArray& rows = detail::vtu_disk_array(name, rRows, scratch);
                Put(reinterpret_cast<const unsigned char*>(rows.Data()), rows.Nbytes());
            }
        }
    }

    void End(const detail::BlockSlot& rSlot) override {
        const bool cells = rSlot.mKind == detail::BlockSlot::Kind::Cells;
        const bool blocks = cells || rSlot.mKind == detail::BlockSlot::Kind::CellData;
        if (blocks && rSlot.mBlock + 1 < mrShell.NumCellBlocks())
            return;
        EndArray();
        if (!cells)
            return;
        // The offsets and types arrays follow the connectivity.
        std::int64_t end = 0;
        PutPerCell([&](std::size_t Block) {
            const auto k = static_cast<std::int64_t>(mrShell.Cells(Block).NodesPerCell());
            return [&end, k] { return end += k; };
        });
        PutPerCell([&](std::size_t Block) {
            const std::int64_t type =
                detail::vtk_type_for_write(mrShell.Cells(Block).Type()).value();
            return [type] { return type; };
        });
    }

    void Finish() override {
        if (mCompressed) {
            mPayload->close();
            if (!*mPayload)
                throw WriteError("VTU: could not write " + mSpool);
            mPlan.SetOffsets(mOffsets);
            WriteDoc(*mOs);
            *mOs << kVtuAppendedOpen;
            auto spool = detail::make_classic_ifstream(mSpool, std::ios::binary);
            if (mOffset != 0)
                *mOs << spool.rdbuf();
            spool.close();
            std::error_code ignored;
            std::filesystem::remove(mSpool, ignored);
        }
        *mOs << kVtuAppendedClose << kVtuClose;
        mOs->close();
        if (!*mOs)
            throw WriteError("VTU: could not write " + mPath);
    }

    void Abandon() noexcept override {
        if (mPayload)
            mPayload->close();
        if (mOs)
            mOs->close();
        std::error_code ignored;
        std::filesystem::remove(mSpool, ignored);
        std::filesystem::remove(mPath, ignored);
    }

private:
    void WriteDoc(std::ostream& rOs) {
        vtu_write_doc(rOs, mrShell, /*binary=*/true, mCodec, mHsz, &mPlan);
    }

    void PutBytes(std::ofstream& rOs, const std::vector<unsigned char>& rBytes) {
        rOs.write(reinterpret_cast<const char*>(rBytes.data()),
                  static_cast<std::streamsize>(rBytes.size()));
    }

    void BeginArray() {
        const std::size_t n = mPlan.mItems[mItem].mBytes;
        std::vector<unsigned char> head;
        if (!mCompressed) {
            detail::vtu_put_size_header(n, mHsz, head);
            PutBytes(*mOs, head);
            return;
        }
        // The block sizes come first in the array: room now, values at the end.
        const std::size_t blocks = (n + detail::kVtuBlockBytes - 1) / detail::kVtuBlockBytes;
        head.assign((3 + blocks) * mHsz, 0);
        mOffsets.push_back(mOffset);
        PutBytes(*mPayload, head);
        mOffset += head.size();
        mSizes.clear();
    }

    void Compress(const unsigned char* pData, std::size_t N) {
        mPacked.clear();
        detail::vtu_compress_blocks(pData, N, mCodec, mSizes, mPacked);
        PutBytes(*mPayload, mPacked);
        mOffset += mPacked.size();
    }

    void Put(const unsigned char* pData, std::size_t N) {
        if (!mCompressed) {
            mOs->write(reinterpret_cast<const char*>(pData), static_cast<std::streamsize>(N));
        } else {
            // Whole blocks go straight from the slice; what cuts one waits.
            if (!mPending.empty()) {
                const std::size_t take = std::min(N, detail::kVtuBlockBytes - mPending.size());
                // resize + memcpy: GCC 13 at -O3 reports a false -Wstringop-overflow on insert.
                const std::size_t have = mPending.size();
                mPending.resize(have + take);
                std::memcpy(mPending.data() + have, pData, take);
                pData += take;
                N -= take;
                if (mPending.size() < detail::kVtuBlockBytes)
                    return;
                Compress(mPending.data(), mPending.size());
                mPending.clear();
            }
            const std::size_t whole = N / detail::kVtuBlockBytes * detail::kVtuBlockBytes;
            if (whole != 0)
                Compress(pData, whole);
            mPending.assign(pData + whole, pData + N);
        }
        if (!(mCompressed ? *mPayload : *mOs))
            throw WriteError("VTU: could not write " + (mCompressed ? mSpool : mPath));
    }

    void EndArray() {
        if (mCompressed) {
            if (!mPending.empty())
                Compress(mPending.data(), mPending.size());
            mPending.clear();
            std::vector<unsigned char> head;
            detail::vtu_put_blocks_header(mPlan.mItems[mItem].mBytes, mSizes, mHsz, head);
            mPayload->seekp(static_cast<std::streamoff>(mOffsets.back()));
            PutBytes(*mPayload, head);
            mPayload->seekp(0, std::ios::end);
        }
        ++mItem;
    }

    void PutPoints(const NDArray& rRows, std::size_t N) {
        const std::size_t dim = mrShell.PointDim(), item = dtype_size(rRows.Dtype());
        const auto* src = reinterpret_cast<const unsigned char*>(rRows.Data());
        if (dim == 3) {
            Put(src, rRows.Nbytes());
            return;
        }
        mWindow.assign(N * 3 * item, 0);
        parallel_for_bw(N, [&](std::size_t i) {
            std::memcpy(mWindow.data() + 3 * i * item, src + i * dim * item, dim * item);
        });
        Put(mWindow.data(), mWindow.size());
    }

    void PutCells(std::size_t Block, const NDArray& rRows, std::size_t N) {
        const std::size_t k = mrShell.Cells(Block).NodesPerCell();
        const std::vector<int> order = detail::vtk_order_for_write(mrShell.Cells(Block).Type());
        const detail::Int64View conn(rRows);
        mWindow.resize(N * k * sizeof(std::int64_t));
        parallel_for_bw(N * k, [&](std::size_t i) {
            const std::size_t r = i / k, j = i % k;
            const std::int64_t v =
                conn[r * k + (order.empty() ? j : static_cast<std::size_t>(order[j]))];
            std::memcpy(mWindow.data() + i * sizeof(v), &v, sizeof(v));
        });
        Put(mWindow.data(), mWindow.size());
    }

    // One int64 array with a value per cell, `rBlock(b)` giving the generator
    // of block b's values.
    template <class F>
    void PutPerCell(const F& rBlock) {
        constexpr std::size_t window = detail::kBlockWindowBytes / sizeof(std::int64_t);
        BeginArray();
        std::vector<std::int64_t> values;
        for (std::size_t b = 0; b < mrShell.NumCellBlocks(); ++b) {
            auto next = rBlock(b);
            const std::size_t n = mrShell.Cells(b).NumCells();
            for (std::size_t r = 0; r < n; r += window) {
                values.resize(std::min(window, n - r));
                for (std::int64_t& v : values)
                    v = next();
                Put(reinterpret_cast<const unsigned char*>(values.data()),
                    values.size() * sizeof(std::int64_t));
            }
        }
        EndArray();
    }

    std::string mPath, mSpool;
    const detail::BlockShell& mrShell;
    detail::VtkCodec mCodec;
    bool mCompressed;
    std::size_t mHsz;
    VtuAppendedPlan mPlan;
    std::unique_ptr<std::ofstream> mOs, mPayload;  // the second only when compressed
    std::size_t mItem = 0;                         ///< the array being written, into the plan
    std::size_t mOffset = 0;                       ///< payload bytes so far
    std::vector<std::size_t> mOffsets, mSizes;
    std::vector<unsigned char> mPending, mPacked, mWindow;
};

}  // namespace

std::unique_ptr<detail::BlockSink> detail::make_vtu_block_sink(const std::string& rPath,
                                                               const BlockShell& rShell,
                                                               VtkCodec Codec) {
    return std::make_unique<VtuBlockSink>(rPath, rShell, Codec);
}

void write_vtu(const std::string& rPath, const Mesh& rMesh, bool binary, bool zlib) {
    // The historical bool API, preserved exactly: zlib stays the only codec it
    // can select, so existing callers are unaffected.
    write_vtu_codec(rPath, rMesh, binary, zlib ? detail::VtkCodec::Zlib : detail::VtkCodec::None);
}

void write_vtu_codec(const std::string& rPath, const Mesh& rMesh, bool binary,
                     detail::VtkCodec codec, bool ShareFaces) {
    vtu_write_impl(rPath, rMesh, binary, codec, /*Appended=*/false, ShareFaces);
}

void write_vtu_appended(const std::string& rPath, const Mesh& rMesh, detail::VtkCodec codec,
                        bool ShareFaces) {
    vtu_write_impl(rPath, rMesh, /*binary=*/true, codec, /*Appended=*/true, ShareFaces);
}

}  // namespace meshioplusplus
