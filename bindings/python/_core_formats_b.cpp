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

// The `_core` bindings of the formats, from Patran on, and their series writers.
// System includes
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/detail/colormap.hpp"
#include "meshioplusplus/detail/nastran_model.hpp"
#include "meshioplusplus/detail/node_order.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/amrex.hpp"
#include "meshioplusplus/formats/patran.hpp"
#include "meshioplusplus/formats/elmer.hpp"
#include "meshioplusplus/formats/febio.hpp"
#include "meshioplusplus/formats/xplt.hpp"
#include "meshioplusplus/formats/zarr.hpp"
#include "meshioplusplus/formats/ansys.hpp"
#include "meshioplusplus/formats/ansys_rst.hpp"
#include "meshioplusplus/formats/ansysinp.hpp"
#include "meshioplusplus/formats/avsucd.hpp"
#include "meshioplusplus/formats/block_writer.hpp"
#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/formats/cgns.hpp"
#include "meshioplusplus/formats/h5m.hpp"
#include "meshioplusplus/formats/hmf.hpp"
#include "meshioplusplus/formats/med.hpp"
#include "meshioplusplus/formats/vtkhdf.hpp"
#include "meshioplusplus/formats/vtkhdf_time_series.hpp"
#endif
#include "meshioplusplus/formats/dolfin.hpp"
#include "meshioplusplus/formats/ensight.hpp"
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
#include "meshioplusplus/formats/exodus.hpp"
#include "meshioplusplus/formats/ugrid_nc.hpp"
#endif
#include "meshioplusplus/formats/dex.hpp"
#include "meshioplusplus/formats/flac3d.hpp"
#include "meshioplusplus/formats/fluent_h5.hpp"
#include "meshioplusplus/formats/flux.hpp"
#include "meshioplusplus/formats/freefem.hpp"
#include "meshioplusplus/formats/gid.hpp"
#include "meshioplusplus/formats/ip.hpp"
#include "meshioplusplus/formats/mff.hpp"
#include "meshioplusplus/formats/mfm.hpp"
#include "meshioplusplus/formats/mphtxt.hpp"
#include "meshioplusplus/formats/nastran.hpp"
#include "meshioplusplus/formats/nastran_h5.hpp"
#include "meshioplusplus/formats/pyfr.hpp"
#include "meshioplusplus/formats/nek5000.hpp"
#include "meshioplusplus/formats/openfoam.hpp"
#include "meshioplusplus/formats/permas.hpp"
#include "meshioplusplus/formats/pmsh.hpp"
#include "meshioplusplus/formats/su2.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/formats/svg.hpp"
#include "meshioplusplus/formats/tecplot.hpp"
#include "meshioplusplus/formats/tetgen.hpp"
#include "meshioplusplus/formats/triangle.hpp"
#include "meshioplusplus/formats/tikz.hpp"
#include "meshioplusplus/formats/ugrid.hpp"
#include "meshioplusplus/formats/unv.hpp"
#include "meshioplusplus/formats/wkt.hpp"
#include "meshioplusplus/formats/xdmf.hpp"
#include "meshioplusplus/formats/xdmf_time_series.hpp"
#include "meshioplusplus/formats/neuroglancer.hpp"
#include "meshioplusplus/read_options.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

#ifdef MESHIOPLUSPLUS_HAS_HDF5
/// The `VtkhdfType` of VTK's own name for it, as the `dataset_type` options take one.
static meshioplusplus::VtkhdfType core_vtkhdf_type(const std::string& rName) {
    using Type = meshioplusplus::VtkhdfType;
    static constexpr std::pair<const char*, Type> names[] = {
        {"UnstructuredGrid", Type::UnstructuredGrid},
        {"PolyData", Type::PolyData},
        {"PartitionedDataSetCollection", Type::PartitionedDataSetCollection},
        {"MultiBlockDataSet", Type::MultiBlockDataSet},
        {"ImageData", Type::ImageData},
        {"RectilinearGrid", Type::RectilinearGrid},
        {"StructuredGrid", Type::StructuredGrid},
        {"OverlappingAMR", Type::OverlappingAMR},
    };
    for (const auto& [p_name, type] : names)
        if (rName == p_name)
            return type;
    throw meshioplusplus::WriteError("meshio++: vtkhdf: unknown dataset_type '" + rName + "'");
}
#endif

void bind_core_formats_b(py::module_& m) {
    // MSC Patran 2 neutral file (.pat/.out) writer / reader.
    core_def_write(m, "patran_write", &meshioplusplus::write_patran);
    m.def("patran_read",
          guard_read("patran",
                     [](const std::string& path,
                        const std::vector<std::pair<std::string, std::string>>& results) {
                         std::vector<meshioplusplus::PatranResultFile> files;
                         for (const auto& [name, file] : results)
                             files.push_back({name, file});
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_patran(path, files); }));
                     }),
          py::arg("path"), py::arg("results") = std::vector<std::pair<std::string, std::string>>{});

    // Elmer mesh directory writer / reader.
    m.def(
        "elmer_write",
        [](const std::string& path, py::object pymesh, bool halo) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_elmer(path, mesh, halo);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("halo") = false);
    m.def("elmer_read",
          guard_read("elmer",
                     [](const std::string& path, bool points_only, py::object arrays,
                        py::object piece, bool lenient) {
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&, opts = core_read_options(points_only, arrays, 0, piece, lenient)] {
                                 return meshioplusplus::read_elmer(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("piece") = py::none(), py::arg("lenient") = false);

    // AMReX plotfile (a directory) writer / reader.
    core_def_write(m, "amrex_write", &meshioplusplus::write_amrex);
    m.def(
        "amrex_read",
        guard_read("amrex",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_amrex(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);

    // PhysicsNeMo's `.pmsh` and `.zarr` stores (directories). A read also returns what it
    // dropped and the arrays it holds as another type; a write returns what it dropped.
    const auto store_report = [](py::object mesh, const meshioplusplus::StoreReport& rReport) {
        py::list retyped;
        for (const meshioplusplus::StoreRetyped& r_array : rReport.mRetyped)
            retyped.append(py::make_tuple(r_array.mGroup, r_array.mName, r_array.mType));
        return py::make_tuple(std::move(mesh), rReport.mNotes, std::move(retyped));
    };
    m.def("pmsh_read",
          guard_read("pmsh",
                     [store_report](const std::string& path) {
                         meshioplusplus::StoreReport report;
                         py::object mesh = meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_pmsh(path, &report); }));
                         return store_report(std::move(mesh), report);
                     }),
          py::arg("path"));
    m.def("zarr_read",
          guard_read("zarr",
                     [store_report](const std::string& path) {
                         meshioplusplus::StoreReport report;
                         py::object mesh = meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_zarr(path, &report); }));
                         return store_report(std::move(mesh), report);
                     }),
          py::arg("path"));
    m.def(
        "pmsh_write",
        [](const std::string& path, py::object mesh, int manifold_dim, bool float32) {
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(mesh, refs, false, true);
            std::vector<std::string> notes;
            core_nogil(
                [&] { meshioplusplus::write_pmsh(path, cpp, {manifold_dim, float32}, &notes); });
            return notes;
        },
        py::arg("path"), py::arg("mesh"), py::arg("manifold_dim") = -1, py::arg("float32") = true);
    m.def(
        "zarr_write",
        [](const std::string& path, py::object mesh, int manifold_dim, bool float32,
           std::int64_t chunk_rows, int zstd_level) {
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(mesh, refs, false, true);
            std::vector<std::string> notes;
            core_nogil([&] {
                meshioplusplus::write_zarr(path, cpp,
                                           {manifold_dim, float32, chunk_rows, zstd_level}, &notes);
            });
            return notes;
        },
        py::arg("path"), py::arg("mesh"), py::arg("manifold_dim") = -1, py::arg("float32") = true,
        py::arg("chunk_rows") = 200000, py::arg("zstd_level") = 3);

    // FEBio input (.feb) writer / reader: the mesh only.
    core_def_write(m, "febio_write", &meshioplusplus::write_febio);
    m.def("febio_read",
          guard_read(
              "febio",
              [](const std::string& path, bool points_only, py::object arrays, bool lenient) {
                  return meshioplusplus_py::mesh_to_py(core_nogil(
                      [&, opts = core_read_options(points_only, arrays, 0, py::none(), lenient)] {
                          return meshioplusplus::read_febio(path, opts);
                      }));
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("lenient") = false);

    // FEBio plot file (.xplt) reader: one state per read.
    m.def("xplt_read",
          guard_read("xplt",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        bool lenient) {
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&, opts = core_read_options(points_only, arrays, time_step,
                                                                     py::none(), lenient)] {
                                 return meshioplusplus::read_xplt(path, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("lenient") = false);
    m.def("xplt_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_xplt_metadata(path); }).mTimeValues;
    });

    // Ansys MAPDL results (.rst/.rth) reader: one result set per read; `cyclic`
    // expands a static cyclic-symmetry model to the full rotor.
    m.def("ansys_rst_read",
          guard_read("ansys_rst",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        bool lenient, bool cyclic) {
                         const auto options =
                             core_read_options(points_only, arrays, time_step, py::none(), lenient);
                         return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                             return cyclic ? meshioplusplus::read_ansys_rst_cyclic(path, options)
                                           : meshioplusplus::read_ansys_rst(path, options);
                         }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("lenient") = false, py::arg("cyclic") = false);
    m.def("ansys_rst_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_ansys_rst_metadata(path); })
            .mTimeValues;
    });

    // AVS-UCD writer / reader (.avs).
    core_def_write(m, "avsucd_write", &meshioplusplus::write_avsucd);
    core_def_read(m, "avsucd_read", "avsucd", &meshioplusplus::read_avsucd);

    // Nastran writer / reader (.bdf/.fem/.nas) — meshio++-C++ files only.
    core_def_write(m, "nastran_write", &meshioplusplus::write_nastran);
    m.def("nastran_read", guard_read("nastran", [](const std::string& path) {
              // The GRID and element ids ride along as the `points_id` /
              // `cells_id` attributes, as the Python reader sets them.
              struct Deck {
                  meshioplusplus::Mesh mMesh;
                  std::vector<std::int64_t> mGridIds, mCellIds;
              };
              Deck deck = core_nogil([&] {
                  Deck d;
                  d.mMesh = meshioplusplus::detail::nastran_read_deck(path, d.mGridIds, d.mCellIds);
                  return d;
              });
              std::vector<std::size_t> block_sizes;
              for (const auto cb : deck.mMesh.CellRange())
                  block_sizes.push_back(cb.NumCells());
              py::object out = meshioplusplus_py::mesh_to_py(std::move(deck.mMesh));
              out.attr("points_id") = py::array_t<std::int64_t>(
                  static_cast<py::ssize_t>(deck.mGridIds.size()), deck.mGridIds.data());
              py::list cells_id;
              std::size_t at = 0;
              for (std::size_t n : block_sizes) {
                  if (at + n > deck.mCellIds.size())
                      n = deck.mCellIds.size() > at ? deck.mCellIds.size() - at : 0;
                  cells_id.append(py::array_t<std::int64_t>(static_cast<py::ssize_t>(n),
                                                            deck.mCellIds.data() + at));
                  at += n;
              }
              out.attr("cells_id") = cells_id;
              return out;
          }));

    // Neuroglancer precomputed mesh fragment (no extension).
    core_def_write(m, "neuroglancer_write", &meshioplusplus::write_neuroglancer);
    core_def_read(m, "neuroglancer_read", "neuroglancer", &meshioplusplus::read_neuroglancer);

    // SU2 writer / reader (.su2).
    core_def_write(m, "su2_write", &meshioplusplus::write_su2);
    core_def_read(m, "su2_read", "su2", &meshioplusplus::read_su2);

    // Tecplot writer / reader (.dat/.tec). allow_ragged: polygon and polyhedron
    // blocks become FEPOLYGON / FEPOLYHEDRON zones.
    m.def("tecplot_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_tecplot(path, cpp); });
    });
    m.def("tecplot_read",
          guard_read("tecplot",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_tecplot(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);

    // UGRID writer / reader (.ugrid, ascii + binary variants).
    core_def_write(m, "ugrid_write", &meshioplusplus::write_ugrid);
    core_def_read(m, "ugrid_read", "ugrid", &meshioplusplus::read_ugrid);

    // UNV (I-DEAS Universal) writer / reader (.unv / .uff). Groups travel as the mesh's
    // regions; `point_sets`/`cell_sets` are extra groups (the UnvInfo side channel).
    // `time_step` selects a step of the results (2414 / 55 / 56 / 58).
    m.def(
        "unv_write",
        [](const std::string& path, py::object pymesh,
           std::map<std::string, std::vector<std::int64_t>> point_sets,
           std::map<std::string, std::vector<std::vector<std::int64_t>>> cell_sets, bool code_aster,
           int node_dataset) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::UnvInfo info;
            info.mPointSets = std::move(point_sets);
            info.mCellSets = std::move(cell_sets);
            core_nogil([&] {
                return meshioplusplus::write_unv(path, cpp, info, code_aster, node_dataset);
            });
        },
        py::arg("path"), py::arg("mesh"),
        py::arg("point_sets") = std::map<std::string, std::vector<std::int64_t>>{},
        py::arg("cell_sets") = std::map<std::string, std::vector<std::vector<std::int64_t>>>{},
        py::arg("code_aster") = false, py::arg("node_dataset") = 2411);
    m.def(
        "unv_read",
        guard_read("unv",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_unv(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);

    // EnSight Gold writer / reader (.case/.geo pair, geometry only).
    m.def(
        "ensight_write",
        [](const std::string& path, py::object pymesh, bool binary, bool fortran) {
            meshioplusplus_py::PyMeshRefs refs;
            // nsided / nfaced are written natively, so jagged polygon and
            // polyhedron blocks are accepted (copied out of their Python lists).
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                /*lenient_field_data=*/false,
                                                                /*allow_ragged=*/true)] {
                return meshioplusplus::write_ensight(path, mesh, binary, fortran);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("fortran") = false);
    m.def("ensight_read",
          guard_read("ensight",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_ensight(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);

    // TetGen writer / reader (.node/.ele pair).
    core_def_write(m, "tetgen_write", &meshioplusplus::write_tetgen);
    core_def_read(m, "tetgen_read", "tetgen", &meshioplusplus::read_tetgen);

    // Triangle writer / reader (.node/.ele pair or .poly).
    core_def_write(m, "triangle_write", &meshioplusplus::write_triangle);
    core_def_read(m, "triangle_read", "triangle", &meshioplusplus::read_triangle);

    // XDMF writer / reader (.xdmf/.xmf) — XML/Binary always; HDF when built
    // with HDF5.
    m.def(
        "xdmf_write",
        [](const std::string& path, py::object pymesh, const std::string& data_format,
           int gzip_level) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil(
                [&] { return meshioplusplus::write_xdmf(path, cpp, data_format, gzip_level); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("data_format"), py::arg("gzip_level") = -1);
    m.def(
        "xdmf_read",
        guard_read("xdmf",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       const auto opts = core_read_options(points_only, arrays, time_step);
                       return meshioplusplus_py::mesh_to_py(
                           core_nogil([&] { return meshioplusplus::read_xdmf(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        // XDMF is *the* multi-step format, and `read_xdmf` has honoured
        // ReadOptions::mTimeStep since v9.0.0 -- this binding simply never
        // passed it through, so a temporal collection was unreachable from
        // Python except through `xdmf.TimeSeriesReader`. Exposed in v9.12.0 for
        // the sequence layer's fan-out (0 = first step, negative counts from
        // the end, out of range is an error naming the count).
        py::arg("time_step") = 0);

    // Transient (time-series) XDMF — the C++ `XdmfTimeSeriesWriter`, exposed
    // ADDITIONALLY and EXPLICITLY rather than swapped in under the pure-Python
    // `meshioplusplus.xdmf.TimeSeriesWriter`.
    //
    // This is deliberately NOT the try-C++/fall-back-to-Python shim pattern
    // every *format* module uses, for the same reason `.mdpa` is not: the two
    // writers are not byte-for-byte interchangeable, and the Python one has a
    // documented, tested API (`write_points_cells(points, cells)` /
    // `write_data(t, point_data=, cell_data=)`, i.e. raw arrays) that this one
    // does not share (it takes whole `Mesh` objects). Quietly changing what a
    // tested public API writes is the failure mode to avoid; a caller who wants
    // the C++ writer asks for it by name.
    //
    // Two behavioural differences that make the swap unsafe, both intentional
    // on the C++ side: the `"HDF"` companion is a sibling of the `.xdmf`
    // (`<path minus extension>.h5`) rather than `<stem>.h5` in the process CWD,
    // and arrays are emitted in the uniform API's sorted-name order.
    //
    // No `#ifdef` guard: the class is always built (XML/Binary need no HDF5),
    // and `"HDF"` on a build without HDF5 throws `WriteError` from the
    // constructor, which the translator above turns into a clean
    // `meshioplusplus.WriteError` rather than a missing symbol or a crash.
    // One mesh written a slice at a time (roadmap 5.16); the public class is
    // `meshioplusplus.BlockWriter`, which parses the declaration.
    {
        using meshioplusplus::BlockWriter;
        using Specs = std::vector<std::tuple<std::string, py::dtype, std::vector<std::size_t>>>;
        const auto rows_def = [](auto Write) {
            return [Write](BlockWriter& rSelf, auto... Args) {
                auto args = std::make_tuple(Args...);
                constexpr std::size_t last = sizeof...(Args) - 1;
                meshioplusplus_py::PyMeshRefs refs;
                const auto rows = meshioplusplus_py::view_from_numpy(
                    meshioplusplus_py::ensure_contiguous(std::get<last>(args), refs));
                [&]<std::size_t... I>(std::index_sequence<I...>) {
                    core_nogil([&] { return (rSelf.*Write)(std::get<I>(args)..., rows); });
                }(std::make_index_sequence<last>{});
            };
        };
        py::class_<BlockWriter, CoreNogilPtr<BlockWriter>>(m, "BlockWriter")
            .def(py::init(
                [](const std::string& rPath, const std::string& rFormat, std::size_t NumPoints,
                   std::size_t PointDim, const py::dtype& rPointDtype,
                   const std::vector<std::tuple<std::string, std::size_t, py::dtype>>& rBlocks,
                   const Specs& rPointData, const Specs& rCellData, py::object Regions,
                   const py::dict& rFieldData, const std::string& rCodec, int GzipLevel,
                   const std::string& rDataFormat) {
                    using meshioplusplus_py::dtype_from_numpy;
                    meshioplusplus::BlockWriterHeader header;
                    header.mNumPoints = NumPoints;
                    header.mPointDim = PointDim;
                    header.mPointDtype = dtype_from_numpy(rPointDtype);
                    for (const auto& [type, count, dtype] : rBlocks)
                        header.mBlocks.push_back({type, count, dtype_from_numpy(dtype)});
                    for (const auto& [name, dtype, shape] : rPointData)
                        header.mPointData.push_back({name, dtype_from_numpy(dtype), shape});
                    for (const auto& [name, dtype, shape] : rCellData)
                        header.mCellData.push_back({name, dtype_from_numpy(dtype), shape});
                    meshioplusplus::Mesh regions;
                    meshioplusplus_py::py_regions_to_mesh(Regions, regions);
                    for (std::size_t i = 0; i < regions.NumRegions(); ++i)
                        header.mRegions.push_back(regions.Region(i));
                    meshioplusplus_py::PyMeshRefs refs;
                    for (const auto& r_item : rFieldData) {
                        header.mFieldData.emplace_back(
                            py::cast<std::string>(r_item.first),
                            meshioplusplus_py::view_from_numpy(
                                meshioplusplus_py::ensure_contiguous(r_item.second, refs)));
                        header.mFieldData.back().second.MakeOwned();
                    }
                    meshioplusplus::BlockWriterOptions options;
                    options.mCodec = core_codec_from_name(rCodec);
                    options.mGzipLevel = GzipLevel;
                    options.mDataFormat = rDataFormat;
                    return core_nogil([&] {
                        return CoreNogilPtr<BlockWriter>(
                            new BlockWriter(rPath, rFormat, std::move(header), options));
                    });
                }))
            .def("write_points", [def = rows_def(&BlockWriter::WritePoints)](
                                     BlockWriter& rSelf, py::object rows) { def(rSelf, rows); })
            .def("write_cells", [def = rows_def(&BlockWriter::WriteCells)](
                                    BlockWriter& rSelf, std::size_t Block,
                                    py::object rows) { def(rSelf, Block, rows); })
            .def("write_point_data", [def = rows_def(&BlockWriter::WritePointData)](
                                         BlockWriter& rSelf, std::string name,
                                         py::object rows) { def(rSelf, name, rows); })
            .def("write_cell_data", [def = rows_def(&BlockWriter::WriteCellData)](
                                        BlockWriter& rSelf, std::string name, std::size_t Block,
                                        py::object rows) { def(rSelf, name, Block, rows); })
            .def("finish", [](BlockWriter& rSelf) { core_nogil([&] { return rSelf.Finish(); }); })
            .def("abandon", [](BlockWriter& rSelf) { core_nogil([&] { return rSelf.Abandon(); }); })
            .def_property_readonly("finished", &BlockWriter::Finished);
    }
#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    core_def_finalizing_context(
        py::class_<meshioplusplus::ExodusTimeSeriesWriter,
                   CoreNogilPtr<meshioplusplus::ExodusTimeSeriesWriter>>(m,
                                                                         "ExodusTimeSeriesWriter")
            .def(py::init([](const std::string& rPath) {
                     return core_nogil([&] {
                         return CoreNogilPtr<meshioplusplus::ExodusTimeSeriesWriter>(
                             new meshioplusplus::ExodusTimeSeriesWriter(rPath));
                     });
                 }),
                 py::arg("path"))
            .def(
                "write_points_cells",
                [](meshioplusplus::ExodusTimeSeriesWriter& rSelf, py::object mesh) {
                    meshioplusplus_py::PyMeshRefs refs;
                    auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs);
                    core_nogil([&] { return rSelf.WritePointsCells(cpp); });
                },
                py::arg("mesh"))
            .def(
                "write_data",
                [](meshioplusplus::ExodusTimeSeriesWriter& rSelf, double time, py::object mesh) {
                    meshioplusplus_py::PyMeshRefs refs;
                    auto cpp = meshioplusplus_py::py_to_mesh(mesh, refs);
                    core_nogil([&] { return rSelf.WriteData(time, cpp); });
                },
                py::arg("time"), py::arg("mesh"))
            .def("flush",
                 [](meshioplusplus::ExodusTimeSeriesWriter& rSelf) {
                     core_nogil([&] { return rSelf.Flush(); });
                 })
            .def("finalize",
                 [](meshioplusplus::ExodusTimeSeriesWriter& rSelf) {
                     core_nogil([&] { return rSelf.Finalize(); });
                 })
            .def_property_readonly("num_steps", &meshioplusplus::ExodusTimeSeriesWriter::NumSteps)
            .def_property_readonly("finalized",
                                   &meshioplusplus::ExodusTimeSeriesWriter::Finalized));
#endif
    core_def_finalizing_context(
        py::class_<meshioplusplus::XdmfTimeSeriesWriter,
                   CoreNogilPtr<meshioplusplus::XdmfTimeSeriesWriter>>(m, "XdmfTimeSeriesWriter",
                                                                       R"doc(
Transient XDMF3 writer: one static grid plus one <Grid> per time step.

The C++ core's writer, reachable explicitly. It is *not* what
``meshioplusplus.xdmf.TimeSeriesWriter`` uses — that one is the pure-Python
reference writer and keeps its own behaviour untouched.

Unlike the Python writer, both methods take a whole ``Mesh``:
``write_points_cells`` uses its points/cells/fixed regions, ``write_data`` its
``point_data``/``cell_data``. Usable as a context manager; ``__exit__``
finalizes.

>>> with _core.XdmfTimeSeriesWriter("out.xdmf") as w:
...     w.write_points_cells(mesh)
...     for k in range(3):
...         w.write_data(k * 0.5, mesh)
)doc")
            .def(py::init([](const std::string& rPath, const std::string& rDataFormat,
                             int gzip_level, const std::string& rMode) {
                     if (rMode != "truncate" && rMode != "append")
                         throw std::invalid_argument("mode must be 'truncate' or 'append', got '" +
                                                     rMode + "'");
                     return core_nogil([&] {
                         return CoreNogilPtr<meshioplusplus::XdmfTimeSeriesWriter>(
                             new meshioplusplus::XdmfTimeSeriesWriter(
                                 rPath, rDataFormat, gzip_level,
                                 rMode == "append" ? meshioplusplus::XdmfSeriesMode::Append
                                                   : meshioplusplus::XdmfSeriesMode::Truncate));
                     });
                 }),
                 py::arg("path"), py::arg("data_format") = "HDF", py::arg("gzip_level") = -1,
                 py::arg("mode") = "truncate")
            .def(
                "write_points_cells",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WritePointsCells(cpp); });
                },
                py::arg("mesh"), "Write the static grid (points + cells). Once, before write_data.")
            .def(
                "write_data",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, double time, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WriteData(time, cpp); });
                },
                py::arg("time"), py::arg("mesh"),
                "Append one step's point_data/cell_data at simulation time `time`.")
            .def(
                "write_data_arrays",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, double time,
                   const py::dict& rPointData, const py::dict& rCellData) {
                    const auto point_data =
                        core_named_arrays<meshioplusplus::XdmfTimeSeriesWriter::NamedArray>(
                            rPointData);
                    const auto cell_data =
                        core_named_arrays<meshioplusplus::XdmfTimeSeriesWriter::NamedArray>(
                            rCellData);
                    core_nogil([&] { return rSelf.WriteData(time, point_data, cell_data); });
                },
                py::arg("time"), py::arg("point_data"), py::arg("cell_data") = py::dict(),
                "Append one step from name -> array dicts, with no Mesh in between -- "
                "the granularity a solver has once write_points_cells has fixed the "
                "geometry. Arrays are emitted in dict order.")
            .def(
                "flush",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Flush(); });
                },
                "Write the .xdmf as it currently stands without finalizing, so a run "
                "that is killed or still going leaves a readable file covering every "
                "flushed step. Safe to call repeatedly.")
            .def_property(
                "auto_flush",
                [](const meshioplusplus::XdmfTimeSeriesWriter& rSelf) { return rSelf.AutoFlush(); },
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf, bool enable) {
                    rSelf.SetAutoFlush(enable);
                },
                "Flush after every write_data (default False). Off by default because "
                "a flush re-serializes the whole document, making per-step flushing "
                "quadratic in the step count.")
            .def(
                "finalize",
                [](meshioplusplus::XdmfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Finalize(); });
                },
                "Write the .xdmf light data and close the heavy-data container. "
                "Idempotent; the destructor would do this too, but only an explicit "
                "call can raise on failure.")
            .def_property_readonly(
                "num_steps",
                [](const meshioplusplus::XdmfTimeSeriesWriter& rSelf) { return rSelf.NumSteps(); },
                "How many steps have been written so far.")
            .def_property_readonly(
                "finalized",
                [](const meshioplusplus::XdmfTimeSeriesWriter& rSelf) { return rSelf.Finalized(); },
                "Whether finalize() has already run."));

#ifdef MESHIOPLUSPLUS_HAS_HDF5
    // CGNS writer / reader (.cgns).
    // `allow_ragged`: polygon/polyhedron blocks became NGON_n/NFACE_n
    // sections in v9.21.0, so they must reach the C++ writer rather than being
    // bounced back to the (deliberately NGON-less) Python twin.
    m.def("cgns_write", [](const std::string& path, py::object pymesh, int gzip_level) {
        auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        core_nogil([&] { return meshioplusplus::write_cgns(path, cpp, gzip_level); });
    });
    m.def("cgns_read",
          guard_read("cgns",
                     [](const std::string& path, int time_step, std::optional<std::int64_t> piece) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         opts.mPieceSet = piece.has_value();
                         opts.mPiece = piece.value_or(0);
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_cgns(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0, py::arg("piece") = py::none());
    m.def("cgns_read_base",
          guard_read("cgns",
                     [](const std::string& path, const std::string& base, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_cgns_base(path, base, opts); }));
                     }),
          py::arg("path"), py::arg("base"), py::arg("time_step") = 0);

    // HMF writer / reader (.hmf).
    m.def("hmf_write", [](const std::string& path, py::object pymesh, int gzip_level) {
        auto cpp_in = core_mesh_in(pymesh);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        core_nogil([&] { return meshioplusplus::write_hmf(path, cpp, gzip_level); });
    });
    core_def_read(m, "hmf_read", "hmf", &meshioplusplus::read_hmf);

    // MOAB h5m writer / reader (.h5m).
    m.def("h5m_write",
          [](const std::string& path, py::object pymesh, bool add_global_ids, int gzip_level) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              core_nogil(
                  [&] { return meshioplusplus::write_h5m(path, cpp, add_global_ids, gzip_level); });
          });
    core_def_read(m, "h5m_read", "h5m", &meshioplusplus::read_h5m);

    // VTKHDF writer / reader (.vtkhdf). Ragged conversions are on
    // both ways: polyhedra and jagged polygons are first-class here. `piece` is
    // None (merge every piece, one region each) or an int (that piece alone).
    m.def(
        "vtkhdf_write",
        [](const std::string& path, py::object pymesh, int gzip_level,
           const std::string& dataset_type, py::object version, bool share_faces) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const auto type = core_vtkhdf_type(dataset_type);
            meshioplusplus::VtkhdfVersion v;
            if (!version.is_none()) {
                const auto pair = version.cast<std::pair<int, int>>();
                v.mMajor = pair.first;
                v.mMinor = pair.second;
            }
            core_nogil([&] {
                return meshioplusplus::write_vtkhdf(path, cpp, gzip_level, type, v, share_faces);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("gzip_level") = 4,
        py::arg("dataset_type") = "UnstructuredGrid", py::arg("version") = py::none(),
        py::arg("share_faces") = false);
    m.def("vtkhdf_read",
          guard_read("vtkhdf",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        py::object piece, bool lenient) {
                         const auto opts =
                             core_read_options(points_only, arrays, time_step, piece, lenient);
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_vtkhdf(path, opts); }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("piece") = py::none(), py::arg("lenient") = false);
    // MSC Nastran HDF5 results (.h5): read-only. `time_step` selects the result
    // domain; `arrays`/`points_only` skip the result tables not asked for.
    m.def(
        "nastran_h5_read",
        guard_read("nastran_h5",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       const auto opts = core_read_options(points_only, arrays, time_step);
                       return meshioplusplus_py::mesh_to_py(
                           core_nogil([&] { return meshioplusplus::read_nastran_h5(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    m.def("fluent_h5_read",
          guard_read("fluent_h5",
                     [](const std::string& path, const std::string& data, bool sibling_data) {
                         meshioplusplus::AnsysReadOptions o;
                         o.mData = data;
                         o.mSiblingData = sibling_data;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_fluent_h5(path, o); }));
                     }),
          py::arg("path"), py::arg("data") = "", py::arg("sibling_data") = true);
    m.def("fluent_h5_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        // As ansys_write: polyhedra, polygons and the zone types of field_data.
        meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_fluent_h5(path, cpp); });
    });
    core_def_write(m, "pyfr_write", &meshioplusplus::write_pyfr);
    m.def("pyfr_read",
          guard_read("pyfr",
                     [](const std::string& path, const std::string& solution, bool discontinuous) {
                         meshioplusplus::PyfrReadOptions popts;
                         popts.mSolution = solution;
                         popts.mDiscontinuous = discontinuous;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_pyfr(path, popts); }));
                     }),
          py::arg("path"), py::arg("solution") = "", py::arg("discontinuous") = false);

    // Transient (time-series) VTKHDF -- the C++ `VtkhdfTimeSeriesWriter`, exposed
    // explicitly like `XdmfTimeSeriesWriter` above (no shim swap under the Python
    // `meshioplusplus.vtkhdf.TimeSeriesWriter`, whose documented API takes raw
    // arrays where this one takes a whole Mesh). Unlike XDMF's, every step lands in
    // the file as it is written, so `auto_flush` defaults to True.
    core_def_finalizing_context(
        py::class_<meshioplusplus::VtkhdfTimeSeriesWriter,
                   CoreNogilPtr<meshioplusplus::VtkhdfTimeSeriesWriter>>(m,
                                                                         "VtkhdfTimeSeriesWriter",
                                                                         R"doc(
Transient VTKHDF writer: one static grid, then one step at a time.

The C++ core's writer, reachable explicitly. Both methods take a whole ``Mesh``:
``write_points_cells`` uses its points/cells, ``write_data`` its point/cell/field
data. Usable as a context manager; ``__exit__`` finalizes.

>>> with _core.VtkhdfTimeSeriesWriter("out.vtkhdf") as w:
...     w.write_points_cells(mesh)
...     for k in range(3):
...         w.write_data(k * 0.5, mesh)
)doc")
            .def(py::init([](const std::string& rPath, int gzip_level, const std::string& rMode,
                             const std::string& rDatasetType) {
                     if (rMode != "truncate" && rMode != "append")
                         throw std::invalid_argument("mode must be 'truncate' or 'append', got '" +
                                                     rMode + "'");
                     const auto type = core_vtkhdf_type(rDatasetType);
                     return core_nogil([&] {
                         return CoreNogilPtr<meshioplusplus::VtkhdfTimeSeriesWriter>(
                             new meshioplusplus::VtkhdfTimeSeriesWriter(
                                 rPath, gzip_level,
                                 rMode == "append" ? meshioplusplus::VtkhdfSeriesMode::Append
                                                   : meshioplusplus::VtkhdfSeriesMode::Truncate,
                                 type));
                     });
                 }),
                 py::arg("path"), py::arg("gzip_level") = -1, py::arg("mode") = "truncate",
                 py::arg("dataset_type") = "UnstructuredGrid")
            .def(
                "write_points_cells",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WritePointsCells(cpp); });
                },
                py::arg("mesh"), "Write the static grid (points + cells). Once, before write_data.")
            .def(
                "write_data",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, double time, py::object pymesh) {
                    auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
                    [[maybe_unused]] auto& refs = cpp_in.mRefs;
                    auto& cpp = cpp_in.mMesh;
                    core_nogil([&] { return rSelf.WriteData(time, cpp); });
                },
                py::arg("time"), py::arg("mesh"),
                "Append one step's point_data/cell_data/field_data at simulation time `time`.")
            .def(
                "write_data_arrays",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, double time,
                   const py::dict& rPointData, const py::dict& rCellData) {
                    const auto point_data =
                        core_named_arrays<meshioplusplus::VtkhdfTimeSeriesWriter::NamedArray>(
                            rPointData);
                    const auto cell_data =
                        core_named_arrays<meshioplusplus::VtkhdfTimeSeriesWriter::NamedArray>(
                            rCellData);
                    core_nogil([&] { return rSelf.WriteData(time, point_data, cell_data); });
                },
                py::arg("time"), py::arg("point_data"), py::arg("cell_data") = py::dict(),
                "Append one step from name -> array dicts, with no Mesh in between. Arrays "
                "are written in dict order.")
            .def(
                "flush",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Flush(); });
                },
                "H5Fflush: everything written so far is durable. Cheap.")
            .def_property(
                "auto_flush",
                [](const meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    return rSelf.AutoFlush();
                },
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf, bool enable) {
                    rSelf.SetAutoFlush(enable);
                },
                "Flush after every write_data (default True: a flush here is cheap, and a "
                "run that is killed leaves a file ParaView opens).")
            .def(
                "finalize",
                [](meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    core_nogil([&] { return rSelf.Finalize(); });
                },
                "Flush and close the file. Idempotent; the destructor would do this too, but "
                "only an explicit call can raise on failure.")
            .def_property_readonly(
                "num_steps",
                [](const meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    return rSelf.NumSteps();
                },
                "How many steps have been written so far.")
            .def_property_readonly(
                "finalized",
                [](const meshioplusplus::VtkhdfTimeSeriesWriter& rSelf) {
                    return rSelf.Finalized();
                },
                "Whether finalize() has already run."));

    // MED/Salome writer / reader (.med). point_tags/cell_tags are custom Mesh
    // attributes and med:nom is a list of string-lists, so they travel outside
    // the Mesh conversion layer. Named regions (FAS/GRO group names) need no
    // such plumbing here -- write_med/read_med attach/consult them on the
    // Mesh directly (see med_attach_point_regions/med_attach_cell_regions and
    // med_point_regions_to_tags/med_cell_regions_to_tags in med.cpp), so they
    // already cross this binding through py_to_mesh/mesh_to_py's existing
    // `.regions` handling like every other format.
    m.def("med_write", [](const std::string& path, py::object pymesh,
                          std::map<std::int64_t, std::vector<std::string>> point_tags,
                          std::map<std::int64_t, std::vector<std::string>> cell_tags,
                          std::vector<std::vector<std::string>> med_nom, std::string mesh_name,
                          std::string description, std::string unit_time, std::string unit_coords,
                          std::map<std::int64_t, std::string> point_tag_groups,
                          std::map<std::int64_t, std::string> cell_tag_groups,
                          std::string med_version) {
        auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        meshioplusplus::MedInfo info;
        info.mPointTags = std::move(point_tags);
        info.mCellTags = std::move(cell_tags);
        info.mMedNom = std::move(med_nom);
        info.mMeshName = mesh_name.empty() ? "mesh" : std::move(mesh_name);
        info.mDescription = std::move(description);
        info.mUnitTime = std::move(unit_time);
        info.mUnitCoords = std::move(unit_coords);
        info.mPointTagGroups = std::move(point_tag_groups);
        info.mCellTagGroups = std::move(cell_tag_groups);
        core_nogil([&] { return meshioplusplus::write_med(path, cpp, info, med_version); });
    });
    m.def("med_mesh_names", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::med_mesh_names(path); });
    });
    m.def(
        "med_read_named",
        [](const std::string& path, const std::string& name, int time_step) {
            meshioplusplus::ReadOptions options;
            options.mTimeStep = time_step;
            meshioplusplus::MedInfo info;
            auto out = meshioplusplus_py::mesh_to_py(core_nogil(
                [&] { return meshioplusplus::read_med_named(path, name, info, options); }));
            out.attr("mesh_name") = info.mMeshName;
            out.attr("description") = info.mDescription;
            out.attr("unit_time") = info.mUnitTime;
            out.attr("unit_coords") = info.mUnitCoords;
            out.attr("point_tags") = py::cast(info.mPointTags);
            out.attr("cell_tags") = py::cast(info.mCellTags);
            out.attr("point_tag_groups") = py::cast(info.mPointTagGroups);
            out.attr("cell_tag_groups") = py::cast(info.mCellTagGroups);
            if (!info.mMedNom.empty())
                out.attr("field_data")[py::str("med:nom")] = py::cast(info.mMedNom);
            py::dict units, steps;
            for (const auto& [field, pair] : info.mFieldUnits)
                units[py::str(field)] =
                    py::make_tuple(py::bytes(pair.first), py::bytes(pair.second));
            for (const auto& [field, meta] : info.mStepMeta) {
                const auto [ndt, nor, pdt] = meta;
                py::dict step;
                step["ndt"] = ndt;
                step["nor"] = nor;
                step["pdt"] = pdt;
                auto padded = [](std::int64_t value) {
                    auto text = std::to_string(value);
                    return py::str(text).attr("zfill")(20).cast<std::string>();
                };
                step["key"] = padded(ndt) + padded(nor);
                py::list values;
                values.append(step);
                steps[py::str(field)] = values;
            }
            if (!info.mFieldUnits.empty())
                out.attr("field_data")[py::str("med:field_units")] = units;
            if (!info.mStepMeta.empty())
                out.attr("field_data")[py::str("med:step_meta")] = steps;
            return out;
        },
        py::arg("path"), py::arg("name"), py::arg("time_step") = 0);
    m.def("med_write_multi", [](const std::string& path, py::list meshes,
                                const std::vector<std::string>& names, const std::string& version) {
        if (meshes.size() != names.size())
            throw py::value_error("MED: one name per mesh required");
        std::vector<meshioplusplus_py::PyMeshRefs> refs(meshes.size());
        std::vector<meshioplusplus::Mesh> converted;
        converted.reserve(meshes.size());
        std::vector<meshioplusplus::MedInfo> infos;
        for (std::size_t i = 0; i < meshes.size(); ++i) {
            auto mesh = meshes[i];
            converted.push_back(meshioplusplus_py::py_to_mesh(mesh, refs[i], true, true));
            infos.emplace_back();
            auto& info = infos.back();
            info.mMeshName = names[i];
            for (auto key : {"description", "unit_time", "unit_coords"}) {
                if (!py::hasattr(mesh, key))
                    continue;
                const auto value = py::cast<std::string>(mesh.attr(key));
                if (std::string(key) == "description")
                    info.mDescription = value;
                else if (std::string(key) == "unit_time")
                    info.mUnitTime = value;
                else
                    info.mUnitCoords = value;
            }
            if (py::hasattr(mesh, "point_tags"))
                info.mPointTags = py::cast<decltype(info.mPointTags)>(mesh.attr("point_tags"));
            if (py::hasattr(mesh, "cell_tags"))
                info.mCellTags = py::cast<decltype(info.mCellTags)>(mesh.attr("cell_tags"));
            if (py::hasattr(mesh, "point_tag_groups"))
                info.mPointTagGroups =
                    py::cast<decltype(info.mPointTagGroups)>(mesh.attr("point_tag_groups"));
            if (py::hasattr(mesh, "cell_tag_groups"))
                info.mCellTagGroups =
                    py::cast<decltype(info.mCellTagGroups)>(mesh.attr("cell_tag_groups"));
        }
        std::vector<const meshioplusplus::Mesh*> inputs;
        for (const auto& mesh : converted)
            inputs.push_back(&mesh);
        core_nogil([&] { return meshioplusplus::write_med_multi(path, inputs, infos, version); });
    });
    m.def("med_read",
          guard_read("med",
                     [](const std::string& path, int time_step, bool lenient) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         opts.mLenient = lenient;
                         meshioplusplus::MedInfo info;
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_med(path, info, opts); }));
                         py::dict ptags, ctags, pgroups, cgroups;
                         for (const auto& kv : info.mPointTags)
                             ptags[py::int_(kv.first)] = kv.second;
                         for (const auto& kv : info.mCellTags)
                             ctags[py::int_(kv.first)] = kv.second;
                         for (const auto& kv : info.mPointTagGroups)
                             pgroups[py::int_(kv.first)] = kv.second;
                         for (const auto& kv : info.mCellTagGroups)
                             cgroups[py::int_(kv.first)] = kv.second;
                         pymesh.attr("point_tags") = ptags;
                         pymesh.attr("cell_tags") = ctags;
                         pymesh.attr("point_tag_groups") = pgroups;
                         pymesh.attr("cell_tag_groups") = cgroups;
                         pymesh.attr("mesh_name") = info.mMeshName;
                         pymesh.attr("description") = info.mDescription;
                         pymesh.attr("unit_time") = info.mUnitTime;
                         pymesh.attr("unit_coords") = info.mUnitCoords;
                         if (!info.mMedNom.empty())
                             pymesh.attr("field_data")[py::str("med:nom")] = py::cast(info.mMedNom);
                         return pymesh;
                     }),
          py::arg("path"), py::arg("time_step") = 0, py::arg("lenient") = false);
#endif

#ifdef MESHIOPLUSPLUS_HAS_NETCDF
    // Exodus II writer / reader (.e/.exo/.ex2).
    m.def("exodus_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        // NSIDED and NFACED are written natively, so jagged polygon and polyhedron blocks are
        // accepted (copied out of their Python lists).
        const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        // `mesh.info` and `mesh.qa_records` (the reader's side channel) as the
        // file's info and QA records.
        meshioplusplus::ExodusInfo info;
        const py::object pyinfo = py::getattr(pymesh, "info", py::none());
        if (!pyinfo.is_none())
            for (const py::handle line : pyinfo)
                info.mInfoRecords.push_back(py::str(line).cast<std::string>());
        const py::object pyqa = py::getattr(pymesh, "qa_records", py::none());
        if (!pyqa.is_none()) {
            for (const py::handle record : pyqa) {
                const auto fields = py::cast<std::vector<py::object>>(record);
                if (fields.size() != 4)
                    throw py::value_error(
                        "Exodus: a QA record holds four strings (code, version, date, time)");
                info.mQaRecords.push_back({py::str(fields[0]).cast<std::string>(),
                                           py::str(fields[1]).cast<std::string>(),
                                           py::str(fields[2]).cast<std::string>(),
                                           py::str(fields[3]).cast<std::string>()});
            }
        }
        const py::object pyasm = py::getattr(pymesh, "exodus_assemblies", py::none());
        if (!pyasm.is_none()) {
            for (const py::handle item : pyasm) {
                const py::dict d = py::reinterpret_borrow<py::dict>(item);
                meshioplusplus::ExodusAssembly a;
                a.mName = py::str(d["name"]).cast<std::string>();
                a.mId = d["id"].cast<std::int64_t>();
                a.mType = d["type"].cast<int>();
                for (const py::handle m : d["members"])
                    a.mMembers.push_back(py::str(m).cast<std::string>());
                info.mAssemblies.push_back(std::move(a));
            }
        }
        core_nogil([&] { return meshioplusplus::write_exodus(path, cpp, info); });
    });
    m.def("exodus_read",
          guard_read(
              "exodus",
              [](const std::string& path, int time_step, py::object piece) {
                  meshioplusplus::ReadOptions opts;
                  opts.mTimeStep = time_step;
                  // `piece` reads one member of a Nemesis family alone.
                  if (!piece.is_none()) {
                      opts.mPiece = piece.cast<std::int64_t>();
                      opts.mPieceSet = true;
                  }
                  meshioplusplus::ExodusInfo info;
                  py::object pymesh = meshioplusplus_py::mesh_to_py(
                      core_nogil([&] { return meshioplusplus::read_exodus(path, info, opts); }));
                  // qa_records/info_records are strings, which NDArray cannot hold --
                  // they ride the ExodusInfo side channel and land here, so the C++
                  // path produces the same `mesh.info` the Python reference does.
                  pymesh.attr("info") = py::cast(info.mInfoRecords);
                  py::list qa;
                  for (const auto& record : info.mQaRecords)
                      qa.append(py::cast(std::vector<std::string>(record.begin(), record.end())));
                  pymesh.attr("qa_records") = qa;
                  py::list assemblies;
                  for (const auto& a : info.mAssemblies) {
                      py::dict d;
                      d["name"] = a.mName;
                      d["id"] = a.mId;
                      d["type"] = a.mType;
                      d["members"] = py::cast(a.mMembers);
                      assemblies.append(d);
                  }
                  pymesh.attr("exodus_assemblies") = assemblies;
                  return pymesh;
              }),
          py::arg("path"), py::arg("time_step") = 0, py::arg("piece") = py::none());
    m.def("ugrid_nc_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_ugrid_nc(path, cpp); });
    });
    m.def("ugrid_nc_read",
          guard_read("ugrid_nc",
                     [](const std::string& path, int time_step, const py::object& piece) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         if (!piece.is_none()) {
                             opts.mPieceSet = true;
                             opts.mPiece = piece.cast<std::int64_t>();
                         }
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_ugrid_nc(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0, py::arg("piece") = py::none());
    m.def(
        "ugrid_nc_time_values",
        [](const std::string& path) {
            return core_nogil(
                [&] { return meshioplusplus::read_ugrid_nc_metadata(path, {}).mTimeValues; });
        },
        py::arg("path"));
    py::class_<meshioplusplus::UgridNcSeriesWriter>(m, "UgridNcSeriesWriter")
        .def(py::init<const std::string&>(), py::arg("path"))
        .def("write_points_cells",
             [](meshioplusplus::UgridNcSeriesWriter& self, py::object pymesh) {
                 meshioplusplus_py::PyMeshRefs refs;
                 const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
                     pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
                 core_nogil([&] { self.WritePointsCells(cpp); });
             })
        .def("write_data",
             [](meshioplusplus::UgridNcSeriesWriter& self, double time, py::object pymesh) {
                 meshioplusplus_py::PyMeshRefs refs;
                 const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
                     pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
                 core_nogil([&] { self.WriteData(time, cpp); });
             })
        .def("write_step",
             [](meshioplusplus::UgridNcSeriesWriter& self, double time, py::object pymesh) {
                 meshioplusplus_py::PyMeshRefs refs;
                 const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
                     pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
                 core_nogil([&] { self.WriteStep(time, cpp); });
             })
        .def("close", [](meshioplusplus::UgridNcSeriesWriter& self) { self.Close(); });
#endif

    // DOLFIN XML writer / reader (.xml).
    core_def_write(m, "dolfin_write", &meshioplusplus::write_dolfin);
    core_def_read(m, "dolfin_read", "dolfin", &meshioplusplus::read_dolfin);

    // Nek5000 / NekRS binary .re2 mesh and #std .fld field format.
    core_def_write(m, "nek5000_write", &meshioplusplus::write_nek5000);
    m.def(
        "nek5000_read",
        guard_read("nek5000",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_nek5000(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    m.def("nek5000_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_nek5000_time_values(path); });
    });

    // Ansys/Fluent writer / reader (.msh, ascii + binary).
    m.def("ansys_write", [](const std::string& path, py::object pymesh, bool binary) {
        meshioplusplus_py::PyMeshRefs refs;
        // Faces carry polyhedra and polygons, so ragged blocks are welcome.
        meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(
            pymesh, refs, /*lenient_field_data=*/false, /*allow_ragged=*/true);
        core_nogil([&] { return meshioplusplus::write_ansys(path, cpp, binary); });
    });
    m.def("ansys_read",
          guard_read("ansys",
                     [](const std::string& path, const std::string& data, bool sibling_data) {
                         meshioplusplus::AnsysReadOptions o;
                         o.mData = data;
                         o.mSiblingData = sibling_data;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_ansys(path, o); }));
                     }),
          py::arg("path"), py::arg("data") = "", py::arg("sibling_data") = true);

    // Ansys MAPDL coded database (.cdb/.inp). CMBLOCK components arrive as
    // point/cell regions (the Python point_sets/cell_sets views read them).
    m.def(
        "ansysinp_write",
        [](const std::string& path, py::object pymesh,
           std::map<std::string, std::vector<std::int64_t>> point_sets,
           std::map<std::string, std::vector<std::vector<std::int64_t>>> cell_sets) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::AnsysInfo info;
            info.mPointSets = std::move(point_sets);
            info.mCellSets = std::move(cell_sets);
            core_nogil([&] { return meshioplusplus::write_ansysinp(path, cpp, info); });
        },
        py::arg("path"), py::arg("mesh"),
        py::arg("point_sets") = std::map<std::string, std::vector<std::int64_t>>{},
        py::arg("cell_sets") = std::map<std::string, std::vector<std::vector<std::int64_t>>>{});
    m.def("ansysinp_read",
          guard_read("ansysinp",
                     [](const std::string& path, bool lenient) {
                         meshioplusplus::AnsysInfo info;
                         meshioplusplus::ReadOptions opts;
                         opts.mLenient = lenient;
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_ansysinp(path, opts, info); }));
                     }),
          py::arg("path"), py::arg("lenient") = false);

    // OpenFOAM polyMesh reader. Boundary patch names and types are
    // mesh.cell_tags, carried through the OpenFoamInfo side-channel.
    // `region` selects one region of a multi-region case (v11.4.0, roadmap §1
    // tier B2): `<case>/constant/<region>/polyMesh`. `time_step`/`arrays`
    // (same tier) select a time directory and which of its fields to attach.
    m.def("openfoam_read_cloud",
          guard_read("openfoam",
                     [](const std::string& path, const std::string& cloud, bool points_only,
                        py::object arrays, int time_step) {
                         const meshioplusplus::ReadOptions opts =
                             core_read_options(points_only, arrays, time_step);
                         return meshioplusplus_py::mesh_to_py(core_nogil([&] {
                             return meshioplusplus::read_openfoam_cloud(path, cloud, opts);
                         }));
                     }),
          py::arg("path"), py::arg("cloud"), py::arg("points_only") = false,
          py::arg("arrays") = py::none(), py::arg("time_step") = 0);
    m.def("openfoam_read",
          guard_read("openfoam",
                     [](const std::string& path, const std::string& region, bool points_only,
                        py::object arrays, int time_step) {
                         meshioplusplus::OpenFoamInfo info;
                         info.mRegion = region;
                         const meshioplusplus::ReadOptions opts =
                             core_read_options(points_only, arrays, time_step);
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_openfoam(path, opts, info); }));
                         py::dict ctags;
                         for (const auto& kv : info.mCellTags)
                             ctags[py::int_(kv.first)] = kv.second;
                         pymesh.attr("cell_tags") = ctags;
                         pymesh.attr("point_tags") = py::dict();
                         py::dict ptypes;
                         for (const auto& kv : info.mPatchTypes)
                             ptypes[py::int_(kv.first)] = kv.second;
                         pymesh.attr("openfoam_patch_types") = ptypes;
                         return pymesh;
                     }),
          py::arg("path"), py::arg("region") = std::string(), py::arg("points_only") = false,
          py::arg("arrays") = py::none(), py::arg("time_step") = 0);

    // OpenFOAM polyMesh writer. `allow_ragged` is mandatory: a polyhedron block
    // is this format's native cell shape, and the reader emits them, so a
    // round-trip write would otherwise throw on our own output.
    const auto openfoam_info = [](py::dict cell_tags, py::dict patch_types) {
        meshioplusplus::OpenFoamInfo info;
        for (auto item : cell_tags) {
            std::vector<std::string> names;
            for (auto n : py::cast<py::iterable>(item.second))
                names.push_back(py::cast<std::string>(n));
            info.mCellTags[py::cast<std::int64_t>(item.first)] = std::move(names);
        }
        for (auto item : patch_types)
            info.mPatchTypes[py::cast<std::int64_t>(item.first)] =
                py::cast<std::string>(item.second);
        return info;
    };
    m.def(
        "openfoam_write",
        [openfoam_info](const std::string& path, py::object pymesh, py::dict cell_tags,
                        py::dict patch_types, bool binary, int label_bits, int scalar_bits,
                        const std::string& region, bool decomposed, bool compress) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            const meshioplusplus::OpenFoamInfo info = openfoam_info(cell_tags, patch_types);
            meshioplusplus::OpenFoamWriteOptions wopts;
            wopts.mBinary = binary;
            wopts.mLabelBits = label_bits;
            wopts.mScalarBits = scalar_bits;
            wopts.mCompress = compress;
            core_nogil([&] {
                if (decomposed)
                    return meshioplusplus::write_openfoam_decomposed(path, cpp, info, wopts);
                if (region.empty())
                    return meshioplusplus::write_openfoam(path, cpp, info, wopts);
                return meshioplusplus::write_openfoam_region(path, cpp, info, wopts, region);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("cell_tags") = py::dict(),
        py::arg("patch_types") = py::dict(), py::arg("binary") = false, py::arg("label_bits") = 32,
        py::arg("scalar_bits") = 64, py::arg("region") = std::string(),
        py::arg("decomposed") = false, py::arg("compress") = false);
    // `constant/regionProperties` of a multi-region case: {family: [regions]}, in dict order.
    m.def(
        "openfoam_write_region_properties",
        [](const std::string& path, py::dict regions) {
            std::vector<meshioplusplus::OpenFoamRegionGroup> groups;
            for (auto item : regions) {
                meshioplusplus::OpenFoamRegionGroup group;
                group.mFamily = py::cast<std::string>(item.first);
                if (py::isinstance<py::str>(item.second))
                    throw py::type_error("each family needs a list of region names, not a string");
                for (auto name : py::cast<py::iterable>(item.second))
                    group.mRegions.push_back(py::cast<std::string>(name));
                groups.push_back(std::move(group));
            }
            core_nogil(
                [&] { return meshioplusplus::write_openfoam_region_properties(path, groups); });
        },
        py::arg("path"), py::arg("regions"));
    m.def(
        "openfoam_read_region_properties",
        [](const std::string& path) {
            py::dict out;
            for (const auto& group :
                 core_nogil([&] { return meshioplusplus::read_openfoam_region_properties(path); }))
                out[py::str(group.mFamily)] = group.mRegions;
            return out;
        },
        py::arg("path"));
    py::class_<meshioplusplus::OpenFoamSeriesWriter>(m, "OpenFoamSeriesWriter")
        .def(py::init([openfoam_info](const std::string& path, py::dict cell_tags,
                                      py::dict patch_types, bool binary, int label_bits,
                                      int scalar_bits, const std::string& region, bool compress) {
                 meshioplusplus::OpenFoamWriteOptions wopts;
                 wopts.mBinary = binary;
                 wopts.mLabelBits = label_bits;
                 wopts.mScalarBits = scalar_bits;
                 wopts.mCompress = compress;
                 return std::make_unique<meshioplusplus::OpenFoamSeriesWriter>(
                     path, openfoam_info(cell_tags, patch_types), wopts, region);
             }),
             py::arg("path"), py::arg("cell_tags") = py::dict(),
             py::arg("patch_types") = py::dict(), py::arg("binary") = false,
             py::arg("label_bits") = 32, py::arg("scalar_bits") = 64,
             py::arg("region") = std::string(), py::arg("compress") = false)
        .def(
            "write",
            [](meshioplusplus::OpenFoamSeriesWriter& rSelf, double time, py::object pymesh) {
                meshioplusplus_py::PyMeshRefs refs;
                rSelf.Write(time, meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                /*lenient_field_data=*/false,
                                                                /*allow_ragged=*/true));
            },
            py::arg("time"), py::arg("mesh"))
        .def("num_steps", &meshioplusplus::OpenFoamSeriesWriter::NumSteps)
        .def("finalize", &meshioplusplus::OpenFoamSeriesWriter::Finalize);

    // WKT (TIN) writer / reader (.wkt).
    core_def_write(m, "wkt_write", &meshioplusplus::write_wkt);
    core_def_read(m, "wkt_read", "wkt", &meshioplusplus::read_wkt);

    // The node-ordering registry, exported so tests/python/test_node_order.py can
    // pin it against its `_node_order.py` twin (the colormap_table precedent).
    m.def("node_order_table", []() {
        py::dict out;
        for (const auto& [format, type] : meshioplusplus::detail::node_order_keys()) {
            const meshioplusplus::detail::NodeOrder* order =
                meshioplusplus::detail::node_order(format, type);
            out[py::make_tuple(std::string(format), std::string(type))] =
                py::make_tuple(order->mToMeshio, order->mFromMeshio);
        }
        return out;
    });

    // Built-in colormap tables, exported so tests/python/test_colormap.py can pin the
    // C++ table against its `_colormap.py` twin byte for byte (the two copies
    // are both emitted by tools/gen_colormaps.py).
    m.def(
        "colormap_table",
        [](const std::string& name) {
            const std::uint8_t* table = meshioplusplus::detail::colormap_table(name);
            return py::bytes(reinterpret_cast<const char*>(table),
                             meshioplusplus::detail::kColormapSize * 3);
        },
        py::arg("name"));
    m.def("colormap_names", []() { return meshioplusplus::detail::colormap_names(); });

    // The inverse sRGB transfer function of every byte, as float32 bit patterns
    // (what a colormap byte becomes in glTF's linear COLOR_0), exported so
    // test_colormap.py can pin it against _colormap.SRGB_TO_LINEAR_BITS.
    m.def("srgb_to_linear_table", []() {
        const std::uint32_t* bits = meshioplusplus::detail::srgb_to_linear_bits();
        return std::vector<std::uint32_t>(bits, bits + meshioplusplus::detail::kColormapSize);
    });

    // glTF 2.0 writer (write-only; .glb binary or .gltf + .bin, chosen by the
    // suffix unless `container` says otherwise). Every option is passed by
    // keyword from gltf/__init__.py; see formats/gltf.hpp.
    m.def(
        "gltf_write",
        [](const std::string& path, py::object pymesh, const std::string& container,
           const std::string& up_axis, const std::string& normal_weight, bool normals, bool fields,
           bool recenter, bool by_region, bool unlit, double split_angle, double scale,
           const std::string& color_by, const std::optional<int>& component,
           const std::string& cmap, const std::optional<double>& vmin,
           const std::optional<double>& vmax, const std::string& nan_color,
           const std::string& compression) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            meshioplusplus::GltfWriteOptions options;
            options.mContainer = meshioplusplus::gltf_container_from_name(container);
            options.mUpAxis = meshioplusplus::gltf_up_axis_from_name(up_axis);
            options.mNormalWeight = meshioplusplus::sdf_weight_from_name(normal_weight);
            options.mNormals = normals;
            options.mFields = fields;
            options.mRecenter = recenter;
            options.mByRegion = by_region;
            options.mUnlit = unlit;
            options.mSplitAngle = split_angle;
            options.mScale = scale;
            options.mColorBy = color_by;
            options.mComponent = component;
            options.mCmap = cmap;
            options.mVMin = vmin;
            options.mVMax = vmax;
            options.mNanColor = nan_color;
            options.mCompression = meshioplusplus::gltf_compression_from_name(compression);
            core_nogil([&] { return meshioplusplus::write_gltf(path, cpp, options); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("container") = "auto",
        py::arg("up_axis") = "auto", py::arg("normal_weight") = "angle", py::arg("normals") = true,
        py::arg("fields") = true, py::arg("recenter") = true, py::arg("by_region") = true,
        py::arg("unlit") = true, py::arg("split_angle") = 30.0, py::arg("scale") = 1.0,
        py::arg("color_by") = "", py::arg("component") = std::nullopt, py::arg("cmap") = "viridis",
        py::arg("vmin") = std::nullopt, py::arg("vmax") = std::nullopt,
        py::arg("nan_color") = "#808080", py::arg("compression") = "none");

    // SVG writer (3D input renders the projected
    // skin — camera args appended AFTER the existing ones, the Python shim
    // passes everything positionally).
    m.def(
        "svg_write",
        [](const std::string& path, py::object pymesh, const std::string& float_fmt,
           const std::optional<std::string>& stroke_width, const std::optional<double>& image_width,
           const std::string& fill, const std::string& stroke, double azimuth, double elevation,
           double roll, const std::string& color_by, const std::optional<int>& component,
           const std::string& cmap, const std::optional<double>& vmin,
           const std::optional<double>& vmax, const std::string& nan_color, bool colorbar) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] {
                return meshioplusplus::write_svg(
                    path, cpp,
                    meshioplusplus::SvgWriteOptions{
                        float_fmt, stroke_width, image_width, fill, stroke,
                        meshioplusplus::DrawingView{azimuth, elevation, roll},
                        meshioplusplus::DrawingColoring{color_by, component, cmap, vmin, vmax,
                                                        nan_color, colorbar}});
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("float_fmt") = ".3f",
        py::arg("stroke_width") = std::nullopt, py::arg("image_width") = 100.0,
        py::arg("fill") = "#c8c5bd", py::arg("stroke") = "#000080", py::arg("azimuth") = 45.0,
        py::arg("elevation") = 35.264389682754654, py::arg("roll") = 0.0, py::arg("color_by") = "",
        py::arg("component") = std::nullopt, py::arg("cmap") = "viridis",
        py::arg("vmin") = std::nullopt, py::arg("vmax") = std::nullopt,
        py::arg("nan_color") = "#808080", py::arg("colorbar") = false);

    // TikZ writer (LaTeX; 3D input renders the
    // projected skin — camera args appended AFTER the existing ones).
    m.def(
        "tikz_write",
        [](const std::string& path, py::object pymesh, const std::string& float_fmt,
           bool standalone, const std::optional<std::string>& line_width, const std::string& fill,
           const std::string& draw, const std::optional<double>& scale, double azimuth,
           double elevation, double roll, const std::string& color_by,
           const std::optional<int>& component, const std::string& cmap,
           const std::optional<double>& vmin, const std::optional<double>& vmax,
           const std::string& nan_color, bool colorbar) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] {
                return meshioplusplus::write_tikz(
                    path, cpp,
                    meshioplusplus::TikzWriteOptions{
                        float_fmt, standalone, line_width, fill, draw, scale,
                        meshioplusplus::DrawingView{azimuth, elevation, roll},
                        meshioplusplus::DrawingColoring{color_by, component, cmap, vmin, vmax,
                                                        nan_color, colorbar}});
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("float_fmt") = ".6f",
        py::arg("standalone") = true, py::arg("line_width") = std::nullopt,
        py::arg("fill") = "gray!30", py::arg("draw") = "black", py::arg("scale") = std::nullopt,
        py::arg("azimuth") = 45.0, py::arg("elevation") = 35.264389682754654, py::arg("roll") = 0.0,
        py::arg("color_by") = "", py::arg("component") = std::nullopt, py::arg("cmap") = "viridis",
        py::arg("vmin") = std::nullopt, py::arg("vmax") = std::nullopt,
        py::arg("nan_color") = "gray", py::arg("colorbar") = false);

    // glTF reader: a general glTF 2.0 / GLB reader; `weld` merges the vertices
    // the writer split per smooth fan.
    m.def("gltf_read",
          guard_read("gltf",
                     [](const std::string& path, bool points_only, py::object arrays, bool weld,
                        int time_step) {
                         meshioplusplus::GltfReadOptions gopts;
                         gopts.mWeld = weld;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&, opts = core_read_options(points_only, arrays, time_step,
                                                                     py::none(), false)] {
                                 return meshioplusplus::read_gltf(path, gopts, opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("weld") = false, py::arg("time_step") = 0);

    core_def_step_writer(
        py::class_<meshioplusplus::GltfSeriesWriter>(m, "GltfSeriesWriter")
            .def(py::init([](const std::string& path, const std::string& container,
                             const std::string& up_axis, bool recenter, double scale,
                             bool by_region, double split_angle, const std::string& normal_weight,
                             bool normals, bool fields, const std::string& compression) {
                     meshioplusplus::GltfWriteOptions opts;
                     opts.mContainer = meshioplusplus::gltf_container_from_name(container);
                     opts.mUpAxis = meshioplusplus::gltf_up_axis_from_name(up_axis);
                     opts.mRecenter = recenter;
                     opts.mScale = scale;
                     opts.mByRegion = by_region;
                     opts.mSplitAngle = split_angle;
                     opts.mNormalWeight = meshioplusplus::sdf_weight_from_name(normal_weight);
                     opts.mNormals = normals;
                     opts.mFields = fields;
                     opts.mCompression = meshioplusplus::gltf_compression_from_name(compression);
                     return std::make_unique<meshioplusplus::GltfSeriesWriter>(path, opts);
                 }),
                 py::arg("path"), py::arg("container") = "auto", py::arg("up_axis") = "auto",
                 py::arg("recenter") = true, py::arg("scale") = 1.0, py::arg("by_region") = true,
                 py::arg("split_angle") = 30.0, py::arg("normal_weight") = "angle",
                 py::arg("normals") = true, py::arg("fields") = true,
                 py::arg("compression") = "none"));

    // SVG / TikZ drawing readers: only the structure the writers above emit, as a
    // planar (z = 0) mesh. `strict=False` is ReadOptions::mLenient: read a
    // drawing that lacks the meshio++ marker.
    m.def("svg_read",
          guard_read(
              "svg",
              [](const std::string& path, bool points_only, py::object arrays, bool strict) {
                  return meshioplusplus_py::mesh_to_py(core_nogil(
                      [&, opts = core_read_options(points_only, arrays, 0, py::none(), !strict)] {
                          return meshioplusplus::read_svg(path, opts);
                      }));
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("strict") = true);
    m.def("tikz_read",
          guard_read(
              "tikz",
              [](const std::string& path, bool points_only, py::object arrays, bool strict) {
                  return meshioplusplus_py::mesh_to_py(core_nogil(
                      [&, opts = core_read_options(points_only, arrays, 0, py::none(), !strict)] {
                          return meshioplusplus::read_tikz(path, opts);
                      }));
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("strict") = true);

    // PERMAS writer / reader (.post/.dato).
    core_def_write(m, "permas_write", &meshioplusplus::write_permas);
    core_def_read(m, "permas_read", "permas", &meshioplusplus::read_permas);

    // FLAC3D writer / reader (.f3grid, ascii + binary, common path).
    m.def("flac3d_write", [](const std::string& path, py::object pymesh,
                             const std::string& float_fmt, bool binary) {
        auto cpp_in = core_mesh_in(pymesh);
        [[maybe_unused]] auto& refs = cpp_in.mRefs;
        auto& cpp = cpp_in.mMesh;
        core_nogil([&] { return meshioplusplus::write_flac3d(path, cpp, float_fmt, binary); });
    });
    core_def_read(m, "flac3d_read", "flac3d", &meshioplusplus::read_flac3d);

    // FLUX .pf3 writer / reader.
    core_def_write(m, "flux_write", &meshioplusplus::write_flux);
    core_def_read(m, "flux_read", "flux", &meshioplusplus::read_flux);

    // Modulef Formatted Field (.mff), FLUX field (.dex), ANSYS Fluent
    // interpolation (.ip) -- field-only formats read/written as geometry-less
    // meshes (point_data carried by the normal conversion layer).
    core_def_write(m, "mff_write", &meshioplusplus::write_mff);
    core_def_read(m, "mff_read", "mff", &meshioplusplus::read_mff);
    core_def_write(m, "dex_write", &meshioplusplus::write_dex);
    core_def_read(m, "dex_read", "dex", &meshioplusplus::read_dex);
    core_def_write(m, "ip_write", &meshioplusplus::write_ip);
    core_def_read(m, "ip_read", "ip", &meshioplusplus::read_ip);

    // COMSOL .mphtxt writer / reader.
    core_def_write(m, "mphtxt_write", &meshioplusplus::write_mphtxt);
    core_def_read(m, "mphtxt_read", "mphtxt", &meshioplusplus::read_mphtxt);
    core_def_write(m, "mphbin_write", &meshioplusplus::write_mphbin);
    core_def_read(m, "mphbin_read", "mphbin", &meshioplusplus::read_mphbin);

    // FreeFem++ writer / reader (.msh).
    core_def_write(m, "freefem_write", &meshioplusplus::write_freefem);
    core_def_read(m, "freefem_read", "freefem", &meshioplusplus::read_freefem);

    // GiD postprocess writer, on a vendored gidpost (write-only -- gidpost
    // has no read functions at all). `mode` is one of "auto"/"ascii"/
    // "binary"/"hdf5", the flat-binding spelling of GidMode.
    m.def(
        "gid_write",
        [](const std::string& path, py::object pymesh, const std::string& mode,
           const std::string& analysis_name, double step) {
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::Mesh cpp = meshioplusplus_py::py_to_mesh(pymesh, refs);
            const auto gid_mode = meshioplusplus::gid_mode_from_name(mode);
            core_nogil([&] {
                return meshioplusplus::write_gid(path, cpp, gid_mode, analysis_name, step);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("mode") = "auto",
        py::arg("analysis_name") = "meshio++", py::arg("step") = 1.0);
    // GiD multi-step writer. Python's sequence engine (`_sequence.py`) is a
    // separate pure-Python implementation, not a shim over the C++ one, so it
    // cannot reach `sequence_to_timeseries`' own gid branch and needs this.
    // `next_step()` returns `(time, mesh)` or None when exhausted -- pull, not
    // push, so a generator drives it and only one mesh is ever alive.
    m.def(
        "gid_write_series",
        [](const std::string& path, const py::function& next_step, const std::string& mode,
           const std::string& analysis_name) {
            // The mesh py_to_mesh builds borrows the arrays its refs hold.
            // write_gid_series writes a step after this callback returns and
            // then keeps it as the previous mesh to compare the next step
            // with, so the refs of the current and the previous step both
            // outlive the callback (a local here freed an array the generator
            // held no other reference to before it was written).
            meshioplusplus_py::PyMeshRefs refs_prev, refs_cur;
            const auto gid_mode = meshioplusplus::gid_mode_from_name(mode);
            core_nogil([&] {
                return meshioplusplus::write_gid_series(
                    path,
                    [&](std::size_t, double& time, meshioplusplus::Mesh& mesh) {
                        // Back into Python from under the library lock: take the GIL.
                        py::gil_scoped_acquire gil;
                        py::object item = next_step();
                        if (item.is_none())
                            return false;
                        auto pair = item.cast<py::tuple>();
                        time = pair[0].cast<double>();
                        meshioplusplus_py::PyMeshRefs refs;
                        mesh = meshioplusplus_py::py_to_mesh(pair[1], refs);
                        refs_prev = std::move(refs_cur);
                        refs_cur = std::move(refs);
                        return true;
                    },
                    gid_mode, analysis_name);
            });
        },
        py::arg("path"), py::arg("next_step"), py::arg("mode") = "auto",
        py::arg("analysis_name") = "meshio++");
    // GiD postprocess reader. Needs no gidpost (that library is write-only),
    // so it is available in builds that cannot write the format at all.
    m.def("gid_read",
          guard_read("gid",
                     [](const std::string& path, int time_step) {
                         meshioplusplus::ReadOptions opts;
                         opts.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_gid(path, opts); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);

    // MFM (Modulef Formatted Mesh) writer / reader (.mfm).
    m.def("mfm_write",
          [](const std::string& path, py::object pymesh, const std::string& float_fmt) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              core_nogil([&] { return meshioplusplus::write_mfm(path, cpp, float_fmt); });
          });
    core_def_read(m, "mfm_read", "mfm", &meshioplusplus::read_mfm);
}

}  // namespace meshioplusplus_py
