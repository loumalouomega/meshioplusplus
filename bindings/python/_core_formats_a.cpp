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

// The `_core` bindings of the formats, from STL to the crash and CAD ones.
// System includes
#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

// External includes
#include <pybind11/pybind11.h>

// Project includes
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/abaqus.hpp"
#include "meshioplusplus/formats/cad_json.hpp"
#include "meshioplusplus/formats/iges.hpp"
#include "meshioplusplus/formats/openscad.hpp"
#include "meshioplusplus/formats/frd.hpp"
#include "meshioplusplus/formats/lsdyna.hpp"
#include "meshioplusplus/formats/lsdyna_binout.hpp"
#include "meshioplusplus/formats/lsdyna_d3plot.hpp"
#include "meshioplusplus/formats/code_aster.hpp"
#include "meshioplusplus/formats/libmesh.hpp"
#include "meshioplusplus/formats/abaqus_fil.hpp"
#include "meshioplusplus/formats/z88.hpp"
#include "meshioplusplus/formats/radioss.hpp"
#include "meshioplusplus/formats/radioss_anim.hpp"
#include "meshioplusplus/formats/radioss_th.hpp"
#include "meshioplusplus/formats/vtx.hpp"
#include "meshioplusplus/formats/szplt.hpp"
#include "meshioplusplus/formats/femap.hpp"
#include "meshioplusplus/formats/xplt.hpp"
#include "meshioplusplus/formats/ansys_rst.hpp"
#ifdef MESHIOPLUSPLUS_HAS_HDF5
#include "meshioplusplus/formats/cgns.hpp"
#include "meshioplusplus/formats/med.hpp"
#endif
#include "meshioplusplus/formats/ensight.hpp"
#include "meshioplusplus/formats/dxf.hpp"
#include "meshioplusplus/formats/e57.hpp"
#include "meshioplusplus/formats/eclipse.hpp"
#include "meshioplusplus/formats/plot3d.hpp"
#include "meshioplusplus/formats/adcirc.hpp"
#include "meshioplusplus/formats/gifti.hpp"
#include "meshioplusplus/formats/threemf.hpp"
#include "meshioplusplus/formats/las.hpp"
#include "meshioplusplus/formats/freesurfer.hpp"
#include "meshioplusplus/formats/selafin.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/marc.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/medit.hpp"
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/formats/nastran_h5.hpp"
#include "meshioplusplus/formats/nastran_op2.hpp"
#include "meshioplusplus/formats/obj_off.hpp"
#include "meshioplusplus/formats/pcd.hpp"
#include "meshioplusplus/formats/ply.hpp"
#include "meshioplusplus/formats/stl.hpp"
#include "meshioplusplus/formats/step.hpp"
#include "meshioplusplus/formats/tecplot.hpp"
#include "meshioplusplus/formats/unv.hpp"
#include "meshioplusplus/formats/xyz.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/read_options.hpp"
#include "_core_internal.hpp"

namespace meshioplusplus_py {

namespace {

/// `<name>_read(path, ...)` and `<name>_write(path, mesh, dims)` of an Eclipse grid.
using FaEclipseDims = std::optional<std::array<std::int64_t, 3>>;
void fa_def_eclipse(py::module_& m, const std::string& rName,
                    meshioplusplus::Mesh (*pRead)(const std::string&,
                                                  const meshioplusplus::EclipseReadOptions&),
                    void (*pWrite)(const std::string&, const meshioplusplus::Mesh&,
                                   const FaEclipseDims&)) {
    m.def((rName + "_read").c_str(),
          guard_read(rName.c_str(),
                     [pRead](const std::string& path, double pinch_tolerance, bool drop_inactive,
                             bool mapaxes, bool siblings, bool points_only,
                             const py::object& arrays, int time_step) {
                         meshioplusplus::EclipseReadOptions o;
                         o.mPinchTolerance = pinch_tolerance;
                         o.mDropInactive = drop_inactive;
                         o.mMapAxes = mapaxes;
                         o.mSiblings = siblings;
                         o.mRead = core_read_options(points_only, arrays, time_step);
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return pRead(path, o); }));
                     }),
          py::arg("path"), py::arg("pinch_tolerance") = 0.0, py::arg("drop_inactive") = false,
          py::arg("mapaxes") = false, py::arg("siblings") = true, py::arg("points_only") = false,
          py::arg("arrays") = py::none(), py::arg("time_step") = 0);
    m.def((rName + "_write").c_str(),
          [pWrite](const std::string& path, py::object pymesh, const FaEclipseDims& dims) {
              meshioplusplus_py::PyMeshRefs refs;
              core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                  return pWrite(path, mesh, dims);
              });
          },
          py::arg("path"), py::arg("mesh"), py::arg("dims") = py::none());
}

}  // namespace

void bind_core_formats_a(py::module_& m) {
    // STL writer / reader (ascii or binary).
    m.def(
        "stl_write",
        [](const std::string& path, py::object pymesh, bool binary, bool skin) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] { return meshioplusplus::write_stl(path, cpp, binary, skin); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = false, py::arg("skin") = true);
    core_def_read(m, "stl_read", "stl", &meshioplusplus::read_stl);

    // OFF writer / reader.
    // STEP B-rep (written without a kernel); ragged polygon blocks are facets too.
    // `faces`: "auto", "planar", "fitted" or "facet" (StepFaces).
    m.def(
        "step_write",
        [](const std::string& path, py::object pymesh, const std::string& faces, double tolerance) {
            meshioplusplus::StepWriteOptions options;
            if (faces == "auto")
                options.mFaces = meshioplusplus::StepFaces::Auto;
            else if (faces == "planar")
                options.mFaces = meshioplusplus::StepFaces::Planar;
            else if (faces == "fitted")
                options.mFaces = meshioplusplus::StepFaces::Fitted;
            else if (faces == "facet")
                options.mFaces = meshioplusplus::StepFaces::Facet;
            else if (faces == "tessellated")
                options.mFaces = meshioplusplus::StepFaces::Tessellated;
            else
                throw py::value_error(
                    "meshio++: step: faces must be 'auto', 'planar', 'fitted', 'facet' or "
                    "'tessellated'");
            options.mTolerance = tolerance;
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                /*lenient_field_data=*/true,
                                                                /*allow_ragged=*/true)] {
                return meshioplusplus::write_step(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("faces") = "auto", py::arg("tolerance") = 0.0);
    // Fitted primitives as STEP elements (roadmap 7.6.5).
    m.def(
        "step_write_elements",
        [](const std::string& path, py::object pymesh, std::vector<std::int64_t> patches,
           std::int64_t segments) {
            meshioplusplus::StepElementsOptions options;
            options.mPatches = std::move(patches);
            options.mSegments = segments;
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::StepElementsResult r =
                core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                    /*lenient_field_data=*/true,
                                                                    /*allow_ragged=*/true)] {
                    return meshioplusplus::write_step_elements(path, mesh, options);
                });
            py::dict out;
            out["num_planes"] = r.mNumPlanes;
            out["num_spheres"] = r.mNumSpheres;
            out["num_cylinders"] = r.mNumCylinders;
            out["num_cones"] = r.mNumCones;
            out["num_tori"] = r.mNumTori;
            out["num_skipped"] = r.mNumSkipped;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("path"), py::arg("mesh"), py::arg("patches") = std::vector<std::int64_t>{},
        py::arg("segments") = 64);
    // A surface as OGC 3D Tiles (roadmap 4.22).
    m.def(
        "tile",
        [](py::object pymesh, const std::string& directory, std::int64_t max_triangles,
           std::int64_t max_depth, double feature_angle, double scale, const std::string& up_axis,
           bool fields, bool normals, std::vector<std::string> arrays, bool overwrite,
           const std::string& compression) {
            meshioplusplus::TileOptions options;
            options.mMaxTriangles = max_triangles;
            options.mMaxDepth = max_depth;
            options.mFeatureAngle = feature_angle;
            options.mScale = scale;
            options.mUpAxis = meshioplusplus::tile_up_axis_from_name(up_axis);
            options.mFields = fields;
            options.mNormals = normals;
            options.mArrays = std::move(arrays);
            options.mOverwrite = overwrite;
            options.mCompression = meshioplusplus::gltf_compression_from_name(compression);
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::TileReport r =
                core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs,
                                                                    /*lenient_field_data=*/true,
                                                                    /*allow_ragged=*/true)] {
                    return meshioplusplus::tile(mesh, directory, options);
                });
            py::dict out;
            out["num_tiles"] = r.mNumTiles;
            out["num_leaves"] = r.mNumLeaves;
            out["num_levels"] = r.mNumLevels;
            out["num_triangles"] = r.mNumTriangles;
            out["num_tile_triangles"] = r.mNumTileTriangles;
            out["num_root_triangles"] = r.mNumRootTriangles;
            out["num_oversized"] = r.mNumOversized;
            out["num_bytes"] = r.mNumBytes;
            out["root_error"] = r.mRootError;
            out["warnings"] = r.mWarnings;
            return out;
        },
        py::arg("mesh"), py::arg("directory"), py::arg("max_triangles") = 65536,
        py::arg("max_depth") = 20, py::arg("feature_angle") = 30.0, py::arg("scale") = 1.0,
        py::arg("up_axis") = "z", py::arg("fields") = true, py::arg("normals") = true,
        py::arg("arrays") = std::vector<std::string>{}, py::arg("overwrite") = false,
        py::arg("compression") = "none");
    core_def_write(m, "off_write", &meshioplusplus::write_off);
    core_def_read(m, "off_read", "off", &meshioplusplus::read_off);
    core_def_write(m, "dxf_write", &meshioplusplus::write_dxf);
    core_def_read(m, "dxf_read", "dxf", &meshioplusplus::read_dxf);
    core_def_write(m, "adcirc_write", &meshioplusplus::write_adcirc);
    m.def("adcirc_read",
          guard_read("adcirc",
                     [](const std::string& path, const std::vector<std::string>& results,
                        bool siblings, long long time_step) {
                         meshioplusplus::AdcircReadOptions o;
                         o.mResults = results;
                         o.mSiblings = siblings;
                         o.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_adcirc(path, o); }));
                     }),
          py::arg("path"), py::arg("results") = std::vector<std::string>{},
          py::arg("siblings") = true, py::arg("time_step") = 0);
    m.def(
        "adcirc_time_values",
        [](const std::string& path) {
            return core_nogil(
                [&] { return meshioplusplus::read_adcirc_metadata(path, {}).mTimeValues; });
        },
        py::arg("path"));
    fa_def_eclipse(m, "grdecl", &meshioplusplus::read_grdecl, &meshioplusplus::write_grdecl);
    fa_def_eclipse(m, "egrid", &meshioplusplus::read_egrid, &meshioplusplus::write_egrid);
    m.def(
        "egrid_time_values",
        [](const std::string& path) {
            return core_nogil([&] {
                meshioplusplus::ReadOptions o;
                o.mPointsOnly = true;
                return meshioplusplus::read_egrid_metadata(path, o).mTimeValues;
            });
        },
        py::arg("path"));
    core_def_write(m, "las_write", &meshioplusplus::write_las);
    core_def_write(m, "laz_write", &meshioplusplus::write_laz);
#ifdef MESHIOPLUSPLUS_HAS_LAZ
    m.attr("__has_laz__") = true;
#else
    m.attr("__has_laz__") = false;
#endif
    core_def_write(m, "e57_write", &meshioplusplus::write_e57);
    m.def("e57_read",
          guard_read("e57",
                     [](const std::string& path, int scan, bool apply_pose) {
                         meshioplusplus::E57ReadOptions eopts;
                         eopts.mScan = scan;
                         eopts.mApplyPose = apply_pose;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_e57(path, eopts); }));
                     }),
          py::arg("path"), py::arg("scan") = -1, py::arg("apply_pose") = true);
#ifdef MESHIOPLUSPLUS_HAS_E57
    m.attr("__has_e57__") = true;
#else
    m.attr("__has_e57__") = false;
#endif
    m.def("las_read",
          guard_read(
              "las",
              [](const std::string& path, std::size_t every, py::object arrays, bool points_only) {
                  meshioplusplus::ReadOptions o;
                  o.mPointsOnly = points_only;
                  if (!arrays.is_none())
                      o.mDataArrays = arrays.cast<std::vector<std::string>>();
                  meshioplusplus::LasReadOptions las;
                  las.mEvery = every;
                  return meshioplusplus_py::mesh_to_py(
                      core_nogil([&] { return meshioplusplus::read_las(path, o, las); }));
              }),
          py::arg("path"), py::arg("every") = 1, py::arg("arrays") = py::none(),
          py::arg("points_only") = false);
    core_def_write(m, "threemf_write", &meshioplusplus::write_3mf);
    core_def_read(m, "threemf_read", "3mf", &meshioplusplus::read_3mf);
    core_def_write(m, "gifti_write", &meshioplusplus::write_gifti);
    core_def_read(m, "gifti_read", "gifti", &meshioplusplus::read_gifti);
    core_def_write(m, "freesurfer_write", &meshioplusplus::write_freesurfer);
    m.def(
        "freesurfer_write_curv",
        [](const std::string& path, const py::object& mesh, const std::string& array_name) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(mesh, refs);
            core_nogil([&] { meshioplusplus::write_freesurfer_curv(path, m, array_name); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("array_name"));
    m.def(
        "freesurfer_write_annot",
        [](const std::string& path, const py::object& mesh, const std::string& array_name) {
            meshioplusplus_py::PyMeshRefs refs;
            auto m = meshioplusplus_py::py_to_mesh(mesh, refs);
            core_nogil([&] { meshioplusplus::write_freesurfer_annot(path, m, array_name); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("array_name") = "freesurfer:annot");
    m.def("freesurfer_read",
          guard_read("freesurfer",
                     [](const std::string& path, const std::vector<std::string>& curv,
                        const std::string& annot) {
                         meshioplusplus::FreesurferReadOptions o;
                         o.mCurv = curv;
                         o.mAnnot = annot;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_freesurfer(path, o); }));
                     }),
          py::arg("path"), py::arg("curv") = std::vector<std::string>{}, py::arg("annot") = "");
    core_def_write(m, "selafin_write", &meshioplusplus::write_selafin);
    m.def("selafin_read",
          guard_read("selafin",
                     [](const std::string& path, long long time_step) {
                         meshioplusplus::ReadOptions o;
                         o.mTimeStep = time_step;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_selafin(path, o); }));
                     }),
          py::arg("path"), py::arg("time_step") = 0);
    m.def(
        "selafin_time_values",
        [](const std::string& path) {
            return core_nogil(
                [&] { return meshioplusplus::read_selafin_metadata(path, {}).mTimeValues; });
        },
        py::arg("path"));
    py::class_<meshioplusplus::SelafinSeriesWriter>(m, "SelafinSeriesWriter")
        .def(py::init<const std::string&>(), py::arg("path"))
        .def(
            "write",
            [](meshioplusplus::SelafinSeriesWriter& self, double time, py::object pymesh) {
                meshioplusplus_py::PyMeshRefs refs;
                const auto mesh = meshioplusplus_py::py_to_mesh(pymesh, refs);
                core_nogil([&] { self.Write(time, mesh); });
            },
            py::arg("time"), py::arg("mesh"))
        .def("close",
             [](meshioplusplus::SelafinSeriesWriter& self) { core_nogil([&] { self.Close(); }); })
        .def_property_readonly("num_steps", &meshioplusplus::SelafinSeriesWriter::NumSteps);
    core_def_write(m, "plot3d_write", &meshioplusplus::write_plot3d);
    m.def("plot3d_read",
          guard_read(
              "plot3d",
              [](const std::string& path, const std::string& solution, const std::string& function,
                 int precision, int multiblock, int iblank, int dimensions) {
                  meshioplusplus::Plot3dReadOptions o;
                  o.mSolution = solution;
                  o.mFunction = function;
                  o.mPrecision = precision;
                  o.mMultiblock = multiblock;
                  o.mIblank = iblank;
                  o.mDimensions = dimensions;
                  return meshioplusplus_py::mesh_to_py(
                      core_nogil([&] { return meshioplusplus::read_plot3d(path, o); }));
              }),
          py::arg("path"), py::arg("solution") = "", py::arg("function") = "",
          py::arg("precision") = 0, py::arg("multiblock") = -1, py::arg("iblank") = -1,
          py::arg("dimensions") = 0);

    // OBJ writer / reader.
    core_def_write(m, "obj_write", &meshioplusplus::write_obj);
    core_def_read(m, "obj_read", "obj", &meshioplusplus::read_obj);

    // PCD (PCL point clouds) writer / reader.
    m.def(
        "pcd_write",
        [](const std::string& path, py::object pymesh, const std::string& data,
           bool float64_points) {
            meshioplusplus::PcdData encoding;
            if (data == "ascii")
                encoding = meshioplusplus::PcdData::Ascii;
            else if (data == "binary")
                encoding = meshioplusplus::PcdData::Binary;
            else if (data == "binary_compressed")
                encoding = meshioplusplus::PcdData::BinaryCompressed;
            else
                throw meshioplusplus::WriteError(
                    "PCD: data must be one of ('ascii', 'binary', 'binary_compressed'), got '" +
                    data + "'");
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_pcd(path, mesh, encoding, float64_points);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("data") = "binary",
        py::arg("float64_points") = false);
    m.def("pcd_read",
          guard_read("pcd",
                     [](const std::string& path, bool drop_invalid) {
                         meshioplusplus::PcdReadOptions options;
                         options.mDropInvalid = drop_invalid;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_pcd(path, options); }));
                     }),
          py::arg("path"), py::arg("drop_invalid") = false);

    // XYZ (headerless ASCII point clouds) writer / reader.
    m.def(
        "xyz_write",
        [](const std::string& path, py::object pymesh, const std::string& float_fmt) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_xyz(path, mesh, float_fmt);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("float_fmt") = "");
    m.def("xyz_read",
          guard_read("xyz",
                     [](const std::string& path, const std::vector<std::string>& columns,
                        const std::string& delimiter) {
                         meshioplusplus::XyzReadOptions options;
                         options.mColumns = columns;
                         options.mDelimiter = delimiter;
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_xyz(path, options); }));
                     }),
          py::arg("path"), py::arg("columns") = std::vector<std::string>{},
          py::arg("delimiter") = "");

    auto gmsh_info_from_py = [](py::object pymesh) {
        meshioplusplus::GmshInfo info;
        py::object periodic = pymesh.attr("gmsh_periodic");
        if (!periodic.is_none()) {
            for (py::handle item : py::cast<py::sequence>(periodic)) {
                auto row = py::cast<py::sequence>(item);
                if (py::len(row) != 4)
                    throw py::value_error("Gmsh periodic records must have four entries");
                meshioplusplus::GmshPeriodicLink link;
                auto tags = py::cast<std::array<std::int32_t, 2>>(row[1]);
                link.mEntityTags = {py::cast<std::int32_t>(row[0]), tags[0], tags[1]};
                if (!row[2].is_none()) {
                    auto affine =
                        py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(
                            row[2]);
                    if (!affine || affine.ndim() != 1)
                        throw py::value_error("Gmsh periodic affine must be one-dimensional");
                    link.mAffine.assign(affine.data(), affine.data() + affine.size());
                }
                auto source = py::array::ensure(row[3]);
                if (!source || (source.dtype().kind() != 'i' && source.dtype().kind() != 'u'))
                    throw py::value_error("Gmsh periodic pairs must contain integer indices");
                auto pairs =
                    py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>::ensure(
                        source);
                if (pairs.ndim() != 2 || pairs.shape(1) != 2)
                    throw py::value_error("Gmsh periodic pairs must have shape (N,2)");
                link.mNodePairs = meshioplusplus_py::view_from_numpy(pairs);
                link.mNodePairs.MakeOwned();
                info.mPeriodic.push_back(std::move(link));
            }
        }
        return info;
    };
    // Gmsh writers / reader.
    m.def("gmsh22_write",
          [gmsh_info_from_py](const std::string& path, py::object pymesh, bool binary) {
              auto cpp_in = core_mesh_in(pymesh);
              [[maybe_unused]] auto& refs = cpp_in.mRefs;
              auto& cpp = cpp_in.mMesh;
              core_nogil([&, gmsh_info = gmsh_info_from_py(pymesh)] {
                  return meshioplusplus::write_gmsh22(path, cpp, binary, gmsh_info);
              });
          });
    m.def(
        "gmsh41_write",
        [gmsh_info_from_py](const std::string& path, py::object pymesh, bool binary,
                            py::object bounding_entities) {
            auto cpp_in = core_mesh_in(pymesh, /*allow_ragged=*/true);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            // The $Entities bounding entities cannot live on the C++ Mesh (they
            // are signed entity tags, not indices), so the shim hands them over
            // separately -- the read path's GmshInfo channel, in reverse.
            meshioplusplus::GmshInfo info = gmsh_info_from_py(pymesh);
            if (!bounding_entities.is_none()) {
                for (py::handle blk : py::cast<py::sequence>(bounding_entities)) {
                    std::vector<std::int32_t> tags;
                    if (!blk.is_none()) {
                        // forcecast: the shim may hand over a list or any
                        // integer-dtype array, not necessarily int32.
                        auto arr = py::cast<py::array_t<std::int32_t, py::array::forcecast>>(blk);
                        tags.assign(arr.data(), arr.data() + arr.size());
                    }
                    info.mBoundingEntities.push_back(std::move(tags));
                }
            }
            core_nogil([&] { return meshioplusplus::write_gmsh41(path, cpp, binary, info); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary"),
        py::arg("bounding_entities") = py::none());
    m.def("gmsh_read",
          guard_read(
              "gmsh",
              [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                  meshioplusplus::GmshInfo info;
                  py::object pymesh = meshioplusplus_py::mesh_to_py(
                      core_nogil([&, opts = core_read_options(points_only, arrays, time_step)] {
                          return meshioplusplus::read_gmsh(path, info, opts);
                      }));
                  // The 4.1 $Entities bounding entities are signed entity tags, not
                  // cell indices, so they ride the GmshInfo side channel and land in
                  // cell_sets here -- where the Mesh's own predicate routes them to
                  // the verbatim passthrough, exactly as the Python reference's do.
                  if (!info.mBoundingEntities.empty()) {
                      py::list blocks;
                      for (const auto& tags : info.mBoundingEntities)
                          blocks.append(py::array_t<std::int32_t>(
                              static_cast<py::ssize_t>(tags.size()), tags.data()));
                      pymesh.attr("cell_sets")["gmsh:bounding_entities"] = std::move(blocks);
                  }
                  if (!info.mPeriodic.empty()) {
                      py::list links;
                      for (auto& link : info.mPeriodic) {
                          py::list row;
                          row.append(link.mEntityTags[0]);
                          row.append(py::make_tuple(link.mEntityTags[1], link.mEntityTags[2]));
                          if (link.mAffine.empty())
                              row.append(py::none());
                          else
                              row.append(
                                  py::array_t<double>(static_cast<py::ssize_t>(link.mAffine.size()),
                                                      link.mAffine.data()));
                          row.append(
                              meshioplusplus_py::numpy_from_ndarray(std::move(link.mNodePairs)));
                          links.append(std::move(row));
                      }
                      pymesh.attr("gmsh_periodic") = std::move(links);
                  }
                  return pymesh;
              }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0);

    // PLY writer / reader (ascii or binary).
    m.def(
        "ply_write",
        [](const std::string& path, py::object pymesh, bool binary, bool skin) {
            auto cpp_in = core_mesh_in(pymesh);
            [[maybe_unused]] auto& refs = cpp_in.mRefs;
            auto& cpp = cpp_in.mMesh;
            core_nogil([&] { return meshioplusplus::write_ply(path, cpp, binary, skin); });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = true, py::arg("skin") = true);
    core_def_read(m, "ply_read", "ply", &meshioplusplus::read_ply);

    // Medit ascii writer / reader (.mesh).
    core_def_write(m, "medit_write_ascii", &meshioplusplus::write_medit_ascii);
    core_def_write(m, "medit_write_binary", &meshioplusplus::write_medit_binary);
    core_def_read(m, "medit_read_binary", "medit", &meshioplusplus::read_medit_binary);
    core_def_read(m, "medit_read_ascii", "medit", &meshioplusplus::read_medit_ascii);

    // Medit solution writer / readers (.sol ascii, .solb binary).
    core_def_write(m, "medit_sol_write", &meshioplusplus::write_medit_sol);
    core_def_read(m, "medit_sol_read", "medit_sol", &meshioplusplus::read_medit_sol);
    // The mesh with the solution's fields attached (a copy: the caller's mesh is untouched).
    m.def("medit_sol_read_into", [](const std::string& path, py::object pymesh) {
        auto mesh_in = core_mesh_in(pymesh, /*allow_ragged=*/true, /*lenient_field_data=*/true);
        [[maybe_unused]] auto& refs = mesh_in.mRefs;
        auto& mesh = mesh_in.mMesh;
        guard_read("medit_sol", [&](const std::string& rFile) {
            core_nogil([&] { meshioplusplus::read_medit_sol_into(rFile, mesh); });
            return 0;
        })(path);
        return meshioplusplus_py::mesh_to_py(std::move(mesh));
    });

    // Kratos MDPA writer / reader (.mdpa).
    m.def("mdpa_write", [](const std::string& path, py::object pymesh) {
        meshioplusplus_py::PyMeshRefs refs;
        core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
            return meshioplusplus::write_mdpa(path, mesh);
        });
    });
    m.def("mdpa_read", guard_read("mdpa", [](const std::string& path) {
              return meshioplusplus_py::mesh_to_py(
                  core_nogil([&] { return meshioplusplus::read_mdpa(path); }));
          }));
    // The MdpaInfo overloads: (mesh, info dict) out, (mesh, info dict) in. The
    // `mdpa.read` shim stays on the pure-Python reference (see its docstring);
    // these are the explicit route to the core's side channel.
    m.def("mdpa_read_info",
          guard_read("mdpa",
                     [](const std::string& path, bool lenient) {
                         meshioplusplus::ReadOptions opts;
                         opts.mLenient = lenient;
                         meshioplusplus::MdpaInfo info;
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_mdpa(path, info, opts); }));
                         return py::make_tuple(pymesh, core_mdpa_info_to_py(info));
                     }),
          py::arg("path"), py::arg("lenient") = false);
    m.def(
        "mdpa_write_info",
        [](const std::string& path, py::object pymesh, const py::dict& info) {
            meshioplusplus_py::PyMeshRefs refs;
            const meshioplusplus::MdpaInfo cpp_info = core_mdpa_info_from_py(info);
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_mdpa(path, mesh, cpp_info);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("info"));

    // Abaqus writer / reader (.inp).
    core_def_write(m, "abaqus_write", &meshioplusplus::write_abaqus);
    core_def_read(m, "abaqus_read", "abaqus", &meshioplusplus::read_abaqus);

    // LS-DYNA keyword deck writer / reader (.k / .key / .dyn).
    core_def_write(m, "lsdyna_write", &meshioplusplus::write_lsdyna);
    // CalculiX results (.frd). `time_step` selects the increment; `derived` adds
    // <NAME>_mises/<NAME>_principal beside each tensor. The writer writes one step
    // in the ASCII layout, I10 ids (`long_ids`) or the short I5 form, or with
    // `binary` the raw little-endian layout (int32 ids, float64 points, float32 results).
    m.def(
        "frd_write",
        [](const std::string& path, py::object pymesh, bool long_ids, bool binary) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::FrdWriteOptions opts;
            opts.mLongIds = long_ids;
            opts.mBinary = binary;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_frd(path, mesh, opts);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("long_ids") = true, py::arg("binary") = false);
    m.def("frd_read",
          guard_read("frd",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        bool derived) {
                         meshioplusplus::FrdReadOptions frd_opts;
                         frd_opts.mDerived = derived;
                         return meshioplusplus_py::mesh_to_py(core_nogil(
                             [&, opts = core_read_options(points_only, arrays, time_step)] {
                                 return meshioplusplus::read_frd(path, opts, frd_opts);
                             }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("derived") = false);
    core_def_read(m, "lsdyna_read", "lsdyna", &meshioplusplus::read_lsdyna);

    // Code_Aster native mesh (.mail) writer / reader.
    core_def_write(m, "code_aster_write", &meshioplusplus::write_code_aster);
    core_def_read(m, "code_aster_read", "code_aster", &meshioplusplus::read_code_aster);

    // MFEM mesh (.mesh) and grid functions (.gf) writer / reader. A NURBS mesh's
    // patches travel as `mesh.info["nurbs"]` (the NurbsInfo side channel): a
    // dict of NumPy arrays laid out as the struct is, built by the reader and
    // checked here, key by key, before the writer sees it.
    auto nurbs_info_to_py = [](meshioplusplus::NurbsInfo&& rInfo) {
        using meshioplusplus_py::numpy_from_ndarray;
        py::list patches;
        for (auto& patch : rInfo.mPatches) {
            py::dict p;
            p["degrees"] = py::array_t<std::int32_t>(
                static_cast<py::ssize_t>(patch.mDegrees.size()), patch.mDegrees.data());
            py::list knots;
            for (const auto& k : patch.mKnots)
                knots.append(py::array_t<double>(static_cast<py::ssize_t>(k.size()), k.data()));
            p["knots"] = std::move(knots);
            p["control_points"] = numpy_from_ndarray(std::move(patch.mControlPoints));
            p["weights"] = numpy_from_ndarray(std::move(patch.mWeights));
            py::list fields;
            for (auto& f : patch.mFields)
                fields.append(numpy_from_ndarray(std::move(f)));
            p["fields"] = std::move(fields);
            patches.append(std::move(p));
        }
        py::dict out;
        out["patches"] = std::move(patches);
        out["field_names"] = py::cast(rInfo.mFieldNames);
        meshioplusplus::NurbsTopology& t = rInfo.mTopology;
        if (t.mDimension == 0) {
            out["topology"] = py::none();
        } else {
            py::dict topo;
            topo["dimension"] = t.mDimension;
            topo["num_vertices"] = t.mNumVertices;
            topo["patch_vertices"] = numpy_from_ndarray(std::move(t.mPatchVertices));
            topo["patch_attributes"] = numpy_from_ndarray(std::move(t.mPatchAttributes));
            topo["boundary_vertices"] = numpy_from_ndarray(std::move(t.mBoundaryVertices));
            topo["boundary_attributes"] = numpy_from_ndarray(std::move(t.mBoundaryAttributes));
            topo["edges"] = numpy_from_ndarray(std::move(t.mEdges));
            out["topology"] = std::move(topo);
        }
        out["cell_patch"] = numpy_from_ndarray(std::move(rInfo.mCellPatch));
        out["cell_span"] = numpy_from_ndarray(std::move(rInfo.mCellSpan));
        out["boundary_cell_patch"] = numpy_from_ndarray(std::move(rInfo.mBoundaryCellPatch));
        if (rInfo.mPatchTopology.has_value()) {
            py::dict pt;
            pt["vertex_to_knotspan"] =
                numpy_from_ndarray(std::move(rInfo.mPatchTopology->mVertexToKnotSpan));
            if (rInfo.mPatchTopology->mCoordinates.Size() > 0)
                pt["coordinates"] =
                    numpy_from_ndarray(std::move(rInfo.mPatchTopology->mCoordinates));
            else
                pt["coordinates"] = py::none();
            out["patch_topology"] = std::move(pt);
        } else {
            out["patch_topology"] = py::none();
        }
        return out;
    };
    auto nurbs_info_from_py = [](py::handle obj) {
        const auto key = [](py::handle d, const char* pKey) -> py::object {
            if (!py::isinstance<py::dict>(d) || !d.cast<py::dict>().contains(pKey))
                throw py::value_error(std::string("mesh.info['nurbs']: missing '") + pKey + "'");
            return d.cast<py::dict>()[pKey];
        };
        const auto doubles = [](py::handle a, const std::string& rWhat) {
            auto arr = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(a);
            if (!arr)
                throw py::value_error("mesh.info['nurbs']: '" + rWhat + "' is not numeric");
            meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
            out.MakeOwned();
            return out;
        };
        const auto ints = [](py::handle a, const std::string& rWhat) {
            auto src = py::array::ensure(a);
            if (!src || (src.size() && src.dtype().kind() != 'i' && src.dtype().kind() != 'u'))
                throw py::value_error("mesh.info['nurbs']: '" + rWhat + "' is not integer");
            auto arr =
                py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>::ensure(src);
            meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
            out.MakeOwned();
            return out;
        };
        meshioplusplus::NurbsInfo info;
        for (py::handle p : py::cast<py::sequence>(key(obj, "patches"))) {
            meshioplusplus::NurbsPatch patch;
            for (py::handle d : py::cast<py::sequence>(key(p, "degrees")))
                patch.mDegrees.push_back(py::cast<std::int32_t>(d));
            for (py::handle k : py::cast<py::sequence>(key(p, "knots"))) {
                const meshioplusplus::NDArray a = doubles(k, "knots");
                patch.mKnots.emplace_back(a.As<double>(), a.As<double>() + a.Size());
            }
            patch.mControlPoints = doubles(key(p, "control_points"), "control_points");
            patch.mWeights = doubles(key(p, "weights"), "weights");
            for (py::handle f : py::cast<py::sequence>(key(p, "fields")))
                patch.mFields.push_back(doubles(f, "fields"));
            info.mPatches.push_back(std::move(patch));
        }
        info.mFieldNames = py::cast<std::vector<std::string>>(key(obj, "field_names"));
        py::object topo = key(obj, "topology");
        if (!topo.is_none()) {
            meshioplusplus::NurbsTopology& t = info.mTopology;
            t.mDimension = py::cast<std::int32_t>(key(topo, "dimension"));
            t.mNumVertices = py::cast<std::int64_t>(key(topo, "num_vertices"));
            t.mPatchVertices = ints(key(topo, "patch_vertices"), "patch_vertices");
            t.mPatchAttributes = ints(key(topo, "patch_attributes"), "patch_attributes");
            t.mBoundaryVertices = ints(key(topo, "boundary_vertices"), "boundary_vertices");
            t.mBoundaryAttributes = ints(key(topo, "boundary_attributes"), "boundary_attributes");
            t.mEdges = ints(key(topo, "edges"), "edges");
        }
        info.mCellPatch = ints(key(obj, "cell_patch"), "cell_patch");
        info.mCellSpan = ints(key(obj, "cell_span"), "cell_span");
        info.mBoundaryCellPatch = ints(key(obj, "boundary_cell_patch"), "boundary_cell_patch");
        if (py::isinstance<py::dict>(obj) && obj.cast<py::dict>().contains("patch_topology")) {
            py::object pt_obj = obj.cast<py::dict>()["patch_topology"];
            if (!pt_obj.is_none()) {
                meshioplusplus::NurbsPatchTopology pt;
                pt.mVertexToKnotSpan =
                    ints(key(pt_obj, "vertex_to_knotspan"), "vertex_to_knotspan");
                if (py::isinstance<py::dict>(pt_obj) &&
                    pt_obj.cast<py::dict>().contains("coordinates") &&
                    !pt_obj.cast<py::dict>()["coordinates"].is_none()) {
                    pt.mCoordinates =
                        doubles(pt_obj.cast<py::dict>()["coordinates"], "coordinates");
                }
                info.mPatchTopology = std::move(pt);
            }
        }
        return info;
    };
    m.def(
        "mfem_write",
        [nurbs_info_from_py](const std::string& path, py::object pymesh, bool grid_functions,
                             py::object nurbs) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::NurbsInfo info;
            if (!nurbs.is_none())
                info = nurbs_info_from_py(nurbs);
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_mfem(path, mesh, grid_functions, info);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("grid_functions") = false,
        py::arg("nurbs") = py::none());
    m.def("mfem_read",
          guard_read("mfem",
                     [nurbs_info_to_py](
                         const std::string& path,
                         const std::vector<std::pair<std::string, std::string>>& grid_functions,
                         py::object piece) {
                         std::vector<meshioplusplus::MfemGridFunction> gfs;
                         for (const auto& [name, gf] : grid_functions)
                             gfs.push_back({name, gf});
                         meshioplusplus::ReadOptions opts;
                         if (!piece.is_none()) {
                             opts.mPiece = piece.cast<std::int64_t>();
                             opts.mPieceSet = true;
                         }
                         meshioplusplus::NurbsInfo info;
                         py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil(
                             [&] { return meshioplusplus::read_mfem(path, gfs, opts, info); }));
                         if (!info.mPatches.empty()) {
                             py::object existing = pymesh.attr("info");
                             py::dict d = existing.is_none() ? py::dict() : py::dict(existing);
                             d["nurbs"] = nurbs_info_to_py(std::move(info));
                             pymesh.attr("info") = std::move(d);
                         }
                         return pymesh;
                     }),
          py::arg("path"),
          py::arg("grid_functions") = std::vector<std::pair<std::string, std::string>>{},
          py::arg("piece") = py::none());

    // Kratos CAD JSON (.cad.json): the sampled mesh, its B-rep as
    // `mesh.info["brep"]` (the BrepInfo side channel).
    m.def(
        "cad_json_read",
        [](const std::string& path, int subdivisions, int trim_samples, bool edges, bool trim) {
            const meshioplusplus::CadJsonReadOptions opts =
                core_brep_options(subdivisions, trim_samples, edges, trim);
            return guard_read("cad_json", [&opts](const std::string& p) {
                meshioplusplus::BrepInfo info;
                py::object pymesh = meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::read_cad_json(p, info, opts); }));
                core_attach_brep(pymesh, std::move(info));
                return pymesh;
            })(path);
        },
        py::arg("path"), py::arg("subdivisions") = 0, py::arg("trim_samples") = 16,
        py::arg("edges") = true, py::arg("trim") = true);
    m.def("mdpa_cad_json_path",
          [](const std::string& path) { return meshioplusplus::mdpa_cad_json_path(path); });
    m.def("cad_json_read_info", guard_read("cad_json", [](const std::string& path) {
              return core_brep_to_py(
                  core_nogil([&] { return meshioplusplus::read_cad_json_info(path); }));
          }));
    m.def(
        "cad_json_write",
        [](const std::string& path, py::object pymesh, py::object brep) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::BrepInfo info;
            if (!brep.is_none())
                info = core_brep_from_py(brep);
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_cad_json(path, mesh, info);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("brep") = py::none());

    // The isogeometric layer (operations/iga.hpp): a NURBS model is the
    // `mesh.info["nurbs"]` or `mesh.info["brep"]` dict, an evaluation a dict of
    // arrays, a refinement or sampling a mesh with the (refined) model attached.
    {
        const auto attach = [](py::object& rPyMesh, const char* pKey, py::object model) {
            py::object existing = rPyMesh.attr("info");
            py::dict d = existing.is_none() ? py::dict() : py::dict(existing);
            d[pKey] = std::move(model);
            rPyMesh.attr("info") = std::move(d);
        };
        const auto refine_options = [](std::array<std::int32_t, 3> subdivisions,
                                       std::array<std::int32_t, 3> elevate) {
            meshioplusplus::IgaRefineOptions o;
            o.mSubdivisions = subdivisions;
            o.mElevate = elevate;
            return o;
        };
        const auto params_view = [](py::handle a) {
            auto arr = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(a);
            if (!arr)
                throw py::value_error("iga: parameters are not numeric");
            meshioplusplus::NDArray out = meshioplusplus_py::view_from_numpy(arr);
            out.MakeOwned();
            return out;
        };
        const auto evaluation_to_py = [](meshioplusplus::IgaEvaluation&& rE, bool WithInside) {
            using meshioplusplus_py::numpy_from_ndarray;
            py::dict out;
            out["points"] = numpy_from_ndarray(std::move(rE.mPoints));
            if (rE.mDerivatives.Size())
                out["derivatives"] = numpy_from_ndarray(std::move(rE.mDerivatives));
            if (rE.mNormals.Size())
                out["normals"] = numpy_from_ndarray(std::move(rE.mNormals));
            if (rE.mSecondDerivatives.Size())
                out["second_derivatives"] = numpy_from_ndarray(std::move(rE.mSecondDerivatives));
            py::list fields;
            for (auto& f : rE.mFields)
                fields.append(numpy_from_ndarray(std::move(f)));
            out["fields"] = std::move(fields);
            if (WithInside)
                out["inside"] = numpy_from_ndarray(std::move(rE.mInside));
            return out;
        };
        m.def(
            "iga_refine_nurbs",
            [=](py::object nurbs, std::array<std::int32_t, 3> subdivisions,
                std::array<std::int32_t, 3> elevate, int sample_subdivisions) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                meshioplusplus::NurbsInfo mapped;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    const meshioplusplus::NurbsInfo refined =
                        meshioplusplus::iga_refine(in, refine_options(subdivisions, elevate));
                    return meshioplusplus::iga_sample(refined, so, &mapped);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "nurbs", nurbs_info_to_py(std::move(mapped)));
                return pymesh;
            },
            py::arg("nurbs"), py::arg("subdivisions") = std::array<std::int32_t, 3>{1, 1, 1},
            py::arg("elevate") = std::array<std::int32_t, 3>{0, 0, 0},
            py::arg("sample_subdivisions") = 0);
        m.def(
            "iga_refine_brep",
            [=](py::object brep, std::array<std::int32_t, 3> subdivisions,
                std::array<std::int32_t, 3> elevate, int sample_subdivisions, int trim_samples,
                bool edges, bool trim) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                so.mTrimSamples = trim_samples;
                so.mEdges = edges;
                so.mTrim = trim;
                meshioplusplus::BrepInfo refined;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    refined = meshioplusplus::iga_refine(in, refine_options(subdivisions, elevate));
                    return meshioplusplus::iga_sample(refined, so);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "brep", core_brep_to_py(std::move(refined)));
                return pymesh;
            },
            py::arg("brep"), py::arg("subdivisions") = std::array<std::int32_t, 3>{1, 1, 1},
            py::arg("elevate") = std::array<std::int32_t, 3>{0, 0, 0},
            py::arg("sample_subdivisions") = 0, py::arg("trim_samples") = 16,
            py::arg("edges") = true, py::arg("trim") = true);
        m.def(
            "iga_sample_nurbs",
            [=](py::object nurbs, int subdivisions) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = subdivisions;
                meshioplusplus::NurbsInfo mapped;
                meshioplusplus::Mesh mesh =
                    core_nogil([&] { return meshioplusplus::iga_sample(in, so, &mapped); });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "nurbs", nurbs_info_to_py(std::move(mapped)));
                return pymesh;
            },
            py::arg("nurbs"), py::arg("subdivisions") = 0);
        m.def(
            "iga_sample_brep",
            [=](py::object brep, int subdivisions, int trim_samples, bool edges, bool trim) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = subdivisions;
                so.mTrimSamples = trim_samples;
                so.mEdges = edges;
                so.mTrim = trim;
                py::object pymesh = meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::iga_sample(in, so); }));
                attach(pymesh, "brep", core_brep_to_py(meshioplusplus::BrepInfo(in)));
                return pymesh;
            },
            py::arg("brep"), py::arg("subdivisions") = 0, py::arg("trim_samples") = 16,
            py::arg("edges") = true, py::arg("trim") = true);
        m.def(
            "iga_remove_knots_nurbs",
            [=](py::object nurbs, std::size_t patch, std::int32_t direction,
                std::vector<double> knots, double tolerance, int sample_subdivisions) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                meshioplusplus::NurbsInfo mapped;
                meshioplusplus::IgaRemoveKnotsReport report;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    const meshioplusplus::NurbsInfo reduced = meshioplusplus::iga_remove_knots(
                        in, patch, direction, knots, tolerance, &report);
                    return meshioplusplus::iga_sample(reduced, so, &mapped);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "nurbs", nurbs_info_to_py(std::move(mapped)));
                py::dict rep;
                rep["knots"] = report.mKnots;
                rep["requested"] = report.mRequested;
                rep["removed"] = report.mRemoved;
                rep["num_removed"] = report.mNumRemoved;
                return py::make_tuple(std::move(pymesh), std::move(rep));
            },
            py::arg("nurbs"), py::arg("patch") = 0, py::arg("direction") = 0,
            py::arg("knots") = std::vector<double>{}, py::arg("tolerance") = 0.0,
            py::arg("sample_subdivisions") = 0);
        m.def(
            "iga_closest_point_nurbs",
            [=](py::object nurbs, std::size_t patch, py::object points) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                const meshioplusplus::NDArray q = params_view(points);
                meshioplusplus::IgaClosestPoint r =
                    core_nogil([&] { return meshioplusplus::iga_closest_point(in, patch, q); });
                py::dict out;
                out["params"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mParams));
                out["points"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mPoints));
                out["distances"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mDistances));
                return out;
            },
            py::arg("nurbs"), py::arg("patch"), py::arg("points"));
        m.def(
            "iga_bezier_extract_nurbs",
            [=](py::object nurbs, std::size_t patch) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                return meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::iga_bezier_extract(in, patch); }));
            },
            py::arg("nurbs"), py::arg("patch") = 0);
        m.def(
            "iga_bezier_extract_brep",
            [=](py::object brep, std::size_t face) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                return meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::iga_bezier_extract(in, face); }));
            },
            py::arg("brep"), py::arg("face") = 0);
        auto extraction_to_py = [](meshioplusplus::IgaBezierExtraction ex) {
            py::dict out;
            out["mesh"] = meshioplusplus_py::mesh_to_py(std::move(ex.mMesh));
            py::list ops, cps;
            for (auto& op : ex.mOperators)
                ops.append(meshioplusplus_py::numpy_from_ndarray(std::move(op)));
            for (auto& cp : ex.mElementControlPoints)
                cps.append(meshioplusplus_py::numpy_from_ndarray(std::move(cp)));
            out["operators"] = std::move(ops);
            out["element_control_points"] = std::move(cps);
            return out;
        };
        m.def(
            "iga_bezier_extract_operators_nurbs",
            [=](py::object nurbs, std::size_t patch) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                return extraction_to_py(core_nogil(
                    [&] { return meshioplusplus::iga_bezier_extract_operators(in, patch); }));
            },
            py::arg("nurbs"), py::arg("patch") = 0);
        m.def(
            "iga_bezier_extract_operators_brep",
            [=](py::object brep, std::size_t face) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                return extraction_to_py(core_nogil(
                    [&] { return meshioplusplus::iga_bezier_extract_operators(in, face); }));
            },
            py::arg("brep"), py::arg("face") = 0);
        m.def(
            "iga_remove_knots_brep",
            [=](py::object brep, std::size_t face, std::int32_t direction,
                std::vector<double> knots, double tolerance, int sample_subdivisions) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                meshioplusplus::IgaSampleOptions so;
                so.mSubdivisions = sample_subdivisions;
                meshioplusplus::IgaRemoveKnotsReport report;
                meshioplusplus::BrepInfo reduced;
                meshioplusplus::Mesh mesh = core_nogil([&] {
                    reduced = meshioplusplus::iga_remove_knots(in, face, direction, knots,
                                                               tolerance, &report);
                    return meshioplusplus::iga_sample(reduced, so);
                });
                py::object pymesh = meshioplusplus_py::mesh_to_py(std::move(mesh));
                attach(pymesh, "brep", core_brep_to_py(std::move(reduced)));
                py::dict rep;
                rep["knots"] = report.mKnots;
                rep["requested"] = report.mRequested;
                rep["removed"] = report.mRemoved;
                rep["num_removed"] = report.mNumRemoved;
                return py::make_tuple(std::move(pymesh), std::move(rep));
            },
            py::arg("brep"), py::arg("face") = 0, py::arg("direction") = 0,
            py::arg("knots") = std::vector<double>{}, py::arg("tolerance") = 0.0,
            py::arg("sample_subdivisions") = 0);
        m.def(
            "iga_closest_point_brep",
            [=](py::object brep, std::size_t face, py::object points) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                const meshioplusplus::NDArray q = params_view(points);
                meshioplusplus::IgaClosestPoint r =
                    core_nogil([&] { return meshioplusplus::iga_closest_point(in, face, q); });
                py::dict out;
                out["params"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mParams));
                out["points"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mPoints));
                out["distances"] = meshioplusplus_py::numpy_from_ndarray(std::move(r.mDistances));
                return out;
            },
            py::arg("brep"), py::arg("face"), py::arg("points"));
        m.def(
            "iga_evaluate_nurbs",
            [=](py::object nurbs, std::size_t patch, py::object params, int derivatives) {
                const meshioplusplus::NurbsInfo in = nurbs_info_from_py(nurbs);
                const meshioplusplus::NDArray p = params_view(params);
                return evaluation_to_py(
                    core_nogil(
                        [&] { return meshioplusplus::iga_evaluate(in, patch, p, derivatives); }),
                    false);
            },
            py::arg("nurbs"), py::arg("patch"), py::arg("params"), py::arg("derivatives") = 0);
        m.def(
            "iga_evaluate_brep",
            [=](py::object brep, std::size_t face, py::object params, int derivatives,
                int trim_samples) {
                const meshioplusplus::BrepInfo in = core_brep_from_py(brep);
                const meshioplusplus::NDArray p = params_view(params);
                return evaluation_to_py(core_nogil([&] {
                                            return meshioplusplus::iga_evaluate(
                                                in, face, p, derivatives, trim_samples);
                                        }),
                                        true);
            },
            py::arg("brep"), py::arg("face"), py::arg("params"), py::arg("derivatives") = 0,
            py::arg("trim_samples") = 16);
    }

    // STEP and IGES through the optional OpenCASCADE backend: the triangulated
    // shape, its B-rep as `mesh.info["brep"]`; and the triangles a STEP file
    // stores, which need none. Unsupported (NotImplementedError) for a B-rep
    // without the backend; there is no Python twin of a CAD kernel.
    for (const char* fmt : {"step", "iges"}) {
        const bool iges = std::string(fmt) == "iges";
        m.def((std::string(fmt) + "_read").c_str(),
              [iges](const std::string& path, double deflection, double angular, bool heal,
                     double sew_tolerance, const std::string& geometry) {
                  meshioplusplus::CadReadOptions opts;
                  opts.mDeflection = deflection;
                  opts.mAngularDeflection = angular;
                  opts.mHeal = heal;
                  opts.mSewTolerance = sew_tolerance;
                  opts.mGeometry = meshioplusplus::cad_geometry_from_name(geometry);
                  if (!std::isfinite(deflection) || !(angular > 0.0) || !std::isfinite(angular))
                      throw py::value_error(
                          "meshio++: the deflection must be finite and the "
                          "angular deflection positive");
                  if (!std::isfinite(sew_tolerance) || sew_tolerance < 0.0)
                      throw py::value_error(
                          "meshio++: the sewing tolerance must be finite and at least 0");
                  return guard_read(iges ? "iges" : "step", [&](const std::string& p) {
                      meshioplusplus::BrepInfo info;
                      py::object pymesh = meshioplusplus_py::mesh_to_py(core_nogil([&] {
                          return iges ? meshioplusplus::read_iges(p, info, opts)
                                      : meshioplusplus::read_step(p, info, opts);
                      }));
                      core_attach_brep(pymesh, std::move(info));
                      return pymesh;
                  })(path);
              },
              py::arg("path"), py::arg("deflection") = 0.0, py::arg("angular_deflection") = 0.5,
              py::arg("heal") = false, py::arg("sew_tolerance") = 0.0,
              py::arg("geometry") = "auto");
    }

    m.def(
        "openscad_read",
        [](const std::string& path, double deflection, double angular, bool heal,
           double sew_tolerance, std::int32_t use_max_fn,
           const std::vector<std::pair<std::string, std::string>>& defines,
           const std::string& backend, const std::vector<std::string>& library_paths,
           const std::string& binary, std::int32_t timeout_ms) {
            if (!std::isfinite(deflection) || !(angular > 0.0) || !std::isfinite(angular))
                throw py::value_error(
                    "meshio++: the deflection must be finite and the angular deflection positive");
            if (!std::isfinite(sew_tolerance) || sew_tolerance < 0.0)
                throw py::value_error(
                    "meshio++: the sewing tolerance must be finite and at least 0");
            if (use_max_fn < 0)
                throw py::value_error("meshio++: openscad: use_max_fn must be at least 0");
            meshioplusplus::OpenScadReadOptions opts;
            opts.mCad.mDeflection = deflection;
            opts.mCad.mAngularDeflection = angular;
            opts.mCad.mHeal = heal;
            opts.mCad.mSewTolerance = sew_tolerance;
            opts.mUseMaxFn = use_max_fn;
            opts.mDefines = defines;
            opts.mBackend = backend;
            opts.mLibraryPaths = library_paths;
            opts.mBinary = binary;
            opts.mTimeoutMs = timeout_ms;
            return guard_read("openscad", [&](const std::string& p) {
                meshioplusplus::BrepInfo info;
                py::object pymesh = meshioplusplus_py::mesh_to_py(
                    core_nogil([&] { return meshioplusplus::read_openscad(p, info, opts); }));
                core_attach_brep(pymesh, std::move(info));
                return pymesh;
            })(path);
        },
        py::arg("path"), py::arg("deflection") = 0.0, py::arg("angular_deflection") = 0.5,
        py::arg("heal") = false, py::arg("sew_tolerance") = 0.0, py::arg("use_max_fn") = 16,
        py::arg("defines") = std::vector<std::pair<std::string, std::string>>{},
        py::arg("backend") = std::string{}, py::arg("library_paths") = std::vector<std::string>{},
        py::arg("binary") = std::string{}, py::arg("timeout_ms") = 120000);

    m.def(
        "openscad_available",
        [](const std::string& binary) { return meshioplusplus::openscad_available(binary); },
        py::arg("binary") = std::string{});

    m.def(
        "brep_sample",
        [](py::object brep, int subdivisions, int trim_samples, bool edges, bool trim) {
            const meshioplusplus::CadJsonReadOptions opts =
                core_brep_options(subdivisions, trim_samples, edges, trim);
            const meshioplusplus::BrepInfo info = core_brep_from_py(brep);
            return meshioplusplus_py::mesh_to_py(
                core_nogil([&] { return meshioplusplus::sample_brep(info, opts); }));
        },
        py::arg("brep"), py::arg("subdivisions") = 0, py::arg("trim_samples") = 16,
        py::arg("edges") = true, py::arg("trim") = true);

    // Femap neutral file (.neu) reader / mesh writer.
    m.def(
        "femap_read",
        guard_read("femap",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_femap(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    core_def_write(m, "femap_write", &meshioplusplus::write_femap);
    m.def("femap_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::femap_time_values(path); });
    });
    // A time series in one neutral file (v16.17.0): the core half of
    // `meshioplusplus.femap.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::FemapSeriesWriter>(m, "FemapSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

#ifdef MESHIOPLUSPLUS_HAS_HDF5
    // A time series in one MED file: the core half of `meshioplusplus.med.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::MedSeriesWriter>(m, "MedSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

    // A time series in one CGNS file: the core half of `meshioplusplus.cgns.SeriesWriter`.
    core_def_step_writer(
        py::class_<meshioplusplus::CgnsSeriesWriter>(m, "CgnsSeriesWriter")
            .def(py::init<const std::string&, int>(), py::arg("path"), py::arg("gzip_level") = 4));
#endif

    // A time series in one Tecplot ASCII file: the core half of
    // `meshioplusplus.tecplot.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::TecplotSeriesWriter>(m, "TecplotSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

    // A time series as one EnSight case: the core half of `meshioplusplus.ensight.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::EnsightSeriesWriter>(m, "EnsightSeriesWriter")
                             .def(py::init<const std::string&, bool, bool>(), py::arg("path"),
                                  py::arg("binary") = true, py::arg("fortran") = false));

    // A time series in one Gmsh file: the core half of `meshioplusplus.gmsh.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::GmshSeriesWriter>(m, "GmshSeriesWriter")
                             .def(py::init<const std::string&, bool, bool>(), py::arg("path"),
                                  py::arg("version41") = true, py::arg("binary") = false));

    // A time series in one UNV file: the core half of `meshioplusplus.unv.SeriesWriter`.
    core_def_step_writer(py::class_<meshioplusplus::UnvSeriesWriter>(m, "UnvSeriesWriter")
                             .def(py::init<const std::string&, bool, int>(), py::arg("path"),
                                  py::arg("code_aster") = false, py::arg("node_dataset") = 2411));

    // A time series in one CalculiX result file (v16.39.0): the core half of
    // `meshioplusplus.frd.SeriesWriter`.
    core_def_step_writer(
        py::class_<meshioplusplus::FrdSeriesWriter>(m, "FrdSeriesWriter")
            .def(py::init([](const std::string& path, bool long_ids, bool binary) {
                     meshioplusplus::FrdWriteOptions opts;
                     opts.mLongIds = long_ids;
                     opts.mBinary = binary;
                     return std::make_unique<meshioplusplus::FrdSeriesWriter>(path, opts);
                 }),
                 py::arg("path"), py::arg("long_ids") = true, py::arg("binary") = false));

    // Abaqus results file (.fil) reader.
    core_def_time_series_read(m, "abaqus_fil", &meshioplusplus::read_abaqus_fil,
                              &meshioplusplus::abaqus_fil_time_values);

    // Nastran OP2 result file reader.
    core_def_time_series_read(m, "nastran_op2", &meshioplusplus::read_nastran_op2,
                              &meshioplusplus::nastran_op2_time_values);
    // Nastran OP2 writer, and the step-by-step series writer behind
    // `meshioplusplus.nastran_op2.SeriesWriter`.
    core_def_write(m, "nastran_op2_write", &meshioplusplus::write_nastran_op2);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    // Nastran HDF5 writer, and the step-by-step series writer behind
    // `meshioplusplus.nastran_h5.SeriesWriter`.
    core_def_write(m, "nastran_h5_write", &meshioplusplus::write_nastran_h5);
    core_def_step_writer(
        py::class_<meshioplusplus::NastranH5SeriesWriter>(m, "NastranH5SeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));
#endif
    core_def_step_writer(
        py::class_<meshioplusplus::NastranOp2SeriesWriter>(m, "NastranOp2SeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));

    // Abaqus results-file writer, and the increment-by-increment series writer behind
    // `meshioplusplus.abaqus_fil.SeriesWriter`.
    m.def(
        "abaqus_fil_write",
        [](const std::string& path, py::object pymesh, bool binary, bool big_endian,
           int marker_size) {
            meshioplusplus::AbaqusFilWriteOptions options;
            options.mBinary = binary;
            options.mBigEndian = big_endian;
            options.mMarkerSize = marker_size;
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_abaqus_fil(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("binary") = false, py::arg("big_endian") = false,
        py::arg("marker_size") = 4);
    core_def_step_writer(
        py::class_<meshioplusplus::AbaqusFilSeriesWriter>(m, "AbaqusFilSeriesWriter")
            .def(py::init([](const std::string& path, bool binary, bool big_endian,
                             int marker_size) {
                     meshioplusplus::AbaqusFilWriteOptions options;
                     options.mBinary = binary;
                     options.mBigEndian = big_endian;
                     options.mMarkerSize = marker_size;
                     return std::make_unique<meshioplusplus::AbaqusFilSeriesWriter>(path, options);
                 }),
                 py::arg("path"), py::arg("binary") = false, py::arg("big_endian") = false,
                 py::arg("marker_size") = 4));

    // LS-DYNA binout writer, and the step-by-step series writer behind
    // `meshioplusplus.lsdyna_binout.SeriesWriter`.
    m.def(
        "lsdyna_binout_write",
        [](const std::string& path, py::object pymesh, std::size_t split_size, int word_size,
           bool big_endian) {
            meshioplusplus::LsdynaBinoutWriteOptions options;
            options.mSplitSize = split_size;
            options.mWordSize = word_size;
            options.mBigEndian = big_endian;
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_lsdyna_binout(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("split_size") = 0, py::arg("word_size") = 8,
        py::arg("big_endian") = false);
    core_def_step_writer(
        py::class_<meshioplusplus::LsdynaBinoutSeriesWriter>(m, "LsdynaBinoutSeriesWriter")
            .def(py::init([](const std::string& path, std::size_t split_size, int word_size,
                             bool big_endian) {
                     meshioplusplus::LsdynaBinoutWriteOptions options;
                     options.mSplitSize = split_size;
                     options.mWordSize = word_size;
                     options.mBigEndian = big_endian;
                     return std::make_unique<meshioplusplus::LsdynaBinoutSeriesWriter>(path,
                                                                                       options);
                 }),
                 py::arg("path"), py::arg("split_size") = 0, py::arg("word_size") = 8,
                 py::arg("big_endian") = false));

    // LS-DYNA d3plot state database reader.
    core_def_time_series_read(m, "lsdyna_d3plot", &meshioplusplus::read_lsdyna_d3plot,
                              &meshioplusplus::lsdyna_d3plot_time_values);

    // LS-DYNA binout (LSDA) reader.
    core_def_time_series_read(m, "lsdyna_binout", &meshioplusplus::read_lsdyna_binout,
                              &meshioplusplus::lsdyna_binout_time_values);

    // libMesh .xda/.xdr reader.
    core_def_read(m, "libmesh_read", "libmesh", &meshioplusplus::read_libmesh);
    core_def_write(m, "libmesh_write", &meshioplusplus::write_libmesh);

    // OpenRadioss starter deck (.rad) reader.
    // MSC Marc input deck (.dat) and formatted post file (.t19) readers.
    core_def_read(m, "marc_read", "marc", &meshioplusplus::read_marc);
    m.def(
        "marc_write",
        [](const std::string& path, py::object pymesh) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_marc(path, mesh);
            });
        },
        py::arg("path"), py::arg("mesh"));
    m.def(
        "marc_t19_write",
        [](const std::string& path, py::object pymesh) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_marc_t19(path, mesh);
            });
        },
        py::arg("path"), py::arg("mesh"));
    core_def_step_writer(py::class_<meshioplusplus::MarcT19SeriesWriter>(m, "MarcT19SeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));
    m.def(
        "marc_t19_read",
        guard_read("marc_t19",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       return meshioplusplus_py::mesh_to_py(core_nogil(
                           [&, opts = core_read_options(points_only, arrays, time_step)] {
                               return meshioplusplus::read_marc_t19(path, opts);
                           }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    m.def("marc_t19_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::read_marc_t19_metadata(path); }).mTimeValues;
    });

    core_def_read(m, "radioss_read", "radioss", &meshioplusplus::read_radioss);
    m.def(
        "radioss_write",
        [](const std::string& path, py::object pymesh, bool stubs) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_radioss(path, mesh, stubs);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("stubs") = false);
    // OpenRadioss animation file (A001...) reader.
    // OpenRadioss time-history (T01) reader.
    core_def_time_series_read(m, "radioss_th", &meshioplusplus::read_radioss_th,
                              &meshioplusplus::radioss_th_time_values);
    // OpenRadioss time-history (T01) writer, and the output-by-output series writer
    // behind `meshioplusplus.radioss_th.SeriesWriter`.
    core_def_write(m, "radioss_th_write", &meshioplusplus::write_radioss_th);
    core_def_step_writer(
        py::class_<meshioplusplus::RadiossThSeriesWriter>(m, "RadiossThSeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));

#ifdef MESHIOPLUSPLUS_HAS_ADIOS2
    // DOLFINx VTX (.bp directory) reader; ADIOS2 builds only.
    m.def("vtx_read",
          guard_read("vtx",
                     [](const std::string& path, bool points_only, py::object arrays, int time_step,
                        const std::string& ghosts) {
                         meshioplusplus::ReadOptions opts =
                             core_read_options(points_only, arrays, time_step);
                         opts.mGhosts = core_ghost_policy(ghosts);
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_vtx(path, opts); }));
                     }),
          py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
          py::arg("time_step") = 0, py::arg("ghosts") = "keep");
    m.def("vtx_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::vtx_time_values(path); });
    });
    core_def_write(m, "vtx_write", &meshioplusplus::write_vtx);
    core_def_write(m, "fides_write", &meshioplusplus::write_fides);
    core_def_step_writer(py::class_<meshioplusplus::FidesSeriesWriter>(m, "FidesSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));
    core_def_step_writer(
        py::class_<meshioplusplus::VtxSeriesWriter>(m, "VtxSeriesWriter")
            .def(py::init([](const std::string& path, const std::string& mesh_policy) {
                     if (mesh_policy != "update" && mesh_policy != "reuse")
                         throw py::value_error(
                             "meshio++: mesh_policy must be 'update' or 'reuse', got '" +
                             mesh_policy + "'");
                     return std::make_unique<meshioplusplus::VtxSeriesWriter>(
                         path, mesh_policy == "reuse" ? meshioplusplus::VtxMeshPolicy::Reuse
                                                      : meshioplusplus::VtxMeshPolicy::Update);
                 }),
                 py::arg("path"), py::arg("mesh_policy") = "update"));
#endif
#ifdef MESHIOPLUSPLUS_HAS_TECIO
    // Tecplot .szplt through a user-installed TecIO; TecIO builds only.
    m.def(
        "szplt_read",
        guard_read("szplt",
                   [](const std::string& path, bool points_only, py::object arrays, int time_step) {
                       const auto opts = core_read_options(points_only, arrays, time_step);
                       return meshioplusplus_py::mesh_to_py(
                           core_nogil([&] { return meshioplusplus::read_szplt(path, opts); }));
                   }),
        py::arg("path"), py::arg("points_only") = false, py::arg("arrays") = py::none(),
        py::arg("time_step") = 0);
    m.def("szplt_time_values", [](const std::string& path) {
        return core_nogil([&] { return meshioplusplus::szplt_time_values(path); });
    });
    core_def_write(m, "szplt_write", &meshioplusplus::write_szplt);
    core_def_step_writer(py::class_<meshioplusplus::SzpltSeriesWriter>(m, "SzpltSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));
#endif

    m.def(
        "lsdyna_d3plot_write",
        [](const std::string& path, py::object pymesh, std::size_t max_file_bytes, bool dbl) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_lsdyna_d3plot(path, mesh, max_file_bytes, dbl);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("max_file_bytes") = std::size_t{1} << 30,
        py::arg("double") = false);
    core_def_step_writer(
        py::class_<meshioplusplus::LsdynaD3plotSeriesWriter>(m, "LsdynaD3plotSeriesWriter")
            .def(py::init<const std::string&, std::size_t, bool>(), py::arg("path"),
                 py::arg("max_file_bytes") = std::size_t{1} << 30, py::arg("double") = false));

    core_def_write(m, "ansys_rst_write", &meshioplusplus::write_ansys_rst);
    core_def_step_writer(py::class_<meshioplusplus::AnsysRstSeriesWriter>(m, "AnsysRstSeriesWriter")
                             .def(py::init<const std::string&>(), py::arg("path")));

    m.def(
        "xplt_write",
        [](const std::string& path, py::object pymesh, bool compress) {
            meshioplusplus_py::PyMeshRefs refs;
            meshioplusplus::XpltWriteOptions options;
            options.mCompress = compress;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_xplt(path, mesh, options);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("compress") = false);
    core_def_step_writer(py::class_<meshioplusplus::XpltSeriesWriter>(m, "XpltSeriesWriter")
                             .def(py::init([](const std::string& path, bool compress) {
                                      meshioplusplus::XpltWriteOptions options;
                                      options.mCompress = compress;
                                      return std::make_unique<meshioplusplus::XpltSeriesWriter>(
                                          path, options);
                                  }),
                                  py::arg("path"), py::arg("compress") = false));
    core_def_write(m, "radioss_anim_write", &meshioplusplus::write_radioss_anim);
    core_def_step_writer(
        py::class_<meshioplusplus::RadiossAnimSeriesWriter>(m, "RadiossAnimSeriesWriter")
            .def(py::init<const std::string&>(), py::arg("path")));
    core_def_read(m, "radioss_anim_read", "radioss_anim", &meshioplusplus::read_radioss_anim);

    // Z88 structure file (z88i1.txt) reader / writer, with its results.
    m.def("z88_read",
          guard_read("z88",
                     [](const std::string& path, bool results) {
                         return meshioplusplus_py::mesh_to_py(
                             core_nogil([&] { return meshioplusplus::read_z88(path, results); }));
                     }),
          py::arg("path"), py::arg("results") = true);
    m.def(
        "z88_write",
        [](const std::string& path, py::object pymesh, bool stubs) {
            meshioplusplus_py::PyMeshRefs refs;
            core_nogil([&, mesh = meshioplusplus_py::py_to_mesh(pymesh, refs)] {
                return meshioplusplus::write_z88(path, mesh, stubs);
            });
        },
        py::arg("path"), py::arg("mesh"), py::arg("stubs") = false);
}

}  // namespace meshioplusplus_py
