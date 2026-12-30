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
#pragma once

/**
 * @file cgns.hpp
 * @brief CGNS (.cgns) C++ reader/writer, a genuine CGNS/SIDS-compliant
 *        unstructured-mesh subset stored in HDF5 (the ADF-over-HDF5 mapping
 *        every real CGNS tool uses), readable by cgnslib/ParaView/VTK.
 *
 * Rewritten in v9.8.0 from a private tetrahedra-only encoding that wrote no
 * CGNS node attributes at all and (for any non-tetra mesh) an HDF5 file its
 * own reader rejected on read-back. **The `" data"` leading-space dataset
 * name is not an ad hoc convention** — `#define D_DATA " data"` in cgnslib's
 * own `ADFH.c` is the real ADF-over-HDF5 mapping every node's payload uses;
 * the previous docs here and in doc/formats/cgns.md claiming otherwise were
 * wrong. See doc/formats/cgns.md for the full on-disk layout, the supported/
 * rejected cell-type table, and what CI can and cannot verify.
 *
 * On-disk tree (unstructured, one zone):
 * `/` (root node attrs + `" format"`/`" hdf5version"`) -> `CGNSLibraryVersion`
 * -> `Base` (`CGNSBase_t`, `" data"` = `[CellDim, PhysDim]`) -> `Zone1`
 * (`Zone_t`, `" data"` shape `(3,1)` = `[NVertex, NCell, 0]`) -> `ZoneType`
 * (`"Unstructured"`) + `GridCoordinates` (`CoordinateX`/`Y`/`Z`, the last
 * only when `PhysDim == 3`) + one `Elements_t` section per meshio++ cell
 * block (`ElementRange`/`ElementConnectivity`, 1-based, row-major/
 * element-major unlike MED's Fortran order). Every node carries CGNS's four
 * standard attributes (`name`/`label`/`type`/`flags`) and the file/every
 * group is created with HDF5 link+attribute creation-order tracking, both
 * load-bearing: cgnslib's `has_child`/`has_data` iterate creation order with
 * no name-order fallback.
 *
 * Since v9.9.0 the zone also carries `FlowSolution_t` nodes for point/cell
 * data — `GridLocation` `Vertex` for `point_data`, `CellCenter` for
 * `cell_data`, one `DataArray_t` per scalar. CGNS has no component concept
 * (no `NumberOfComponents` in the SIDS), so a k-component array is split into
 * `<name>_0..<name>_{k-1}` and re-joined on read; `cell_data` needs every
 * block at the zone's `CellDim`, and solutions are read only for a
 * single-zone file. See doc/formats/cgns.md's "Data mapping".
 *
 * A file with no `CGNSBase_t` node (the pre-v9.8.0 layout, or upstream
 * meshio's own writer) is still read via a legacy fallback path that
 * reproduces the old reader's exact behavior and messages, so no existing
 * file becomes unreadable.
 */

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// System includes
#include <cstddef>
#include <memory>
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/formats/time_series_common.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/**
 * @brief Write `mesh` as a CGNS/SIDS-compliant unstructured HDF5 file.
 *
 * Every cell block becomes its own `Elements_t` section (see the file
 * comment for the full tree); `CellDim`/`PhysDim` and the zone's vertex/cell
 * counts are derived from the mesh. Only the fixed-node-count types listed
 * in doc/formats/cgns.md's type table are supported — anything else
 * (`polygon`/`polyhedron*`, ragged blocks, or a type whose CGNS node
 * ordering meshio++ does not yet implement) throws by name rather than
 * writing a file with a guessed or silently dropped section.
 *
 * @param rPath filesystem path to write
 * @param rMesh the mesh to write — every cell block is emitted, in mesh
 *        order, as its own section (multiple blocks of the same type stay
 *        separate sections, unlike MED)
 * @param gzip_level HDF5 gzip compression level applied to every dataset;
 *        write-only, negative disables compression (the default)
 * @throws WriteError for an unsupported/unverified-ordering cell type, a
 *         ragged block, or `PointDim() > 3`
 */
MESHIOPLUSPLUS_API void write_cgns(const std::string& rPath, const Mesh& rMesh, int gzip_level);

/**
 * @brief Read a CGNS/HDF5 file: either one written by @ref write_cgns (or
 *        any other CGNS/SIDS-compliant unstructured-mesh writer covering
 *        the same type table), or a pre-v9.8.0 meshio++/legacy file.
 *
 * The spec path is selected by the presence of a root child node whose
 * `label` attribute is `"CGNSBase_t"` — the discriminator is structural,
 * never the file extension or a version number, and a file with neither
 * shape is a `ReadError` naming both. Every `Unstructured` zone under the
 * first `CGNSBase_t` is concatenated (a `Structured` zone is rejected rather
 * than silently dropped); `Elements_t` sections are found by `label`, never
 * by name, and ordered ascending by `ElementRange[0]` (which reproduces
 * `write_cgns`'s own block order exactly). The point array's column count
 * follows however many of `CoordinateX/Y/Z` the file actually has (at least
 * 2) rather than always `(n,3)`, so a 2-D-authored file round-trips its
 * point shape.
 *
 * @param rPath filesystem path to read
 * @return the read Mesh (points + one cell block per section, in
 *         `ElementRange`-sorted order; no point_data/cell_data/field_data)
 * @throws ReadError if the file has neither a spec `CGNSBase_t` node nor the
 *         legacy `Base/Zone1/GridElements` layout, a zone is `Structured`, a
 *         section has a `MIXED`/`NGON_n`/`NFACE_n`/unknown/unverified-
 *         ordering `ElementType`, or a section's connectivity size doesn't
 *         match its declared element count
 */
MESHIOPLUSPLUS_API Mesh read_cgns(const std::string& rPath);

/**
 * @brief `read_cgns` with read options — the overload that resolves one step
 *        of a transient (`BaseIterativeData_t`/`ZoneIterativeData_t`) file.
 *
 * A single-zone file whose zone carries a `ZoneIterativeData_t` with a
 * `FlowSolutionPointers` array picks exactly the `FlowSolution_t` named by
 * `rOptions.mTimeStep` (resolved via `ResolveTimeStep` against
 * `BaseIterativeData_t`'s own `NumberOfSteps`) instead of reading every
 * `FlowSolution_t` child. Without iterative data this is `read_cgns`'s own
 * behaviour, unchanged, except that an array name written by more than one
 * `FlowSolution_t` now `log::warn`s naming both instead of silently letting
 * the later one win.
 *
 * @param rPath filesystem path to read
 * @param rOptions read options; only `mTimeStep` is consulted
 * @return the read Mesh, as the plain overload
 * @throws ReadError as the plain overload, plus a `mTimeStep` out of range
 *         naming the step count
 */
MESHIOPLUSPLUS_API Mesh read_cgns(const std::string& rPath, const ReadOptions& rOptions);

/**
 * @brief `read_cgns` of one base of a multi-base file, by name or by position (`"0"` is the first).
 *
 * Reads through the raw HDF5 path (the files a cgnslib-only build can read -- ADF containers --
 * have no such choice here). Reading every base into one mesh stays out: bases may differ in
 * dimension.
 * @throws ReadError when the file has no such base.
 */
MESHIOPLUSPLUS_API Mesh read_cgns_base(const std::string& rPath, const std::string& rBase,
                                       const ReadOptions& rOptions = ReadOptions{});

/**
 * @brief Summarize a CGNS file's shape and available time steps without
 *        decoding point coordinates or cell connectivity.
 *
 * A native metadata path (`MeshMetadata::mFellBackToFullRead` is `false`):
 * `Zone_t`'s own `" data"` ( `[NVertex, NCell, NBoundVertex]`) gives point/cell
 * counts with no section read, and `BaseIterativeData_t/TimeValues` (when
 * present) fills `mTimeValues`. A file with no iterative data reports a
 * single (empty) time value, same as a format with no time concept.
 *
 * @param rPath filesystem path to read
 * @param rOptions unused (metadata carries no timestep of its own to select)
 * @return the file's shape and time values
 * @throws ReadError on a structurally invalid file, as `read_cgns`.
 */
MESHIOPLUSPLUS_API MeshMetadata read_cgns_metadata(const std::string& rPath,
                                                   const ReadOptions& rOptions);

/**
 * @brief Whether this build carries the official CGNS library (cgnslib / the
 *        CGNS Mid-Level Library) backend.
 *
 * The backend is optional and OFF by default
 * (`-DMESHIOPLUSPLUS_WITH_CGNSLIB=ON`, bring-your-own via `CGNS_ROOT`). It is
 * **additive**: the hand-rolled ADF-over-HDF5 reader and writer above are
 * unchanged and remain the default, so nothing regresses without it.
 */
MESHIOPLUSPLUS_API bool cgns_has_cgnslib();

/**
 * @brief Read a CGNS file through cgnslib, which reaches two things the
 *        raw-HDF5 reader fundamentally cannot.
 *
 * 1. **ADF-container files.** `.cgns` has two on-disk containers, HDF5 and ADF.
 *    @ref read_cgns speaks HDF5 directly and so can never open an ADF file, no
 *    matter how much of the spec it implements; much of the real-world corpus
 *    (including the CGNS project's own example meshes) is ADF.
 * 2. **`NGON_n` / `NFACE_n` polyhedral sections.** `NGON_n` lists faces as node
 *    lists, `NFACE_n` each cell as a list of **signed** face ids (the sign
 *    meaning "traverse this face reversed"). The MLL's
 *    `cg_poly_elements_read` also absorbs the CGNS 3.x-vs-4.0
 *    `ElementStartOffset` split, which is the single most error-prone part of
 *    the encoding and would otherwise have to be re-derived for both layouts.
 *
 * `NGON_n` **without** an `NFACE_n` is a face mesh, not a volume one, and maps
 * to `polygon` blocks; with one, the faces are dereferenced (and reversed where
 * the id is negative) into `polyhedron<N>` blocks grouped by unique node count
 * — the same convention the OpenFOAM and EnSight readers use.
 *
 * @param rPath filesystem path to read
 * @return the read Mesh
 * @throws ReadError when the build has no cgnslib (naming the CMake flag), or
 *         when cgnslib cannot open or parse the file
 */
MESHIOPLUSPLUS_API Mesh read_cgns_mll(const std::string& rPath);

/**
 * @brief `read_cgns_mll` with read options — resolves one step of a
 *        transient file the same way the `read_cgns` overload does, via
 *        cgnslib's own `cg_biter_read`/`cg_ziter_read`/`cg_array_read` rather
 *        than hand-parsed HDF5 groups.
 *
 * @param rPath filesystem path to read
 * @param rOptions read options; only `mTimeStep` is consulted
 * @return the read Mesh, as the plain overload
 * @throws ReadError as the plain overload, plus a `mTimeStep` out of range
 *         naming the step count
 */
MESHIOPLUSPLUS_API Mesh read_cgns_mll(const std::string& rPath, const ReadOptions& rOptions);

/**
 * @brief `read_cgns_metadata`'s cgnslib-backed path: `cg_biter_read`/
 *        `cg_ziter_read`/`cg_array_read` for time values, `cg_zone_read` for
 *        point/cell counts, `cg_nsections`/`cg_section_read` for cell-block
 *        shapes -- no coordinate or connectivity array is read.
 *
 * @param rPath filesystem path to read
 * @param rOptions unused (metadata carries no timestep of its own to select)
 * @return the file's shape and time values
 * @throws ReadError when the build has no cgnslib, or cgnslib cannot open or
 *         parse the file
 */
MESHIOPLUSPLUS_API MeshMetadata read_cgns_mll_metadata(const std::string& rPath,
                                                       const ReadOptions& rOptions);

/**
 * @brief A time series in one CGNS file: the mesh with the first step, then one `FlowSolution_t`
 *        per later step, with a `BaseIterativeData_t` (`TimeValues`) and a `ZoneIterativeData_t`
 *        (`FlowSolutionPointers`) that `read_cgns` resolves `ReadOptions::mTimeStep` through.
 *
 * A step is one `FlowSolution_t`, so it carries point data or cell data, not both. Every step
 * must have the first step's points and cell blocks. The Python twin,
 * `meshioplusplus.cgns.SeriesWriter`, writes the same layout.
 */
class MESHIOPLUSPLUS_API CgnsSeriesWriter {
public:
    explicit CgnsSeriesWriter(const std::string& rPath, int GzipLevel = 4);
    MESHIOPLUSPLUS_SERIES_WRITER_SPECIAL_MEMBERS(CgnsSeriesWriter);

    /**
     * @brief Write one step (the first also writes the mesh).
     * @throws WriteError when the step carries both point and cell data or neither, when its
     *         points or cells differ from the first step's, on a write failure, or on a
     *         moved-from or finalized writer.
     */
    void Write(double Time, const Mesh& rMesh);

    /// The number of steps written so far.
    std::size_t NumSteps() const noexcept;

    /// Write the iterative data. Idempotent. @throws WriteError when no step was written.
    void Finalize();

private:
    struct Impl;
    std::unique_ptr<Impl> mpImpl;
};

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
