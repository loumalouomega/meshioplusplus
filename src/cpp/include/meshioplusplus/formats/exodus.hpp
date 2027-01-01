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
 * @file exodus.hpp
 * @brief Exodus II (.e/.exo/.ex2) C++ reader/writer, stored in netCDF using
 *        its classic variable/dimension conventions.
 *
 * Key variables: `coord(num_dim, num_nodes)` (transposed relative to
 * meshio++'s `(n, dim)` layout) or separate `coordx`/`coordy`/`coordz`
 * (both accepted on read); `eb_prop1(num_el_blk)` arbitrary distinct block
 * ids; `connect{k}(num_el_in_blk{k}, num_nod_per_el{k})` per element block
 * with a text `elem_type` attribute and 1-based node indices;
 * `name_nod_var`/`vals_nod_var{k}` point-data (first timestep only);
 * `name_elem_var`/`vals_elem_var{idx}[eb{block}]` cell data, concatenated
 * across blocks then re-split by target cell-block size. Compiled in only
 * when `MESHIOPLUSPLUS_HAS_NETCDF` is defined; otherwise the Python
 * `netCDF4` fallback handles this format. See doc/formats/exodus.md.
 */

// System includes
#include <array>
#include <cstdint>
#include <string>
#include <memory>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/formats/time_series_common.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/**
 * @brief One Exodus assembly (`assembly_entity<id>`): a named group of element
 *        blocks, node sets, side sets or other assemblies.
 *
 * Members are held by the names of the regions the reader makes of them (an
 * element block, node set or side set's region name, an assembly's name), not
 * by the file's ids, which a write renumbers.
 */
struct ExodusAssembly {
    std::string mName;
    std::int64_t mId = 0;
    /// The members' entity type, as Exodus codes it: 1 element block, 2 node
    /// set, 3 side set, 16 assembly.
    int mType = 1;
    std::vector<std::string> mMembers;
};

/**
 * @brief Exodus provenance strings, which the conversion layer cannot carry.
 *
 * `qa_records` (who wrote the file, with what version, when) and `info_records`
 * (free-form notes) are text, and `NDArray` has no string dtype -- so unlike
 * every other thing a reader produces, these cannot ride on the `Mesh`. They
 * travel in this side-channel struct instead, the same shape `MedInfo` and
 * `OpenFoamInfo` already use: the pybind binding `setattr`s the result onto the
 * Python `Mesh` as `info`, and the flat bindings keep it in their format-info
 * handle (`mio_read_with_info`); a plain read drops it.
 *
 * This is why reading no longer throws on these variables. Every file SEACAS,
 * Cubit or Sierra writes carries `qa_records`, so treating them as an
 * unsupported construct made the format unreadable wherever there is no Python
 * fallback to defer to -- which is to say, all of WASM.
 */
struct ExodusInfo {
    /**
     * @brief `info_records`: one free-form line each (80 characters in a file).
     *
     * The Python binding returns them as `mesh.info`. Until ABI 47 the QA
     * records were appended here, four strings each, so a round trip grew the
     * list; they have their own member now.
     */
    std::vector<std::string> mInfoRecords;
    /**
     * @brief `qa_records`: per producing code, its name, version, date and time
     *        (32 characters each in a file). The Python binding returns them as
     *        `mesh.qa_records`, a list of four-string lists.
     */
    std::vector<std::array<std::string, 4>> mQaRecords;
    /**
     * @brief The file's assemblies (Exodus 8). The Python binding returns them as
     *        `mesh.exodus_assemblies`, a list of `{"name", "id", "type",
     *        "members"}` dictionaries, and takes them back on write.
     */
    std::vector<ExodusAssembly> mAssemblies;
};

// The side channel above is plain data, which the C API's handle holds in every build.
#ifdef MESHIOPLUSPLUS_HAS_NETCDF

/**
 * @brief `cell_data` name prefix that marks an Exodus per-element attribute.
 *
 * Exodus stores a fixed number of floating-point *attributes* per element of a
 * block (`attrib{k}`, named by `attrib_name{k}`) alongside its connectivity --
 * the standard home for a `SPHERE`/`CIRCLE` element's radius, a beam's cross
 * section, a shell's thickness. They are per-cell values, so meshio++ carries
 * them as ordinary `cell_data`, under this prefix.
 *
 * The prefix is what makes the round trip unambiguous in both directions: on
 * read it keeps an attribute from colliding with a same-named element *variable*
 * (`name_elem_var`, a genuinely different concept -- attributes are constant in
 * time, element variables are per-time-step), and on write it is the only signal
 * telling the writer which `cell_data` arrays belong in `attrib{k}`.
 *
 * So a `RADIUS` attribute reads back as `cell_data["exodus:attr:RADIUS"]`.
 */
inline constexpr const char* kExodusAttributePrefix = "exodus:attr:";

/**
 * @brief Write `mesh` as an Exodus II (netCDF-4) file.
 *
 * Writes global attrs (`title`, `version=5.1f`, `api_version=5.1f`,
 * `floating_point_word_size=8`), a dummy single `0.0` `time_whole` step, one
 * `connect{k}` variable per cell block (element type mapped through the
 * canonical meshio++ -> Exodus reverse table, e.g. `hexahedron -> HEX8`,
 * `tetra -> TETRA`, `tetra4 -> TET4` as a distinct entry from plain
 * `tetra`), and point_data/cell_data as `vals_nod_var`/`vals_elem_var`
 * variables, one scalar variable per component.
 *
 * The name of a Nemesis member (`mesh.e.4.0`) with a mesh whose integer cell data
 * `partition:part` holds the parts 0 to 3 writes the whole family, `mesh.e.4.0` to
 * `mesh.e.4.3`, as SEACAS's `decomp` lays one out; without that array it writes the
 * one file.
 *
 * @param rPath filesystem path to write
 * @param rMesh the mesh to write
 * @throws WriteError if a cell block's type has no entry in the meshio++ ->
 *         Exodus type table, if the connectivity dtype is unsupported, or if the
 *         parts are not those the family's name says
 * Point and Side regions are written as node and side sets, preserving names,
 * explicit ids and empty groups. Invalid memberships and duplicate ids throw.
 */
MESHIOPLUSPLUS_API void write_exodus(const std::string& rPath, const Mesh& rMesh);

/**
 * @brief Write an Exodus II file with its info and QA records.
 *
 * As `write_exodus(rPath, rMesh)`, and `rInfo.mInfoRecords` as `info_records`
 * (each cut to 80 bytes) and `rInfo.mQaRecords` as `qa_records` (each string
 * cut to 32 bytes), written as given: no record of meshio++'s own is added, so
 * a file read and written back carries the same records.
 *
 * @param rPath filesystem path to write
 * @param rMesh the mesh to write
 * @param rInfo the records to write
 */
MESHIOPLUSPLUS_API void write_exodus(const std::string& rPath, const Mesh& rMesh,
                                     const ExodusInfo& rInfo);

/** Stateful, bounded-memory Exodus writer. Write the fixed geometry, sets and
 * exodus:attr:* arrays once, then append point/cell fields with WriteData.
 * The first step fixes field names, dtypes and shapes; later steps must match.
 * Geometry, regions and attributes on step meshes are ignored. Flush publishes
 * completed steps, Finalize closes the file, and both are idempotent. */
class MESHIOPLUSPLUS_API ExodusTimeSeriesWriter {
public:
    explicit ExodusTimeSeriesWriter(const std::string& rPath);
    MESHIOPLUSPLUS_SERIES_WRITER_SPECIAL_MEMBERS(ExodusTimeSeriesWriter);
    void WritePointsCells(const Mesh& rMesh);
    void WriteData(double Time, const Mesh& rMesh);
    void Flush();
    void Finalize();
    std::size_t NumSteps() const;
    bool Finalized() const;

private:
    struct Impl;
    std::unique_ptr<Impl> mImpl;
};

/**
 * @brief Read an Exodus II (netCDF classic) file.
 *
 * Reads coordinates (either `coord` or `coordx`/`coordy`/`coordz`), one cell
 * block per `connect{k}` variable (via its `elem_type` attribute and the
 * Exodus -> meshio++ type table), and point_data/cell_data — with the
 * point-data name recombination quirk `categorize()` reproduces on purpose
 * from the reference implementation: names ending `X`/`Y`/`Z` (or `_R`/`_Z`)
 * are stacked into a 3- (or 2-) component vector when a sibling exists, but
 * the "sibling found" check uses Python truthiness on the found variable
 * index, so index `0` is treated the same as "not found" — a latent
 * reference-implementation edge case deliberately preserved rather than
 * fixed, so the two implementations agree.
 *
 * ## Named regions
 *
 * Element blocks, node sets and side sets all become #Region s -- the three
 * things Exodus spells separately that meshio++ spells one way:
 *  - `connect{k}` -> `RegionKind::Cell`, named from `eb_names` (falling back to
 *    `"Block <id>"`), tagged with its `eb_prop1` id. Two blocks of the *same*
 *    element type stay distinguishable, which is the whole point of the id.
 *  - `node_ns{k}` -> `RegionKind::Point`, named from `ns_names`, tagged from
 *    `ns_prop1`.
 *  - `elem_ss{k}`/`side_ss{k}` -> `RegionKind::Side`, named from `ss_names`, as
 *    `(global cell, local facet)` pairs. Exodus numbers an element's sides its
 *    own way, so the facet column is remapped through `exo_face_index` rather
 *    than stored raw -- see that function for the per-type tables.
 *
 * ## Time steps
 *
 * `ReadOptions::mTimeStep` selects which step of `time_whole` the data arrays
 * come from (0 = first, the historical behaviour; negative counts from the
 * end). An out-of-range request throws naming the available count.
 *
 * @param rPath filesystem path to read
 * @param rInfo receives the `qa_records`/`info_records` provenance strings
 * @param rOptions per-call reader options; defaulted, so the historical
 *        behaviour is what a plain `read_exodus(path)` still does
 * @return the read Mesh, with regions as above
 * @throws ReadError if a variable has an unsupported netCDF type, point-data
 *         names are inconsistent, a `connect{k}` names an unknown Exodus
 *         element type, the connectivity dtype is unsupported, or the
 *         requested time step is out of range
 * @note point_data keys ending X/Y/Z or _R/_Z may be recombined into vector
 *       arrays; cell_data is split per cell block by node count
 */
MESHIOPLUSPLUS_API Mesh read_exodus(const std::string& rPath, ExodusInfo& rInfo,
                                    const ReadOptions& rOptions = {});

/**
 * @brief Read an Exodus II file, discarding the provenance side channel.
 *
 * The `ReadFn`-shaped overload the registry and the flat bindings use.
 */
MESHIOPLUSPLUS_API Mesh read_exodus(const std::string& rPath, const ReadOptions& rOptions = {});

/**
 * @brief Summarize an Exodus II file without materializing its data arrays.
 *
 * Fills `MeshMetadata::mTimeValues` from `time_whole`, which is what makes the
 * available step count discoverable before committing to a read.
 *
 * @param rPath filesystem path to read
 * @param rOptions per-call reader options
 * @return the summary
 */
MESHIOPLUSPLUS_API MeshMetadata read_exodus_metadata(const std::string& rPath,
                                                     const ReadOptions& rOptions = {});

/**
 * @brief Map an Exodus 1-based side number to a meshio++ local facet index.
 *
 * Exodus numbers an element's sides in its own order, which is *not*
 * `detail::cell_faces`' order -- storing the raw number would silently point a
 * `Side` region at the wrong face. The per-type tables live in the definition,
 * with the node lists they were derived from, mirroring `abq_face_index` in
 * `abaqus.cpp`; a gtest pins each entry against `cell_faces` so a transcription
 * slip cannot survive.
 *
 * @param rCellType meshio++ cell type name of the owning element
 * @param ExodusSide 1-based Exodus side number
 * @return the local facet index, or -1 when the pair has no mapping
 */
MESHIOPLUSPLUS_API int exo_face_index(const std::string& rCellType, int ExodusSide);

#endif  // MESHIOPLUSPLUS_HAS_NETCDF

}  // namespace meshioplusplus
