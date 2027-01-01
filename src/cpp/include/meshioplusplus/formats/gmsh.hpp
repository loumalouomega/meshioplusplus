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
 * @file gmsh.hpp
 * @brief Gmsh mesh format (.msh) C++ reader (2.2/4.0/4.1/4.2) and writer (2.2/4.1/4.2).
 *
 * `$MeshFormat` (`version filetype datasize`; `filetype` 0=ascii, 1=binary,
 * with a 4-byte endianness-detection integer `1` for binary) is read first
 * and picks the reader: `"2"`/`"2.2"` -> the 2.2 path, `"4.0"`, `"4.1"` and
 * `"4.2"` -> the 4.x path; a bare `"4"` is 4.0 or 4.1 by the file's layout.
 *
 * **Version 2.2**: `$PhysicalNames`; `$Nodes` (ascii `id x y z` rows, or
 * binary `(int32 id, 3xdouble)`); `$Elements` (ascii `id type ntags
 * tag1..tagN node1..nodeK` per line, binary per-block `elem_type num_elems
 * num_tags` header then flat int32 rows). The first two element tags become
 * `cell_data["gmsh:physical"]`/`cell_data["gmsh:geometrical"]`.
 *
 * **Version 4.1** restructures node/element blocks: `$Nodes` header
 * `numEntityBlocks numNodes minNodeTag maxNodeTag`, per block `entityDim
 * entityTag parametric numNodesInBlock` followed by a node-tag list then a
 * matching coordinate list (tags may be sparse/out of order, requiring a
 * tag->index remap); `$Elements` likewise groups per entity block, with rows
 * of `elementTag node1..nodeK`. `$Entities` maps each `(entityDim, entityTag)`
 * to its physical tags and to the entities bounding it — it is the **only**
 * place 4.1 records physical-group membership, so `cell_data["gmsh:physical"]`
 * (and therefore every named region) comes from there rather than from the
 * element rows the way 2.2 does. `point_data["gmsh:dim_tags"]` (an `(N,2)`
 * `(entity_dim, entity_tag)` array) and the bounding entities (@ref GmshInfo,
 * surfacing in Python as `cell_sets["gmsh:bounding_entities"]`) are
 * v4.1 (and 4.2) concepts.
 *
 * **Version 4.2** (Gmsh 5) adds the embedded entities of each entity (skipped),
 * a `$Polytopes` section for polygons and polyhedra, and data and ghost sections
 * gathered in blocks. @ref write_gmsh41 writes it when the mesh holds polygons
 * or polyhedra, which 4.1 has no place for.
 *
 * Five element types need a node-order permutation between Gmsh and
 * meshio++ (`tetra10`, `hexahedron20`, `hexahedron27`, `wedge15`,
 * `pyramid13` — see doc/formats/gmsh.md for the exact permutation arrays);
 * everything else uses natural order. The C++ type table covers a curated
 * subset up through roughly `hexahedron125`/`tetra286` — not the full
 * ~110-entry Python table — so a file referencing a higher-order type
 * outside that subset falls back to Python transparently. `field_data` maps
 * from `$PhysicalNames` as `[phys_num, phys_dim]`; `mesh.gmsh_periodic` (a
 * mesh-level attribute, not a data-dict key) is only ever populated by the
 * Python reader.
 */

// System includes
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/formats/time_series_common.hpp"
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"

namespace meshioplusplus {

/** Periodic entity (dimension, slave tag, master tag), optional affine
 * coefficients, and owning Int64 (N,2) slave/master point indices (0-based).
 * Pair ordering/duplicates survive I/O. Mesh operations do not remap this
 * format side channel; entity tags remain raw file ids.
 */
struct MESHIOPLUSPLUS_API GmshPeriodicLink {
    std::array<std::int32_t, 3> mEntityTags{};
    std::vector<double> mAffine;
    NDArray mNodePairs{DType::Int64, {0, 2}};
};

/**
 * @brief Gmsh data that has no place on a `Mesh` (the `MedInfo`/`ExodusInfo`
 *        side-channel pattern).
 *
 * A reader overload fills one, a writer overload consumes one, and the shared
 * registry passes none and refuses `$Periodic`. Python, WASM and the C API's
 * read/write-with-info paths (also Fortran/Julia/R) carry it explicitly.
 */
struct MESHIOPLUSPLUS_API GmshInfo {
    /**
     * @brief Format 4.1 `$Entities` bounding-entity tags, one entry per cell
     *        block (the tags of the entity that block belongs to).
     *
     * These are the boundary of the block's geometric entity, one dimension
     * down, and the tags are **signed** -- the sign carries the boundary's
     * orientation. That is why they cannot be a @ref Region (whose entries are
     * sorted non-negative indices) and why they need this channel at all. On
     * the Python side they surface as `cell_sets["gmsh:bounding_entities"]`.
     *
     * Empty for dimension-0 blocks (points have no boundary) and for files
     * with no `$Entities` section at all.
     */
    std::vector<std::vector<std::int32_t>> mBoundingEntities;
    /** Periodic links in file order, with node tags resolved to point rows. */
    std::vector<GmshPeriodicLink> mPeriodic;
};

/**
 * @brief Write `mesh` to `path` as a Gmsh 2.2 .msh file (ascii or binary).
 *
 * Emits `$MeshFormat` (version "2.2"), `$PhysicalNames` (from
 * `field_data`), `$Nodes`, and `$Elements` with `gmsh:physical`/
 * `gmsh:geometrical` as the first two element tags. Applies the gmsh <->
 * meshio++ node-order permutation for `tetra10`/`hexahedron20`/
 * `hexahedron27`/`wedge15`/`pyramid13`.
 *
 * @param rPath filesystem path to write
 * @param rMesh the mesh to write
 * @param binary write node/element bodies as binary (`true`, with the
 *        endianness-detection integer) or ASCII (`false`)
 * @throws WriteError if a cell block's type has no Gmsh type-code mapping
 * @note reads/writes `cell_data["gmsh:physical"]`/`cell_data["gmsh:geometrical"]`
 *       and `field_data` (as `$PhysicalNames`)
 * @note the shim attempts the info-bearing C++ path when `float_fmt == ".16e"`
 */
MESHIOPLUSPLUS_API void write_gmsh22(const std::string& rPath, const Mesh& rMesh, bool binary);

/** Write 2.2 including periodic links from the format side channel. */
MESHIOPLUSPLUS_API void write_gmsh22(const std::string& rPath, const Mesh& rMesh, bool binary,
                                     const GmshInfo& rInfo);

/**
 * @brief Write `mesh` to `path` as a Gmsh 4.1 .msh file (ascii or binary), or as a 4.2 one
 *        when it holds polygons or polyhedra.
 *
 * When the mesh carries `point_data["gmsh:dim_tags"]`, a full `$Entities`
 * section is emitted (one entity per unique `(dim, tag)` node pair, its
 * physical tag taken from the cell block living on it) and `$Nodes` is split
 * into one block per entity — which is what makes physical-group *membership*
 * survive a 4.1 round-trip. Without `gmsh:dim_tags` there is no entity
 * structure to describe, so no `$Entities` is written and `$Nodes` is a single
 * block, byte for byte as before.
 *
 * Entity bounding boxes are written as zeros (as the Python reference writer
 * does); gmsh recomputes them on load.
 *
 * @param rPath filesystem path to write
 * @param rMesh the mesh to write
 * @param binary write node/element bodies as binary (`true`) or ASCII
 *        (`false`)
 * @throws WriteError if a cell block's type has no Gmsh type-code mapping, an
 *         entity dimension is outside 0..3, or two cell blocks claim the same
 *         `(dim, entity tag)` — that entity would have no single physical tag
 * @note this overload writes no bounding entities or periodic links; use the
 *       @ref GmshInfo overload to carry them
 * @note the shim attempts the info-bearing C++ path when `float_fmt == ".16e"`
 */
MESHIOPLUSPLUS_API void write_gmsh41(const std::string& rPath, const Mesh& rMesh, bool binary);

/**
 * @brief Write a Gmsh 4.1 .msh file, including the `$Entities` bounding
 *        entities and `$Periodic` links.
 *
 * Identical to @ref write_gmsh41(const std::string&, const Mesh&, bool) except
 * that each entity's bounding-entity list is taken from
 * `rInfo.mBoundingEntities` (indexed by cell block). Entries beyond the block
 * count, and dimension-0 entities, are ignored. Periodic point rows are written
 * as this writer's sequential node tags; invalid dimensions/tags, affine
 * lengths/values and out-of-range rows throw WriteError before opening the file.
 */
MESHIOPLUSPLUS_API void write_gmsh41(const std::string& rPath, const Mesh& rMesh, bool binary,
                                     const GmshInfo& rInfo);

/**
 * @brief Read a Gmsh .msh file (versions 2.2, 4.0, 4.1 and 4.2).
 *
 * Dispatches on the `$MeshFormat` version string; parses `$PhysicalNames`,
 * `$Nodes`, `$Elements` (applying the gmsh <-> meshio++ node-order
 * permutation where needed), and, for 4.x, `$Entities`/per-entity node and
 * element blocks with node-tag->index remapping. The rows of the data sections
 * go to the node or element whose tag they name, and one without a row is NaN.
 *
 * @param rPath filesystem path to read
 * @return the read Mesh, with `cell_data["gmsh:physical"]`/
 *         `cell_data["gmsh:geometrical"]` (2.2: the first two element tags;
 *         4.0/4.1: the block's entity tag and its `$Entities` physical tag, the
 *         latter present only when the file tags any entity at all, and 0 for
 *         the untagged blocks), `point_data["gmsh:dim_tags"]` (v4.1 only),
 *         `field_data` from `$PhysicalNames`, and one `Cell` region per named
 *         physical group
 * @throws ReadError for anything not handled by the C++ path — version not
 *         2.2/4.0/4.1/4.2, `$Periodic` records,
 *         or a Gmsh element type outside the curated type-code subset — so the
 *         Python reader can take over
 * @note `$Periodic` requires the GmshInfo overload rather than being discarded.
 *       Python's native binding uses it to populate `mesh.gmsh_periodic`.
 * @note 4.0 binary unsigned-long counts may be 4 or 8 bytes; their width
 *       is inferred by validating the section structure. Byte-swapped 4.0
 *       files are refused, matching the Python reference.
 * @note this overload discards the `$Entities` bounding-entity tags; use the
 *       @ref GmshInfo overload to keep them
 */
MESHIOPLUSPLUS_API Mesh read_gmsh(const std::string& rPath, const ReadOptions& rOpts = {});

/**
 * @brief Read a Gmsh .msh file, keeping the data that has no place on a `Mesh`.
 *
 * Identical to @ref read_gmsh(const std::string&, const ReadOptions&) except
 * that `rInfo` receives the format 4.1 `$Entities` bounding-entity tags and
 * `$Periodic` links in every version, with sparse node tags resolved to
 * 0-based point rows. A section may precede `$Nodes`. Invalid counts/tags,
 * non-finite or non-16-length affine transforms, missing node references and
 * missing section terminators throw ReadError.
 *
 * @param rPath filesystem path to read
 * @param rInfo replaced on success; unchanged if the read fails
 * @param rOpts selective-read options
 * @return the read Mesh
 */
MESHIOPLUSPLUS_API Mesh read_gmsh(const std::string& rPath, GmshInfo& rInfo,
                                  const ReadOptions& rOpts = {});

/**
 * @brief Summarize a `.msh` without reading its node coordinates or connectivity.
 *
 * **Formats 4.1 and 4.2 only.** They group elements into typed blocks whose headers carry
 * the type and count, so the summary walks block headers and skips each
 * payload -- by exact byte arithmetic for binary, line counts for ascii.
 * Format 2.2 stores a type per element, so there is no cheap path to have;
 * `read_gmsh_metadata` throws for it and `registry_read_metadata` falls back to
 * a full read (reporting `mFellBackToFullRead`).
 *
 * @param rPath filesystem path to summarize
 * @return the summary; `mHasBBox` is false (reading it would defeat the point)
 * @throws ReadError for format 2.2, `$Entities`/`$Periodic`, or an unsupported
 *         element type -- exactly what `read_gmsh` rejects
 */
MESHIOPLUSPLUS_API MeshMetadata read_gmsh_metadata(const std::string& rPath,
                                                   const ReadOptions& rOpts = {});

/**
 * @brief A time series in one Gmsh `.msh` file (2.2 or 4.1, ASCII or binary): the mesh with the
 *        first step, then each later step's `$NodeData` and `$ElementData` sections.
 *
 * A step's value is its time (the data sections' real tag) and its number its position (their
 * first integer tag), which is how `read_gmsh` selects a step with `ReadOptions::mTimeStep`.
 * Every step must have the first step's points and cell blocks. The Python twin,
 * `meshioplusplus.gmsh.SeriesWriter`, writes the same sections.
 */
class MESHIOPLUSPLUS_API GmshSeriesWriter {
public:
    /// @throws WriteError when @p rPath cannot be opened.
    explicit GmshSeriesWriter(const std::string& rPath, bool Version41 = true, bool Binary = false);
    MESHIOPLUSPLUS_SERIES_WRITER_SPECIAL_MEMBERS(GmshSeriesWriter);

    /**
     * @brief Write one step (the first also writes the mesh).
     * @throws WriteError when the step's points or cells differ from the first step's, on a
     *         write failure, or on a moved-from writer.
     */
    void Write(double Time, const Mesh& rMesh);

    /// The number of steps written so far.
    std::size_t NumSteps() const noexcept;

    /// Close the file. Idempotent. @throws WriteError when no step was written.
    void Finalize();

private:
    struct Impl;
    std::unique_ptr<Impl> mpImpl;
};

}  // namespace meshioplusplus
