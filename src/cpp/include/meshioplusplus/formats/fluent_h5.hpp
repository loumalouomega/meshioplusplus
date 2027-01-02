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
 * @file formats/fluent_h5.hpp
 * @brief Ansys Fluent HDF5 case and data files (`.cas.h5`, `.msh.h5`, `.dat.h5`).
 *
 * What Fluent calls CFF (Common Fluids Format): the face list, the cell and face zones
 * and the solution of a legacy `.cas`/`.dat` pair (`ansys.hpp`) in HDF5 datasets. The
 * cells are rebuilt from their faces by the same code, so a case gives the same mesh,
 * regions and names in either form.
 * @see doc/formats/fluent_h5.md
 */

// System includes
#include <string>

// Project includes
#include "meshioplusplus/export.hpp"
#include "meshioplusplus/formats/ansys.hpp"
#include "meshioplusplus/mesh.hpp"

namespace meshioplusplus {

/**
 * @brief Read a Fluent HDF5 case and the solution of a `.dat.h5` file.
 *
 * `/meshes/1` gives the points, the faces (`faces/nodes`, `faces/c0`, `faces/c1`) and
 * the zones; every zone is a region and `cell_data["ansys:zone"]` its id. A variable of
 * `/results/1/phase-<n>/{cells,faces}` is cell data, NaN on the cells it has no value
 * for, under the name a legacy `.dat` gives it (`SV_P` is `pressure`), with
 * `phase-<n>:` before those of a phase after the first.
 *
 * @param rPath the case file
 * @param rOptions the data file: by default the `.dat.h5` beside a `.cas.h5`
 * @throws ReadError if a file cannot be opened or its datasets contradict each other
 * @note Needs a core built with HDF5; the Python reader (h5py) is the fallback.
 */
MESHIOPLUSPLUS_API Mesh read_fluent_h5(const std::string& rPath,
                                       const AnsysReadOptions& rOptions = {});

/**
 * @brief Write a mesh as a Fluent HDF5 case, and its cell data as the data file beside it.
 *
 * The cells, zones, names and types are those `write_ansys` gives a legacy case. A name
 * that ends with `.cas.h5` gets a `.dat.h5` when the mesh has cell data: each array under
 * Fluent's name for it (`pressure` is `SV_P`), or its own when Fluent has none. Any other
 * name (`.msh.h5`) holds the mesh alone.
 *
 * @param rPath the case file
 * @param rMesh the mesh
 * @throws WriteError if the mesh has no 2-D or 3-D cells, or a file cannot be written
 */
MESHIOPLUSPLUS_API void write_fluent_h5(const std::string& rPath, const Mesh& rMesh);

}  // namespace meshioplusplus
