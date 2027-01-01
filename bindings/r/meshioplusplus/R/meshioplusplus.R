## R interface to the meshio++ C library.
##
## Two facts govern the whole file, and both are documented rather than hidden:
##
##  * COLUMN-MAJOR. R matrices are column-major and the C core row-major, so an
##    R (dim x num_points) matrix is the SAME layout as the C API's row-major
##    (num_points, dim). Nothing is transposed anywhere.
##  * COPY-ONLY. R vectors are R-managed, so the C API's zero-copy borrow does
##    not survive into R without ALTREP machinery that is out of scope. EVERY
##    accessor here copies. There is deliberately no `_ptr` accessor, unlike the
##    Julia and Fortran bindings; the 0-based reader is named
##    `mio_connectivity_raw` so nobody reads it as a borrow.
##
## R also has no native 64-bit integer type, so the int64 arrays the C API
## returns (connectivity, region entries, index maps, permutations) come back as
## `double`. That is exact to 2^53 -- far beyond any mesh -- and avoids a hard
## dependency on `bit64` for a theoretical case.

# --- small helpers ------------------------------------------------------------

.mio_location <- function(location) {
  switch(location,
    point = 0L, cell = 1L, field = 2L,
    stop("`location` must be \"point\", \"cell\" or \"field\", not \"", location, "\"")
  )
}

.mio_mode <- function(mode) {
  switch(mode,
    all = 0L, any = 1L,
    stop("`mode` must be \"all\" or \"any\", not \"", mode, "\"")
  )
}

.mio_mmap <- function(mmap) {
  switch(mmap,
    auto = 0L, on = 1L, off = 2L,
    stop("`mmap` must be \"auto\", \"on\" or \"off\", not \"", mmap, "\"")
  )
}

.mio_block <- function(block) {
  block <- as.numeric(block)
  if (length(block) != 1L || is.na(block) || block < 1) {
    stop("`block` must be a single 1-based cell-block index")
  }
  block - 1  # 1-based in R, 0-based at the ABI
}

# --- introspection ------------------------------------------------------------

#' meshio++ build information
#'
#' @return `mio_version()` and `mio_mesh_backend()` return a single string;
#'   `mio_last_error()` returns the message of the most recent failed call on
#'   this thread, or `""`.
#' @export
mio_version <- function() .Call(R_mio_version)

#' @rdname mio_version
#' @export
mio_mesh_backend <- function() .Call(R_mio_mesh_backend)

#' @rdname mio_version
#' @export
mio_last_error <- function() .Call(R_mio_last_error)

#' Format support in this build
#'
#' @param format A format name, e.g. `"gmsh"`, `"vtu"`, `"med"`.
#' @return A single logical: whether the format can be read / written by the
#'   installed library. Formats backed by optional dependencies (HDF5, netCDF)
#'   exist only in builds configured with them.
#' @export
mio_format_readable <- function(format) .Call(R_mio_format_readable, as.character(format))

#' Load provider plugins
#'
#' Shared libraries that supply the OpenCASCADE, Netgen or MMG backend at run
#' time. Call before the first operation that needs the backend, then probe with
#' `mio_has_occt()` and friends.
#' @param paths Libraries and directories (searched for `meshioplusplus_plugin_*`
#'   libraries), separated by `:` (`;` on Windows).
#' @return The number of plugins that registered a provider, as an integer.
#' @export
mio_load_plugins <- function(paths) .Call(R_mio_load_plugins, as.character(paths))

#' @rdname mio_format_readable
#' @export
mio_format_writable <- function(format) .Call(R_mio_format_writable, as.character(format))

#' Guess a mesh file's format from its contents
#'
#' @param path Path to an existing, readable file.
#' @return The format name, or `""` when the leading bytes are not a confident
#'   match. Ambiguous magics are never guessed at.
#' @export
mio_sniff_format <- function(path) .Call(R_mio_sniff_format, as.character(path))

#' A ranked format detection report
#'
#' @param path Path to an existing file or directory.
#' @return A data frame with columns `format`, `confidence` (`"certain"`: a
#'   content signature matched; `"likely"`: the extension names it and its
#'   metadata reads; `"guess"`: the extension alone) and `reason`, best first;
#'   no rows when nothing matches.
#' @export
mio_detect <- function(path) {
  text <- .Call(R_mio_detect, as.character(path))
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  lines <- lines[nzchar(lines)]
  fields <- strsplit(lines, "\t", fixed = TRUE)
  data.frame(
    format = vapply(fields, `[`, "", 1),
    confidence = vapply(fields, `[`, "", 2),
    reason = vapply(fields, `[`, "", 3),
    stringsAsFactors = FALSE
  )
}

#' Cell-type metadata
#'
#' @param name A meshio cell-type name, e.g. `"triangle"`, `"tetra10"`.
#' @return `mio_cell_type_num_nodes()` gives the fixed nodes per cell, or `-1`
#'   for the variable-size types (polygon, polyhedron, VTK Lagrange) and for
#'   unknown names. `mio_cell_type_dimension()` gives the topological dimension
#'   0-3, or `-1` for an unknown name.
#' @export
mio_cell_type_num_nodes <- function(name) {
  .Call(R_mio_cell_type_num_nodes, as.character(name))
}

#' @rdname mio_cell_type_num_nodes
#' @export
mio_cell_type_dimension <- function(name) {
  .Call(R_mio_cell_type_dimension, as.character(name))
}

#' @rdname mio_read
#' @export
mio_reader_supports_options <- function(format) {
  .Call(R_mio_reader_supports_options, as.character(format))
}

# --- lifecycle ----------------------------------------------------------------

#' A meshio++ mesh handle
#'
#' `mio_mesh()` creates an empty mesh. The handle is an external pointer with a
#' registered finalizer, so it is released automatically when garbage-collected;
#' `mio_release()` frees it immediately and is idempotent.
#'
#' @param mesh A `mio_mesh` object.
#' @param x A `mio_mesh` object.
#' @param ... Ignored.
#' @return `mio_mesh()` returns a new `mio_mesh`. `mio_release()` returns
#'   `NULL` invisibly. `mio_is_open()` returns a single logical.
#'   `print.mio_mesh()` returns its argument invisibly.
#' @examples
#' m <- mio_mesh()
#' mio_is_open(m)
#' mio_release(m)
#' @export
mio_mesh <- function() .Call(R_mio_mesh_create)

#' @rdname mio_mesh
#' @export
mio_release <- function(mesh) invisible(.Call(R_mio_mesh_release, mesh))

#' @rdname mio_mesh
#' @export
mio_is_open <- function(mesh) .Call(R_mio_mesh_is_open, mesh)

#' @rdname mio_mesh
#' @export
print.mio_mesh <- function(x, ...) {
  if (!mio_is_open(x)) {
    cat("<mio_mesh: released>\n")
  } else {
    cat(sprintf(
      "<mio_mesh: %g points, %g cells in %g block(s)>\n",
      mio_num_points(x), mio_num_cells(x), mio_num_cell_blocks(x)
    ))
  }
  invisible(x)
}

# --- file I/O -----------------------------------------------------------------

#' Read a mesh file
#'
#' @param path Path to the file.
#' @param format Explicit format name, or `NULL` to infer it from the extension.
#' @param points_only Read geometry only, skipping every data array.
#' @param metadata_only Read the header/summary only.
#' @param arrays `NULL` keeps every data array; a character vector keeps only
#'   the named ones. `character(0)` means *no* arrays, which is deliberately a
#'   different request from `NULL`.
#' @param mmap One of `"auto"`, `"on"`, `"off"`.
#' @param time_step Which step of a multi-step file to materialize. `0` (the
#'   default) is the first, preserving the historical behaviour; negative counts
#'   from the end. Out of range is an error naming the available count, never a
#'   silent clamp. Honoured by formats carrying a time series (currently
#'   `exodus`); `mio_read_metadata()$time_values` reports how many there are.
#' @param lenient Downgrade "this reader cannot represent construct X" errors to
#'   a warning plus a skip -- currently `mdpa`'s `Table`, `Geometries`, `Mesh`
#'   and `Constraints` blocks. This is *not* "ignore all errors": a malformed
#'   file, a truncated block or a bad node reference still fails, because
#'   continuing past those would return a mesh that is quietly wrong. VTKHDF
#'   also honours it, skipping poly-vertex, poly-line and triangle-strip cells.
#' @param piece Keep only this piece of a partitioned file (CGNS bases, VTKHDF partitions or
#'   composite blocks): `0` is the first, negative counts from the end. `NULL`
#'   (the default) merges every piece into one mesh with one cell region per
#'   piece. Out of range is an error naming the piece count.
#' @param drop_ghosts Remove the ghost cells (halo) of a partitioned `.pvtu`,
#'   `.pvtp` or `.pvd`: every cell with a `vtkGhostType` bit set, and the points
#'   only they used. `FALSE` (the default) keeps them. Every other reader ignores
#'   it.
#' @return A `mio_mesh` object.
#' @examples
#' \dontrun{
#' m <- mio_read("bracket.msh")
#' m <- mio_read("bracket.vtu", points_only = TRUE)
#' m <- mio_read("run.exo", time_step = -1) # the last step
#' m <- mio_read("model.mdpa", lenient = TRUE) # skip unsupported blocks
#' m <- mio_read("case.vtkhdf", piece = 0) # one partition, not the merged mesh
#' m <- mio_read("case.pvtu", drop_ghosts = TRUE) # the partition of unity, no halo
#' }
#' @export
mio_read <- function(path, format = NULL, points_only = FALSE, metadata_only = FALSE,
                     arrays = NULL, mmap = "auto", time_step = 0, lenient = FALSE,
                     piece = NULL, drop_ghosts = FALSE) {
  .Call(
    R_mio_read, as.character(path), format, isTRUE(points_only),
    isTRUE(metadata_only), if (is.null(arrays)) NULL else as.character(arrays),
    .mio_mmap(mmap), as.integer(time_step), isTRUE(lenient),
    if (is.null(piece)) NULL else as.integer(piece), isTRUE(drop_ghosts)
  )
}

#' Write a mesh file
#'
#' @param mesh A `mio_mesh` object.
#' @param path Destination path.
#' @param format Explicit format name, or `NULL` to infer it from the extension.
#' @param encoding One of `default`, `ascii`, `binary`, or `raw_appended`.
#' @param codec One of `default`, `none`, `zlib`, `lz4`, `zstd`, or `lzf` (PCD only).
#' @param float_format Optional printf-style format for supported ASCII writers.
#' @param share_faces Whether to store a polyhedron face shared by two cells once
#'   (vtu and vtkhdf only).
#' @return `NULL`, invisibly.
#' @export
mio_write <- function(mesh, path, format = NULL, encoding = "default",
                      codec = "default", float_format = NULL, share_faces = FALSE) {
  encoding <- match.arg(encoding, c("default", "ascii", "binary", "raw_appended"))
  codec <- match.arg(codec, c("default", "none", "zlib", "lz4", "zstd", "lzf"))
  invisible(.Call(R_mio_write, mesh, as.character(path), format,
    as.integer(match(encoding, c("default", "ascii", "binary", "raw_appended")) - 1L),
    as.integer(match(codec, c("default", "none", "zlib", "lz4", "zstd", "lzf")) - 1L),
    float_format, isTRUE(share_faces)))
}

#' Export a coloured glTF surface
#'
#' @param mesh A `mio_mesh` object.
#' @param path Destination `.glb` or `.gltf` path.
#' @param color_by Point or cell field to colour by; `NULL` disables colouring.
#' @param cmap Colormap: `viridis`, `coolwarm`, `turbo`, `magma`, `inferno`,
#'   `plasma`, `grey` or `synthwave`, or a reversed `_r` variant of any.
#' @param component 1-based component, or `NULL` for magnitude.
#' @param vmin,vmax Optional colour range limits.
#' @param split_angle Smooth-normal split angle in degrees.
#' @param up_axis Source up axis (`auto`, `z`, `y`, `x`).
#' @param scale Source units to metres.
#' @param container `auto`, `glb`, or `gltf`.
#' @param normal_weight `angle` or `area`.
#' @param normals,fields,recenter,by_region,unlit Native export flags.
#' @param nan_color Colour for non-finite field values, as `#rrggbb`.
#' @param compression `none`, or `meshopt` for the lossless
#'   `EXT_meshopt_compression` in a build with meshoptimizer.
#' @return `NULL`, invisibly.
#' @export
mio_write_gltf <- function(mesh, path, color_by = NULL, cmap = "viridis", component = NULL,
                           vmin = NULL, vmax = NULL, split_angle = 30, up_axis = "auto",
                           scale = 1, container = "auto", normal_weight = "angle",
                           normals = TRUE, fields = TRUE, recenter = TRUE,
                           by_region = TRUE, unlit = TRUE, nan_color = "#808080",
                           compression = c("none", "meshopt")) {
  compression <- match.arg(compression)
  container <- match.arg(container, c("auto", "glb", "gltf"))
  up_axis <- match.arg(up_axis, c("auto", "z", "y", "x"))
  normal_weight <- match.arg(normal_weight, c("angle", "area"))
  options <- list(
    as.integer(match(container, c("auto", "glb", "gltf")) - 1L),
    as.integer(match(up_axis, c("auto", "z", "y", "x")) - 1L),
    as.integer(match(normal_weight, c("angle", "area")) - 1L),
    normals, fields, recenter, by_region, unlit,
    if (is.null(component)) 1L else as.integer(component), !is.null(component),
    !is.null(vmin), !is.null(vmax), as.double(split_angle), as.double(scale),
    if (is.null(vmin)) 0 else as.double(vmin), if (is.null(vmax)) 0 else as.double(vmax),
    color_by, as.character(cmap), as.character(nan_color),
    match(compression, c("none", "meshopt")) - 1
  )
  invisible(.Call(R_mio_write_gltf, mesh, as.character(path), options))
}

#' Convert a mesh file without materializing it
#'
#' Reads `in_path` and immediately writes `out_path`, the CLI's `convert` verb.
#'
#' @param in_path,out_path Source and destination paths.
#' @param in_format,out_format Explicit format names, or `NULL` to infer them.
#' @return `NULL`, invisibly.
#' @export
mio_convert <- function(in_path, out_path, in_format = NULL, out_format = NULL) {
  invisible(.Call(
    R_mio_convert, as.character(in_path), in_format,
    as.character(out_path), out_format
  ))
}

#' Named MED meshes
#'
#' Enumerate or read named MED meshes, or write several meshes to one file.
#' Ordinary named nodal and element profiles expand with NaN fill.
#' @param path MED file path.
#' @param name A mesh name.
#' @param time_step Zero-based step index; negative counts from the end.
#' @param lenient Skip unsupported field constructs.
#' @param meshes Nonempty list of mesh handles.
#' @param names Unique, nonempty names, one per mesh.
#' @param version MED version string, default "4.1.0".
#' @return Names, an owning mesh handle, or invisibly NULL for writes.
#' @export
mio_med_mesh_names <- function(path) {
  .Call(R_mio_med_mesh_names, as.character(path))
}

#' @rdname mio_med_mesh_names
#' @export
mio_med_read_named <- function(path, name, time_step = 0L, lenient = FALSE) {
  .Call(R_mio_med_read_named, as.character(path), as.character(name),
        as.integer(time_step), as.logical(lenient))
}

#' Read an OpenFOAM Lagrangian particle cloud.
#' @export
mio_openfoam_read_cloud <- function(path, cloud, time_step = 0L, lenient = FALSE) {
  .Call(R_mio_openfoam_read_cloud, as.character(path), as.character(cloud),
        as.integer(time_step), as.logical(lenient))
}

#' @rdname mio_med_mesh_names
#' @export
mio_med_write_multi <- function(path, meshes, names, version = "4.1.0") {
  invisible(.Call(R_mio_med_write_multi, as.character(path), meshes,
                  as.character(names), as.character(version)))
}

#' Run a settings.json operation pipeline
#'
#' Runs a whole settings pipeline -- read `Input.Path`, apply `Operations` in
#' order, write `Output.Path` -- described by a `settings.json` document
#' (PascalCase ops and keys; see `doc/pipeline.md`). `mio_pipeline_has_json()` is `TRUE`
#' in every library since v24.
#'
#' @param settings_path Path of the `settings.json` to run.
#' @return `NULL`, invisibly.
#' @export
mio_pipeline_run_file <- function(settings_path) {
  invisible(.Call(R_mio_pipeline_run_file, as.character(settings_path)))
}

#' @rdname mio_pipeline_run_file
#' @param json_text The settings document as JSON text.
#' @export
mio_pipeline_run_json <- function(json_text) {
  invisible(.Call(R_mio_pipeline_run_json, as.character(json_text)))
}

#' @rdname mio_pipeline_run_file
#' @export
mio_pipeline_has_json <- function() {
  .Call(R_mio_pipeline_has_json)
}

#' Summarize a mesh file without loading its arrays
#'
#' @param path Path to the file.
#' @param format Explicit format name, or `NULL` to infer it.
#' @return A named list with `num_points`, `point_dim`, `num_cells`,
#'   `num_cell_blocks`, the per-block vectors `cell_block_types`,
#'   `cell_block_num_cells`, `cell_block_nodes_per_cell`,
#'   `cell_block_is_ragged`, the three data-name vectors, `bbox` (a 3x2 matrix,
#'   or `NULL` -- absent is the normal case for a native summary, since
#'   computing it would mean decoding the coordinates), `fell_back`
#'   (`TRUE` when the whole file had to be read because the format has no
#'   header-only path), `time_values` (the file's recorded time-series
#'   values; length 0 for a format with no time concept -- this is the count
#'   `mio_read(time_step = ...)` may name), and `regions` (a list of
#'   `name`/`kind`/`dim`/`tag`/`num_entries` -- the `mio_regions()` shape minus
#'   the entries themselves; empty on a native metadata path, since none of
#'   those formats currently map regions).
#' @export
mio_read_metadata <- function(path, format = NULL) {
  .Call(R_mio_read_metadata, as.character(path), format)
}

# --- inspecting ---------------------------------------------------------------

#' Mesh size and cell-block structure
#'
#' @param mesh A `mio_mesh` object.
#' @param block A **1-based** cell-block index.
#' @return `mio_num_points()`, `mio_point_dim()`, `mio_num_cells()` and
#'   `mio_num_cell_blocks()` return a single number. `mio_cell_block_info()`
#'   returns a list with `num_cells`, `nodes_per_cell` and `is_ragged`.
#'   `mio_cell_block_type()` returns the meshio type name;
#'   `mio_cell_block_types()` returns one per block.
#' @export
mio_num_points <- function(mesh) .Call(R_mio_num_points, mesh)

#' @rdname mio_num_points
#' @export
mio_point_dim <- function(mesh) .Call(R_mio_point_dim, mesh)

#' @rdname mio_num_points
#' @export
mio_num_cell_blocks <- function(mesh) .Call(R_mio_num_cell_blocks, mesh)

#' @rdname mio_num_points
#' @export
mio_num_cells <- function(mesh) {
  # The C API has no single total-cell accessor (a documented gap), so this is
  # summed over the blocks.
  n <- mio_num_cell_blocks(mesh)
  if (n < 1) {
    return(0)
  }
  sum(vapply(seq_len(n), function(i) mio_cell_block_info(mesh, i)$num_cells, numeric(1)))
}

#' @rdname mio_num_points
#' @export
mio_cell_block_info <- function(mesh, block) {
  .Call(R_mio_cell_block_info, mesh, .mio_block(block))
}

#' @rdname mio_num_points
#' @export
mio_cell_block_type <- function(mesh, block) {
  .Call(R_mio_cell_block_type, mesh, .mio_block(block))
}

#' @rdname mio_num_points
#' @export
mio_cell_block_types <- function(mesh) {
  n <- mio_num_cell_blocks(mesh)
  if (n < 1) {
    return(character(0))
  }
  vapply(seq_len(n), function(i) mio_cell_block_type(mesh, i), character(1))
}

#' Point coordinates and cell connectivity
#'
#' `mio_points()` returns a `dim x num_points` matrix. Because R matrices are
#' column-major and the C core is row-major, that is the *same layout* as the C
#' API's `(num_points, dim)` -- nothing is transposed.
#'
#' `mio_connectivity()` returns **1-based** node indices;
#' `mio_connectivity_raw()` returns the ABI's own **0-based** ones. Both copy:
#' unlike the Julia and Fortran bindings, R has no zero-copy borrow, so there is
#' deliberately no `_ptr` accessor to imply one.
#'
#' Values arrive as `double` because R has no native 64-bit integer type; that
#' is exact to 2^53.
#'
#' @param mesh A `mio_mesh` object.
#' @param block A **1-based** cell-block index.
#' @return A numeric matrix: `dim x num_points` for `mio_points()`,
#'   `nodes_per_cell x num_cells` for the connectivity accessors.
#' @export
mio_points <- function(mesh) .Call(R_mio_points, mesh)

#' @rdname mio_points
#' @export
mio_connectivity <- function(mesh, block = 1) {
  .Call(R_mio_connectivity, mesh, .mio_block(block))
}

#' @rdname mio_points
#' @export
mio_connectivity_raw <- function(mesh, block = 1) {
  .Call(R_mio_connectivity_raw, mesh, .mio_block(block))
}

#' Ragged (polygon and polyhedron) cell blocks
#'
#' A ragged block holds cells of varying size, so it has no rectangular
#' connectivity matrix and `mio_connectivity()` raises for it. The C ABI carries
#' these as flat CSR arrays, but R has lists, so that is what these return --
#' the same reasoning that gives Fortran a CSR triple (no ragged array type) and
#' Julia nested vectors. Node indices are **1-based**, like every other copying
#' accessor here.
#'
#' `mio_polygon_block()` handles 1-level ragged blocks (jagged polygons): one
#' numeric vector per cell. `mio_polyhedron_block()` handles 2-level ones: one
#' list of faces per cell, each face a numeric vector of node indices. Use
#' `mio_cell_block_info()$is_polyhedron` to tell them apart; each accessor
#' raises by name if handed the other kind.
#'
#' Faces *should* be wound so their right-hand normal points out of the cell,
#' but meshio++ does not require it -- the geometric kernels repair an
#' inconsistent winding rather than rejecting it.
#'
#' @param mesh A `mio_mesh` object.
#' @param block A **1-based** cell-block index.
#' @param cell_type A meshio type name, e.g. `"polygon"` or `"polyhedron"`.
#' @param rows A list of numeric vectors, one per cell (1-based node indices).
#' @param cells A list of cells, each a list of numeric face vectors.
#' @return `mio_polygon_block()` a list of numeric vectors;
#'   `mio_polyhedron_block()` a list of lists of numeric vectors. The setters
#'   return the mesh invisibly.
#' @export
mio_polygon_block <- function(mesh, block = 1) {
  .Call(R_mio_polygon_block, mesh, .mio_block(block))
}

#' @rdname mio_polygon_block
#' @export
mio_polyhedron_block <- function(mesh, block = 1) {
  .Call(R_mio_polyhedron_block, mesh, .mio_block(block))
}

#' @rdname mio_polygon_block
#' @export
mio_add_polygon_block <- function(mesh, cell_type, rows) {
  .Call(R_mio_add_polygon_block, mesh, as.character(cell_type), rows)
  invisible(mesh)
}

#' @rdname mio_polygon_block
#' @export
mio_add_polyhedron_block <- function(mesh, cell_type, cells) {
  .Call(R_mio_add_polyhedron_block, mesh, as.character(cell_type), cells)
  invisible(mesh)
}

#' Named data arrays
#'
#' A data array shaped `(rows, components...)` in the C API comes back with the
#' dimensions reversed, so a scalar per-point field is a plain vector and a
#' 3-component vector field is a `3 x num_points` matrix -- the same memory,
#' read column-major. The dtype it was stored as is attached as a `"dtype"`
#' attribute; the values themselves are always `double`.
#'
#' @param mesh A `mio_mesh` object.
#' @param name The array name.
#' @param block A **1-based** cell-block index.
#' @return The `*_names()` functions return a character vector in ascending
#'   lexicographic order (identical on every mesh backend).
#'   `mio_cell_data_num_blocks()` returns a single number. The accessors return
#'   a numeric vector or array.
#' @export
mio_point_data_names <- function(mesh) .Call(R_mio_point_data_names, mesh)

#' @rdname mio_point_data_names
#' @export
mio_cell_data_names <- function(mesh) .Call(R_mio_cell_data_names, mesh)

#' @rdname mio_point_data_names
#' @export
mio_field_data_names <- function(mesh) .Call(R_mio_field_data_names, mesh)

#' @rdname mio_point_data_names
#' @export
mio_cell_data_num_blocks <- function(mesh, name) {
  .Call(R_mio_cell_data_num_blocks, mesh, as.character(name))
}

#' @rdname mio_point_data_names
#' @export
mio_point_data <- function(mesh, name) .Call(R_mio_point_data, mesh, as.character(name))

#' @rdname mio_point_data_names
#' @export
mio_cell_data <- function(mesh, name, block = 1) {
  .Call(R_mio_cell_data, mesh, as.character(name), .mio_block(block))
}

#' @rdname mio_point_data_names
#' @export
mio_field_data <- function(mesh, name) .Call(R_mio_field_data, mesh, as.character(name))

# --- building -----------------------------------------------------------------

#' Build a mesh from raw arrays
#'
#' All of these **copy** the caller's memory, so the R objects can be reclaimed
#' as soon as the call returns.
#'
#' `mio_set_points()` takes a `dim x num_points` matrix and
#' `mio_add_cell_block()` a `nodes_per_cell x num_cells` matrix of **1-based**
#' node indices; the shift to the core's 0-based indexing happens in the copy.
#'
#' `mio_append_cell_data()` must be called once per cell block, in block order,
#' after the blocks have been added.
#'
#' @param mesh A `mio_mesh` object.
#' @param points A `dim x num_points` numeric matrix.
#' @param cell_type A meshio cell-type name, e.g. `"tetra"`.
#' @param conn A `nodes_per_cell x num_cells` matrix of 1-based node indices.
#' @param name The array name.
#' @param data A numeric vector or array shaped `(components..., rows)`.
#' @return `NULL`, invisibly.
#' @examples
#' m <- mio_mesh()
#' mio_set_points(m, matrix(c(0, 0, 0, 1, 0, 0, 0, 1, 0), nrow = 3))
#' mio_add_cell_block(m, "triangle", matrix(c(1, 2, 3), nrow = 3))
#' mio_num_cells(m)
#' mio_release(m)
#' @export
mio_set_points <- function(mesh, points) {
  invisible(.Call(R_mio_set_points, mesh, as.matrix(points)))
}

#' @rdname mio_set_points
#' @export
mio_add_cell_block <- function(mesh, cell_type, conn) {
  invisible(.Call(R_mio_add_cell_block, mesh, as.character(cell_type), as.matrix(conn)))
}

#' @rdname mio_set_points
#' @export
mio_add_point_data <- function(mesh, name, data) {
  invisible(.Call(R_mio_add_point_data, mesh, as.character(name), data))
}

#' @rdname mio_set_points
#' @export
mio_append_cell_data <- function(mesh, name, data) {
  invisible(.Call(R_mio_append_cell_data, mesh, as.character(name), data))
}

#' @rdname mio_set_points
#' @export
mio_add_field_data <- function(mesh, name, data) {
  invisible(.Call(R_mio_add_field_data, mesh, as.character(name), data))
}

#' Exchange arrays with Apache Arrow
#'
#' `mio_to_nanoarrow()` gives arrays of a mesh as a nanoarrow array, which the
#' arrow, polars and duckdb packages take, through the Arrow C Data Interface:
#' the values are not copied, and stay valid after the mesh is released.
#' `mio_from_nanoarrow()` attaches one to a mesh, copying its values. Both need
#' the nanoarrow package.
#'
#' Node ids are 0-based in Arrow arrays, as they are everywhere outside R.
#'
#' @param mesh A mesh.
#' @param location `"point"` or `"cell"` for data arrays, `"points"` for the
#'   coordinates, `"cells"` for the connectivity of a cell block.
#' @param name The data array, or `NULL` for all of them as one struct array
#'   (a data frame).
#' @param block The 1-based cell block, for `"cell"` and `"cells"`.
#' @param array Anything `nanoarrow::as_nanoarrow_array()` takes: numbers or
#'   fixed-size lists of them, without missing values. Cell data go to the next
#'   cell block that has none, as with `mio_append_cell_data()`.
#' @return `mio_to_nanoarrow()`: a `nanoarrow_array`. `mio_from_nanoarrow()`:
#'   `NULL`, invisibly.
#' @examples
#' if (requireNamespace("nanoarrow", quietly = TRUE)) {
#'   m <- mio_mesh()
#'   mio_set_points(m, matrix(c(0, 0, 0, 1, 0, 0, 0, 1, 0), nrow = 3))
#'   mio_from_nanoarrow(m, "point", "T", c(1, 2, 3))
#'   as.data.frame(mio_to_nanoarrow(m))
#'   mio_release(m)
#' }
#' @export
mio_to_nanoarrow <- function(mesh, location = c("point", "cell", "points", "cells"),
                             name = NULL, block = 1) {
  location <- match.arg(location)
  mio_need_nanoarrow()
  schema <- nanoarrow::nanoarrow_allocate_schema()
  array <- nanoarrow::nanoarrow_allocate_array()
  .Call(R_mio_to_nanoarrow, mesh, location, name, block, schema, array)
  nanoarrow::nanoarrow_array_set_schema(array, schema)
  array
}

#' @rdname mio_to_nanoarrow
#' @export
mio_from_nanoarrow <- function(mesh, location = c("point", "cell"), name = NULL, array) {
  location <- match.arg(location)
  mio_need_nanoarrow()
  array <- nanoarrow::as_nanoarrow_array(array)
  # The import releases what it is given: hand it references of its own.
  own_schema <- nanoarrow::nanoarrow_allocate_schema()
  own_array <- nanoarrow::nanoarrow_allocate_array()
  nanoarrow::nanoarrow_pointer_export(nanoarrow::infer_nanoarrow_schema(array), own_schema)
  nanoarrow::nanoarrow_pointer_export(array, own_array)
  invisible(.Call(R_mio_from_nanoarrow, mesh, location, name, own_schema, own_array))
}

mio_need_nanoarrow <- function() {
  if (!requireNamespace("nanoarrow", quietly = TRUE)) {
    stop("this needs the nanoarrow package: install.packages(\"nanoarrow\")", call. = FALSE)
  }
}

# --- named regions ------------------------------------------------------------

#' Named regions
#'
#' A region is a named group of mesh entities: a Gmsh physical group, an Exodus
#' block or node/side set, an Abaqus `*NSET`/`*ELSET`/`*SURFACE`, a MED family,
#' a Kratos SubModelPart.
#'
#' Entries are **1-based** here, with one exception: for a `"side"` region the
#' second row is a *facet ordinal within the cell type*, not a mesh index, so it
#' is passed through unshifted. Cell indices are **global and block-major**
#' (block 1's cells first, then block 2's).
#'
#' @param mesh A `mio_mesh` object.
#' @param name The region name.
#' @param kind One of `"point"`, `"cell"`, `"side"`.
#' @param entries A numeric vector of indices, or a `stride x n` matrix
#'   (`stride` is 2 for `"side"`, 1 otherwise).
#' @param dim Topological dimension, or `-1` when unspecified.
#' @param tag Format-native integer id, or `-1` when there is none.
#' @return `mio_regions()` returns a list of lists with `name`, `kind`, `dim`,
#'   `tag` and an `entries` matrix. `mio_add_region()` returns `NULL`
#'   invisibly.
#' @export
mio_regions <- function(mesh) .Call(R_mio_regions, mesh)

#' @rdname mio_regions
#' @export
mio_add_region <- function(mesh, name, kind, entries, dim = -1L, tag = -1L) {
  invisible(.Call(
    R_mio_add_region, mesh, as.character(name), as.character(kind),
    entries, as.integer(dim), as.numeric(tag)
  ))
}

#' Edit named regions
#'
#' `mio_edit_regions()` applies one edit to a copy of the mesh (points, cells
#' and data are untouched): `"union"`, `"intersection"` and `"difference"` take
#' two or more `inputs` of one kind and add a region named `output`;
#' `"rename"` moves one region to `output`; `"retag"` sets its `tag` and/or
#' `dim`; `"delete"` removes the inputs. Each input name must match exactly one
#' region -- pin `kind` (`"point"`, `"cell"`, `"side"`) when a name is shared.
#' `mio_remove_region()` removes the `index`-th region (1-based, `mio_regions()`
#' order) in place. See `doc/regions.md`.
#'
#' `mio_match_periodic_nodes()` pairs each node of the `slave` region with the
#' `master` node the affine `matrix` (a 4x4, `M %*% c(p, 1)`) maps it onto,
#' within `atol`; node ids are 1-based. See `doc/periodic.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param op The edit: `"union"`, `"intersection"`, `"difference"`,
#'   `"rename"`, `"retag"` or `"delete"`.
#' @param inputs Character vector of region names.
#' @param output The result's name.
#' @param kind Pin the inputs' kind; `NULL` matches any.
#' @param dim,tag The result's dimension and tag; `NULL` inherits.
#' @param keep_inputs Set operations: keep the input regions.
#' @param index 1-based region index.
#' @param slave,master Region names.
#' @param matrix A 4x4 affine matrix mapping a slave node onto its master.
#' @param translate A 3-vector translation, used when `matrix` is `NULL`.
#' @param atol Match tolerance (positive).
#' @param require_complete Fail when a slave node has no master.
#' @return `mio_edit_regions()` returns the edited copy;
#'   `mio_remove_region()` returns `NULL` invisibly;
#'   `mio_match_periodic_nodes()` returns a list of `slave`, `master`,
#'   `unmatched`, `num_fixed` and `max_residual`.
#' @export
mio_edit_regions <- function(mesh, op, inputs, output = "", kind = NULL, dim = NULL,
                             tag = NULL, keep_inputs = TRUE) {
  .Call(
    R_mio_edit_regions, mesh, as.character(op), as.character(inputs),
    as.character(output), if (is.null(kind)) NULL else as.character(kind),
    if (is.null(dim)) NULL else as.numeric(dim),
    if (is.null(tag)) NULL else as.numeric(tag), isTRUE(keep_inputs)
  )
}

#' @rdname mio_edit_regions
#' @export
mio_remove_region <- function(mesh, index) {
  invisible(.Call(R_mio_remove_region, mesh, as.numeric(index)))
}

#' @rdname mio_edit_regions
#' @export
mio_match_periodic_nodes <- function(mesh, slave, master, matrix = NULL, translate = NULL,
                                     atol = 1e-8, require_complete = TRUE) {
  if (is.null(matrix)) {
    matrix <- diag(4)
    if (!is.null(translate)) matrix[1:3, 4] <- as.numeric(translate)
  }
  .Call(
    R_mio_match_periodic_nodes, mesh, as.character(slave), as.character(master),
    matrix, as.numeric(atol), isTRUE(require_complete)
  )
}

#' The metric toolbox: intersect, normalise, clamp and grade metric fields
#'
#' Intersects the metric fields `arrays` (point data, 6 components in 3-D or
#' 3 in 2-D), normalises to `target_vertices`, clamps every size to
#' `[hmin, hmax]` and grades, into point data `output`. See `doc/metric.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param arrays The metric fields' names.
#' @param output The result's name.
#' @param target_vertices The vertex count to normalise to (0: skip).
#' @param norm The L^p norm (at least 1; 0: infinity).
#' @param hmin,hmax The size range (0: that side open).
#' @param gradation The largest size growth per unit length (> 1; 0: skip).
#' @return A list of `mesh`, `complexity_before`, `complexity_after` and
#'   `num_graded`.
#' @export
mio_prepare_metric <- function(mesh, arrays, output = "metric", target_vertices = 0,
                               norm = 2, hmin = 0, hmax = 0, gradation = 0) {
  .Call(
    R_mio_prepare_metric, mesh, as.character(arrays), as.character(output),
    as.numeric(target_vertices), as.numeric(norm), as.numeric(hmin), as.numeric(hmax),
    as.numeric(gradation)
  )
}

#' Size a mesh from a field's recovered Hessian
#'
#' Recover the Hessian of a point field patch by patch and turn it into the
#' anisotropic metric that spends `target_vertices` where the interpolation
#' error is, ready for `adapt`. See `doc/error_metric.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param array The one-component point field.
#' @param target_vertices The vertex count to aim at.
#' @param norm The L^p norm of the error (at least 1); 0 is infinity.
#' @param hmin The smallest size asked; 0 open.
#' @param hmax The largest; 0 is the mesh's diagonal.
#' @param gradation The largest growth per unit length (> 1); 0 skips.
#' @param output The metric's point-data name.
#' @param overwrite Replace an existing array of that name.
#' @return A list of `mesh`, `complexity`, `max_anisotropy`, `num_graded` and
#'   `num_unrecovered`.
#' @export
mio_error_metric <- function(mesh, array, target_vertices, norm = 2, hmin = 0,
                             hmax = 0, gradation = 0, output = "metric",
                             overwrite = FALSE) {
  .Call(
    R_mio_error_metric, mesh, as.character(array), as.numeric(target_vertices),
    as.numeric(norm), as.numeric(hmin), as.numeric(hmax), as.numeric(gradation),
    as.character(output), isTRUE(overwrite)
  )
}

#' Prove that curved cells are valid everywhere
#'
#' Bound the Jacobian determinant of every cell of orders 1 to 4 by its
#' Bernstein coefficients, splitting the cell until its sign is proved, and
#' attach the cell data `curved:bound`, `curved:sampled`, `curved:scaled` and
#' `curved:status`. See `doc/untangle_curved.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param attach Attach the four `curved:*` cell data.
#' @param tighten Close the gap between the two bounds of valid cells to a
#'   hundredth, instead of stopping at the proof.
#' @param max_parts Parts a cell may be split into before it is left
#'   undecided.
#' @return A list of `mesh`, `num_checked`, `num_valid`, `num_invalid`,
#'   `num_undecided`, `num_skipped`, `worst_cell`, `min_bound`, `min_sampled`,
#'   `min_scaled` and `warnings`.
#' @export
mio_check_curved_jacobian <- function(mesh, attach = TRUE, tighten = FALSE,
                                      max_parts = 4096) {
  res <- .Call(
    R_mio_check_curved_jacobian, mesh, isTRUE(attach), isTRUE(tighten),
    as.numeric(max_parts)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Untangle curved cells until they are proved valid
#'
#' Move the nodes on the edges and faces and inside curved cells, then the
#' inner corners, by a moving log barrier until every cell's Jacobian
#' determinant is proved positive. See `doc/untangle_curved.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param fix_boundary Keep the points on the mesh's boundary.
#' @param frozen More points to keep: one entry per point, nonzero keeps it.
#' @param move_corners Move inner corners too, once the other nodes have
#'   settled.
#' @param target The least Bernstein coefficient to reach, as a part of the
#'   straight cell's determinant; in [0, 1).
#' @param max_iterations Sweeps at most for each of the two rounds.
#' @param rings Rings of cells around one short of the target whose nodes
#'   move.
#' @return A list of `mesh`, `num_checked`, `num_skipped`,
#'   `num_invalid_before`, `num_invalid_after`, `num_moved`, `iterations`,
#'   `min_scaled_before`, `min_scaled_after`, `max_displacement` and
#'   `warnings`.
#' @export
mio_untangle_curved <- function(mesh, fix_boundary = TRUE, frozen = NULL,
                                move_corners = TRUE, target = 0.1,
                                max_iterations = 100, rings = 1) {
  res <- .Call(
    R_mio_untangle_curved, mesh, isTRUE(fix_boundary), frozen,
    isTRUE(move_corners), as.numeric(target), as.numeric(max_iterations),
    as.numeric(rings)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Sweep a surface or a curve along a curved rail
#'
#' Carry a profile of triangles and quads (or of lines) along a rail in frames
#' that do not twist, into wedges and hexahedra (or quads). See
#' `doc/sweep_path.md`.
#'
#' @param mesh The profile: a `mio_mesh` of triangles and quads, or of lines.
#' @param rail A `mio_mesh` with one chain of line cells, or a `3 x n` matrix,
#'   one point per column.
#' @param smooth_rail Run the cubic spline through the rail's points instead
#'   of the polyline.
#' @param subdivisions Levels added inside every rail segment.
#' @param scale_start The profile's scale at the rail's start.
#' @param scale_end The profile's scale at the rail's end.
#' @param twist The profile's turn about the rail from start to end, in
#'   degrees.
#' @param closed Join the rail's end to its start.
#' @param cap_ends Close the ends of a swept closed loop of lines with
#'   triangles.
#' @param up The direction the profile's x axis starts out nearest to; zero
#'   picks an axis.
#' @param in_place The profile already stands at the rail's first point.
#' @param allow_folded Return folded cells, counted, instead of refusing them.
#' @param record_layers Attach `sweep_path:layer` cell data.
#' @param max_cells Refuse more profile cells times layers; 0 or less has no
#'   limit.
#' @return A list of `mesh`, `num_layers`, `num_cells`, `num_hexahedra`,
#'   `num_wedges`, `num_quads`, `num_cap_triangles`, `num_flipped`,
#'   `num_folded`, `length`, `holonomy`, `min_scaled_jacobian` and `warnings`.
#' @export
mio_sweep_path <- function(mesh, rail, smooth_rail = FALSE, subdivisions = 0,
                           scale_start = 1, scale_end = 1, twist = 0, closed =
                           FALSE, cap_ends = TRUE, up = c(0, 0, 0), in_place =
                           FALSE, allow_folded = FALSE, record_layers = FALSE,
                           max_cells = 20000000) {
  res <- .Call(
    R_mio_sweep_path, mesh, rail, isTRUE(smooth_rail), as.numeric(subdivisions),
    as.numeric(scale_start), as.numeric(scale_end), as.numeric(twist),
    isTRUE(closed), isTRUE(cap_ends), as.numeric(up), isTRUE(in_place),
    isTRUE(allow_folded), isTRUE(record_layers), as.numeric(max_cells)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Join matching sections into a volume
#'
#' Join two or more sections of the same connectivity, node by node, into
#' wedges and hexahedra (or quads from curves). See `doc/sweep_path.md`.
#'
#' @param sections A list of two or more `mio_mesh` objects with the same
#'   cells.
#' @param subdivisions_per_span Layers between two consecutive sections.
#' @param interpolation The curve through each node's places: "linear",
#'   "catmull-rom" or "bspline".
#' @param closed Join the last section to the first.
#' @param cap_ends Close the ends of a swept closed loop of lines with
#'   triangles.
#' @param allow_folded Return folded cells, counted, instead of refusing them.
#' @param record_layers Attach `loft:layer` cell data.
#' @param max_cells Refuse more section cells times layers; 0 or less has no
#'   limit.
#' @return A list of `mesh`, `num_layers`, `num_cells`, `num_hexahedra`,
#'   `num_wedges`, `num_quads`, `num_cap_triangles`, `num_flipped`,
#'   `num_folded`, `length`, `min_scaled_jacobian` and `warnings`.
#' @export
mio_loft <- function(sections, subdivisions_per_span = 4, interpolation =
                     "catmull-rom", closed = FALSE, cap_ends = TRUE,
                     allow_folded = FALSE, record_layers = FALSE, max_cells =
                     20000000) {
  res <- .Call(
    R_mio_loft, sections, as.numeric(subdivisions_per_span),
    as.character(interpolation), isTRUE(closed), isTRUE(cap_ends),
    isTRUE(allow_folded), isTRUE(record_layers), as.numeric(max_cells)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Fill a sweepable solid with hexahedra and wedges
#'
#' Sweep the cells of the source cap to the target cap inside a skin whose
#' wall is layers of quads. See `doc/sweep_hex.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param source The cell region of the source cap.
#' @param target The cell region of the target cap; empty when the target is
#'   open.
#' @param wall The cell region of the wall; empty takes every other surface
#'   cell.
#' @param copy_target Put the source's cells on the target even where its own
#'   match.
#' @param untangle Move the inner points when a cell comes out with a corner
#'   that is not positive.
#' @param record_layers Attach `sweep_hex:layer` cell data.
#' @param max_cells Refuse more cells than this; 0 or less has no limit.
#' @return A list of `mesh`, `num_layers`, `num_loops`, `num_hexahedra`,
#'   `num_wedges`, `num_new_points`, `num_inverted_placed`, `num_inverted`,
#'   `min_scaled_jacobian`, `target_copied` and `warnings`.
#' @export
mio_sweep_hex <- function(mesh, source = "source", target = "target", wall = "",
                          copy_target = FALSE, untangle = TRUE, record_layers =
                          FALSE, max_cells = 20000000) {
  res <- .Call(
    R_mio_sweep_hex, mesh, as.character(source), as.character(target),
    as.character(wall), isTRUE(copy_target), isTRUE(untangle),
    isTRUE(record_layers), as.numeric(max_cells)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Mend the connectivity of a quad surface
#'
#' Remove doublets and flat boundary corners and lower the irregular points of
#' a quad surface by local moves, with creases, borders and regions held. See
#' `doc/clean_quads.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param doublets Merge pairs of quads that share two edges.
#' @param flat_corners Fold away quads with a flat boundary corner.
#' @param valence Collapse, open and swap to lower the valence defect.
#' @param feature_angle The dihedral angle, in degrees, above which an edge is
#'   a crease.
#' @param flat_corner_angle A boundary corner of at least this many degrees is
#'   flat.
#' @param min_quality The least corner scaled Jacobian a move may leave, or
#'   the worst there before; in [0, 1).
#' @param max_iterations Passes at most.
#' @return A list of `mesh`, `num_doublets`, `num_flat_corners`,
#'   `num_collapsed`, `num_opened`, `num_swapped`, `num_doublets_left`,
#'   `num_irregular_before`, `num_irregular_after`, `defect_before`,
#'   `defect_after`, `iterations`, `min_quality_before`, `min_quality_after`
#'   and `warnings`.
#' @export
mio_clean_quads <- function(mesh, doublets = TRUE, flat_corners = TRUE, valence
                            = TRUE, feature_angle = 30, flat_corner_angle = 165,
                            min_quality = 0.2, max_iterations = 20) {
  res <- .Call(
    R_mio_clean_quads, mesh, isTRUE(doublets), isTRUE(flat_corners),
    isTRUE(valence), as.numeric(feature_angle), as.numeric(flat_corner_angle),
    as.numeric(min_quality), as.numeric(max_iterations)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Insert a sheet of hexahedra under a skin
#'
#' Double the points of the skin of a set of hexahedra, shrink the set away
#' from it and fill the gap with one hexahedron per face, then optimise around
#' the sheet. See `doc/pillow_hex.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param region A cell or side region to pillow; empty for the whole skin.
#' @param thickness The sheet's thickness over the shortest edge at a point;
#'   in (0, 0.5).
#' @param iterations Rounds of optimisation; 0 leaves the points where they
#'   were put.
#' @param rings Edges from the sheet the optimisation reaches.
#' @param hold_interfaces Keep the points between cells of different cell
#'   regions or blocks.
#' @param record_layer Attach `pillow:layer` cell data.
#' @return A list of `mesh`, `num_pillows`, `num_new_points`, `num_added`,
#'   `num_multi_face_before`, `num_multi_face_after`,
#'   `min_scaled_jacobian_before`, `min_scaled_jacobian_after` and `warnings`.
#' @export
mio_pillow_hex <- function(mesh, region = "", thickness = 0.3, iterations = 3,
                           rings = 4, hold_interfaces = TRUE, record_layer =
                           FALSE) {
  res <- .Call(
    R_mio_pillow_hex, mesh, as.character(region), as.numeric(thickness),
    as.numeric(iterations), as.numeric(rings), isTRUE(hold_interfaces),
    isTRUE(record_layer)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Vortex criteria and wall shear stress
#'
#' Compute Q, lambda2, Delta, enstrophy, normalized helicity and the wall
#' shear stress of a velocity field from one gradient per cell, into
#' `vortex:*` arrays. See `doc/vortex_criteria.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param velocity The 2- or 3-component point field.
#' @param criteria Of q, lambda2, delta, enstrophy, helicity, wall_shear, all;
#'   none is every one but wall_shear.
#' @param method "green-gauss" or "least-squares".
#' @param location Where the criteria go: "cell" or "point".
#' @param viscosity The dynamic viscosity of the wall shear.
#' @param wall_regions The side regions that are walls; none is every outer
#'   facet.
#' @param wall_facets Also return the walls as cells, with their own stress.
#' @param overwrite Replace existing vortex:* arrays.
#' @return A list of `mesh`, `num_skipped`, `num_fallback`, `num_wall_facets`,
#'   `num_wall_skipped`, `wall_area` and `wall_force`.
#' @export
mio_vortex_criteria <- function(mesh, velocity, criteria = character(),
                                method = "green-gauss", location = "cell",
                                viscosity = 1, wall_regions = character(),
                                wall_facets = FALSE, overwrite = FALSE) {
  .Call(
    R_mio_vortex_criteria, mesh, as.character(velocity), as.character(criteria),
    as.character(method), as.character(location), as.numeric(viscosity),
    as.character(wall_regions), isTRUE(wall_facets), isTRUE(overwrite)
  )
}

#' Critical points and separatrices of a vector field
#'
#' Find the zeroes of a vector field, classify each by the eigenvalues of its
#' Jacobian and trace the separatrices of the saddles, as a mesh of vertices
#' and lines. See `doc/vector_field_topology.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param array The 2- or 3-component point field.
#' @param tolerance The relative residual Newton stops at.
#' @param max_iterations Newton steps at most.
#' @param merge_tolerance Zeroes closer than this share of the diagonal are
#'   one.
#' @param center_tolerance The growth of a center, as a share of its rotation.
#' @param offset Where lines start off a saddle, as a share of the diagonal.
#' @param max_length The longest line, in diagonals.
#' @param max_steps Steps per line; 0 is 20000.
#' @param separatrices Trace the separatrices of the saddles.
#' @return A list of `mesh`, `num_attracting_nodes`, `num_repelling_nodes`,
#'   `num_attracting_foci`, `num_repelling_foci`, `num_saddles`,
#'   `num_centers`, `num_degenerate`, `num_separatrices`, `num_connected` and
#'   `num_skipped`.
#' @export
mio_vector_field_topology <- function(mesh, array, tolerance = 1e-10,
                                      max_iterations = 50, merge_tolerance = 1e-6,
                                      center_tolerance = 0.01, offset = 0.001,
                                      max_length = 2, max_steps = 0,
                                      separatrices = TRUE) {
  .Call(
    R_mio_vector_field_topology, mesh, as.character(array), as.numeric(tolerance),
    as.numeric(max_iterations), as.numeric(merge_tolerance),
    as.numeric(center_tolerance), as.numeric(offset), as.numeric(max_length),
    as.numeric(max_steps), isTRUE(separatrices)
  )
}

#' Helmholtz-Hodge decomposition
#'
#' Split a vector field on triangles or tetrahedra into a gradient, a curl and
#' a harmonic part, orthogonal to each other, with the potential and the
#' stream function. See `doc/dec_operators.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param array The vector field, or an edge form.
#' @param location "point", "cell", or "field" for one value per edge.
#' @param star "cotan", "circumcentric" or "barycentric".
#' @param tolerance The relative residual iterative solves stop at.
#' @param overwrite Replace existing output arrays.
#' @return A list of `mesh`, `energy`, `energy_exact`, `energy_coexact`,
#'   `energy_harmonic`, `num_edges` and `num_clamped`.
#' @export
mio_helmholtz_hodge <- function(mesh, array, location = "point", star = "cotan",
                                tolerance = 1e-13, overwrite = FALSE) {
  .Call(
    R_mio_helmholtz_hodge, mesh, as.character(array), as.character(location),
    as.character(star), as.numeric(tolerance), isTRUE(overwrite)
  )
}

#' Proper orthogonal decomposition of a sequence
#'
#' The mass-orthonormal modes that hold the most energy of a field over time,
#' out of core. See `doc/modal_decomposition.md`.
#'
#' @param seq An open `mio_sequence`.
#' @param field The numeric array to decompose.
#' @param location "point" or "cell".
#' @param num_modes Modes to return at most.
#' @param method "auto", "snapshots" or "randomized".
#' @param oversampling Extra directions of the randomized sketch.
#' @param power_iterations Passes that refine the sketch.
#' @param seed Seed of the sketch.
#' @param max_snapshots The most steps held in memory at once.
#' @param subtract_mean Decompose the fluctuation about the mean.
#' @param mass_weighted Weigh by the lumped mass.
#' @return A list of `mesh`, `num_steps`, `num_modes`, `num_reads`,
#'   `total_energy`, `captured_energy` and `randomized`.
#' @export
mio_sequence_pod <- function(seq, field, location = "point", num_modes = 10,
                             method = "auto", oversampling = 10, power_iterations = 1,
                             seed = 0, max_snapshots = 64, subtract_mean = TRUE,
                             mass_weighted = TRUE) {
  .Call(
    R_mio_sequence_pod, seq, as.character(field), as.character(location),
    as.numeric(num_modes), as.character(method), as.numeric(oversampling),
    as.numeric(power_iterations), as.numeric(seed), as.numeric(max_snapshots),
    isTRUE(subtract_mean), isTRUE(mass_weighted)
  )
}

#' Dynamic mode decomposition of a sequence
#'
#' The modes of a field over time that grow, decay or oscillate at one rate
#' each, with their rates, frequencies and amplitudes. See
#' `doc/modal_decomposition.md`.
#'
#' @param seq An open `mio_sequence`.
#' @param field The numeric array to decompose.
#' @param location "point" or "cell".
#' @param rank The rank of the linear map; 0 is every direction above
#'   `tolerance`.
#' @param tolerance The smallest singular value kept, over the largest.
#' @param delays Consecutive steps stacked into one state.
#' @param sparsity 0 keeps every mode, towards 1 fewer.
#' @param time_step The spacing of the steps; 0 takes it from their times.
#' @param method "auto", "snapshots" or "randomized".
#' @param oversampling Extra directions of the randomized sketch.
#' @param power_iterations Passes that refine the sketch.
#' @param seed Seed of the sketch.
#' @param max_snapshots The most steps held in memory at once.
#' @param max_directions The largest subspace when `rank` is 0.
#' @param subtract_mean Fit the fluctuation about the mean.
#' @param mass_weighted Weigh by the lumped mass.
#' @return A list of `mesh`, `num_steps`, `rank`, `num_modes`, `num_reads`,
#'   `time_step` and `residual`.
#' @export
mio_sequence_dmd <- function(seq, field, location = "point", rank = 0,
                             tolerance = 1e-10, delays = 1, sparsity = 0,
                             time_step = 0, method = "auto", oversampling = 10,
                             power_iterations = 1, seed = 0, max_snapshots = 64,
                             max_directions = 64, subtract_mean = FALSE,
                             mass_weighted = TRUE) {
  .Call(
    R_mio_sequence_dmd, seq, as.character(field), as.character(location),
    as.numeric(rank), as.numeric(tolerance), as.numeric(delays), as.numeric(sparsity),
    as.numeric(time_step), as.character(method), as.numeric(oversampling),
    as.numeric(power_iterations), as.numeric(seed), as.numeric(max_snapshots),
    as.numeric(max_directions), isTRUE(subtract_mean), isTRUE(mass_weighted)
  )
}

#' Mortar matrices between two non-matching surfaces
#'
#' The mortar matrices that carry a point field from the surface of `master`
#' to the non-matching one of `slave`: `d` (slave x master points), `m` (slave
#' x slave) and, with the dual basis, the projection `p = m^-1 d`. See
#' `doc/mortar_interface.md`.
#'
#' @param slave,master The two `mio_mesh`es.
#' @param slave_region The slave surface's side or cell region; empty is all
#'   of it.
#' @param master_region The same for the master.
#' @param basis "dual" or "standard".
#' @param max_gap The greatest distance between the surfaces; 0 is a tenth of
#'   the mean edge.
#' @param normal_angle The greatest angle between facets, in degrees.
#' @param order The degree of the quadrature; 0 picks it.
#' @param return_quadrature Also return the quadrature points.
#' @return A list of `d`, `m`, `p`, `quadrature`, `num_slave_facets`,
#'   `num_master_facets`, `num_pairs`, `num_quadrature`, `num_partial`,
#'   `num_uncovered`, `num_lumped`, `slave_area`, `master_area`,
#'   `overlap_area`, `gap` and `max_gap` (each matrix as `mio_mesh_operator`
#'   returns it).
#' @export
mio_mortar_interface <- function(slave, master, slave_region = "", master_region = "",
                                 basis = "dual", max_gap = 0, normal_angle = 45,
                                 order = 0, return_quadrature = FALSE) {
  .Call(
    R_mio_mortar_interface, slave, master, as.character(slave_region),
    as.character(master_region), as.character(basis), as.numeric(max_gap),
    as.numeric(normal_angle), as.numeric(order), isTRUE(return_quadrature)
  )
}

#' Exterior derivatives and Hodge stars of a mesh
#'
#' The discrete exterior calculus of a mesh of triangles or tetrahedra. See
#' `doc/dec_operators.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param star The Hodge star: "cotan", "circumcentric" or "barycentric".
#' @param positive Raise star entries that are not positive.
#' @return A list of `edges` and `faces` (one row of 0-based points each, as the
#'   matrices' indices), the incidence matrices `d0`, `d1` and `d2` (each as
#'   `mio_mesh_operator` returns it), the diagonals `star0` to `star3`, `dim`,
#'   `num_clamped` and `num_degenerate`.
#' @export
mio_dec_operators <- function(mesh, star = "cotan", positive = FALSE) {
  .Call(R_mio_dec_operators, mesh, as.character(star), isTRUE(positive))
}

#' Untangle inverted tetrahedra and hexahedra
#'
#' Move nodes until every tetrahedron and hexahedron corner has a positive
#' signed volume (Escobar et al.'s untangling functional), keeping the
#' connectivity. See `doc/untangle.md`.
#'
#' @param mesh A `mio_mesh` with tetrahedra, hexahedra, wedges or pyramids.
#' @param fix_boundary Keep the boundary nodes fixed.
#' @param rings Edge rings around the inverted cells whose nodes may move.
#' @param smooth Untangle and smooth the whole mesh.
#' @param max_sweeps Sweeps at most.
#' @return A list of `mesh`, `num_inverted_before`, `num_inverted_after`,
#'   `min_quality_before`, `min_quality_after`, `sweeps`,
#'   `num_quadratic_checked` and `num_quadratic_invalid` (quadratic cells are
#'   checked, not moved).
#' @export
mio_untangle <- function(mesh, fix_boundary = TRUE, rings = 2, smooth = FALSE,
                         max_sweeps = 100) {
  .Call(
    R_mio_untangle, mesh, isTRUE(fix_boundary), as.numeric(rings), isTRUE(smooth),
    as.numeric(max_sweeps)
  )
}

#' Boundary-driven mesh morphing
#'
#' The constrained points (the boundary unless `fix_boundary = FALSE`, and the
#' nonzero entries of point data `constrained_array`) move by point data
#' `array`; every other point moves by its harmonic extension with
#' Jacobian-based stiffening. A result with inverted cells is an error unless
#' `allow_inverted = TRUE`. See `doc/morph.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param array Point data: the displacement.
#' @param fix_boundary Constrain the boundary points.
#' @param constrained_array Point data whose nonzero entries constrain too.
#' @param stiffening The stiffening exponent (0: plain Laplace).
#' @param steps Increments the displacement is applied in.
#' @param allow_inverted Return a mesh with inverted cells instead of failing.
#' @return A list of `mesh`, `num_constrained`, `num_free`, `num_inverted`,
#'   `max_displacement` and `converged`.
#' @export
mio_morph <- function(mesh, array, fix_boundary = TRUE, constrained_array = NULL,
                      stiffening = 1, steps = 1, allow_inverted = FALSE) {
  .Call(
    R_mio_morph, mesh, as.character(array), isTRUE(fix_boundary),
    if (is.null(constrained_array)) NULL else as.character(constrained_array),
    as.numeric(stiffening), as.numeric(steps), isTRUE(allow_inverted)
  )
}

#' Laplace-Beltrami eigenmodes of a triangle surface
#'
#' The lowest eigenpairs of the cotangent Laplacian against the lumped mass:
#' the mesh carries point data `laplacian:modes` (n x num_modes,
#' M-orthonormal) and field data `laplacian:eigenvalues` (ascending). See
#' `doc/eigenmodes.md`.
#'
#' @param mesh A `mio_mesh` of triangles.
#' @param num_modes Eigenpairs wanted, the smallest.
#' @param tolerance The relative residual every pair must reach.
#' @param max_iterations Block iterations at most; 0 takes 300.
#' @param intrinsic_delaunay Solve on the intrinsic Delaunay triangulation of
#'   the surface (see `mio_intrinsic_delaunay`).
#' @return A list of `mesh`, `iterations`, `max_residual` and `converged`.
#' @export
mio_laplacian_eigenmodes <- function(mesh, num_modes = 10, tolerance = 1e-8,
                                     max_iterations = 0, intrinsic_delaunay = FALSE) {
  .Call(
    R_mio_laplacian_eigenmodes, mesh, as.numeric(num_modes), as.numeric(tolerance),
    as.numeric(max_iterations), isTRUE(intrinsic_delaunay)
  )
}

#' @export
mio_mesh_operator <- function(mesh, kind = "laplacian", intrinsic_delaunay = FALSE) {
  kinds <- c(laplacian = 0L, mass_lumped = 1L, mass_consistent = 2L, gradient = 3L)
  if (!is.character(kind) || length(kind) != 1L || !(kind %in% names(kinds))) {
    stop("mio_mesh_operator: unknown kind '", kind, "'")
  }
  .Call(R_mio_mesh_operator, mesh, kinds[[kind]], isTRUE(intrinsic_delaunay))
}

#' Intrinsic Delaunay Laplacian of a triangle surface
#'
#' The cotangent Laplacian and lumped mass over the intrinsic Delaunay
#' triangulation of a triangle surface: edges are flipped in the metric of their
#' lengths alone, so every interior edge gets a non-negative weight and no point
#' moves. See `doc/intrinsic_delaunay.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param max_flips The flip cap; 0 picks one.
#' @return A list of `laplacian` and `mass` (each as `mio_mesh_operator`
#'   returns it), `num_flips`, `num_interior_edges`, `num_boundary_edges`,
#'   `num_fixed_edges`, `num_negative_before`, `num_negative_after`,
#'   `min_cotan_weight_before`, `min_cotan_weight_after`, `num_degenerate` and
#'   `converged`.
#' @export
mio_intrinsic_delaunay <- function(mesh, max_flips = 0) {
  .Call(R_mio_intrinsic_delaunay, mesh, as.numeric(max_flips))
}

#' @export
mio_smooth_field <- function(mesh, array, output = "", length = 0.0,
                             tolerance = 1e-12, max_iterations = 0) {
  .Call(
    R_mio_smooth_field, mesh, as.character(array), as.character(output),
    as.numeric(length), as.numeric(tolerance), as.numeric(max_iterations)
  )
}

#' @export
mio_streamlines <- function(mesh, array, seeds = 40, direction = "both",
                            integrator = "rk4", max_length = 0.5, step = 0.0,
                            max_steps = 0, tolerance = 1e-6) {
  dirs <- c(both = 0L, forward = 1L, backward = 2L)
  ints <- c(rk4 = 0L, rk45 = 1L)
  .Call(
    R_mio_streamlines, mesh, as.character(array), as.numeric(seeds),
    dirs[[direction]], ints[[integrator]], as.numeric(max_length),
    as.numeric(step), as.numeric(max_steps), as.numeric(tolerance)
  )
}

#' @export
mio_transfer_operator <- function(coarse, fine, mode = "auto", transpose = FALSE,
                                  tolerance = 1e-12, fallback_nearest = FALSE) {
  modes <- c(auto = 0L, nested = 1L, barycentric = 2L)
  .Call(
    R_mio_transfer_operator, coarse, fine, modes[[mode]], as.logical(transpose),
    as.numeric(tolerance), as.logical(fallback_nearest)
  )
}

#' @export
mio_attach_fvm_quality <- function(mesh) {
  .Call(R_mio_attach_fvm_quality, mesh)
}

#' Rigid registration by iterative closest points
#'
#' The rotation and translation laying `source`'s points onto `target` (its
#' surface when it has surface cells, else its points), as a 4 x 4 matrix to
#' apply with `mio_transform()`. See `doc/registration.md`.
#'
#' @param source,target `mio_mesh` objects.
#' @param method `"point_to_point"` or `"point_to_plane"` (a point-cloud
#'   target then needs `normals` point data, see `mio_estimate_normals()`).
#' @param max_iterations The iteration cap.
#' @param tolerance Stop below this rotation (radians) and relative motion.
#' @param max_distance Drop pairs farther apart than this; 0 keeps all.
#' @param initial A starting 4 x 4 matrix, `NULL` for the identity, or
#'   `"auto"`: the best of the 24 principal-frame candidates (roadmap 7.3.1).
#' @param symmetric_check With `initial = "auto"`, warn on a symmetric part.
#' @param source_region,target_region Cell regions restricting the pairs
#'   (roadmap 7.3.3); `""` for all.
#' @param adaptive_trim Drop pairs beyond this multiple of the median pair
#'   distance at each iteration; 0 keeps them.
#' @return A list of `matrix`, `initial_rms`, `rms`, `iterations`,
#'   `num_pairs`, `converged`, `num_rejected`, `chosen_candidate` (0-based,
#'   -1 without `"auto"`), `candidate_rms` and `warnings`.
#' @export
mio_register_rigid <- function(source, target, method = "point_to_point",
                               max_iterations = 50, tolerance = 1e-10,
                               max_distance = 0, initial = NULL, symmetric_check = FALSE,
                               source_region = "", target_region = "", adaptive_trim = 0) {
  mode <- "matrix"
  if (is.character(initial)) {
    mode <- initial
    initial <- NULL
  }
  res <- .Call(
    R_mio_register_rigid, source, target, as.character(method),
    as.numeric(max_iterations), as.numeric(tolerance), as.numeric(max_distance),
    if (is.null(initial)) NULL else as.numeric(initial), as.character(mode),
    as.logical(symmetric_check), as.character(source_region), as.character(target_region),
    as.numeric(adaptive_trim)
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Landmark registration
#'
#' The rigid motion laying picked points onto their targets: the weighted
#' Horn solve in closed form (roadmap 7.3.2). See `doc/registration.md`.
#'
#' @param source,target `n x 3` matrices of picked points, `n >= 3`, the
#'   sources not collinear.
#' @param weights `NULL`, or `n` non-negative weights.
#' @return A list of `matrix` (4 x 4), `residuals` and `rms`.
#' @export
mio_register_landmarks <- function(source, target, weights = NULL) {
  .Call(R_mio_register_landmarks, as.matrix(source), as.matrix(target),
        if (is.null(weights)) NULL else as.numeric(weights))
}

#' Symmetry plane of a mesh
#'
#' Each principal plane through the centroid (and an optional seed) is
#' mirrored, registered back by ICP and read off the reflection-motion
#' product (roadmap 7.3.6). See `doc/registration.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param seed `NULL`, or `list(origin, normal)`.
#' @param tolerance A sample within this of the surface counts as symmetric;
#'   0 takes 0.005 of the diagonal.
#' @param min_share Refuse a plane below this share.
#' @param max_samples The samples of the fine fit.
#' @return A list of `origin`, `normal`, `rms`, `share`, `tolerance` and
#'   `chosen_candidate`.
#' @export
mio_find_symmetry_plane <- function(mesh, seed = NULL, tolerance = 0, min_share = 0.9,
                                    max_samples = 4000) {
  .Call(R_mio_find_symmetry_plane, mesh,
        if (is.null(seed)) NULL else as.numeric(seed[[1]]),
        if (is.null(seed)) NULL else as.numeric(seed[[2]]),
        as.numeric(tolerance), as.numeric(min_share), as.numeric(max_samples))
}

#' Pose a scan from itself alone
#'
#' On its largest flat face, or a cylindrical part on the end of its axis,
#' from an area-weighted histogram of its facet normals (roadmap 7.3.5). See
#' `doc/registration.md`.
#'
#' @param mesh A `mio_mesh` with surface cells.
#' @param angle_tolerance Degrees within which a normal agrees, in (0, 45).
#' @param subdivisions The Gauss-sphere icosahedron's splits (0 to 5).
#' @param region A voting cell region; `""` for all.
#' @param rotate_vector_data Rotate vector and tensor point data too.
#' @return A list of `mesh`, `matrix`, `mode` (`"face"` or `"axis"`),
#'   `primary`, `secondary`, `share`, `face_share`, `axis_share` and
#'   `opening_area`.
#' @export
mio_auto_align <- function(mesh, angle_tolerance = 10, subdivisions = 3, region = "",
                           rotate_vector_data = FALSE) {
  .Call(R_mio_auto_align, mesh, as.numeric(angle_tolerance), as.numeric(subdivisions),
        as.character(region), as.logical(rotate_vector_data))
}

#' Normals of a point cloud by local plane fits
#'
#' A plane is fitted to each point and its `k` nearest neighbours; the result
#' is `normals` point data, oriented `"consistent"` (a spanning tree over the
#' neighbour graph, then each piece outward), `"viewpoint"` (towards
#' `viewpoint`) or `"none"`. A point whose neighbourhood spans no plane gets
#' `NaN`. See `doc/point_normals.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param k Neighbours per fit (at least 2).
#' @param orientation `"consistent"`, `"viewpoint"` or `"none"`.
#' @param viewpoint The point normals face, with `orientation = "viewpoint"`.
#' @param record_variation Also attach `normals:variation`.
#' @return A list of `mesh`, `num_degenerate` and `num_components`.
#' @export
mio_estimate_normals <- function(mesh, k = 16, orientation = "consistent",
                                 viewpoint = c(0, 0, 0), record_variation = FALSE) {
  .Call(
    R_mio_estimate_normals, mesh, as.numeric(k), as.character(orientation),
    as.numeric(viewpoint), isTRUE(record_variation)
  )
}

#' A triangle surface through an oriented point cloud
#'
#' The zero level set of the signed distance to the samples' tangent planes
#' (Hoppe et al. 1992), cut by marching tetrahedra on a band of lattice cells
#' about the samples; `k = 1` is Hoppe's field exactly, larger `k` blends that
#' many planes. A lattice node whose projection onto its nearest sample's
#' plane lies farther than `max_distance` from that sample is undefined, which
#' keeps an open scan open. `method = "screened_poisson"` closes the surface
#' instead (Kazhdan and Hoppe 2013), and `"ball_pivoting"` joins the samples
#' themselves (Bernardini et al. 1999). See `doc/reconstruct_surface.md`.
#'
#' @param mesh A `mio_mesh` (its points; cells are ignored).
#' @param normals The normals' point data; estimated when absent unless
#'   `estimate_normals = FALSE`.
#' @param k Tangent planes blended per lattice node (at least 1).
#' @param cell_size The lattice cell size; 0 for `resolution`, or the sample
#'   spacing.
#' @param resolution Cells along the longest axis when `cell_size` is 0.
#' @param max_distance The trim distance; 0 for twice the larger of the
#'   spacing and the cell size.
#' @param estimate_normals Estimate missing normals (16 neighbours, consistent
#'   orientation).
#' @param normals_k Neighbours per normal fit, when estimated.
#' @param max_cells The most lattice cells the band, or leaves the octree, may
#'   hold.
#' @param method `"tangent_plane"`, `"screened_poisson"` or `"ball_pivoting"`.
#' @param depth `"screened_poisson"`: the octree's finest level, 4 to 20.
#' @param point_weight `"screened_poisson"`: the samples' own weight; 0 is the
#'   unscreened method.
#' @param samples_per_node `"screened_poisson"`: samples a leaf holds before it
#'   splits.
#' @param radii `"ball_pivoting"`: the balls' radii; 1.5, 3 and 6 spacings when
#'   `NULL`.
#' @return A list of `mesh`, `num_samples`, `spacing`, `cell_size`,
#'   `max_distance`, `num_lattice_points`, `num_undefined`, `num_triangles`,
#'   `num_components`, `estimated_normals`, `depth`, `num_leaves`, `iso_value`,
#'   `num_unused` and `largest_radius`.
#' @export
mio_reconstruct_surface <- function(mesh, normals = "normals", k = 8, cell_size = 0,
                                    resolution = 0, max_distance = 0,
                                    estimate_normals = TRUE, normals_k = 16,
                                    max_cells = 2e7, method = "tangent_plane",
                                    depth = 8, point_weight = 4, samples_per_node = 1.5,
                                    radii = NULL) {
  .Call(
    R_mio_reconstruct_surface, mesh, as.character(normals), as.numeric(k),
    as.numeric(cell_size), as.numeric(resolution), as.numeric(max_distance),
    isTRUE(estimate_normals), as.numeric(normals_k), as.numeric(max_cells),
    as.character(method), as.numeric(depth), as.numeric(point_weight),
    as.numeric(samples_per_node), as.numeric(radii)
  )
}

#' Convex hull of a mesh's points
#'
#' The mesh's cells are ignored. In 3-D the hull is a closed `triangle` surface
#' wound outward; in 2-D (the x, y coordinates) a counter-clockwise `line`
#' loop. Only the extreme points are vertices, each with `hull:point_id` (its
#' 0-based input point). See `doc/hull.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param dimension 2, 3, or 0 to decide from the points.
#' @return A list of `mesh`, `dimension`, `num_vertices`, `num_facets`, `area`
#'   (enclosed in 2-D, surface in 3-D), `volume` and `perimeter`.
#' @export
mio_convex_hull <- function(mesh, dimension = 0L) {
  .Call(R_mio_convex_hull, mesh, as.integer(dimension))
}

#' Delaunay triangulation of a mesh's points in the x, y plane
#'
#' Every point is kept (with its z and point data) under one counter-clockwise
#' `triangle` block; a point coinciding in x, y with an earlier one is in no
#' triangle. See `doc/hull.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param max_size Add points until no edge is longer than this; 0 does not.
#' @param min_angle Add points until no angle is under this many degrees (up to
#'   60); 0 does not.
#' @param alpha Keep only the triangles of at most this circumradius; 0 keeps all.
#' @param constraints Keep the mesh's `line` cells as edges.
#' @param max_points The most points the refinement may add.
#' @return A list of `mesh`, `num_triangles`, `num_duplicates`, `num_boundary`,
#'   `num_trimmed`, `num_unused`, `num_constraint_edges`, `num_added`,
#'   `num_forced`, `num_unresolved`, `least_angle` and `longest_edge`.
#' @export
mio_delaunay_2d <- function(mesh, max_size = 0, min_angle = 0, alpha = 0,
                            constraints = FALSE, max_points = 1e6) {
  .Call(
    R_mio_delaunay_2d, mesh, as.numeric(max_size), as.numeric(min_angle),
    as.numeric(alpha), isTRUE(constraints), as.numeric(max_points)
  )
}

#' Delaunay tetrahedra of a point set
#'
#' Every point is kept (with its point data) under one `tetra` block covering the
#' convex hull. See `doc/hull.md`.
#'
#' @param mesh a `mio_mesh` external pointer; its cells are ignored.
#' @param alpha keep only the tetrahedra of at most this circumradius; 0 keeps all.
#' @return a named list with `mesh`, `num_tetrahedra`, `num_duplicates`,
#'   `num_trimmed`, `num_unused`, `num_hull_facets`, `num_boundary_facets`,
#'   `num_open_edges`, `num_non_manifold_edges` and `volume`.
#' @export
mio_delaunay_3d <- function(mesh, alpha = 0) {
  .Call(R_mio_delaunay_3d, mesh, as.numeric(alpha))
}

#' Cylindrical or spherical components about an axis
#'
#' The points stay put; their coordinates are recorded as point data
#' (`coords:cylindrical` = `(r, theta, z)`, `coords:spherical` =
#' `(r, theta, phi)`), and each named vector or tensor array (point or cell
#' data) is rewritten in the local basis of its point, or back to Cartesian with
#' `inverse = TRUE`. See `doc/coordinates.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param system `"cylindrical"` or `"spherical"`.
#' @param axis,origin,reference The axis direction, a point on it, and the
#'   direction of angle 0.
#' @param arrays Names of vector or tensor arrays to rewrite.
#' @param inverse Read the arrays as local components.
#' @param record_coordinates Attach the coordinates as point data.
#' @return A list of `mesh`, `num_arrays` and `num_singular`.
#' @export
mio_convert_coordinates <- function(mesh, system = "cylindrical", axis = c(0, 0, 1),
                                    origin = c(0, 0, 0), reference = c(1, 0, 0),
                                    arrays = character(0), inverse = FALSE,
                                    record_coordinates = TRUE) {
  .Call(
    R_mio_convert_coordinates, mesh, as.character(system), as.numeric(axis),
    as.numeric(origin), as.numeric(reference), as.character(arrays), isTRUE(inverse),
    isTRUE(record_coordinates)
  )
}

#' Geodesic distance on a triangle surface
#'
#' The distance along the surface from the source points to every point, by the
#' heat method: a short heat flow from the sources, its normalised gradient and
#' a Poisson solve. The mesh's triangle blocks are the surface; a volume, quad,
#' polygon or higher-order cell is refused. A point in no triangle, or in a
#' piece with no source, gets `NaN`. See `doc/geodesic.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param sources 1-based source point ids.
#' @param source_region A region whose points are sources too, or `NULL`.
#' @param time_factor The heat time is `time_factor * h^2`, `h` the mean edge.
#' @param tolerance Relative tolerance of both solves.
#' @param max_iterations Iteration cap of each solve; 0 picks one.
#' @param intrinsic_delaunay Solve on the intrinsic Delaunay triangulation of
#'   the surface, for needle triangles (see `mio_intrinsic_delaunay`).
#' @return A list of `mesh` (with point data `geodesic:distance`),
#'   `num_sources`, `num_unreached`, `max_distance`, `time_step` and
#'   `converged`.
#' @export
mio_geodesic_distance <- function(mesh, sources = integer(0), source_region = NULL,
                                  time_factor = 1, tolerance = 1e-10, max_iterations = 0,
                                  intrinsic_delaunay = FALSE) {
  .Call(
    R_mio_geodesic_distance, mesh, as.numeric(sources),
    if (is.null(source_region)) NULL else as.character(source_region),
    as.numeric(time_factor), as.numeric(tolerance), as.numeric(max_iterations),
    isTRUE(intrinsic_delaunay)
  )
}

#' A UV atlas of a triangle surface
#'
#' Cuts the surface into charts, flattens each without flipping a triangle
#' (least-squares conformal maps, else mean-value coordinates; or, with
#' `method = "slim"`, scalable locally injective mappings) and packs them
#' into the unit square. The result is split at the seams: point data
#' `parameterize:parent_point` names each point's input point (0-based) and
#' cell data `parameterize:chart` each triangle's chart. The mesh's triangle
#' blocks are the surface; a volume, quad, polygon or higher-order cell is
#' refused. See `doc/parameterize.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param padding The gap between charts, a fraction of the square root of the
#'   surface's area.
#' @param max_depth How many times a piece that does not flatten may be halved.
#' @param max_stretch A chart whose L2 stretch exceeds this is halved again.
#' @param method `"lscm"`, or `"slim"`: less stretch, fewer charts, never a flip.
#' @param slim_iterations The steps of `"slim"` a chart, at least 1.
#' @param pack_method `"shelf"`, or `"skyline"` for a fuller square.
#' @return A list of `mesh` (with point data `uv`), `num_charts`,
#'   `num_flipped`, `stretch`, `packing_efficiency`, `num_seam_points` and
#'   `distortion`.
#' @export
mio_parameterize <- function(mesh, padding = 0.02, max_depth = 8, max_stretch = 2,
                             method = "lscm", slim_iterations = 20, pack_method = "shelf") {
  .Call(
    R_mio_parameterize, mesh, as.numeric(padding), as.numeric(max_depth),
    as.numeric(max_stretch), as.character(method), as.numeric(slim_iterations),
    as.character(pack_method)
  )
}

#' As-rigid-as-possible deformation
#'
#' Moves some points and lets the rest follow by turning rather than by shearing
#' (Sorkine and Alexa 2007; Chao et al. 2010), so a bent bar keeps its section.
#' With a volume cell in the mesh its tetrahedra take part, otherwise its
#' triangles. See `doc/deform_arap.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param handle_points The points to move, 1-based.
#' @param handle_positions Where to: a matrix of three columns, a row per point.
#' @param handle_array Point data of displacements: every point whose row is
#'   finite is moved by it, a row with a NaN leaves its point free.
#' @param fixed_region A point or cell region whose points stay.
#' @param fixed_points Points that stay, 1-based.
#' @param max_iterations Steps to take at most.
#' @param tolerance Stop once no point moves by more than this times the
#'   bounding box's diagonal in one step.
#' @param spokes_and_rims Triangles: the consistent energy; `FALSE` takes the
#'   2007 paper's.
#' @return A list of `mesh`, `num_nodes_moved`, `max_displacement`,
#'   `num_inverted`, `num_handles`, `num_fixed`, `num_free`, `iterations`,
#'   `energy` and `converged`.
#' @export
mio_deform_arap <- function(mesh, handle_points = integer(0),
                            handle_positions = matrix(0, 0, 3), handle_array = NULL,
                            fixed_region = NULL, fixed_points = integer(0),
                            max_iterations = 25, tolerance = 1e-5, spokes_and_rims = TRUE) {
  .Call(
    R_mio_deform_arap, mesh, as.numeric(handle_points), as.matrix(handle_positions),
    if (is.null(handle_array)) NULL else as.character(handle_array),
    if (is.null(fixed_region)) NULL else as.character(fixed_region),
    as.numeric(fixed_points), as.numeric(max_iterations), as.numeric(tolerance),
    isTRUE(spokes_and_rims)
  )
}

#' Deformation by a cage
#'
#' Carries a mesh of any kind along from a closed triangle cage to its deformed
#' twin, by mean value coordinates (Ju et al. 2005) or Green coordinates (Lipman
#' et al. 2008). See `doc/deform_cage.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param cage A `mio_mesh`: a closed surface of triangles about `mesh`.
#' @param cage_deformed The cage moved: the same points and triangles.
#' @param coordinates `"mean_value"` (everywhere, exact for an affine map) or
#'   `"green"` (inside the cage, turning shapes instead of shearing them).
#' @return A list of `mesh`, `num_nodes_moved`, `max_displacement`,
#'   `num_inverted` and `num_outside`.
#' @export
mio_deform_cage <- function(mesh, cage, cage_deformed, coordinates = "mean_value") {
  .Call(R_mio_deform_cage, mesh, cage, cage_deformed, as.character(coordinates))
}

#' Mesh graphs in compressed-sparse-row form
#'
#' `mio_adjacency()` returns the mesh's graph as **1-based** `indptr` and
#' `indices` (the neighbours of vertex `i` are
#' `indices[indptr[i]:(indptr[i + 1] - 1)]`, ascending, each undirected edge
#' stored both ways). `kind` is `"node"` (nodes joined by a cell edge),
#' `"clique"` (nodes sharing a cell: the FEM sparsity pattern) or `"cell"`
#' (cells sharing a facet, numbered block-major). `mio_write_graph()` writes
#' that graph as a METIS (`"metis"`, `.graph`) or Scotch (`"scotch"`, `.grf`)
#' graph file; `format = NULL` infers it from the extension. See
#' `doc/adjacency.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param kind `"node"`, `"clique"` or `"cell"`.
#' @param path The graph file to write.
#' @param format `"metis"`, `"scotch"` or `NULL` (from the extension).
#' @return `mio_adjacency()` returns a list of `indptr` and `indices`;
#'   `mio_write_graph()` returns a list of `num_vertices`, `num_edges` and
#'   `max_degree`.
#' @export
mio_adjacency <- function(mesh, kind = "node") {
  .Call(R_mio_adjacency, mesh, as.character(kind))
}

#' A mesh's graph and its coarsenings
#'
#' The graph of `mesh` and `num_levels` coarsenings of it, as a multiscale graph
#' network reads them. See `doc/proximity_graphs.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param num_levels How many coarsenings.
#' @param coarsening `"bistride"` (every other breadth-first level of each
#'   component), `"decimate"` (triangle meshes) or `"agglomerate"` (groups of
#'   cells).
#' @param kind `"node"` or `"cell"`; `NULL` for the one the coarsening needs.
#' @param ratio The share of its triangles or cells a level keeps;
#'   `"bistride"` does not read it.
#' @param edge_features Compute the edges' displacements and lengths.
#' @param world_radius Also join the finest level's nodes closer than this that
#'   share no edge; 0 for none.
#' @return A list of `levels` (the finest first), `world_edge_index` and
#'   `world_edge_features`. Each level is a list, `NULL` where an array is
#'   absent: `points` (`d x n`), `edge_index` (`e x 2`, **1-based**, both
#'   directions), `edge_features` (`(d + 1) x e`), `ids` (the nodes the next level
#'   keeps), and `indptr`, `indices` and `weights`: the interpolation from the
#'   next level, whose row `i` is `indptr[i]:(indptr[i + 1] - 1)`.
#' @export
mio_multiscale_graph <- function(mesh, num_levels = 3, coarsening = "bistride", kind = NULL,
                                 ratio = 0.25, edge_features = TRUE, world_radius = 0) {
  .Call(R_mio_multiscale_graph, mesh, as.numeric(num_levels), as.character(coarsening),
        if (is.null(kind)) "" else as.character(kind), as.numeric(ratio),
        isTRUE(edge_features), as.numeric(world_radius))
}

#' @rdname mio_adjacency
#' @export
mio_write_graph <- function(mesh, path, kind = "node", format = NULL) {
  .Call(
    R_mio_write_graph, mesh, path.expand(as.character(path)), as.character(kind),
    if (is.null(format)) NULL else as.character(format)
  )
}

# --- operations ---------------------------------------------------------------

#' Mesh operations
#'
#' Computations on a mesh rather than file formats. Each returns a new mesh (or
#' a list containing one); the input is never modified.
#'
#' @param mesh,source,target,a,b `mio_mesh` objects.
#' @param meshes A list of `mio_mesh` objects.
#' @param record_parent_ids Attach a cell-data array naming each output cell's
#'   source cell.
#' @param record_ids Attach `crop:`/`partition:` original-id arrays.
#' @param linearize Emit corner nodes only (triangle/quad output).
#' @param matrix A 4x4 affine matrix; point `p` maps to `M \%*\% c(p, 1)`.
#' @param rotate_vector_data Also rotate vector (trailing dim 3) and tensor
#'   (trailing dim 9) point data by the transform's 3x3 linear block.
#' @param weld Fuse coincident points within `atol`.
#' @param atol Absolute coincidence tolerance.
#' @param remove_orphans Drop points referenced by no cell.
#' @param drop_degenerate Drop degenerate cells.
#' @param drop_duplicate_cells Drop exact-duplicate cells.
#' @param method For `mio_smooth()`, `"taubin"`, `"laplacian"` or `"odt"`
#'   (optimal-Delaunay-triangulation smoothing -- tet-only, moves each free
#'   interior vertex toward the volume-weighted average of its incident
#'   tets' circumcenters); for `mio_reorder()`, `"rcm"`, `"morton"` or
#'   `"hilbert"`; for `mio_partition()`, `"sfc"`, `"kahip"` or `"auto"`; for
#'   `mio_interpolate()`, `"nearest"` or `"barycentric"`.
#' @param iterations Smoothing iterations.
#' @param lambda Relaxation factor in (0, 1). **Negative means "this method's
#'   own default"**: 0.5 for laplacian, 0.33 for taubin, 0.9 for odt.
#' @param mu Taubin's un-shrinking factor, which must satisfy `mu < -lambda < 0`.
#'   Silently ignored by laplacian and odt.
#' @param fix_boundary Pin every node on a boundary facet.
#' @param preserve_features Pin boundary nodes whose incident facets meet above
#'   `feature_angle`.
#' @param preserve_boundary Pin boundary vertices during decimation.
#' @param feature_angle Feature angle in degrees (30 is the `vtkFeatureEdges`
#'   convention).
#' @param guard_inversion Reject any move that would flip a cell's signed
#'   measure.
#' @param frozen For `mio_smooth()`, `mio_decimate()` and `mio_decimate_volume()`, an optional vector of
#'   1-based point ids to pin outright (unioned with the boundary/feature pins
#'   for `mio_smooth()`). Shifted to 0-based across the C ABI, as every index
#'   array in this binding; an out-of-range id raises by name.
#' @param lo,hi Bounding-box corners (3 numbers each).
#' @param point,normal,origin Plane definition (3 numbers each).
#' @param mode `"all"` (every node inside) or `"any"` (at least one).
#' @param array The point-data array to contour.
#' @param isovalues One or more level values.
#' @param component Component of a multi-component array. For `mio_isosurface`
#'   a negative value means the row magnitude; for `mio_gradient` it means
#'   **every** component -- deliberately the opposite sentinel.
#' @param op For `mio_gradient`: `"gradient"`, `"divergence"` or `"curl"`.
#' @param method For `mio_gradient`: `"green-gauss"` or `"least-squares"`. For
#'   `mio_estimate_error`: `"zz"` (or `""`), the cells' gradients averaged, or
#'   `"spr"`, a quadratic fitted to the field over each point's patch of cells.
#' @param location For `mio_gradient`: `"cell"` or `"point"`.
#' @param output Output array name; `""` uses `<array>:<op>` for
#'   `mio_gradient`, `"error:zz"` or `"error:spr"` for `mio_estimate_error`.
#' @param marking For `mio_estimate_error`: `"none"` (default), `"absolute"`,
#'   `"fraction"`, or `"dorfler"`.
#' @param marking_value For `mio_estimate_error`: meaning depends on
#'   `marking` -- an absolute indicator threshold, a fraction in `(0, 1]` of
#'   cells, or the Doerfler bulk fraction theta in `(0, 1]`. Ignored for
#'   `"none"`.
#' @param marked For `mio_estimate_error`: the marking array name; `""` uses
#'   `"error:marked"`. Ignored when `marking` is `"none"`.
#' @param dims Cell counts `c(nx, ny, nz)` for `mio_grid()`.
#' @param origin Lattice lo corner.
#' @param spacing Cell size per axis.
#' @param max_cells Refuse a grid larger than this, by name.
#' @param resolution Cell counts for `mio_voxelize()`; give exactly one of
#'   this and `cell_size`.
#' @param cell_size Cubic cell size; `0` means unset.
#' @param bounds Explicit `c(xlo, ylo, zlo, xhi, yhi, zhi)`.
#' @param padding Grow the box by this on every side.
#' @param padding_relative Grow the box by this fraction of its diagonal.
#' @param fill `"all"`, `"surface"` or `"inside"`.
#' @param sign `"pseudonormal"`, `"winding-number"` or `"unsigned"`.
#' @param attach_occupancy Attach the `voxel:occupancy` array.
#' @param root_cells Root cells per axis `c(nx, ny, nz)` for `mio_octree()`;
#'   `NULL` is a single root cell.
#' @param min_level,max_level Every octree leaf is split down to at least
#'   `min_level`; none beyond `max_level` (at most 20).
#' @param dimension `2` for a planar `line` skin (a quadtree), `3` for a
#'   surface, `0` to decide from the cell types.
#' @param sample_distance Refine further within this distance of the skin.
#' @param balance `"none"`, `"face"` or `"full"` 2:1 neighbour balance.
#' @param attach_distance Attach the signed distance at leaf centres.
#' @param even_odd Use the even-odd rule instead of the winding number (2-D).
#' @param transition `"hanging"`, `"polyhedra"` or `"templates"`: the octree
#'   output where a fine leaf meets a coarse one.
#' @param snap Move the outer octree nodes onto the skin without inverting a leaf.
#' @param surface_level Split cut leaves down to this level; negative is
#'   `max_level`. `curvature_threshold`, `feature_angle` and `size_array` then
#'   refine further.
#' @param curvature_threshold,feature_angle,size_array Refinement criteria.
#' @param plane `"auto"`, `"xy"`, `"xz"` or `"yz"`: the plane of a 2-D skin for
#'   `mio_octree()` and `mio_voxelize()` (a zero third `resolution` entry).
#' @param watertight_check `"off"`, `"warn"` or `"error"`.
#' @param points A `3 x n` matrix of query coordinates.
#' @param band Clamp distances beyond this; `0` is the full field.
#' @param record_inside Attach the `sdf:inside` array.
#' @param surface The surface to measure distance to.
#' @param overwrite Replace an existing array of the output name instead of
#'   failing.
#' @param source_tag Add an integer `source_mesh_id` cell-data array.
#' @param data_policy `"intersection"` (keep keys present in every input) or
#'   `"fill"` (union, NaN for missing rows).
#' @param arrays Source array names to transfer; `NULL` means every source
#'   point-data array.
#' @param extrapolate Give a target point outside the source domain the nearest
#'   source value instead of `default_value`.
#' @param default_value Fill value outside the source domain.
#' @param on_conflict `"error"`, `"overwrite"` or `"suffix"`.
#' @param rtol Relative tolerance.
#' @param unordered Match points by spatial proximity instead of by index.
#' @param by `"type"`, `"component"`, or `"region"`/`"tag"`.
#' @param tag_name For `by = "region"`, the integer cell-data array name.
#' @param convert_mode `"linearize"`, `"simplexify"` or `"elevate"`.
#' @param target_group_size Approximate member cells per `mio_agglomerate()`
#'   output group; must be at least 1 (`1` groups every cell by itself).
#' @param merge_coplanar_faces `mio_agglomerate()`: fuse the faces two groups
#'   share, and a group's boundary faces, into one polygon where they are
#'   coplanar; the result also reports `num_faces_merged`.
#' @param coplanar_angle Largest normal deviation (degrees) still coplanar.
#' @param min_sphericity `mio_agglomerate()`: refuse an absorption that would
#'   drop the group's sphericity below this (0 disables the gate); the result
#'   reports `num_rejected`.
#' @param levels How many times to apply the refinement templates.
#' @param ratio Fraction of faces to KEEP, in (0, 1]; negative = unset.
#' @param target_faces Absolute face count to stop at; negative = unset.
#' @param target_cells `mio_decimate_volume()`: absolute tet count to stop at;
#'   negative = unset. Its `ratio` is the fraction of tets to keep, and the
#'   result reports `tets_removed` instead of `faces_removed`.
#' @param max_error Quadric-error ceiling; negative = unset.
#' @param placement `"optimal"`, `"midpoint"` or `"endpoint"`.
#' @param nparts Number of partitions.
#' @param imbalance KaHIP only: allowed imbalance fraction in (0, 1).
#' @param partition_mode KaHIP only: `"fast"`, `"eco"` or `"strong"`.
#' @param seed KaHIP only: random seed.
#' @param ghost_layers Grow each piece by this many shared-node BFS layers of
#'   other parts' cells (a halo), tagged `partition:ghost` (0 = owned).
#' @param weights Name of a scalar numeric cell-data array of per-cell weights.
#' @return A `mio_mesh`, or a named list containing one plus the operation's
#'   maps and counters. `mio_quality_counts()`, `mio_stats()` and `mio_diff()`
#'   return named lists; `mio_meshes_equal()` a single logical;
#'   `mio_compute_bandwidth()` a single number; `mio_split()` and
#'   `mio_partition()` lists of pieces; `mio_partition_labels()` a numeric
#'   vector of part ids.
#' @examples
#' \dontrun{
#' m <- mio_read("bracket.msh")
#' surf <- mio_extract_surface(m)
#' mio_write(surf, "bracket_surface.vtu")
#' }
#' @export
mio_extract_surface <- function(mesh, record_parent_ids = FALSE) {
  .Call(R_mio_extract_surface, mesh, isTRUE(record_parent_ids))
}

#' @rdname mio_extract_surface
#' @export
mio_extract_skin <- function(mesh, linearize = FALSE) {
  .Call(R_mio_extract_skin, mesh, isTRUE(linearize))
}

#' @rdname mio_extract_surface
#' @export
mio_attach_quality <- function(mesh) .Call(R_mio_attach_quality, mesh)

#' @rdname mio_extract_surface
#' @export
mio_quality_counts <- function(mesh) .Call(R_mio_quality_counts, mesh)

#' @rdname mio_extract_surface
#' @export
mio_transform <- function(mesh, matrix, rotate_vector_data = FALSE) {
  .Call(R_mio_transform, mesh, as.numeric(matrix), isTRUE(rotate_vector_data))
}

#' @rdname mio_extract_surface
#' @export
mio_clean <- function(mesh, weld = FALSE, atol = 1e-12, remove_orphans = TRUE,
                      drop_degenerate = TRUE, drop_duplicate_cells = TRUE,
                      rtol = 0, degenerate_area = -1, point_data_merge = "first") {
  if (!point_data_merge %in% c("first", "mean")) {
    stop("meshio++: clean: point_data_merge must be first or mean")
  }
  .Call(
    R_mio_clean, mesh, isTRUE(weld), as.numeric(atol), isTRUE(remove_orphans),
    isTRUE(drop_degenerate), isTRUE(drop_duplicate_cells), as.numeric(rtol),
    as.numeric(degenerate_area), point_data_merge == "mean"
  )
}

#' @rdname mio_extract_surface
#' @export
mio_smooth <- function(mesh, method = "taubin", iterations = 10L, lambda = -1,
                       mu = -0.34, fix_boundary = TRUE, preserve_features = TRUE,
                       feature_angle = 30, guard_inversion = TRUE, frozen = NULL) {
  .Call(
    R_mio_smooth, mesh, as.character(method), as.integer(iterations),
    as.numeric(lambda), as.numeric(mu), isTRUE(fix_boundary),
    isTRUE(preserve_features), as.numeric(feature_angle), isTRUE(guard_inversion),
    frozen
  )
}

#' ODT-remesh a tetrahedral mesh
#'
#' Raise a tetrahedral mesh's worst element quality by relocating vertices AND
#' changing connectivity, predicate-free. `objective = "worst"` (the default)
#' raises the least dihedral angle and never lowers it (guarded ODT relocation,
#' 2-3 flips, edge and multi-face removal, worst-cell smoothing); `"energy"` is
#' the ODT energy with scaled-Jacobian flips. The genuine "ODT remeshing"
#' sibling of [mio_remesh_volume()] (which generates a fresh lattice mesh) and
#' of `mio_smooth(method = "odt")` (which only moves points on fixed
#' connectivity). Tet-only. The point set is invariant, so point data and named
#' Point regions carry; cell data and Cell/Side regions are dropped. With
#' `preserve_boundary` the boundary surface is exactly preserved. See
#' `doc/optimize_volume.md`.
#'
#' @param mesh a `mio_mesh` external pointer (tetra-only volume mesh).
#' @param max_iterations optimisation sweeps; stops early at a fixed point.
#' @param relocate run the ODT vertex-relocation half of each sweep.
#' @param flip run the topological-flip half of each sweep.
#' @param preserve_boundary pin boundary vertices during relocation.
#' @param min_improvement strict gain a move must deliver (degrees of dihedral
#'   angle under `"worst"`, scaled Jacobian under `"energy"`).
#' @param objective `"worst"` or `"energy"`.
#' @param max_ring_size `"worst"` only: the largest ring an edge or multi-face
#'   removal takes.
#' @param insert_vertices add a point inside the cavity of a cell whose least
#'   dihedral angle is under `improve_below`, where that raises it.
#' @param reconnect re-tetrahedralize such a cavity without a new point.
#' @param improve_below the least dihedral angle those two work below, in degrees.
#' @return a named list with `mesh` and the counters `num_flips`,
#'   `num_23_flips`, `num_32_flips`, `num_vertices_moved`, `num_tets`,
#'   `min_quality_before`, `min_quality_after`, `num_edge_removals`,
#'   `num_multi_face_removals`, `num_worst_smoothed`, `min_dihedral_before`,
#'   `min_dihedral_after`, `num_inserted` and `num_reconnected`.
#' @export
mio_optimize_volume <- function(mesh, max_iterations = 10L, relocate = TRUE, flip = TRUE,
                                preserve_boundary = TRUE, min_improvement = 1e-6,
                                objective = "worst", max_ring_size = 7L,
                                insert_vertices = FALSE, reconnect = FALSE,
                                improve_below = 20) {
  .Call(
    R_mio_optimize_volume, mesh, as.integer(max_iterations), isTRUE(relocate),
    isTRUE(flip), isTRUE(preserve_boundary), as.numeric(min_improvement),
    as.character(objective), as.integer(max_ring_size), isTRUE(insert_vertices),
    isTRUE(reconnect), as.numeric(improve_below)
  )
}

#' Size-field tetrahedral remeshing
#'
#' Remesh a valid tetrahedral mesh (typically [mio_octree_mesh()]'s output) to a
#' graded isotropic size field: collapse, split, swap and smooth under a bound
#' on how far the boundary moves, keeping corners, ridges, materials, regions
#' and boundary tags. Every edit is guarded by exact orientation tests and a
#' quality floor. Tet-only. To remesh `mio_octree_mesh()`'s output, call this on
#' it (the Python, C, C++ and CLI `octree_mesh` also take `post_adapt`). See
#' `doc/adapt_volume.md`.
#'
#' @param mesh a `mio_mesh` external pointer (tetra-only volume mesh).
#' @param hmin,hmax the target edge length bounds; 0 picks them from the input.
#' @param hgrad the gradation.
#' @param hausd how far the boundary may move; 0 takes 1e-3 of the diagonal.
#' @param hausd_relative read `hausd` as a fraction of the diagonal.
#' @param size_array a point-data name of target sizes, or `NULL`.
#' @param preserve_boundary leave the boundary bit for bit.
#' @param preserve_features keep ridges and corners.
#' @param quality_metric `"min_dihedral"`, `"mean_ratio"` or `"amips"`.
#' @param quality_min the quality floor of an edit; negative takes the default.
#' @param max_iterations collapse / split / swap / smooth cycles.
#' @param collapse,split,swap,smooth run each pass.
#' @param boundary_sizing `"input"` keeps the boundary's resolution, `"geometry"`
#'   sizes it by curvature (`hmax` where flat).
#' @param insert_vertices add a point inside the cavity of a cell whose least
#'   dihedral angle is under `improve_below`, where that raises it.
#' @param reconnect re-tetrahedralize such a cavity without a new point.
#' @param improve_below the least dihedral angle those two work below, in degrees.
#' @return a named list with `mesh` and every counter of the report
#'   (`num_tets_before`, `num_tets_after`, ..., `max_boundary_deviation`,
#'   `hmin`, `hmax`, `hausd`, `volume_before`, `volume_after`, `num_inserted`,
#'   `num_reconnected`).
#' @export
mio_adapt_volume <- function(mesh, hmin = 0, hmax = 0, hgrad = 1.3, hausd = 0,
                             hausd_relative = FALSE, size_array = NULL,
                             preserve_boundary = FALSE, preserve_features = TRUE,
                             quality_metric = "min_dihedral", quality_min = -1,
                             max_iterations = 10L, collapse = TRUE, split = TRUE,
                             swap = TRUE, smooth = TRUE, boundary_sizing = "input",
                             insert_vertices = FALSE, reconnect = FALSE,
                             improve_below = 20) {
  .Call(
    R_mio_adapt_volume, mesh, as.numeric(hmin), as.numeric(hmax), as.numeric(hgrad),
    as.numeric(hausd), isTRUE(hausd_relative),
    if (is.null(size_array)) "" else as.character(size_array),
    isTRUE(preserve_boundary), isTRUE(preserve_features), as.character(quality_metric),
    as.numeric(quality_min), as.integer(max_iterations), isTRUE(collapse), isTRUE(split),
    isTRUE(swap), isTRUE(smooth), as.character(boundary_sizing), isTRUE(insert_vertices),
    isTRUE(reconnect), as.numeric(improve_below)
  )
}

#' Size-field surface remeshing
#'
#' Remesh a surface (triangles, quadrilaterals or polygons in, triangles out) to
#' a graded size field while staying within `hausd` of it: collapse, split, swap
#' and smooth, keeping corners, ridges, materials, regions and the rim. See
#' `doc/adapt_surface.md`.
#'
#' @param mesh a `mio_mesh` external pointer (a surface mesh).
#' @param hmin,hmax the target edge length bounds; 0 picks them.
#' @param hgrad the gradation.
#' @param hausd how far the surface may move; 0 takes 1e-3 of the diagonal.
#' @param hausd_relative read `hausd` as a fraction of the diagonal.
#' @param size_array a point-data name of target sizes, or `NULL`.
#' @param sizing `"geometry"` sizes by curvature (`hmax` where flat), `"input"`
#'   keeps the input's resolution.
#' @param min_angle the least angle, in degrees, a last pass works towards.
#' @param feature_angle,corner_angle what counts as a ridge and as a corner.
#' @param max_normal_deviation how far an edit may turn a face, in degrees.
#' @param preserve_boundary leave the open rim bit for bit.
#' @param preserve_features keep ridges and corners.
#' @param max_iterations split / collapse / swap / smooth cycles.
#' @param collapse,split,swap,smooth run each pass.
#' @param avoid_intersections refuse an edit whose triangles would meet others.
#' @return a named list with `mesh` and every counter of the report
#'   (`num_triangles_before`, `num_triangles_after`, ..., `min_angle_after`,
#'   `num_below_min_angle`, `max_deviation`, `hausd`, `area_after`).
#' @export
mio_adapt_surface <- function(mesh, hmin = 0, hmax = 0, hgrad = 1.3, hausd = 0,
                              hausd_relative = FALSE, size_array = NULL,
                              sizing = "geometry", min_angle = 30, feature_angle = 30,
                              corner_angle = 30, max_normal_deviation = 30,
                              preserve_boundary = FALSE, preserve_features = TRUE,
                              max_iterations = 10L, collapse = TRUE, split = TRUE,
                              swap = TRUE, smooth = TRUE,
                              avoid_intersections = FALSE) {
  .Call(
    R_mio_adapt_surface, mesh, as.numeric(hmin), as.numeric(hmax), as.numeric(hgrad),
    as.numeric(hausd), as.numeric(min_angle), as.numeric(feature_angle),
    as.numeric(corner_angle), as.numeric(max_normal_deviation),
    if (is.null(size_array)) "" else as.character(size_array), as.character(sizing),
    as.integer(max_iterations), isTRUE(hausd_relative), isTRUE(preserve_boundary),
    isTRUE(preserve_features), isTRUE(collapse), isTRUE(split), isTRUE(swap), isTRUE(smooth),
    isTRUE(avoid_intersections)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_crop_bbox <- function(mesh, lo, hi, mode = "all", record_ids = FALSE) {
  .Call(
    R_mio_crop_bbox, mesh, as.numeric(lo), as.numeric(hi), .mio_mode(mode),
    isTRUE(record_ids)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_crop_plane <- function(mesh, point, normal, mode = "all", record_ids = FALSE) {
  .Call(
    R_mio_crop_plane, mesh, as.numeric(point), as.numeric(normal), .mio_mode(mode),
    isTRUE(record_ids)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_slice <- function(mesh, origin, normal, record_parent_ids = FALSE, chain = FALSE,
                      min_length = 0) {
  .Call(
    R_mio_slice, mesh, as.numeric(origin), as.numeric(normal),
    isTRUE(record_parent_ids), isTRUE(chain), as.numeric(min_length)
  )
}

#' Chained sections at parallel planes
#'
#' The sections of a surface at the planes `n . x = offsets[k]` (`n` the unit
#' `direction`), each walked into polylines and merged into one line mesh with
#' the `section:offset`, `section:chain` and `section:closed` cell data
#' (roadmap 7.6.1). See `doc/slice.md`.
#'
#' @param mesh A surface mesh.
#' @param direction The planes' normal.
#' @param offsets The planes' signed distances from the origin.
#' @param min_length Drop chains shorter than this.
#' @param record_parent_ids Attach `slice:parent_cell`.
#' @return A `mio_mesh`.
#' @export
#' Cut a surface by a plane, keep a side and cap it
#'
#' The plane through `origin` normal to `normal`; the side below it (or above)
#' is kept, straddling triangles split, and the cut's closed loops capped
#' (roadmap 7.8.3). See `doc/clip.md`.
#'
#' @param mesh A surface mesh.
#' @param origin,normal The plane.
#' @param keep_below Keep the side below (else above).
#' @param cap Triangulate the cut's closed loops.
#' @return A list: `mesh`, `num_kept`, `num_split`, `num_cap_triangles`,
#'   `num_loops`, `num_open_chains` and `warnings`.
#' @export
mio_clip <- function(mesh, origin, normal, keep_below = TRUE, cap = TRUE) {
  res <- .Call(R_mio_clip, mesh, as.numeric(origin), as.numeric(normal), as.logical(keep_below),
               as.logical(cap))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Extrude or revolve a sketch into a solid
#'
#' A `mio_fit_curves` sketch built into a solid by features applied in order,
#' through a CAD provider (OpenCASCADE; roadmap 7.7.4): `features` in text
#' form, `;`-separated: `extrude:D[:symmetric]` (0 runs to `scan`'s extent),
#' `revolve:OX,OY,OZ:DX,DY,DZ[:ANGLE]`, `fillet:R`, `chamfer:D`, `shell:W`.
#' See `doc/profile_solid.md`.
#'
#' @param sketch A sketch.
#' @param features The features.
#' @param step_path Where the solid goes as STEP (`NULL`: nowhere).
#' @param scan A scan for an extrusion to its extent, or `NULL`.
#' @param provider The provider (`""`: the first).
#' @param deflection The tessellation's deflection (`0`: `1e-3` of the diagonal).
#' @return A list: `mesh`, `volume`, `area`, `num_faces`, `valid` and `warnings`.
#' @export
mio_profile_solid <- function(sketch, features, step_path = NULL, scan = NULL, provider = "",
                              deflection = 0) {
  r <- .Call(R_mio_profile_solid, sketch, as.character(features), step_path, scan,
             as.character(provider), as.numeric(deflection))
  r$valid <- r$valid != 0
  r$warnings <- mio_split_warnings_(r$warnings)
  r
}

mio_relations_ <- c("coaxial", "parallel", "perpendicular", "equal_radius")

# A list of list(a, b, relation) (or a data frame of patch_a, patch_b,
# relation) as flat numeric triples.
mio_relation_triples_ <- function(x) {
  if (is.null(x) || length(x) == 0) return(numeric(0))
  if (is.data.frame(x)) x <- lapply(seq_len(nrow(x)), function(i) as.list(x[i, ]))
  unlist(lapply(x, function(r) {
    k <- match(as.character(r[[3]]), mio_relations_)
    if (is.na(k)) stop("meshio++: constrain_primitives: a relation is coaxial, parallel, perpendicular or equal_radius")
    c(as.numeric(r[[1]]), as.numeric(r[[2]]), k - 1)
  }))
}

#' Constrain fitted primitives under control
#'
#' Fit related primitives of a `mio_fit_primitives` skin together: coaxial
#' groups, parallel and perpendicular planes, equal radii (roadmap 7.7.3).
#' `force` and `forbid` are lists of `list(patch_a, patch_b, relation)`
#' (`"coaxial"`, `"parallel"`, `"perpendicular"`, `"equal_radius"`). See
#' `doc/constrain_primitives.md`.
#'
#' @param mesh A fitted skin.
#' @param face_tolerance How far a face may lie from its patch (`0`: three
#'   times the largest patch tolerance).
#' @param angle_tolerance,distance_tolerance,min_fraction In place of the
#'   pass's own (negative keeps them).
#' @param force,forbid Relations to force or forbid.
#' @return A list: `mesh`, `num_constrained`, `num_groups`, `face_tolerance`,
#'   `relations` (a data frame of `patch_a`, `patch_b`, `relation`,
#'   `angle_deg`, `distance`, `forced`) and `unmet`.
#' @export
mio_constrain_primitives <- function(mesh, face_tolerance = 0, angle_tolerance = -1,
                                     distance_tolerance = -1, min_fraction = -1,
                                     force = NULL, forbid = NULL) {
  r <- .Call(R_mio_constrain_primitives, mesh, as.numeric(face_tolerance),
             as.numeric(angle_tolerance), as.numeric(distance_tolerance),
             as.numeric(min_fraction), mio_relation_triples_(force),
             mio_relation_triples_(forbid))
  rel <- data.frame(patch_a = r$patch_a, patch_b = r$patch_b,
                    relation = mio_relations_[r$relation + 1L], angle_deg = r$angle_deg,
                    distance = r$distance, forced = r$forced, stringsAsFactors = FALSE)
  u <- matrix(r$unmet, ncol = 3, byrow = TRUE)
  unmet <- lapply(seq_len(nrow(u)), function(i)
    list(u[i, 1], u[i, 2], mio_relations_[u[i, 3] + 1L]))
  list(mesh = r$mesh, num_constrained = r$num_constrained, num_groups = r$num_groups,
       face_tolerance = r$face_tolerance, relations = rel, unmet = unmet)
}

#' The holes of a fitted skin and the patterns they make
#'
#' Read the drilled holes off a `mio_fit_primitives` skin (through, blind,
#' counterbore, or unclassified with a reason) and the rectangular grids, rows
#' and bolt circles they make (roadmap 17.5). See `doc/recognize_holes.md`.
#'
#' @param skin A fitted skin.
#' @param solid Its `mio_fit_cad` re-mesh (`NULL`: none), which says which
#'   patches became faces.
#' @param tolerance A distance in the mesh's units (`0`: three times the
#'   largest patch tolerance).
#' @param angle_tolerance Directions this close, in degrees, are parallel.
#' @return A list: `mesh` (the skin with `hole:id`, `hole:kind` and
#'   `hole:pattern`), `holes`, `patterns`, `num_classified`, `num_bosses` and
#'   `tolerance`. A hole's `pattern` and a pattern's `members` are 1-based
#'   (`0`: no pattern).
#' @export
mio_recognize_holes <- function(skin, solid = NULL, tolerance = 0, angle_tolerance = 1) {
  r <- .Call(R_mio_recognize_holes, skin, solid, as.numeric(tolerance),
             as.numeric(angle_tolerance))
  kinds <- c("unclassified", "through", "blind", "counterbore")
  reasons <- c("", "open_boundary", "ambiguous_wall", "partial_wall", "interrupted_wall",
               "demoted_wall", "demoted_neighbour", "non_planar_rim", "oblique_rim",
               "floor_features", "inferred_face", "undercut", "enclosed")
  r$holes <- lapply(r$holes, function(h) {
    h$kind <- kinds[h$kind + 1]
    h$reason <- reasons[h$reason + 1]
    h$support <- c("unknown", "measured", "partial", "inferred")[h$support + 2]
    h$through <- h$through != 0
    h
  })
  r$patterns <- lapply(r$patterns, function(p) {
    p$model <- c("grid", "circle", "ambiguous")[p$model]
    p
  })
  r
}

#' The scan's support of each face of a fitted solid
#'
#' Class each face of a `mio_fit_cad` re-mesh as measured, partial or inferred
#' by the share of its area within `tolerance` of the scan (roadmap 7.7.1);
#' scan cells marked by `hole_data` (`repair`'s fills) count as unmeasured.
#' See `doc/fit_cad_loop.md`.
#'
#' @param solid A `fit_cad` re-mesh.
#' @param scan The scan.
#' @param tolerance Within this of the scan a sample is measured (`0`: `1e-3`
#'   of the scan's diagonal).
#' @param measured_share,inferred_share The class thresholds.
#' @param hole_data The scan cell data marking fills.
#' @return A list: `mesh`, `num_measured`, `num_partial`, `num_inferred`,
#'   `num_faces`, `share_within` and `tolerance`.
#' @export
mio_face_support <- function(solid, scan, tolerance = 0, measured_share = 0.9,
                             inferred_share = 0.1, hole_data = "repair:hole") {
  .Call(R_mio_face_support, solid, scan, as.numeric(tolerance), as.numeric(measured_share),
        as.numeric(inferred_share), as.character(hole_data))
}

#' Segment, fit and build a solid in rounds towards a target
#'
#' Roadmap 7.7.2: each round segments, fits and builds; it stops at the
#' target, at no improvement or after `max_rounds`, else re-segments the
#' worst faces' patches finer. See `doc/fit_cad_loop.md`.
#'
#' @param scan A closed scan.
#' @param step_path Where the best solid goes as STEP (`NULL`: nowhere).
#' @param part_class `"any"`, `"analytic"`, `"cast"` or `"freeform"`.
#' @param target_within,target_explained The targets (`0`: the class's; off).
#' @param segment_tolerance,fit_tolerance Relative tolerances (`0`: the class's).
#' @param max_rounds,worst_faces,refine_factor The driver's budget.
#' @param backend `"auto"`, `"occt"` or `"native"`.
#' @return A list: `mesh` (the best solid), `num_rounds`, `best_round`,
#'   `target_met`, `stop_reason`, `target_within`, `share_within`,
#'   `explained`, `hausdorff_max`, `num_faces`, `round_share_within` and
#'   `round_explained`.
#' @export
mio_fit_cad_iterate <- function(scan, step_path = NULL, part_class = "any", target_within = 0,
                                target_explained = 0, segment_tolerance = 0, fit_tolerance = 0,
                                max_rounds = 4, worst_faces = 3, refine_factor = 0.25,
                                backend = "auto") {
  pc <- match(part_class, c("any", "analytic", "cast", "freeform"))
  if (is.na(pc)) stop("meshio++: fit_cad_iterate: part_class must be any, analytic, cast or freeform")
  be <- match(backend, c("auto", "occt", "native"))
  if (is.na(be)) stop("meshio++: fit_cad_iterate: backend must be auto, occt or native")
  r <- .Call(R_mio_fit_cad_iterate, scan, step_path, as.integer(pc - 1L),
             as.numeric(target_within), as.numeric(target_explained),
             as.numeric(segment_tolerance), as.numeric(fit_tolerance), as.numeric(max_rounds),
             as.numeric(worst_faces), as.numeric(refine_factor), as.integer(be - 1L))
  r$target_met <- r$target_met != 0
  r$stop_reason <- c("target", "no improvement", "rounds", "nothing to refine")[r$stop_reason + 1]
  r
}

#' Offset a surface
#'
#' Move each point of a triangle and quad surface along its offset direction
#' (the one `mio_boundary_layer` grows along) so every face's plane moves by
#' `distance`; a cube offset by `d` is the cube grown by `d` (roadmap 7.8.4).
#' See `doc/offset_surface.md`.
#'
#' @param mesh A surface mesh.
#' @param distance Along the faces' normals; negative against them.
#' @param smooth_iterations Smoothing passes over the directions.
#' @return A list: `mesh`, `num_not_visible`, `num_clamped`, `num_folded`,
#'   `num_rim_quads`, `max_move` and `warnings`.
#' @export
mio_offset_surface <- function(mesh, distance, smooth_iterations = 0) {
  res <- .Call(R_mio_offset_surface, mesh, as.numeric(distance), as.integer(smooth_iterations))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Thicken a surface into a closed shell
#'
#' The surface offset to the two sides of a wall `thickness` thick (`side`
#' `"inward"`, `"outward"` or `"both"`), the lower layer reversed and the
#' boundary edges joined by quads; cell data `thicken:side` (roadmap 7.8.4).
#'
#' @inheritParams mio_offset_surface
#' @param thickness The wall's thickness.
#' @param side `"inward"`, `"outward"` or `"both"`.
#' @return As `mio_offset_surface`.
#' @export
mio_thicken <- function(mesh, thickness, side = "inward", smooth_iterations = 0) {
  s <- match(side, c("inward", "outward", "both"))
  if (is.na(s)) stop("meshio++: thicken: side must be inward, outward or both")
  res <- .Call(R_mio_thicken, mesh, as.numeric(thickness), as.integer(s - 1L),
               as.integer(smooth_iterations))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Hollow a closed surface
#'
#' The surface with its offset by `-wall`, reversed, inside it; an open
#' surface is refused (roadmap 7.8.4).
#'
#' @inheritParams mio_offset_surface
#' @param wall The wall's thickness.
#' @return As `mio_offset_surface`.
#' @export
mio_hollow <- function(mesh, wall, smooth_iterations = 0) {
  res <- .Call(R_mio_hollow, mesh, as.numeric(wall), as.integer(smooth_iterations))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Reverse the winding of cells
#'
#' Every cell, or the cells of a cell region, with no point moved; Side region
#' entries move with their cells (roadmap 7.8.2). See `doc/flip_normals.md`.
#'
#' @param mesh A mesh.
#' @param region A cell region's name, or `NULL` for every cell.
#' @return A list: `mesh` and `num_flipped`.
#' @export
mio_flip_normals <- function(mesh, region = NULL) {
  .Call(R_mio_flip_normals, mesh, region)
}

#' Remove the small connected components of a mesh
#'
#' Drop a scan's crumbs (roadmap 7.8.1): components (by shared edges or
#' points) whose bounding-box diagonal, area or cell count is below a
#' threshold. See `doc/remove_islands.md`.
#'
#' @param mesh A mesh.
#' @param connectivity `"edge"` or `"point"`.
#' @param min_diagonal,min_area,min_cells The thresholds (0 off).
#' @param relative Diagonal and area as fractions of the whole mesh's.
#' @param dry_run Remove nothing; label `islands:component` and `islands:removed`.
#' @return A list: `mesh`, `num_components`, `num_removed`,
#'   `num_cells_removed` and `num_points_removed`.
#' @export
mio_remove_islands <- function(mesh, connectivity = "edge", min_diagonal = 0.01, min_area = 0,
                               min_cells = 0, relative = TRUE, dry_run = FALSE) {
  conn <- match(connectivity, c("edge", "point"))
  if (is.na(conn)) stop("meshio++: remove_islands: connectivity must be edge or point")
  .Call(R_mio_remove_islands, mesh, as.integer(conn - 1L), as.numeric(min_diagonal),
        as.numeric(min_area), as.numeric(min_cells), as.logical(relative), as.logical(dry_run))
}

#' Elements, dimensions and GD&T tolerances
#'
#' Measure a mesh by a JSON spec (roadmap 7.2): elements fitted from regions,
#' seeds or patches, constructed or literal; dimensions and tolerances. See
#' `doc/measure.md`.
#'
#' @param mesh The scanned surface.
#' @param spec The spec as JSON text, or the path of a JSON file.
#' @return A list: `mesh` (with its element table), `num_elements`,
#'   `num_dimensions`, `num_tolerances`, `num_fail`, `report_json` and
#'   `warnings`.
#' @export
mio_measure <- function(mesh, spec) {
  if (!grepl("^\\s*\\{", spec) && file.exists(spec)) {
    spec <- paste(readLines(spec, warn = FALSE), collapse = "\n")
  }
  res <- .Call(R_mio_measure, mesh, as.character(spec))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' The 3-2-1 datum alignment of a measured mesh
#'
#' `primary` sets Z, `secondary` X, `origin` (a point-like element or a third
#' plane) the origin (roadmap 7.3.4).
#'
#' @param mesh A mesh carrying an element table (`mio_measure()`).
#' @param primary,secondary Element names.
#' @param origin An element name, or `NULL` for the primary's point.
#' @return A list: `mesh` and the 4 x 4 `matrix`.
#' @export
mio_align_datums <- function(mesh, primary, secondary, origin = NULL) {
  .Call(R_mio_align_datums, mesh, as.character(primary), as.character(secondary), origin)
}

#' A measured element as a fitted primitive
#'
#' The element `name` as a primitive type (1 plane, 2 sphere, 3 cylinder, 4
#' cone) and ten parameters, a deviation reference (roadmap 7.4.2).
#'
#' @param mesh A mesh carrying an element table.
#' @param name The element's name.
#' @return A list: `type` and `params`.
#' @export
mio_measure_element_primitive <- function(mesh, name) {
  .Call(R_mio_measure_element_primitive, mesh, as.character(name))
}

#' Fitted primitives as STEP elements
#'
#' Write the fitted primitives of a mesh (`mio_segment()`, then
#' `mio_fit_primitives()`) to a STEP file as exact geometry a CAD user can snap
#' to: bounded planes, balls, lidded cylinders, frusta and tori (roadmap
#' 7.6.5). See `doc/formats/step.md`.
#'
#' @param path The `.step` file to create.
#' @param mesh A mesh carrying `segment:patch` and the `fit:patch_*` table.
#' @param patches Patch labels to write; empty writes every fitted patch.
#' @param segments Facets round a cylinder, cone or torus in the tessellation
#'   the B-rep writer is given.
#' @return A list: `num_planes`, `num_spheres`, `num_cylinders`, `num_cones`,
#'   `num_tori`, `num_skipped` and `warnings`.
#' @export
mio_write_step_elements <- function(path, mesh, patches = numeric(0), segments = 64) {
  res <- .Call(R_mio_write_step_elements, path, mesh, as.numeric(patches), as.numeric(segments))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' A surface as OGC 3D Tiles
#'
#' Write the surface of a mesh (a volume's skin) as an OGC 3D Tiles 1.1 tileset:
#' `tileset.json` and a level-of-detail pyramid of `.glb` tiles, for viewers
#' that stream (roadmap 4.22). See `doc/tile.md`.
#'
#' @param mesh A mesh.
#' @param directory The directory to create the tileset in. One that is not
#'   empty is refused without `overwrite`.
#' @param max_triangles No tile holds more, where it can be helped; 4 to 2^24.
#' @param max_depth The octree is not split beyond this level; 1 to 21.
#' @param feature_angle Degrees above which an edge is a crease.
#' @param scale Source unit to metres, carried by the root transform.
#' @param up_axis The source axis that points up: `"z"`, `"y"` or `"x"`.
#' @param fields Export the point and cell data and the regions.
#' @param normals Write vertex normals.
#' @param arrays Names of the data arrays to export; empty exports all.
#' @param overwrite Replace an earlier tileset in the directory, and nothing else.
#' @param compression `"none"`, or `"meshopt"` for the lossless
#'   `EXT_meshopt_compression` in a build with meshoptimizer.
#' @return A list: `num_tiles`, `num_leaves`, `num_levels`, `num_triangles`,
#'   `num_tile_triangles`, `num_root_triangles`, `num_oversized`, `num_bytes`,
#'   `root_error` and `warnings`.
#' @export
mio_tile <- function(mesh, directory, max_triangles = 65536, max_depth = 20,
                     feature_angle = 30, scale = 1, up_axis = c("z", "y", "x"), fields = TRUE,
                     normals = TRUE, arrays = character(0), overwrite = FALSE,
                     compression = c("none", "meshopt")) {
  up_axis <- match.arg(up_axis)
  compression <- match.arg(compression)
  res <- .Call(
    R_mio_tile, mesh, as.character(directory), as.numeric(max_triangles),
    as.numeric(max_depth), as.numeric(feature_angle), as.numeric(scale),
    match(up_axis, c("z", "y", "x")) - 1, as.logical(fields), as.logical(normals),
    as.character(arrays), as.logical(overwrite), match(compression, c("none", "meshopt")) - 1
  )
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' The outline of a part along a direction
#'
#' The surface (or a volume mesh's skin) projected onto the plane normal to
#' `normal` and unioned exactly, as closed chains with its holes, ready for
#' `mio_fit_curves()`; `clearance` offsets it, and `extrude = TRUE` returns the
#' closed surface of the prism over it instead (roadmap 7.6.3). See
#' `doc/silhouette.md`.
#'
#' @param mesh A surface or volume mesh.
#' @param normal The viewing direction.
#' @param clearance Grows the outline by this distance (negative shrinks it).
#' @param round_angle Corners turning by less than this many degrees are rounded.
#' @param arc_segments Polygon sides of a full turn of arc.
#' @param extrude Return the prism's closed triangle surface.
#' @param region Restrict to this cell region of a surface.
#' @param merge_tolerance Projected points this close, relative to the box diagonal, are one.
#' @return A list: `mesh`, `num_loops`, `num_outer`, `num_holes`,
#'   `num_triangles`, `area`, `perimeter`, `min_height`, `max_height` and
#'   `warnings`.
#' @export
mio_silhouette <- function(mesh, normal = c(0, 0, 1), clearance = 0, round_angle = 180,
                           arc_segments = 64, extrude = FALSE, region = NULL,
                           merge_tolerance = 1e-9) {
  res <- .Call(R_mio_silhouette, mesh, as.numeric(normal), as.numeric(clearance),
               as.numeric(round_angle), as.numeric(arc_segments), as.logical(extrude), region,
               as.numeric(merge_tolerance))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Lines, arcs and circles from chained sections
#'
#' Each chain of a chained line mesh (`mio_slice(chain = TRUE)` or
#' `mio_sections()`) split into the runs a line or a circular arc explains
#' within `tolerance`, in its plane's 2-D frame (roadmap 7.6.2). See
#' `doc/fit_curves.md`.
#'
#' @param sections A chained line mesh.
#' @param tolerance The largest residual; 0 takes 1e-3 of the diagonal.
#' @param snap_angle Snap lines within this many degrees of the axes or diagonals.
#' @param normal The sketch normal; zeros take it from the points.
#' @param min_arc_points,min_arc_sweep An arc spans at least this many points and degrees.
#' @return A list: `mesh` (with `sketch:piece` and the `sketch:*` field data),
#'   `pieces` (a data frame: type, start, end, centre, radius, sweep, residual,
#'   num_points, chain, frame), `num_lines`, `num_arcs`, `num_circles`,
#'   `max_residual`, `tolerance` and `warnings`.
#' @export
mio_fit_curves <- function(sections, tolerance = 0, snap_angle = 0, normal = c(0, 0, 0),
                           min_arc_points = 4, min_arc_sweep = 5) {
  res <- .Call(R_mio_fit_curves, sections, as.numeric(tolerance), as.numeric(snap_angle),
               as.numeric(normal), as.numeric(min_arc_points), as.numeric(min_arc_sweep))
  res$pieces <- as.data.frame(res$pieces, stringsAsFactors = FALSE)
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

mio_sections <- function(mesh, direction, offsets, min_length = 0, record_parent_ids = FALSE) {
  .Call(R_mio_sections, mesh, as.numeric(direction), as.numeric(offsets),
        as.numeric(min_length), isTRUE(record_parent_ids))
}

#' @rdname mio_extract_surface
#' @export
mio_isosurface <- function(mesh, array, isovalues, component = -1L,
                           record_parent_ids = FALSE, method = "tetra", gradient = "") {
  .Call(
    R_mio_isosurface, mesh, as.character(array), as.numeric(isovalues),
    as.integer(component), isTRUE(record_parent_ids), as.character(method),
    as.character(gradient)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_gradient <- function(mesh, array, op = "gradient", method = "green-gauss",
                         location = "cell", output = "", component = -1L,
                         overwrite = FALSE) {
  .Call(
    R_mio_gradient, mesh, as.character(array), as.character(op),
    as.character(method), as.character(location), as.character(output),
    as.integer(component), isTRUE(overwrite)
  )
}

#' Hessian (second derivative) of a scalar field
#'
#' The Hessian of a **scalar point-data** field -- [mio_gradient()]'s
#' companion one order further, for curvature-based adaptive refinement.
#'
#' A composition of TWO [mio_gradient()] calls, not a new numerical kernel:
#' the field is differentiated once (point location), then that `(n, 3)`
#' gradient is differentiated again with the default `"gradient"` operator,
#' producing `(n, 9)` -- the flattened row-major 3x3 Hessian, `H[i,j]` at
#' index `i*3+j`. `method` is forwarded to BOTH internal passes. The result
#' is named `"<array>:hessian"` unless `output` overrides it.
#'
#' A field that is at most LINEAR has an exactly zero Hessian everywhere --
#' the one mesh-shape-independent guarantee. For a genuinely quadratic field
#' the composition is exact on a structured/symmetric mesh away from its own
#' boundary and a good, standard, but genuinely approximate curvature
#' estimate on an irregular mesh (see `doc/hessian.md`). Input must have
#' exactly one component -- a vector field's Hessian is a separate quantity
#' per component.
#'
#' Cells that cannot be evaluated yield `NaN` and are counted in
#' `num_skipped`; least-squares cells with a degenerate neighbourhood in
#' either internal pass fall back to Green-Gauss and are counted in
#' `num_fallback` (summed over both passes). A curvature-driven refinement
#' indicator needs no new function: `norm(...)` in [mio_data_calc()] on the
#' 9-component output is exactly its Frobenius norm, ready for
#' [mio_refine()]'s `where` selector.
#'
#' @param mesh A `mio_mesh`.
#' @param array Name of the scalar `point_data` array to differentiate
#'   twice.
#' @param method `"green-gauss"` (default) or `"least-squares"`, forwarded
#'   to both internal `mio_gradient` passes.
#' @param location `"cell"` (default) or `"point"` for the result.
#' @param output Output array name; empty selects `"<array>:hessian"`.
#' @param overwrite Allow replacing an existing array of the output name.
#' @return A list of `mesh`, `num_skipped` and `num_fallback`.
#' @export
mio_hessian <- function(mesh, array, method = "green-gauss", location = "cell",
                        output = "", overwrite = FALSE) {
  .Call(
    R_mio_hessian, mesh, as.character(array), as.character(method),
    as.character(location), as.character(output), isTRUE(overwrite)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_estimate_error <- function(mesh, array, method = "zz", marking = "none",
                               marking_value = 0.0, output = "", marked = "",
                               overwrite = FALSE) {
  .Call(
    R_mio_estimate_error, mesh, as.character(array), as.character(method),
    as.character(marking), as.numeric(marking_value), as.character(output),
    as.character(marked), isTRUE(overwrite)
  )
}

#' A size field from a per-cell error estimate
#'
#' A per-point size field from the per-cell error indicator `error_array`
#' (what [mio_estimate_error()] writes) by the adaptive procedure of
#' Zienkiewicz and Zhu (1987; roadmap 6.10.2): with `N` cells evaluated, a cell
#' of diameter `h` whose indicator is `eta` asks
#' `h * (target_error / sqrt(N) / eta)^(1 / order)`, clamped to
#' `[min_size, max_size]` (0: no bound); a point takes the least of its cells'
#' (`NaN` where none is evaluated). The sizes are written as point data
#' `output`, what [mio_mesh_cad_surface()]'s `background` reads.
#'
#' @param mesh A mesh carrying the indicator as cell data.
#' @param target_error The target global error, in the indicator's norm
#'   (positive).
#' @param error_array The one-component cell data indicator.
#' @param order The indicator's rate in the cell size (1 for linear elements).
#' @param min_size,max_size The sizes' bounds; 0 is none.
#' @param output The point data array written.
#' @param overwrite Replace an existing array of that name.
#' @return A list: `mesh`, `num_cells` (evaluated), `num_skipped`,
#'   `num_clamped`, `min_size` and `max_size` (the least and greatest size
#'   written).
#' @export
mio_error_size <- function(mesh, target_error, error_array = "error:zz", order = 1,
                           min_size = 0, max_size = 0, output = "size",
                           overwrite = FALSE) {
  .Call(R_mio_error_size, mesh, as.numeric(target_error), as.character(error_array),
        as.numeric(order), as.numeric(min_size), as.numeric(max_size),
        as.character(output), isTRUE(overwrite))
}

#' Whether a mesh is conforming
#'
#' Checks the mesh's volume cells (else its 2-D cells) for hanging nodes (a
#' point on a volume cell's face or edge that the cell does not use),
#' T-junctions (the same on a 2-D cell's edge), and partly overlapping or
#' unwelded pairs of unmatched facets (roadmap 3.2.1). With `attach_flags` the
#' mesh carries the `conformity:hanging` point data (1 hanging node, 2
#' T-junction).
#'
#' @param mesh A mesh.
#' @param tolerance Distances at or below this fraction of the examined facets'
#'   bounding-box diagonal count as zero.
#' @param attach_flags Attach the `conformity:hanging` point data.
#' @return A list: `mesh`, `dimension`, `num_hanging_nodes`,
#'   `num_t_junctions`, `num_partial_overlaps`, `num_unwelded_facets`,
#'   `num_boundary_facets`, `num_non_manifold_facets`, `conforming`,
#'   `interface_mode` (`"conforming"`, `"weld"` or `"proximity"`: the
#'   [mio_find_interface()] mode that suits the mesh) and `warnings`.
#' @export
mio_check_conformity <- function(mesh, tolerance = 1e-9, attach_flags = TRUE) {
  res <- .Call(R_mio_check_conformity, mesh, as.numeric(tolerance), isTRUE(attach_flags))
  res$warnings <- if (nzchar(res$warnings)) {
    strsplit(res$warnings, "\n", fixed = TRUE)[[1]]
  } else {
    character(0)
  }
  res
}

#' Whether the tetrahedra of a mesh are usable
#'
#' Examines the `tetra` and `tetra10` cells (a quadratic tetrahedron by its four
#' corners) and counts the tetrahedra that are inverted (a signed volume below
#' minus the tolerance) or degenerate (a volume within it), and the pairs that
#' overlap across a shared face (no other tetrahedron uses it, and their
#' opposite nodes lie on the same side of it). The tolerance is
#' `zero_volume_factor` times the cube of the longest edge plus the effect of six
#' significant digits of written coordinates. The mesh is not changed.
#'
#' @param mesh A mesh.
#' @param zero_volume_factor The volume tolerance as a fraction of the longest
#'   edge cubed (default `1e-6`); finite and not negative.
#' @return A list: `num_tetrahedra`, `num_inverted`, `num_degenerate`,
#'   `num_overlaps`, `min_volume`, `max_volume`, `valid` (no inverted or
#'   degenerate tetrahedron and no overlap) and `warnings`, a character vector
#'   with one entry per warning.
#' @export
mio_check_tetrahedra <- function(mesh, zero_volume_factor = NULL) {
  res <- .Call(
    R_mio_check_tetrahedra, mesh,
    if (is.null(zero_volume_factor)) NULL else as.numeric(zero_volume_factor)
  )
  res$warnings <- if (nzchar(res$warnings)) {
    strsplit(res$warnings, "\n", fixed = TRUE)[[1]]
  } else {
    character(0)
  }
  res
}

#' Cut a surface apart where it is not manifold
#'
#' Edges used by more than two faces are cut so that at most two faces share
#' each, and points whose faces form several fans get one copy per fan. No face
#' is added or removed and nothing moves. See `doc/split_non_manifold.md`.
#'
#' @param mesh A mesh.
#' @param vertices Split the points whose faces form several fans.
#' @param edges Split the edges used by more than two faces.
#' @param record_parent_ids Attach repair:parent_cell and repair:source_point.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_split_non_manifold <- function(mesh, vertices = TRUE, edges = TRUE,
                                    record_parent_ids = FALSE) {
  .Call(
    R_mio_split_non_manifold, mesh, isTRUE(vertices), isTRUE(edges),
    isTRUE(record_parent_ids)
  )
}

#' Close the holes of a surface with patches
#'
#' Each hole is closed by the triangulation of its rim that bends least, refined
#' to the density of the rim and faired, after Liepa (2003). See
#' `doc/fill_holes.md`.
#'
#' @param mesh A mesh.
#' @param max_hole_edges The most edges a hole may have to be closed; 0 for no
#'   limit.
#' @param max_hole_size The longest bounding-box diagonal of a hole to close; 0
#'   for no limit.
#' @param relative Max_hole_size is a fraction of the mesh's bounding-box
#'   diagonal.
#' @param fill_style How a hole is filled: fan, flat or curved.
#' @param refine Refine the patch to the density of the rim.
#' @param density The higher, the finer the patch.
#' @param keep_boundaries Regions whose holes stay open: side regions, cell
#'   regions of lines or point regions.
#' @param fill_value The floating-point data of the new cells; NaN when not
#'   given.
#' @param region_for_new_cells The cell region the new cells join.
#' @param record_parent_ids Attach repair:parent_cell and repair:source_point.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_fill_holes <- function(mesh, max_hole_edges = 100, max_hole_size = 0.1,
                            relative = TRUE, fill_style = "curved", refine =
                            TRUE, density = sqrt(2), keep_boundaries =
                            character(), fill_value = NaN, region_for_new_cells
                            = "", record_parent_ids = FALSE) {
  style <- match(fill_style, c("fan", "flat", "curved"))
  if (is.na(style)) stop("meshio++: fill_holes: fill_style must be fan, flat or curved")
  .Call(
    R_mio_fill_holes, mesh, as.numeric(max_hole_edges),
    as.numeric(max_hole_size), isTRUE(relative), as.integer(style - 1L),
    isTRUE(refine), as.numeric(density), as.character(keep_boundaries),
    as.numeric(fill_value), as.character(region_for_new_cells),
    isTRUE(record_parent_ids)
  )
}

#' Turn the mirrored volume cells of a mesh right side out
#'
#' A volume cell whose corners are all inside out is renumbered. A cell with
#' corners of both signs is tangled: it is left alone and counted, for untangle.
#' See `doc/fix_cell_orientation.md`.
#'
#' @param mesh A mesh.
#' @param types The cell types to look at; all when not given.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_fix_cell_orientation <- function(mesh, types = character()) {
  .Call(
    R_mio_fix_cell_orientation, mesh, as.character(types)
  )
}

#' Join the boundary edges of a surface that lie on each other
#'
#' Boundary edges that run opposite ways between the same places within the
#' tolerance are joined, the lower point staying, and edges are cut where a
#' boundary point lies on them (T-junctions). See `doc/stitch.md`.
#'
#' @param mesh A mesh.
#' @param tolerance How far apart two points may be to be joined.
#' @param relative Tolerance is a fraction of the bounding-box diagonal.
#' @param t_junctions Cut edges where a boundary point lies on them.
#' @param only_within_component Join only edges of one connected component.
#' @param record_parent_ids Attach repair:parent_cell and repair:source_point.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_stitch <- function(mesh, tolerance = 1e-06, relative = TRUE, t_junctions =
                        TRUE, only_within_component = FALSE, record_parent_ids =
                        FALSE) {
  .Call(
    R_mio_stitch, mesh, as.numeric(tolerance), isTRUE(relative),
    isTRUE(t_junctions), isTRUE(only_within_component),
    isTRUE(record_parent_ids)
  )
}

#' Remove the needles and caps of a triangle surface
#'
#' Needles are collapsed and caps are flipped or cut away, where that keeps the
#' surface manifold and turns no face over. See
#' `doc/remove_degenerate_faces.md`.
#'
#' @param mesh A mesh.
#' @param needle_ratio A triangle whose shortest edge is below this fraction of
#'   its longest is a needle.
#' @param cap_angle A triangle with an angle of at least this, in degrees, is a
#'   cap.
#' @param max_iterations Rounds at most.
#' @param preserve_boundary Keep the boundary where it is.
#' @param preserve_features Keep the edges where the faces meet at more than
#'   feature_angle.
#' @param feature_angle The angle of a feature edge, in degrees.
#' @param record_parent_ids Attach repair:parent_cell and repair:source_point.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_remove_degenerate_faces <- function(mesh, needle_ratio = 0.01, cap_angle =
                                         177, max_iterations = 10L,
                                         preserve_boundary = TRUE,
                                         preserve_features = TRUE, feature_angle
                                         = 30, record_parent_ids = FALSE) {
  .Call(
    R_mio_remove_degenerate_faces, mesh, as.numeric(needle_ratio),
    as.numeric(cap_angle), as.integer(max_iterations),
    isTRUE(preserve_boundary), isTRUE(preserve_features),
    as.numeric(feature_angle), isTRUE(record_parent_ids)
  )
}

#' Cut the self-intersections out of a surface and close the gaps
#'
#' The faces that pass through each other and the faces round them are removed
#' and patched, in rounds, while that lowers the number of intersecting pairs.
#' This is no union of bodies: a component that would lose more than half of its
#' faces is left alone. See `doc/resolve_self_intersections.md`.
#'
#' @param mesh A mesh.
#' @param ring Rings of faces to remove round the intersecting ones.
#' @param max_iterations Rounds at most.
#' @param max_hole_edges The most edges a hole may have to be closed; 0 for no
#'   limit.
#' @param fill_value The floating-point data of the new cells; NaN when not
#'   given.
#' @param region_for_new_cells The cell region the new cells join.
#' @param record_parent_ids Attach repair:parent_cell and repair:source_point.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_resolve_self_intersections <- function(mesh, ring = 1L, max_iterations =
                                            10L, max_hole_edges = 100,
                                            fill_value = NaN,
                                            region_for_new_cells = "",
                                            record_parent_ids = FALSE) {
  .Call(
    R_mio_resolve_self_intersections, mesh, as.integer(ring),
    as.integer(max_iterations), as.numeric(max_hole_edges),
    as.numeric(fill_value), as.character(region_for_new_cells),
    isTRUE(record_parent_ids)
  )
}

#' A new closed manifold surface round what a surface encloses
#'
#' For surfaces past mending: soups, overlapping bodies, large holes. The new
#' surface follows the winding number of the input, or a distance to it with an
#' offset. It has no data and no regions of the input unless transfer_data is
#' set. With local, only the places with defects are rebuilt and every other
#' cell stays as it is. See `doc/wrap.md`.
#'
#' @param mesh A mesh.
#' @param cell_size The size of the lattice cells at the input.
#' @param offset Everything within this distance of the input counts as inside.
#' @param relative Cell_size and offset are fractions of the bounding-box
#'   diagonal.
#' @param isovalue The winding number that counts as inside, between 0 and 1.
#' @param project Move the points onto the input where it is near (not with an
#'   offset).
#' @param max_cells The most lattice cells to make.
#' @param sharp_edges Put points on the edges and corners of the input.
#' @param feature_angle The least angle between two faces that makes the edge
#'   between them sharp, in degrees.
#' @param close_gaps Fill the gaps up to this width without making the rest
#'   thicker; 0 for none; in the units of cell_size.
#' @param transfer_data Give the new cells and points the data and the cell
#'   regions of the nearest input.
#' @param local Rebuild only the places with defects and keep every other cell.
#' @param rings With local: rings of cells round a defect to rebuild as well.
#' @param max_hole_size With local: the longest bounding-box diagonal of a hole
#'   to close, in the units of cell_size; 0 for no limit.
#' @param keep_boundaries With local: regions whose holes stay open: side
#'   regions, cell regions of lines or point regions.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_wrap <- function(mesh, cell_size = 0.01, offset = 0, relative = TRUE,
                      isovalue = 0.5, project = TRUE, max_cells = 2e+07,
                      sharp_edges = FALSE, feature_angle = 30, close_gaps = 0,
                      transfer_data = FALSE, local = FALSE, rings = 1L,
                      max_hole_size = 0.1, keep_boundaries = character()) {
  .Call(
    R_mio_wrap, mesh, as.numeric(cell_size), as.numeric(offset),
    isTRUE(relative), as.numeric(isovalue), isTRUE(project),
    as.numeric(max_cells), isTRUE(sharp_edges), as.numeric(feature_angle),
    as.numeric(close_gaps), isTRUE(transfer_data), isTRUE(local),
    as.integer(rings), as.numeric(max_hole_size), as.character(keep_boundaries)
  )
}

#' Repair a surface in rounds of steps, with a diagnosis before and after
#'
#' The steps repeat while diagnose counts fewer defects and at most max_rounds
#' times; a round that makes things worse is taken back. With a fallback, what
#' the rounds leave is wrapped, and that is kept when it has fewer defects. See
#' `doc/repair.md`.
#'
#' @param mesh A mesh.
#' @param steps The steps of a round, in order: clean, split_non_manifold,
#'   orient, stitch, fill_holes, orient_outward, remove_degenerate_faces,
#'   resolve_self_intersections, remove_islands, remove_orphans; the default
#'   ones when not given.
#' @param max_rounds Rounds at most.
#' @param weld_tolerance The distance within which points are joined.
#' @param relative Weld_tolerance is a fraction of the bounding-box diagonal.
#' @param check_intersections Count self-intersections in the diagnoses.
#' @param resolve_self_intersections Add that step to the default ones.
#' @param remove_islands Add that step to the default ones.
#' @param stitch_tolerance Stitch's tolerance, as a fraction of the bounding-box
#'   diagonal.
#' @param max_hole_edges The most edges a hole may have to be closed; 0 for no
#'   limit.
#' @param max_hole_size The largest hole to close, as a fraction of the mesh's
#'   bounding-box diagonal; 0 for no limit.
#' @param fill_style How a hole is filled: fan, flat or curved.
#' @param keep_boundaries Regions whose holes stay open: side regions, cell
#'   regions of lines or point regions.
#' @param needle_ratio A triangle whose shortest edge is below this fraction of
#'   its longest is a needle.
#' @param cap_angle A triangle with an angle of at least this, in degrees, is a
#'   cap.
#' @param feature_angle The angle of an edge that remove_degenerate_faces keeps,
#'   in degrees.
#' @param ring Rings of faces that resolve_self_intersections removes.
#' @param min_island_diagonal Remove_islands drops the components below this
#'   fraction of the mesh's bounding-box diagonal.
#' @param fill_value The floating-point data of the new cells; NaN when not
#'   given.
#' @param region_for_new_cells The cell region the new cells join.
#' @param record_parent_ids Attach repair:parent_cell and repair:source_point.
#' @param fallback What to do when the rounds leave defects: none, local (wrap
#'   the places that have some) or full (wrap the whole surface).
#' @param fallback_cell_size The lattice cells of the fallback, as a fraction of
#'   the bounding-box diagonal.
#' @param fallback_sharp_edges Put points on the edges and corners of the input
#'   in the fallback.
#' @return A list: `mesh`, the new mesh, and `report_json`, the report as JSON
#'   text, whose ids are 0-based.
#' @export
mio_repair_ladder <- function(mesh, steps = character(), max_rounds = 3L,
                               weld_tolerance = 1e-09, relative = TRUE,
                               check_intersections = TRUE,
                               resolve_self_intersections = FALSE,
                               remove_islands = FALSE, stitch_tolerance = 1e-06,
                               max_hole_edges = 100, max_hole_size = 0.1,
                               fill_style = "curved", keep_boundaries =
                               character(), needle_ratio = 0.01, cap_angle =
                               177, feature_angle = 30, ring = 1L,
                               min_island_diagonal = 0.01, fill_value = NaN,
                               region_for_new_cells = "", record_parent_ids =
                               FALSE, fallback = "none", fallback_cell_size =
                               0.01, fallback_sharp_edges = FALSE) {
  style <- match(fill_style, c("fan", "flat", "curved"))
  if (is.na(style)) stop("meshio++: repair_ladder: fill_style must be fan, flat or curved")
  fallback <- match(fallback, c("none", "local", "full"))
  if (is.na(fallback)) stop("meshio++: repair_ladder: fallback must be none, local or full")
  .Call(
    R_mio_repair_ladder, mesh, as.character(steps), as.integer(max_rounds),
    as.numeric(weld_tolerance), isTRUE(relative), isTRUE(check_intersections),
    isTRUE(resolve_self_intersections), isTRUE(remove_islands),
    as.numeric(stitch_tolerance), as.numeric(max_hole_edges),
    as.numeric(max_hole_size), as.integer(style - 1L),
    as.character(keep_boundaries), as.numeric(needle_ratio),
    as.numeric(cap_angle), as.numeric(feature_angle), as.integer(ring),
    as.numeric(min_island_diagonal), as.numeric(fill_value),
    as.character(region_for_new_cells), isTRUE(record_parent_ids),
    as.integer(fallback - 1L), as.numeric(fallback_cell_size),
    isTRUE(fallback_sharp_edges)
  )
}

#' What is wrong with a mesh, in one report
#'
#' Reports the defects of the 2-D cells of a mesh, as they are stored, and of its
#' volume cells, with its quality and a verdict. The mesh is not changed.
#'
#' @param mesh A mesh.
#' @param tolerance The length below which two things coincide, as a fraction of
#'   the bounding-box diagonal.
#' @param relative Whether `tolerance` is that fraction; `FALSE` makes it a
#'   length.
#' @param check_intersections Whether to count self-intersections, the slowest
#'   check.
#' @param quality Whether to add the quality summary.
#' @param needle_ratio A triangle whose shortest edge is below this fraction of
#'   its longest is a needle.
#' @param cap_angle A triangle with an angle above this, in degrees, is a cap.
#' @param max_listed The number of entries kept in each list.
#' @return A list: `verdict`, one of `"clean"` (no defect), `"repairable"` (a
#'   meshio++ operation fixes each kind found) and `"defective"`, and
#'   `report_json`, the full report as JSON text, whose ids are 0-based.
#' @export
mio_diagnose <- function(mesh, tolerance = 1e-9, relative = TRUE,
                         check_intersections = TRUE, quality = TRUE,
                         needle_ratio = 0.01, cap_angle = 177,
                         max_listed = 100) {
  .Call(
    R_mio_diagnose, mesh, as.numeric(tolerance), as.integer(relative),
    as.integer(check_intersections), as.integer(quality),
    as.numeric(needle_ratio), as.numeric(cap_angle), as.numeric(max_listed)
  )
}

#' Remesh a surface by approximated centroidal Voronoi diagram (ACVD)
#' clustering
#'
#' Replace a surface mesh's triangulation with a new, near-uniformly-sized,
#' well-shaped one at `num_clusters` vertices. Unlike every other
#' resolution-changing operation, the output has NEW points and NEW
#' connectivity with no correspondence to the input -- point/cell data and
#' named regions are dropped, field data is carried.
#'
#' `metric` is `"isotropic"` (default; area-weighted centroidal distance,
#' fast, rounds sharp features), `"quadric"` (Garland-Heckbert quadric
#' error, preserves sharp edges/corners at extra cost per candidate move),
#' or `"anisotropic"` (clusters shaped by a local curvature tensor --
#' elongated along low-curvature directions -- see `max_anisotropy`).
#' `subdivide` defaults to automatic (`-1`): the smallest count of uniform
#' `refine` passes reaching `subsample_ratio` items per cluster, capped at
#' `max_subdivide`; `0` disables subdivision. `num_isolated_clusters` and
#' `num_non_manifold_vertices` in the result are two distinct causes of
#' non-manifold output (disconnected clusters vs. "bowtie" vertices) that
#' repair could not fully fix; check both rather than assuming.
#'
#' Goes through `mio_remesh_ex`/`mio_remesh_opts` rather than the flat
#' `mio_remesh` -- the `mio_refine_ex` precedent, needed because
#' `mio_remesh` is a flat C function with no room to grow (it already
#' changed once).
#'
#' Attribution: the isotropic clustering engine is derived from
#' \href{https://github.com/pyvista/pyacvd}{pyacvd} (MIT, (c) 2017-2024 The
#' PyVista Developers), itself an independent implementation of the
#' published research of S. Valette and J.-M. Chassery, not of the
#' CeCILL-B licensed ACVD project. See `doc/remesh.md`.
#'
#' @param mesh A `mio_mesh` (surface only).
#' @param num_clusters Number of clusters, i.e. output vertices aimed for;
#'   must be >= 4 and <= the subdivided input's vertex count.
#' @param subdivide Uniform refine passes before clustering; negative (the
#'   default) picks the smallest count reaching `subsample_ratio`
#'   items/cluster, capped at `max_subdivide`; `0` disables subdivision.
#' @param subsample_ratio Items per cluster targeted by automatic
#'   subdivision.
#' @param max_subdivide Ceiling on automatic subdivision (ignored when
#'   `subdivide` is set explicitly).
#' @param max_iterations Maximum energy-minimisation sweeps per pass.
#' @param max_repair_passes "Split disconnected clusters, minimise again"
#'   passes; `0` skips repair.
#' @param metric `"isotropic"` (default), `"quadric"` or `"anisotropic"`.
#' @param gradation Curvature-gradation exponent `gamma` in the item weight
#'   `area * kappa^gamma`; `0.0` (default) disables gradation entirely and
#'   reproduces plain area weighting.
#' @param preserve_boundary Detect the input's open boundary (if any), seed
#'   it before the interior, and emit a `line` dual cell along boundary
#'   edges whose endpoints land in different clusters. A no-op on a closed
#'   mesh (`TRUE` by default).
#' @param max_anisotropy Under `metric = "anisotropic"`, the maximum ratio
#'   between the two in-plane target edge lengths a per-vertex curvature
#'   tensor may request; `1.0` recovers the isotropic shape exactly. Must be
#'   at least `1.0`. An error to set away from its default (`4.0`, a
#'   measured value -- see `kRemeshDefaultMaxAnisotropy`'s doc comment in
#'   `remesh.hpp`) under any other metric.
#' @return A list of `mesh`, `num_clusters`, `num_iterations`,
#'   `subdivide_applied`, `num_isolated_clusters` and
#'   `num_non_manifold_vertices`.
#' @export
mio_remesh <- function(mesh, num_clusters, subdivide = -1L, subsample_ratio = 10.0,
                       max_subdivide = 4L, max_iterations = 100L,
                       max_repair_passes = 10L, metric = "isotropic", gradation = 0.0,
                       preserve_boundary = TRUE, max_anisotropy = 4.0) {
  .Call(
    R_mio_remesh, mesh, as.integer(num_clusters), as.integer(subdivide),
    as.numeric(subsample_ratio), as.integer(max_subdivide),
    as.integer(max_iterations), as.integer(max_repair_passes),
    as.character(metric), as.numeric(gradation), isTRUE(preserve_boundary),
    as.numeric(max_anisotropy)
  )
}


#' Per-vertex mean and Gaussian curvature of a surface mesh
#'
#' `K` (Gaussian curvature) by the angle defect, `H` (mean curvature) by the
#' cotangent Laplace-Beltrami operator -- the estimators the
#' discrete-differential-geometry convergence results are about, and NVIDIA
#' PhysicsNeMo's own `gaussian_curvature_vertices`/`mean_curvature_vertices`
#' use. The signed distance's natural companion as a node feature: `sdf` says
#' how far a point is from the surface, this says how the surface bends
#' there.
#'
#' Writes `curvature:mean` and `curvature:gaussian` as point data, optionally
#' `curvature:area` (the dual area each was divided by) and
#' `curvature:principal` (an `(n, 2)` matrix, `k1 >= k2`). Geometry,
#' connectivity and existing data are carried through unchanged. Triangles
#' come from the same fan `convert_cells(simplexify)` uses, so a quad mesh's
#' curvature is the curvature of its canonical triangulation; a volume or
#' polyhedron block is refused by name pointing at `extract_surface`, a
#' higher-order one pointing at `linearize`.
#'
#' `total_angle_defect` is the oracle: on a CLOSED surface it is `2*pi*chi`
#' exactly -- `4*pi` for anything sphere-like -- whatever the tessellation and
#' whichever `dual_area`, so a value that is not that means the input is not
#' closed or the result is not sane.
#'
#' `H` is orientation-dependent and `K` is not, so check
#' `quality$inconsistent_pairs` before trusting a sign: a nonzero count means
#' facets disagree about which side is out. This never repairs its input.
#'
#' @param mesh A `mio_mesh` (surface only).
#' @param mean Attach `curvature:mean` (`TRUE` by default).
#' @param gaussian Attach `curvature:gaussian` (`TRUE` by default).
#' @param dual_area `"mixed-voronoi"` (default, converges better on an
#'   irregular tessellation) or `"barycentric"` (cruder but branch-free).
#' @param include_boundary Compute a biased value at boundary vertices
#'   instead of leaving them `NaN`. Isolated vertices are `NaN` either way.
#' @param record_area Also attach `curvature:area`.
#' @param record_principal Also attach `curvature:principal`.
#' @param region Restrict to this named cell region; `""` (default) takes
#'   every surface cell.
#' @return A list of `mesh`, `quality` (a list of `boundary_edges`,
#'   `non_manifold_edges`, `inconsistent_pairs`, `degenerate_triangles`,
#'   `watertight`), `num_boundary`, `num_isolated`, `num_degenerate` and
#'   `total_angle_defect`.
#' @export
mio_compute_curvature <- function(mesh, mean = TRUE, gaussian = TRUE,
                                  dual_area = "mixed-voronoi",
                                  include_boundary = FALSE, record_area = FALSE,
                                  record_principal = FALSE, region = "") {
  .Call(
    R_mio_compute_curvature, mesh, isTRUE(mean), isTRUE(gaussian),
    as.character(dual_area), isTRUE(include_boundary), isTRUE(record_area),
    isTRUE(record_principal), as.character(region)
  )
}

#' Point and cell normals of a surface mesh, optionally split at creases
#'
#' A vertex normal is a property of a smooth patch, not of a position: at the
#' edge of a cube the one position has three normals. With `split_angle = NULL`
#' this returns one normal per point, the angle- (or area-) weighted mean of
#' the incident faces. With a `split_angle` the corners around a vertex are
#' grouped into smooth fans and every fan beyond the first gets its own copy of
#' the point, so each point carries exactly one normal -- what a renderer or a
#' glTF export needs.
#'
#' Writes `normals` as point data (an `(n, 3)` matrix) and, with
#' `cell_normals`, as cell data. The copies made by a split are appended after
#' the original points, cells keep their numbering, `point_data` is gathered by
#' row and a copy joins its source's point regions; `record_parent_ids` adds
#' `normals:parent_point`. Triangles come from the same fan
#' `convert_cells(simplexify)` uses; a volume or polyhedron block is refused by
#' name pointing at `extract_surface`, a higher-order one pointing at
#' `linearize`.
#'
#' This never reorients: a nonzero `quality$inconsistent_pairs` means some
#' normals average faces that disagree about which side is out, and a split
#' always cuts at such an edge. Run `mio_repair()` first.
#'
#' @param mesh A `mio_mesh` (surface only).
#' @param point_normals Attach the point normals (`TRUE` by default).
#' @param cell_normals Also attach the unit vector area of each cell.
#' @param weight `"angle"` (default) weights each incident face by the angle it
#'   subtends at the vertex; `"area"` by its area.
#' @param split_angle `NULL` (default) for one smooth normal per point, or the
#'   largest dihedral angle in degrees, in `[0, 180]`, still treated as smooth.
#' @param record_parent_ids Also attach `normals:parent_point`.
#' @param region Restrict to this named cell region; `""` (default) takes
#'   every surface cell.
#' @return A list of `mesh`, `quality` (a list of `boundary_edges`,
#'   `non_manifold_edges`, `inconsistent_pairs`, `degenerate_triangles`,
#'   `watertight`), `num_isolated`, `num_undefined`, `num_degenerate`,
#'   `num_split_points` and `num_added_points`.
#' @export
mio_compute_normals <- function(mesh, point_normals = TRUE, cell_normals = FALSE,
                                weight = "angle", split_angle = NULL,
                                record_parent_ids = FALSE, region = "") {
  .Call(
    R_mio_compute_normals, mesh, isTRUE(point_normals), isTRUE(cell_normals),
    as.character(weight),
    if (is.null(split_angle)) NULL else as.numeric(split_angle),
    isTRUE(record_parent_ids), as.character(region)
  )
}

#' Feature edges of a surface as a line mesh
#'
#' The sharp, open, non-manifold and inconsistently wound edges of a surface
#' (or of a volume mesh's skin), as a mesh of `line` cells over the input's
#' points. Each edge shared by two faces is compared by the dihedral angle
#' between their normals; a pair wound the same way is reoriented before the
#' angle is measured. This is the crease test `decimate` and `smooth` pin
#' nodes with. See `doc/feature_edges.md`.
#'
#' @param mesh A `mio_mesh` (surface, or volume whose skin is examined).
#' @param feature_angle The largest dihedral angle, in degrees, still treated
#'   as smooth; in `[0, 180]`.
#' @param feature,boundary,non_manifold,inconsistent Report that category.
#' @param region Restrict to this named cell region; `""` takes every cell.
#' @return A list of `mesh` (with cell data `feature:kind` -- 1 feature,
#'   2 boundary, 3 non-manifold, 4 inconsistent -- and `feature:angle`),
#'   `num_feature`, `num_boundary`, `num_non_manifold` and `num_inconsistent`
#'   (over the whole surface, selected or not).
#' @export
mio_feature_edges <- function(mesh, feature_angle = 30, feature = TRUE, boundary = TRUE,
                              non_manifold = TRUE, inconsistent = TRUE, region = "") {
  .Call(
    R_mio_feature_edges, mesh, as.numeric(feature_angle), isTRUE(feature),
    isTRUE(boundary), isTRUE(non_manifold), isTRUE(inconsistent), as.character(region)
  )
}

#' Split a surface into smooth patches
#'
#' Region growing over the cells of a surface, bounded by its feature edges:
#' a patch grows from its lowest-numbered cell across every edge two cells
#' share whose dihedral angle is at most `feature_angle`, and -- when set --
#' whose cell stays within `normal_tolerance` (degrees) of the seed's normal and
#' `curvature_tolerance` (1/length) of the patch's mean curvature estimate. Patches
#' smaller than `min_patch_cells` merge into the neighbour they share the most
#' edges with. `method = "primitive"` (v17.9.0) ends a patch where the surface
#' its facets lie on changes instead, so a fillet comes apart from the planes
#' it is tangent to. See `doc/segment.md`.
#'
#' @param mesh A surface `mio_mesh`.
#' @param feature_angle The largest dihedral angle, in degrees, still crossed.
#' @param normal_tolerance,curvature_tolerance The growth tolerances; 0 is off.
#' @param min_patch_cells The smallest patch kept on its own.
#' @param region Restrict to this named cell region; `""` takes every cell.
#' @param prefix The patch regions are named `<prefix>:<k>`.
#' @param method `"angle"` grows patches by angles alone; `"primitive"` by the
#'   plane, sphere, cylinder, cone or torus their facets lie on.
#' @param tolerance `"primitive"` only: how far a point may lie from its
#'   patch's primitive, relative to the bounding-box diagonal.
#' @return A list of `mesh` (the input plus cell data `segment:patch`, field
#'   data `segment:adjacency` and one cell region per patch), `num_patches`,
#'   `num_merged`, `num_feature_edges` and `num_boundary_edges`.
#' @export
mio_segment <- function(mesh, feature_angle = 30, normal_tolerance = 0,
                        curvature_tolerance = 0, min_patch_cells = 1, region = "",
                        prefix = "patch", method = "angle", tolerance = 1e-3) {
  .Call(
    R_mio_segment, mesh, as.numeric(feature_angle), as.numeric(normal_tolerance),
    as.numeric(curvature_tolerance), as.numeric(min_patch_cells), as.character(region),
    as.character(prefix), as.character(method), as.numeric(tolerance)
  )
}

#' Write a named region chosen by geometry, data, quality, component or growth
#'
#' Selects points, cells or sides and writes them as one named region; the mesh
#' comes back unchanged plus that region (a region of the same name and kind is
#' replaced). A candidate is selected when it passes every criterion given; at
#' least one is required. See `doc/select.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param name The region's name.
#' @param kind `"cell"`, `"point"` or `"side"` (faces of the 3-D cells, or
#'   edges of the 2-D cells when there are none).
#' @param box `c(xmin, ymin, zmin, xmax, ymax, zmax)`, or `NULL`.
#' @param plane `c(px, py, pz, nx, ny, nz)`: inside is `(p - point) . normal >= 0`.
#' @param sphere `c(cx, cy, cz, r)`, the closed ball.
#' @param where_array,where_op,where_value A comparison on a scalar point-data
#'   (points) or cell-data (cells; a side takes its cell's value) array; `""`
#'   is off.
#' @param quality_metric,quality_op,quality_value The same comparison on a
#'   quality metric (as `mio_attach_quality()` names them, without the
#'   `quality:` prefix); cells and sides only.
#' @param component The k-th node-connected component, 1-based, in the order
#'   `mio_split(by = "component")` returns its pieces; `NULL` is off.
#' @param seed `c(x, y, z)`: grow a patch from the facet nearest it across the
#'   edges no sharper than `feature_angle`; `NULL` is off.
#' @param feature_angle The largest dihedral angle, in degrees, the growth crosses.
#' @param normal_tolerance The largest angle, in degrees, between a grown
#'   facet's normal and the seed's; 0 is off.
#' @param mode How a cell or side reduces its nodes for `box`, `plane` and
#'   `sphere`: `"all"`, `"any"` or `"centroid"`.
#' @param boundary_only Side regions consider only facets owned by one cell.
#' @param tag The region's integer tag; -1 for none.
#' @return A list of `mesh`, `num_candidates`, `num_selected`, `num_grown` (-1
#'   without a seed) and `num_components` (-1 without that criterion).
#' @export
mio_select <- function(mesh, name, kind = "cell", box = NULL, plane = NULL, sphere = NULL,
                       where_array = "", where_op = "<", where_value = 0,
                       quality_metric = "", quality_op = "<", quality_value = 0,
                       component = NULL, seed = NULL, feature_angle = 30,
                       normal_tolerance = 0, mode = "all", boundary_only = TRUE, tag = -1) {
  .Call(
    R_mio_select, mesh, as.character(name), as.character(kind), as.numeric(tag),
    as.character(mode), as.logical(boundary_only),
    if (is.null(box)) NULL else as.numeric(unlist(box)),
    if (is.null(plane)) NULL else as.numeric(unlist(plane)),
    if (is.null(sphere)) NULL else as.numeric(unlist(sphere)),
    as.character(where_array), as.character(where_op), as.numeric(where_value),
    as.character(quality_metric), as.character(quality_op), as.numeric(quality_value),
    if (is.null(component)) NULL else as.numeric(component),
    if (is.null(seed)) NULL else as.numeric(seed),
    as.numeric(feature_angle), as.numeric(normal_tolerance)
  )
}

#' Fit analytic primitives to the patches of a surface
#'
#' Fits a plane, sphere, cylinder, cone or torus to each patch (the
#' `segment:patch` labels by default) and keeps the first type, in that order,
#' whose RMS orthogonal distance is within `tolerance` with at least
#' `min_inlier_fraction` of the points inside it; otherwise the patch is
#' reported unfitted with its best residual. See `doc/fit_primitives.md`.
#'
#' @param mesh A surface `mio_mesh` carrying the patch labels.
#' @param patch_data The integer cell-data label; `""` fits the whole surface.
#' @param tolerance The acceptance tolerance.
#' @param relative Whether `tolerance` is a fraction of each patch's
#'   bounding-box diagonal.
#' @param min_inlier_fraction The share of points that must be within tolerance.
#' @param types The primitives to try.
#' @param max_iterations The Levenberg-Marquardt iteration cap per fit.
#' @param region Fit this named cell region as one patch (roadmap 7.1.1).
#' @param seeds An `n x 3` matrix of seed points: grow and fit a feature from
#'   the facet nearest each, written as the cell region `output_region`.
#' @param feature_angle Seed growth: edges sharper than this are not crossed.
#' @param rim_angle Seed growth: rim faces turning more from the fit are peeled.
#' @param output_region Seed growth: the cell region written.
#' @param used_points `"auto"`, `"all"`, `"3sigma"`, `"2sigma"` or `"1sigma"`:
#'   sigma trimming (roadmap 7.1.2); `"auto"` is `"3sigma"` with a region or seeds.
#' @param criterion `"least_squares"`, `"minimum_zone"`, `"min_circumscribed"` or
#'   `"max_inscribed"`: the reference planes, spheres and cylinders are refitted
#'   under (roadmap 7.1.4).
#' @return A list of `mesh` (with cell data `fit:type`, `fit:rms`, `fit:max`
#'   and field data `fit:patch_*`), `num_patches`, `num_plane`, `num_sphere`,
#'   `num_cylinder`, `num_cone`, `num_torus`, `num_unfitted`,
#'   `num_feature_cells` and `warnings`.
#' @export
mio_fit_primitives <- function(mesh, patch_data = "segment:patch", tolerance = 1e-3,
                               relative = TRUE, min_inlier_fraction = 0.9,
                               types = c("plane", "sphere", "cylinder", "cone", "torus"),
                               max_iterations = 50, region = "", seeds = NULL,
                               feature_angle = 30, rim_angle = 15,
                               output_region = "fit:feature", used_points = "auto",
                               criterion = "least_squares") {
  used <- match(used_points, c("auto", "all", "3sigma", "2sigma", "1sigma"))
  if (is.na(used)) stop("meshio++: fit_primitives: unknown used_points ", used_points)
  crit <- match(criterion, c("least_squares", "minimum_zone", "min_circumscribed",
                             "max_inscribed"))
  if (is.na(crit)) stop("meshio++: fit_primitives: unknown criterion ", criterion)
  known <- c("plane", "sphere", "cylinder", "cone", "torus")
  bad <- setdiff(types, known)
  if (length(bad) > 0) {
    stop("meshio++: fit_primitives: unknown primitive type ", bad[[1]])
  }
  mask <- sum(2^match(unique(types), known))
  .Call(
    R_mio_fit_primitives, mesh, as.character(patch_data), as.numeric(tolerance),
    isTRUE(relative), as.numeric(min_inlier_fraction), as.numeric(mask),
    as.numeric(max_iterations), as.character(region),
    if (is.null(seeds)) NULL else as.numeric(t(as.matrix(seeds))),
    as.numeric(feature_angle), as.numeric(rim_angle), as.character(output_region),
    as.numeric(used - 1), as.numeric(crit - 1)
  ) -> res
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Refine a segmentation until each patch is one surface
#'
#' Refines the `segment:patch` labels of a surface (from `mio_segment()`) by
#' variational shape approximation (v17.11.0): patch boundaries move, a
#' freeform patch is split where seeded RANSAC finds a primitive inside it, and
#' two neighbouring patches one primitive explains are merged, until each patch
#' is one plane, sphere, cylinder, cone or torus, or a freeform proxy. The
#' result is the input with `segment:patch`, `segment:adjacency` and the
#' `<prefix>:<k>` regions rewritten, the `fit:*` data of `mio_fit_primitives()`
#' on the refined patches and per-patch `refine:*` field data, so
#' `mio_fit_cad()` reads it unchanged. See `doc/refine_patches.md`.
#'
#' @param mesh A surface `mio_mesh` carrying `segment:patch`.
#' @param tolerance How far every point of a patch may lie from its proxy.
#' @param relative Whether `tolerance` is a fraction of the bounding-box diagonal.
#' @param normal_weight The weight of the normal term in a cell's cost.
#' @param epsilon Stop when an iteration adds less than this to the area share
#'   primitives explain.
#' @param feature_angle The dihedral angle, in degrees, above which an edge is
#'   a feature edge no patch crosses.
#' @param max_iterations The most iterations (0 rewrites the outputs of the
#'   input partition).
#' @param min_patch_cells A freeform or facets patch with fewer cells joins a
#'   neighbour.
#' @param ransac_seed The seed of the RANSAC split; `NULL` takes the default
#'   (the bytes of `"meshio++"`, above 2^53). A number is a whole number taken
#'   exactly below 2^53, since R numbers are doubles.
#' @param types The primitives a proxy may be; `NULL` is every one.
#' @param allow_split Whether a freeform patch may be split.
#' @param allow_merge Whether two neighbouring patches may be merged.
#' @param prefix The patch regions are named `<prefix>:<k>`.
#' @return A list of `mesh`, `num_patches`, `num_iterations`, `num_splits`,
#'   `num_merges`, `num_absorbed`, `num_primitive`, `num_freeform`,
#'   `num_facets`, `tolerance` (the absolute tolerance applied),
#'   `explained_area_fraction`, `initial_explained_area_fraction`,
#'   `hausdorff_max`, `hausdorff_rms`, `initial_energy`, `energy` and `stop`
#'   (`"unchanged"`, `"small_gain"`, `"iteration_cap"` or `"energy_rose"`).
#' @export
mio_refine_patches <- function(mesh, tolerance = 1e-3, relative = TRUE, normal_weight = 1,
                               epsilon = 1e-3, feature_angle = 30, max_iterations = 10L,
                               min_patch_cells = 3L, ransac_seed = NULL, types = NULL,
                               allow_split = TRUE, allow_merge = TRUE, prefix = "patch") {
  known <- c("plane", "sphere", "cylinder", "cone", "torus")
  if (is.null(types)) {
    mask <- 62
  } else {
    bad <- setdiff(types, known)
    if (length(bad) > 0) {
      stop("meshio++: refine_patches: unknown primitive type ", bad[[1]])
    }
    mask <- sum(2^match(unique(types), known))
  }
  .Call(
    R_mio_refine_patches, mesh, as.numeric(tolerance), isTRUE(relative),
    as.numeric(normal_weight), as.numeric(epsilon), as.numeric(feature_angle),
    as.numeric(max_iterations), as.numeric(min_patch_cells),
    if (is.null(ransac_seed)) NULL else as.numeric(ransac_seed), as.numeric(mask),
    isTRUE(allow_split), isTRUE(allow_merge), as.character(prefix)
  )
}

#' Whether the library carries the OpenCASCADE backend
#'
#' `mio_fit_cad(backend = "occt")` needs a library built with
#' `-DMESHIOPLUSPLUS_WITH_OCCT=ON`; this reports whether the loaded one was.
#'
#' @return `TRUE` or `FALSE`.
#' @export
mio_has_occt <- function() {
  .Call(R_mio_has_occt)
}

#' Turn fitted patches into a CAD solid
#'
#' Builds a CAD solid from the fitted patches of a closed skin through the
#' OpenCASCADE backend: each accepted fit becomes a plane, sphere, cylinder,
#' cone or torus face, a patch no primitive explains a rolling-ball fillet or
#' blend, helical thread face or freeform B-spline face where one fits (`fit_cad:type` 7, 8
#' and 6), the rest coplanar polygons, and a face that fails the B-rep
#' check or strays beyond `tolerance` is demoted to facets. Without
#' `segment:patch`, segment runs first with the primitive method and
#' fit_primitives at its tolerance. Without OpenCASCADE (see `mio_has_occt()`)
#' or with `backend = "native"`, the kernel-free backend writes the fitted
#' patches as analytic STEP faces and returns the skin itself; `backend =
#' "occt"` fails naming `-DMESHIOPLUSPLUS_WITH_OCCT=ON` without it. Since
#' v17.11.0, `refine_segmentation = TRUE` first refines the patches as
#' `mio_refine_patches()` does, `freeform_general = TRUE` tries what the plane
#' and cylinder freeform fit leaves as a general B-spline face, and, through
#' OpenCASCADE, `sew_tolerance`, `extend_surfaces`, `snap_junctions` and
#' `face_deviation` tune the sewing, the edges, the corners and the
#' measurement. See `doc/fit_cad.md`.
#'
#' @param mesh A closed, consistently wound surface `mio_mesh`.
#' @param step_path Write the solid here as AP214 STEP; `""` writes nothing.
#' @param tolerance The largest distance a face may lie from the skin; 0 takes
#'   three times the largest accepted patch tolerance.
#' @param exact_edges Whether to try exact surface intersections first.
#' @param types The fitted types kept as analytic faces.
#' @param mesh_deflection The chordal deflection of the re-meshed solid; 0
#'   takes a quarter of the tolerance.
#' @param max_demotion_rounds Rounds of demoting failed faces before every
#'   patch is faceted.
#' @param freeform Whether a patch no primitive explains is tried as a
#'   B-spline face.
#' @param freeform_degree That B-spline's highest degree, 3 to 8.
#' @param freeform_max_control The most grid points per direction its fit
#'   samples, 4 to 1024.
#' @param freeform_split Whether a freeform patch that folds over both its
#'   best-fit plane and an unrolled cylinder is split into pieces fitted as
#'   their own B-spline faces.
#' @param fillets Whether a patch between two fitted faces is tried as a
#'   rolling-ball fillet (of one radius or one varying along it) or blend, a
#'   chamfer or a conic blend, and a corner among three or more blends as a
#'   vertex blend.
#' @param threads Whether a patch is tried as a helical thread face, about a
#'   neighbouring cylinder's or cone's axis or the screw it fits, of constant
#'   or varying pitch and cut on a taper.
#' @param merge_faces Whether faces on one surface are merged once the solid
#'   is built (v17.9.0).
#' @param backend `"auto"`, `"occt"` or `"native"` (v17.9.0).
#' @param refine_segmentation Whether the patches are first refined by
#'   variational shape approximation (v17.11.0); off by default.
#' @param max_refine_iterations,refine_epsilon,normal_weight,allow_merge,allow_split
#'   The refinement's `max_iterations`, `epsilon`, `normal_weight`,
#'   `allow_merge` and `allow_split` (see `mio_refine_patches()`).
#' @param ransac_seed The refinement's RANSAC seed; `NULL` takes the default,
#'   and a number is taken exactly below 2^53.
#' @param refine_tolerance,relative_tolerance The refinement's tolerance and
#'   whether it is a fraction of the bounding-box diagonal.
#' @param freeform_general Whether a patch the plane and unrolled-cylinder
#'   freeform fit leaves unexplained is tried as a general freeform B-spline
#'   face (a disc parametrisation and an iterative fit, v17.11.0); off by
#'   default.
#' @param freeform_tolerance The general fit's target at the vertices; 0 takes
#'   a quarter of the tolerance.
#' @param freeform_smoothing The general fit's thin-plate weight, >= 0.
#' @param max_freeform_poles,max_freeform_iterations,max_freeform_splits The
#'   general fit's most poles per direction (4 to 1024), its iteration budget
#'   (>= 1) and how many times a patch it cannot explain is halved (>= 0).
#' @param sew_tolerance The tolerance the faces are sewn at; 0 sews at the
#'   tolerance (OpenCASCADE only, v17.11.0).
#' @param extend_surfaces Whether freeform B-spline surfaces are extended past
#'   their patches before the edges are built (OpenCASCADE only).
#' @param snap_junctions Whether the corners where analytic faces meet are
#'   placed by a least-squares solve on their tangent planes (OpenCASCADE
#'   only).
#' @param face_deviation Whether each face's two-sided distance to the skin is
#'   measured, as the `fit_cad:face_hausdorff` and `fit_cad:face_rms` field
#'   data and `hausdorff_max` / `hausdorff_rms` (OpenCASCADE only).
#' @param freeform_mode How the patches no primitive or feature fit explains
#'   are treated (v17.12.0): `"legacy"` (the default, every output as before),
#'   `"adaptive"`, `"network"` or `"auto"`.
#' @param freeform_parameterization `"auto"`, `"projection"`, `"lscm"` or
#'   `"harmonic"`.
#' @param extraordinary_vertex A patch network's continuity at an
#'   extraordinary vertex: `"g0"`, `"g1"`, `"g1x"` (default) or `"g1xx"`.
#' @param local_refine `"knots"` (default) or `"thb"` (experimental).
#' @param freeform_g1_tolerance_deg The largest normal jump across an edge
#'   between network faces, in degrees (default 1).
#' @param freeform_max_control_points The most poles of one freeform face
#'   (default 400).
#' @param layout_target_patch_size A layout patch's target size relative to
#'   the bounding-box diagonal (default 0.1).
#' @param layout_max_valence_deviation The largest departure from valence 4 of
#'   a layout vertex, 1 to 3 (default 2).
#' @param resegment_rounds Re-segmentation rounds of a residual region
#'   (default 2).
#' @param layout_snap_to_features Whether layout edges snap to feature edges.
#' @param validate_by_surface_sampling Whether a freeform face's surface is
#'   sampled against the skin too, outside the legacy mode.
#' @param constrain_primitives Whether related primitives are fitted together
#'   on either backend: coaxial cylinders, cones, tori and spheres share one
#'   axis, parallel and perpendicular planes and nearly equal radii are made
#'   exact, each change kept only where its patch still passes its fit.
#' @param validation_report Whether the built solid is measured against the
#'   skin: the two-sided distance (faces sampled inside their trims; skin
#'   points projected onto the faces), the normal deviation and, with
#'   OpenCASCADE and a STEP file, the file read back and checked.
#' @param validation_acceptance Whether every freeform face is also held to
#'   those measures before it is accepted.
#' @param freeform_fit_schedule The adaptive and general freeform faces'
#'   B-spline fit schedule, `"legacy"` or `"continuation"`.
#' @param freeform_objective Its objective, `"default"`, `"pdm"`, `"tdm"` or
#'   `"sdm"`.
#' @param kinematic_surfaces Whether a patch no primitive explains is first
#'   tried as a surface of linear extrusion, of revolution or a helical
#'   surface.
#' @param freeform_g1_solve How the patch network reaches G1, `"sweeps"` or
#'   `"coupled"`.
#' @return A list of `mesh` (the solid re-meshed, with cell data
#'   `fit_cad:face`, `fit_cad:type` and `fit_cad:patch`), `valid`,
#'   `tolerance`, `volume`, `skin_volume`, `volume_ratio`, `max_deviation`,
#'   `num_faces`, `num_plane`, `num_sphere`, `num_cylinder`, `num_cone`,
#'   `num_torus`, `num_faceted_faces`, `num_patches`, `num_demoted`,
#'   `num_exact_edges`, `num_approx_edges`, `num_solids`, `num_bspline`,
#'   `num_split_patches`, `num_fillet`, `num_helical`, `num_variable_fillet`,
#'   `num_blend`, `num_rounded_thread`, `num_vertex_blend`, `num_chamfer`,
#'   `num_conic_blend`, `num_tapered_thread`, `num_variable_pitch_thread`,
#'   `backend` (the engine that ran), `refined` (whether the refinement ran),
#'   `refine_iterations`, `num_refine_splits`, `num_refine_merges`,
#'   `initial_explained_area_fraction` and `explained_area_fraction` (zero
#'   without refinement), `closed` (whether every shell is closed),
#'   `num_freeform_general`, `num_freeform_refinements`, `avg_freeform_poles`,
#'   `num_extended_edges`, `num_snapped_junctions`, and `hausdorff_max` and
#'   `hausdorff_rms` (`NaN` unless `face_deviation` measured them), and
#'   `refinement_kept` (whether the solid was built from the refined patches;
#'   OpenCASCADE also builds it from the patches as given and keeps the
#'   better), `brep_checked` (whether OpenCASCADE checked the solid),
#'   `freeform_mode`, `facet_area_fraction` (the share of the result's area on
#'   facet faces), `num_freeform_adaptive`, `num_network_patches`,
#'   `num_network_edges`, `num_extraordinary_vertices`, `num_resegmented`,
#'   `num_escalations`, `max_g1_angle_deg`, `max_freeform_distance`,
#'   `rms_freeform_distance`, `num_face_records` (the rows of the
#'   `fit_cad:face_table` field data the mesh carries outside the legacy
#'   mode), `num_constrained_primitives` and `num_constraint_groups`
#'   (what `constrain_primitives` changed), and the validation report
#'   (`validation_reported`, `cad_to_mesh_max`, `cad_to_mesh_p95`,
#'   `cad_to_mesh_p99`, `mesh_to_cad_max`, `mesh_to_cad_p95`,
#'   `mesh_to_cad_p99`, `normal_deviation_max_deg`,
#'   `normal_deviation_p95_deg`, `step_round_trip_checked`,
#'   `step_round_trip_valid`, `step_round_trip_volume_ratio` and
#'   `total_freeform_control_points`; `NaN` and `FALSE` unless
#'   `validation_report` measured them), and `num_extrusion`,
#'   `num_revolution` and `num_kinematic_helical` (the kinematic faces),
#'   `max_g1_angle_away_deg`, `max_g1_angle_at_ev_deg` and
#'   `num_coupled_regions` (the network's G1 apart from and at the
#'   extraordinary vertices).
#' @export
mio_fit_cad <- function(mesh, step_path = "", tolerance = 0, exact_edges = TRUE,
                        types = c("plane", "sphere", "cylinder", "cone", "torus"),
                        mesh_deflection = 0, max_demotion_rounds = 8,
                        freeform = TRUE, freeform_degree = 3,
                        freeform_max_control = 64, freeform_split = TRUE,
                        fillets = TRUE, threads = TRUE, merge_faces = TRUE,
                        backend = "auto", refine_segmentation = FALSE,
                        max_refine_iterations = 10L, refine_epsilon = 1e-3,
                        normal_weight = 1, allow_merge = TRUE, allow_split = TRUE,
                        ransac_seed = NULL, refine_tolerance = 1e-3,
                        relative_tolerance = TRUE, freeform_general = FALSE,
                        freeform_tolerance = 0, freeform_smoothing = 1e-12,
                        max_freeform_poles = 40L, max_freeform_iterations = 30L,
                        max_freeform_splits = 2L, sew_tolerance = 0,
                        extend_surfaces = FALSE, snap_junctions = FALSE,
                        face_deviation = FALSE, freeform_mode = "legacy",
                        freeform_parameterization = "auto", extraordinary_vertex = "g1x",
                        local_refine = "knots", freeform_g1_tolerance_deg = 1,
                        freeform_max_control_points = 400L, layout_target_patch_size = 0.1,
                        layout_max_valence_deviation = 2L, resegment_rounds = 2L,
                        layout_snap_to_features = TRUE,
                        validate_by_surface_sampling = TRUE,
                        constrain_primitives = FALSE, validation_report = FALSE,
                        validation_acceptance = FALSE, freeform_fit_schedule = "legacy",
                        freeform_objective = "default", kinematic_surfaces = FALSE,
                        freeform_g1_solve = "sweeps") {
  known <- c("plane", "sphere", "cylinder", "cone", "torus")
  bad <- setdiff(types, known)
  if (length(bad) > 0) {
    stop("meshio++: fit_cad: unknown primitive type ", bad[[1]])
  }
  mask <- sum(2^match(unique(types), known))
  .Call(
    R_mio_fit_cad, mesh, as.character(step_path), as.numeric(tolerance),
    isTRUE(exact_edges), as.numeric(mask), as.numeric(mesh_deflection),
    as.numeric(max_demotion_rounds), isTRUE(freeform), as.numeric(freeform_degree),
    as.numeric(freeform_max_control), isTRUE(freeform_split), isTRUE(fillets),
    isTRUE(threads), isTRUE(merge_faces), as.character(backend),
    isTRUE(refine_segmentation), as.numeric(max_refine_iterations),
    as.numeric(refine_epsilon), as.numeric(normal_weight), isTRUE(allow_merge),
    isTRUE(allow_split), if (is.null(ransac_seed)) NULL else as.numeric(ransac_seed),
    as.numeric(refine_tolerance), isTRUE(relative_tolerance),
    isTRUE(freeform_general), as.numeric(freeform_tolerance),
    as.numeric(freeform_smoothing), as.numeric(max_freeform_poles),
    as.numeric(max_freeform_iterations), as.numeric(max_freeform_splits),
    as.numeric(sew_tolerance), isTRUE(extend_surfaces), isTRUE(snap_junctions),
    isTRUE(face_deviation), as.character(freeform_mode),
    as.character(freeform_parameterization), as.character(extraordinary_vertex),
    as.character(local_refine), as.numeric(freeform_g1_tolerance_deg),
    as.numeric(freeform_max_control_points), as.numeric(layout_target_patch_size),
    as.numeric(layout_max_valence_deviation), as.numeric(resegment_rounds),
    isTRUE(layout_snap_to_features), isTRUE(validate_by_surface_sampling),
    isTRUE(constrain_primitives), isTRUE(validation_report),
    isTRUE(validation_acceptance), as.character(freeform_fit_schedule),
    as.character(freeform_objective), isTRUE(kinematic_surfaces),
    as.character(freeform_g1_solve)
  )
}

#' Render a mesh into an RGBA frame
#'
#' A deterministic software rasterizer: no display, GPU or windowing library, and
#' the same pixels on every platform. Volume cells are drawn through their
#' boundary skin. See `doc/tui.md`.
#'
#' The named arguments in `...` are the options of the C `mio_render_opts`:
#' `width`, `height`, `supersample`; the camera `view` (`"iso"`, `"+x"` ... `"-z"`),
#' `azimuth`, `elevation`, `roll`, `projection` (`"orthographic"`, `"perspective"`),
#' `fov_deg`, `zoom`, `pan`; `shading` (`"none"`, `"flat"`, `"smooth"`), `two_sided`,
#' `ambient`, `light_dir`, `split_angle`; `edges` (`"none"`, `"all"`, `"feature"`),
#' `feature_angle`; the colours `edge_color`, `fill_color`, `line_color`,
#' `background`, `nan_color`, `iso_color`, `vector_color`, `outline_color` (see
#' [mio_rgba()] or `c(r, g, b[, a])`), `point_radius`; colouring by `color_by`,
#' `component`, `cmap`, `vmin`, `vmax`, `colorbar`, `axes`, `scale_bar`; and the
#' field options `expr`, `reduce`, `clip` (percentiles, `NA` for either end),
#' `symmetric`, `scale` (`"linear"`, `"log"`, `"symlog"`), `scale_threshold`,
#' `categorical`, `color_regions`, `category_edges`, `isolines`, `iso_levels`,
#' `vectors`, `vector_count`, `vector_length`, `warp`, `warp_scale`,
#' `warp_outline`, `diagnostic` (`"quality"`, `"inverted"`, `"degenerate"`,
#' `"orientation"`, `"free_edges"`, `"edge_length"`), `quality_metric`, and the
#' cut-aways `cutaway` (one or two planes of six numbers: a point, then the
#' normal of the side kept, as a vector or a list of vectors) and `cutaway_tint`,
#' and the streamlines `streamlines` (a vector point array), `stream_seeds`,
#' `stream_length` and `stream_color`. An unknown name is an error.
#'
#' @param mesh A `mio_mesh`.
#' @param ... Named render options, see Details.
#' @return A `mio_frame`: a list of `width`, `height`, `rgba` (an integer array
#'   `c(4, width, height)`, straight alpha, row 1 on top), `cell_ids` (a
#'   `width` x `height` matrix of the input cell drawn at each pixel, -1 for
#'   none), `range` (`c(vmin, vmax)`, or `NULL` when no field is mapped) and
#'   `notes` (the colour range, ticks and keys).
#' @export
mio_render <- function(mesh, ...) {
  structure(.Call(R_mio_render, mesh, list(...)), class = "mio_frame")
}

#' A frame as a numeric array
#'
#' @param frame A `mio_frame` from [mio_render()].
#' @return A numeric array `c(height, width, 4)` with values in `[0, 1]`, the
#'   layout `rasterImage()` and the `png` package take.
#' @export
mio_frame_array <- function(frame) {
  a <- aperm(frame$rgba, c(3L, 2L, 1L)) / 255
  dim(a) <- c(frame$height, frame$width, 4L)
  a
}

#' Render a mesh as text for a terminal
#'
#' @param mesh A `mio_mesh`.
#' @param cols,rows Size in terminal cells.
#' @param encoding `"halfblock"`, `"quadrant"`, `"sextant"`, `"braille"`,
#'   `"ascii"`, or a graphics protocol: `"kitty"`, `"iterm2"` or `"sixel"`.
#' @param color_depth `"truecolor"`, `"256"`, `"16"` or `"mono"`.
#' @param format `"ansi"` (SGR colour escapes), `"plain"` (glyphs only) or `"html"`.
#' @param cell_aspect Height over width of a terminal cell.
#' @param tmux Wrap a graphics protocol for tmux passthrough.
#' @param notes Append the colour range and keys under the picture.
#' @param ... Named render options, see [mio_render()].
#' @return A character string (UTF-8), ready for `cat()`.
#' @export
mio_render_text <- function(mesh, cols = 80L, rows = 24L, encoding = "halfblock",
                            color_depth = "truecolor", format = "ansi", cell_aspect = 2,
                            tmux = FALSE, notes = TRUE, ...) {
  .Call(
    R_mio_render_text, mesh, list(...),
    list(
      encoding = as.character(encoding), color_depth = as.character(color_depth),
      format = as.character(format), cols = as.integer(cols), rows = as.integer(rows),
      cell_aspect = as.numeric(cell_aspect), tmux = isTRUE(tmux), notes = isTRUE(notes)
    )
  )
}

#' Render a mesh to PNG bytes
#'
#' @param mesh A `mio_mesh`.
#' @param compress `0` stores the pixels uncompressed (no zlib, the same bytes
#'   everywhere); 1-9 compress through zlib where the build has it.
#' @param ... Named render options, see [mio_render()].
#' @return A raw vector holding an RGBA PNG.
#' @export
mio_render_png <- function(mesh, compress = 0L, ...) {
  .Call(R_mio_render_png, mesh, list(...), as.integer(compress))
}

#' Render a mesh to a file chosen by extension
#'
#' `.png`, `.txt`, `.ansi`, `.html` or `.cast` (an asciinema orbit). Text forms
#' are sized `cols` x `rows`.
#'
#' @param path Output path.
#' @param mesh A `mio_mesh`.
#' @param ... Named render options, see [mio_render()].
#' @param cols,rows,encoding,color_depth,format,cell_aspect,tmux,notes As for
#'   [mio_render_text()].
#' @param png_compress,cast_frames,cast_fps,cast_degrees PNG compression level
#'   and the asciicast orbit's frame count, rate and sweep in degrees.
#' @return `NULL`, invisibly.
#' @export
mio_write_snapshot <- function(path, mesh, ..., cols = 80L, rows = 24L, encoding = "halfblock",
                               color_depth = "truecolor", format = "ansi", cell_aspect = 2,
                               tmux = FALSE, notes = TRUE, png_compress = 0L, cast_frames = 36L,
                               cast_fps = 12, cast_degrees = 360) {
  .Call(
    R_mio_write_snapshot, as.character(path), mesh, list(...),
    list(
      encoding = as.character(encoding), color_depth = as.character(color_depth),
      format = as.character(format), cols = as.integer(cols), rows = as.integer(rows),
      cell_aspect = as.numeric(cell_aspect), tmux = isTRUE(tmux), notes = isTRUE(notes)
    ),
    as.integer(png_compress), as.integer(cast_frames), as.numeric(cast_fps),
    as.numeric(cast_degrees)
  )
  invisible(NULL)
}

#' The colour depth a terminal advertises
#'
#' @param no_color,color_term,term The values of `NO_COLOR`, `COLORTERM` and
#'   `TERM`, or `NULL` when unset.
#' @return `"truecolor"`, `"256"`, `"16"` or `"mono"`.
#' @export
mio_detect_color_depth <- function(no_color = NULL, color_term = NULL, term = NULL) {
  .Call(
    R_mio_detect_color_depth,
    if (is.null(no_color)) NULL else as.character(no_color),
    if (is.null(color_term)) NULL else as.character(color_term),
    if (is.null(term)) NULL else as.character(term)
  )
}

#' A colour as the `0xRRGGBBAA` number the render options take
#'
#' @param r,g,b,a Channels in `0:255`; `a` defaults to opaque.
#' @return A number (a double: it can exceed the integer range).
#' @export
mio_rgba <- function(r, g, b, a = 255) {
  ((r * 256 + g) * 256 + b) * 256 + a
}

#' Conforming shared facets between Cell regions
#'
#' Returns a mesh of facets shared by the selected Cell regions. When
#' `regions` is NULL or empty, all Cell regions are used; if fewer than two
#' exist, multiple cell blocks are used as groups. See `doc/region_adjacency.md`.
#' @param mesh A mesh.
#' @param regions Optional character vector of Cell-region names.
#' @return A mesh carrying interface parent-cell/facet ids and measure.
#' @export
mio_region_adjacency <- function(mesh, regions = NULL) {
    .Call(R_mio_region_adjacency, mesh, regions)
}

#' Find a conforming or proximity-matched interface
#'
#' Finds matching boundary facets for two Cell regions. `mesh_b = NULL` selects
#' both parts from `mesh`; otherwise `region_b` is selected from the second mesh.
#' See `doc/region_adjacency.md`.
#' @param mesh A mesh containing region A.
#' @param region_a,region_b Cell-region names.
#' @param mesh_b Optional second mesh containing region B.
#' @param mode `"conforming"` or `"proximity"`.
#' @param master `"a"` or `"b"`; selects the returned facet mesh and signed-gap normal.
#' @param gap_tolerance,angle_tolerance,overlap_tolerance Matching tolerances.
#' @return A list with `mesh`, pair/measure/unmatched counts and `side_a`/`side_b`
#'   matrices. Side matrices have 1-based cell ids and 0-based local-facet ordinals.
#' @export
mio_find_interface <- function(mesh, region_a, region_b, mesh_b = NULL,
                               mode = "conforming", master = "a",
                               gap_tolerance = 0, angle_tolerance = 30,
                               overlap_tolerance = 0) {
    .Call(R_mio_find_interface, mesh, as.character(region_a), as.character(region_b),
          mesh_b, as.character(mode), as.character(master), as.numeric(gap_tolerance),
          as.numeric(angle_tolerance), as.numeric(overlap_tolerance))
}

#' Project slave points to a master Cell-region boundary
#'
#' Projects every point in a Point region to the closest queryable master facet.
#' See `doc/region_adjacency.md` for facet and local-coordinate conventions.
#' @param slave_mesh Mesh containing the slave Point region.
#' @param slave_points Point-region name.
#' @param master_cells Master Cell-region name.
#' @param master_mesh Optional second mesh; defaults to `slave_mesh`.
#' @param tolerance Maximum accepted projection distance; zero derives a scale.
#' @param require_complete Fail if any slave point is unmatched.
#' @return A list of copied arrays, including 1-based point/cell ids, 0-based
#'   facet ordinals, local coordinates, signed gaps, normals and unmatched ids.
#' @export
mio_contact_pairs <- function(slave_mesh, slave_points, master_cells,
                              master_mesh = NULL, tolerance = 0,
                              require_complete = FALSE) {
    .Call(R_mio_contact_pairs, slave_mesh, as.character(slave_points), master_mesh,
          as.character(master_cells), as.numeric(tolerance), isTRUE(require_complete))
}

#' Split a mesh along a named Side region
#'
#' Duplicate incident-cell fans along a Side region, preserving mesh data and
#' regions. Polyhedron inputs are not supported. See `doc/region_adjacency.md`.
#' @param mesh Input mesh.
#' @param side Side-region name already present on `mesh`.
#' @param add_cohesive Insert cohesive cells on selected two-owner facets.
#' @return A list with the split `mesh`, `num_duplicated_points` and
#'   `num_cohesive_cells`.
#' @export
mio_split_interface <- function(mesh, side, add_cohesive = FALSE) {
    .Call(R_mio_split_interface, mesh, as.character(side), isTRUE(add_cohesive))
}

#' Quality gate
#'
#' Scores every cell with the quality metrics and tests `require`
#' thresholds -- clauses such as `"scaled_jacobian >= 0.2; aspect_ratio <= 5
#' @ 1%"` -- plus the inverted and degenerate cell counts. See
#' `doc/mesh_quality.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param require The thresholds as text; `""` checks only the counts.
#' @param max_inverted,max_degenerate The most such cells allowed; negative
#'   disables the check.
#' @return A list of `passed`, `num_checks`, `num_failed`, `num_cells`,
#'   `num_inverted`, `num_degenerate` and `summary` (the text both CLIs print).
#' @export
mio_check_quality <- function(mesh, require = "", max_inverted = 0, max_degenerate = 0) {
  .Call(
    R_mio_check_quality, mesh, as.character(require), as.numeric(max_inverted),
    as.numeric(max_degenerate)
  )
}

#' Hausdorff distance between two surfaces
#'
#' Samples each surface -- its vertices, plus the centroids of the
#' `face_samples^2` sub-triangles of every triangle when `face_samples > 0` --
#' and measures each sample's unsigned distance to the other surface. The
#' Hausdorff distance is the larger one-sided maximum. Vertex sampling alone is
#' a lower bound unless the farthest point is a vertex. A volume mesh
#' contributes its skin. See `doc/hausdorff.md`.
#'
#' @param a,b `mio_mesh` objects.
#' @param face_samples Sub-triangle sampling level; `0` samples vertices only.
#' @param region_a,region_b Restrict to this named cell region of surface cells.
#' @return A list of `distance`, `a_to_b`, `b_to_a`, `mean_a_to_b`,
#'   `rms_a_to_b`, `mean_b_to_a`, `rms_b_to_a`, `num_samples_a`,
#'   `num_samples_b`, `worst_point_a` and `worst_point_b`.
#' @export
mio_hausdorff_distance <- function(a, b, face_samples = 0, region_a = "", region_b = "") {
  .Call(
    R_mio_hausdorff_distance, a, b, as.numeric(face_samples), as.character(region_a),
    as.character(region_b)
  )
}

#' Remove outliers from, and thin, a point cloud
#'
#' Applies up to four steps in this order, each seeing the points the one before
#' kept, to the points of `mesh`: statistical outlier removal (`statistical_k`
#' neighbours; a point whose mean neighbour distance exceeds the mean by
#' `std_ratio` standard deviations goes; Rusu et al. 2008), radius outlier removal
#' (fewer than `min_neighbors` other points within `radius`), voxel thinning (one
#' real point, the one nearest the mean, per cube of side `voxel_size`) and
#' Poisson-disk thinning (kept points at least `min_distance` apart, greedy in
#' index order). A step is off at 0 and at least one must be on. See
#' `doc/filter_points.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param statistical_k,std_ratio Statistical outlier removal.
#' @param radius,min_neighbors Radius outlier removal.
#' @param voxel_size Voxel thinning: the cube side.
#' @param min_distance Poisson-disk thinning: the minimum distance.
#' @return A list of `mesh` (the point cloud: per-point arrays gathered, Point
#'   regions following, cells dropped), `point_map` (each output point's 1-based
#'   input point), `num_removed` (named `statistical`, `radius`, `voxel`,
#'   `poisson`) and `warnings` (a character vector).
#' @export
mio_filter_points <- function(mesh, statistical_k = 0, std_ratio = 1, radius = 0,
                              min_neighbors = 4, voxel_size = 0, min_distance = 0,
                              voxel_mode = "nearest") {
  res <- .Call(
    R_mio_filter_points, mesh, as.numeric(statistical_k), as.numeric(std_ratio),
    as.numeric(radius), as.numeric(min_neighbors), as.numeric(voxel_size),
    as.numeric(min_distance), as.character(voxel_mode)
  )
  res$warnings <- if (nzchar(res$warnings)) strsplit(res$warnings, "\n", fixed = TRUE)[[1]] else character()
  res
}

#' Subsample a point cloud to an exact count budget
#'
#' Selects `count` points using `'farthest'` (farthest-point sampling), `'grid'`
#' (voxel-grid stratified), or `'random'` (without replacement). See
#' `doc/filter_points.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param count Target point count (>= 1).
#' @param method `'farthest'`, `'grid'`, or `'random'`.
#' @param seed RNG seed.
#' @param start Optional 1-based starting point index for `'farthest'`.
#' @param bounds Optional 6-element vector `c(xlo, ylo, zlo, xhi, yhi, zhi)`.
#' @param max_cells Maximum lattice cell count for `'grid'`.
#' @param record_ids Logical; attach `budget:original_point_id` when `TRUE`.
#' @return A list of `mesh`, `point_map` (1-based), and `warnings`.
#' @export
mio_subsample_points <- function(mesh, count, method = "farthest", seed = 0,
                                 start = NULL, bounds = NULL, max_cells = 16000000,
                                 record_ids = FALSE) {
  res <- .Call(
    R_mio_subsample_points, mesh, as.numeric(count), as.character(method),
    as.numeric(seed), if (is.null(start)) NULL else as.numeric(start),
    if (is.null(bounds)) NULL else as.numeric(bounds),
    as.numeric(max_cells), as.logical(record_ids)
  )
  res$warnings <- if (nzchar(res$warnings)) strsplit(res$warnings, "\n", fixed = TRUE)[[1]] else character()
  res
}

#' The nearest surface hit of a batch of rays
#'
#' Shoots every ray `origin + t * direction` (the direction is normalised, so
#' `t` is a length) at the surface cells of `mesh` -- triangles, quadrilaterals
#' and polygons, optionally one cell region -- and reports the nearest hit with
#' `0 < t <= max_distance`. A ray through a shared edge or vertex hits once.
#' See `doc/ray_queries.md`.
#'
#' @param mesh A `mio_mesh` with surface cells (a volume mesh is refused:
#'   extract its surface first).
#' @param origins A 3 x n matrix, one ray origin per column.
#' @param directions A 3 x n matrix, or a vector of three numbers for every ray.
#' @param max_distance Ignore hits farther than this; `0` for no limit.
#' @param region Restrict the surface to this named cell region; `""` for all.
#' @return A list of `hit` (logical, n), `distance` (n, `NaN` on a miss),
#'   `point` and `normal` (3 x n, unit normal on the triangle's winding side,
#'   `NaN` on a miss), `cell` (n, the 1-based input cell hit, 0 on a miss) and
#'   `num_hits`.
#' @export
mio_cast_rays <- function(mesh, origins, directions, max_distance = 0, region = "", all_hits = FALSE) {
  .Call(
    R_mio_cast_rays, mesh, as.matrix(origins), if (is.matrix(directions)) directions else as.numeric(directions),
    as.numeric(max_distance), as.character(region), as.logical(all_hits)
  )
}

#' The cell containing each point
#'
#' Reduces `mesh` to simplices (as `mio_interpolate()` does) and finds, for each
#' point, the first containing simplex in ascending order; a point on a shared
#' face belongs to the lowest-numbered cell. A weight at least `-tolerance`
#' counts as inside. Volume meshes and planar triangle meshes are located. See
#' `doc/ray_queries.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param points A 3 x n matrix, one point per column.
#' @param tolerance Barycentric containment tolerance.
#' @return A list of `cell` (n, the 1-based input cell, 0 outside), `nodes`
#'   (4 x n, the 1-based point ids of the containing simplex, 0 for none or
#'   padding), `barycentric` (4 x n) and `num_located`.
#' @export
mio_locate_points <- function(mesh, points, tolerance = 1e-12) {
  .Call(R_mio_locate_points, mesh, as.matrix(points), as.numeric(tolerance))
}

#' Mass, centre of mass and inertia of a body
#'
#' Integrates a density over the volume cells of a mesh, over the body a closed
#' triangle or polygon surface encloses, or (with `thickness`) over a shell,
#' and reports the mass, centre of mass, inertia tensor, principal moments and
#' axes and radii of gyration for the whole selection and for every named cell
#' region. See `doc/mass_properties.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param density Density of every cell.
#' @param density_array Name of a scalar `cell_data` array of per-cell
#'   densities, replacing `density`; `""` uses `density`.
#' @param region Restrict the total to this named cell region; `""` for all.
#' @param thickness Above zero, surface cells are a shell of this thickness.
#' @param about `"centroid"` (default) or `"origin"`: the point the inertia
#'   tensor is taken about.
#' @return A list of `kind` (`"solid"` or `"shell"`), `total` (a list of `name`,
#'   `num_cells`, `measure`, `mass`, `centre`, `inertia` (`xx yy zz xy yz zx`),
#'   `principal_moments` (ascending), `principal_axes` (a 3 x 3 matrix with one
#'   axis per column) and `gyration_radii`), `regions` (a list of such lists,
#'   one per named cell region) and `warnings` (a character vector).
#' @export
mio_mass_properties <- function(mesh, density = 1, density_array = "", region = "",
                                thickness = 0, about = c("centroid", "origin")) {
  about <- match.arg(about)
  res <- .Call(
    R_mio_mass_properties, mesh, as.numeric(density), as.character(density_array),
    as.character(region), as.numeric(thickness), if (about == "origin") 1L else 0L
  )
  res$warnings <- if (nzchar(res$warnings)) strsplit(res$warnings, "\n", fixed = TRUE)[[1]] else character()
  res
}

#' Repair a surface mesh's orientation, holes and pinched vertices
#'
#' Surface repair beyond `mio_clean()`: weld (opt-in) -> triangulate (blocks
#' 1:1) -> split bowties (a vertex whose triangle star is edge-disconnected is
#' duplicated, geometry unchanged) -> orient by the topological half-edge rule
#' per connected component (two triangles sharing an edge agree iff they
#' traverse it in opposite directions -- exact, where a normal test fails
#' across a crease) -> fan-fill boundary loops of at most `max_hole_edges`
#' edges, wound to agree with the surrounding surface -> orient closed
#' components outward. Adapted from NVIDIA PhysicsNeMo's `mesh.repair`.
#'
#' Lower-dimensional blocks ride along; fill triangles land in one trailing
#' `triangle` block (only when there is one). Non-manifold *edges* are counted,
#' never split or crossed. The C++ index maps are not exposed on the flat ABI.
#'
#' @param mesh A `mio_mesh` (surface only; a volume block is refused naming
#'   `extract_surface`, a higher-order one naming `linearize`).
#' @param fix_orientation Rewind triangles so neighbours agree (`TRUE`).
#' @param orient_outward Flip closed components with a negative volume (`TRUE`).
#' @param fill_holes Fan-fill boundary loops (`TRUE`).
#' @param split_non_manifold Duplicate bowtie vertices (`TRUE`).
#' @param max_hole_edges Longest loop still filled (`10`); `<= 0` means no limit.
#' @param weld_tolerance Weld coincident points within this distance first;
#'   `0` (the default) skips the weld.
#' @param record_provenance Attach `repair:parent_point` and `repair:hole`.
#' @return A list of `mesh`, `quality_before`, `quality_after` (each a list of
#'   `boundary_edges`, `non_manifold_edges`, `inconsistent_pairs`,
#'   `degenerate_triangles`, `watertight`) and the counters `num_flipped`,
#'   `num_components`, `largest_component`, `num_oriented_outward`,
#'   `num_unorientable`, `num_vertices_split`, `num_holes_detected`,
#'   `num_holes_filled`, `num_holes_skipped`, `num_faces_added`,
#'   `num_points_added`, `points_welded`.
#' @param fill_style How a hole is filled (roadmap 7.8.6): `"fan"` (one
#'   centroid point), `"flat"` (minimum-area, refined, membrane-faired) or
#'   `"curved"` (thin-plate-faired, continuing the surface's curvature).
#' @param orient `"none"`, `"consistent"` or `"outward"`, in place of the two
#'   orientation flags; `"outward"` also turns a cavity's wall inward.
#' @param max_hole_size Leave holes above this fraction of the bounding-box
#'   diagonal open; `0` means no limit.
#' @param refine Let `"flat"` and `"curved"` patches add points.
#' @export
mio_repair <- function(mesh, fix_orientation = TRUE, orient_outward = TRUE,
                       fill_holes = TRUE, split_non_manifold = TRUE,
                       max_hole_edges = 10, weld_tolerance = 0.0,
                       record_provenance = FALSE, fill_style = "fan",
                       orient = "", max_hole_size = 0, refine = TRUE) {
  turn <- match(orient, c("", "none", "consistent", "outward"))
  if (is.na(turn)) stop("meshio++: repair: orient must be none, consistent or outward")
  style <- match(fill_style, c("fan", "flat", "curved"))
  if (is.na(style)) stop("meshio++: repair: fill_style must be fan, flat or curved")
  .Call(
    R_mio_repair, mesh, isTRUE(fix_orientation), isTRUE(orient_outward),
    isTRUE(fill_holes), isTRUE(split_non_manifold), as.numeric(max_hole_edges),
    as.numeric(weld_tolerance), isTRUE(record_provenance), as.integer(style - 1L),
    as.integer(turn - 1L), as.numeric(max_hole_size), isTRUE(refine)
  )
}

#' Project a mesh's points onto a target surface (shrinkwrap)
#'
#' `x' = x + w (p + offset n - x)` with `p` the closest point on the target
#' surface and `n` the unit pseudonormal of the hit FEATURE (the bisector at a
#' crease, not the selected triangle's normal) -- one projection, no
#' iteration, no self-intersection guard, as in NVIDIA PhysicsNeMo's
#' `mesh.shrinkwrap`. Every point of `mesh` moves whatever cells it carries;
#' only `target` must be a surface (quads and polygons are fanned). A point
#' farther than `max_distance` from the target is left alone and counted.
#' Connectivity, data, regions and property sets pass through verbatim.
#'
#' @param mesh The `mio_mesh` whose points move.
#' @param target The surface `mio_mesh` to project onto.
#' @param offset Signed offset along the feature pseudonormal.
#' @param max_distance Leave points farther than this alone; `<= 0` means unlimited.
#' @param weights Name of a `(n,)` point-data array on the source: nonzero
#'   selects, a fractional value blends. `""` (default) moves every point.
#' @param target_region Restrict the target to this named cell region.
#' @param normal_weight `"angle"` (default) or `"area"` vertex-pseudonormal weighting.
#' @param record_distance Attach `shrinkwrap:distance`.
#' @param record_closest_cell Attach `shrinkwrap:closest_cell`.
#' @return A list of `mesh`, `quality` (the target's), `num_projected`,
#'   `num_missed`, `num_skipped` and `max_displacement`.
#' @export
mio_shrinkwrap <- function(mesh, target, offset = 0.0, max_distance = 0.0,
                           weights = "", target_region = "",
                           normal_weight = "angle", record_distance = FALSE,
                           record_closest_cell = FALSE) {
  .Call(
    R_mio_shrinkwrap, mesh, target, as.numeric(offset), as.numeric(max_distance),
    as.character(weights), as.character(target_region), as.character(normal_weight),
    isTRUE(record_distance), isTRUE(record_closest_cell)
  )
}

#' Sobolev (Helmholtz-filtered) deformation
#'
#' Solves `(M + l^2 K) u = M d` over the mesh's own P1 finite-element
#' operators -- `K` the stiffness matrix from the simplex edge Gram matrix,
#' `M` the uniform mean lumped vertex mass, matrix-free Jacobi-preconditioned
#' conjugate gradients -- and moves the points by `u`: a screened-Poisson
#' low-pass filter of the raw displacement `d` whose cutoff wavelength is
#' `length_scale`, as in NVIDIA PhysicsNeMo's `mesh.sobolev_deform`. Every
#' top-dimensional block must be a linear simplex (`line`, `triangle`,
#' `tetra`); lower-dimensional blocks ride along. Nothing is pinned by default
#' (a constant displacement is preserved exactly). Non-convergence is
#' reported, never raised: the last iterate is returned.
#'
#' @param mesh A `mio_mesh`.
#' @param array Name of the `(n, dim)` point-data displacement array.
#' @param length_scale The smoothing length; `0` applies the raw field at free points.
#' @param fixed_points_array Name of a point-data array whose nonzero entries
#'   pin their point (`""` pins nothing this way). Note R writes point data as
#'   `Float64`, which this accepts.
#' @param fix_boundary Also pin every point on a boundary facet.
#' @param record_filtered Attach `sobolev:displacement`.
#' @param max_iterations Conjugate-gradient cap (`128`).
#' @param tolerance Relative residual tolerance (`1e-10`).
#' @return A list of `mesh`, `num_iterations`, `residual`, `converged`,
#'   `num_fixed`, `num_isolated` and `max_displacement`.
#' @export
mio_sobolev_deform <- function(mesh, array, length_scale, fixed_points_array = "",
                               fix_boundary = FALSE, record_filtered = FALSE,
                               max_iterations = 128L, tolerance = 1e-10) {
  .Call(
    R_mio_sobolev_deform, mesh, as.character(array), as.numeric(length_scale),
    as.character(fixed_points_array), isTRUE(fix_boundary), isTRUE(record_filtered),
    as.integer(max_iterations), as.numeric(tolerance)
  )
}

#' Retetrahedralize a volume mesh (or a closed surface) by isosurface stuffing
#'
#' The volumetric sibling of [mio_remesh()], generating an entirely new tet
#' mesh (no point/cell maps, `point_data`/`cell_data`/named regions dropped,
#' `field_data` carried) rather than working on the input's own cells. Unlike
#' `mio_remesh`, `mesh` may be a VOLUME mesh directly (its boundary is
#' extracted internally) as well as a closed surface.
#'
#' Exactly one of `resolution`/`cell_size` must be given, sizing a
#' body-centered cubic (BCC) lattice. `method = "stuffing"` (the default) fills
#' the cut cells from the paper's stencils, so every dihedral angle lies between
#' 10.7 and 164.8 degrees and the boundary is closed and manifold.
#' `method = "cut"` (the default before v24.0.0) warps the lattice and cuts it,
#' where `warp_fraction` trades a chance of non-manifold boundary edges
#' (`num_non_manifold_edges`) for better boundary tetrahedra. See
#' `doc/remesh_volume.md`.
#'
#' Attribution: implemented from the PUBLISHED DESCRIPTION of Labelle &
#' Shewchuk, "Isosurface Stuffing" (SIGGRAPH 2007) only -- neither the
#' paper's own reference implementation (Stellar) nor TetGen (AGPL-3.0) is
#' read or vendored here. See `doc/remesh_volume.md`.
#'
#' @param mesh A `mio_mesh` (volume mesh, or closed surface).
#' @param resolution Cell counts `c(nx, ny, nz)` of the root lattice; exactly
#'   one of `resolution`/`cell_size` must be given.
#' @param cell_size Cubic cell size of the root lattice.
#' @param bounds Explicit `c(xlo, ylo, zlo, xhi, yhi, zhi)`; `NULL` uses the
#'   surface's own bounding box.
#' @param padding Padding added to every side, in world units.
#' @param padding_relative Padding added to every side, as a fraction of the
#'   bounding-box diagonal (default `0.1`).
#' @param max_cells Refuse to generate a root lattice above this many cells.
#' @param max_tets Refuse an output with more tets than this (checked after
#'   cutting; unlike `max_cells`, no "lifts the limit" value).
#' @param warp_fraction Fraction of a lattice vertex's own shortest incident
#'   edge length within which it may be warped onto the surface; `0`
#'   disables warping (default `0.35`; `method = "cut"` only).
#' @param sign How lattice vertices are classified inside/outside:
#'   `"pseudonormal"` (default) or `"winding-number"`.
#' @param watertight_check What to do about an input surface that is not
#'   watertight: `"off"`, `"warn"` (default) or `"error"`.
#' @param surface_region Restrict the surface to a named `Cell` region;
#'   `""` (default) is all of it.
#' @param grid_cell_size Ignored: it sized the search grid that a
#'   bounding-volume hierarchy replaced. Kept so existing calls still work.
#' @param max_winding_work Refuse a `"winding-number"` query above this cost.
#' @param method `"stuffing"` (default) or `"cut"`.
#' @return A list of `mesh`, `num_tets`, `num_vertices_warped`,
#'   `num_tets_rejected`, `num_non_manifold_edges`, `input_quality` (the
#'   verdict for the INPUT surface, not the output), `num_warp_refused`,
#'   `min_dihedral` and `max_dihedral`.
#' @export
mio_remesh_volume <- function(mesh, resolution = NULL, cell_size = 0, bounds = NULL,
                              padding = 0, padding_relative = 0.1, max_cells = 20000000,
                              max_tets = 20000000, warp_fraction = 0.35,
                              sign = "pseudonormal", watertight_check = "warn",
                              surface_region = "", grid_cell_size = 0,
                              max_winding_work = 2e9, method = "stuffing") {
  signs <- c(unsigned = 0L, pseudonormal = 1L, `winding-number` = 2L)
  checks <- c(off = 0L, warn = 1L, error = 2L)
  if (!sign %in% names(signs)) stop("unknown sign '", sign, "'")
  if (!watertight_check %in% names(checks)) {
    stop("unknown watertight check '", watertight_check, "'")
  }
  .Call(
    R_mio_remesh_volume, mesh,
    if (is.null(resolution)) numeric(0) else as.numeric(resolution),
    as.numeric(cell_size),
    if (is.null(bounds)) numeric(0) else as.numeric(bounds),
    as.numeric(padding), as.numeric(padding_relative), as.numeric(max_cells),
    as.numeric(max_tets), as.numeric(warp_fraction), signs[[sign]],
    checks[[watertight_check]], as.character(surface_region),
    as.numeric(grid_cell_size), as.numeric(max_winding_work), as.character(method)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_merge <- function(meshes, weld = FALSE, atol = 1e-12, source_tag = TRUE,
                      data_policy = "intersection", drop_duplicate_cells = FALSE) {
  policy <- switch(data_policy,
    intersection = 0L, fill = 1L,
    stop("`data_policy` must be \"intersection\" or \"fill\"")
  )
  .Call(
    R_mio_merge, meshes, isTRUE(weld), as.numeric(atol), isTRUE(source_tag),
    policy, isTRUE(drop_duplicate_cells)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_merge_partitions <- function(pieces, drop_ghosts = TRUE) {
  .Call(R_mio_merge_partitions, pieces, isTRUE(drop_ghosts))
}

#' @rdname mio_extract_surface
#' @export
mio_interpolate <- function(source, target, method = "nearest", arrays = NULL,
                            extrapolate = FALSE, default_value = 0,
                            on_conflict = "error") {
  .Call(
    R_mio_interpolate, source, target, as.character(method),
    if (is.null(arrays)) NULL else as.character(arrays), isTRUE(extrapolate),
    as.numeric(default_value), as.character(on_conflict)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_conservative_interpolate <- function(source, target, arrays = NULL,
                                         default_value = 0, on_conflict = "error") {
  .Call(
    R_mio_conservative_interpolate, source, target,
    if (is.null(arrays)) NULL else as.character(arrays),
    as.numeric(default_value), as.character(on_conflict)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_undo_green <- function(coarse, fine) {
  .Call(R_mio_undo_green, coarse, fine)
}

#' @rdname mio_extract_surface
#' @export
mio_meshes_equal <- function(a, b, atol = 0, rtol = 0, unordered = FALSE) {
  .Call(R_mio_meshes_equal, a, b, as.numeric(atol), as.numeric(rtol), isTRUE(unordered))
}

#' @rdname mio_extract_surface
#' @export
mio_diff <- function(a, b, atol = 0, rtol = 0, unordered = FALSE) {
  .Call(R_mio_diff, a, b, as.numeric(atol), as.numeric(rtol), isTRUE(unordered))
}

#' @rdname mio_extract_surface
#' @export
mio_stats <- function(mesh) .Call(R_mio_stats, mesh)

#' @rdname mio_extract_surface
#' @export
mio_compute_bandwidth <- function(mesh) .Call(R_mio_compute_bandwidth, mesh)

#' @rdname mio_extract_surface
#' @export
mio_reorder <- function(mesh, method = "rcm") {
  .Call(R_mio_reorder, mesh, as.character(method))
}

#' @rdname mio_extract_surface
#' @export
mio_split <- function(mesh, by = "type", tag_name = NULL) {
  .Call(R_mio_split, mesh, as.character(by), tag_name)
}

#' @rdname mio_extract_surface
#' @export
mio_convert_cells <- function(mesh, convert_mode, record_parent_ids = FALSE,
                              order = 0L, full = FALSE) {
  .Call(
    R_mio_convert_cells, mesh, as.character(convert_mode),
    isTRUE(record_parent_ids), as.integer(order), isTRUE(full)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_subdivide <- function(mesh, record_parent_ids = FALSE) {
  .Call(R_mio_subdivide, mesh, isTRUE(record_parent_ids))
}

#' @rdname mio_extract_surface
#' @export
mio_agglomerate <- function(mesh, target_group_size = 8, merge_coplanar_faces = FALSE,
                            coplanar_angle = 1, min_sphericity = 0) {
  .Call(
    R_mio_agglomerate, mesh, as.numeric(target_group_size), isTRUE(merge_coplanar_faces),
    as.numeric(coplanar_angle), as.numeric(min_sphericity)
  )
}

#' Tetrahedral <-> polyhedral conversion
#'
#' `mio_tet_to_poly()` converts a tetrahedral mesh into its polyhedral (median)
#' dual: one polyhedron per vertex, bounded by the ring of tetrahedron and
#' triangle centroids around each edge leaving it and, on the boundary, by its
#' share of the boundary triangles, fused while their normals differ by at most
#' `feature_angle` degrees (so feature edges and corners survive). A vertex on
#' an interface between tetra blocks gets one cell per block. Each tetra block
#' becomes a polyhedron block and each triangle block a polygon block; any other
#' block is dropped. `mio_poly_to_tet()` decomposes a polyhedral mesh into
#' tetrahedra like `mio_convert_cells(mesh, "simplexify")`, except that a
#' polyhedron that already is a tetrahedron becomes that one tetra.
#'
#' @param mesh A mesh handle.
#' @param feature_angle Degrees in `[0, 180)`; boundary triangles whose normals
#'   differ by more start a new dual boundary face (default 1).
#' @param point_data_to_cell_data Also copy each vertex's point data onto its
#'   dual cells as cell data.
#' @param record_vertex_ids Attach the `dual:vertex` cell-data array (0-based
#'   vertex ids).
#' @param dual `"median"` (default) or `"voronoi"`: the vertices' Voronoi cells,
#'   clipped by the skin and the interfaces, whose shared faces are orthogonal
#'   to the line of their vertices.
#' @param collapse_edges For the Voronoi dual: collapse the edges shorter than
#'   this share of the tetrahedra's median edge, in `[0, 0.5]` (default 0).
#' @param record_parent_ids Attach the `convert:parent_cell` cell-data array.
#' @return `mio_tet_to_poly()`: a list with `mesh`, `vertex_map` (1-based, one
#'   entry per output cell), `num_new_points`, `num_boundary_faces`,
#'   `num_split_vertices` and, about the Voronoi dual, `num_parts`,
#'   `num_non_convex`, `num_collapsed_edges` and `max_tilt_deg`.
#'   `mio_poly_to_tet()`: a list with `mesh`, `point_map`, `cell_maps`,
#'   `num_exact_tets` and `num_fanned_cells`.
#' @export
mio_tet_to_poly <- function(mesh, feature_angle = 1, point_data_to_cell_data = FALSE,
                            record_vertex_ids = FALSE, dual = "median",
                            collapse_edges = 0) {
  .Call(
    R_mio_tet_to_poly, mesh, as.numeric(feature_angle),
    isTRUE(point_data_to_cell_data), isTRUE(record_vertex_ids),
    as.character(dual), as.numeric(collapse_edges)
  )
}

#' @rdname mio_tet_to_poly
#' @export
mio_poly_to_tet <- function(mesh, record_parent_ids = FALSE) {
  .Call(R_mio_poly_to_tet, mesh, isTRUE(record_parent_ids))
}

#' @rdname mio_extract_surface
#' @param cells global (block-major) **1-based** cell indices to refine. At most
#'   one of `cells`, `region` and `where_array` may be given; with none, every
#'   cell is refined.
#' @param region name of a region to refine. A cell region selects its own cells;
#'   a point region selects every cell with any node in it; a side region is an
#'   error.
#' @param where_array name of a scalar `cell_data` array to threshold, with
#'   `where_op` one of `"<"`, `"<="`, `">"`, `">="`, `"=="`, `"!="` and
#'   `where_value` the right-hand side. A non-finite value never matches.
#' @param where_op,where_value the predicate's comparison and threshold.
#' @param closure how to resolve the hanging nodes a partial refinement leaves:
#'   `"redgreen"` (default) keeps the extra refinement local, `"propagate"` is
#'   defined for every cell type but converges to uniform refinement of the whole
#'   edge-connected component, and `"balanced"` keeps the hanging nodes and only
#'   enforces 2:1 balance (the output is then **not** conforming; the constrained
#'   nodes come back in `refine:hanging`); `"mixed_green"` closes quadrilaterals
#'   locally into triangles and hexahedra into a pyramid/tetrahedron transition.
#' @param record_levels attach the `refine:level` `cell_data` array.
#' @param record_hierarchy attach the `refine:cell_id`/`refine:parent_id`
#'   `cell_data` arrays -- the persistent parent/child hierarchy a multigrid
#'   caller resolves across the sequence of meshes it keeps ("a link between
#'   two meshes, not a tree inside one"): an unsplit cell keeps its id and is
#'   its own parent; a split cell's children each get a fresh id and carry the
#'   parent's id. An input already carrying `refine:cell_id` is updated
#'   whatever this says. Also forces `refine:entity` to be attached even when
#'   the closure leaves no hanging node, since it already records the coarse
#'   corners each new fine node is the mean of -- the multigrid prolongation
#'   weights, which `"redgreen"`/`"propagate"` would otherwise never expose.
#' @param undo_green_first undo the input's green closures first (the
#'   single-mesh `mio_undo_green_fine`), so an adaptive loop re-refines from
#'   their parents.
#' @export
mio_refine <- function(mesh, levels = 1L, record_parent_ids = FALSE,
                       cells = NULL, region = NULL, where_array = NULL,
                       where_op = "<", where_value = 0,
                       closure = "redgreen", record_levels = FALSE,
                       record_hierarchy = FALSE, undo_green_first = FALSE) {
  .Call(
    R_mio_refine, mesh, as.integer(levels), isTRUE(record_parent_ids),
    cells, region, where_array, where_op, as.numeric(where_value),
    closure, isTRUE(record_levels), isTRUE(record_hierarchy),
    isTRUE(undo_green_first)
  )
}

#' Tessellate the curved cells of a mesh
#'
#' Isoparametric tessellation: every `triangle6`, `quad8`, `quad9`, `tetra10`
#' or `hexahedron27` cell is sampled on a reference lattice and mapped through
#' its own quadratic shape functions; curved surface cells become one
#' `triangle` block and curved volume cells one `tetra` block, after the
#' pass-through blocks. Every other cell passes through unchanged. Cells that
#' share an edge or a face share its points, so the output is conforming. See
#' `doc/tessellation.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param levels Divisions per axis for `quad8`/`quad9`/`hexahedron27`, or
#'   recursive splits for `triangle6`/`tetra10` (`2^levels` per edge); >= 0.
#' @param curved `FALSE` passes every cell through unchanged.
#' @param fields Interpolate point data and copy cell data onto the output.
#' @param record_stencil Also store the `(num_points, 27)` point data
#'   `tessellate:stencil` and `tessellate:weights`.
#' @return A list of `mesh` (with point data `tessellate:source_point`, the
#'   0-based source point or -1, and cell data `tessellate:source_cell` and
#'   `tessellate:sub_index`), `num_source_points`, `num_source_cells`,
#'   `num_curved_source_cells`, `num_pass_through_source_cells`, `num_points`,
#'   `num_cells`, `num_boundary_facets`, `num_interior_facets` and
#'   `num_facets_with_bad_count` (zero for a conforming tessellation).
#' @export
mio_tessellate <- function(mesh, levels = 2, curved = TRUE, fields = TRUE,
                           record_stencil = FALSE) {
  .Call(
    R_mio_tessellate, mesh, as.numeric(levels), isTRUE(curved), isTRUE(fields),
    isTRUE(record_stencil)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_decimate <- function(mesh, ratio = -1, target_faces = -1, max_error = -1,
                         placement = "optimal", preserve_boundary = TRUE,
                         preserve_features = TRUE, feature_angle = 30, frozen = NULL,
                         max_deviation = -1, coverage = 0.999, max_faces = -1) {
  res <- .Call(
    R_mio_decimate, mesh, as.numeric(ratio), as.numeric(target_faces),
    as.numeric(max_error), as.character(placement), isTRUE(preserve_boundary),
    isTRUE(preserve_features), as.numeric(feature_angle), frozen,
    as.numeric(max_deviation), as.numeric(coverage), as.numeric(max_faces)
  )
  res$deviation_met <- res$deviation_met != 0
  res
}

#' @rdname mio_extract_surface
#' @export
mio_decimate_volume <- function(mesh, ratio = -1, target_cells = -1, max_error = -1,
                                placement = "optimal", preserve_boundary = FALSE,
                                preserve_features = TRUE, feature_angle = 30, frozen = NULL) {
  .Call(
    R_mio_decimate_volume, mesh, as.numeric(ratio), as.numeric(target_cells),
    as.numeric(max_error), as.character(placement), isTRUE(preserve_boundary),
    isTRUE(preserve_features), as.numeric(feature_angle), frozen
  )
}

#' @rdname mio_extract_surface
#' @export
mio_partition <- function(mesh, nparts, method = "auto", imbalance = 0.03,
                          partition_mode = "eco", seed = 0L, record_ids = FALSE,
                          ghost_layers = 0L, weights = NULL, connected_parts = FALSE) {
  .Call(
    R_mio_partition, mesh, as.integer(nparts), as.character(method),
    as.numeric(imbalance), as.character(partition_mode), as.integer(seed),
    isTRUE(record_ids), as.integer(ghost_layers), weights, isTRUE(connected_parts)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_partition_labels <- function(mesh, nparts, method = "auto", imbalance = 0.03,
                                 partition_mode = "eco", seed = 0L, weights = NULL) {
  .Call(
    R_mio_partition_labels, mesh, as.integer(nparts), as.character(method),
    as.numeric(imbalance), as.character(partition_mode), as.integer(seed),
    weights, mio_num_cells(mesh)
  )
}

# --- data operations ----------------------------------------------------------

#' Data operations
#'
#' These act on a mesh's point, cell and field data arrays and **never touch
#' geometry**: points, connectivity and block order come through bit-identical.
#'
#' The combined `data_manage` of the C++ API is not exposed across the C ABI (a
#' documented gap); `mio_data_drop()`, `mio_data_keep()` and
#' `mio_data_rename()` compose to the same effect.
#'
#' @param mesh A `mio_mesh` object.
#' @param location One of `"point"`, `"cell"`, `"field"`.
#' @param names Array names. `NULL` or `character(0)` means "every array at that
#'   location" for the averaging and conditioning entry points, and "nothing"
#'   for `mio_data_drop()`.
#' @param ignore_missing Skip names that do not exist.
#' @param from,to Old and new array names.
#' @param suffix Write to `name + suffix` instead of in place.
#' @param weight `"uniform"` or `"measure"` (weight by cell measure).
#' @param expression An elementwise expression over the arrays at `location`.
#'   The grammar accepts `+ - * /`, unary minus, parentheses, numeric literals,
#'   array names and the functions `abs`, `sqrt`, `min`, `max` and `norm`.
#'   Nothing else is evaluated: there is no arbitrary-code path.
#' @param output_name Name of the array to create.
#' @param overwrite Allow replacing an existing array.
#' @param cond_mode `"clamp"`, `"normalize"` or `"standardize"`.
#' @param lo,hi Clamp bounds, or the normalize target range.
#' @param scope `"component"` (each trailing component independently) or
#'   `"magnitude"` (rescale whole rows, preserving direction).
#' @param nan_policy `"ignore"`, `"replace"` or `"fail"`. Non-finite values are
#'   always excluded from reductions regardless.
#' @param nan_replacement Used when `nan_policy` is `"replace"`.
#' @param outputs Any of `"mises"`, `"principal"`, `"hydrostatic"`,
#'   `"deviatoric"`; `NULL` or `character(0)` means all four.
#' @param prefix Prepended to every output array's name.
#' @return A new `mio_mesh`, except `mio_data_info()`, which returns a list of
#'   per-array summaries.
#' @export
mio_data_drop <- function(mesh, location, names, ignore_missing = FALSE) {
  .Call(
    R_mio_data_drop, mesh, .mio_location(location),
    if (is.null(names)) NULL else as.character(names), isTRUE(ignore_missing)
  )
}

#' @rdname mio_data_drop
#' @export
mio_data_keep <- function(mesh, location, names, ignore_missing = FALSE) {
  .Call(
    R_mio_data_keep, mesh, .mio_location(location),
    if (is.null(names)) NULL else as.character(names), isTRUE(ignore_missing)
  )
}

#' @rdname mio_data_drop
#' @export
mio_data_rename <- function(mesh, location, from, to) {
  .Call(
    R_mio_data_rename, mesh, .mio_location(location), as.character(from),
    as.character(to)
  )
}

#' Convert sets and integer data
#'
#' Convert point/cell region-backed sets into scalar integer labels, or one
#' scalar integer field into sets. Both return a new mesh. Labels are zero-based
#' (not indices): later overlapping sets win; uncovered entities have label -1.
#' Side regions, geometry, unrelated data and property sets are preserved.
#' @param mesh A `mio_mesh` object.
#' @param location One of `"point"`, `"cell"`.
#' @param data_name Output field name, or `NULL` to join set names.
#' @param join_char Separator used when joining set names.
#' @param order Every set name exactly once, or `NULL` for native region-name order.
#' @param key Source scalar integer field to convert and remove.
#' @return A new `mio_mesh`.
#' @export
mio_sets_to_data <- function(mesh, location, data_name = NULL, join_char = "-", order = NULL) {
  .Call(R_mio_sets_to_data, mesh, .mio_location(location), data_name,
        as.character(join_char), if (is.null(order)) NULL else as.character(order))
}

#' @rdname mio_sets_to_data
#' @export
mio_data_to_sets <- function(mesh, location, key) {
  .Call(R_mio_data_to_sets, mesh, .mio_location(location), as.character(key))
}

#' @rdname mio_data_drop
#' @export
mio_data_point_to_cell <- function(mesh, names = NULL, suffix = NULL) {
  .Call(
    R_mio_data_point_to_cell, mesh,
    if (is.null(names)) NULL else as.character(names), suffix
  )
}

#' @rdname mio_data_drop
#' @export
mio_data_cell_to_point <- function(mesh, names = NULL, weight = "uniform",
                                   suffix = NULL) {
  w <- switch(weight,
    uniform = 0L, measure = 1L,
    stop("`weight` must be \"uniform\" or \"measure\"")
  )
  .Call(
    R_mio_data_cell_to_point, mesh,
    if (is.null(names)) NULL else as.character(names), w, suffix
  )
}

#' @rdname mio_data_drop
#' @export
mio_data_calc <- function(mesh, expression, output_name, location = "point",
                          overwrite = FALSE) {
  .Call(
    R_mio_data_calc, mesh, as.character(expression), .mio_location(location),
    as.character(output_name), isTRUE(overwrite)
  )
}

#' @rdname mio_data_drop
#' @export
mio_data_condition <- function(mesh, location, names = NULL, cond_mode = "clamp",
                               lo = 0, hi = 1, scope = "component",
                               nan_policy = "ignore", nan_replacement = 0,
                               suffix = NULL) {
  md <- switch(cond_mode,
    clamp = 0L, normalize = 1L, standardize = 2L,
    stop("`cond_mode` must be \"clamp\", \"normalize\" or \"standardize\"")
  )
  sc <- switch(scope,
    component = 0L, magnitude = 1L,
    stop("`scope` must be \"component\" or \"magnitude\"")
  )
  np <- switch(nan_policy,
    ignore = 0L, replace = 1L, fail = 2L,
    stop("`nan_policy` must be \"ignore\", \"replace\" or \"fail\"")
  )
  .Call(
    R_mio_data_condition, mesh, .mio_location(location),
    if (is.null(names)) NULL else as.character(names), md, as.numeric(lo),
    as.numeric(hi), sc, np, as.numeric(nan_replacement), suffix
  )
}

#' @rdname mio_data_drop
#' @export
mio_data_info <- function(mesh) .Call(R_mio_data_info, mesh)

#' @rdname mio_data_drop
#' @export
mio_tensor_invariants <- function(mesh, location, names = NULL, outputs = NULL,
                                  prefix = NULL, suffix = NULL, overwrite = TRUE) {
  flags <- c(
    mises = 1L, principal = 2L, hydrostatic = 4L, deviatoric = 8L,
    trace = 16L, determinant = 32L, invariants = 64L, inverse = 128L,
    eigenvectors = 256L
  )
  mask <- if (is.null(outputs) || length(outputs) == 0) {
    15L
  } else {
    unmatched <- setdiff(outputs, names(flags))
    if (length(unmatched) > 0) {
      stop(
        "`outputs` entries must be \"mises\", \"principal\", \"hydrostatic\", ",
        "\"deviatoric\", \"trace\", \"determinant\", \"invariants\", \"inverse\" or \"eigenvectors\", ",
        "got \"", unmatched[1], "\""
      )
    }
    Reduce(bitwOr, flags[outputs])
  }
  .Call(
    R_mio_tensor_invariants, mesh, .mio_location(location),
    if (is.null(names)) NULL else as.character(names), as.integer(mask),
    prefix, suffix, isTRUE(overwrite)
  )
}

#' Cell-measure-weighted field integration
#'
#' Total/mean of one or more `cell_data` arrays, weighted by each cell's own
#' length/area/volume -- [mio_gradient()]'s integration counterpart
#' (`mio_gradient` differentiates a field, this integrates one). A cell whose
#' measure is not computable (ragged, unsupported type, or degenerate), or
#' whose value is non-finite in a given component, is excluded from that
#' component's numerator *and* denominator, never given a fallback weight.
#' Reported for the whole mesh (`domain`) and independently for every named
#' Cell region (`regions`) -- a cell in two regions contributes fully to
#' both, one in none contributes to neither. A `point_data`-only name fails,
#' naming [mio_data_point_to_cell()] as the fix. See
#' `doc/field_integration.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param names `cell_data` array names to integrate, or `NULL` for every
#'   `cell_data` array.
#' @return A list of per-array summaries, each with `name`, `num_components`,
#'   `domain` (`num_cells`, `num_skipped`, and a `num_components x 4`
#'   `total`/`mean`/`domain_measure`/`num_nan` `components` matrix) and
#'   `regions` (a list of the same shape, one per named Cell region present).
#' @export
mio_data_integrate <- function(mesh, names = NULL) {
  .Call(R_mio_data_integrate, mesh, if (is.null(names)) NULL else as.character(names))
}

# --- transient (time-series) XDMF writing -------------------------------------

#' Read and write a format's side channel
#'
#' Some formats carry content a mesh cannot hold: MDPA's top-level tables,
#' geometries, `Mesh` blocks, sub-model-part data and blocks such as
#' `Constraints`. [mio_read()] refuses such a file by name (or, with
#' `lenient = TRUE`, skips the content); `mio_read_with_info()` keeps it in a
#' `mio_format_info` handle that `mio_write_with_info()` puts back.
#' Gmsh periodic files also require this channel (even with `lenient = TRUE`);
#' [mio_gmsh_info()] copies their links and 4.1 bounding-entity tags.
#'
#' `mio_mdpa_info()` **copies** an MDPA side channel into plain R values: a
#' list with `properties` (`id`, `values`), `entity_names` (`name`,
#' `is_condition`), `skipped`, `model_part_data` (a named list of the
#' non-numeric entries), `tables` (`header`, `values` as a `(rows, columns)`
#' matrix), `geometries` (`name`, `type`, 1-based `connectivity` as a
#' `(nodes_per_geometry, num_geometries)` matrix, `ids`), `mesh_blocks` (`id`,
#' `data`, 1-based `nodes`, `element_ids`, `condition_ids`), `submodelparts`
#' (`name`, `data`, `tables`, `geometry_ids`, `constraint_ids`) and `raw_blocks` (`header`, `body`,
#' `terminator`). File ids stay as the file spelled them; they arrive as
#' `double`, since R has no native 64-bit integer.
#'
#' The handle is an external pointer with a registered finalizer, like
#' [mio_mesh()]; `mio_format_info_release()` frees it immediately and is
#' idempotent.
#'
#' @param path Path of the file to read or write.
#' @param format Explicit format name, or `NULL` to infer it.
#' @param lenient Skip (with a warning) what not even the side channel holds.
#' @param deflection STEP and IGES: the chordal deflection of the
#'   triangulation, as a length; at most 0 is automatic.
#' @param angular_deflection STEP and IGES: the angular deflection, in radians.
#' @param heal STEP and IGES: heal the shape before it is extracted
#'   (`ShapeFix_Shape`, then sewing at `sew_tolerance`). The report is the
#'   `"heal"` member of the B-rep's file-level JSON (`mio_brep_info()`).
#' @param sew_tolerance STEP and IGES: the sewing tolerance, as a length; at
#'   most 0 is automatic when healing, and a positive value sews without `heal`.
#' @param geometry STEP: `"brep"`, which needs OpenCASCADE, `"tessellated"`, the
#'   triangles an AP242 file stores, or `"auto"`, the first when the file holds a
#'   B-rep and the build has OpenCASCADE.
#' @param mesh A `mio_mesh`.
#' @param info A `mio_format_info`, or `NULL` (then `mio_write_with_info()` is
#'   exactly [mio_write()]).
#' @param x A `mio_format_info` object.
#' @param ... Ignored.
#' @return `mio_read_with_info()` returns `list(mesh = , info = )`, `info`
#'   being `NULL` for a format with no side channel. `mio_mdpa_info()` returns
#'   the list described above; `mio_format_info_format()` the format name;
#'   `mio_format_info_is_open()` a single logical; the others `NULL`, invisibly.
#' @examples
#' \dontrun{
#' r <- mio_read_with_info("model.mdpa")
#' length(mio_mdpa_info(r$info)$geometries)
#' mio_write_with_info(r$mesh, r$info, "copy.mdpa")
#' }
#' @export
mio_read_with_info <- function(path, format = NULL, lenient = FALSE, deflection = 0,
                               angular_deflection = 0.5, heal = FALSE, sew_tolerance = 0,
                               geometry = c("auto", "brep", "tessellated")) {
  geometry <- match.arg(geometry)
  .Call(R_mio_read_with_info, as.character(path), format, isTRUE(lenient),
        as.numeric(deflection), as.numeric(angular_deflection), isTRUE(heal),
        as.numeric(sew_tolerance), match(geometry, c("auto", "brep", "tessellated")) - 1L)
}

#' @rdname mio_read_with_info
#' @export
mio_write_with_info <- function(mesh, info, path, format = NULL) {
  invisible(.Call(R_mio_write_with_info, mesh, info, as.character(path), format))
}

#' @rdname mio_read_with_info
#' @export
mio_mdpa_info <- function(info) .Call(R_mio_mdpa_info, info)

#' Copy a Gmsh format side channel
#'
#' Returns `bounding_entities` (signed entity tags per cell block) and `periodic`
#' links with `entity` (dimension, slave tag, master tag), `affine` (0 or 16
#' coefficients), and `node_pairs` (2,N), with 1-based point rows. Entity tags
#' remain file ids. Ordering and duplicates survive I/O; operations do not remap
#' these pairs. The copy remains valid after releasing the handle.
#' @param info A format-info handle from `mio_read_with_info()`.
#' @return A list with `bounding_entities` and `periodic`.
#' @export
mio_gmsh_info <- function(info) .Call(R_mio_gmsh_info, info)

#' Copy an MFEM NURBS side channel
#'
#' The patches an `MFEM NURBS mesh` was sampled from (v16.40.0), copied into
#' plain R values: `patches`, each a list of `degrees`, `knots` (one vector per
#' parametric direction), `control_points` (a `(space_dimension, points)`
#' matrix, direction 0 fastest), `weights` and `fields` (one
#' `(components, points)` matrix of control values per field); `field_names`;
#' `topology` (`dimension`, `num_vertices`, `patch_vertices`,
#' `patch_attributes`, `boundary_vertices`, `boundary_attributes`, and `edges`
#' as `(knot vector, vertex, vertex)` columns), `NULL` when the source states
#' none; and the cell map `cell_patch`, `cell_span` (`(3, cells)`) and
#' `boundary_cell_patch`. Vertices, patches and knot spans are 1-based;
#' attributes and knot-vector ids stay as the file spelled them. The copy
#' remains valid after releasing the handle; `mio_write_with_info()` writes
#' the patches back from the handle itself.
#' @param info A format-info handle from `mio_read_with_info()` of an MFEM mesh.
#' @return A list with `patches`, `field_names`, `topology`, `cell_patch`,
#'   `cell_span` and `boundary_cell_patch`.
#' @export
mio_nurbs_info <- function(info) .Call(R_mio_nurbs_info, info)

#' Refine, sample and evaluate a NURBS model
#'
#' The isogeometric layer (v16.43.0): act on the NURBS model a reader kept in a
#' format-info handle (an MFEM NURBS mesh, Kratos CAD JSON, STEP or IGES, from
#' [mio_read_with_info()]) without going through its sampling.
#'
#' `mio_iga_refine()` refines every patch (every face surface of a B-rep)
#' exactly: degree elevation by `elevate`, then knot insertion splitting every
#' nonzero knot span in `subdivisions` parts (an integer, or one per parametric
#' direction; an MFEM model refines every direction alike). The geometry, the
#' fields and a trimmed face's trimming loops do not change. It returns
#' `list(mesh = , info = )`: the refined model sampled, and the refined model
#' for [mio_write_with_info()]. `mio_iga_sample()` samples the model into
#' Lagrange cells (`sample_subdivisions` per knot span and direction, 0
#' automatic) and returns `list(mesh = , info = )` with the sampling's
#' cell-to-patch maps. `mio_iga_evaluate()` evaluates patch `patch` (1-based;
#' the face of a B-rep) at the columns of the `(d, N)` matrix `params`.
#' @param info A format-info handle holding a NURBS model.
#' @param subdivisions,elevate One integer, or one per parametric direction.
#' @param sample_subdivisions Cells per knot span of the sampling; 0 is automatic.
#' @param trim_samples B-rep: points per knot span a trimming curve is sampled at.
#' @param edges,trim B-rep: sample the edge curves; keep only the cells inside
#'   the trimming loops.
#' @param patch Patch (B-rep: face) to evaluate, 1-based.
#' @param params A `(d, N)` matrix of parametric coordinates, one column per point.
#' @param derivatives 0; 1 for the first derivatives and the surface normals; 2 also
#'   for the second derivatives.
#' @return `mio_iga_refine()` and `mio_iga_sample()`: `list(mesh = , info = )`.
#'   `mio_iga_evaluate()`: a list with `points` (`(space_dimension, N)`),
#'   `fields` (one `(components, N)` matrix per NURBS field), `derivatives`
#'   (`(space_dimension, d, N)`) and `normals` (`(3, N)`), both `NULL` unless
#'   `derivatives = 1` (and a surface in 3-D for the normals), `second_derivatives`
#'   (`(space_dimension, d, d, N)`, `NULL` unless `derivatives = 2`), and `inside`
#'   (a logical vector for a B-rep face, else `NULL`).
#' @export
mio_iga_refine <- function(info, subdivisions = 1L, elevate = 0L, sample_subdivisions = 0L,
                           trim_samples = 16L, edges = TRUE, trim = TRUE) {
  .Call(R_mio_iga_refine, info, as.integer(subdivisions), as.integer(elevate),
        as.integer(sample_subdivisions), as.integer(trim_samples), isTRUE(edges), isTRUE(trim))
}

#' @rdname mio_iga_refine
#' @export
mio_iga_sample <- function(info, sample_subdivisions = 0L, trim_samples = 16L, edges = TRUE,
                           trim = TRUE) {
  .Call(R_mio_iga_sample, info, as.integer(sample_subdivisions), as.integer(trim_samples),
        isTRUE(edges), isTRUE(trim))
}

#' @rdname mio_iga_refine
#' @export
mio_iga_closest_point <- function(info, points, patch = 1L) {
  .Call(R_mio_iga_closest_point, info, as.integer(patch), points)
}

#' @rdname mio_iga_refine
#' @export
mio_iga_remove_knots <- function(info, direction = 1L, knots = numeric(), tolerance = 0,
                                 patch = 1L, sample_subdivisions = 0L) {
  .Call(R_mio_iga_remove_knots, info, as.integer(patch), as.integer(direction),
        as.numeric(knots), as.numeric(tolerance), as.integer(sample_subdivisions))
}

#' @rdname mio_iga_refine
#' @export
mio_iga_bezier_extract <- function(info, patch = 1L) {
  .Call(R_mio_iga_bezier_extract, info, as.integer(patch))
}

#' @rdname mio_iga_refine
#' @export
mio_iga_evaluate <- function(info, patch, params, derivatives = 0L, trim_samples = 16L) {
  .Call(R_mio_iga_evaluate, info, as.integer(patch), params, as.integer(derivatives),
        as.integer(trim_samples))
}

#' Triangulate a CAD model's faces
#'
#' Mesh generation from CAD (v17.13.0): a conforming triangle mesh of the faces
#' of the B-rep a format-info handle holds (Kratos CAD JSON, STEP or IGES, from
#' [mio_read_with_info()]) with edges of about `target_size`, with no CAD
#' kernel. Every edge is sampled once and shared by the faces that use it, so a
#' closed solid comes out watertight; each face is a constrained Delaunay
#' triangulation of its parameters lifted onto its surface. A face that cannot
#' be meshed is left out and reported in `face_status` / `face_reason`, never
#' meshed wrong; `strict = TRUE` makes that an error. See `doc/mesh_cad.md`.
#' @param info A format-info handle holding a B-rep.
#' @param target_size The target edge length (required, > 0).
#' @param max_chordal_deviation Sagitta cap of the boundary segments; 0 is off.
#' @param min_points_per_edge At least this many points inside every edge.
#' @param tolerance Geometric tolerance; 0 is 1e-7 of the model's size.
#' @param record_face_ids `cad:face` cell data and a `face:<k>` region per face.
#' @param edges A line block of the edges, with `cad:edge`.
#' @param match_unreferenced_trims Pair trims no edge names by their images.
#' @param strict Fail when any face cannot be meshed.
#' @param max_points The most points in the result.
#' @param min_angle Refine until every triangle's smallest angle on the surface
#'   is at least this (degrees, under 60); 0 keeps the unrefined mesh.
#' @param smooth_iterations Passes of guarded smoothing; 0 is none.
#' @param smooth_method `"laplacian"` or `"odt"`.
#' @param order 1 linear triangles; 2 or 3 curved `triangle6` or `triangle10`
#'   elements (and `line3` or `line4` edges) whose nodes lie on the surfaces
#'   and edges; an element whose Jacobian is not positive everywhere is kept
#'   straight-sided and counted in `num_curved_straightened`.
#' @param grading The size's largest growth, `|grad h| <= grading - 1`; 0 is
#'   1.5. Acts only with `curvature_deviation` or `cells_across_gaps` on.
#' @param curvature_deviation Size each region so a chord sits at most this
#'   far from the surface; 0 is off.
#' @param cells_across_gaps Size each region so at least this many elements
#'   span its local feature size (a wall's thickness, a slot's width); 0 is off.
#' @param pole_rings Rings of points seeded around each pole, so it is no
#'   longer a fan's apex; 0 keeps the fan, at most 8.
#' @param face_sizes Sizes given per face: a named or unnamed numeric vector
#'   whose names (or, unnamed, a two-column matrix's first column) are 1-based
#'   face indices; every point of the face is at most that size (v17.19.0).
#' @param edge_sizes The same per edge (1-based edge indices).
#' @param background A mesh whose one-component point data `background_array`
#'   is the size at its points, read at its nearest surface point; `NULL` for
#'   none.
#' @param background_array The name of that point data array.
#' @param metric `"mean"` meshes each face in its mean metric; `"varying"`
#'   follows the surface's metric as it varies over the face.
#' @param virtual_edges Sample chains of short edges meeting smoothly as one;
#'   the chains are reported in `virtual_edges`.
#' @param reparam_condition_number Mesh a face whose metric's condition number
#'   over its coarse mesh passes this in a flattening of that mesh instead of
#'   its parameters (v17.20.0); 0 is off, otherwise above 1; at order 2 or 3
#'   the curved nodes sit at the flattening's coordinates.
#' @param model_tolerances Accept the gaps the model itself declares (an
#'   edge's `"tolerance"` and `"end_tolerances"` in its extra JSON); on by
#'   default since v19.0.0.
#' @param virtual_faces Mesh a face narrower than `target_size` with the
#'   neighbour it meets tangentially along the most edge; any order. On by
#'   default since v19.0.0.
#' @param lop_corners Lop acute corners (Pav and Walkington 2005) in place of
#'   concentric shells; only with refinement (`min_angle` or sizes).
#' @param metric_background A mesh whose 9-component point data
#'   `metric_array` is a field's Hessian (or whose 1-component one is the
#'   field, its Hessian then taken): an anisotropic metric from it, with the
#'   target interpolation error `metric_error`, sizes the triangles in every
#'   direction (roadmap 6.10.2); `NULL` for none; any order.
#' @param metric_array The name of that Hessian array (e.g. `"f:hessian"`) or
#'   of the field.
#' @param metric_error The target interpolation error (positive).
#' @param untangle With `order` 2 or 3, move a face's own high-order nodes on
#'   the surface (quads' too) to untangle a folded curved element before it is
#'   straightened (roadmap 6.6.3; Toulorge et al. 2013).
#' @param quads `"none"`, `"dominant"` (pairs of triangles recombined into
#'   quads where they make a good one) or `"all"` (the quad-dominant mesh of
#'   twice the size split into quads only; no `virtual_edges`); `order` 2 or 3
#'   writes quad9 or quad16 (roadmap 6.8).
#' @param quad_pairs How triangles pair into quads: `"matching"` (a maximum
#'   matching of greatest total quality, Blossom-quad) or `"greedy"` (best pair
#'   first) (roadmap 6.8.1).
#' @return A list: `mesh`, the counts (`num_points`, `num_triangles`,
#'   `num_edge_segments`, `num_faces`, `num_failed`, `num_edges`,
#'   `num_open_edges`, `num_non_manifold_edges`, `num_misoriented_edges`,
#'   `num_degenerate_dropped`), `tolerance`, the extreme angles and edge
#'   lengths, `max_edge_gap`, `face_status` and `face_reason` (one entry per
#'   face), `warnings` (a character vector), refinement's
#'   `num_refinement_points`, `num_faces_below_bound`, `num_smoothed` and
#'   `min_input_angle_deg`, `angle_histogram` (18 ten-degree bins),
#'   `num_curved_straightened`, `face_size_limits` (per face, the 1-based edges
#'   finer than its given size allows), `virtual_edges` (each chain's 1-based
#'   edges), `reparametrised` (a data frame: `face`, `condition_number`,
#'   `condition_number_disc`, `method` 1 conformal, 2 mean-value, 3 annulus,
#'   0 declined,
#'   `reason`), `merged_faces` (`sliver`, `host`, `width`, `merged`, `reason`),
#'   `tolerance_uses` (`edge`, `declared`, `gap`, `where`), `lopped_corners`
#'   (`face`, `point`, `angle_deg`, `lfs0`, `lop_radius`, `turning_deg`,
#'   `stated_bound_deg`, `num_forced`, `min_forced_deg`, `within_two_radii`,
#'   `guaranteed`, `reason`), `num_untangled`, `num_quads`,
#'   `num_leftover_triangles`, `min_quad_scaled_jacobian`, `min_metric_angle`
#'   (the least corner angle in the metric, 0 without a `metric_background`)
#'   and `corners`, a data frame of the corners under 60 degrees and poles (1-based
#'   `face` and `point`, `u`, `v`, `x`, `y`, `z`, `angle_deg`, `min_forced_deg`,
#'   `reach`, `pole`).
#' @export
mio_mesh_cad_surface <- function(info, target_size, max_chordal_deviation = 0,
                                 min_points_per_edge = 0, tolerance = 0,
                                 record_face_ids = TRUE, edges = TRUE,
                                 match_unreferenced_trims = TRUE, strict = FALSE,
                                 max_points = 50000000, min_angle = 0,
                                 smooth_iterations = 0,
                                 smooth_method = c("laplacian", "odt"), order = 1,
                                 grading = 0, curvature_deviation = 0,
                                 cells_across_gaps = 0, pole_rings = 0,
                                 face_sizes = NULL, edge_sizes = NULL, background = NULL,
                                 background_array = "size",
                                 metric = c("mean", "varying"), virtual_edges = FALSE,
                                 reparam_condition_number = 0, model_tolerances = TRUE,
                                 virtual_faces = TRUE, lop_corners = FALSE,
                                 metric_background = NULL, metric_array = "",
                                 metric_error = 0, untangle = FALSE,
                                 quads = c("none", "dominant", "all"),
                                 quad_pairs = c("matching", "greedy")) {
  smooth_method <- match.arg(smooth_method)
  metric <- match.arg(metric)
  quads <- match.arg(quads)
  quad_pairs <- match.arg(quad_pairs)
  # (1-based index, size) pairs from a named vector or a two-column matrix.
  pairs <- function(x) {
    if (is.null(x)) return(list(numeric(0), numeric(0)))
    if (is.matrix(x)) return(list(as.numeric(x[, 1]), as.numeric(x[, 2])))
    list(as.numeric(names(x)), as.numeric(x))
  }
  fs <- pairs(face_sizes)
  es <- pairs(edge_sizes)
  r <- .Call(R_mio_mesh_cad_surface, info, as.numeric(target_size),
             as.numeric(max_chordal_deviation), as.numeric(min_points_per_edge),
             as.numeric(tolerance), isTRUE(record_face_ids), isTRUE(edges),
             isTRUE(match_unreferenced_trims), isTRUE(strict), as.numeric(max_points),
             as.numeric(min_angle), as.numeric(smooth_iterations),
             as.numeric(match(smooth_method, c("laplacian", "odt")) - 1L),
             as.numeric(order), as.numeric(grading), as.numeric(curvature_deviation),
             as.numeric(cells_across_gaps), as.numeric(pole_rings),
             fs[[1]], fs[[2]], es[[1]], es[[2]], background, as.character(background_array),
             as.numeric(match(metric, c("mean", "varying")) - 1L), isTRUE(virtual_edges),
             as.numeric(reparam_condition_number), isTRUE(model_tolerances),
             isTRUE(virtual_faces), isTRUE(lop_corners), metric_background,
             as.character(metric_array), as.numeric(metric_error), isTRUE(untangle),
             as.numeric(match(quads, c("none", "dominant", "all")) - 1L),
             as.numeric(match(quad_pairs, c("matching", "greedy")) - 1L))
  r$warnings <- if (nzchar(r$warnings)) strsplit(r$warnings, "\n", fixed = TRUE)[[1]] else character(0)
  r$corners <- as.data.frame(r$corners)
  r$reparametrised <- as.data.frame(r$reparametrised, stringsAsFactors = FALSE)
  r$merged_faces <- as.data.frame(r$merged_faces, stringsAsFactors = FALSE)
  r$tolerance_uses <- as.data.frame(r$tolerance_uses, stringsAsFactors = FALSE)
  r$lopped_corners <- as.data.frame(r$lopped_corners, stringsAsFactors = FALSE)
  r
}

#' Grow boundary layers from a surface
#'
#' Prismatic layers grow from the triangle and quad surface `mesh` (roadmap
#' 6.9): wedges from triangles and hexahedra from quads along each point's most
#' normal normal (Aubry and Löhner 2009), the first `first_height` thick and
#' each next `growth` times the one before; stopped at `collision_fraction` of
#' the distance to the surface ahead; the points of a cell that would fold
#' shrunk and then collapsed into pyramids and tetrahedra (`collapse =
#' "points"`) or their top layer dropped (`collapse = "layers"`). The wall and
#' the cap come out as faces, with `boundary_layer:layer` cell data.
#'
#' @param mesh A triangle and quad surface.
#' @param first_height The first layer's thickness.
#' @param num_layers,growth How many layers, and each over the one before.
#' @param reverse Grow against the faces' normals.
#' @param collision_fraction Of the distance a point's ray hits, in (0, 1].
#' @param smooth_iterations,max_shrink Smoothing passes; halvings before a
#'   point collapses.
#' @param collapse How a point whose cells fold gives way: `"points"` or
#'   `"layers"`.
#' @param normal_smooth_iterations Laplacian passes over the growth
#'   directions (0 to 1000).
#' @param front_check Test the last layer's faces against each other and the
#'   surface.
#' @return A list: `mesh`, `num_cells`, `num_wedges`, `num_hexahedra`,
#'   `num_pyramids`, `num_tetrahedra`, `num_shrunk`, `num_collapsed`,
#'   `num_not_visible`, `min_scaled_jacobian`, `min_thickness`,
#'   `max_thickness`, `cap_closed`, `num_fewer_layers` and
#'   `num_front_crossings`.
#' @export
mio_boundary_layer <- function(mesh, first_height, num_layers = 3, growth = 1.2,
                               reverse = FALSE, collision_fraction = 0.45,
                               smooth_iterations = 5, max_shrink = 6,
                               collapse = "points", normal_smooth_iterations = 0,
                               front_check = TRUE) {
  .Call(R_mio_boundary_layer, mesh, as.numeric(first_height), as.integer(num_layers),
        as.numeric(growth), isTRUE(reverse), as.numeric(collision_fraction),
        as.integer(smooth_iterations), as.integer(max_shrink), as.character(collapse),
        as.integer(normal_smooth_iterations), isTRUE(front_check))
}

#' Sweep a surface (or a curve) along a vector or around an axis
#'
#' `mio_extrude()` sweeps the triangles and quads of `mesh` into wedges and
#' hexahedra (or, with no 2-D cells, its lines into quads) along `direction`,
#' the whole displacement, in `num_layers` layers spaced uniformly, by the
#' geometric `ratio`, or at the explicit `offsets` (fractions, increasing,
#' ending at 1) (roadmap 3.1.2). `mio_revolve()` turns them around the axis
#' through `axis_point` along `axis` by `angle` degrees in `num_layers` steps
#' (3.1.3); points within `tolerance` of the axis stay put and the cells around
#' them collapse. The result holds the swept cells only, with `Side` regions
#' `bottom`, `top` (`start`, `end` for a partial turn) and `side`.
#'
#' @param mesh A triangle and quad surface, or a curve of lines.
#' @param direction The whole displacement, `c(x, y, z)`.
#' @param num_layers Layers (steps of the turn).
#' @param ratio Each layer's thickness over the one below's.
#' @param offsets Explicit level fractions, or `numeric(0)`.
#' @param record_layers Attach `extrude:layer` (`revolve:layer`) cell data.
#' @param max_cells Refuse more profile cells times layers.
#' @param axis,axis_point The axis direction and a point of it.
#' @param angle Degrees, right-hand rule; 360 closes the turn.
#' @param tolerance On the axis: a fraction of the bounding-box diagonal.
#' @return A list: `mesh`, `num_cells`, `num_hexahedra`, `num_wedges`,
#'   `num_pyramids`, `num_tetrahedra`, `num_quads`, `num_triangles`,
#'   `num_flipped`, `num_on_axis`, `min_scaled_jacobian`, `full` and
#'   `warnings`.
#' @export
mio_extrude <- function(mesh, direction = c(0, 0, 1), num_layers = 1, ratio = 1,
                        offsets = numeric(0), record_layers = FALSE, max_cells = 20000000) {
  res <- .Call(R_mio_extrude, mesh, as.numeric(direction), as.integer(num_layers),
               as.numeric(ratio), as.numeric(offsets), isTRUE(record_layers),
               as.numeric(max_cells))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' @rdname mio_extrude
#' @export
mio_revolve <- function(mesh, axis = c(0, 1, 0), axis_point = c(0, 0, 0), angle = 360,
                        num_layers = 16, tolerance = 1e-9, record_layers = FALSE,
                        max_cells = 20000000) {
  res <- .Call(R_mio_revolve, mesh, as.numeric(axis), as.numeric(axis_point),
               as.numeric(angle), as.integer(num_layers), as.numeric(tolerance),
               isTRUE(record_layers), as.numeric(max_cells))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Reflect a mesh across a plane
#'
#' Reflects `mesh` across the plane through `origin` with `normal`, every cell
#' right side out (roadmap 3.2.5): its nodes permuted and `Side` region entries
#' moved to their facets' new numbers. With `keep_original` the input followed
#' by its image, the points on the plane shared when `weld`.
#'
#' @param mesh A mesh.
#' @param origin A point of the plane, `c(x, y, z)`.
#' @param normal The plane's normal.
#' @param keep_original Return the input followed by its image.
#' @param weld With `keep_original`, share the points on the plane.
#' @param tolerance On the plane: a fraction of the bounding-box diagonal.
#' @param reflect_vector_data Reflect float vector and tensor data.
#' @return A list: `mesh`, `num_flipped_cells`, `num_points_on_plane`,
#'   `num_dropped_cells`, `num_dropped_sides` and `warnings`.
#' @export
mio_mirror <- function(mesh, origin = c(0, 0, 0), normal = c(1, 0, 0), keep_original = FALSE,
                       weld = TRUE, tolerance = 1e-9, reflect_vector_data = FALSE) {
  res <- .Call(R_mio_mirror, mesh, as.numeric(origin), as.numeric(normal),
               isTRUE(keep_original), isTRUE(weld), as.numeric(tolerance),
               isTRUE(reflect_vector_data))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Find where a surface intersects itself, or two surfaces meet
#'
#' Reduces the surfaces to triangles and decides every candidate pair with an
#' exact triangle-triangle test (roadmap 3.1.2), so every hit is exact. On one
#' surface, triangles sharing corners count only when they meet beyond them;
#' against `other`, any contact counts, touching included.
#'
#' @param mesh A surface mesh (run `mio_extract_surface` on a volume mesh).
#' @param other A second surface, or `NULL` to check `mesh` against itself.
#' @param region,region_other Named cell regions to restrict each surface to.
#' @param segments Build the line mesh of the intersection segments.
#' @param max_pairs Keep at most this many pairs (0: all).
#' @return A list: `mesh` (with the `intersections:count` cell data), `other`
#'   (likewise, or `NULL`), `segments` (a line mesh, or `NULL`), `pairs` (an
#'   `n x 2` matrix of 1-based global cell ids), `num_pairs`,
#'   `num_triangle_pairs`, `num_coplanar`, `num_segments`, `num_cells_a`,
#'   `num_cells_b`, `truncated`, `clean` and `warnings`.
#' @export
mio_find_intersections <- function(mesh, other = NULL, region = "", region_other = "",
                                   segments = TRUE, max_pairs = 0) {
  res <- .Call(R_mio_find_intersections, mesh, other, as.character(region),
               as.character(region_other), isTRUE(segments), as.numeric(max_pairs))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Wall thickness or clearance per facet
#'
#' Casts a ray from each 2-D cell's centroid along its normal (roadmap 3.1.4):
#' `"inward"` stops at the far side of the wall, `"outward"` at the next wall
#' facing the ray, and `"auto"` is inward for one surface, outward against
#' `other`. The surface must be consistently oriented with outward normals.
#'
#' @param mesh A surface mesh.
#' @param other The surface to reach, or `NULL` for `mesh` itself.
#' @param direction `"auto"`, `"inward"` or `"outward"`.
#' @param max_distance The longest ray (0: the bounding-box diagonal).
#' @param threshold Count the hits below it (0: none).
#' @param region,region_other Named cell regions measured and reached.
#' @return A list: `mesh` (with the `thickness:distance` and
#'   `thickness:hit_cell` cell data), `direction`, `num_cells`, `num_hit`,
#'   `num_missed`, `num_below`, `min`, `max`, `mean`, `min_cell` (1-based, 0
#'   when nothing was hit), `min_point`, `max_distance` and `warnings`.
#' @export
mio_thickness <- function(mesh, other = NULL, direction = "auto", max_distance = 0,
                          threshold = 0, region = "", region_other = "", method = "ray",
                          cone_angle = 15, cone_rays = 16, two_sided = FALSE,
                          max_normal_deviation = 90) {
  res <- .Call(R_mio_thickness, mesh, other, as.character(direction),
               as.numeric(max_distance), as.numeric(threshold), as.character(region),
               as.character(region_other), as.character(method), as.numeric(cone_angle),
               as.numeric(cone_rays), as.logical(two_sided), as.numeric(max_normal_deviation))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Signed deviation of a scan from a reference
#'
#' The signed distance of every point of `scan` to the surface `reference`
#' (positive outside it, excess material), or, with `reference = NULL`, to a
#' fitted primitive `type` with its ten `fit:patch_params` entries (roadmap
#' 7.4), and the statistics an inspection reads from it.
#'
#' @param scan A point cloud or surface mesh.
#' @param reference A surface mesh, or `NULL` for a primitive.
#' @param type `"plane"`, `"sphere"`, `"cylinder"`, `"cone"` or `"torus"`.
#' @param params The primitive's ten parameters.
#' @param tolerance Report the share within `+-tolerance` (0: none).
#' @param bins Histogram bins.
#' @param range `c(lo, hi)` of the histogram, or `NULL` for `+-max|d|`.
#' @param max_normal_angle The far-side rule's angle in degrees (180: off).
#' @param reference_region Named cell region of the reference.
#' @param register Register the scan to the reference first (roadmap 7.4.1):
#'   `mesh` is then the registered scan, and the list adds `registered`,
#'   `matrix` and `registration_rms`.
#' @return A list: `mesh` (with the `deviation:distance` point data),
#'   `num_points`, `num_measured`, `min`, `max`, `mean`, `rms`, `sigma`,
#'   `percentiles` (p1, p5, p50, p95, p99), `histogram_edges`,
#'   `histogram_counts`, `num_outside_range`, `share_within`,
#'   `suggested_range`, `num_without_normal` and `warnings`.
#' @export
mio_deviation <- function(scan, reference = NULL, type = NULL, params = NULL, tolerance = 0,
                          bins = 20, range = NULL, max_normal_angle = 90,
                          reference_region = "", register = FALSE) {
  types <- c("plane", "sphere", "cylinder", "cone", "torus")
  ptype <- 0
  if (is.null(reference)) {
    if (is.null(type) || !(type %in% types)) stop("`type` must name a primitive")
    ptype <- match(type, types)
  }
  rng <- if (is.null(range)) c(0, 0) else as.numeric(range)
  res <- .Call(R_mio_deviation, scan, reference, as.numeric(ptype),
               if (is.null(params)) NULL else as.numeric(params), as.numeric(tolerance),
               as.numeric(bins), rng[1], rng[2], as.numeric(max_normal_angle),
               as.character(reference_region), as.logical(register))
  names(res$percentiles) <- c("p1", "p5", "p50", "p95", "p99")
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Excess and missing-material regions beyond a deviation tolerance
#'
#' The connected regions (cells joined across shared edges) of a measured
#' surface whose deviation, the mean of each cell's corners' `field` values,
#' lies beyond `+tolerance` (excess) or `-tolerance` (missing material)
#' (roadmap 7.4.3), written as named cell regions with the `deviation:region`
#' cell data.
#'
#' @param mesh A surface carrying `field` (see [mio_deviation()]).
#' @param tolerance The threshold, positive.
#' @param field The signed deviation point data.
#' @param prefix Region names are `<prefix>excess_<k>` and `<prefix>missing_<k>`.
#' @param min_area Drop regions smaller than this area.
#' @return A list: `mesh`, per region (largest `|volume|` first) `name`, `sign`,
#'   `num_cells`, `area`, `extreme`, `mean`, `volume`, `centroid` (n x 3) and
#'   `bounds` (n x 6), then `num_excess`, `num_missing`, `num_dropped` and
#'   `warnings`.
#' @export
mio_deviation_regions <- function(mesh, tolerance, field = "deviation:distance",
                                  prefix = "deviation:", min_area = 0) {
  res <- .Call(R_mio_deviation_regions, mesh, as.numeric(tolerance), as.character(field),
               as.character(prefix), as.numeric(min_area))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Exaggerate a deviation map for a figure
#'
#' A copy of the surface `mesh` with each point displaced along its normal by
#' `scale` times its deviation, clamped to `+-clamp` (0: the suggested colour
#' range) and smoothed over `smooth_fraction` of the bounding-box diagonal
#' (roadmap 7.4.4).
#'
#' @param mesh A surface carrying `field`.
#' @param field The signed deviation point data.
#' @param scale Displacement per unit deviation.
#' @param clamp Clamp the deviation first (0: automatic).
#' @param smooth_fraction Smoothing radius as a fraction of the diagonal.
#' @return A list: `mesh`, `clamp`, `radius`, `num_moved` and `warnings`.
#' @export
mio_exaggerate <- function(mesh, field = "deviation:distance", scale = 10, clamp = 0,
                           smooth_fraction = 0.01) {
  res <- .Call(R_mio_exaggerate, mesh, as.character(field), as.numeric(scale),
               as.numeric(clamp), as.numeric(smooth_fraction))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

#' Bake a field into red, green and blue colours
#'
#' Maps `field` through a colormap into the UInt8 data `red`, `green` and
#' `blue` on the field's location (roadmap 7.4.4); `steps` of 2 or more bands
#' the map at fixed steps.
#'
#' @param mesh A mesh carrying `field` as point or cell data.
#' @param field The array to colour by.
#' @param cmap A colormap name.
#' @param vmin,vmax The range; `NULL` takes the field's min and max.
#' @param symmetric With the automatic range, `+-max|v|`.
#' @param steps Bands at fixed steps (0: continuous).
#' @param nan_color `"#rrggbb"` for a non-finite value.
#' @param component Colour by this 1-based component (`NULL`: the magnitude).
#' @return A list: `mesh`, `vmin`, `vmax` and `location` (`"point"` or `"cell"`).
#' @export
mio_colorize <- function(mesh, field, cmap = "viridis", vmin = NULL, vmax = NULL,
                         symmetric = FALSE, steps = 0, nan_color = "#808080",
                         component = NULL) {
  if (is.null(vmin) != is.null(vmax)) stop("give both `vmin` and `vmax`, or neither")
  .Call(R_mio_colorize, mesh, as.character(field), as.character(cmap),
        if (is.null(vmin)) 0 else as.numeric(vmin), if (is.null(vmax)) 0 else as.numeric(vmax),
        isTRUE(symmetric), as.numeric(steps), as.character(nan_color),
        if (is.null(component)) -1 else as.numeric(component) - 1)
}

#' Bake a point or cell field into a UV-mapped PNG texture (`field_data["texture:png"]`).
#' @export
mio_bake_texture <- function(mesh, array, width = 512, height = 512,
                             cmap = "viridis", vmin = NULL, vmax = NULL,
                             component = NULL) {
  comp <- if (is.null(component)) -1 else as.numeric(component) - 1
  res <- .Call(R_mio_bake_texture, mesh, as.character(array),
               as.numeric(width), as.numeric(height), as.character(cmap),
               if (is.null(vmin)) NULL else as.numeric(vmin),
               if (is.null(vmax)) NULL else as.numeric(vmax),
               as.numeric(comp))
  res$warnings <- mio_split_warnings_(res$warnings)
  res
}

mio_split_warnings_ <- function(text) {
  if (nzchar(text)) strsplit(text, "\n", fixed = TRUE)[[1]] else character(0)
}

#' Whether the library carries the Netgen backend
#'
#' [mio_tetrahedralize()] needs a library built with
#' `-DMESHIOPLUSPLUS_WITH_NETGEN=ON`; this reports whether the loaded one was.
#'
#' @return `TRUE` or `FALSE`.
#' @export
mio_has_netgen <- function() {
  .Call(R_mio_has_netgen)
}

#' Remesh a triangle surface into field-aligned quads
#'
#' The triangle surface `mesh` is remeshed into quads aligned with a smooth
#' cross field (roadmap 7.7.3) by an installed QuadriFlow or Instant Meshes,
#' run as a separate process; a sphere comes out all quads. The result is a new
#' surface near the input (`hausdorff_to_surface` says how near). No remesher
#' installed fails naming the programs.
#'
#' @param mesh A triangle surface.
#' @param target_faces The number of faces asked for; 0 takes half the
#'   triangles.
#' @param backend `"auto"` (QuadriFlow, else Instant Meshes) or a name of
#'   [mio_remesh_quads_backends()].
#' @param sharp Align with and keep the sharp edges.
#' @param boundary Keep the boundary of an open surface.
#' @param adaptive Let the face size follow the curvature (QuadriFlow).
#' @param dominant Allow triangles where quads fit badly (Instant Meshes).
#' @param seed The program's random seed.
#' @param max_cells Refuse a target or result of more faces.
#' @return A list: `mesh`, `num_quads`, `num_triangles`, `num_points`,
#'   `min_scaled_jacobian`, `mean_scaled_jacobian`, `hausdorff_to_surface` and
#'   `backend`.
#' @export
mio_remesh_quads <- function(mesh, target_faces = 0, backend = "auto", sharp = FALSE,
                             boundary = TRUE, adaptive = FALSE, dominant = FALSE, seed = 0L,
                             max_cells = 5e7) {
  .Call(R_mio_remesh_quads, mesh, as.numeric(target_faces), as.character(backend),
        isTRUE(sharp), isTRUE(boundary), isTRUE(adaptive), isTRUE(dominant),
        as.integer(seed), as.numeric(max_cells))
}

#' The quad remeshers mio_remesh_quads() takes
#'
#' Besides `"auto"`: every registered quad remesher, the installed
#' `"quadriflow"` and `"instant_meshes"` programs (found on `PATH`, or through
#' `MESHIOPLUSPLUS_QUADRIFLOW` and `MESHIOPLUSPLUS_INSTANT_MESHES`), sorted.
#'
#' @return A character vector.
#' @export
mio_remesh_quads_backends <- function() {
  .Call(R_mio_remesh_quads_backends)
}

.mio_cut_planes <- function(planes) {
  if (is.null(planes) || length(planes) == 0) return(numeric(0))
  flat <- as.numeric(unlist(planes))
  if (length(flat) %% 6 != 0)
    stop("meshio++: cut: planes must hold six numbers each (origin, then normal)")
  flat
}

#' Cut a mesh by level sets
#'
#' The part of `mesh` that level sets select, through CutCells (doc/cut.md):
#' the pieces of the cells they cross on one side of them or on their zero
#' sets, and with `include_uncut` the whole cells inside. Point data is
#' interpolated, cell data and cell regions follow each piece's parent
#' (`cut:parent_cell`). A library without CutCells fails naming
#' `MESHIOPLUSPLUS_WITH_CUTCELLS`.
#'
#' @param mesh A mesh; its cells of the highest dimension are cut.
#' @param level_sets Names of scalar point-data arrays that are level sets.
#' @param planes Plane level sets, each `c(origin, normal)` (six numbers), as
#'   a list or a 6-row matrix; named `plane0`, `plane1`, ...
#' @param selection The part, such as `"phi < 0"`, `"phi = 0"` (the
#'   interface) or `"a < 0 and b > 0"`; empty is `"<first> < 0"`.
#' @param include_uncut Keep the whole cells inside the part.
#' @param backend `"auto"`, `"lut"` (straight pieces) or `"quadrays"` (curved
#'   pieces of `degree`).
#' @param degree quadrays only: the pieces' Lagrange degree.
#' @param triangulate lut only: split the pieces into simplices.
#' @param record_parent_ids Write `cut:parent_cell`.
#' @return A list: `mesh`, `num_cells`, `num_cut_cells`, `num_uncut_cells`,
#'   `num_pieces`, `dimension`, `measure` and `backend`.
#' @export
mio_cut_level_set <- function(mesh, level_sets = character(0), planes = NULL, selection = "",
                              include_uncut = TRUE, backend = "auto", degree = 2L,
                              triangulate = FALSE, record_parent_ids = TRUE) {
  .Call(R_mio_cut_level_set, mesh, as.character(level_sets), .mio_cut_planes(planes),
        as.character(selection), isTRUE(include_uncut), as.character(backend),
        as.integer(degree), isTRUE(triangulate), isTRUE(record_parent_ids))
}

#' Quadrature rules on the part of a mesh that level sets select
#'
#' Cut-cell quadrature through CutCells: rules of degree `order` on the part
#' [mio_cut_level_set()] would give, as a point cloud with point data
#' `quadrature:weight`, `quadrature:reference`, `quadrature:rule` and
#' `quadrature:parent_cell`.
#'
#' @inheritParams mio_cut_level_set
#' @param order The polynomial degree the rules integrate exactly.
#' @return A list: `mesh`, `num_rules`, `num_points`, `sum_weights`,
#'   `dimension` and `backend`.
#' @export
mio_cut_quadrature <- function(mesh, level_sets = character(0), planes = NULL, selection = "",
                               order = 2L, include_uncut = TRUE, backend = "auto",
                               triangulate = FALSE, record_parent_ids = TRUE) {
  .Call(R_mio_cut_quadrature, mesh, as.character(level_sets), .mio_cut_planes(planes),
        as.character(selection), as.integer(order), isTRUE(include_uncut),
        as.character(backend), isTRUE(triangulate), isTRUE(record_parent_ids))
}

#' Whether the library carries CutCells
#'
#' [mio_cut_level_set()] and [mio_cut_quadrature()] need it (a build with
#' `MESHIOPLUSPLUS_WITH_CUTCELLS`).
#'
#' @return `TRUE` or `FALSE`.
#' @export
mio_has_cutcells <- function() {
  .Call(R_mio_has_cutcells)
}

#' The backend names mio_tetrahedralize() takes
#'
#' Besides `"auto"`: `"octree"`, then every registered tetrahedral mesher
#' (`"netgen"` when built in, the installed `"tetgen"` and `"gmsh"` programs,
#' found on `PATH` or through `MESHIOPLUSPLUS_TETGEN` and
#' `MESHIOPLUSPLUS_GMSH`), sorted.
#'
#' @return A character vector.
#' @export
mio_tetrahedralize_backends <- function() {
  .Call(R_mio_tetrahedralize_backends)
}

#' Whether the library carries the MMG backend
#'
#' The MMG operations (adapt, discretize_levelset, mesh_domain, move) need a
#' library built with `-DMESHIOPLUSPLUS_WITH_MMG=ON`; this reports whether the
#' loaded one was. `mio_has_mmg_elas()` reports whether its MMG has ELAS, which
#' move needs.
#'
#' @return `TRUE` or `FALSE`.
#' @export
mio_has_mmg <- function() {
  .Call(R_mio_has_mmg)
}

#' @rdname mio_has_mmg
#' @export
mio_has_mmg_elas <- function() {
  .Call(R_mio_has_mmg_elas)
}

#' Remesh to a size or a metric with MMG
#'
#' Roadmap 3.2.1 (`doc/mmg.md`): mmg3d for tetrahedra, mmg2d for a planar
#' triangle mesh, mmgs for another triangle surface. Give at most one of
#' `hsiz`, `size` and `metric`. Cell and side regions come back under their
#' names. Fails naming `MESHIOPLUSPLUS_WITH_MMG` without the backend
#' ([mio_has_mmg()]).
#'
#' @param mesh A mesh.
#' @param hsiz A constant target edge size (negative: none).
#' @param size A one-component point-data name: the size per point.
#' @param metric A six-component (three in 2-D) point-data name: the metric in
#'   the lower-triangle order of a Medit `.sol`.
#' @param hmin,hmax,hausd,hgrad MMG's sizes, Hausdorff distance and gradation
#'   (negative: MMG's default).
#' @param angle_detection The ridge angle in degrees; 0 turns detection off.
#' @param frozen 1-based points MMG must keep.
#' @param required Names of regions whose entities MMG must keep.
#' @return A list: `mesh`, `status` ("success" or "low_failure"), `library`,
#'   point and element counts in and out, `quality` (min, mean, max of
#'   `quality:aspect_ratio`) and `num_warnings`.
#' @export
mio_adapt <- function(mesh, hsiz = -1, size = "", metric = "", hmin = -1, hmax = -1,
                      hausd = -1, hgrad = -1, angle_detection = 45, frozen = NULL,
                      required = character(0)) {
  .Call(R_mio_adapt, mesh, as.numeric(hsiz), as.character(size), as.character(metric),
        as.numeric(hmin), as.numeric(hmax), as.numeric(hausd), as.numeric(hgrad),
        as.numeric(angle_detection), frozen, as.character(required))
}

#' Embed a level set conformally with MMG
#'
#' Roadmap 3.2.2 (`doc/mmg.md`): the `isovalue` of the one-component point
#' data `level_set` becomes a conformal interface and both sides are remeshed.
#' The elements carry cell data `medit:ref` (3 inside, 2 outside) and the cell
#' regions `inside` and `outside`; the interface is the side region
#' `interface`.
#'
#' @inheritParams mio_adapt
#' @param level_set The level set's point-data name.
#' @param isovalue The level to embed.
#' @param remove_small_components MMG's `rmc` volume fraction (negative: keep
#'   every component).
#' @param materials `NULL` or a numeric matrix with columns `ref`, `split`
#'   (0/1), `ref_inside` and `ref_outside`: MMG's multi-material mode.
#' @return The list [mio_adapt()] returns.
#' @export
mio_discretize_levelset <- function(mesh, level_set, isovalue = 0,
                                    remove_small_components = -1, materials = NULL,
                                    hmin = -1, hmax = -1, hausd = -1, hgrad = -1,
                                    angle_detection = 45, frozen = NULL,
                                    required = character(0)) {
  if (!is.null(materials)) materials <- matrix(as.numeric(materials), ncol = 4)
  .Call(R_mio_discretize_levelset, mesh, as.character(level_set), as.numeric(isovalue),
        as.numeric(remove_small_components), materials, as.numeric(hmin),
        as.numeric(hmax), as.numeric(hausd), as.numeric(hgrad),
        as.numeric(angle_detection), frozen, as.character(required))
}

#' Triangulate a planar domain with MMG
#'
#' Roadmap 3.2.3 (`doc/mmg.md`): the regions the `line` cells of `boundary`
#' enclose are triangulated by `MMG2D_mmg2dmesh`, each a cell region
#' `subdomain:<k>`; `holes` gives one point inside each region to leave out.
#'
#' @inheritParams mio_adapt
#' @param boundary A mesh of `line` cells in the plane.
#' @param holes `NULL` or a numeric matrix with columns `x` and `y`.
#' @return The list [mio_adapt()] returns, plus `num_subdomains` and
#'   `num_holes`.
#' @export
mio_mesh_domain <- function(boundary, hsiz = -1, size = "", holes = NULL, hmin = -1,
                            hmax = -1, hausd = -1, hgrad = -1, angle_detection = 45,
                            frozen = NULL, required = character(0)) {
  if (!is.null(holes)) holes <- matrix(as.numeric(holes), ncol = 2)
  .Call(R_mio_mesh_domain, boundary, as.numeric(hsiz), as.character(size), holes,
        as.numeric(hmin), as.numeric(hmax), as.numeric(hausd), as.numeric(hgrad),
        as.numeric(angle_detection), frozen, as.character(required))
}

#' Move a mesh by a boundary displacement with MMG
#'
#' Roadmap 3.2.4 (`doc/mmg.md`): the boundary facets of the regions `moving`
#' follow the point-data vector `displacement`, MMG extends it inward by linear
#' elasticity (ELAS) and remeshes as the mesh deforms; the rest of the boundary
#' stays in place. Fails naming `MESHIOPLUSPLUS_WITH_MMG` without MMG, or ELAS
#' without it ([mio_has_mmg_elas()]).
#'
#' @inheritParams mio_adapt
#' @param displacement The displacement's point-data name.
#' @param moving Names of the cell or side regions whose boundary moves.
#' @param lagrangian MMG's `lag`: 0 moves only, 1 also swaps, 2 also inserts.
#' @return The list [mio_adapt()] returns.
#' @export
mio_move <- function(mesh, displacement, moving, lagrangian = 1, hmin = -1, hmax = -1,
                     hausd = -1, hgrad = -1, angle_detection = 45, frozen = NULL,
                     required = character(0)) {
  .Call(R_mio_move, mesh, as.character(displacement), as.character(moving),
        as.numeric(lagrangian), as.numeric(hmin), as.numeric(hmax), as.numeric(hausd),
        as.numeric(hgrad), as.numeric(angle_detection), frozen, as.character(required))
}

#' An anisotropic metric from a Hessian
#'
#' The metric of the row-major point-data Hessian `hessian` ((n, 9), or (n, 4)
#' in 2-D) for [mio_adapt()]: `M = c/error |H|`, its sizes clamped to
#' `[hmin, hmax]`, as point data `output`. Needs no MMG.
#'
#' @param mesh A mesh.
#' @param hessian The Hessian's point-data name.
#' @param error The target interpolation error.
#' @param hmin,hmax The smallest and largest edge size the metric asks for.
#' @param output The result's point-data name.
#' @return A new mesh with the metric.
#' @export
mio_metric_from_hessian <- function(mesh, hessian, error = 1e-2, hmin = 1e-3, hmax = 1,
                                    output = "metric") {
  .Call(R_mio_metric_from_hessian, mesh, as.character(hessian), as.numeric(error),
        as.numeric(hmin), as.numeric(hmax), as.character(output))
}

#' Fill a closed triangle surface with tetrahedra
#'
#' The closed, manifold, consistently oriented triangle surface `mesh` is
#' filled with tetrahedra (roadmap 6.7): through Netgen its triangles and
#' points are kept exactly, through the native octree backend its boundary is
#' fitted within `hausdorff_to_surface`. Each shell bounds a region (a box
#' inside a box gives two), meshed on its own. The result has a `tetra` block,
#' a `triangle` block (the surface's with Netgen, its input points first; the
#' tetrahedra's boundary with the octree backend) and the cell data
#' `tetrahedralize:region`. `backend = "auto"` takes Netgen when
#' [mio_has_netgen()] is `TRUE` and the octree backend otherwise;
#' `"netgen"` without it fails naming `MESHIOPLUSPLUS_WITH_NETGEN`.
#' `"native"`, always built, keeps the surface without Netgen.
#' `"tetgen"` and `"gmsh"` run those installed programs on the surface as
#' separate processes, its triangles kept (checked); see
#' [mio_tetrahedralize_backends()].
#'
#' @param mesh A closed triangle surface.
#' @param backend `"auto"`, `"netgen"`, `"octree"`, `"native"`, or another name of
#'   [mio_tetrahedralize_backends()] (`"tetgen"`, `"gmsh"`).
#' @param max_size,max_volume The largest edge and volume asked of the
#'   tetrahedra; 0 is none.
#' @param grading How fast the size grows away from the surface, in [0, 1].
#' @param optimize_steps Passes of the backend's volume optimisation (0 to
#'   100).
#' @param max_cells Refuse a result of more tetrahedra.
#' @param face_array The cell data naming each triangle's CAD face.
#' @param post_optimize `TRUE` runs `optimize_volume` on each region after the
#'   backend, the boundary and the points kept.
#' @param strict_boundary `TRUE` refuses a result whose boundary triangles had
#'   to be divided.
#' @param resolve_intersections `TRUE` mends a surface that crosses itself first
#'   ([mio_resolve_self_intersections()]), rather than refuse it.
#' @param split_surface `TRUE` puts points on the surface's edges where that
#'   clears a flat tetrahedron (`"native"` only).
#' @return A list: `mesh`, `num_tetrahedra`, `num_points`, `num_new_points`,
#'   `num_regions`, `num_boundary_triangles`, `boundary_preserved`,
#'   `hausdorff_to_surface`, `min_dihedral_deg`, `max_dihedral_deg`, `volume`,
#'   `backend`, `num_boundary_points_added`, `boundary_subdivided`,
#'   `surface_changed`, `num_intersections_resolved`, `surface_deviation`,
#'   `num_flat_tetrahedra` (a dihedral angle under 1 degree) and
#'   `num_forced_flat_tetrahedra` (of those, the ones the surface forces).
#' @export
mio_tetrahedralize <- function(mesh, backend = "auto", max_size = 0, max_volume = 0,
                               grading = 0.3, optimize_steps = 3, max_cells = 5e7,
                               face_array = "cad:face", post_optimize = FALSE,
                               strict_boundary = FALSE, resolve_intersections = FALSE,
                               split_surface = FALSE) {
  .Call(R_mio_tetrahedralize, mesh, as.character(backend), as.numeric(max_size),
        as.numeric(max_volume), as.numeric(grading), as.integer(optimize_steps),
        as.numeric(max_cells), as.character(face_array), as.logical(post_optimize),
        as.logical(strict_boundary), as.logical(resolve_intersections),
        as.logical(split_surface))
}

#' Move a mesh's points back onto its CAD model
#'
#' Every point of `mesh` goes onto the CAD face or edge its cells name
#' (`cad:face` on triangles and quads, `cad:edge` on lines, as
#' [mio_mesh_cad_surface()] writes them) of the B-rep held by `info` (roadmap
#' 6.10.1): a point on one edge's lines onto that edge, on two or more (a
#' corner) onto the lowest, a point whose cells name one face onto its surface
#' (Newton point inversion); a point on two faces and no edge stays. Data and
#' regions pass through.
#'
#' @param mesh A surface mesh carrying `face_array` (and `edge_array`) cell data.
#' @param info A format-info handle holding a B-rep.
#' @param face_array,edge_array The cell data naming each cell's face and edge.
#' @param max_distance A point farther than this stays (0: no limit).
#' @param trim_samples Samples per knot span when testing a face's trims.
#' @return A list: `mesh`, `num_projected`, `num_on_edges`, `num_on_curves`
#'   (of those on edges, onto the edge's own 3-D curve), `num_corners`,
#'   `num_ambiguous`, `num_too_far`, `num_failed`, `num_outside_trim`,
#'   `max_move` and `outside_trim` (1-based points projected outside their
#'   face's trims, kept, never clamped).
#' @export
mio_project_to_cad <- function(mesh, info, face_array = "cad:face", edge_array = "cad:edge",
                               max_distance = 0, trim_samples = 16) {
  .Call(R_mio_project_to_cad, mesh, info, as.character(face_array),
        as.character(edge_array), as.numeric(max_distance), as.integer(trim_samples))
}

#' Copy a B-rep side channel
#'
#' The trimmed NURBS faces, loops, edges and vertices of a Kratos CAD JSON
#' handle (or a STEP/IGES one read through OpenCASCADE), copied into plain R
#' values: `patches` (`degrees`, `knots` in the full form, `control_points` as
#' a `(3, points)` matrix with direction 0 fastest, `weights`); `breps` (`id`,
#' `name`, 1-based `faces`, `edges`, `vertices`, `extra`); `faces` (`id`,
#' `name`, 1-based `patch`, `swapped_normal`, `trimmed`, `rational`,
#' `reduced_knots`, `control_point_ids`, `loops` of `type`, `trims` and `extra`,
#' `embedded_edges`, `surface_extra`, `extra`), each trim `trim_index`,
#' `direction`, `curve`, `extra`; `edges` (`id`, `name`, `curve` or `NULL`,
#' `topology`, `extra`) and `vertices` (`id`, `name`, `topology`, `extra`), each
#' topology entry `id`, `name`, `trim_index`, `relative_direction`,
#' `local_coordinates`, `extra`; and `extra`, the file's other members. A curve
#' is `degree`, `knots`, `reduced_knots`, `rational`, `control_points`,
#' `weights`, `ids`, `active_range`, `extra`. Ids are -1 where the file names
#' the entity instead; the `extra` members are compact JSON text. The copy
#' remains valid after releasing the handle; `mio_write_with_info()` writes the
#' B-rep back as CAD JSON from the handle itself.
#' @param info A format-info handle from `mio_read_with_info()` of a CAD JSON
#'   (or STEP/IGES) file.
#' @return A list with `patches`, `breps`, `faces`, `edges`, `vertices` and
#'   `extra`.
#' @export
mio_brep_info <- function(info) .Call(R_mio_brep_info, info)

#' Copy an Exodus side channel
#'
#' What an Exodus file says beside its mesh, copied into plain R values:
#' `info_records` (a character vector), `qa_records` (a list with one
#' `c(name, version, date, time)` per producing code) and `assemblies` (a list
#' of `name`, `id`, `type` and `members`). `type` says what the members are, as
#' Exodus codes it: 1 element blocks, 2 node sets, 3 side sets, 16 assemblies;
#' `members` holds their names. `mio_write_with_info()` writes all three back
#' from the handle itself.
#' @param info A format-info handle from `mio_read_with_info()` of an Exodus file.
#' @return A list with `info_records`, `qa_records` and `assemblies`.
#' @export
mio_exodus_info <- function(info) .Call(R_mio_exodus_info, info)

#' @rdname mio_read_with_info
#' @export
mio_format_info_format <- function(info) .Call(R_mio_format_info_format, info)

#' @rdname mio_read_with_info
#' @export
mio_format_info_release <- function(info) invisible(.Call(R_mio_format_info_release, info))

#' @rdname mio_read_with_info
#' @export
mio_format_info_is_open <- function(info) .Call(R_mio_format_info_is_open, info)

#' @rdname mio_read_with_info
#' @export
print.mio_format_info <- function(x, ...) {
  if (!mio_format_info_is_open(x)) {
    cat("<mio_format_info: released>\n")
  } else {
    cat(sprintf("<mio_format_info: %s>\n", mio_format_info_format(x)))
  }
  invisible(x)
}

#' Write a transient (time-series) XDMF file
#'
#' The write half of what `mio_read(time_step = )` and
#' `mio_read_metadata()$time_values` expose on the read side, and the one writer
#' `mio_write()` cannot express: a series is a **stateful** multi-call object.
#' The grid is written once with `mio_xdmf_series_write_points_cells()` and each
#' solve appends a cheap step with `mio_xdmf_series_write_data()`.
#'
#' The `.xdmf` light data is **buffered until the series is finalized**, so the
#' file is only readable after `mio_xdmf_series_flush()`,
#' `mio_xdmf_series_finalize()` or
#' `mio_xdmf_series_release()`. Heavy data for `data_format = "HDF"` goes to a
#' `<path minus extension>.h5` *sibling* of the `.xdmf`.
#'
#' The handle is an external pointer with a registered finalizer, exactly like
#' [mio_mesh()], so it is released (and finalized) on garbage collection;
#' `mio_xdmf_series_release()` does it immediately and is idempotent. A write
#' failure during that implicit finalize cannot be reported from a finalizer,
#' which is why `mio_xdmf_series_finalize()` exists as an explicit call.
#'
#' @param path Path of the `.xdmf`/`.xmf` light-data file to write.
#' @param data_format `"HDF"` (the default; needs an HDF5-enabled library),
#'   `"XML"` (everything inline in the `.xdmf`) or `"Binary"`. An unknown
#'   format, or `"HDF"` against a library built without HDF5, is an error.
#' @param gzip_level Gzip level for `"HDF"` datasets; negative (the default)
#'   means no compression. Ignored by the other formats.
#' @param series A `mio_xdmf_series` object.
#' @param mesh A `mio_mesh`. `mio_xdmf_series_write_points_cells()` uses only
#'   its points, cells and fixed regions; `mio_xdmf_series_write_data()` uses only its
#'   `point_data`/`cell_data`, so a solver can pass the very object it updates
#'   in place. Its cell blocks must match those of the static grid.
#' @param time The step's time value.
#' @param x A `mio_xdmf_series` object.
#' @param mode `"truncate"` (default) starts a fresh series; `"append"`
#'   continues the one already at `path`, if any. A path with no file yet is
#'   simply a fresh series, so a restartable script can always pass `"append"`.
#' @param auto_flush Flush the light data after every
#'   `mio_xdmf_series_write_data()` (default `FALSE`). Off by default because a
#'   flush re-serializes the whole document, making per-step flushing quadratic
#'   in the step count; call `mio_xdmf_series_flush()` on your own cadence
#'   instead.
#' @param ... Ignored.
#' @return `mio_xdmf_series()` returns a new `mio_xdmf_series`.
#'   `mio_xdmf_series_num_steps()` returns the number of steps written so far
#'   (a `double`; R has no native 64-bit integer). The write, finalize and
#'   release functions return `NULL` invisibly.
#'   `mio_xdmf_series_is_open()` returns a single logical.
#' @examples
#' \dontrun{
#' s <- mio_xdmf_series("simulation.xdmf", data_format = "XML")
#' mio_xdmf_series_write_points_cells(s, mesh)
#' for (k in 0:9) {
#'   mio_xdmf_series_write_data(s, k * 0.1, mesh)
#' }
#' mio_xdmf_series_finalize(s)
#' mio_xdmf_series_release(s)
#' }
#' @export
mio_xdmf_series <- function(path, data_format = "HDF", gzip_level = -1L,
                            mode = c("truncate", "append"), auto_flush = FALSE) {
  mode <- match.arg(mode)
  .Call(
    R_mio_xdmf_series_create, as.character(path),
    if (is.null(data_format)) NULL else as.character(data_format),
    as.integer(gzip_level), mode, isTRUE(auto_flush)
  )
}

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_write_points_cells <- function(series, mesh) {
  invisible(.Call(R_mio_xdmf_series_write_points_cells, series, mesh))
}

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_write_data <- function(series, time, mesh) {
  invisible(.Call(R_mio_xdmf_series_write_data, series, as.numeric(time), mesh))
}

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_flush <- function(series) {
  invisible(.Call(R_mio_xdmf_series_flush, series))
}

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_finalized <- function(series) .Call(R_mio_xdmf_series_finalized, series)

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_finalize <- function(series) {
  invisible(.Call(R_mio_xdmf_series_finalize, series))
}

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_num_steps <- function(series) .Call(R_mio_xdmf_series_num_steps, series)

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_release <- function(series) {
  invisible(.Call(R_mio_xdmf_series_release, series))
}

#' @rdname mio_xdmf_series
#' @export
mio_xdmf_series_is_open <- function(series) .Call(R_mio_xdmf_series_is_open, series)

#' @rdname mio_xdmf_series
#' @export
print.mio_xdmf_series <- function(x, ...) {
  if (!mio_xdmf_series_is_open(x)) {
    cat("<mio_xdmf_series: released>\n")
  } else {
    cat(sprintf("<mio_xdmf_series: %g step(s) written>\n", mio_xdmf_series_num_steps(x)))
  }
  invisible(x)
}

# ---------------------------------------------------------------------------
# Sequences: multi-file / transient datasets. See doc/sequences.md.
# ---------------------------------------------------------------------------

#' Open a multi-file / transient sequence
#'
#' An ordered plan over a set of files (or the steps inside one multi-step
#' file), read one step at a time. The handle stores paths, per-file step
#' indices and time values, never a mesh -- which is why
#' \code{mio_sequence_read()} hands back an independent mesh rather than a
#' borrow the sequence would have to cache. That is what keeps a 500-step
#' dataset traversable.
#'
#' Ordering is \strong{natural-numeric}, so \code{out_9.vtu} precedes
#' \code{out_10.vtu}; a lexicographic sort gets that backwards.
#'
#' @param pattern a glob (\code{*} and \code{?} only -- no \code{**}, no
#'   \code{[set]}; the directory part is taken literally).
#' @param format forced input format, or NULL to resolve per file.
#' @param times explicit per-entry times; the count must match.
#' @param time_from one of "auto", "file", "filename", "index".
#' @return an external pointer of class \code{mio_sequence}.
#' @export
mio_sequence <- function(pattern, format = NULL, times = NULL, time_from = "auto") {
  .Call(R_mio_sequence_open, as.character(pattern), format, times,
        as.character(time_from), FALSE)
}

#' Open a sequence from an explicit, ordered path list
#'
#' The order is yours and is kept unless \code{sort = TRUE}.
#' @param paths character vector of file paths.
#' @param format forced input format, or NULL.
#' @param times explicit per-entry times.
#' @param time_from one of "auto", "file", "filename", "index".
#' @param sort natural-numeric sort the list too.
#' @return an external pointer of class \code{mio_sequence}.
#' @export
mio_sequence_list <- function(paths, format = NULL, times = NULL,
                              time_from = "auto", sort = FALSE) {
  .Call(R_mio_sequence_open_list, as.character(paths), format, times,
        as.character(time_from), isTRUE(sort))
}

#' Number of steps in a sequence
#' @param seq a \code{mio_sequence}.
#' @return the step count.
#' @export
mio_sequence_count <- function(seq) .Call(R_mio_sequence_count, seq)

#' Entry i's file path (1-based)
#' @param seq a \code{mio_sequence}.
#' @param index 1-based entry index.
#' @return the path.
#' @export
mio_sequence_path <- function(seq, index) .Call(R_mio_sequence_path, seq, as.integer(index))

#' Entry i's step index within its own file (0 for a single-step file)
#' @param seq a \code{mio_sequence}.
#' @param index 1-based entry index.
#' @return the step index.
#' @export
mio_sequence_step <- function(seq, index) .Call(R_mio_sequence_step, seq, as.integer(index))

#' Entry i's time value
#' @param seq a \code{mio_sequence}.
#' @param index 1-based entry index.
#' @return the time.
#' @export
mio_sequence_time <- function(seq, index) .Call(R_mio_sequence_time, seq, as.integer(index))

#' Where entry i's time came from
#'
#' One of "explicit", "file", "filename" or "index" (the fallback). Reported
#' rather than left to be guessed: "the file said 0.25" and "nothing said
#' anything, so this is position 3" are different facts.
#' @param seq a \code{mio_sequence}.
#' @param index 1-based entry index.
#' @return the source name.
#' @export
mio_sequence_time_source <- function(seq, index) {
  .Call(R_mio_sequence_time_source, seq, as.integer(index))
}

#' Read one step of a sequence
#'
#' The returned mesh is independent of the sequence, which caches nothing.
#' @param seq a \code{mio_sequence}.
#' @param index 1-based entry index.
#' @return a \code{mio_mesh}.
#' @export
mio_sequence_read <- function(seq, index) .Call(R_mio_sequence_read, seq, as.integer(index))

#' Release a sequence handle
#' @param seq a \code{mio_sequence}.
#' @return NULL, invisibly.
#' @export
mio_sequence_free <- function(seq) invisible(.Call(R_mio_sequence_free, seq))

#' Fan-in: write every step of a sequence into one multi-step file
#'
#' Streams -- one mesh alive at a time. A format that cannot hold a series
#' fails naming itself and pointing at \code{\{step\}}, never a silent
#' truncation to the first step.
#' @param seq a \code{mio_sequence}.
#' @param out_path the output file.
#' @param out_format forced output format, or NULL.
#' @param ascii if TRUE, selects XDMF's "XML" data format (everything inline,
#'   no HDF5 needed) instead of the default "HDF".
#' @return NULL, invisibly.
#' @export
mio_sequence_to_timeseries <- function(seq, out_path, out_format = NULL, ascii = FALSE) {
  invisible(.Call(R_mio_sequence_to_timeseries, seq, as.character(out_path), out_format,
                  isTRUE(ascii)))
}

#' Resample a sequence onto new times
#'
#' Writes one file per target time when `out_path` carries \code{\{step\}} or
#' \code{\{index\}}, else one series file. At most two source meshes are held
#' at once. See doc/sequences.md.
#' @param seq a \code{mio_sequence}.
#' @param out_path the output pattern or series file.
#' @param times the target times.
#' @param method \code{"linear"} (blend the bracketing steps), \code{"nearest"}
#'   or \code{"previous"}.
#' @param clamp if TRUE, a time outside the source range takes the end step
#'   instead of failing.
#' @param blend_points if TRUE, linear resampling also blends point coordinates.
#' @param out_format forced output format, or NULL.
#' @return NULL, invisibly.
#' @export
mio_sequence_resample <- function(seq, out_path, times, method = "linear", clamp = FALSE,
                                  blend_points = FALSE, out_format = NULL) {
  m <- match(method, c("linear", "nearest", "previous"))
  if (is.na(m)) stop("meshio++: unknown resample method '", method, "'")
  invisible(.Call(
    R_mio_sequence_resample, seq, as.character(out_path), out_format, as.numeric(times),
    as.numeric(m - 1), isTRUE(clamp), isTRUE(blend_points)
  ))
}

#' Blend two steps of one topology
#'
#' `a` with every floating-point data array replaced by `(1 - w) a + w b`;
#' integer data comes from the nearer step. See doc/sequences.md.
#' @param a,b two \code{mio_mesh} steps with the same points count and blocks.
#' @param w the blend weight.
#' @param blend_points if TRUE, the point coordinates are blended too.
#' @return a new \code{mio_mesh}.
#' @export
mio_blend_steps <- function(a, b, w, blend_points = FALSE) {
  .Call(R_mio_blend_steps, a, b, as.numeric(w), isTRUE(blend_points))
}

#' Fan-out: write each step of a multi-step file to a pattern
#'
#' @param in_path the multi-step input.
#' @param out_pattern must contain \code{\{step\}} or \code{\{index\}}.
#' @param in_format forced input format, or NULL.
#' @param out_format forced output format, or NULL.
#' @return NULL, invisibly.
#' @export
mio_timeseries_to_sequence <- function(in_path, out_pattern, in_format = NULL,
                                       out_format = NULL) {
  invisible(.Call(R_mio_timeseries_to_sequence, as.character(in_path), in_format,
                  as.character(out_pattern), out_format))
}

#' Run a sequence settings document
#'
#' The pipeline schema plus \code{Mode}, \code{Input.Pattern},
#' \code{Input.Paths}, \code{Input.Times} and \code{Input.TimeFrom}. A document
#' using none of those behaves exactly as \code{mio_pipeline_run_file()}.
#' @param settings_path path of the settings.json.
#' @return NULL, invisibly.
#' @export
mio_sequence_pipeline_run_file <- function(settings_path) {
  invisible(.Call(R_mio_sequence_pipeline_run_file, as.character(settings_path)))
}

#' Run a sequence settings document given as JSON text
#' @param json_text the document.
#' @return NULL, invisibly.
#' @export
mio_sequence_pipeline_run_json <- function(json_text) {
  invisible(.Call(R_mio_sequence_pipeline_run_json, as.character(json_text)))
}

#' Pipeline structured reports as JSON
#'
#' Execute once and return JSON with steps (op plus PascalCase counters) and
#' warnings. Non-finite counters are null. No JSON package is required; callers
#' can parse the string with jsonlite if desired. Existing status-only APIs remain.
#' @param path Settings file path.
#' @param text Settings JSON text.
#' @return A JSON character scalar. Requires a JSON-enabled native build.
#' @export
mio_pipeline_run_file_report <- function(path) {
  .Call(R_mio_pipeline_run_file_report, as.character(path))
}
#' @rdname mio_pipeline_run_file_report
#' @export
mio_pipeline_run_json_report <- function(text) {
  .Call(R_mio_pipeline_run_json_report, as.character(text))
}
#' @rdname mio_pipeline_run_file_report
#' @export
mio_sequence_pipeline_run_file_report <- function(path) {
  .Call(R_mio_sequence_pipeline_run_file_report, as.character(path))
}
#' @rdname mio_pipeline_run_file_report
#' @export
mio_sequence_pipeline_run_json_report <- function(text) {
  .Call(R_mio_sequence_pipeline_run_json_report, as.character(text))
}

#' @rdname mio_extract_surface
#' @export
mio_grid <- function(dims, origin = c(0, 0, 0), spacing = c(1, 1, 1),
                     max_cells = 20000000) {
  .Call(
    R_mio_grid, as.numeric(dims), as.numeric(origin), as.numeric(spacing),
    as.numeric(max_cells)
  )
}

#' Parametric mesh generators
#'
#' Build a shape from parameters, like `mio_grid()`, with named side regions
#' and exact mid-edge nodes for `order = 2`. See `doc/primitives.md` for the
#' point and cell order of every shape.
#'
#' @param dims Cell counts: `c(nx, ny)` for `mio_rectangle()`, `c(nx, ny, nz)`
#'   for `mio_box()`.
#' @param size Side lengths of a rectangle or box.
#' @param origin Lo corner of a rectangle or box.
#' @param radius Radius of a disk, sphere or cylinder.
#' @param height Height of a cylinder.
#' @param n Cells across a disk's diameter (quads) or its number of rings
#'   (triangles).
#' @param nu,nv Points per ring and latitude bands of `mio_uv_sphere()`.
#' @param nxy,nz Cells across and layers of `mio_cylinder()`.
#' @param subdivisions 1-to-4 splits of `mio_icosa_sphere()`.
#' @param center Centre of a disk, sphere, cylinder or planar domain.
#' @param sides,rings Sides and radial rings of `mio_ngon()`.
#' @param inner_radius,outer_radius,ntheta,nr,angle Radii, cells around, cells
#'   across the gap and opening angle (radians) of `mio_annulus()`; `ntheta`
#'   and `nr` are also the divisions of `mio_plate_with_hole()` (as `nt`, `nr`).
#' @param nt Cells around the hole per 90 degree block of
#'   `mio_plate_with_hole()`.
#' @param edge Side length of a `mio_honeycomb()` hexagon.
#' @param cell_type `"quad"`, `"triangle"`, `"hexahedron"`, `"tetra"` or
#'   `"wedge"`, as the shape allows; `""` is the shape's default.
#' @param split Triangle layout of `mio_rectangle()`: `"zigzag"`, `"up"`,
#'   `"down"` or `"center"`.
#' @param order 1, 2 for quadratic cells on the exact geometry, or 3 to 10 for
#'   the `VTK_LAGRANGE_*` family.
#' @param max_cells Refuse a mesh larger than this, by name.
#' @param complete With `order = 2`, the full-Lagrange types (`quad9`,
#'   `hexahedron27`, `wedge18`) instead of the serendipity ones.
#' @param start,end End points of `mio_line()`.
#' @param pitch,turns Rise per turn and number of turns of `mio_helix()`.
#' @param seed The splitmix64 seed of `mio_box_points()`.
#' @param major_radius,minor_radius Radii of `mio_torus()` and
#'   `mio_solid_torus()`.
#' @param width,num_twists Width and half-twists of `mio_moebius()`.
#' @param ncap Rings on each cap of `mio_capsule()`.
#' @param name The solid of `mio_platonic()`: `"tetrahedron"`, `"cube"`,
#'   `"octahedron"`, `"dodecahedron"` or `"icosahedron"`.
#' @param ratio Layer thickness ratio of `mio_spherical_shell()` and `mio_pipe()`.
#' @param types Comma-separated meshio cell type names for
#'   `mio_reference_cells()`; `""` means every supported type.
#' @param pairs Two cells sharing a facet instead of one (linear types).
#' @return A `mio_mesh` handle.
#' @name mio_generators
NULL

mio_generate_ <- function(shape, counts, size = c(1, 1, 1), origin = c(0, 0, 0),
                          radius = 1, height = 1, cell_type = "", split = "zigzag",
                          order = 1, max_cells = 20000000, radius2 = 0.5,
                          angle = 2 * pi, num_twists = 1, complete = FALSE, ratio = 1,
                          seed = 0) {
  .Call(
    R_mio_generate, as.character(shape), as.numeric(counts), as.numeric(size),
    as.numeric(origin), as.numeric(radius), as.numeric(height),
    as.character(cell_type), as.character(split), as.integer(order),
    as.numeric(max_cells), as.numeric(radius2), as.numeric(angle),
    as.integer(num_twists), as.logical(complete), as.numeric(ratio), as.numeric(seed)
  )
}

#' @rdname mio_generators
#' @export
mio_rectangle <- function(dims = c(1, 1), size = c(1, 1), origin = c(0, 0, 0),
                          cell_type = "quad", split = "zigzag", order = 1,
                          max_cells = 20000000, complete = FALSE) {
  mio_generate_("rectangle", dims, c(size, 1)[1:3], origin, cell_type = cell_type,
                split = split, order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_box <- function(dims = c(1, 1, 1), size = c(1, 1, 1), origin = c(0, 0, 0),
                    cell_type = "hexahedron", order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("box", dims, size, origin, cell_type = cell_type, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_disk <- function(radius = 1, n = 8, center = c(0, 0, 0), cell_type = "quad",
                     order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("disk", n, origin = center, radius = radius, cell_type = cell_type,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_uv_sphere <- function(radius = 1, nu = 16, nv = 8, center = c(0, 0, 0),
                          cell_type = "triangle", order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("uv_sphere", c(nu, nv), origin = center, radius = radius,
                cell_type = cell_type, order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_icosa_sphere <- function(radius = 1, subdivisions = 2, center = c(0, 0, 0),
                             order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("icosa_sphere", subdivisions, origin = center, radius = radius,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_cylinder <- function(radius = 1, height = 1, nxy = 8, nz = 8,
                         center = c(0, 0, 0), cell_type = "hexahedron", order = 1,
                         max_cells = 20000000, complete = FALSE) {
  mio_generate_("cylinder", c(nxy, nz), origin = center, radius = radius,
                height = height, cell_type = cell_type, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_reference_triangle <- function(n = 4, size = c(1, 1), origin = c(0, 0, 0),
                                   order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("reference_triangle", n, c(size, 1)[1:3], origin, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_ngon <- function(sides = 6, radius = 1, rings = 1, center = c(0, 0, 0),
                     order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("ngon", c(sides, rings), origin = center, radius = radius,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_annulus <- function(inner_radius = 0.5, outer_radius = 1, ntheta = 16, nr = 4,
                        angle = 2 * pi, center = c(0, 0, 0), cell_type = "quad",
                        order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("annulus", c(ntheta, nr), origin = center, radius = outer_radius,
                radius2 = inner_radius, angle = angle, cell_type = cell_type,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_lshape <- function(n = 4, size = 2, center = c(0, 0, 0), cell_type = "quad",
                       order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("lshape", n, rep(size, 3), center, cell_type = cell_type,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_plate_with_hole <- function(radius = 0.25, size = 1, nt = 8, nr = 4,
                                center = c(0, 0, 0), cell_type = "quad", order = 1,
                                max_cells = 20000000, complete = FALSE) {
  mio_generate_("plate_with_hole", c(nt, nr), rep(size, 3), center, radius = radius,
                cell_type = cell_type, order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_honeycomb <- function(dims = c(4, 4), edge = 1, origin = c(0, 0, 0),
                          max_cells = 20000000) {
  mio_generate_("honeycomb", dims, rep(edge, 3), origin, max_cells = max_cells)
}

#' @rdname mio_generators
#' @export
mio_line <- function(n = 8, start = c(0, 0, 0), end = c(1, 0, 0), order = 1,
                     max_cells = 20000000, complete = FALSE) {
  mio_generate_("line", n, end, start, order = order, max_cells = max_cells,
                complete = complete)
}

#' @rdname mio_generators
#' @export
mio_circle <- function(radius = 1, n = 16, center = c(0, 0, 0), order = 1,
                       max_cells = 20000000, complete = FALSE) {
  mio_generate_("circle", n, origin = center, radius = radius, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_helix <- function(radius = 1, pitch = 1, turns = 2, n = 32, center = c(0, 0, 0),
                      order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("helix", n, origin = center, radius = radius, height = pitch,
                angle = 2 * pi * turns, order = order, max_cells = max_cells,
                complete = complete)
}

#' @rdname mio_generators
#' @export
mio_sphere_points <- function(n = 100, radius = 1, center = c(0, 0, 0),
                              max_cells = 20000000) {
  mio_generate_("sphere_points", n, origin = center, radius = radius,
                max_cells = max_cells)
}

#' @rdname mio_generators
#' @export
mio_box_points <- function(n = 100, size = c(1, 1, 1), origin = c(0, 0, 0), seed = 0,
                           max_cells = 20000000) {
  mio_generate_("box_points", n, size, origin, seed = seed, max_cells = max_cells)
}

#' @rdname mio_generators
#' @export
mio_tetra_sphere <- function(radius = 1, subdivisions = 3, center = c(0, 0, 0),
                             order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("tetra_sphere", subdivisions, origin = center, radius = radius,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_octa_sphere <- function(radius = 1, subdivisions = 2, center = c(0, 0, 0),
                            order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("octa_sphere", subdivisions, origin = center, radius = radius,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_cube_sphere <- function(radius = 1, n = 4, center = c(0, 0, 0), cell_type = "quad",
                            order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("cube_sphere", n, origin = center, radius = radius,
                cell_type = cell_type, order = order, max_cells = max_cells,
                complete = complete)
}

#' @rdname mio_generators
#' @export
mio_geo_sphere <- function(radius = 1, n = 4, center = c(0, 0, 0), order = 1,
                           max_cells = 20000000, complete = FALSE) {
  mio_generate_("geo_sphere", n, origin = center, radius = radius, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_torus <- function(major_radius = 1, minor_radius = 0.25, nu = 32, nv = 16,
                      center = c(0, 0, 0), cell_type = "quad", order = 1,
                      max_cells = 20000000, complete = FALSE) {
  mio_generate_("torus", c(nu, nv), origin = center, radius = major_radius,
                radius2 = minor_radius, cell_type = cell_type, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_moebius <- function(radius = 1, width = 0.5, nu = 32, nv = 4, num_twists = 1,
                        center = c(0, 0, 0), cell_type = "quad", order = 1,
                        max_cells = 20000000, complete = FALSE) {
  mio_generate_("moebius", c(nu, nv), origin = center, radius = radius, radius2 = width,
                num_twists = num_twists, cell_type = cell_type, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_tube <- function(radius = 1, height = 1, ntheta = 16, nz = 4, center = c(0, 0, 0),
                     cell_type = "quad", order = 1, max_cells = 20000000,
                     complete = FALSE) {
  mio_generate_("tube", c(ntheta, nz), origin = center, radius = radius, height = height,
                cell_type = cell_type, order = order, max_cells = max_cells,
                complete = complete)
}

#' @rdname mio_generators
#' @export
mio_cone <- function(radius = 1, height = 1, ntheta = 16, nz = 4, center = c(0, 0, 0),
                     cell_type = "quad", order = 1, max_cells = 20000000,
                     complete = FALSE) {
  mio_generate_("cone", c(ntheta, nz), origin = center, radius = radius, height = height,
                cell_type = cell_type, order = order, max_cells = max_cells,
                complete = complete)
}

#' @rdname mio_generators
#' @export
mio_capsule <- function(radius = 0.5, height = 1, ntheta = 16, nz = 4, ncap = 4,
                        center = c(0, 0, 0), cell_type = "quad", order = 1,
                        max_cells = 20000000, complete = FALSE) {
  mio_generate_("capsule", c(ntheta, nz, ncap), origin = center, radius = radius,
                height = height, cell_type = cell_type, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_box_surface <- function(dims = c(1, 1, 1), size = c(1, 1, 1), origin = c(0, 0, 0),
                            cell_type = "quad", order = 1, max_cells = 20000000,
                            complete = FALSE) {
  mio_generate_("box_surface", dims, size, origin, cell_type = cell_type, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_platonic <- function(name = "icosahedron", radius = 1, center = c(0, 0, 0),
                         max_cells = 20000000) {
  faces <- c(tetrahedron = 4, cube = 6, octahedron = 8, dodecahedron = 12,
             icosahedron = 20)
  if (!name %in% names(faces)) stop("unknown platonic solid '", name, "'")
  mio_generate_("platonic", faces[[name]], origin = center, radius = radius,
                max_cells = max_cells)
}

#' @rdname mio_generators
#' @export
mio_ball <- function(radius = 1, n = 4, center = c(0, 0, 0), cell_type = "hexahedron",
                     order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("ball", n, origin = center, radius = radius, cell_type = cell_type,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_spherical_shell <- function(inner_radius = 0.5, outer_radius = 1, n = 4, nr = 2,
                                ratio = 1, center = c(0, 0, 0), order = 1,
                                max_cells = 20000000, complete = FALSE) {
  mio_generate_("spherical_shell", c(n, nr), origin = center, radius = outer_radius,
                radius2 = inner_radius, ratio = ratio, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_pipe <- function(inner_radius = 0.5, outer_radius = 1, height = 1, ntheta = 16,
                     nr = 2, nz = 4, ratio = 1, center = c(0, 0, 0), order = 1,
                     max_cells = 20000000, complete = FALSE) {
  mio_generate_("pipe", c(ntheta, nr, nz), origin = center, radius = outer_radius,
                radius2 = inner_radius, height = height, ratio = ratio, order = order,
                max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_fichera <- function(n = 2, size = 2, center = c(0, 0, 0), cell_type = "hexahedron",
                        order = 1, max_cells = 20000000, complete = FALSE) {
  mio_generate_("fichera", n, rep(size, 3), center, cell_type = cell_type,
                order = order, max_cells = max_cells, complete = complete)
}

#' @rdname mio_generators
#' @export
mio_solid_torus <- function(major_radius = 1, minor_radius = 0.25, n = 4, nu = 32,
                            center = c(0, 0, 0), order = 1, max_cells = 20000000,
                            complete = FALSE) {
  mio_generate_("solid_torus", c(n, nu), origin = center, radius = major_radius,
                radius2 = minor_radius, order = order, max_cells = max_cells,
                complete = complete)
}

#' @rdname mio_generators
#' @export
mio_reference_cells <- function(types = "", pairs = FALSE) {
  .Call(R_mio_reference_cells, as.character(paste(types, collapse = ",")),
        as.logical(pairs))
}

#' @rdname mio_extract_surface
#' @export
mio_octree <- function(mesh, root_cells = NULL, min_level = 0, max_level = 4,
                       bounds = NULL, padding = 0, padding_relative = 0,
                       dimension = 0, sample_distance = 0, balance = "face",
                       fill = "all", sign = "pseudonormal", attach_distance = FALSE,
                       even_odd = FALSE, max_cells = 20000000,
                       watertight_check = "warn", transition = "hanging",
                       snap = FALSE, surface_level = -1, curvature_threshold = 0,
                       feature_angle = 0, size_array = "", plane = "auto") {
  transitions <- c(hanging = 0L, polyhedra = 1L, templates = 2L)
  planes <- c(auto = 0L, xy = 1L, xz = 2L, yz = 3L)
  if (!transition %in% names(transitions)) stop("unknown transition '", transition, "'")
  if (!plane %in% names(planes)) stop("unknown plane '", plane, "'")
  balances <- c(none = 0L, face = 1L, full = 2L)
  fills <- c(all = 0L, surface = 1L, inside = 2L)
  signs <- c(unsigned = 0L, pseudonormal = 1L, `winding-number` = 2L)
  checks <- c(off = 0L, warn = 1L, error = 2L)
  if (!balance %in% names(balances)) stop("unknown balance '", balance, "'")
  if (!fill %in% names(fills)) stop("unknown fill '", fill, "'")
  if (!sign %in% names(signs)) stop("unknown sign '", sign, "'")
  if (!watertight_check %in% names(checks)) {
    stop("unknown watertight check '", watertight_check, "'")
  }
  .Call(
    R_mio_octree, mesh,
    if (is.null(root_cells)) numeric(0) else as.numeric(root_cells),
    as.numeric(min_level), as.numeric(max_level),
    if (is.null(bounds)) numeric(0) else as.numeric(bounds),
    as.numeric(padding), as.numeric(padding_relative), as.numeric(dimension),
    as.numeric(sample_distance), balances[[balance]], fills[[fill]],
    signs[[sign]], isTRUE(attach_distance), isTRUE(even_odd),
    as.numeric(max_cells), checks[[watertight_check]],
    transitions[[transition]], isTRUE(snap), as.numeric(surface_level),
    as.numeric(curvature_threshold), as.numeric(feature_angle),
    as.character(size_array), planes[[plane]]
  )
}

#' Mesh the inside of a skin on a balanced octree
#'
#' Conforming graded tetrahedra by default (`output = "tet"`), or the
#' castellated leaves (`output = "castellated"`) with surrogate-boundary regions
#' and `sdf:distance` / `sdf:closest_point`; `"hex"` is the all-hexahedral dual.
#' Every option left `NULL` keeps the default `mio_octree_mesh_opts_init()` sets
#' on the C side; the defaults below are those. See `doc/octree_mesh.md` for
#' every option and report field.
#'
#' @param mesh The skin (any surface; the boundary of a volume mesh is taken).
#' @param output `"tet"` (default), `"castellated"` or `"hex"`.
#' @param min_size Smallest leaf edge; `0` (default) is `max_size / 32`.
#' @param max_size Largest leaf edge; `0` (default) is an eighth of the skin's
#'   bounding-box diagonal.
#' @param max_level Cap on the finest level (at most 19); `-1` (default) from
#'   the sizes.
#' @param bounds `c(xlo, ylo, zlo, xhi, yhi, zhi)` to mesh instead of the padded
#'   bounding box.
#' @param padding,padding_relative Padding on every side, in world units
#'   (default `0`) and as a fraction of the diagonal (default `0.1`).
#' @param curvature_angle Degrees a leaf edge may subtend on the skin (default
#'   `15`); `0` disables the curvature size.
#' @param feature_angle Edges sharper than this dihedral, in degrees, are
#'   features (default `30`).
#' @param corner_angle A feature turning by more than this is a corner (default
#'   `30`).
#' @param feature_size Size along feature edges; `0` (default) is `min_size`.
#' @param gap_cells Leaves across the local thickness (default `2`); `0`
#'   disables it.
#' @param gap_outside Also resolve gaps outside the skin (default `FALSE`).
#' @param size_array A `point_data` array of target sizes on the skin.
#' @param surface_region Restrict the skin to this cell region.
#' @param grading_layers Rings of leaves around every cut leaf at its level
#'   (default `1`).
#' @param skin_grading `"graded"` (default) or `"uniform"`.
#' @param surface_size The skin size under uniform grading; `0` (default) is the
#'   smallest the field asks for.
#' @param winding_threshold Inside where the winding number exceeds this
#'   (default `0.5`).
#' @param winding_beta Fast winding number accuracy (default `2`); `0` sums
#'   every triangle.
#' @param conformity `"stuffing"` (default) or `"cleaving"` (tetrahedral output).
#' @param alpha_long,alpha_short Stuffing thresholds on long and short lattice
#'   edges (defaults `0.24799` and `0.40173`).
#' @param preserve_features Snap the boundary to feature corners and edges
#'   (default `TRUE`).
#' @param fit_iterations Rounds of optimisation (default `5`); `0` disables
#'   them.
#' @param dihedral_floor_guard Undo optimisation moves that worsen the dihedral
#'   angles (default `TRUE`).
#' @param fill Castellated output: `"inside"` (default), `"all"` or `"cover"`.
#' @param keep_outside Tetrahedral output: also mesh the outside (default
#'   `FALSE`).
#' @param attach_distance Attach `sdf:distance` (default `TRUE`).
#' @param attach_quality Attach the `quality:*` cell data (default `FALSE`).
#' @param pillow Hexahedral output: a boundary layer of hexahedra (default
#'   `TRUE`).
#' @param hex_grading Hexahedral output: `"uniform"` (default, one grid at the
#'   skin's size) or `"graded"` (the octree's grading, through dual transition
#'   schemes).
#' @param untangle_iterations Hexahedral output: untangling iterations (default
#'   `50`).
#' @param max_cells Refuse an octree with more leaves (default `20000000`).
#' @param max_tets Refuse an output with more cells (default `100000000`).
#' @param volume_fix Tetrahedral output: run the volume fix after the
#'   optimisation (default `TRUE`).
#' @param zero_volume_factor A tetrahedron is degenerate under this fraction of
#'   its longest edge cubed (default `1e-6`).
#' @param cap_flatness A flat tetrahedron is a cap when its apex's height over
#'   the opposite face is under this fraction of the face's size (default
#'   `0.01`).
#' @param crossing_margin,crossing_gap A sliver's opposite edges cross when the
#'   crossing lies this far inside both (a fraction in `[0, 0.5)`, default
#'   `0.01`) and the edges come this close, relative to the shorter one
#'   (default `0.05`).
#' @param hex_retries Hexahedral output: how many other grids are tried when a
#'   hexahedron's scaled Jacobian is under 0.2 (default 4).
#' @param hex_balance Graded hexahedral output: `"strong"` (default) or `"weak"`.
#' @return A named list: `mesh`, the report fields of `mio_octree_mesh_report`
#'   (`output` as its name, `guarantee_applies` as a logical, `origin` and
#'   `root_cells` as length-3 vectors, every count as a double), `leaves_per_level`
#'   (a double vector from level 0), `timings` (seconds per stage, named by
#'   stage) and `warnings`, a character vector with one entry per warning.
#' @export
mio_octree_mesh <- function(mesh, output = NULL, min_size = NULL, max_size = NULL,
                            max_level = NULL, bounds = NULL, padding = NULL,
                            padding_relative = NULL, curvature_angle = NULL,
                            feature_angle = NULL, corner_angle = NULL,
                            feature_size = NULL, gap_cells = NULL, gap_outside = NULL,
                            size_array = NULL, surface_region = NULL,
                            grading_layers = NULL, skin_grading = NULL,
                            surface_size = NULL, winding_threshold = NULL,
                            winding_beta = NULL, conformity = NULL, alpha_long = NULL,
                            alpha_short = NULL, preserve_features = NULL,
                            fit_iterations = NULL, dihedral_floor_guard = NULL,
                            fill = NULL, keep_outside = NULL, attach_distance = NULL,
                            attach_quality = NULL, pillow = NULL,
                            hex_grading = NULL, untangle_iterations = NULL,
                            max_cells = NULL, max_tets = NULL, volume_fix = NULL,
                            zero_volume_factor = NULL, cap_flatness = NULL,
                            crossing_margin = NULL, crossing_gap = NULL,
                            hex_retries = NULL, hex_balance = NULL) {
  code <- function(value, table, what) {
    if (is.null(value)) {
      return(NULL)
    }
    if (length(value) != 1 || !value %in% names(table)) {
      stop("unknown ", what, " '", paste(value, collapse = ","), "'")
    }
    table[[value]]
  }
  num <- function(x) if (is.null(x)) NULL else as.numeric(x)
  flag <- function(x) if (is.null(x)) NULL else isTRUE(x)
  name <- function(x) if (is.null(x)) NULL else as.character(x)
  res <- .Call(
    R_mio_octree_mesh, mesh,
    code(output, c(castellated = 0L, tet = 1L, hex = 2L), "output"),
    code(conformity, c(stuffing = 0L, cleaving = 1L), "conformity"),
    code(skin_grading, c(graded = 0L, uniform = 1L), "skin grading"),
    code(fill, c(all = 0L, inside = 1L, cover = 2L), "fill"),
    if (is.null(bounds)) numeric(0) else as.numeric(bounds),
    name(size_array), name(surface_region),
    num(min_size), num(max_size), num(padding), num(padding_relative),
    num(curvature_angle), num(feature_angle), num(corner_angle), num(feature_size),
    num(gap_cells), num(surface_size), num(winding_threshold), num(winding_beta),
    num(alpha_long), num(alpha_short), num(max_level), num(grading_layers),
    num(fit_iterations), num(untangle_iterations), num(max_cells), num(max_tets),
    flag(gap_outside), flag(preserve_features), flag(dihedral_floor_guard),
    flag(keep_outside), flag(attach_distance), flag(attach_quality), flag(pillow),
    code(hex_grading, c(uniform = 0L, graded = 1L), "hex grading"),
    flag(volume_fix), num(zero_volume_factor), num(cap_flatness), num(crossing_margin),
    num(crossing_gap), num(hex_retries),
    code(hex_balance, c(strong = 0L, weak = 1L), "hex balance")
  )
  res$warnings <- if (nzchar(res$warnings)) {
    strsplit(res$warnings, "\n", fixed = TRUE)[[1]]
  } else {
    character(0)
  }
  stages <- if (nzchar(res$stage_names)) {
    strsplit(res$stage_names, "\n", fixed = TRUE)[[1]]
  } else {
    character(0)
  }
  res$timings <- res$stage_seconds
  names(res$timings) <- stages
  res$stage_names <- NULL
  res$stage_seconds <- NULL
  res
}

#' @rdname mio_extract_surface
#' @export
mio_voxelize <- function(mesh, resolution = NULL, cell_size = 0, bounds = NULL,
                         padding = 0, padding_relative = 0, fill = "all",
                         sign = "pseudonormal", attach_occupancy = FALSE,
                         max_cells = 20000000, watertight_check = "warn",
                         plane = "auto") {
  fills <- c(all = 0L, surface = 1L, inside = 2L)
  signs <- c(unsigned = 0L, pseudonormal = 1L, `winding-number` = 2L)
  checks <- c(off = 0L, warn = 1L, error = 2L)
  planes <- c(auto = 0L, xy = 1L, xz = 2L, yz = 3L)
  if (!fill %in% names(fills)) stop("unknown fill '", fill, "'")
  if (!plane %in% names(planes)) stop("unknown plane '", plane, "'")
  if (!sign %in% names(signs)) stop("unknown sign '", sign, "'")
  if (!watertight_check %in% names(checks)) {
    stop("unknown watertight check '", watertight_check, "'")
  }
  .Call(
    R_mio_voxelize, mesh,
    if (is.null(resolution)) numeric(0) else as.numeric(resolution),
    as.numeric(cell_size),
    if (is.null(bounds)) numeric(0) else as.numeric(bounds),
    as.numeric(padding), as.numeric(padding_relative),
    fills[[fill]], signs[[sign]], isTRUE(attach_occupancy),
    as.numeric(max_cells), checks[[watertight_check]], planes[[plane]]
  )
}

#' @rdname mio_extract_surface
#' @export
mio_crop_predicate <- function(mesh, array, compare = "<", value = 0,
                               record_ids = FALSE) {
  comparisons <- c(
    `<` = 0L, `<=` = 1L, `>` = 2L, `>=` = 3L, `==` = 4L, `!=` = 5L
  )
  if (!compare %in% names(comparisons)) stop("unknown comparison '", compare, "'")
  .Call(
    R_mio_crop_predicate, mesh, as.character(array), comparisons[[compare]],
    as.numeric(value), isTRUE(record_ids)
  )
}

#' @rdname mio_extract_surface
#' @export
mio_compute_sdf <- function(mesh, structure = "voxel", resolution = NULL,
                            cell_size = 0, bounds = NULL, padding = 0,
                            padding_relative = 0.1, root_resolution = 8,
                            max_depth = 4, band_cells = 1, record_levels = TRUE,
                            max_cells = 20000000, sign = "pseudonormal",
                            location = "corner", band = 0,
                            watertight_check = "warn") {
  structures <- c(voxel = 0L, octree = 1L)
  signs <- c(unsigned = 0L, pseudonormal = 1L, `winding-number` = 2L)
  # The SDF locations, NOT `.mio_location`'s point/cell/field data locations.
  locations <- c(corner = 0L, point = 0L, center = 1L, centre = 1L, cell = 1L)
  checks <- c(off = 0L, warn = 1L, error = 2L)
  if (!structure %in% names(structures)) stop("unknown structure '", structure, "'")
  if (!sign %in% names(signs)) stop("unknown sign '", sign, "'")
  if (!location %in% names(locations)) stop("unknown location '", location, "'")
  if (!watertight_check %in% names(checks)) {
    stop("unknown watertight check '", watertight_check, "'")
  }
  .Call(
    R_mio_compute_sdf, mesh, structures[[structure]],
    if (is.null(resolution)) numeric(0) else as.numeric(resolution),
    as.numeric(cell_size),
    if (is.null(bounds)) numeric(0) else as.numeric(bounds),
    as.numeric(padding), as.numeric(padding_relative),
    as.numeric(root_resolution), as.numeric(max_depth), as.numeric(band_cells),
    isTRUE(record_levels), as.numeric(max_cells), signs[[sign]],
    locations[[location]], as.numeric(band), checks[[watertight_check]]
  )
}

#' @rdname mio_extract_surface
#' @export
mio_surface_watertight_check <- function(mesh) {
  .Call(R_mio_surface_watertight_check, mesh)
}

#' @rdname mio_extract_surface
#' @export
mio_sample_distance <- function(mesh, points, sign = "pseudonormal", band = 0,
                                watertight_check = "warn") {
  signs <- c(unsigned = 0L, pseudonormal = 1L, `winding-number` = 2L)
  checks <- c(off = 0L, warn = 1L, error = 2L)
  if (!sign %in% names(signs)) stop("unknown sign '", sign, "'")
  if (!watertight_check %in% names(checks)) {
    stop("unknown watertight check '", watertight_check, "'")
  }
  .Call(
    R_mio_sample_distance, mesh, as.matrix(points), signs[[sign]],
    as.numeric(band), checks[[watertight_check]]
  )
}

#' @rdname mio_extract_surface
#' @export
mio_distance_to_surface <- function(mesh, surface, sign = "pseudonormal",
                                    location = "corner", band = 0,
                                    record_inside = FALSE, watertight_check = "warn") {
  signs <- c(unsigned = 0L, pseudonormal = 1L, `winding-number` = 2L)
  locations <- c(corner = 0L, point = 0L, center = 1L, centre = 1L, cell = 1L)
  checks <- c(off = 0L, warn = 1L, error = 2L)
  if (!sign %in% names(signs)) stop("unknown sign '", sign, "'")
  if (!location %in% names(locations)) stop("unknown location '", location, "'")
  if (!watertight_check %in% names(checks)) {
    stop("unknown watertight check '", watertight_check, "'")
  }
  .Call(
    R_mio_distance_to_surface, mesh, surface, signs[[sign]], locations[[location]],
    as.numeric(band), isTRUE(record_inside), checks[[watertight_check]]
  )
}

#' Run an expression with a provenance scope open
#'
#' Any `mio_write()` inside `expr` records the richer provenance block --
#' source, target, operation chain, conversion assumptions, timestamp -- into
#' the file's header slot, where the format has one. With no scope open a
#' writer emits only the one-line credit, which is the default everywhere.
#'
#' The scope is closed on exit even if `expr` throws: R has no RAII, so this
#' wrapper pairs the underlying begin/end C calls with `on.exit()`, the same
#' shape `mio_xdmf_series()` uses to give a C handle an R-shaped lifetime.
#'
#' @param expr Expression to evaluate with the scope open.
#' @param mode One of `"off"`, `"best_effort"` (default) or `"required"`.
#'   `"required"` errors for a format whose header slot cannot hold a block
#'   at all; it does **not** error merely because a slot is too small for the
#'   full block, since degrading to the credit line is that slot's honest
#'   maximum. See `doc/provenance.md`.
#' @return The value of `expr`.
#' @examples
#' \dontrun{
#' mio_with_provenance({
#'   mio_provenance_source("bracket.msh", "gmsh")
#'   mio_provenance_note("regions-dropped", "Side regions have no VTU equivalent")
#'   mio_write(mesh, "out.vtu")
#' })
#' }
#' @export
mio_with_provenance <- function(expr, mode = c("best_effort", "off", "required")) {
  mode <- match.arg(mode)
  code <- switch(mode, off = 0L, best_effort = 1L, required = 2L)
  .Call("R_mio_provenance_begin", code, PACKAGE = "meshioplusplus")
  on.exit(.Call("R_mio_provenance_end", PACKAGE = "meshioplusplus"), add = TRUE)
  expr
}

#' Record one conversion assumption against the active provenance scope
#'
#' A no-op outside a scope, so it is safe to call unconditionally.
#'
#' @param category Short stable slug, e.g. `"regions-dropped"` or `"dtype"`.
#' @param detail Human-readable specifics.
#' @return `NULL`, invisibly.
#' @export
mio_provenance_note <- function(category, detail) {
  .Call("R_mio_provenance_note", as.character(category), as.character(detail),
        PACKAGE = "meshioplusplus")
  invisible(NULL)
}

#' Record where a mesh came from, on the active provenance scope
#'
#' A no-op outside a scope.
#'
#' @param path Source file path.
#' @param format Source format name.
#' @return `NULL`, invisibly.
#' @export
mio_provenance_source <- function(path, format) {
  .Call("R_mio_provenance_set_source", as.character(path), as.character(format),
        PACKAGE = "meshioplusplus")
  invisible(NULL)
}

#' Record what was actually written, on the active provenance scope
#'
#' Records the encoding/codec/float format actually used, as opposed to what
#' was requested. A no-op outside a scope.
#'
#' @param format Target format name.
#' @param encoding,codec,float_format Optional; empty when not applicable.
#' @return `NULL`, invisibly.
#' @export
mio_provenance_target <- function(format, encoding = "", codec = "", float_format = "") {
  .Call("R_mio_provenance_set_target", as.character(format), as.character(encoding),
        as.character(codec), as.character(float_format), PACKAGE = "meshioplusplus")
  invisible(NULL)
}

#' Undo the green closures of a refined mesh from its own hierarchy
#'
#' The single-mesh form of [mio_undo_green()] (roadmap 9.6.1): the green
#' groups come from the `refine:cell_id`/`refine:parent_id` arrays `fine`
#' carries (a `record_hierarchy = TRUE` refine).
#'
#' @param fine A `mio_mesh` from `mio_refine(..., record_hierarchy = TRUE)`.
#' @return A list of `mesh`, `num_groups_undone` and `num_cells_removed`.
#' @export
mio_undo_green_fine <- function(fine) {
  .Call(R_mio_undo_green_fine, fine)
}

.mio_split_warnings <- function(res) {
  res$warnings <- if (nzchar(res$warnings)) strsplit(res$warnings, "\n", fixed = TRUE)[[1]] else character()
  res
}

#' Smooth subdivision of a surface
#'
#' Loop (`"loop"`, triangles) or Catmull-Clark (`"catmull_clark"`, polygons
#' to quads) subdivision with Hoppe crease and boundary rules (roadmap 9.2).
#' See `doc/subdivide_surface.md`.
#'
#' @param mesh A `mio_mesh` surface.
#' @param scheme `"loop"` or `"catmull_clark"`.
#' @param levels Subdivision levels (0 returns a copy).
#' @param crease_angle Dihedral angle in degrees above which an edge is a
#'   sharp crease (0 or less disables).
#' @param preserve_boundary Apply the boundary crease rules.
#' @param interpolate_point_data Interpolate floating-point `point_data`.
#' @param record_parent_ids Attach `subdivide:parent_cell`.
#' @return A list of `mesh`, `num_crease_edges`, `num_boundary_edges` and
#'   `warnings`.
#' @export
mio_subdivide_surface <- function(mesh, scheme = "loop", levels = 1L, crease_angle = 60,
                                  preserve_boundary = TRUE, interpolate_point_data = TRUE,
                                  record_parent_ids = FALSE) {
  .mio_split_warnings(.Call(
    R_mio_subdivide_surface, mesh, as.character(scheme), as.integer(levels),
    as.numeric(crease_angle), isTRUE(preserve_boundary), isTRUE(interpolate_point_data),
    isTRUE(record_parent_ids)
  ))
}

#' Physical units of point and cell data
#'
#' `mio_set_field_unit` declares the unit of a data array from a unit name
#' (`"m"`, `"mm"`, `"MPa"`, `"kg/m^3"`, ...), stored as
#' `field_data["meshio:unit:<array>"]`; `mio_field_unit` returns it as
#' `c(scale_to_SI, m, kg, s, K, A, mol, cd)`, or `NULL` when undeclared;
#' `mio_convert_units` converts every declared field and the points to a
#' consistent system (`"SI"`, `"mm-t-s"`, `"mm-kg-ms"`, `"cm-g-s"`,
#' `"mm-g-ms"`). See `doc/units.md` (roadmap 9.10.1).
#'
#' @param mesh A `mio_mesh` (modified in place by `mio_set_field_unit`).
#' @param array Data array name.
#' @param unit Unit name.
#' @param system Target unit system.
#' @param strict Fail on an undeclared array (otherwise warn and leave it).
#' @export
mio_set_field_unit <- function(mesh, array, unit) {
  invisible(.Call(R_mio_set_field_unit, mesh, as.character(array), as.character(unit)))
}

#' @rdname mio_set_field_unit
#' @export
mio_field_unit <- function(mesh, array) {
  .Call(R_mio_field_unit, mesh, as.character(array))
}

#' @rdname mio_set_field_unit
#' @export
mio_convert_units <- function(mesh, system = "SI", strict = TRUE) {
  .mio_split_warnings(.Call(R_mio_convert_units, mesh, as.character(system), isTRUE(strict)))
}

#' Coordinate reference system metadata and reprojection
#'
#' `mio_mesh_crs` returns the CRS a mesh records (`field_data["meshio:crs"]`,
#' `""` when none); `mio_set_mesh_crs` records one (`"EPSG:<code>"` or WKT2);
#' `mio_convert_coordinates_crs` reprojects the points to `target_crs`, which
#' needs a build with PROJ (`mio_has_crs_provider()`). Roadmap 9.10.2.
#'
#' @param mesh A `mio_mesh`.
#' @param crs,target_crs A CRS string.
#' @export
mio_mesh_crs <- function(mesh) {
  .Call(R_mio_mesh_crs, mesh)
}

#' @rdname mio_mesh_crs
#' @export
mio_set_mesh_crs <- function(mesh, crs) {
  invisible(.Call(R_mio_set_mesh_crs, mesh, as.character(crs)))
}

#' @rdname mio_mesh_crs
#' @export
mio_convert_coordinates_crs <- function(mesh, target_crs) {
  .Call(R_mio_convert_coordinates_crs, mesh, as.character(target_crs))
}

#' @rdname mio_mesh_crs
#' @export
mio_has_crs_provider <- function() {
  .Call(R_mio_has_crs_provider)
}

#' Surface booleans
#'
#' A watertight union, difference or intersection of two closed, oriented
#' triangle meshes through the registered provider (Manifold; roadmap 9.1).
#' Fails when none is registered (`mio_has_boolean_provider()`). See
#' `doc/mesh_boolean.md`.
#'
#' @param a,b `mio_mesh` surfaces.
#' @param op `"union"`, `"difference"` or `"intersection"`.
#' @param backend Provider name, or `NULL` for the registered one.
#' @return A list of `mesh` and `num_triangles`.
#' @export
mio_mesh_boolean <- function(a, b, op = "union", backend = NULL) {
  .Call(R_mio_mesh_boolean, a, b, as.character(op), backend)
}

#' @rdname mio_mesh_boolean
#' @export
mio_has_boolean_provider <- function() {
  .Call(R_mio_has_boolean_provider)
}

#' The registered graph partitioners
#'
#' The names `mio_partition(method = ...)` accepts beyond `"sfc"`, `"kahip"`
#' and `"auto"` (`"metis"`, `"scotch"` when built in).
#'
#' @return A character vector.
#' @export
mio_graph_partitioner_names <- function() {
  text <- .Call(R_mio_graph_partitioner_names)
  if (nzchar(text)) strsplit(text, "\n", fixed = TRUE)[[1]] else character()
}

#' A reusable surface query handle
#'
#' `mio_surface_query` builds a surface's triangle soup and hierarchies once
#' (the triangle, quad and polygon cells of `mesh`, or of cell `region`);
#' `mio_surface_query_cast_rays` answers a batch of rays exactly as
#' [mio_cast_rays()] does and `mio_surface_query_closest_points` the nearest
#' surface point of each query point, without rebuilding. The handle copies
#' the surface and is released by the garbage collector or by
#' `mio_surface_query_free`. Roadmap 9.3.2; see `doc/ray_queries.md`.
#'
#' @param mesh A `mio_mesh`.
#' @param region Cell region name, or `NULL` for every surface cell.
#' @param query A handle from `mio_surface_query`.
#' @param origins,points A `3 x n` matrix, one point per column.
#' @param directions One direction (length 3) or a `3 x n` matrix.
#' @param max_distance Ignore hits farther than this; 0 for no limit.
#' @export
mio_surface_query <- function(mesh, region = NULL) {
  .Call(R_mio_surface_query, mesh, region)
}

#' @rdname mio_surface_query
#' @export
mio_surface_query_num_triangles <- function(query) {
  .Call(R_mio_surface_query_num_triangles, query)
}

#' @rdname mio_surface_query
#' @export
mio_surface_query_cast_rays <- function(query, origins, directions, max_distance = 0) {
  .Call(R_mio_surface_query_cast_rays, query, origins, directions, as.numeric(max_distance))
}

#' @rdname mio_surface_query
#' @export
mio_surface_query_closest_points <- function(query, points) {
  .Call(R_mio_surface_query_closest_points, query, points)
}

#' @rdname mio_surface_query
#' @export
mio_surface_query_free <- function(query) {
  invisible(.Call(R_mio_surface_query_free, query))
}

# ---------------------------------------------------------------------------
# Embedded MCP server
# ---------------------------------------------------------------------------

#' An embedded Model Context Protocol server
#'
#' Offers the mesh operations as tools an AI agent calls with JSON-RPC messages:
#' answer them with \code{mio_mcp_server_handle()}, whatever carries them, or
#' serve standard input and output with \code{mio_mcp_server_serve_stdio()}.
#' @param root the directory no path may leave, or NULL for no limit.
#' @param tools names of the built-in tools to offer, or NULL for all of them.
#' @param cache_bytes bytes of meshes kept between calls: 0 keeps none, a
#'   negative value is the default of 512 MiB.
#' @param name,version,instructions what clients are told in place of
#'   meshio++'s own, or NULL.
#' @return an external pointer of class \code{mio_mcp_server}.
#' @export
mio_mcp_server <- function(root = NULL, tools = NULL, cache_bytes = -1, name = NULL,
                           version = NULL, instructions = NULL) {
  if (identical(root, "")) stop("root is empty; pass NULL for no limit")
  .Call(R_mio_mcp_server_create, root, tools, as.numeric(cache_bytes), name, version,
        instructions)
}

#' Answer one JSON-RPC message, or a batch of them
#' @param server a \code{mio_mcp_server}.
#' @param message the message, JSON text.
#' @return the reply as JSON text, or NULL for a message that gets none, a
#'   notification.
#' @export
mio_mcp_server_handle <- function(server, message) {
  .Call(R_mio_mcp_server_handle, server, enc2utf8(as.character(message)))
}

#' Offer a tool of your own on an MCP server
#' @param server a \code{mio_mcp_server}.
#' @param name,description what the model is told.
#' @param fn a function of the call's arguments, JSON text, that returns its
#'   result as JSON text. An error becomes the tool's error, which the model
#'   reads.
#' @param schema the JSON Schema of the arguments, an object's; "" for none.
#' @return NULL, invisibly.
#' @export
mio_mcp_server_add_tool <- function(server, name, description, fn, schema = "") {
  invisible(.Call(R_mio_mcp_server_add_tool, server, as.character(name),
                  enc2utf8(as.character(description)), enc2utf8(as.character(schema)),
                  match.fun(fn)))
}

#' Serve MCP on standard input and output until input ends
#' @param server a \code{mio_mcp_server}.
#' @return NULL, invisibly.
#' @export
mio_mcp_server_serve_stdio <- function(server) {
  invisible(.Call(R_mio_mcp_server_serve_stdio, server))
}

#' Release an MCP server
#' @param server a \code{mio_mcp_server}.
#' @return NULL, invisibly.
#' @export
mio_mcp_server_free <- function(server) invisible(.Call(R_mio_mcp_server_free, server))
