test_that("build information is available", {
  expect_true(nzchar(mio_version()))
  expect_true(mio_mesh_backend() %in% c("meshio", "native", "kratos"))
  expect_true(mio_format_readable("vtu"))
  expect_true(mio_format_writable("vtu"))
  expect_true(mio_format_writable("openfoam")) # writable since v9.20.0
  expect_false(mio_format_readable("nonexistent"))
  expect_equal(mio_cell_type_num_nodes("tetra10"), 10L)
  expect_equal(mio_cell_type_dimension("triangle"), 2L)
  expect_equal(mio_cell_type_num_nodes("polygon"), -1L) # variable-size
})

test_that("a mesh can be built and inspected", {
  m <- fixture()
  on.exit(mio_release(m))

  expect_equal(mio_num_points(m), 5)
  expect_equal(mio_point_dim(m), 3)
  expect_equal(mio_num_cell_blocks(m), 1)
  expect_equal(mio_num_cells(m), 2)
  expect_equal(mio_cell_block_type(m, 1), "tetra")
  expect_equal(mio_cell_block_types(m), "tetra")

  info <- mio_cell_block_info(m, 1)
  expect_equal(info$num_cells, 2)
  expect_equal(info$nodes_per_cell, 4)
  expect_false(info$is_ragged)

  # Names come back sorted, on every mesh backend.
  expect_equal(mio_point_data_names(m), c("displacement", "temperature"))
  expect_equal(mio_cell_data_names(m), "material")
  expect_equal(mio_cell_data_num_blocks(m, "material"), 1)
})

test_that("MED named meshes preserve file order and owning handles", {
  skip_if_not(mio_format_writable("med"))
  first <- fixture()
  second <- fixture()
  path <- tempfile(fileext = ".med")
  on.exit({ mio_release(first); mio_release(second); unlink(path) })
  mio_med_write_multi(path, list(first, second), c("z_mesh", "a_mesh"))
  expect_equal(mio_med_mesh_names(path), c("z_mesh", "a_mesh"))
  selected <- mio_med_read_named(path, "a_mesh")
  on.exit(mio_release(selected), add = TRUE)
  expect_equal(mio_points(selected), mio_points(second))
  expect_equal(mio_point_data(selected, "temperature"), mio_point_data(second, "temperature"))
  expect_error(mio_med_read_named(path, "missing"), "no mesh named")
  expect_error(mio_med_write_multi(path, list(first, second), c("same", "same")))
  expect_equal(mio_med_mesh_names(path), c("z_mesh", "a_mesh"))
})

test_that("Gmsh 4.0 reads natively with sparse node tags", {
  path <- tempfile(fileext = ".msh")
  on.exit(unlink(path), add = TRUE)
  writeLines(c(
    "$MeshFormat", "4.0 0 8", "$EndMeshFormat",
    "$Nodes", "1 3", "22 2 0 3", "30 1 0 0", "10 0 0 0", "20 0 1 0",
    "$EndNodes", "$Elements", "1 1", "22 2 2 1", "90 10 30 20", "$EndElements"
  ), path)
  m <- mio_read(path, format = "gmsh")
  on.exit(mio_release(m), add = TRUE)
  expect_equal(mio_num_points(m), 3)
  expect_equal(mio_cell_block_type(m, 1), "triangle")
  expect_equal(as.vector(mio_connectivity(m, 1)), c(2, 1, 3))
  expect_false("gmsh:dim_tags" %in% mio_point_data_names(m))
})

test_that("the column-major shape identity holds", {
  m <- fixture()
  on.exit(mio_release(m))

  # An R (dim x num_points) matrix is the SAME layout as the C API's row-major
  # (num_points, dim) -- never transposed. With this non-square 3x5 fixture a
  # transpose would show up immediately as a 5x3 result or scrambled values.
  p <- mio_points(m)
  expect_equal(dim(p), c(3L, 5L))
  expect_equal(p, POINTS)
  expect_equal(p[, 2], c(1.1, 0.2, 0.3)) # point 2's coordinates
  expect_equal(p[1, ], c(0.0, 1.1, 0.4, 0.6, 1.4)) # every point's x

  # A 3-component vector field is (components x num_points).
  d <- mio_point_data(m, "displacement")
  expect_equal(dim(d), c(3L, 5L))
  expect_equal(as.vector(d), as.vector(VEC))

  # A scalar field stays a plain vector.
  expect_equal(as.vector(mio_point_data(m, "temperature")), TEMPERATURE)
  expect_equal(as.vector(mio_cell_data(m, "material", 1)), c(7, 9))
})

test_that("mio_connectivity is 1-based and mio_connectivity_raw is 0-based", {
  m <- fixture()
  on.exit(mio_release(m))

  c1 <- mio_connectivity(m, 1)
  c0 <- mio_connectivity_raw(m, 1)
  expect_equal(dim(c1), c(4L, 2L))
  expect_equal(c1, CONN)
  # Exactly the documented relationship between the two accessors.
  expect_equal(c1, c0 + 1)
})

test_that("ragged polygon and polyhedron blocks round-trip as lists", {
  # Before meshio++ 9.15 the C ABI could neither build nor read one of these.
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, matrix(c(
    0, 0, 0,
    1, 0, 0,
    1, 1, 0,
    0, 1, 0,
    2, 0.5, 0
  ), nrow = 3))

  # A quad then a triangle -- the point of a jagged block.
  rows <- list(c(1, 2, 3, 4), c(2, 5, 3))
  mio_add_polygon_block(m, "polygon", rows)
  # A 4-face tetrahedron then a 3-face sliver: different face counts, so the
  # cell offsets carry real information.
  cells <- list(
    list(c(1, 2, 3), c(1, 4, 2), c(2, 4, 3), c(3, 4, 1)),
    list(c(2, 3, 5), c(3, 4, 5), c(4, 2, 5))
  )
  mio_add_polyhedron_block(m, "polyhedron", cells)

  expect_equal(mio_num_cell_blocks(m), 2)
  i1 <- mio_cell_block_info(m, 1)
  expect_true(i1$is_ragged)
  expect_false(i1$is_polyhedron)
  expect_equal(i1$num_cells, 2)
  expect_equal(i1$nodes_per_cell, 0)
  expect_equal(i1$num_faces, 2)
  expect_equal(i1$num_nodes, 7)
  i2 <- mio_cell_block_info(m, 2)
  expect_true(i2$is_polyhedron)
  expect_equal(i2$num_faces, 7)
  expect_equal(i2$num_nodes, 21)

  expect_equal(mio_polygon_block(m, 1), rows)
  expect_equal(mio_polyhedron_block(m, 2), cells)

  # Each accessor refuses the wrong shape by name rather than returning
  # something plausible-but-wrong.
  expect_error(mio_polyhedron_block(m, 1), "polygon")
  expect_error(mio_polygon_block(m, 2), "polyhedron")
  expect_error(mio_connectivity(m, 1), "ragged")
})

test_that("data arrays carry their stored dtype as an attribute", {
  m <- fixture()
  on.exit(mio_release(m))
  # R has no native int64, so values arrive as double; the dtype the core
  # actually stored is reported separately rather than silently lost.
  expect_equal(attr(mio_point_data(m, "temperature"), "dtype"), "float64")
})

test_that("meshes round-trip through files", {
  m <- fixture()
  on.exit(mio_release(m))
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)

  for (ext in c("vtu", "vtk")) {
    path <- file.path(dir, paste0("mesh.", ext))
    mio_write(m, path)
    expect_true(file.exists(path))

    r <- mio_read(path)
    expect_equal(mio_num_points(r), 5)
    expect_equal(mio_point_dim(r), 3)
    expect_equal(mio_cell_block_type(r, 1), "tetra")
    expect_equal(mio_points(r), POINTS, tolerance = 1e-10)
    expect_equal(mio_connectivity(r, 1), CONN)
    expect_true(mio_meshes_equal(m, r, atol = 1e-10, rtol = 1e-10))
    mio_release(r)
  }

  src <- file.path(dir, "mesh.vtu")
  dst <- file.path(dir, "converted.vtk")
  mio_convert(src, dst)
  expect_true(file.exists(dst))

  # sniff_format reads the leading bytes, not the extension.
  expect_equal(mio_sniff_format(src), "vtu")
})

test_that("selective reads and metadata work", {
  m <- fixture()
  dir <- tempfile()
  dir.create(dir)
  on.exit({
    mio_release(m)
    unlink(dir, recursive = TRUE)
  })
  path <- file.path(dir, "mesh.vtu")
  mio_write(m, path)

  r <- mio_read(path, points_only = TRUE)
  expect_equal(mio_num_points(r), 5)
  expect_length(mio_point_data_names(r), 0)
  mio_release(r)

  # `arrays = character(0)` is NOT the same request as `arrays = NULL`:
  # the first means "no arrays", the second "every array".
  r2 <- mio_read(path, arrays = "temperature")
  expect_equal(mio_point_data_names(r2), "temperature")
  mio_release(r2)

  r3 <- mio_read(path, arrays = character(0))
  expect_length(mio_point_data_names(r3), 0)
  mio_release(r3)

  meta <- mio_read_metadata(path)
  expect_equal(meta$num_points, 5)
  expect_equal(meta$point_dim, 3)
  expect_equal(meta$num_cells, 2)
  expect_equal(meta$num_cell_blocks, 1)
  expect_equal(meta$cell_block_types, "tetra")
  expect_false(meta$cell_block_is_ragged[1])
  expect_true("temperature" %in% meta$point_data_names)
  expect_true(mio_reader_supports_options("vtu"))
})

test_that("region-backed sets/data conversions preserve labels and geometry", {
  m <- fixture()
  on.exit(mio_release(m))
  mio_add_region(m, "a", "point", c(1, 2))
  mio_add_region(m, "b", "point", c(2, 3))
  labels <- mio_sets_to_data(m, "point", order = c("b", "a"))
  on.exit(mio_release(labels), add = TRUE)
  expect_equal(as.vector(mio_point_data(labels, "b-a")), c(1, 1, 0, -1, -1))
  expect_length(mio_regions(labels), 0)
  expect_equal(mio_points(labels), mio_points(m))
  restored <- mio_data_to_sets(labels, "point", "b-a")
  on.exit(mio_release(restored), add = TRUE)
  expect_length(mio_regions(restored), 3)
  expect_error(mio_sets_to_data(m, "field"))
  expect_error(mio_data_to_sets(m, "point", "temperature"))
})

test_that("regions round-trip in memory", {
  m <- fixture()
  on.exit(mio_release(m))

  mio_add_region(m, "inlet", "point", c(1, 3, 5))
  mio_add_region(m, "solid", "cell", c(1, 2), dim = 3L, tag = 17)
  # (cell, facet) pairs: column-major, so 2 rows x N columns.
  mio_add_region(m, "wall", "side", matrix(c(1, 0, 2, 2), nrow = 2))

  rs <- mio_regions(m)
  expect_length(rs, 3)
  by_name <- rs
  names(by_name) <- vapply(rs, function(r) r$name, character(1))

  inlet <- by_name[["inlet"]]
  expect_equal(inlet$kind, "point")
  expect_equal(as.vector(inlet$entries), c(1, 3, 5)) # 1-based, as given

  solid <- by_name[["solid"]]
  expect_equal(solid$kind, "cell")
  expect_equal(solid$dim, 3L)
  expect_equal(solid$tag, 17)
  expect_equal(as.vector(solid$entries), c(1, 2))

  wall <- by_name[["wall"]]
  expect_equal(wall$kind, "side")
  expect_equal(dim(wall$entries), c(2L, 2L))
  # Canonicalized by the core. The CELL row is 1-based here; the FACET row is
  # an ordinal within the cell type, not a mesh index, so it is NOT shifted --
  # the same rule the Fortran and Julia bindings follow.
  expect_equal(wall$entries[1, ], c(1, 2)) # cells, 1-based
  expect_equal(wall$entries[2, ], c(0, 2)) # facets, unshifted

  expect_error(mio_add_region(m, "bad", "point", c(0, 1)), "1-based")
  expect_error(mio_add_region(m, "bad", "side", c(1, 2)), "value")
})

test_that("regions survive a file round-trip", {
  dir <- tempfile()
  dir.create(dir)
  m <- mio_mesh()
  on.exit({
    mio_release(m)
    unlink(dir, recursive = TRUE)
  })
  mio_set_points(m, POINTS)
  mio_add_cell_block(m, "triangle", matrix(c(1, 2, 3, 2, 3, 4), nrow = 3))
  mio_add_region(m, "physical", "cell", c(1, 2), dim = 2L, tag = 5)

  # Abaqus is one of the two Phase-1 region formats. Its *ELSET has no notion
  # of a dimension or an integer tag, so those come back unspecified (-1); the
  # group itself is what survives.
  path <- file.path(dir, "mesh.inp")
  mio_write(m, path)
  r <- mio_read(path)
  names <- vapply(mio_regions(r), function(x) x$name, character(1))
  expect_true("physical" %in% names)
  got <- mio_regions(r)[[which(names == "physical")]]
  expect_equal(got$kind, "cell")
  expect_equal(as.vector(got$entries), c(1, 2))
  mio_release(r)
})

test_that("geometry operations work", {
  m <- fixture()
  on.exit(mio_release(m))

  surf <- mio_extract_surface(m)
  expect_gt(mio_num_points(surf), 0)
  expect_equal(mio_cell_block_type(surf, 1), "triangle")
  mio_release(surf)

  surf2 <- mio_extract_surface(m, record_parent_ids = TRUE)
  expect_true("surface:parent_cell" %in% mio_cell_data_names(surf2))
  mio_release(surf2)

  skin <- mio_extract_skin(m, linearize = TRUE)
  expect_gt(mio_num_cells(skin), 0)
  mio_release(skin)

  q <- mio_attach_quality(m)
  expect_true(any(startsWith(mio_cell_data_names(q), "quality:")))
  mio_release(q)

  expect_equal(mio_quality_counts(m)$num_cells, 2)

  st <- mio_stats(m)
  expect_equal(st$num_points, 5)
  expect_equal(st$num_cells, 2)
  expect_equal(st$bbox_min[1], 0.0)
  expect_equal(st$bbox_max[1], 1.4)
  expect_gte(mio_compute_bandwidth(m), 0)
})

test_that("transform moves points and leaves topology alone", {
  m <- fixture()
  on.exit(mio_release(m))
  M <- rbind(
    c(1, 0, 0, 2),
    c(0, 1, 0, 3),
    c(0, 0, 1, 4),
    c(0, 0, 0, 1)
  )
  t <- mio_transform(m, M)
  p <- mio_points(t)
  expect_equal(p[, 1], c(2, 3, 4)) # the origin moved by the translation
  expect_equal(p[, 2], POINTS[, 2] + c(2, 3, 4))
  expect_equal(mio_connectivity(t, 1), CONN) # topology untouched
  mio_release(t)
})

test_that("tessellate splits a tetra10 conformingly", {
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, matrix(c(
    0, 0, 0,
    1, 0, 0,
    0, 1, 0,
    0, 0, 1,
    0.5, 0, 0,
    0.5, 0.5, 0,
    0, 0.5, 0,
    0, 0, 0.5,
    0.5, 0, 0.5,
    0, 0.5, 0.5
  ), nrow = 3))
  mio_add_cell_block(m, "tetra10", matrix(1:10, nrow = 10))

  t <- mio_tessellate(m)
  expect_equal(t$num_curved_source_cells, 1)
  expect_equal(t$num_points, 35)
  expect_equal(mio_num_points(t$mesh), 35)
  expect_equal(t$num_cells, 64)
  expect_equal(t$num_boundary_facets, 64)
  expect_equal(t$num_interior_facets, 96)
  expect_equal(t$num_facets_with_bad_count, 0)
  src_pt <- as.vector(mio_point_data(t$mesh, "tessellate:source_point"))
  expect_equal(src_pt[1:5], c(0, 1, 2, 3, -1))
  mio_release(t$mesh)

  s <- mio_tessellate(m, levels = 1, record_stencil = TRUE)
  expect_equal(s$num_cells, 8)
  expect_equal(dim(mio_point_data(s$mesh, "tessellate:weights")), c(27, 10))
  mio_release(s$mesh)
  p <- mio_tessellate(m, curved = FALSE)
  expect_equal(p$num_pass_through_source_cells, 1)
  mio_release(p$mesh)
  expect_error(mio_tessellate(m, levels = -1))
})

test_that("refine reports 1-based maps with a 0 sentinel", {
  m <- fixture()
  on.exit(mio_release(m))

  r <- mio_refine(m, levels = 1L)
  expect_equal(mio_num_cells(r$mesh), 16) # 2 tetra -> 8 children each
  # Refinement never prunes, so the point map is the identity -- 1-based here,
  # like every copied index array.
  expect_equal(r$point_map, as.numeric(1:5))
  expect_length(r$cell_maps, 1)
  expect_equal(r$cell_maps[[1]], c(1, 9)) # each parent's first child
  mio_release(r$mesh)

  # convert_cells CAN prune, and a pruned point is reported as 0 -- never a
  # valid 1-based index, so the sentinel stays unambiguous.
  cc <- mio_convert_cells(m, "simplexify")
  expect_equal(mio_num_cells(cc$mesh), 2) # a tetra is already a simplex
  expect_true(all(cc$point_map >= 0))
  mio_release(cc$mesh)
})

test_that("subdivide polyhedrally refines with no point map", {
  m <- fixture()
  on.exit(mio_release(m))

  s <- mio_subdivide(m, record_parent_ids = TRUE)
  expect_equal(mio_num_cell_blocks(s$mesh), 1)
  expect_equal(mio_cell_block_type(s$mesh, 1), "polyhedron")
  info <- mio_cell_block_info(s$mesh, 1)
  expect_true(info$is_polyhedron)
  expect_equal(info$num_cells, 8) # 2 tetra, 4 faces each -> 8 children
  expect_equal(mio_num_points(s$mesh), mio_num_points(m) + 2) # one apex each

  # No point_map (subdivide never prunes/renumbers a point); cell_maps is
  # per-block, first-child, 1-based.
  expect_null(s$point_map)
  expect_length(s$cell_maps, 1)
  expect_equal(s$cell_maps[[1]], c(1, 5))
  expect_true("subdivide:parent_cell" %in% mio_cell_data_names(s$mesh))
  mio_release(s$mesh)
})

test_that("tet_to_poly builds the dual and poly_to_tet decomposes it", {
  m <- fixture()  # 2 tetra sharing one face, 5 vertices
  on.exit(mio_release(m))

  d <- mio_tet_to_poly(m, record_vertex_ids = TRUE)
  expect_equal(mio_num_cell_blocks(d$mesh), 1)
  expect_equal(mio_cell_block_type(d$mesh, 1), "polyhedron")
  expect_equal(mio_cell_block_info(d$mesh, 1)$num_cells, 5) # one per vertex
  expect_equal(sort(d$vertex_map), 1:5)
  expect_gt(d$num_new_points, 0)
  expect_equal(d$num_split_vertices, 0)

  b <- mio_poly_to_tet(d$mesh)
  expect_equal(mio_cell_block_type(b$mesh, 1), "tetra")
  expect_equal(b$num_exact_tets, 0)
  expect_equal(b$num_fanned_cells, 5)
  mio_release(b$mesh)
  mio_release(d$mesh)

  # The Voronoi cells of a box: one per vertex, their faces square to the edges.
  tets <- mio_box(dims = c(2, 2, 2), cell_type = "tetra")
  on.exit(mio_release(tets), add = TRUE)
  v <- mio_tet_to_poly(tets, dual = "voronoi")
  on.exit(mio_release(v$mesh), add = TRUE)
  expect_equal(mio_num_cells(v$mesh), 27)
  expect_equal(v$num_parts, 0)
  expect_equal(v$num_non_convex, 0)
  expect_equal(v$num_collapsed_edges, 0)
  expect_lt(v$max_tilt_deg, 1e-6)
  expect_error(mio_tet_to_poly(tets, dual = "delaunay"), "voronoi")
})

test_that("agglomerate polyhedrally coarsens with a flat cell map", {
  m <- fixture()  # 2 tetra sharing one face
  on.exit(mio_release(m))

  a <- mio_agglomerate(m, target_group_size = 2)
  expect_equal(mio_num_cell_blocks(a$mesh), 1)
  expect_equal(mio_cell_block_type(a$mesh, 1), "polyhedron")
  info <- mio_cell_block_info(a$mesh, 1)
  expect_true(info$is_polyhedron)
  expect_equal(info$num_cells, 1) # both tetra merge into one cell
  expect_equal(mio_num_points(a$mesh), mio_num_points(m)) # never pruned

  # cell_map is a single FLAT array (unlike subdivide's per-block
  # cell_maps): both input cells land in the one merged output cell.
  expect_length(a$cell_map, 2)
  expect_equal(a$cell_map[1], a$cell_map[2])
  mio_release(a$mesh)
})

test_that("piece selects one piece of a partitioned file and NULL merges", {
  skip_if_not(mio_format_writable("vtkhdf"))
  # A plain VTKHDF file has exactly one piece: piece = 0 and piece = -1 are that
  # piece, piece = 1 is out of range and fails naming the count, and the default
  # (piece = NULL) is the merged mesh a read always returned.
  m <- fixture()
  dir <- tempfile()
  dir.create(dir)
  on.exit({
    mio_release(m)
    unlink(dir, recursive = TRUE)
  })
  path <- file.path(dir, "mesh.vtkhdf")
  mio_write(m, path)

  whole <- mio_read(path)
  expect_equal(mio_num_points(whole), 5)
  mio_release(whole)
  for (k in c(0L, -1L)) {
    one <- mio_read(path, piece = k)
    expect_equal(mio_num_points(one), 5)
    mio_release(one)
  }
  expect_error(mio_read(path, piece = 1L), "1 piece")
})

test_that("selective refine closes up conformingly", {
  m <- fixture()
  on.exit(mio_release(m))

  # `cells` is 1-based here, like every index array this binding takes, and is
  # shifted to the C API's 0-based numbering inside.
  sel <- mio_refine(m, cells = c(1), record_levels = TRUE)
  expect_gt(mio_num_cells(sel$mesh), mio_num_cells(m))
  expect_lt(mio_num_cells(sel$mesh), 16) # not the uniform 8-per-cell
  expect_true("refine:level" %in% mio_cell_data_names(sel$mesh))
  mio_release(sel$mesh)

  # Propagation is the always-works baseline: on a connected mesh it reaches
  # every cell, which is exactly the uniform refinement.
  prop <- mio_refine(m, cells = c(1), closure = "propagate")
  expect_equal(mio_num_cells(prop$mesh), 16)
  mio_release(prop$mesh)

  # At most one selector, and both enum names are validated.
  expect_error(mio_refine(m, cells = c(1), region = "anything"))
  expect_error(mio_refine(m, closure = "blue"))
  expect_error(mio_refine(m, where_array = "q", where_op = "~="))
})

test_that("refine's persistent parent/child hierarchy is opt-in and maintained", {
  m <- fixture()
  on.exit(mio_release(m))

  plain <- mio_refine(m, cells = c(1))
  expect_false("refine:cell_id" %in% mio_cell_data_names(plain$mesh))
  mio_release(plain$mesh)

  hier <- mio_refine(m, cells = c(1), record_hierarchy = TRUE)
  expect_true("refine:cell_id" %in% mio_cell_data_names(hier$mesh))
  expect_true("refine:parent_id" %in% mio_cell_data_names(hier$mesh))
  ids <- mio_cell_data(hier$mesh, "refine:cell_id", 1)
  parents <- mio_cell_data(hier$mesh, "refine:parent_id", 1)
  # Ids/parent-ids are stable IDENTIFIERS, not the 1-based index maps this
  # binding otherwise shifts -- they ride the raw C-side numbering unchanged,
  # like mio_partition_labels' part ids.
  expect_equal(length(unique(ids)), length(ids))
  # The coarse mesh (m) has 2 cells, implicitly numbered 0 and 1; every
  # parent_id must resolve to one of them.
  expect_true(all(parents %in% c(0, 1)))
  # Also proves the multigrid-stencil fix: this call used the default
  # redgreen closure, which leaves no hanging nodes, so refine:entity would
  # normally never be attached at all.
  expect_true("refine:entity" %in% mio_point_data_names(hier$mesh))

  # An existing hierarchy is maintained without the flag.
  again <- mio_refine(hier$mesh, cells = c(1))
  expect_true("refine:cell_id" %in% mio_cell_data_names(again$mesh))
  mio_release(again$mesh)
  mio_release(hier$mesh)
})

test_that("undo_green restores the coarse parent verbatim", {
  m <- fixture()  # 2 tetrahedra sharing a whole face
  on.exit(mio_release(m))

  fine <- mio_refine(m, cells = c(1), record_hierarchy = TRUE, record_levels = TRUE)
  fine_n <- mio_cell_block_info(fine$mesh, 1)$num_cells
  coarse_n <- mio_cell_block_info(m, 1)$num_cells

  undone <- mio_undo_green(m, fine$mesh)
  expect_gt(undone$num_groups_undone, 0)
  expect_gt(undone$num_cells_removed, 0)
  undone_n <- mio_cell_block_info(undone$mesh, 1)$num_cells
  expect_lt(undone_n, fine_n)
  expect_gt(undone_n, coarse_n)
  expect_false("refine:cell_id" %in% mio_cell_data_names(undone$mesh))
  expect_false("refine:entity" %in% mio_point_data_names(undone$mesh))

  # Fails by name rather than guessing: no hierarchy at all on "fine" here.
  expect_error(mio_undo_green(m, m))

  mio_release(undone$mesh)
  mio_release(fine$mesh)
})

test_that("split and partition pieces own their handles", {
  m <- fixture()
  on.exit(mio_release(m))

  pieces <- mio_split(m, by = "type")
  expect_length(pieces, 1)
  expect_equal(names(pieces), "tetra")
  # The piece must still work after the C result handle is gone -- which it
  # does, because every piece takes ownership rather than borrowing.
  expect_equal(mio_num_cells(pieces[[1]]), 2)
  expect_equal(mio_points(pieces[[1]]), POINTS)
  mio_release(pieces[[1]])

  parts <- mio_partition(m, 2L, method = "sfc")
  expect_length(parts, 2)
  expect_equal(vapply(parts, function(p) p$part_id, integer(1)), c(0L, 1L))
  total <- sum(vapply(parts, function(p) mio_num_cells(p$mesh), numeric(1)))
  expect_equal(total, 2) # partition of unity
  for (p in parts) {
    expect_length(p$cell_maps, 1) # block structure kept 1:1
    mio_release(p$mesh)
  }

  labels <- mio_partition_labels(m, 2L, method = "sfc")
  expect_length(labels, 2)
  # Part IDs, not indices: deliberately NOT shifted to 1-based.
  expect_equal(sort(labels), c(0, 1))
})

test_that("reorder returns 1-based permutations", {
  m <- fixture()
  on.exit(mio_release(m))
  r <- mio_reorder(m, "rcm")
  expect_equal(mio_num_points(r$mesh), 5)
  expect_equal(sort(r$node_perm), as.numeric(1:5))
  expect_length(r$cell_perms, 1)
  expect_equal(sort(r$cell_perms[[1]]), as.numeric(1:2))
  mio_release(r$mesh)
})

test_that("clean, smooth and crop work", {
  m <- fixture()
  on.exit(mio_release(m))

  c1 <- mio_clean(m)
  expect_equal(mio_num_points(c1$mesh), 5) # nothing to remove here
  expect_equal(c1$points_welded, 0)
  mio_release(c1$mesh)

  s <- mio_smooth(m, iterations = 2L)
  expect_equal(mio_num_points(s$mesh), 5) # a pure coordinate move
  expect_equal(mio_num_cells(s$mesh), 2)
  expect_gte(s$max_displacement, 0)
  mio_release(s$mesh)

  # method="odt": tet-only, C++-core only. `m`'s own block is "tetra".
  so <- mio_smooth(m, method = "odt", iterations = 1L, fix_boundary = FALSE,
                   preserve_features = FALSE)
  expect_equal(mio_num_points(so$mesh), 5)
  expect_equal(mio_num_cells(so$mesh), 2)
  expect_gte(so$num_nodes_moved, 0)
  mio_release(so$mesh)

  # optimize_volume: ODT remeshing (relocate + flip connectivity), tet-only.
  ov <- mio_optimize_volume(m, max_iterations = 5L)
  expect_equal(mio_num_points(ov$mesh), 5) # the point set is invariant
  expect_gte(ov$num_flips, 0)
  expect_gte(ov$min_dihedral_after, ov$min_dihedral_before)
  mio_release(ov$mesh)
  ov <- mio_optimize_volume(m, max_iterations = 5L, relocate = FALSE, objective = "energy")
  expect_gte(ov$min_quality_after, ov$min_quality_before - 1e-12)
  expect_equal(ov$num_edge_removals, 0)
  mio_release(ov$mesh)
  expect_error(mio_optimize_volume(m, objective = "best"))

  b <- mio_crop_bbox(m, c(-1, -1, -1), c(10, 10, 10))
  expect_equal(mio_num_cells(b), 2) # the box holds everything
  mio_release(b)

  # frozen: reaches the core independently of fix_boundary.
  sf <- mio_smooth(m, iterations = 3L, fix_boundary = FALSE, frozen = c(1, 2))
  expect_equal(mio_num_points(sf$mesh), 5)
  mio_release(sf$mesh)

  # An out-of-range frozen id fails by name (0-based internally, so
  # 1-based id 999 is reported as 998).
  expect_error(mio_smooth(m, frozen = c(999)), "frozen node id 998")

  b2 <- mio_crop_bbox(m, c(100, 100, 100), c(101, 101, 101))
  expect_equal(mio_num_cells(b2), 0)
  mio_release(b2)

  p <- mio_crop_plane(m, c(0, 0, 0), c(1, 0, 0), mode = "any")
  expect_gte(mio_num_cells(p), 0)
  mio_release(p)
})

test_that("decimate collapses a fan and honours frozen", {
  # A 4-triangle fan around a centre vertex (point 5), the same fixture
  # tests/fortran/test_fortran_api.f90 and tests/cpp/test_c_api.cpp use.
  fan <- mio_mesh()
  mio_set_points(fan, matrix(c(
    0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0.5, 0.5, 0
  ), nrow = 3))
  mio_add_cell_block(fan, "triangle", matrix(c(
    1, 2, 5, 2, 3, 5, 3, 4, 5, 4, 1, 5
  ), nrow = 3))
  on.exit(mio_release(fan))

  d <- mio_decimate(fan, target_faces = 1)
  expect_equal(mio_num_cells(d$mesh), 2)
  expect_equal(d$faces_removed, 2)
  expect_equal(d$points_removed, 1) # the unfrozen centre collapses
  mio_release(d$mesh)

  # frozen: pinning the centre vertex (id 5) prevents its own removal.
  df <- mio_decimate(fan, target_faces = 1, frozen = c(5))
  expect_equal(df$points_removed, 0)
  mio_release(df$mesh)

  # An out-of-range frozen id fails by name (0-based internally).
  expect_error(mio_decimate(fan, target_faces = 1, frozen = c(999)),
              "frozen node id 998")
})

test_that("adapt_volume coarsens a tet box within its bounds", {
  tets <- mio_box(dims = c(5, 5, 5), cell_type = "tetra")
  on.exit(mio_release(tets))
  a <- mio_adapt_volume(tets, hmin = 0.3, hmax = 0.4)
  on.exit(mio_release(a$mesh), add = TRUE)
  expect_lt(a$num_tets_after, a$num_tets_before)
  expect_equal(mio_num_cells(a$mesh), a$num_tets_after)
  expect_equal(a$num_corners, 8)
  expect_lte(a$max_boundary_deviation, a$hausd)
  expect_equal(a$volume_after, 1, tolerance = 1e-12)
  expect_error(mio_adapt_volume(tets, quality_metric = "best"), "quality_metric")
  b <- mio_adapt_volume(tets, hmax = 0.4, insert_vertices = TRUE, reconnect = TRUE)
  on.exit(mio_release(b$mesh), add = TRUE)
  expect_gte(b$num_inserted + b$num_reconnected, 0)
  o <- mio_optimize_volume(tets, insert_vertices = TRUE, reconnect = TRUE,
                           improve_below = 40)
  on.exit(mio_release(o$mesh), add = TRUE)
  expect_gte(o$min_dihedral_after, o$min_dihedral_before)
  expect_gte(o$num_inserted, 0)
  # The default bound (20 degrees) reaches the core: 80 scattered points have worse tets.
  scattered <- mio_mesh()
  on.exit(mio_release(scattered), add = TRUE)
  mio_set_points(scattered, outer(sqrt(c(2, 3, 5)), 1:80) %% 1)
  cloud <- mio_delaunay_3d(scattered)
  on.exit(mio_release(cloud$mesh), add = TRUE)
  o <- mio_optimize_volume(cloud$mesh, insert_vertices = TRUE)
  on.exit(mio_release(o$mesh), add = TRUE)
  expect_gt(o$num_inserted, 0)
})

test_that("adapt_surface stays within its bound", {
  ball <- mio_uv_sphere(radius = 1, nu = 32, nv = 16)
  on.exit(mio_release(ball))
  a <- mio_adapt_surface(ball, hausd = 0.01)
  on.exit(mio_release(a$mesh), add = TRUE)
  expect_equal(mio_num_cells(a$mesh), a$num_triangles_after)
  expect_lte(a$max_deviation, a$hausd)
  expect_gt(a$min_angle_after, a$min_angle_before)
  expect_error(mio_adapt_surface(ball, sizing = "best"), "sizing")
  expect_equal(a$num_rejected_by_intersection, 0)
  k <- mio_adapt_surface(ball, hausd = 0.01, avoid_intersections = TRUE)
  on.exit(mio_release(k$mesh), add = TRUE)
  expect_lte(k$max_deviation, k$hausd)
  # Nothing crosses: nothing to resolve, and the surface is meshed as given.
  t <- mio_tetrahedralize(ball, backend = "native", resolve_intersections = TRUE)
  on.exit(mio_release(t$mesh), add = TRUE)
  expect_equal(t$num_intersections_resolved, 0)
  expect_equal(t$surface_deviation, 0)
  expect_lte(t$num_forced_flat_tetrahedra, t$num_flat_tetrahedra)
  # Nothing is flat: no point goes on the surface.
  p <- mio_tetrahedralize(ball, backend = "native", split_surface = TRUE)
  on.exit(mio_release(p$mesh), add = TRUE)
  expect_equal(p$num_boundary_points_added, 0)
  expect_error(mio_tetrahedralize(ball, backend = "octree", split_surface = TRUE),
               "split_surface")
})

test_that("decimate_volume collapses tets and reports its maps", {
  tets <- mio_box(dims = c(3, 3, 3), cell_type = "tetra")
  on.exit(mio_release(tets))
  n_in <- mio_num_cells(tets)

  d <- mio_decimate_volume(tets, ratio = 0.5)
  on.exit(mio_release(d$mesh), add = TRUE)
  expect_gt(d$tets_removed, 0)
  expect_equal(mio_num_cells(d$mesh), n_in - d$tets_removed)
  expect_equal(mio_cell_block_types(d$mesh), "tetra")
  # 1-based maps, 0 for a cell that did not survive.
  expect_length(d$point_map, mio_num_points(tets))
  expect_length(d$cell_maps[[1]], n_in)
  expect_true(all(d$cell_maps[[1]] >= 0))
  expect_equal(sum(d$cell_maps[[1]] > 0), mio_num_cells(d$mesh))

  # Exactly one criterion, and frozen ids are range-checked.
  expect_error(mio_decimate_volume(tets, ratio = 0.5, target_cells = 10))
  expect_error(mio_decimate_volume(tets, ratio = 0.5, frozen = c(99999)), "frozen")
})

test_that("slice and isosurface work", {
  m <- fixture()
  on.exit(mio_release(m))

  sl <- mio_slice(m, c(0.5, 0.5, 0.5), c(0, 0, 1))
  expect_gte(mio_num_points(sl), 0) # may be empty; never an error
  mio_release(sl)

  iso <- mio_isosurface(m, "temperature", 3)
  expect_gte(mio_num_points(iso), 0)
  if (mio_num_cells(iso) > 0) {
    expect_true("iso:value" %in% mio_cell_data_names(iso))
    expect_true("iso:index" %in% mio_cell_data_names(iso))
  }
  mio_release(iso)

  # A cell_data array has no level set: that must fail by name.
  expect_error(mio_isosurface(m, "material", 8))
})

test_that("gradient differentiates a point-data field", {
  m <- fixture()
  on.exit(mio_release(m))

  g <- mio_gradient(m, "temperature")
  expect_equal(g$num_skipped, 0)
  expect_equal(g$num_fallback, 0)
  expect_true("temperature:gradient" %in% mio_cell_data_names(g$mesh))
  mio_release(g$mesh)

  l <- mio_gradient(m, "temperature", method = "least-squares")
  expect_gte(l$num_fallback, 0)
  mio_release(l$mesh)

  p <- mio_gradient(m, "temperature", location = "point", output = "dT")
  expect_true("dT" %in% mio_point_data_names(p$mesh))
  mio_release(p$mesh)

  # A cell_data array is piecewise constant and has no derivative; a scalar has
  # no divergence. Both must fail by name.
  expect_error(mio_gradient(m, "material"))
  expect_error(mio_gradient(m, "temperature", op = "divergence"))
})

test_that("hessian computes the second derivative of a scalar field", {
  m <- fixture()
  on.exit(mio_release(m))

  h <- mio_hessian(m, "temperature")
  expect_equal(h$num_skipped, 0)
  expect_true("temperature:hessian" %in% mio_cell_data_names(h$mesh))
  mio_release(h$mesh)

  l <- mio_hessian(m, "temperature", method = "least-squares")
  expect_gte(l$num_fallback, 0)
  mio_release(l$mesh)

  p <- mio_hessian(m, "temperature", location = "point", output = "H2")
  expect_true("H2" %in% mio_point_data_names(p$mesh))
  mio_release(p$mesh)

  # A cell_data array has no derivative, and a vector field is scalar-only.
  # Both must fail by name.
  expect_error(mio_hessian(m, "material"))
  expect_error(mio_hessian(m, "displacement"))
})

test_that("estimate_error estimates a recovery-based indicator and marks", {
  m <- fixture()
  on.exit(mio_release(m))

  e <- mio_estimate_error(m, "temperature")
  expect_equal(e$num_skipped, 0)
  expect_gte(e$global_error, 0)
  expect_equal(e$num_marked, 0)
  expect_true("error:zz" %in% mio_cell_data_names(e$mesh))
  expect_false("error:marked" %in% mio_cell_data_names(e$mesh))
  mio_release(e$mesh)

  f <- mio_estimate_error(m, "temperature", marking = "absolute", marking_value = 1e-9,
                          output = "ind", marked = "flag")
  expect_true("ind" %in% mio_cell_data_names(f$mesh))
  expect_true("flag" %in% mio_cell_data_names(f$mesh))
  expect_gte(f$num_marked, 0)
  mio_release(f$mesh)

  # A cell_data array has no derivative to recover, and an out-of-range
  # marking_value for "fraction" is rejected. Both must fail by name.
  expect_error(mio_estimate_error(m, "material"))
  expect_error(mio_estimate_error(m, "temperature", marking = "fraction", marking_value = 1.5))
})

test_that("error_size turns the indicator into a size field", {
  m <- fixture()
  on.exit(mio_release(m))
  e <- mio_estimate_error(m, "temperature")
  on.exit(mio_release(e$mesh), add = TRUE)

  s <- mio_error_size(e$mesh, target_error = 1e-3)
  expect_true("size" %in% mio_point_data_names(s$mesh))
  expect_gte(s$num_cells + s$num_skipped, 1)
  expect_lte(s$min_size, s$max_size)
  mio_release(s$mesh)

  t <- mio_error_size(e$mesh, target_error = 1e-3, output = "h", min_size = 0.5,
                      max_size = 2)
  expect_true("h" %in% mio_point_data_names(t$mesh))
  mio_release(t$mesh)

  # A target error that is not positive, crossed bounds and a missing
  # indicator are refused by name.
  expect_error(mio_error_size(e$mesh, target_error = 0))
  expect_error(mio_error_size(e$mesh, target_error = 1e-3, min_size = 2, max_size = 1))
  expect_error(mio_error_size(e$mesh, target_error = 1e-3, error_array = "nope"))
})

test_that("check_tetrahedra counts the tetrahedra and keeps the mesh", {
  m <- fixture()
  on.exit(mio_release(m))
  r <- mio_check_tetrahedra(m)
  expect_equal(r$num_tetrahedra, 2)
  expect_equal(r$num_inverted + r$num_degenerate + r$num_overlaps >= 0, TRUE)
  expect_true(r$min_volume <= r$max_volume)
  expect_type(r$valid, "logical")
  expect_type(r$warnings, "character")
  expect_equal(mio_check_tetrahedra(m, zero_volume_factor = 1e-6)$num_tetrahedra, 2)
  expect_error(mio_check_tetrahedra(m, zero_volume_factor = -1))
})

test_that("the repair operations return a mesh and the JSON report", {
  # The skin of a tetrahedron without its last face.
  points <- matrix(c(0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1), nrow = 3)
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, points)
  mio_add_cell_block(m, "triangle", matrix(c(1, 3, 2, 1, 2, 4, 2, 3, 4), nrow = 3))
  has <- function(r, text) {
    expect_match(r$report_json, text, fixed = TRUE)
    mio_release(r$mesh)
  }
  has(mio_split_non_manifold(m), "\"num_edges_cut\": 0")
  has(mio_stitch(m), "\"num_boundary_edges_after\": 3")
  has(mio_remove_degenerate_faces(m), "\"num_caps_after\": 0")
  has(mio_resolve_self_intersections(m), "\"num_pairs_after\": 0")
  has(mio_fill_holes(m), "\"num_holes_filled\": 0")
  has(
    mio_fill_holes(m, max_hole_size = 0, refine = FALSE, region_for_new_cells = "patch"),
    "\"num_faces_added\": 1"
  )
  expect_error(mio_fill_holes(m, fill_style = "lumpy"))
  has(mio_repair_ladder(m, max_hole_size = 0), "\"fully_repaired\": true")
  has(mio_repair_ladder(m, steps = c("clean", "orient")), "\"fully_repaired\": false")
  expect_error(mio_repair_ladder(m, steps = "polish"), "polish")
  has(mio_wrap(m, cell_size = 0.1, offset = 0.1), "\"num_components\": 1")
  has(mio_wrap(m, cell_size = 0.1, offset = 0.1, transfer_data = TRUE), "\"num_faces_far\": ")
  has(mio_wrap(m, cell_size = 0.05, local = TRUE, max_hole_size = 0), "\"num_defects_after\": 0")
  has(
    mio_repair_ladder(m,
      steps = "clean", max_hole_size = 0, fallback = "local", fallback_cell_size = 0.05
    ),
    "\"fully_repaired\": true"
  )
  expect_error(mio_repair_ladder(m, fallback = "magic"), "fallback")
  r <- mio_repair(m, orient = "outward", refine = FALSE)
  expect_equal(r$num_holes_filled, 1)
  mio_release(r$mesh)
  r <- mio_clean(m, weld = TRUE, rtol = 1e-9, point_data_merge = "mean")
  expect_gt(r$weld_tolerance, 0)
  mio_release(r$mesh)
  volume <- mio_mesh()
  mio_set_points(volume, points)
  mio_add_cell_block(volume, "tetra", matrix(c(1, 3, 2, 4), nrow = 4))
  has(mio_fix_cell_orientation(volume, types = "tetra"), "\"num_flipped\": 1")
  mio_release(volume)
})

test_that("diagnose reports a verdict and the full JSON", {
  m <- fixture()
  on.exit(mio_release(m))
  d <- mio_diagnose(m)
  expect_true(d$verdict %in% c("clean", "repairable", "defective"))
  expect_match(d$report_json, "\"volume\": \\{")
  quick <- mio_diagnose(m, check_intersections = FALSE, quality = FALSE, max_listed = 1)
  expect_match(quick$report_json, "\"quality\": null")
  expect_error(mio_diagnose(m, tolerance = -1))
})

test_that("check_conformity reports a conforming mesh", {
  m <- fixture()
  on.exit(mio_release(m))
  c <- mio_check_conformity(m)
  expect_gte(c$dimension, 2)
  expect_true(c$conforming)
  expect_equal(c$interface_mode, "conforming")
  expect_true("conformity:hanging" %in% mio_point_data_names(c$mesh))
  expect_type(c$warnings, "character")
  mio_release(c$mesh)
  expect_error(mio_check_conformity(m, tolerance = -1))
})

test_that("merge and interpolate work", {
  a <- fixture()
  b <- fixture()
  on.exit({
    mio_release(a)
    mio_release(b)
  })

  merged <- mio_merge(list(a, b))
  expect_equal(mio_num_points(merged), 10)
  expect_equal(mio_num_cells(merged), 4)
  expect_true("source_mesh_id" %in% mio_cell_data_names(merged))
  mio_release(merged)

  merged2 <- mio_merge(list(a, b), weld = TRUE, atol = 1e-9, source_tag = FALSE)
  expect_equal(mio_num_points(merged2), 5) # the two copies weld together
  mio_release(merged2)

  # Two copies of one piece without global ids share identity ids: the piece once.
  mp <- mio_merge_partitions(list(a, b))
  expect_equal(mio_num_points(mp$mesh), 5)
  expect_equal(mp$num_pieces, 2)
  expect_equal(mp$num_ghost_cells, 0)
  mio_release(mp$mesh)
  expect_error(mio_merge_partitions(list()))

  # The target already carries "temperature", so the default on_conflict
  # ("error") must refuse rather than silently overwrite.
  target <- fixture()
  expect_error(mio_interpolate(a, target, arrays = "temperature"))
  it <- mio_interpolate(a, target, arrays = "temperature", on_conflict = "suffix")
  expect_true("temperature_interp" %in% mio_point_data_names(it))
  mio_release(it)
  mio_release(target)
})

test_that("diff reports structured results", {
  a <- fixture()
  b <- fixture()
  on.exit({
    mio_release(a)
    mio_release(b)
  })

  rep <- mio_diff(a, b)
  expect_equal(rep$verdict, "identical")
  expect_equal(rep$points$num_exceeding, 0)

  moved <- POINTS
  moved[1, 1] <- 5.0
  mio_set_points(b, moved)
  rep2 <- mio_diff(a, b)
  expect_equal(rep2$verdict, "different")
  expect_equal(rep2$points$max_abs_error, 5.0)
  expect_false(mio_meshes_equal(a, b))
  expect_true(mio_meshes_equal(a, b, atol = 10)) # inside a loose tolerance
})

test_that("data operations never touch geometry", {
  m <- fixture()
  on.exit(mio_release(m))
  before_points <- mio_points(m)
  before_conn <- mio_connectivity(m, 1)

  d <- mio_data_drop(m, "point", "temperature")
  expect_equal(mio_point_data_names(d), "displacement")
  expect_equal(mio_points(d), before_points) # geometry bit-identical
  expect_equal(mio_connectivity(d, 1), before_conn)
  mio_release(d)

  k <- mio_data_keep(m, "point", "temperature")
  expect_equal(mio_point_data_names(k), "temperature")
  mio_release(k)

  r <- mio_data_rename(m, "point", "temperature", "T")
  expect_true("T" %in% mio_point_data_names(r))
  expect_false("temperature" %in% mio_point_data_names(r))
  mio_release(r)

  p2c <- mio_data_point_to_cell(m, "temperature")
  expect_true("temperature" %in% mio_cell_data_names(p2c))
  mio_release(p2c)

  c2p <- mio_data_cell_to_point(m, "material")
  expect_true("material" %in% mio_point_data_names(c2p))
  mio_release(c2p)

  calc <- mio_data_calc(m, "temperature * 2.0", "doubled")
  expect_equal(as.vector(mio_point_data(calc, "doubled")), c(2, 4, 6, 8, 10))
  mio_release(calc)

  cond <- mio_data_condition(m, "point", "temperature", cond_mode = "normalize")
  t <- as.vector(mio_point_data(cond, "temperature"))
  expect_equal(min(t), 0)
  expect_equal(max(t), 1)
  mio_release(cond)

  info <- mio_data_info(m)
  expect_length(info, 3)
  names <- vapply(info, function(x) x$name, character(1))
  temp <- info[[which(names == "temperature")]]
  expect_equal(temp$location, "point")
  expect_equal(temp$num_entries, 5)
  expect_equal(temp$num_components, 1)
  expect_equal(temp$min, 1)
  expect_equal(temp$max, 5)
  expect_equal(temp$mean, 3)
  expect_equal(temp$num_nan, 0)
})

test_that("mio_tensor_invariants: von Mises / principal / hydrostatic / deviatoric", {
  m <- fixture()
  on.exit(mio_release(m))
  # xx yy zz xy yz zx, repeated once per point (5 points).
  stress <- matrix(rep(c(1, 2, 3, 0.5, 0.6, 0.7), 5), nrow = 6)
  mio_add_point_data(m, "stress", stress)

  inv <- mio_tensor_invariants(m, "point", "stress", outputs = c("mises", "hydrostatic"))
  on.exit(mio_release(inv), add = TRUE)
  expect_equal(
    as.vector(mio_point_data(inv, "stress_mises"))[1],
    sqrt(0.5 * ((1 - 2)^2 + (2 - 3)^2 + (3 - 1)^2 + 6 * (0.5^2 + 0.6^2 + 0.7^2)))
  )
  expect_equal(as.vector(mio_point_data(inv, "stress_hydrostatic"))[1], 2)
  expect_false("stress_principal" %in% mio_point_data_names(inv))

  expect_error(mio_tensor_invariants(m, "field"), "field_data")
})

test_that("field integration (mio_data_integrate) totals/means over cells", {
  m <- fixture()
  on.exit(mio_release(m))
  mio_add_region(m, "solid", "cell", 1L, dim = 3L, tag = 17)

  report <- mio_data_integrate(m, "material")
  expect_length(report, 1)
  arr <- report[[1]]
  expect_equal(arr$name, "material")
  expect_equal(arr$num_components, 1)
  expect_equal(arr$domain$num_cells, 2)
  expect_equal(arr$domain$num_skipped, 0)
  dcomp <- arr$domain$components
  expect_gt(unname(dcomp[1, "domain_measure"]), 0)
  expect_equal(
    unname(dcomp[1, "mean"]), unname(dcomp[1, "total"] / dcomp[1, "domain_measure"])
  )
  expect_equal(unname(dcomp[1, "num_nan"]), 0)

  expect_length(arr$regions, 1)
  region <- arr$regions[[1]]
  expect_equal(region$name, "solid")
  expect_equal(region$num_cells, 1)
  expect_lt(unname(region$components[1, "total"]), unname(dcomp[1, "total"])) # one cell < both

  # NULL names means every cell_data array (there's exactly one: material).
  expect_length(mio_data_integrate(m), 1)

  # A point_data-only name fails, naming the fix.
  expect_error(mio_data_integrate(m, "temperature"), "point_data_to_cell_data")
})

test_that("the settings pipeline runs", {
  # A bad document fails naming the offending op.
  bad <- paste0(
    '{"Input": {"Path": "a"}, "Output": {"Path": "b"},',
    ' "Operations": [{"Op": "Nope"}]}'
  )
  expect_true(mio_pipeline_has_json())
  expect_error(mio_pipeline_run_json(bad), "Nope")
  dir <- tempfile("mio_pipeline")
  dir.create(dir)
  inp <- file.path(dir, "in.vtu")
  out <- file.path(dir, "out.vtu")
  m <- fixture()
  mio_write(m, inp)
  mio_release(m)
  settings <- file.path(dir, "settings.json")
  writeLines(sprintf(
    '{"Input": {"Path": "%s"}, "Operations": [{"Op": "Quality"}], "Output": {"Path": "%s"}}',
    inp, out
  ), settings)
  mio_pipeline_run_file(settings)
  report <- mio_pipeline_run_file_report(settings)
  expect_true(grepl('"op":"Quality"', report, fixed = TRUE))
  expect_true(grepl('"warnings":[]', report, fixed = TRUE))
  expect_error(mio_pipeline_run_json_report(bad), "Nope")
  back <- mio_read(out)
  expect_true("quality:scaled_jacobian" %in% mio_cell_data_names(back))
  mio_release(back)
  unlink(dir, recursive = TRUE)
})

test_that("errors carry the C API's own message", {
  # Every failure becomes an R condition carrying mio_last_error(); a status
  # code never reaches R.
  err <- tryCatch(mio_read("/definitely/not/a/mesh/file.vtu"), error = function(e) e)
  expect_s3_class(err, "error")
  expect_true(nzchar(conditionMessage(err)))
  expect_equal(conditionMessage(err), mio_last_error())

  m <- fixture()
  expect_error(mio_point_data(m, "no_such_array"))
  expect_error(mio_cell_block_type(m, 99))
  expect_error(mio_data_rename(m, "point", "missing", "x"))

  # Using a released mesh is an error, not a crash.
  mio_release(m)
  expect_error(mio_num_points(m), "released")
  mio_release(m) # idempotent
  expect_false(mio_is_open(m))

  # A foreign external pointer is rejected rather than dereferenced.
  expect_error(mio_num_points(list()), "mio_mesh")
})

test_that("a transient XDMF series round-trips", {
  # The one writer mio_write() cannot express: the grid goes out once and each
  # step is appended. "XML" keeps everything in the single .xdmf, so this runs
  # against a library built without HDF5 too.
  dir <- tempfile("mio_series")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  path <- file.path(dir, "series.xdmf")

  m <- fixture()
  mio_add_region(m, "anchors", "point", c(1, 5), dim = 0L, tag = 7)
  mio_add_region(m, "empty", "cell", integer(0), dim = 3L, tag = 21)
  mio_add_region(m, "wall", "side", matrix(c(1, 1), nrow = 2), dim = 2L, tag = 9)
  expected_regions <- mio_regions(m)
  s <- mio_xdmf_series(path, data_format = "XML")
  expect_s3_class(s, "mio_xdmf_series")
  expect_true(mio_xdmf_series_is_open(s))
  expect_equal(mio_xdmf_series_num_steps(s), 0)

  mio_xdmf_series_write_points_cells(s, m)

  # temperature = t + node id, so no two steps share a value and a step
  # mix-up cannot pass.
  times <- c(0, 0.5, 1)
  step <- mio_mesh()
  mio_set_points(step, POINTS)
  mio_add_cell_block(step, "tetra", CONN)
  for (t in times) {
    mio_add_point_data(step, "temperature", t + seq_len(5))
    mio_xdmf_series_write_data(s, t, step)
  }
  expect_equal(mio_xdmf_series_num_steps(s), 3)
  expect_output(print(s), "3 step")

  # The .xdmf is buffered until finalize; nothing is readable before it.
  mio_xdmf_series_finalize(s)
  mio_xdmf_series_finalize(s) # idempotent
  mio_xdmf_series_release(s)
  expect_false(mio_xdmf_series_is_open(s))
  mio_xdmf_series_release(s) # idempotent
  expect_error(mio_xdmf_series_num_steps(s), "released")
  expect_output(print(s), "released")

  meta <- mio_read_metadata(path)
  expect_equal(meta$time_values, times)

  for (k in seq_along(times)) {
    back <- mio_read(path, time_step = k - 1L)
    expect_equal(mio_num_points(back), 5)
    expect_equal(as.vector(mio_point_data(back, "temperature")), times[k] + seq_len(5))
    expect_equal(mio_regions(back), expected_regions)
  }

  # An unknown data format is an error carrying the C API's own message.
  expect_error(mio_xdmf_series(file.path(dir, "bad.xdmf"), data_format = "NoSuchFormat"))

  # A mesh and a series are separately tagged: neither is accepted for the
  # other, and a foreign pointer is rejected rather than dereferenced.
  expect_error(mio_xdmf_series_num_steps(m), "mio_xdmf_series")
  other <- mio_xdmf_series(file.path(dir, "b.xdmf"), data_format = "XML")
  expect_error(mio_num_points(other), "mio_mesh")
  expect_error(mio_xdmf_series_num_steps(list()), "mio_xdmf_series")
  # Released before the tempdir goes away: a finalizer running afterwards
  # would try to write the .xdmf into a directory that no longer exists.
  mio_xdmf_series_release(other)
})

test_that("grid builds a lattice from nothing", {
  g <- mio_grid(c(2, 2, 2))
  on.exit(mio_release(g))
  expect_equal(mio_num_points(g), 27)
  expect_equal(mio_num_cell_blocks(g), 1)

  # An empty lattice is a legal request, not an error.
  e <- mio_grid(c(0, 0, 0))
  expect_equal(mio_num_points(e), 0)
  mio_release(e)

  expect_error(mio_grid(c(100, 100, 100), max_cells = 1000))
})

test_that("the parametric generators build meshes and refuse bad requests", {
  b <- mio_box(dims = c(2, 2, 2), cell_type = "tetra", order = 2)
  on.exit(mio_release(b), add = TRUE)
  expect_equal(mio_num_cell_blocks(b), 1)

  s <- mio_uv_sphere(nu = 8, nv = 4, cell_type = "quad")
  on.exit(mio_release(s), add = TRUE)
  expect_equal(mio_num_cell_blocks(s), 2)

  r <- mio_rectangle(dims = c(3, 2), cell_type = "triangle", split = "center")
  on.exit(mio_release(r), add = TRUE)
  expect_equal(mio_num_points(r), 18)

  ico <- mio_icosa_sphere(subdivisions = 1)
  on.exit(mio_release(ico), add = TRUE)
  expect_equal(mio_num_points(ico), 42)

  d <- mio_disk(n = 3, cell_type = "triangle")
  on.exit(mio_release(d), add = TRUE)
  expect_equal(mio_num_cell_blocks(d), 1)

  cyl <- mio_cylinder(nxy = 2, nz = 2, cell_type = "wedge")
  on.exit(mio_release(cyl), add = TRUE)
  expect_equal(mio_num_cell_blocks(cyl), 1)

  ref <- mio_reference_cells(c("tetra", "wedge"))
  on.exit(mio_release(ref), add = TRUE)
  expect_equal(mio_num_cell_blocks(ref), 2)

  # The planar domains: closed-form point counts, and an annulus sector keeps its
  # seam apart where a full ring welds it.
  expect_point_count <- function(m, n) {
    on.exit(mio_release(m), add = TRUE)
    expect_equal(mio_num_points(m), n)
  }
  expect_point_count(mio_reference_triangle(n = 3), 10)
  expect_point_count(mio_ngon(sides = 5, rings = 2), 16)
  expect_point_count(mio_annulus(ntheta = 12, nr = 3), 48)
  expect_point_count(mio_annulus(ntheta = 6, nr = 2, angle = pi / 2), 21)
  expect_point_count(mio_lshape(n = 3), 40)
  expect_point_count(mio_plate_with_hole(nt = 3, nr = 2), 36)
  expect_point_count(mio_honeycomb(dims = c(3, 2)), 22)
  expect_point_count(mio_line(n = 4, end = c(0, 0, 2)), 5)
  expect_point_count(mio_circle(n = 6, order = 2), 12)
  expect_point_count(mio_helix(n = 10), 11)
  expect_point_count(mio_sphere_points(n = 7), 7)
  expect_point_count(mio_box_points(n = 7, seed = 3), 7)
  expect_point_count(mio_tetra_sphere(subdivisions = 1), 10)
  expect_point_count(mio_octa_sphere(subdivisions = 1), 18)
  expect_point_count(mio_cube_sphere(n = 2), 26)
  expect_point_count(mio_geo_sphere(n = 2), 42)
  expect_point_count(mio_torus(nu = 6, nv = 4), 24)
  expect_point_count(mio_moebius(nu = 6, nv = 2), 18)
  expect_point_count(mio_tube(ntheta = 6, nz = 2), 18)
  expect_point_count(mio_cone(ntheta = 6, nz = 2), 20)
  expect_point_count(mio_capsule(ntheta = 6, nz = 1, ncap = 2), 26)
  expect_point_count(mio_box_surface(dims = c(1, 2, 3)), 24)
  expect_point_count(mio_platonic("dodecahedron"), 20)
  expect_point_count(mio_ball(n = 1), 27)
  expect_point_count(mio_spherical_shell(n = 2, nr = 1), 52)
  expect_point_count(mio_pipe(ntheta = 6, nr = 1, nz = 2), 36)
  expect_point_count(mio_fichera(n = 1), 26)
  expect_point_count(mio_solid_torus(n = 2, nu = 5), 45)
  expect_point_count(mio_box(order = 2, complete = TRUE), 27)
  expect_point_count(mio_ball(n = 1, order = 3), 343)
  expect_error(mio_platonic("sphere"))
  expect_error(mio_plate_with_hole(radius = 0.9))

  expect_error(mio_box(cell_type = "blob"))
  expect_error(mio_box(dims = c(100, 100, 100), max_cells = 1000))
})

test_that("voxelize builds a grid around a surface", {
  cube <- cube_surface()
  on.exit(mio_release(cube))

  q <- mio_surface_watertight_check(cube)
  expect_true(q$watertight)
  expect_equal(q$boundary_edges, 0)

  v <- mio_voxelize(cube, resolution = c(4, 4, 4))
  expect_equal(v$num_occupied, 64)
  expect_equal(v$dims, c(4, 4, 4))
  expect_equal(v$spacing[[1]], 0.25)
  mio_release(v$mesh)

  inside <- mio_voxelize(cube,
    resolution = c(5, 5, 5), bounds = c(-0.5, -0.5, -0.5, 1.5, 1.5, 1.5),
    fill = "inside", watertight_check = "off"
  )
  expect_equal(inside$num_occupied, 27)
  mio_release(inside$mesh)

  tree <- mio_octree(cube,
    max_level = 3, bounds = c(-0.5, -0.5, -0.5, 1.5, 1.5, 1.5),
    fill = "inside", watertight_check = "off"
  )
  expect_equal(tree$dimension, 3)
  expect_true(tree$num_leaves > 0)
  expect_equal(tree$finest_level, 3)
  mio_release(tree$mesh)
  expect_error(mio_octree(cube, balance = "diagonal"))
  expect_error(mio_octree(cube, transition = "wedges"))
  templ <- mio_octree(cube,
    max_level = 3, bounds = c(-0.5, -0.5, -0.5, 1.5, 1.5, 1.5),
    transition = "templates"
  )
  expect_equal(templ$num_hanging, 0)
  mio_release(templ$mesh)

  # octree_mesh: graded tetrahedra inside the cube, then its castellated leaves.
  tets <- mio_octree_mesh(cube, max_size = 0.5, min_size = 0.125)
  expect_equal(tets$output, "tet")
  expect_true("tetra" %in% mio_cell_block_types(tets$mesh))
  expect_true(tets$num_tetrahedra > 0)
  expect_equal(tets$num_inverted, 0)
  expect_type(tets$warnings, "character")
  expect_equal(length(tets$warnings), tets$num_warnings)
  mio_release(tets$mesh)
  cells <- mio_octree_mesh(cube, output = "castellated", max_size = 0.5, min_size = 0.125)
  expect_equal(cells$output, "castellated")
  expect_true("hexahedron" %in% mio_cell_block_types(cells$mesh))
  expect_true(cells$num_hexahedra > 0)
  mio_release(cells$mesh)
  # A max_level too coarse for min_size is a warning, one entry per line.
  coarse <- mio_octree_mesh(cube, max_size = 0.5, min_size = 0.125, max_level = 1)
  expect_equal(coarse$num_warnings, 1)
  expect_match(coarse$warnings[[1]], "coarsens min_size")
  mio_release(coarse$mesh)
  expect_error(mio_octree_mesh(cube, output = "prisms"))
  expect_error(mio_octree_mesh(cube, fill = "surface"))

  # An unknown fill fails by name rather than silently defaulting.
  expect_error(mio_voxelize(cube, resolution = c(2, 2, 2), fill = "solid"))
  flat <- mio_voxelize(cube, resolution = c(4, 4, 0), plane = "xy")
  expect_equal(flat$dims, c(4, 4, 1))
  expect_error(mio_voxelize(cube, resolution = c(4, 4, 0), plane = "uv"))
})

test_that("signed distance matches the cube's closed form", {
  cube <- cube_surface()
  on.exit(mio_release(cube))

  # The centre is 0.5 inside; the other two are 1.0 outside.
  pts <- matrix(c(0.5, 0.5, 0.5, 2, 0.5, 0.5, -1, 0.5, 0.5), nrow = 3)
  d <- mio_sample_distance(cube, pts, watertight_check = "off")
  expect_equal(length(d), 3)
  expect_equal(d[[1]], -0.5, tolerance = 1e-12)
  expect_equal(d[[2]], 1.0, tolerance = 1e-12)
  expect_equal(d[[3]], 1.0, tolerance = 1e-12)

  g <- mio_grid(c(2, 2, 2), origin = c(-0.5, -0.5, -0.5))
  f <- mio_distance_to_surface(g, cube, watertight_check = "off", record_inside = TRUE)
  expect_true(f$quality$watertight)
  expect_equal(f$num_banded, 0)
  expect_true("sdf:distance" %in% mio_point_data_names(f$mesh))
  expect_true("sdf:inside" %in% mio_point_data_names(f$mesh))
  mio_release(f$mesh)
  mio_release(g)

  expect_error(mio_sample_distance(cube, pts, sign = "magic"))
})

test_that("compute_sdf generates the grid and the field in one call", {
  cube <- cube_surface()
  on.exit(mio_release(cube))

  sdf <- mio_compute_sdf(cube, resolution = c(4, 4, 4), watertight_check = "off")
  expect_equal(sdf$dims, c(4, 4, 4))
  expect_equal(sdf$max_depth, 0)
  expect_true("sdf:distance" %in% mio_point_data_names(sdf$mesh))
  expect_equal(mio_cell_block_info(sdf$mesh, 1)$num_cells, 64)
  mio_release(sdf$mesh)

  # The octree refines only near the surface: more than the root, far less than
  # the uniform grid of the same finest resolution.
  tree <- mio_compute_sdf(cube,
    structure = "octree", root_resolution = 4, max_depth = 2,
    watertight_check = "off"
  )
  expect_equal(tree$max_depth, 2)
  n <- mio_cell_block_info(tree$mesh, 1)$num_cells
  expect_true(n > 64 && n < 4096)
  mio_release(tree$mesh)

  # resolution/cell_size size a voxel grid; an octree's finest cell is already
  # determined by root_resolution and max_depth.
  expect_error(mio_compute_sdf(cube, structure = "octree", resolution = c(4, 4, 4)))
  expect_error(mio_compute_sdf(cube, structure = "quadtree"))
})

test_that("crop_predicate keeps the cells a data comparison selects", {
  cube <- cube_surface()
  on.exit(mio_release(cube))

  dom <- mio_grid(c(4, 4, 4), origin = c(-0.5, -0.5, -0.5), spacing = c(0.5, 0.5, 0.5))
  on.exit(mio_release(dom), add = TRUE)
  f <- mio_distance_to_surface(dom, cube, location = "center", watertight_check = "off")
  on.exit(mio_release(f$mesh), add = TRUE)

  kept <- mio_crop_predicate(f$mesh, "sdf:distance", compare = "<", value = 0)
  expect_equal(mio_cell_block_info(kept, 1)$num_cells, 8)
  mio_release(kept)

  # There is deliberately no `mode`: a cell_data predicate is already one value
  # per cell and has nothing for an all/any rule to reduce.
  expect_error(mio_crop_predicate(f$mesh, "sdf:distance", compare = "~"))
  expect_error(mio_crop_predicate(f$mesh, "nope"))
})

test_that("remesh replaces a surface's triangulation by ACVD clustering", {
  cube <- cube_surface()
  on.exit(mio_release(cube))

  r <- mio_remesh(cube, 10)
  on.exit(mio_release(r$mesh), add = TRUE)
  expect_equal(mio_cell_block_type(r$mesh, 1), "triangle")
  expect_equal(mio_num_points(r$mesh), r$num_clusters)
  expect_gte(r$num_isolated_clusters, 0)
  expect_gte(r$num_non_manifold_vertices, 0)

  # gradation/preserve_boundary are accepted and reach the C API; a closed
  # mesh's boundary handling is a no-op either way.
  q <- mio_remesh(cube, 10, metric = "quadric", gradation = 1.5, preserve_boundary = FALSE)
  on.exit(mio_release(q$mesh), add = TRUE)
  expect_gt(mio_num_cells(q$mesh), 0)

  # The anisotropic metric + max_anisotropy go through mio_remesh_ex.
  a <- mio_remesh(cube, 10, metric = "anisotropic", max_anisotropy = 3.0)
  on.exit(mio_release(a$mesh), add = TRUE)
  expect_gt(mio_num_cells(a$mesh), 0)
  expect_gte(a$num_non_manifold_vertices, 0)

  # max_anisotropy away from the default under a non-anisotropic metric is
  # guarded, not silently ignored.
  expect_error(mio_remesh(cube, 10, metric = "isotropic", max_anisotropy = 2.0))

  expect_error(mio_remesh(cube, 3))
})

test_that("remesh_volume retetrahedralizes by isosurface stuffing", {
  cube <- cube_surface()
  on.exit(mio_release(cube))

  # Unlike remesh, remesh_volume accepts the closed surface directly and
  # returns a tetra mesh.
  r <- mio_remesh_volume(cube, cell_size = 0.4, watertight_check = "off")
  on.exit(mio_release(r$mesh), add = TRUE)
  expect_equal(mio_cell_block_type(r$mesh, 1), "tetra")
  expect_gt(r$num_tets, 0)
  expect_equal(r$num_tets, mio_num_cells(r$mesh))
  expect_gte(r$num_vertices_warped, 0)
  expect_gte(r$num_tets_rejected, 0)
  expect_gte(r$num_non_manifold_edges, 0)
  expect_true(r$input_quality$watertight)

  s <- mio_remesh_volume(cube, cell_size = 0.4, watertight_check = "off")
  on.exit(mio_release(s$mesh), add = TRUE)
  expect_equal(s$num_non_manifold_edges, 0)
  expect_gt(s$min_dihedral, 10.7)

  # Neither resolution nor cell_size given is rejected by name.
  expect_error(mio_remesh_volume(cube))
})

test_that("compute_normals gives smooth or split normals", {
  # The unit cube surface (12 consistently wound triangles): one smooth normal
  # per point, or 24 points once split at a 30 degree crease.
  conn <- matrix(c(
    1, 3, 2, 1, 4, 3, 5, 6, 7, 5, 7, 8,
    1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6,
    3, 4, 8, 3, 8, 7, 4, 1, 5, 4, 5, 8
  ), nrow = 3)
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, matrix(c(
    0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
    0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1
  ), nrow = 3))
  mio_add_cell_block(m, "triangle", conn)

  smooth <- mio_compute_normals(m)
  on.exit(mio_release(smooth$mesh), add = TRUE)
  expect_equal(mio_num_points(smooth$mesh), 8)
  expect_equal(smooth$num_added_points, 0)
  expect_true(smooth$quality$watertight)

  split <- mio_compute_normals(m, split_angle = 30, cell_normals = TRUE,
                               record_parent_ids = TRUE)
  on.exit(mio_release(split$mesh), add = TRUE)
  expect_equal(mio_num_points(split$mesh), 24)
  expect_equal(split$num_added_points, 16)
  expect_equal(split$num_split_points, 8)

  expect_error(mio_compute_normals(m, weight = "bogus"), "unknown weight")
  expect_error(mio_compute_normals(m, split_angle = 270))
})

test_that("repair rewinds, fills and splits a surface", {
  # The cube surface with two facets flipped: exactly those two are rewound
  # and the output is watertight with no point added.
  conn <- matrix(c(
    1, 3, 2, 1, 4, 3, 5, 6, 7, 5, 7, 8,
    1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6,
    3, 4, 8, 3, 8, 7, 4, 1, 5, 4, 5, 8
  ), nrow = 3)
  broken <- conn
  broken[2:3, 1] <- broken[3:2, 1]
  broken[2:3, 9] <- broken[3:2, 9]
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, matrix(c(
    0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
    0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1
  ), nrow = 3))
  mio_add_cell_block(m, "triangle", broken)
  r <- mio_repair(m)
  on.exit(mio_release(r$mesh), add = TRUE)
  expect_gt(r$quality_before$inconsistent_pairs, 0)
  expect_true(r$quality_after$watertight)
  expect_equal(r$num_flipped, 2)
  expect_equal(r$num_components, 1)
  expect_equal(r$num_holes_detected, 0)
  expect_equal(mio_num_points(r$mesh), 8)

  # Minus one facet: the hole is filled by a centroid fan in a trailing block.
  h <- mio_mesh()
  on.exit(mio_release(h), add = TRUE)
  mio_set_points(h, mio_points(m))
  mio_add_cell_block(h, "triangle", conn[, -1])
  f <- mio_repair(h)
  on.exit(mio_release(f$mesh), add = TRUE)
  expect_equal(f$num_holes_filled, 1)
  expect_equal(f$num_faces_added, 3)
  expect_equal(f$num_points_added, 1)
  expect_true(f$quality_after$watertight)
  expect_equal(mio_num_cell_blocks(f$mesh), 2)
  g <- mio_repair(h, fill_holes = FALSE)
  on.exit(mio_release(g$mesh), add = TRUE)
  expect_equal(g$num_holes_detected, 0)
  expect_equal(g$quality_after$boundary_edges, 3)
  fl <- mio_repair(h, fill_style = "flat")
  on.exit(mio_release(fl$mesh), add = TRUE)
  expect_equal(fl$num_faces_added, 1)
  expect_error(mio_repair(h, fill_style = "smooth"), "fill_style")
})

test_that("shrinkwrap projects points onto a target surface", {
  target <- mio_mesh()
  on.exit(mio_release(target))
  mio_set_points(target, matrix(c(0, 0, 0, 4, 0, 0, 4, 4, 0, 0, 4, 0), nrow = 3))
  mio_add_cell_block(target, "triangle", matrix(c(1, 2, 3, 1, 3, 4), nrow = 3))
  cloud <- mio_mesh()
  on.exit(mio_release(cloud), add = TRUE)
  mio_set_points(cloud, matrix(c(1, 1, 0.5, 2, 2, -0.7, 3, 1, 1.5), nrow = 3))
  mio_add_cell_block(cloud, "vertex", matrix(c(1, 2, 3), nrow = 1))
  mio_add_point_data(cloud, "w", c(1, 0.5, 1))
  w <- mio_shrinkwrap(cloud, target, offset = 0.25, weights = "w", record_distance = TRUE)
  on.exit(mio_release(w$mesh), add = TRUE)
  expect_equal(w$num_projected, 3)
  expect_equal(w$num_skipped, 0)
  expect_equal(w$quality$boundary_edges, 4)
  p <- mio_points(w$mesh)
  expect_equal(p[3, 1], 0.25, tolerance = 1e-14)
  expect_equal(p[3, 2], -0.7 + 0.5 * (0.25 + 0.7), tolerance = 1e-14)
  expect_true("shrinkwrap:distance" %in% mio_point_data_names(w$mesh))
  expect_error(mio_shrinkwrap(cloud, target, normal_weight = "nope"))
})

test_that("sobolev_deform filters a displacement field", {
  n <- 4
  pts <- matrix(0, nrow = 3, ncol = n * n)
  disp <- matrix(0, nrow = 3, ncol = n * n)
  for (j in 0:(n - 1)) for (i in 0:(n - 1)) {
    pts[, j * n + i + 1] <- c(i, j, 0)
    disp[3, j * n + i + 1] <- if ((i + j) %% 2 == 1) 0.1 else -0.1
  }
  conn <- c()
  for (j in 0:(n - 2)) for (i in 0:(n - 2)) {
    a <- j * n + i + 1
    conn <- c(conn, a, a + 1, a + n + 1, a, a + n + 1, a + n)
  }
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, pts)
  mio_add_cell_block(m, "triangle", matrix(conn, nrow = 3))
  mio_add_point_data(m, "d", disp)
  pin <- numeric(n * n)
  pin[1] <- 1
  mio_add_point_data(m, "pin", pin)
  s <- mio_sobolev_deform(m, "d", 2.0, fixed_points_array = "pin", record_filtered = TRUE)
  on.exit(mio_release(s$mesh), add = TRUE)
  expect_true(s$converged)
  expect_gt(s$num_iterations, 0)
  expect_equal(s$num_fixed, 1)
  expect_equal(s$num_isolated, 0)
  expect_true(s$max_displacement > 0 && s$max_displacement < 0.1)
  expect_equal(mio_points(s$mesh)[3, 1], 0)
  expect_true("sobolev:displacement" %in% mio_point_data_names(s$mesh))
  # A constant field with nothing pinned is preserved exactly, zero iterations.
  mio_add_point_data(m, "c", matrix(0.4, nrow = 3, ncol = n * n))
  k <- mio_sobolev_deform(m, "c", 2.0)
  on.exit(mio_release(k$mesh), add = TRUE)
  expect_equal(k$num_iterations, 0)
  expect_equal(mio_points(k$mesh)[1, ], pts[1, ] + 0.4)
  expect_error(mio_sobolev_deform(m, "missing", 1.0))
})

test_that("feature edges, Hausdorff, region edits and periodic pairs", {
  conn <- matrix(c(
    1, 3, 2, 1, 4, 3, 5, 6, 7, 5, 7, 8,
    1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6,
    3, 4, 8, 3, 8, 7, 4, 1, 5, 4, 5, 8
  ), nrow = 3)
  pts <- matrix(c(
    0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
    0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1
  ), nrow = 3)
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, pts)
  mio_add_cell_block(m, "triangle", conn)

  fe <- mio_feature_edges(m)
  on.exit(mio_release(fe$mesh), add = TRUE)
  expect_equal(fe$num_feature, 12)
  expect_equal(fe$num_boundary, 0)
  expect_error(mio_feature_edges(m, feature_angle = 200))

  sel <- mio_select(m, "top", seed = c(0.5, 0.5, 2))
  on.exit(mio_release(sel$mesh), add = TRUE)
  expect_equal(sel$num_selected, 2)
  expect_equal(sel$num_grown, 2)
  low <- mio_select(m, "low", kind = "point", box = c(-1, -1, -1, 2, 2, 0.5))
  on.exit(mio_release(low$mesh), add = TRUE)
  expect_equal(low$num_selected, 4)
  one <- mio_select(m, "all", component = 1, quality_metric = "min_angle",
                    quality_op = ">", quality_value = 0)
  on.exit(mio_release(one$mesh), add = TRUE)
  expect_equal(one$num_selected, 12)
  expect_equal(one$num_components, 1)
  expect_error(mio_select(m, "none"))
  expect_error(mio_select(m, "x", kind = "edge", component = 1))

  sg <- mio_segment(m)
  on.exit(mio_release(sg$mesh), add = TRUE)
  expect_equal(sg$num_patches, 6)
  fp <- mio_fit_primitives(sg$mesh)
  on.exit(mio_release(fp$mesh), add = TRUE)
  expect_equal(fp$num_plane, 6)
  mz <- mio_fit_primitives(sg$mesh, criterion = "minimum_zone")
  expect_equal(mz$num_plane, 6)
  mio_release(mz$mesh)
  expect_error(mio_fit_primitives(sg$mesh, criterion = "chebyshev"), "criterion")
  step_path <- tempfile(fileext = ".step")
  el <- mio_write_step_elements(step_path, fp$mesh)
  expect_equal(el$num_planes, 6)
  expect_true(file.exists(step_path))
  expect_equal(mio_write_step_elements(step_path, fp$mesh, patches = 0)$num_planes, 1)
  expect_error(mio_write_step_elements(step_path, fp$mesh, patches = 99), "patch")
  tiles_dir <- tempfile("tiles")
  tl <- mio_tile(m, tiles_dir, max_triangles = 4, up_axis = "y")
  expect_equal(tl$num_triangles, 12)
  expect_gt(tl$num_tiles, 1)
  expect_length(tl$warnings, 0)
  expect_true(file.exists(file.path(tiles_dir, "tileset.json")))
  expect_error(mio_tile(m, tiles_dir), "overwrite")
  expect_equal(mio_tile(m, tiles_dir, overwrite = TRUE)$num_tiles, 1)
  expect_error(mio_tile(m, tiles_dir, overwrite = TRUE, arrays = "nope"), "nope")
  expect_error(mio_tile(m, tiles_dir, overwrite = TRUE, compression = "draco"))
  cl <- mio_clip(m, c(0, 0, 0.5), c(0, 0, 1))
  expect_equal(cl$num_loops, 1)
  expect_gt(cl$num_cap_triangles, 0)
  mio_release(cl$mesh)
  fl <- mio_flip_normals(m)
  expect_equal(fl$num_flipped, 12)
  mio_release(fl$mesh)
  expect_error(mio_flip_normals(m, "nope"), "nope")
  ri <- mio_remove_islands(m)
  expect_equal(ri$num_components, 1)
  expect_equal(ri$num_removed, 0)
  mio_release(ri$mesh)
  expect_error(mio_remove_islands(m, connectivity = "face"), "connectivity")
  os <- mio_offset_surface(m, 0.1)
  expect_equal(os$num_folded, 0)
  expect_gte(os$max_move, 0.1)
  mio_release(os$mesh)
  ho <- mio_hollow(m, 0.1)
  expect_equal(ho$num_rim_quads, 0)
  mio_release(ho$mesh)
  expect_error(mio_thicken(m, 0.1, side = "sideways"), "side")
  expect_error(mio_offset_surface(m, NaN), "finite")
  dv <- mio_decimate(m, max_deviation = 1e-9)
  expect_true(dv$deviation_met)
  expect_lte(dv$deviation, 1e-9)
  mio_release(dv$mesh)
  expect_error(mio_decimate(m, max_deviation = 0.1, ratio = 0.5), "max_deviation")
  it <- mio_fit_cad_iterate(m, backend = "native")
  expect_true(it$target_met)
  expect_equal(it$stop_reason, "target")
  fs <- mio_face_support(it$mesh, m)
  expect_equal(fs$num_measured, fs$num_faces)
  mio_release(fs$mesh)
  mio_release(it$mesh)
  expect_error(mio_fit_cad_iterate(m, part_class = "plastic"), "part_class")
  expect_error(mio_constrain_primitives(m), "fit_primitives")
  # recognize_holes (roadmap 17.5): three tubes in a row.
  a <- 2 * pi * (0:23) / 24
  ring <- function(t, r, z) rbind(10 * t + r * cos(a), r * sin(a), z)
  tube_points <- do.call(cbind, lapply(0:2, function(t)
    cbind(ring(t, 2, 0), ring(t, 3, 0), ring(t, 2, 4), ring(t, 3, 4))))
  tube_quads <- do.call(cbind, lapply(0:2, function(t) {
    i <- 96 * t + 1:24
    j <- 96 * t + c(2:24, 1)
    cbind(rbind(i + 24, j + 24, j + 72, i + 72), rbind(i, i + 48, j + 48, j),
          rbind(i + 48, i + 72, j + 72, j + 48), rbind(i, j, j + 24, i + 24))
  }))
  tubes <- mio_mesh()
  mio_set_points(tubes, tube_points)
  mio_add_cell_block(tubes, "quad", tube_quads)
  tube_seg <- mio_segment(tubes)
  tube_fit <- mio_fit_primitives(tube_seg$mesh)
  rh <- mio_recognize_holes(tube_fit$mesh)
  expect_equal(length(rh$holes), 3)
  expect_equal(rh$num_bosses, 3)
  expect_equal(rh$holes[[2]]$kind, "through")
  expect_equal(rh$holes[[2]]$centre[1], 10, tolerance = 1e-6)
  expect_equal(rh$holes[[2]]$step_diameters, 4, tolerance = 1e-6)
  expect_equal(rh$holes[[2]]$pattern, 1)
  expect_equal(length(rh$patterns), 1)
  expect_equal(rh$patterns[[1]]$model, "grid")
  expect_equal(rh$patterns[[1]]$grid_count, c(3, 1))
  expect_equal(rh$patterns[[1]]$members, 1:3)
  expect_equal(dim(rh$patterns[[1]]$missing), c(3L, 0L))
  expect_error(mio_recognize_holes(tubes), "fit_primitives|segment")
  for (h in list(rh$mesh, tube_fit$mesh, tube_seg$mesh, tubes)) mio_release(h)
  expect_error(mio_profile_solid(m, "extrude:1"), "sketch")
  expect_error(mio_profile_solid(m, "loft:1"), "feature")
  ms <- mio_measure(m, '{"elements": [
    {"name": "A", "fit": "plane", "seeds": [[0.5, 0.5, 0.0]]},
    {"name": "B", "fit": "plane", "seeds": [[1.0, 0.5, 0.5]]}],
    "tolerances": [{"type": "perpendicularity", "feature": "B", "datum": "A", "limit": 1e-9}]}')
  expect_equal(ms$num_elements, 2)
  expect_equal(ms$num_fail, 0)
  expect_match(ms$report_json, "perpendicularity")
  al <- mio_align_datums(ms$mesh, "A", "B")
  expect_equal(dim(al$matrix), c(4L, 4L))
  mio_release(al$mesh)
  expect_equal(mio_measure_element_primitive(ms$mesh, "A")$type, 1)
  expect_error(mio_measure_element_primitive(ms$mesh, "nope"), "nope")
  mio_release(ms$mesh)
  expect_error(mio_segment(m, feature_angle = 200))
  expect_error(mio_fit_primitives(m))
  expect_error(mio_fit_primitives(sg$mesh, types = "blob"))
  seeded <- mio_fit_primitives(sg$mesh, types = "plane", seeds = matrix(c(0.5, 0.5, 1), 1, 3))
  expect_equal(seeded$num_plane, 1)
  expect_gt(seeded$num_feature_cells, 0)
  expect_error(mio_fit_primitives(sg$mesh, used_points = "5sigma"), "used_points")

  # refine_patches (v17.11.0): six planes are already one patch each.
  rp <- mio_refine_patches(sg$mesh)
  on.exit(mio_release(rp$mesh), add = TRUE)
  expect_equal(rp$num_patches, 6)
  expect_equal(rp$num_primitive, 6)
  expect_equal(rp$num_splits + rp$num_merges, 0)
  expect_equal(rp$explained_area_fraction, 1, tolerance = 1e-12)
  expect_true(rp$stop %in% c("unchanged", "small_gain", "iteration_cap", "energy_rose"))
  rp0 <- mio_refine_patches(sg$mesh, max_iterations = 0L, ransac_seed = 42, types = "plane")
  on.exit(mio_release(rp0$mesh), add = TRUE)
  expect_equal(rp0$stop, "iteration_cap")
  expect_equal(rp0$num_iterations, 0)
  expect_error(mio_refine_patches(m), "segment")
  expect_error(mio_refine_patches(sg$mesh, tolerance = 0))
  expect_error(mio_refine_patches(sg$mesh, types = "blob"))
  expect_error(mio_refine_patches(sg$mesh, ransac_seed = -1), "ransac_seed")
  expect_error(mio_refine_patches(sg$mesh, ransac_seed = 1.5), "ransac_seed")

  # fit_cad refines the segmentation on request, on every backend.
  rc <- mio_fit_cad(m, backend = "native", refine_segmentation = TRUE,
                    max_refine_iterations = 5L)
  on.exit(mio_release(rc$mesh), add = TRUE)
  expect_true(rc$refined)
  expect_equal(rc$num_plane, 6)
  expect_equal(rc$explained_area_fraction, 1, tolerance = 1e-12)
  pc <- mio_fit_cad(m, backend = "native")
  on.exit(mio_release(pc$mesh), add = TRUE)
  expect_false(pc$refined)
  expect_false(pc$refinement_kept)
  expect_equal(pc$num_refine_splits, 0)
  # The Phase 3 report (v17.11.0): closed on every backend, NaN unmeasured.
  expect_true(pc$closed)
  expect_true(is.nan(pc$hausdorff_max))
  expect_equal(pc$num_snapped_junctions, 0)
  expect_error(mio_fit_cad(m, backend = "native", max_freeform_poles = 3L),
               "max_freeform_poles")
  expect_error(mio_fit_cad(m, backend = "native", sew_tolerance = -1), "sew_tolerance")
  gc <- mio_fit_cad(m, backend = "native", freeform_general = TRUE,
                    max_freeform_splits = 0L)
  on.exit(mio_release(gc$mesh), add = TRUE)
  expect_true(gc$closed)
  expect_equal(gc$num_freeform_general, 0)
  # The constrained primitives: off by default, the cube keeps its faces.
  expect_equal(pc$num_constrained_primitives, 0)
  expect_equal(pc$num_constraint_groups, 0)
  cc <- mio_fit_cad(m, backend = "native", constrain_primitives = TRUE)
  on.exit(mio_release(cc$mesh), add = TRUE)
  expect_equal(cc$num_faces, 6)
  expect_equal(cc$num_demoted, 0)
  expect_true(cc$num_constrained_primitives >= 0 && cc$num_constrained_primitives <= 6)
  # The validation report (unreleased): the cube's planes lie on its skin.
  vr <- mio_fit_cad(m, backend = "native", validation_report = TRUE)
  on.exit(mio_release(vr$mesh), add = TRUE)
  expect_true(vr$validation_reported)
  expect_true(vr$cad_to_mesh_max >= 0 && vr$cad_to_mesh_max <= 1e-9)
  expect_true(vr$mesh_to_cad_max >= vr$mesh_to_cad_p95)
  sc <- mio_fit_cad(m, backend = "native", freeform_fit_schedule = "continuation",
                    freeform_objective = "sdm")
  on.exit(mio_release(sc$mesh), add = TRUE)
  expect_equal(sc$num_faces, 6)
  expect_error(mio_fit_cad(m, backend = "native", freeform_objective = "nope"),
               "freeform_objective")
  kn <- mio_fit_cad(m, backend = "native", kinematic_surfaces = TRUE)
  on.exit(mio_release(kn$mesh), add = TRUE)
  expect_equal(kn$num_extrusion, 0)
  expect_equal(kn$num_revolution, 0)
  cp <- mio_fit_cad(m, backend = "native", freeform_g1_solve = "coupled")
  on.exit(mio_release(cp$mesh), add = TRUE)
  expect_equal(cp$num_coupled_regions, 0)
  expect_error(mio_fit_cad(m, backend = "native", freeform_g1_solve = "nope"),
               "freeform_g1_solve")
  if (mio_has_occt()) {
    sc <- mio_fit_cad(m, snap_junctions = TRUE, face_deviation = TRUE)
    on.exit(mio_release(sc$mesh), add = TRUE)
    expect_true(sc$closed)
    expect_gt(sc$num_snapped_junctions, 0)
    expect_true(is.finite(sc$hausdorff_max))
  }

  if (mio_has_occt()) {
    cad <- mio_fit_cad(m)
    on.exit(mio_release(cad$mesh), add = TRUE)
    expect_true(cad$valid)
    expect_equal(cad$num_plane, 6)
    expect_equal(cad$num_split_patches, 0)
    expect_equal(cad$num_fillet, 0)
    expect_equal(cad$num_helical, 0)
    expect_equal(cad$num_variable_fillet, 0)
    expect_equal(cad$num_blend, 0)
    expect_equal(cad$num_rounded_thread, 0)
    expect_equal(cad$num_vertex_blend, 0)
    expect_equal(cad$num_chamfer, 0)
    expect_equal(cad$num_conic_blend, 0)
    expect_equal(cad$num_tapered_thread, 0)
    expect_equal(cad$num_variable_pitch_thread, 0)
    bare <- mio_fit_cad(m, freeform_split = FALSE, fillets = FALSE, threads = FALSE)
    on.exit(mio_release(bare$mesh), add = TRUE)
    expect_equal(bare$num_plane, 6)
  } else {
    fallback <- mio_fit_cad(m)
    on.exit(mio_release(fallback$mesh), add = TRUE)
    expect_equal(fallback$backend, "native")
    expect_error(mio_fit_cad(m, backend = "occt"), "MESHIOPLUSPLUS_WITH_OCCT")
  }
  expect_error(mio_fit_cad(m, types = "blob"))

  h <- mio_hausdorff_distance(m, m, face_samples = 2)
  expect_equal(h$distance, 0)
  expect_equal(h$num_samples_a, 8 + 12 * 4)

  mio_add_region(m, "bottom", "point", c(1, 2, 3, 4))
  mio_add_region(m, "top", "point", c(5, 6, 7, 8))
  u <- mio_edit_regions(m, "union", c("bottom", "top"), output = "all")
  on.exit(mio_release(u), add = TRUE)
  expect_length(mio_regions(u), 3)
  mio_remove_region(u, 1)
  expect_length(mio_regions(u), 2)
  expect_error(mio_edit_regions(m, "xor", "bottom"), "unknown operation")

  p <- mio_match_periodic_nodes(m, "bottom", "top", translate = c(0, 0, 1))
  expect_equal(p$slave, c(1, 2, 3, 4))
  expect_equal(p$master, c(5, 6, 7, 8))
  expect_equal(p$num_fixed, 0)
  expect_error(mio_match_periodic_nodes(m, "bottom", "top", translate = c(0, 0, 0.5)))

  # Geodesic distance from one cube corner: the far one is about 2.24 away.
  gd <- mio_geodesic_distance(m, 1)
  on.exit(mio_release(gd$mesh), add = TRUE)
  expect_true(gd$converged)
  expect_equal(gd$num_unreached, 0)
  expect_gt(gd$max_distance, 1.8)
  expect_lt(gd$max_distance, 2.6)
  expect_error(mio_geodesic_distance(m), "source")
  gi <- mio_geodesic_distance(m, 1, intrinsic_delaunay = TRUE)
  on.exit(mio_release(gi$mesh), add = TRUE)
  expect_true(gi$converged)
  expect_gt(gi$max_distance, 1.8)
  expect_lt(gi$max_distance, 2.6)

  # Two obtuse triangles across their long edge: one flip clears the negative weight.
  kite <- mio_mesh()
  on.exit(mio_release(kite), add = TRUE)
  mio_set_points(kite, matrix(c(-1, 0, 0, 1, 0, 0, 0, 0.1, 0, 0, -0.1, 0), nrow = 3))
  mio_add_cell_block(kite, "triangle", matrix(c(1, 2, 3, 2, 1, 4), nrow = 3))
  idt <- mio_intrinsic_delaunay(kite)
  expect_equal(idt$num_flips, 1)
  expect_equal(idt$num_negative_before, 1)
  expect_equal(idt$num_negative_after, 0)
  expect_true(idt$converged)
  expect_equal(sum(idt$mass$values), 0.2)
  op <- mio_mesh_operator(kite, intrinsic_delaunay = TRUE)
  expect_equal(op$values, idt$laplacian$values)
  expect_error(mio_mesh_operator(kite, "gradient", intrinsic_delaunay = TRUE))
  expect_error(mio_intrinsic_delaunay(kite, max_flips = -1))

  # A UV atlas of the closed cube: several charts, nothing flipped.
  pa <- mio_parameterize(m)
  on.exit(mio_release(pa$mesh), add = TRUE)
  expect_gte(pa$num_charts, 2)
  expect_equal(pa$num_flipped, 0)
  expect_gt(pa$num_seam_points, 0)
  expect_error(mio_parameterize(m, max_stretch = 0.5), "max_stretch")
  ps <- mio_parameterize(m, method = "slim", pack_method = "skyline")
  on.exit(mio_release(ps$mesh), add = TRUE)
  expect_equal(ps$num_flipped, 0)
  expect_gte(ps$distortion, 1 - 1e-9)
  expect_error(mio_parameterize(m, method = "abf"), "method")
  # Three corners pushed one along x: the cube follows whole, and a cage does
  # the same to it again.
  da <- mio_deform_arap(m, c(1, 2, 4), rbind(c(1, 0, 0), c(2, 0, 0), c(1, 1, 0)),
                        max_iterations = 200)
  on.exit(mio_release(da$mesh), add = TRUE)
  expect_equal(da$num_handles, 3)
  expect_equal(da$num_nodes_moved, 8)
  expect_equal(da$max_displacement, 1, tolerance = 1e-6)
  for (coordinates in c("mean_value", "green")) {
    dc <- mio_deform_cage(m, m, da$mesh, coordinates = coordinates)
    expect_equal(dc$num_nodes_moved, 8)
    expect_equal(dc$num_outside, 0)
    mio_release(dc$mesh)
  }
  expect_error(mio_deform_arap(m), "handle")
  expect_error(mio_deform_arap(m, 1, matrix(0, 2, 3)), "handle_positions")
  expect_error(mio_deform_cage(m, m, m, coordinates = "harmonic"), "coordinates")
  expect_error(mio_morph(m, "missing"))
  expect_error(mio_untangle(m))
  expect_error(mio_prepare_metric(m, "missing"))
  # Math on meshes (roadmap 15): the square [-1, 1]^2 as 32 triangles.
  square <- function(step = 0) {
    g <- expand.grid(x = seq(-1, 1, 0.5), y = seq(-1, 1, 0.5))
    corners <- as.vector(outer(1:4, 5 * (0:3), "+"))
    tris <- rbind(cbind(corners, corners + 1, corners + 6),
                  cbind(corners, corners + 6, corners + 5))
    s <- mio_mesh()
    mio_set_points(s, rbind(g$x, g$y, 0))
    mio_add_cell_block(s, "triangle", t(tris))
    mio_add_point_data(s, "turn", rbind(-g$y, g$x))
    mio_add_point_data(s, "saddle", rbind(g$x, -g$y))
    mio_add_point_data(s, "bowl", g$x^2 + g$y^2)
    mio_add_point_data(s, "wave", cos(0.4 * step) * g$x + sin(0.4 * step) * g$y)
    s
  }
  sq <- square()
  em <- mio_error_metric(sq, "bowl", 100)
  expect_equal(em$complexity, 100, tolerance = 1e-8)
  vc <- mio_vortex_criteria(sq, "turn", criteria = c("q", "wall_shear"))
  expect_equal(vc$num_wall_facets, 16)
  expect_equal(vc$wall_area, 8)
  expect_length(vc$wall_force, 3)
  expect_error(mio_vortex_criteria(sq, "turn", criteria = "swirl"))
  vt <- mio_vector_field_topology(sq, "saddle")
  expect_equal(c(vt$num_saddles, vt$num_separatrices), c(1, 4))
  hh <- mio_helmholtz_hodge(sq, "saddle")
  expect_equal(hh$energy_exact, hh$energy)
  dec <- mio_dec_operators(sq)
  expect_equal(dec$dim, 2)
  expect_equal(25 - nrow(dec$edges) + nrow(dec$faces), 1)
  expect_equal(sum(dec$star0), 4)
  expect_error(mio_dec_operators(sq, star = "round"))
  mi <- mio_mortar_interface(sq, sq)
  expect_equal(mi$overlap_area, 4)
  expect_null(mi$quadrature)
  wave_dir <- tempfile("wave")
  dir.create(wave_dir)
  for (k in 0:8) mio_write(square(k), file.path(wave_dir, sprintf("wave_%d.vtu", k)))
  waves <- mio_sequence(file.path(wave_dir, "wave_*.vtu"))
  on.exit(mio_sequence_free(waves), add = TRUE)
  pod <- mio_sequence_pod(waves, "wave")
  expect_equal(pod$num_modes, 2)
  expect_false(pod$randomized)
  dmd <- mio_sequence_dmd(waves, "wave", time_step = 1)
  expect_equal(dmd$rank, 2)
  expect_lt(dmd$residual, 1e-10)
  expect_error(mio_sequence_dmd(waves, "missing"))
  ee <- mio_laplacian_eigenmodes(m, num_modes = 4)
  on.exit(mio_release(ee$mesh), add = TRUE)
  expect_true(ee$converged)
  expect_error(mio_laplacian_eigenmodes(m, num_modes = 9))
  rr <- mio_register_rigid(m, m)
  expect_true(rr$converged)
  expect_equal(rr$matrix, diag(4), tolerance = 1e-12)
  expect_error(mio_register_rigid(m, m, method = "affine"), "method")
  ra <- mio_register_rigid(m, m, initial = "auto", symmetric_check = TRUE)
  expect_lt(ra$rms, 1e-8)
  expect_equal(length(ra$candidate_rms), 24)
  expect_error(mio_register_rigid(m, m, initial = "guess"), "initial")
  lm <- mio_register_landmarks(rbind(c(0, 0, 0), c(1, 0, 0), c(0, 2, 0)),
                               rbind(c(1, 2, 3), c(2, 2, 3), c(1, 4, 3)))
  expect_equal(lm$matrix[1:3, 4], c(1, 2, 3), tolerance = 1e-12)
  expect_error(mio_register_landmarks(rbind(c(0, 0, 0), c(1, 0, 0)),
                                      rbind(c(0, 0, 0), c(1, 0, 0))))
  sp <- mio_find_symmetry_plane(m)
  expect_gt(sp$share, 0.9)
  al <- mio_auto_align(m)
  on.exit(mio_release(al$mesh), add = TRUE)
  expect_equal(al$mode, "face")
  dv <- mio_deviation(m, m, register = TRUE)
  on.exit(mio_release(dv$mesh), add = TRUE)
  expect_true(dv$registered)
  nn <- mio_estimate_normals(m, k = 3)
  on.exit(mio_release(nn$mesh), add = TRUE)
  expect_equal(nn$num_degenerate, 0)
  expect_error(mio_estimate_normals(m, orientation = "inward"), "orientation")
  cloud <- mio_sphere_points(n = 800)
  rs <- mio_reconstruct_surface(cloud)
  on.exit(mio_release(rs$mesh), add = TRUE)
  expect_true(rs$estimated_normals)
  expect_equal(rs$num_components, 1)
  expect_gt(rs$num_triangles, 0)
  expect_error(mio_reconstruct_surface(cloud, k = 0), "k must be")
  rp <- mio_reconstruct_surface(cloud, method = "screened_poisson", depth = 6)
  on.exit(mio_release(rp$mesh), add = TRUE)
  expect_equal(rp$num_components, 1)
  expect_gt(rp$num_leaves, 0)
  rb <- mio_reconstruct_surface(cloud, method = "ball_pivoting", radii = 2 * rs$spacing)
  on.exit(mio_release(rb$mesh), add = TRUE)
  expect_gt(rb$num_triangles, 0)
  expect_equal(rb$largest_radius, 2 * rs$spacing)
  expect_error(mio_reconstruct_surface(cloud, method = "poisson"), "method")
  expect_error(mio_reconstruct_surface(cloud, estimate_normals = FALSE), "normals")
  # remesh_quads (roadmap 7.7.3): an unknown remesher is refused by name; the
  # installed QuadriFlow makes the reconstructed sphere all quads.
  qb <- mio_remesh_quads_backends()
  expect_true(is.character(qb))
  expect_error(mio_remesh_quads(rs$mesh, backend = "no-such-remesher"), "no-such-remesher")
  if ("quadriflow" %in% qb) {
    rq <- mio_remesh_quads(rs$mesh, backend = "quadriflow", target_faces = 400)
    on.exit(mio_release(rq$mesh), add = TRUE)
    expect_equal(rq$backend, "quadriflow")
    expect_gt(rq$num_quads, 0)
    expect_equal(rq$num_triangles, 0)
  }
  # cut_level_set (doc/cut.md): the cube skin cut by the plane x = 0.3 -- four
  # strips of 0.3 and the face x = 0 -- or the refusal naming the build flag.
  plane <- list(c(0.3, 0, 0, 1, 0, 0))
  if (mio_has_cutcells()) {
    cl <- mio_cut_level_set(m, planes = plane)
    on.exit(mio_release(cl$mesh), add = TRUE)
    expect_equal(cl$backend, "lut")
    expect_equal(cl$measure, 2.2, tolerance = 1e-12)
    cq <- mio_cut_quadrature(m, planes = plane, selection = "plane0 = 0")
    on.exit(mio_release(cq$mesh), add = TRUE)
    expect_equal(cq$sum_weights, 4, tolerance = 1e-12)
  } else {
    expect_error(mio_cut_level_set(m, planes = plane), "MESHIOPLUSPLUS_WITH_CUTCELLS")
  }
  hh <- mio_convex_hull(m)
  on.exit(mio_release(hh$mesh), add = TRUE)
  expect_equal(hh$num_vertices, 8)
  expect_equal(hh$volume, 1)
  dd <- mio_delaunay_2d(m)
  on.exit(mio_release(dd$mesh), add = TRUE)
  expect_equal(dd$num_triangles, 2)
  dr <- mio_delaunay_2d(m, max_size = 0.3)
  on.exit(mio_release(dr$mesh), add = TRUE)
  expect_gt(dr$num_added, 0)
  expect_lte(dr$longest_edge, 0.3 + 1e-12)
  d3 <- mio_delaunay_3d(m)
  on.exit(mio_release(d3$mesh), add = TRUE)
  expect_equal(d3$volume, 1)
  expect_equal(d3$num_open_edges, 0)
  expect_error(mio_convex_hull(m, 5), "dimension")
  cc <- mio_convert_coordinates(m, "spherical", origin = c(0.5, 0.5, 0.5))
  on.exit(mio_release(cc$mesh), add = TRUE)
  expect_equal(cc$num_singular, 0)
  expect_error(mio_convert_coordinates(m, "polar"), "cylindrical")

  # The triangulated cube: 12 edges and 6 face diagonals, 1-based CSR.
  g <- mio_adjacency(m)
  expect_length(g$indptr, 9)
  expect_equal(g$indptr[c(1, 9)], c(1, 2 * 18 + 1))
  expect_equal(range(g$indices), c(1, 8))
  expect_length(mio_adjacency(m, "cell")$indptr, 12 + 1)
  expect_error(mio_adjacency(m, "edge"), "unknown kind")
  mg <- mio_multiscale_graph(m, num_levels = 1)
  expect_length(mg$levels, 2)
  fine <- mg$levels[[1]]
  expect_equal(dim(fine$points), c(3, 8))
  expect_equal(dim(fine$edge_index), c(2 * 18, 2))
  expect_equal(range(fine$edge_index), c(1, 8))
  expect_equal(dim(fine$edge_features), c(4, 2 * 18))
  expect_equal(fine$points[, fine$ids], mg$levels[[2]]$points)
  expect_equal(fine$indptr[9], length(fine$indices) + 1)
  expect_null(mg$levels[[2]]$ids)
  expect_null(mg$world_edge_index)
  expect_error(mio_multiscale_graph(m, coarsening = "random"), "unknown coarsening")
  gpath <- tempfile(fileext = ".graph")
  gs <- mio_write_graph(m, gpath)
  expect_equal(c(gs$num_vertices, gs$num_edges), c(8, 18))
  expect_equal(readLines(gpath, n = 1), "8 18")
  expect_error(mio_write_graph(m, tempfile(fileext = ".txt")), "infer the format")

  q <- mio_check_quality(m, "min_angle >= 30")
  expect_true(q$passed)
  expect_equal(q$num_checks, 3)
  expect_false(mio_check_quality(m, "min_angle >= 50")$passed)
  expect_error(mio_check_quality(m, "bogus >= 1"))
})

test_that("interface search, contact projection and interface splitting", {
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, matrix(c(
    0, 0, 0,
    1, 0, 0,
    0, 1, 0,
    0, 0, 1,
    0, 0, -1
  ), nrow = 3))
  mio_add_cell_block(m, "tetra", matrix(c(
    1, 2, 3, 4,
    1, 3, 2, 5
  ), nrow = 4))
  mio_add_region(m, "upper", "cell", 1, dim = 3)
  mio_add_region(m, "lower", "cell", 2, dim = 3)
  mio_add_region(m, "slave", "point", 1)
  mio_add_region(m, "cut", "side", matrix(c(1, 3), nrow = 2))

  found <- mio_find_interface(m, "upper", "lower")
  on.exit(mio_release(found$mesh), add = TRUE)
  expect_equal(found$num_pairs, 1)
  expect_equal(found$side_a, matrix(c(1, 3), nrow = 2))
  expect_equal(mio_cell_block_type(found$mesh, 1), "triangle")

  contacts <- mio_contact_pairs(m, "slave", "lower", tolerance = 10)
  expect_equal(contacts$slave_point, 1)
  expect_equal(contacts$master_cell, 2)
  expect_equal(dim(contacts$local_coordinates), c(3, 1))
  expect_length(contacts$unmatched, 0)

  split <- mio_split_interface(m, "cut", add_cohesive = TRUE)
  on.exit(mio_release(split$mesh), add = TRUE)
  expect_equal(split$num_duplicated_points, 3)
  expect_equal(split$num_cohesive_cells, 1)
})

test_that("agglomerate options, blend_steps and sequence resampling", {
  m <- fixture()
  on.exit(mio_release(m))

  a <- mio_agglomerate(m, target_group_size = 2, merge_coplanar_faces = TRUE,
                       min_sphericity = 0.1)
  expect_true(a$num_faces_merged >= 0)
  expect_true(a$num_rejected >= 0)
  mio_release(a$mesh)

  n <- mio_num_points(m)
  dir <- tempfile()
  dir.create(dir)
  for (k in 0:1) {
    mk <- fixture()
    mio_add_point_data(mk, "u", rep(k * 10, n))
    mio_write(mk, file.path(dir, sprintf("step_%d.vtu", k)))
    mio_release(mk)
  }
  b0 <- mio_read(file.path(dir, "step_0.vtu"))
  b1 <- mio_read(file.path(dir, "step_1.vtu"))
  on.exit({ mio_release(b0); mio_release(b1) }, add = TRUE)
  h <- mio_blend_steps(b0, b1, 0.25)
  expect_equal(as.numeric(mio_point_data(h, "u")), rep(2.5, n))
  mio_release(h)

  seq <- mio_sequence(file.path(dir, "step_*.vtu"), time_from = "index")
  on.exit(mio_sequence_free(seq), add = TRUE)
  mio_sequence_resample(seq, file.path(dir, "out_{index}.vtu"), c(0, 0.5, 1))
  r <- mio_read(file.path(dir, "out_1.vtu"))
  expect_equal(as.numeric(mio_point_data(r, "u")), rep(5, n))
  mio_release(r)
  expect_error(mio_sequence_resample(seq, file.path(dir, "bad_{index}.vtu"), 2))
  expect_error(mio_sequence_resample(seq, file.path(dir, "x_{index}.vtu"), 0, method = "cubic"))
})

test_that("an mdpa side channel survives read_with_info / write_with_info", {
  dir <- tempfile("mio_side")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  path <- file.path(dir, "side.mdpa")
  writeLines(c(
    "Begin ModelPartData", "    SOLVER_TYPE static", "End ModelPartData",
    "Begin Table 1 TIME VALUE", "    0.0 1.0", "    2.0 3.0", "End Table",
    "Begin Nodes", "1 0 0 0", "2 1 0 0", "3 0 1 0", "4 0 0 1", "End Nodes",
    "Begin Elements Element3D4N", "1 0 1 2 3 4", "End Elements",
    "Begin Geometries Triangle3D3", "7 2 3 4", "End Geometries",
    "Begin SubModelPart Part", "    Begin SubModelPart Inner",
    "        Begin SubModelPartGeometries", "            7", "        End SubModelPartGeometries",
    "        Begin SubModelPartConstraints", "            1", "        End SubModelPartConstraints",
    "    End SubModelPart", "End SubModelPart",
    "Begin Mesh 5", "    Begin MeshNodes", "        4", "    End MeshNodes", "End Mesh",
    "Begin Constraints LinearMasterSlaveConstraint",
    "    1 1 DISPLACEMENT_X 2 DISPLACEMENT_X 1.0 0.0", "End Constraints"
  ), path)

  expect_error(mio_read(path), "mio_read_with_info")
  r <- mio_read_with_info(path)
  on.exit({ mio_release(r$mesh); mio_format_info_release(r$info) }, add = TRUE)
  expect_s3_class(r$info, "mio_format_info")
  expect_equal(mio_format_info_format(r$info), "mdpa")
  d <- mio_mdpa_info(r$info)
  expect_equal(d$model_part_data$SOLVER_TYPE, "static")
  expect_equal(d$tables[[1]]$header, "1 TIME VALUE")
  expect_equal(d$tables[[1]]$values, matrix(c(0, 2, 1, 3), nrow = 2))
  expect_equal(d$geometries[[1]]$connectivity, matrix(c(2, 3, 4), nrow = 3))
  expect_equal(d$geometries[[1]]$ids, 7)
  expect_equal(d$submodelparts[[1]]$name, "Part/Inner")
  expect_equal(d$submodelparts[[1]]$geometry_ids, 7)
  expect_equal(d$submodelparts[[1]]$constraint_ids, 1)
  expect_equal(d$mesh_blocks[[1]]$id, 5)
  expect_equal(d$mesh_blocks[[1]]$nodes, 4)
  expect_equal(d$raw_blocks[[1]]$terminator, "End Constraints")

  out <- file.path(dir, "out.mdpa")
  mio_write_with_info(r$mesh, r$info, out)
  r2 <- mio_read_with_info(out)
  expect_equal(mio_mdpa_info(r2$info)$raw_blocks, d$raw_blocks)
  expect_equal(mio_mdpa_info(r2$info)$submodelparts, d$submodelparts)
  expect_error(mio_write_with_info(r$mesh, r$info, file.path(dir, "out.vtu")))
  mio_release(r2$mesh)
  mio_format_info_release(r2$info)
  mio_format_info_release(r2$info) # idempotent
  expect_false(mio_format_info_is_open(r2$info))

  vtu <- file.path(dir, "plain.vtu")
  mio_write(r$mesh, vtu)
  r3 <- mio_read_with_info(vtu)
  expect_null(r3$info)
  mio_release(r3$mesh)
})
test_that("mesh_cad_surface meshes a trimmed face and reports it", {
  dir <- tempfile("mesh_cad")
  dir.create(dir)
  path <- file.path(dir, "triangle.cad.json")
  writeLines(c(
    '{"breps": [{"brep_id": 1, "faces": [{"brep_id": 2,',
    ' "surface": {"is_trimmed": true, "degrees": [1, 1], "knot_vectors": [[0, 2], [0, 2]],',
    '  "control_points": [[1, [0, 0, 0, 1]], [2, [2, 0, 0, 1]], [3, [0, 2, 0, 1]], [4, [2, 2, 0, 1]]]},',
    ' "boundary_loops": [{"loop_type": "outer", "trimming_curves": [',
    '  {"trim_index": 0, "curve_direction": true, "parameter_curve": {"degree": 1,',
    '   "knot_vector": [0, 0, 1, 1], "active_range": [0, 1], "control_points": [[[0, 0, 0, 1]], [[1.5, 0, 0, 1]]]}},',
    '  {"trim_index": 1, "curve_direction": true, "parameter_curve": {"degree": 1,',
    '   "knot_vector": [0, 0, 1, 1], "active_range": [0, 1], "control_points": [[[1.5, 0, 0, 1]], [[0, 1.5, 0, 1]]]}},',
    '  {"trim_index": 2, "curve_direction": true, "parameter_curve": {"degree": 1,',
    '   "knot_vector": [0, 0, 1, 1], "active_range": [0, 1], "control_points": [[[0, 1.5, 0, 1]], [[0, 0, 0, 1]]]}}]}]}],',
    ' "edges": []}]}'
  ), path)
  r <- mio_read_with_info(path)
  on.exit({ mio_release(r$mesh); mio_format_info_release(r$info) }, add = TRUE)
  out <- mio_mesh_cad_surface(r$info, target_size = 0.1)
  on.exit(mio_release(out$mesh), add = TRUE)
  expect_equal(out$num_faces, 1)
  expect_equal(out$num_failed, 0)
  expect_gt(out$num_triangles, 100)
  expect_equal(out$num_points, mio_num_points(out$mesh))
  expect_gt(out$min_angle_deg, 10)
  expect_equal(out$face_status, "ok")
  expect_equal(out$face_reason, "")
  expect_length(out$warnings, 0)
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0))
  expect_equal(out$min_input_angle_deg, 180)
  expect_equal(nrow(out$corners), 0)
  # v17.15.0: refined to 25 degrees and smoothed; the two 45-degree corners
  # are reported.
  q <- mio_mesh_cad_surface(r$info, target_size = 0.1, min_angle = 25,
                            smooth_iterations = 2, smooth_method = "odt")
  on.exit(mio_release(q$mesh), add = TRUE)
  expect_gte(q$min_angle_deg, 25 - 1e-9)
  expect_gt(q$num_smoothed, 0)
  expect_equal(q$min_input_angle_deg, 45, tolerance = 1e-9)
  expect_length(q$angle_histogram, 18)
  expect_equal(sum(q$angle_histogram), 3 * q$num_triangles)
  expect_equal(nrow(q$corners), 2)
  expect_true(all(q$corners$face == 1 & !q$corners$pole))
  expect_equal(q$corners$angle_deg, c(45, 45), tolerance = 1e-9)
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, smooth_method = "none"))
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, min_angle = 60))
  # v17.16.0: curved triangles, their nodes on the geometry.
  for (o in 2:3) {
    c2 <- mio_mesh_cad_surface(r$info, target_size = 0.1, order = o)
    expect_equal(c2$num_triangles, out$num_triangles)
    expect_gt(c2$num_points, out$num_points)
    expect_equal(c2$num_curved_straightened, 0)
    mio_release(c2$mesh)
  }
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, order = 4))
  # v17.18.0: the size field and pole rings.
  s <- mio_mesh_cad_surface(r$info, target_size = 0.1, grading = 1.3,
                            curvature_deviation = 0.01, cells_across_gaps = 2,
                            pole_rings = 2)
  expect_equal(s$num_failed, 0)
  mio_release(s$mesh)
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, grading = 0.5))
  # v17.19.0: a size given to face 1 (1-based) refines it.
  g <- mio_mesh_cad_surface(r$info, target_size = 0.1, face_sizes = c("1" = 0.025))
  expect_equal(g$num_failed, 0)
  expect_gt(g$num_triangles, 400)
  expect_type(g$face_size_limits, "list")
  expect_length(g$virtual_edges, 0)
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, face_sizes = c("7" = 0.025)))
  # v17.20.0: a planar face is never flattened, and nothing is a sliver.
  x <- mio_mesh_cad_surface(r$info, target_size = 0.1, reparam_condition_number = 4,
                            model_tolerances = TRUE, virtual_faces = TRUE)
  expect_equal(x$num_failed, 0)
  expect_equal(nrow(x$reparametrised), 0)
  expect_equal(nrow(x$merged_faces), 0)
  expect_equal(nrow(x$tolerance_uses), 0)
  expect_equal(nrow(x$lopped_corners), 0)
  mio_release(x$mesh)
  # Corner lopping at 20 degrees: the two 45-degree corners, under the
  # straight-segment bound.
  l <- mio_mesh_cad_surface(r$info, target_size = 0.1, min_angle = 20, lop_corners = TRUE)
  expect_equal(nrow(l$lopped_corners), 2)
  expect_equal(l$lopped_corners$angle_deg, c(45, 45), tolerance = 1e-9)
  expect_true(all(l$lopped_corners$guaranteed))
  expect_true(all(l$lopped_corners$stated_bound_deg > 20.7))
  mio_release(l$mesh)
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, reparam_condition_number = 0.5))
  # A metric error without a metric background is refused (roadmap 6.10.2).
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, metric_error = 1))
  # Quads (roadmap 6.8) and untangling (6.6.3).
  q <- mio_mesh_cad_surface(r$info, target_size = 0.1, min_angle = 25, quads = "dominant")
  expect_gt(q$num_quads, 0)
  expect_gt(q$min_quad_scaled_jacobian, 0)
  expect_equal(q$min_metric_angle, 0)
  mio_release(q$mesh)
  g <- mio_mesh_cad_surface(r$info, target_size = 0.1, min_angle = 25, quads = "dominant",
                            quad_pairs = "greedy")
  expect_gt(g$num_quads, 0)
  mio_release(g$mesh)
  expect_error(mio_mesh_cad_surface(r$info, target_size = 0.1, untangle = TRUE))
  u <- mio_mesh_cad_surface(r$info, target_size = 0.1, order = 2, untangle = TRUE)
  expect_equal(u$num_untangled, 0)
  mio_release(u$mesh)
  # Projection back onto the model (roadmap 6.10.1) moves nothing.
  p <- mio_mesh_cad_surface(r$info, target_size = 0.1)
  b <- mio_project_to_cad(p$mesh, r$info)
  expect_equal(b$num_projected, mio_num_points(p$mesh))
  expect_lt(b$max_move, 1e-12)
  expect_gte(b$num_on_curves, 0)
  expect_lte(b$num_on_curves, b$num_on_edges)
  expect_equal(length(b$outside_trim), 0)
  mio_release(b$mesh)
  # Boundary layers (roadmap 6.9) grown from the triangle are wedges.
  bl <- mio_boundary_layer(p$mesh, first_height = 0.01, num_layers = 2)
  expect_gt(bl$num_wedges, 0)
  expect_gt(bl$min_scaled_jacobian, 0)
  expect_equal(bl$num_fewer_layers, 0)
  expect_gte(bl$num_front_crossings, 0)
  mio_release(bl$mesh)
  bl <- mio_boundary_layer(p$mesh, first_height = 0.01, num_layers = 2, collapse = "layers",
                           normal_smooth_iterations = 2, front_check = FALSE)
  expect_gt(bl$num_wedges, 0)
  expect_equal(bl$num_front_crossings, 0)
  mio_release(bl$mesh)
  expect_error(mio_boundary_layer(p$mesh, first_height = 0.01, collapse = "rows"), "collapse")
  expect_error(mio_boundary_layer(p$mesh, first_height = 0.01, normal_smooth_iterations = 5000),
               "normal_smooth_iterations")
  mio_release(p$mesh)
})
test_that("curved, swept and hex-dominant meshes (roadmap 16)", {
  r <- mio_rectangle(dims = c(3, 2))
  s <- mio_sweep_path(r, cbind(c(0, 0, 0), c(0, 0, 1), c(0, 0, 2)))
  expect_equal(s$num_hexahedra, 12)
  expect_equal(s$length, 2)
  expect_type(s$warnings, "character")
  mio_release(s$mesh)
  rail <- mio_mesh()
  mio_set_points(rail, cbind(c(0, 0, 0), c(0, 0, 1)))
  mio_add_cell_block(rail, "line", cbind(c(1, 2)))
  s <- mio_sweep_path(r, rail, subdivisions = 2)
  expect_equal(s$num_layers, 3)
  mio_release(s$mesh)
  mio_release(rail)
  expect_error(mio_sweep_path(r, cbind(c(0, 0, 0))), "sweep_path")
  top <- mio_rectangle(dims = c(3, 2), origin = c(0, 0, 1))
  l <- mio_loft(list(r, top), subdivisions_per_span = 2)
  expect_equal(l$num_layers, 2)
  mio_release(l$mesh)
  expect_error(mio_loft(list(r, top), interpolation = "cubic"), "interpolation")
  mio_release(top)
  q <- mio_clean_quads(r)
  expect_equal(q$num_doublets, 0)
  expect_equal(q$min_quality_after, 1)
  mio_release(q$mesh)
  expect_error(mio_sweep_hex(r), "source")
  mio_release(r)
  b <- mio_box(dims = c(3, 3, 3))
  p <- mio_pillow_hex(b)
  expect_equal(p$num_pillows, 54)
  expect_equal(p$num_multi_face_after, 0)
  mio_release(p$mesh)
  expect_error(mio_pillow_hex(b, region = "nowhere"), "nowhere")
  mio_release(b)
  t <- mio_box(dims = c(2, 2, 2), cell_type = "tetra", order = 2)
  k <- mio_check_curved_jacobian(t)
  expect_equal(k$num_valid, 48)
  mio_release(k$mesh)
  u <- mio_untangle_curved(t, frozen = rep(TRUE, mio_num_points(t)))
  expect_equal(u$num_invalid_after, 0)
  expect_equal(u$num_moved, 0)
  mio_release(u$mesh)
  expect_error(mio_untangle_curved(t, frozen = TRUE), "frozen")
  mio_release(t)
})
test_that("extrude, revolve and mirror sweep and reflect (roadmap 3.1.2, 3.1.3, 3.2.5)", {
  r <- mio_rectangle(dims = c(3, 2))
  on.exit(mio_release(r))
  e <- mio_extrude(r, num_layers = 4)
  expect_equal(e$num_hexahedra, 24)
  expect_equal(e$num_flipped, 0)
  expect_type(e$warnings, "character")
  mio_release(e$mesh)
  g <- mio_extrude(r, offsets = c(0.25, 1))
  expect_equal(g$num_cells, 12)
  mio_release(g$mesh)
  expect_error(mio_extrude(r, direction = c(0, 1, 0)), "parallel")
  v <- mio_revolve(r, num_layers = 8)
  expect_true(v$full)
  expect_equal(v$num_on_axis, 3)
  expect_equal(v$num_wedges, 16)
  mio_release(v$mesh)
  expect_error(mio_revolve(r, num_layers = 2), "3 steps")
  b <- mio_box(dims = c(2, 2, 2), cell_type = "tetra")
  m <- mio_mirror(b)
  expect_equal(m$num_flipped_cells, 48)
  expect_equal(mio_quality_counts(m$mesh)$num_inverted, 0)
  mio_release(m$mesh)
  k <- mio_mirror(b, keep_original = TRUE)
  expect_equal(k$num_points_on_plane, 9)
  mio_release(k$mesh)
  expect_error(mio_mirror(b, normal = c(0, 0, 0)), "normal")
  mio_release(b)
})
test_that("adapt runs with MMG and names the flag without it (roadmap 3.2)", {
  sq <- mio_rectangle(dims = c(4, 4), cell_type = "triangle")
  on.exit(mio_release(sq))
  if (mio_has_mmg()) {
    r <- mio_adapt(sq, hsiz = 0.1, frozen = 13)
    expect_equal(r$status, "success")
    expect_equal(r$library, "mmg2d")
    expect_gt(r$num_elements_out, r$num_elements_in)
    mio_release(r$mesh)
    xy <- mio_points(sq)
    mio_add_point_data(sq, "phi", sqrt((xy[1, ] - 0.5)^2 + (xy[2, ] - 0.5)^2) - 0.3)
    ls <- mio_discretize_levelset(sq, "phi", hmax = 0.1)
    expect_equal(ls$library, "mmg2d")
    mio_release(ls$mesh)
    box <- mio_mesh()
    on.exit(mio_release(box), add = TRUE)
    mio_set_points(box, matrix(c(0, 0, 1, 0, 1, 1, 0, 1), nrow = 2))
    mio_add_cell_block(box, "line", matrix(c(1, 2, 2, 3, 3, 4, 4, 1), nrow = 2))
    d <- mio_mesh_domain(box, hsiz = 0.1)
    expect_equal(d$num_subdomains, 1)
    expect_gt(d$num_elements_out, 100)
    mio_release(d$mesh)
    expect_error(mio_move(sq, "phi", "nope"))
  } else {
    expect_false(mio_has_mmg_elas())
    expect_error(mio_adapt(sq, hsiz = 0.1), "MESHIOPLUSPLUS_WITH_MMG")
    expect_error(mio_mesh_domain(sq, hsiz = 0.1), "MESHIOPLUSPLUS_WITH_MMG")
  }
})

test_that("tetrahedralize fills a closed surface keeping its skin (roadmap 6.7)", {
  s <- mio_icosa_sphere(subdivisions = 2)
  on.exit(mio_release(s))
  # A mesher name no program answers to is refused naming it (roadmap 7.7.2).
  expect_error(mio_tetrahedralize(s, backend = "no-such-mesher"), "no-such-mesher")
  expect_error(mio_tetrahedralize(s, grading = 2), "grading")
  if (mio_has_netgen()) {
    t <- mio_tetrahedralize(s, max_size = 0.3)
    expect_gt(t$num_tetrahedra, 0)
    expect_equal(t$num_regions, 1)
    expect_true(t$boundary_preserved)
    expect_equal(t$backend, "netgen")
    expect_equal(t$num_boundary_triangles, 320)
    expect_equal(t$num_points - t$num_new_points, mio_num_points(s))
    expect_gt(t$volume, 3.9)
    expect_lt(t$volume, 4 / 3 * pi)
    mio_release(t$mesh)
  } else {
    t <- mio_tetrahedralize(s)
    expect_equal(t$backend, "octree")
    mio_release(t$mesh)
    expect_error(mio_tetrahedralize(s, backend = "netgen"), "MESHIOPLUSPLUS_WITH_NETGEN")
  }
  # The native constrained Delaunay backend, always there: the surface kept.
  t <- mio_tetrahedralize(s, backend = "native", strict_boundary = TRUE)
  expect_equal(t$backend, "native")
  expect_true(t$boundary_preserved)
  expect_equal(t$num_boundary_triangles, 320)
  expect_equal(t$num_boundary_points_added, 0)
  mio_release(t$mesh)
  # The native octree backend, always there: the boundary fitted.
  t <- mio_tetrahedralize(s, backend = "octree")
  expect_equal(t$backend, "octree")
  expect_false(t$boundary_preserved)
  expect_gt(t$num_tetrahedra, 0)
  expect_gt(t$hausdorff_to_surface, 0)
  mio_release(t$mesh)
})
test_that("PCD compressed binary is reachable through write options", {
  m <- mio_mesh()
  on.exit(mio_release(m))
  mio_set_points(m, matrix(c(1, 2, 3, 4, 5, 6), nrow = 3))
  path <- tempfile(fileext = ".pcd")
  on.exit(unlink(path), add = TRUE)
  mio_write(m, path, codec = "lzf")
  back <- mio_read(path)
  on.exit(mio_release(back), add = TRUE)
  expect_equal(mio_points(back), mio_points(m))
  expect_error(mio_write(m, path, codec = "lzf", encoding = "ascii"))
  expect_error(mio_write(m, tempfile(fileext = ".vtu"), codec = "lzf"))
})

test_that("glTF options colour the exported surface", {
  m <- fixture()
  on.exit(mio_release(m))
  path <- tempfile(fileext = ".gltf")
  bin <- sub("[.]gltf$", ".bin", path)
  on.exit(unlink(c(path, bin)), add = TRUE)
  mio_write_gltf(m, path, color_by = "temperature", cmap = "turbo",
    up_axis = "x", scale = 0.001, vmin = 1, vmax = 5)
  expect_true(grepl("COLOR_0", paste(readLines(path, warn = FALSE), collapse = "")))
  expect_true(file.exists(bin))
  expect_error(mio_write_gltf(m, path, scale = -1))
  expect_error(mio_write_gltf(m, path, component = 0, color_by = "temperature"))
  expect_error(mio_write_gltf(m, path, compression = "draco"))
  packed <- tempfile(fileext = ".glb")
  on.exit(unlink(packed), add = TRUE)
  said <- tryCatch({
    mio_write_gltf(m, packed, compression = "meshopt")
    ""
  }, error = conditionMessage)
  # a build without meshoptimizer names the option
  expect_true(file.exists(packed) || grepl("MESHOPT", said))
})

test_that("Exodus series own their grid and expose an idempotent lifecycle", {
  path <- tempfile(fileext = ".e")
  if (!mio_format_writable("exodus")) {
    expect_error(mio_exodus_series(path), "MESHIOPLUSPLUS_WITH_NETCDF")
  } else {
    m <- fixture()
    s <- mio_exodus_series(path)
    on.exit({ mio_exodus_series_release(s); mio_release(m); unlink(path) })
    expect_equal(mio_exodus_series_num_steps(s), 0)
    expect_error(mio_exodus_series_write_data(s, 0, m), "write_points_cells")
    mio_exodus_series_write_points_cells(s, m)
    mio_exodus_series_write_data(s, 0.123456789012345, m)
    mio_exodus_series_write_data(s, 1.5, m)
    expect_equal(mio_exodus_series_num_steps(s), 2)
    mio_exodus_series_flush(s)
    mio_exodus_series_finalize(s)
    mio_exodus_series_finalize(s)
    expect_true(mio_exodus_series_finalized(s))
    expect_error(mio_exodus_series_write_data(s, 2, m), "open series")
    back <- mio_read(path, time_step = -1L)
    on.exit(mio_release(back), add = TRUE)
    expect_equal(as.vector(mio_point_data(back, "temperature")), TEMPERATURE)
    mio_exodus_series_release(s)
    mio_exodus_series_release(s)
    expect_false(mio_exodus_series_is_open(s))
    expect_error(mio_exodus_series_num_steps(s), "released")
  }
})

test_that("find_intersections and thickness", {
  a <- mio_icosa_sphere(subdivisions = 3)
  b <- mio_icosa_sphere(subdivisions = 3, center = c(1, 0, 0))
  one <- mio_find_intersections(a)
  expect_true(one$clean)
  expect_null(one$other)
  two <- mio_find_intersections(a, b)
  expect_gt(two$num_pairs, 0)
  expect_equal(dim(two$pairs), c(two$num_pairs, 2))
  expect_true(min(two$pairs) >= 1)
  t <- mio_thickness(a)
  expect_equal(t$direction, "inward")
  expect_equal(t$num_missed, 0)
  expect_lt(abs(t$min - 2), 0.05)
  expect_error(mio_thickness(a, direction = "sideways"), "direction")
  ts <- mio_thickness(a, method = "sphere", two_sided = TRUE)
  expect_equal(ts$method, "sphere")
  expect_lte(ts$p2, ts$p95)
  expect_error(mio_thickness(a, method = "laser"), "method")
  ch <- mio_slice(a, c(0, 0, 0.1), c(0, 0, 1), chain = TRUE)
  expect_gt(mio_num_points(ch), 0)
  mio_release(ch)
  ss <- mio_sections(a, c(0, 0, 1), c(-0.5, 0.5))
  expect_gt(mio_num_points(ss), 0)
  mio_release(ss)
  ch <- mio_slice(a, c(0, 0, 0.1), c(0, 0, 1), chain = TRUE)
  fc <- mio_fit_curves(ch)
  expect_equal(fc$num_circles, 1)
  expect_equal(fc$pieces$type[1], "circle")
  mio_release(fc$mesh)
  mio_release(ch)
  sil <- mio_silhouette(a, clearance = 0.05)
  expect_equal(sil$num_loops, 1)
  expect_equal(sil$num_holes, 0)
  expect_gt(sil$area, 0)
  mio_release(sil$mesh)
  expect_error(mio_silhouette(a, arc_segments = 2), "arc_segments")
})

test_that("deviation", {
  ref <- mio_icosa_sphere(subdivisions = 3)
  scan <- mio_icosa_sphere(radius = 1.01, subdivisions = 3)
  d <- mio_deviation(scan, ref, tolerance = 0.02)
  expect_lt(abs(d$mean - 0.01), 1e-9)
  expect_equal(d$share_within, 1)
  expect_equal(length(d$histogram_counts), 20)
  expect_equal(sum(d$histogram_counts), d$num_measured - d$num_outside_range)
  p <- mio_deviation(scan, type = "sphere", params = c(0, 0, 0, 0, 0, 0, 1, 0, 0, 0))
  expect_lt(abs(p$mean - 0.01), 1e-12)
  expect_error(mio_deviation(scan, type = "blob"), "type")
  g <- mio_deviation_regions(mio_deviation(scan, ref)$mesh, 0.005)
  expect_equal(g$num_excess, 1)
  expect_equal(g$name, "deviation:excess_0")
  expect_equal(dim(g$centroid), c(1, 3))
  e <- mio_exaggerate(mio_deviation(scan, ref)$mesh, scale = 20)
  expect_gt(e$num_moved, 0)
  cz <- mio_colorize(mio_deviation(scan, ref)$mesh, "deviation:distance", steps = 4)
  expect_equal(cz$location, "point")
})

test_that("mio_mass_properties reports a body's mass, centre and inertia", {
  m <- cube_surface()
  on.exit(mio_release(m))
  r <- mio_mass_properties(m, density = 2)
  expect_equal(r$kind, "solid")
  expect_equal(r$total$measure, 1)
  expect_equal(r$total$mass, 2)
  expect_equal(r$total$centre, c(0.5, 0.5, 0.5))
  expect_equal(r$total$inertia[1:3], rep(2 / 6, 3))
  expect_equal(dim(r$total$principal_axes), c(3L, 3L))
  expect_length(r$regions, 0)
  expect_length(r$warnings, 0)

  v <- fixture()
  on.exit(mio_release(v), add = TRUE)
  mio_add_region(v, "second", "cell", c(2))
  d <- mio_mass_properties(v, density_array = "material")
  expect_true(d$total$mass > 7 * d$total$measure && d$total$mass < 9 * d$total$measure)
  expect_equal(d$regions[[1]]$name, "second")
  expect_error(mio_mass_properties(v, region = "nope"), "nope")
  o <- mio_mass_properties(m, about = "origin")
  expect_gt(o$total$inertia[1], r$total$inertia[1] / 2)
})

test_that("mio_cast_rays and mio_locate_points query a surface and a volume", {
  m <- cube_surface()
  on.exit(mio_release(m))
  r <- mio_cast_rays(m, cbind(c(-1, 0.5, 0.5), c(-1, 9, 9)), c(1, 0, 0))
  expect_equal(r$hit, c(TRUE, FALSE))
  expect_equal(r$distance[1], 1)
  expect_true(is.nan(r$distance[2]))
  expect_equal(r$normal[, 1], c(-1, 0, 0))
  expect_equal(r$point[, 1], c(0, 0.5, 0.5))
  expect_gt(r$cell[1], 0)
  expect_equal(r$cell[2], 0)
  expect_equal(r$num_hits, 1)
  expect_equal(mio_cast_rays(m, c(-1, 0.5, 0.5), c(1, 0, 0), max_distance = 0.5)$num_hits, 0)
  expect_error(mio_cast_rays(m, c(0, 0, 0), c(0, 0, 0)))
  expect_error(mio_cast_rays(m, c(0, 0, 0), c(1, 0, 0), region = "nope"), "nope")

  v <- fixture()
  on.exit(mio_release(v), add = TRUE)
  l <- mio_locate_points(v, cbind(c(0.1, 0.1, 0.1), c(99, 99, 99)))
  expect_equal(dim(l$nodes), c(4L, 2L))
  expect_equal(dim(l$barycentric), c(4L, 2L))
  expect_equal(l$cell[2], 0)
  expect_equal(l$nodes[, 2], rep(0, 4))
  expect_error(mio_locate_points(v, c(0, 0, 0), tolerance = -1))
})

test_that("mio_filter_points removes an outlier and maps the points", {
  m <- mio_mesh()
  on.exit(mio_release(m))
  pts <- cbind(rbind(seq(0, 1.9, by = 0.1), 0, 0), c(50, 50, 50))
  mio_set_points(m, pts)
  r <- mio_filter_points(m, radius = 0.5, min_neighbors = 2)
  on.exit(mio_release(r$mesh), add = TRUE)
  expect_equal(mio_num_points(r$mesh), 20)
  expect_equal(r$point_map, 1:20)
  expect_equal(unname(r$num_removed), c(0, 1, 0, 0))
  expect_equal(names(r$num_removed), c("statistical", "radius", "voxel", "poisson"))
  expect_length(r$warnings, 0)
  v <- mio_filter_points(m, voxel_size = 0.5)
  on.exit(mio_release(v$mesh), add = TRUE)
  expect_lt(mio_num_points(v$mesh), 21)
  expect_error(mio_filter_points(m), "no step")
  expect_error(mio_filter_points(m, radius = -1))
})

test_that("an embedded MCP server answers messages and calls R functions", {
  dir <- tempfile()
  dir.create(dir)
  server <- mio_mcp_server(root = dir, tools = c("icosa_sphere", "info"), name = "solver")
  call <- function(name, arguments) {
    mio_mcp_server_handle(server, paste0(
      '{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"', name,
      '","arguments":', arguments, "}}"))
  }
  expect_match(mio_mcp_server_handle(server, '{"jsonrpc":"2.0","id":1,"method":"initialize"}'),
               '"name":"solver"', fixed = TRUE)
  expect_null(mio_mcp_server_handle(server,
                                    '{"jsonrpc":"2.0","method":"notifications/initialized"}'))
  mio_mcp_server_add_tool(server, "double", "Twice n.", function(arguments) {
    as.character(2 * as.numeric(sub(".*:([0-9]+).*", "\\1", arguments)))
  }, schema = '{"type":"object","properties":{"n":{"type":"integer"}}}')
  mio_mcp_server_add_tool(server, "bad", "", function(arguments) stop("no licence"))
  mio_mcp_server_add_tool(server, "odd", "", function(arguments) 1)
  gc()
  expect_match(call("double", '{"n":21}'), '"text":"42"', fixed = TRUE)
  expect_match(call("bad", "{}"), "no licence")
  expect_match(call("odd", "{}"), "one string of JSON")
  expect_match(call("icosa_sphere", '{"output_path":"s.vtu"}'), "num_points")
  expect_true(file.exists(file.path(dir, "s.vtu")))
  expect_match(call("info", '{"input_path":"../s.vtu"}'), "outside the configured root")
  expect_error(mio_mcp_server(root = ""), "root is empty")
  expect_error(mio_mcp_server(tools = "no_such_tool"), "no tool named")
  mio_mcp_server_free(server)
  mio_mcp_server_free(server)
  expect_error(mio_mcp_server_handle(server, "{}"))
})
