test_that("the triangles a STEP file stores are read without a CAD kernel", {
  path <- tempfile(fileext = ".step")
  on.exit(unlink(path))
  writeLines(c(
    "ISO-10303-21;",
    "HEADER;",
    "ENDSEC;",
    "DATA;",
    "#1=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));",
    "#2=TRIANGULATED_FACE('',#1,3,(),$,(),((1,2,3)));",
    "#3=TESSELLATED_SHAPE_REPRESENTATION('',(#2),$);",
    "ENDSEC;",
    "END-ISO-10303-21;"
  ), path)
  for (geometry in c("auto", "tessellated")) {
    r <- mio_read_with_info(path, geometry = geometry)
    expect_equal(mio_num_points(r$mesh), 3)
    mio_release(r$mesh)
  }
  expect_error(mio_read_with_info(path, geometry = "mesh"), "tessellated")
})
