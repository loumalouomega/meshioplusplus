\name{mio_fill_holes}
\alias{mio_fill_holes}
\title{Close the holes of a surface with patches}
\usage{
mio_fill_holes(mesh, max_hole_edges = 100, max_hole_size = 0.1, relative = TRUE,
  fill_style = "curved", refine = TRUE, density = sqrt(2), keep_boundaries =
  character(), fill_value = NaN, region_for_new_cells = "", record_parent_ids =
  FALSE)
}
\arguments{
\item{mesh}{A mesh.}
\item{max_hole_edges}{The most edges a hole may have to be closed; 0 for no
limit.}
\item{max_hole_size}{The longest bounding-box diagonal of a hole to close; 0 for
no limit.}
\item{relative}{Max_hole_size is a fraction of the mesh's bounding-box
diagonal.}
\item{fill_style}{How a hole is filled: fan, flat or curved.}
\item{refine}{Refine the patch to the density of the rim.}
\item{density}{The higher, the finer the patch.}
\item{keep_boundaries}{Regions whose holes stay open: side regions, cell regions
of lines or point regions.}
\item{fill_value}{The floating-point data of the new cells; NaN when not given.}
\item{region_for_new_cells}{The cell region the new cells join.}
\item{record_parent_ids}{Attach repair:parent_cell and repair:source_point.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
Each hole is closed by the triangulation of its rim that bends least, refined to
the density of the rim and faired, after Liepa (2003). See
\code{doc/fill_holes.md}.
}
