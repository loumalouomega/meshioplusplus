\name{mio_resolve_self_intersections}
\alias{mio_resolve_self_intersections}
\title{Cut the self-intersections out of a surface and close the gaps}
\usage{
mio_resolve_self_intersections(mesh, ring = 1L, max_iterations = 10L,
  max_hole_edges = 100, fill_value = NaN, region_for_new_cells = "",
  record_parent_ids = FALSE)
}
\arguments{
\item{mesh}{A mesh.}
\item{ring}{Rings of faces to remove round the intersecting ones.}
\item{max_iterations}{Rounds at most.}
\item{max_hole_edges}{The most edges a hole may have to be closed; 0 for no
limit.}
\item{fill_value}{The floating-point data of the new cells; NaN when not given.}
\item{region_for_new_cells}{The cell region the new cells join.}
\item{record_parent_ids}{Attach repair:parent_cell and repair:source_point.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
The faces that pass through each other and the faces round them are removed and
patched, in rounds, while that lowers the number of intersecting pairs. This is
no union of bodies: a component that would lose more than half of its faces is
left alone. See \code{doc/resolve_self_intersections.md}.
}
