\name{mio_stitch}
\alias{mio_stitch}
\title{Join the boundary edges of a surface that lie on each other}
\usage{
mio_stitch(mesh, tolerance = 1e-06, relative = TRUE, t_junctions = TRUE,
  only_within_component = FALSE, record_parent_ids = FALSE)
}
\arguments{
\item{mesh}{A mesh.}
\item{tolerance}{How far apart two points may be to be joined.}
\item{relative}{Tolerance is a fraction of the bounding-box diagonal.}
\item{t_junctions}{Cut edges where a boundary point lies on them.}
\item{only_within_component}{Join only edges of one connected component.}
\item{record_parent_ids}{Attach repair:parent_cell and repair:source_point.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
Boundary edges that run opposite ways between the same places within the
tolerance are joined, the lower point staying, and edges are cut where a
boundary point lies on them (T-junctions). See \code{doc/stitch.md}.
}
