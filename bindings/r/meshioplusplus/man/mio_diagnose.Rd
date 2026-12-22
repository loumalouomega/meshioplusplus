\name{mio_diagnose}
\alias{mio_diagnose}
\title{What is wrong with a mesh, in one report}
\usage{
mio_diagnose(mesh, tolerance = 1e-9, relative = TRUE,
  check_intersections = TRUE, quality = TRUE, needle_ratio = 0.01,
  cap_angle = 177, max_listed = 100)
}
\arguments{
\item{mesh}{A mesh.}
\item{tolerance}{The length below which two things coincide, as a fraction of
the bounding-box diagonal.}
\item{relative}{Whether \code{tolerance} is that fraction; \code{FALSE} makes it
a length.}
\item{check_intersections}{Whether to count self-intersections, the slowest
check.}
\item{quality}{Whether to add the quality summary.}
\item{needle_ratio}{A triangle whose shortest edge is below this fraction of its
longest is a needle.}
\item{cap_angle}{A triangle with an angle above this, in degrees, is a cap.}
\item{max_listed}{The number of entries kept in each list.}
}
\value{
A list: \code{verdict}, one of \code{"clean"} (no defect), \code{"repairable"}
(a meshio++ operation fixes each kind found) and \code{"defective"}, and
\code{report_json}, the full report as JSON text, whose ids are 0-based.
}
\description{
Reports the defects of the 2-D cells of a mesh, as they are stored, and of its
volume cells, with its quality and a verdict. The mesh is not changed.
}
