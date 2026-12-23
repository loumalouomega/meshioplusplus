\name{mio_split_non_manifold}
\alias{mio_split_non_manifold}
\title{Cut a surface apart where it is not manifold}
\usage{
mio_split_non_manifold(mesh, vertices = TRUE, edges = TRUE, record_parent_ids =
  FALSE)
}
\arguments{
\item{mesh}{A mesh.}
\item{vertices}{Split the points whose faces form several fans.}
\item{edges}{Split the edges used by more than two faces.}
\item{record_parent_ids}{Attach repair:parent_cell and repair:source_point.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
Edges used by more than two faces are cut so that at most two faces share each,
and points whose faces form several fans get one copy per fan. No face is added
or removed and nothing moves. See \code{doc/split_non_manifold.md}.
}
