\name{mio_remove_degenerate_faces}
\alias{mio_remove_degenerate_faces}
\title{Remove the needles and caps of a triangle surface}
\usage{
mio_remove_degenerate_faces(mesh, needle_ratio = 0.01, cap_angle = 177,
  max_iterations = 10L, preserve_boundary = TRUE, preserve_features = TRUE,
  feature_angle = 30, record_parent_ids = FALSE)
}
\arguments{
\item{mesh}{A mesh.}
\item{needle_ratio}{A triangle whose shortest edge is below this fraction of its
longest is a needle.}
\item{cap_angle}{A triangle with an angle of at least this, in degrees, is a
cap.}
\item{max_iterations}{Rounds at most.}
\item{preserve_boundary}{Keep the boundary where it is.}
\item{preserve_features}{Keep the edges where the faces meet at more than
feature_angle.}
\item{feature_angle}{The angle of a feature edge, in degrees.}
\item{record_parent_ids}{Attach repair:parent_cell and repair:source_point.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
Needles are collapsed and caps are flipped or cut away, where that keeps the
surface manifold and turns no face over. See
\code{doc/remove_degenerate_faces.md}.
}
