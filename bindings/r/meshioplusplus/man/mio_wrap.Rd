\name{mio_wrap}
\alias{mio_wrap}
\title{A new closed manifold surface round what a surface encloses}
\usage{
mio_wrap(mesh, cell_size = 0.01, offset = 0, relative = TRUE, isovalue = 0.5,
  project = TRUE, max_cells = 2e+07)
}
\arguments{
\item{mesh}{A mesh.}
\item{cell_size}{The size of the lattice cells at the input.}
\item{offset}{Everything within this distance of the input counts as inside.}
\item{relative}{Cell_size and offset are fractions of the bounding-box
diagonal.}
\item{isovalue}{The winding number that counts as inside, between 0 and 1.}
\item{project}{Move the points onto the input where it is near (not with an
offset).}
\item{max_cells}{The most lattice cells to make.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
For surfaces past mending: soups, overlapping bodies, large holes. The new
surface follows the winding number of the input, or a distance to it with an
offset. It has no data and no regions of the input; interpolate brings data
over. See \code{doc/wrap.md}.
}
