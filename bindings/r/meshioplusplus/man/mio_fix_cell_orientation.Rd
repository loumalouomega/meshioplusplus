\name{mio_fix_cell_orientation}
\alias{mio_fix_cell_orientation}
\title{Turn the mirrored volume cells of a mesh right side out}
\usage{
mio_fix_cell_orientation(mesh, types = character())
}
\arguments{
\item{mesh}{A mesh.}
\item{types}{The cell types to look at; all when not given.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
A volume cell whose corners are all inside out is renumbered. A cell with
corners of both signs is tangled: it is left alone and counted, for untangle.
See \code{doc/fix_cell_orientation.md}.
}
