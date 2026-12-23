\name{mio_wrap}
\alias{mio_wrap}
\title{A new closed manifold surface round what a surface encloses}
\usage{
mio_wrap(mesh, cell_size = 0.01, offset = 0, relative = TRUE, isovalue = 0.5,
  project = TRUE, max_cells = 2e+07, sharp_edges = FALSE, feature_angle = 30,
  close_gaps = 0, transfer_data = FALSE, local = FALSE, rings = 1L,
  max_hole_size = 0.1, keep_boundaries = character())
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
\item{sharp_edges}{Put points on the edges and corners of the input.}
\item{feature_angle}{The least angle between two faces that makes the edge
between them sharp, in degrees.}
\item{close_gaps}{Fill the gaps up to this width without making the rest
thicker; 0 for none; in the units of cell_size.}
\item{transfer_data}{Give the new cells and points the data and the cell regions
of the nearest input.}
\item{local}{Rebuild only the places with defects and keep every other cell.}
\item{rings}{With local: rings of cells round a defect to rebuild as well.}
\item{max_hole_size}{With local: the longest bounding-box diagonal of a hole to
close, in the units of cell_size; 0 for no limit.}
\item{keep_boundaries}{With local: regions whose holes stay open: side regions,
cell regions of lines or point regions.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
For surfaces past mending: soups, overlapping bodies, large holes. The new
surface follows the winding number of the input, or a distance to it with an
offset. It has no data and no regions of the input unless transfer_data is set.
With local, only the places with defects are rebuilt and every other cell stays
as it is. See \code{doc/wrap.md}.
}
