\name{mio_repair_ladder}
\alias{mio_repair_ladder}
\title{Repair a surface in rounds of steps, with a diagnosis before and after}
\usage{
mio_repair_ladder(mesh, steps = character(), max_rounds = 3L, weld_tolerance =
  1e-09, relative = TRUE, check_intersections = TRUE, resolve_self_intersections
  = FALSE, remove_islands = FALSE, stitch_tolerance = 1e-06, max_hole_edges =
  100, max_hole_size = 0.1, fill_style = "curved", keep_boundaries =
  character(), needle_ratio = 0.01, cap_angle = 177, feature_angle = 30, ring =
  1L, min_island_diagonal = 0.01, fill_value = NaN, region_for_new_cells = "",
  record_parent_ids = FALSE, fallback = "none", fallback_cell_size = 0.01,
  fallback_sharp_edges = FALSE)
}
\arguments{
\item{mesh}{A mesh.}
\item{steps}{The steps of a round, in order: clean, split_non_manifold, orient,
stitch, fill_holes, orient_outward, remove_degenerate_faces,
resolve_self_intersections, remove_islands, remove_orphans; the default ones
when not given.}
\item{max_rounds}{Rounds at most.}
\item{weld_tolerance}{The distance within which points are joined.}
\item{relative}{Weld_tolerance is a fraction of the bounding-box diagonal.}
\item{check_intersections}{Count self-intersections in the diagnoses.}
\item{resolve_self_intersections}{Add that step to the default ones.}
\item{remove_islands}{Add that step to the default ones.}
\item{stitch_tolerance}{Stitch's tolerance, as a fraction of the bounding-box
diagonal.}
\item{max_hole_edges}{The most edges a hole may have to be closed; 0 for no
limit.}
\item{max_hole_size}{The largest hole to close, as a fraction of the mesh's
bounding-box diagonal; 0 for no limit.}
\item{fill_style}{How a hole is filled: fan, flat or curved.}
\item{keep_boundaries}{Regions whose holes stay open: side regions, cell regions
of lines or point regions.}
\item{needle_ratio}{A triangle whose shortest edge is below this fraction of its
longest is a needle.}
\item{cap_angle}{A triangle with an angle of at least this, in degrees, is a
cap.}
\item{feature_angle}{The angle of an edge that remove_degenerate_faces keeps, in
degrees.}
\item{ring}{Rings of faces that resolve_self_intersections removes.}
\item{min_island_diagonal}{Remove_islands drops the components below this
fraction of the mesh's bounding-box diagonal.}
\item{fill_value}{The floating-point data of the new cells; NaN when not given.}
\item{region_for_new_cells}{The cell region the new cells join.}
\item{record_parent_ids}{Attach repair:parent_cell and repair:source_point.}
\item{fallback}{What to do when the rounds leave defects: none, local (wrap the
places that have some) or full (wrap the whole surface).}
\item{fallback_cell_size}{The lattice cells of the fallback, as a fraction of
the bounding-box diagonal.}
\item{fallback_sharp_edges}{Put points on the edges and corners of the input in
the fallback.}
}
\value{
A list: \code{mesh}, the new mesh, and \code{report_json}, the report as JSON
text, whose ids are 0-based.
}
\description{
The steps repeat while diagnose counts fewer defects and at most max_rounds
times; a round that makes things worse is taken back. With a fallback, what the
rounds leave is wrapped, and that is kept when it has fewer defects. See
\code{doc/repair.md}.
}
