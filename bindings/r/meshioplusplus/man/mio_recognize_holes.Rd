\name{mio_recognize_holes}
\alias{mio_recognize_holes}
\title{The holes of a fitted skin and the patterns they make}
\usage{
mio_recognize_holes(skin, solid = NULL, tolerance = 0, angle_tolerance = 1)
}
\arguments{
\item{skin}{A fitted skin.}

\item{solid}{Its \code{mio_fit_cad} re-mesh (\code{NULL}: none), which says which patches became faces.}

\item{tolerance}{A distance in the mesh's units (\code{0}: three times the largest patch tolerance).}

\item{angle_tolerance}{Directions this close, in degrees, are parallel.}
}
\value{
A list: \code{mesh} (the skin with \code{hole:id}, \code{hole:kind} and \code{hole:pattern}), \code{holes}, \code{patterns}, \code{num_classified}, \code{num_bosses} and \code{tolerance}. A hole's \code{pattern} and a pattern's \code{members} are 1-based (\code{0}: no pattern).
}
\description{
Read the drilled holes off a \code{mio_fit_primitives} skin (through, blind, counterbore, or unclassified with a reason) and the rectangular grids, rows and bolt circles they make (roadmap 17.5). See \code{doc/recognize_holes.md}.
}
