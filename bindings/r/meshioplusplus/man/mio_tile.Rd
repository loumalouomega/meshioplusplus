\name{mio_tile}
\alias{mio_tile}
\title{A surface as OGC 3D Tiles}
\usage{
mio_tile(
  mesh,
  directory,
  max_triangles = 65536,
  max_depth = 20,
  feature_angle = 30,
  scale = 1,
  up_axis = c("z", "y", "x"),
  fields = TRUE,
  normals = TRUE,
  arrays = character(0),
  overwrite = FALSE,
  compression = c("none", "meshopt")
)
}
\arguments{
\item{mesh}{A mesh.}

\item{directory}{The directory to create the tileset in. One that is not empty is refused without \code{overwrite}.}

\item{max_triangles}{No tile holds more, where it can be helped; 4 to 2^24.}

\item{max_depth}{The octree is not split beyond this level; 1 to 21.}

\item{feature_angle}{Degrees above which an edge is a crease.}

\item{scale}{Source unit to metres, carried by the root transform.}

\item{up_axis}{The source axis that points up: \code{"z"}, \code{"y"} or \code{"x"}.}

\item{fields}{Export the point and cell data and the regions.}

\item{normals}{Write vertex normals.}

\item{arrays}{Names of the data arrays to export; empty exports all.}

\item{overwrite}{Replace an earlier tileset in the directory, and nothing else.}

\item{compression}{\code{"none"}, or \code{"meshopt"} for the lossless \code{EXT_meshopt_compression} in a build with meshoptimizer.}
}
\value{
A list: \code{num_tiles}, \code{num_leaves}, \code{num_levels}, \code{num_triangles}, \code{num_tile_triangles}, \code{num_root_triangles}, \code{num_oversized}, \code{num_bytes}, \code{root_error} and \code{warnings}.
}
\description{
Write the surface of a mesh (a volume's skin) as an OGC 3D Tiles 1.1 tileset: \code{tileset.json} and a level-of-detail pyramid of \code{.glb} tiles, for viewers that stream (roadmap 4.22). See \code{doc/tile.md}.
}
