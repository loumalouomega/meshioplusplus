"""A surface as OGC 3D Tiles 1.1 (roadmap 4.22).

``tile`` writes a directory a viewer can stream: ``tileset.json`` and a
level-of-detail pyramid of ``.glb`` tiles, with the data and regions as
``EXT_structural_metadata``. See ``doc/tile.md``.

C++-core only, with no numpy fallback (the ``parameterize`` precedent).
"""

from __future__ import annotations

import os

__all__ = ["tile"]


def tile(
    mesh,
    directory,
    *,
    max_triangles: int = 65536,
    max_depth: int = 20,
    feature_angle: float = 30.0,
    scale: float = 1.0,
    up_axis: str = "z",
    fields: bool = True,
    normals: bool = True,
    arrays=None,
    overwrite: bool = False,
    compression=None,
):
    """Write the surface of ``mesh`` as a 3D Tiles 1.1 tileset.

    :param mesh: a surface, or a volume mesh (its skin is tiled, with its cell
        data); ``line`` and ``vertex`` cells are left out with a warning.
    :param directory: the directory to create ``tileset.json`` and ``tiles/`` in.
    :param max_triangles: no tile holds more, where decimation can reach it and
        ``max_depth`` allows; 4 to 2**24.
    :param max_depth: the octree is not split beyond this level; 1 to 21.
    :param feature_angle: the dihedral angle, in degrees, above which an edge is
        a crease: kept by the decimation while it can, and split in the normals.
    :param scale: source unit to metres, carried by the root transform.
    :param up_axis: the source axis that points up: ``"z"``, ``"y"`` or ``"x"``.
    :param fields: export the point and cell data and the regions.
    :param normals: write vertex normals.
    :param arrays: the point and cell data arrays to export; ``None`` exports all.
    :param overwrite: replace an earlier tileset in the directory, and nothing
        else in it. Without it a directory that is not empty is refused.
    :param compression: ``"meshopt"`` stores the vertex and index data of each
        tile as the lossless ``EXT_meshopt_compression``, in a core built with
        meshoptimizer; ``None`` stores it as it is.
    :returns: the report: ``num_tiles``, ``num_leaves``, ``num_levels``,
        ``num_triangles`` (of the source), ``num_tile_triangles`` (of all tiles),
        ``num_root_triangles``, ``num_oversized`` (tiles above
        ``max_triangles``), ``num_bytes``, ``root_error`` (in source units) and
        ``warnings``.
    :raises ValueError: on a bad option, an unknown array, a mesh with no
        surface, or a directory that is not empty.
    :raises meshioplusplus.WriteError: on a non-finite coordinate or a file that
        cannot be written.
    :raises NotImplementedError: when the compiled C++ core is unavailable, or
        lacks the ``compression`` asked for.
    """
    from ._hull import _core_op

    res = _core_op("tile")(
        mesh,
        os.fspath(directory),
        int(max_triangles),
        int(max_depth),
        float(feature_angle),
        float(scale),
        str(up_axis),
        bool(fields),
        bool(normals),
        [str(a) for a in (arrays or [])],
        bool(overwrite),
        str(compression or "none"),
    )
    res["warnings"] = [str(w) for w in res["warnings"]]
    return res
