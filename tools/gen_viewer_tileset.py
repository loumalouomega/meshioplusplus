#!/usr/bin/env python
"""Regenerate the browser viewer's 3D Tiles sample.

``src/viewer/public/samples/terrain/`` is what the viewer's *Terrain (3D Tiles)*
button opens and what ``tests/viewer/tiles.spec.mjs`` streams: a small analytic
terrain with a scalar field and three named regions, small enough to commit and
deep enough (three levels) to refine. Run it after a change that moves what
``meshioplusplus.tile`` writes::

    python tools/gen_viewer_tileset.py
"""

import pathlib

import numpy as np

import meshioplusplus

OUT = pathlib.Path(__file__).resolve().parents[1] / "src/viewer/public/samples/terrain"


def terrain(n: int = 48) -> meshioplusplus.Mesh:
    """A 2000 m square of ``2 * n**2`` triangles, coloured by height and slope."""
    axis = np.linspace(-1.0, 1.0, n + 1)
    x, y = (a.ravel() for a in np.meshgrid(axis, axis, indexing="xy"))
    z = (
        0.30 * np.exp(-6.0 * ((x - 0.35) ** 2 + (y - 0.3) ** 2))
        + 0.22 * np.exp(-9.0 * ((x + 0.45) ** 2 + (y + 0.35) ** 2))
        + 0.03 * np.sin(7.0 * x) * np.cos(6.0 * y)
        + 0.008 * np.sin(23.0 * x + 11.0 * y)
    )
    points = 1000.0 * np.column_stack([x, y, z])
    i = (np.arange(n)[:, None] * (n + 1) + np.arange(n)).ravel()
    triangles = np.concatenate(
        [
            np.column_stack([i, i + 1, i + n + 2]),
            np.column_stack([i, i + n + 2, i + n + 1]),
        ]
    )
    mesh = meshioplusplus.Mesh(
        points, [("triangle", triangles)], point_data={"height (m)": points[:, 2]}
    )
    middle = points[triangles][:, :, 2].mean(axis=1)
    bands = {
        "lowland": middle < 40.0,
        "slope": (middle >= 40.0) & (middle < 150.0),
        "summit": middle >= 150.0,
    }
    mesh.cell_sets = {name: [np.flatnonzero(at)] for name, at in bands.items()}
    return mesh


def main() -> None:
    report = meshioplusplus.tile(terrain(), OUT, max_triangles=400, overwrite=True)
    print(
        f"{OUT}: {report['num_tiles']} tiles on {report['num_levels']} levels, "
        f"{report['num_bytes']} bytes"
    )


if __name__ == "__main__":
    main()
