"""Run Netgen on a B-rep in its own process (a failed Netgen run can abort the
interpreter, and Netgen ships its own OpenCASCADE).

``python _netgen_worker.py job.json`` reads the job and writes ``job["out"]``.
"""

from __future__ import annotations

import json
import sys

import numpy as np


def main(path: str) -> None:
    import netgen.meshing as ng
    import netgen.occ as occ

    with open(path, encoding="utf-8") as stream:
        job = json.load(stream)
    shape = occ.OCCGeometry(job["brep"]).shape
    faces = list(shape.faces)
    centres = np.array([[f.center.x, f.center.y, f.center.z] for f in faces])
    # The caller's face ids are matched to Netgen's faces by their centres.
    names = [f"face{i}" for i in range(len(faces))]
    for face, name in zip(faces, names):
        face.name = name
    for solid in shape.solids:
        solid.name = "fluid"

    def select(points):
        return [names[int(np.argmin(((centres - p) ** 2).sum(axis=1)))] for p in points]

    grown, symmetry = select(job["wall"]), select(job["symmetry"])
    layer = ng.BoundaryLayerParameters(
        boundary="|".join(grown),
        thickness=job["thickness"],
        new_material="layer",
        domain="fluid",
        outside=job["outward"],
        limit_growth_vectors=job["limit"],
        project_boundaries="|".join(symmetry) or None,
    )
    mesh = occ.OCCGeometry(shape).GenerateMesh(
        maxh=job["max_size"], boundary_layers=[layer]
    )
    points = np.array([[p[0], p[1], p[2]] for p in mesh.Points()])
    cells: dict = {}
    for element in mesh.Elements3D():
        ids = [v.nr - 1 for v in element.vertices]
        material = mesh.GetMaterial(element.index)
        cells.setdefault(len(ids), []).append(ids + [int(material == "layer")])
    if not cells:
        raise RuntimeError("Netgen produced no volume cells")
    arrays = {f"n{k}": np.array(v, dtype=np.int64) for k, v in cells.items()}
    np.savez(job["out"], points=points, **arrays)


if __name__ == "__main__":
    main(sys.argv[1])
