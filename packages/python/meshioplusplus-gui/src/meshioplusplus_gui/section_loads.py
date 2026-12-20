"""Oriented section integration and free-body balances in consistent units."""

from __future__ import annotations

import csv

import numpy as np

import meshioplusplus as mio

from .results_display import entity_ids


def xyz(value):
    v = np.asarray(value, float)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError("Expected three finite coordinates")
    return v


def unit(value):
    v = xyz(value)
    length = np.linalg.norm(v)
    if not length:
        raise ValueError("Direction must be nonzero")
    return v / length


def checked_basis(basis):
    """Validate local axes given as columns in world coordinates."""
    b = np.asarray(basis, float)
    if (
        b.shape != (3, 3)
        or not np.allclose(b.T @ b, np.eye(3), atol=1e-10, rtol=0)
        or np.linalg.det(b) < 0
    ):
        raise ValueError("Stress basis must be right-handed and orthonormal")
    return b


def stress_tensor(values, basis):
    """Transform local stresses to world axes."""
    from .calculator import _as_3x3_tensors

    b = checked_basis(basis)
    s = np.asarray(values, float)
    if s.shape[1:] not in ((6,), (9,), (3, 3)):
        raise ValueError("Expected six or nine stress components")
    return b @ _as_3x3_tensors(s) @ b.T


def section(mesh, field, origin, normal, about=None, basis=np.eye(3)):
    """Integrate traction and its first moment on a planar cut."""
    origin, n = xyz(origin), unit(normal)
    about = origin if about is None else xyz(about)
    association, _, name = field.partition(":")
    if association not in ("point", "cell") or not name:
        raise ValueError("Specify point:name or cell:name")
    nodal = association == "point"
    points = np.asarray(mesh.points, float)
    ids = entity_ids(mesh, "cell")
    distance = (points - origin) @ n
    blocks, parents, values, unsupported = [], [], [], []
    start = 0
    for i, block in enumerate(mesh.cells):
        idx = np.arange(start, start + len(block))
        start += len(block)
        if block.type not in ("tetra", "hexahedron", "wedge", "pyramid"):
            d = distance[block.data]
            unsupported.extend(ids[idx[(d.min(1) <= 0) & (d.max(1) >= 0)]].tolist())
            continue
        blocks.append((block.type, block.data))
        parents.append(idx)
        if not nodal:
            values.append(stress_tensor(mesh.cell_data[name][i], basis) @ n)
    if not blocks:
        return dict(
            area=0.0, force=np.zeros(3), moment=np.zeros(3), unsupported=unsupported
        )
    solids = mio.Mesh(points, blocks)
    if nodal:
        solids.point_data["traction"] = stress_tensor(mesh.point_data[name], basis) @ n
    else:
        traction = np.concatenate(values)
    cut = mio.slice(solids, origin=origin, normal=n, record_parent_ids=True)
    triangles = []
    sources = []
    for block, source in zip(cut.cells, cut.cell_data.get("slice:parent_cell", [])):
        for j in range(1, block.data.shape[1] - 1):
            triangles.append(block.data[:, [0, j, j + 1]])
            sources.append(source)
    if not triangles:
        raise ValueError("Plane misses the supported solids")
    faces = np.concatenate(triangles)
    source = np.concatenate(sources)
    t = (
        cut.point_data["traction"][faces]
        if nodal
        else np.broadcast_to(traction[source, None, :], (len(source), 3, 3))
    )
    # Drop an entire parent if any of its cut samples are invalid.
    bad = np.unique(source[~np.isfinite(t).all(axis=(1, 2))])
    unsupported.extend(ids[np.concatenate(parents)[bad]].tolist())
    good = ~np.isin(source, bad)
    if not good.any():
        return dict(
            area=0.0, force=np.zeros(3), moment=np.zeros(3), unsupported=unsupported
        )
    faces, t = faces[good], t[good]
    r = cut.points[faces] - about
    # Mean barycentric products are 1/6 on the diagonal and 1/12 elsewhere.
    moment = (np.cross(r.sum(1), t.sum(1)) + np.cross(r, t).sum(1)) / 12
    surface = mio.Mesh(
        cut.points,
        [("triangle", faces)],
        cell_data={"load": [np.column_stack((t.mean(1), moment))]},
    )
    domain = mio.data_integrate(surface, arrays=["load"])[0]["domain"]
    totals = np.asarray(domain["total_per_component"])
    return dict(
        area=domain["domain_measure_per_component"][0],
        force=totals[:3],
        moment=totals[3:],
        unsupported=unsupported,
    )


def sweep(mesh, field, path, up, basis=np.eye(3)):
    """At each station use the path tangent and projected up direction."""
    p = np.asarray([xyz(x) for x in path])
    if len(p) < 2:
        raise ValueError("Enter at least two stations")
    steps = np.diff(p, axis=0)
    directions = np.array([unit(x) for x in steps])
    distances = np.r_[0, np.cumsum(np.linalg.norm(steps, axis=1))]
    rows = []
    for i, x in enumerate(p):
        tangent = unit(directions[max(i - 1, 0)] + directions[min(i, len(steps) - 1)])
        side = unit(np.cross(tangent, unit(up)))
        axes = np.array([tangent, np.cross(side, tangent), side])
        result = section(mesh, field, x, tangent, basis=basis)
        if result["unsupported"] or not result["area"]:
            raise ValueError(
                f"Incomplete section at {x}, excluded IDs {result['unsupported']}"
            )
        rows.append(
            [distances[i], *(axes @ result["force"]), *(axes @ result["moment"])]
        )
    return np.array(rows)


def draw(figure, rows):
    figure.clear()
    for ax, indices, title in zip(
        figure.subplots(2, 2, sharex=True).flat,
        ((1,), (2, 3), (4,), (5, 6)),
        ("Axial", "Shear", "Torsion", "Bending"),
    ):
        for i in indices:
            ax.plot(rows[:, 0], rows[:, i], ".-", label="up" if i in (2, 5) else "side")
        if len(indices) > 1:
            ax.legend(fontsize=8)
        ax.set_title(title)
    figure.supxlabel("Path distance")


def balance(frames, field, origin, normal, about, reaction, applied, basis=np.eye(3)):
    """Sum cut and external actions on the negative side (including plane)."""
    n = unit(normal)
    origin, about = xyz(origin), xyz(about)
    for time, mesh in frames:
        cut = section(mesh, field, origin, n, about, basis)
        if cut["unsupported"] or not cut["area"]:
            raise ValueError(
                f"Incomplete section at time {time}, excluded IDs {cut['unsupported']}"
            )
        inside = (mesh.points - origin) @ n <= 0
        row = {"time": time, "area": cut["area"]}
        total = np.zeros(6)
        for label, key in (("cut", None), ("reaction", reaction), ("applied", applied)):
            if key is None:
                action = np.r_[cut["force"], cut["moment"]]
            else:
                f = np.asarray(mesh.point_data[key], float)
                if f.shape != mesh.points.shape or not np.isfinite(f[inside]).all():
                    raise ValueError(f"Expected finite world nodal forces in {key}")
                action = np.r_[
                    f[inside].sum(0),
                    np.cross(mesh.points[inside] - about, f[inside]).sum(0),
                ]
            total += action
            row.update(zip((label + "_" + k for k in _COMPONENTS), action))
        row.update(zip(("residual_" + k for k in _COMPONENTS), total))
        yield row


_COMPONENTS = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")


def export(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
