"""Typed field calculator and engineering reductions (18.6.3).

Nothing here imports Qt or VTK. Evaluates components, magnitudes, tensor
invariants, principal stresses, von Mises equivalent stress, coordinate
transforms, arithmetic expressions with unit compatibility checking, division-
by-zero diagnostics, time envelopes, and region reductions (extrema, reaction
sums, moments, flux balance).
"""

from __future__ import annotations

import ast
import operator
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from .layers import _region_cell_indices

# Unit dimensionality vector: (L, M, T, Theta)
_UNIT_DIMS: dict[str, tuple[int, int, int, int]] = {
    "": (0, 0, 0, 0),
    "1": (0, 0, 0, 0),
    "m": (1, 0, 0, 0),
    "mm": (1, 0, 0, 0),
    "cm": (1, 0, 0, 0),
    "s": (0, 0, 1, 0),
    "kg": (0, 1, 0, 0),
    "K": (0, 0, 0, 1),
    "C": (0, 0, 0, 1),
    "N": (1, 1, -2, 0),
    "kN": (1, 1, -2, 0),
    "Pa": (-1, 1, -2, 0),
    "kPa": (-1, 1, -2, 0),
    "MPa": (-1, 1, -2, 0),
    "GPa": (-1, 1, -2, 0),
    "m/s": (1, 0, -1, 0),
    "N*m": (2, 1, -2, 0),
    "W/m^2": (0, 1, -3, 0),
    "kg/s": (0, 1, -1, 0),
}


def unit_dimension(unit: str) -> Optional[tuple[int, int, int, int]]:
    return _UNIT_DIMS.get(unit.strip())


def _combine_mul_unit(u1: str, u2: str) -> str:
    if not u1 or u1 == "1":
        return u2
    if not u2 or u2 == "1":
        return u1
    return f"{u1}*{u2}"


def _combine_div_unit(u1: str, u2: str) -> str:
    if not u2 or u2 == "1":
        return u1
    if u1 == u2:
        return "1"
    return f"{u1}/{u2}"


def expand_voigt_tensors(
    arr: np.ndarray, *, allow_plane_stress: bool = True
) -> np.ndarray:
    """Convert Voigt 6-component ``[xx, yy, zz, xy, yz, xz]``, ``(n, 9)``,
    ``(n, 3, 3)`` (and optionally 2-D plane-stress ``(n, 3)``) into ``(n, 3, 3)``."""
    a = np.asarray(arr, dtype=float)
    if a.ndim == 3 and a.shape[1:] == (3, 3):
        return a
    if a.ndim == 2 and a.shape[1] == 9:
        return a.reshape(-1, 3, 3)
    if a.ndim == 2 and a.shape[1] == 6:
        n = len(a)
        t = np.zeros((n, 3, 3), dtype=float)
        t[:, 0, 0] = a[:, 0]
        t[:, 1, 1] = a[:, 1]
        t[:, 2, 2] = a[:, 2]
        t[:, 0, 1] = t[:, 1, 0] = a[:, 3]
        t[:, 1, 2] = t[:, 2, 1] = a[:, 4]
        t[:, 0, 2] = t[:, 2, 0] = a[:, 5]
        return t
    if allow_plane_stress and a.ndim == 2 and a.shape[1] == 3:
        n = len(a)
        t = np.zeros((n, 3, 3), dtype=float)
        t[:, 0, 0] = a[:, 0]
        t[:, 1, 1] = a[:, 1]
        t[:, 0, 1] = t[:, 1, 0] = a[:, 2]
        return t
    expected = (
        "(N,3), (N,6), (N,9), or (N,3,3)"
        if allow_plane_stress
        else "(N,6), (N,9), or (N,3,3)"
    )
    raise ValueError(
        f"cannot interpret array of shape {a.shape} as a tensor; expected {expected}"
    )


def _as_3x3_tensors(arr: np.ndarray) -> np.ndarray:
    """Convert Voigt 6-component ``[xx, yy, zz, xy, yz, xz]`` or ``(n, 9)`` or ``(n, 3, 3)`` into ``(n, 3, 3)``."""
    return expand_voigt_tensors(arr, allow_plane_stress=True)


def von_mises_stress(tensor: np.ndarray) -> np.ndarray:
    """Compute von Mises equivalent stress for ``(n, 6)``, ``(n, 9)`` or ``(n, 3, 3)`` tensors."""
    t = _as_3x3_tensors(tensor)
    sxx, syy, szz = t[:, 0, 0], t[:, 1, 1], t[:, 2, 2]
    sxy, syz, sxz = t[:, 0, 1], t[:, 1, 2], t[:, 0, 2]
    val = 0.5 * (
        (sxx - syy) ** 2
        + (syy - szz) ** 2
        + (szz - sxx) ** 2
        + 6.0 * (sxy**2 + syz**2 + sxz**2)
    )
    return np.sqrt(np.maximum(val, 0.0))


def principal_values(tensor: np.ndarray) -> np.ndarray:
    """Sorted principal values ``(n, 3)`` (ascending) of symmetric tensors."""
    t = _as_3x3_tensors(tensor)
    sym = 0.5 * (t + np.swapaxes(t, 1, 2))
    return np.linalg.eigvalsh(sym)


def tensor_invariants(tensor: np.ndarray) -> dict[str, np.ndarray]:
    """Return ``I1`` (trace), ``I2`` and ``I3`` (determinant) of ``(n, 3, 3)`` tensors."""
    t = _as_3x3_tensors(tensor)
    i1 = np.trace(t, axis1=1, axis2=2)
    t2 = np.matmul(t, t)
    i2 = 0.5 * (i1**2 - np.trace(t2, axis1=1, axis2=2))
    i3 = np.linalg.det(t)
    return {"I1": i1, "I2": i2, "I3": i3}


def field_array(mesh, name: str) -> tuple[str, np.ndarray]:
    """Return ``(association, array)`` for ``'point:X'``, ``'cell:X'`` or bare ``'X'``."""
    if ":" in name:
        where, key = name.split(":", 1)
        if where == "point" and key in mesh.point_data:
            return "point", np.asarray(mesh.point_data[key], dtype=float)
        if where == "cell" and key in mesh.cell_data:
            return "cell", np.concatenate(
                [np.asarray(b, dtype=float) for b in mesh.cell_data[key]]
            )
        raise KeyError(f"mesh has no field {name!r}")
    if name in mesh.point_data:
        return "point", np.asarray(mesh.point_data[name], dtype=float)
    if name in mesh.cell_data:
        return "cell", np.concatenate(
            [np.asarray(b, dtype=float) for b in mesh.cell_data[name]]
        )
    raise KeyError(f"mesh has no field {name!r}")


def attach_field(mesh, name: str, values: np.ndarray, association: str = "point"):
    """Return a shallow-copied ``Mesh`` with ``name`` attached as point or cell data."""
    out = mio.Mesh(
        mesh.points,
        mesh.cells,
        point_data=dict(mesh.point_data),
        cell_data=dict(mesh.cell_data),
        cell_sets=dict(getattr(mesh, "cell_sets", {}) or {}),
        field_data=dict(getattr(mesh, "field_data", {}) or {}),
        regions=list(getattr(mesh, "regions", []) or []),
    )
    arr = np.asarray(values, dtype=float)
    if association == "point":
        if len(arr) != len(mesh.points):
            raise ValueError(
                f"expected {len(mesh.points)} point values, got {len(arr)}"
            )
        out.point_data[name] = arr
    elif association == "cell":
        sizes = [len(b) for b in mesh.cells]
        if len(arr) != sum(sizes):
            raise ValueError(f"expected {sum(sizes)} cell values, got {len(arr)}")
        out.cell_data[name] = list(np.split(arr, np.cumsum(sizes)[:-1]))
    else:
        raise ValueError("association must be 'point' or 'cell'")
    return out


@dataclass
class FormulaResult:
    """Output of evaluating a typed field calculator expression."""

    name: str
    expression: str
    association: str
    values: np.ndarray
    unit: str
    division_by_zero_count: int = 0
    warnings: list[str] = field(default_factory=list)


_BINOPS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}


def evaluate_formula(
    mesh,
    expression: str,
    *,
    output_name: str = "derived",
    units: Optional[dict[str, str]] = None,
    association: Optional[str] = None,
) -> FormulaResult:
    """Safely evaluate a typed field expression with unit and div-by-zero checks.

    Supported functions: ``mag(v)``, ``comp(v, i)``, ``von_mises(S)``,
    ``principal_max(S)``, ``principal_min(S)``, ``trace(S)``, ``abs(x)``,
    ``sqrt(x)``. Mixing incompatible units in ``+`` or ``-`` raises
    ``ValueError`` naming the offending terms.
    """
    units = dict(units or {})
    tree = ast.parse(expression, mode="eval")
    warnings: list[str] = []
    div_zero = [0]
    inferred_assoc = [association]

    def _eval(node) -> tuple[Any, str]:
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value), "1"
        if isinstance(node, ast.Name):
            assoc, arr = field_array(mesh, node.id)
            if inferred_assoc[0] is None:
                inferred_assoc[0] = assoc
            elif inferred_assoc[0] != assoc:
                raise ValueError(
                    f"association mismatch at {node.id!r}: expected {inferred_assoc[0]}, got {assoc}"
                )
            u = units.get(node.id, "")
            return arr, u
        if isinstance(node, ast.UnaryOp):
            val, u = _eval(node.operand)
            if isinstance(node.op, ast.USub):
                return -val, u
            if isinstance(node.op, ast.UAdd):
                return +val, u
            raise ValueError(f"unsupported unary operator {type(node.op).__name__}")
        if isinstance(node, ast.BinOp):
            lv, lu = _eval(node.left)
            rv, ru = _eval(node.right)
            if isinstance(node.op, (ast.Add, ast.Sub)):
                if lu and ru and lu != ru:
                    dl, dr = unit_dimension(lu), unit_dimension(ru)
                    if dl != dr or dl is None:
                        term_r = ast.unparse(node.right)
                        raise ValueError(
                            f"incompatible units in addition/subtraction at term {term_r!r}: "
                            f"{lu!r} vs {ru!r}"
                        )
                out_u = lu or ru
                return _BINOPS[type(node.op)](lv, rv), out_u
            if isinstance(node.op, ast.Mult):
                return lv * rv, _combine_mul_unit(lu, ru)
            if isinstance(node.op, ast.Div):
                r_arr = np.asarray(rv, dtype=float)
                zeros = int(np.sum(r_arr == 0.0))
                if zeros > 0:
                    div_zero[0] += zeros
                    warnings.append(f"division by zero at {zeros} location(s)")
                with np.errstate(divide="ignore", invalid="ignore"):
                    res = np.asarray(lv, dtype=float) / r_arr
                return res, _combine_div_unit(lu, ru)
            if isinstance(node.op, ast.Pow):
                return lv**rv, f"({lu})^{rv:g}" if lu and isinstance(rv, float) else ""
            raise ValueError(f"unsupported binary operator {type(node.op).__name__}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            fname = node.func.id
            args = [_eval(a) for a in node.args]
            if fname == "mag":
                a, u = args[0]
                arr = np.asarray(a, dtype=float)
                return (
                    np.abs(arr) if arr.ndim == 1 else np.linalg.norm(arr, axis=1)
                ), u
            if fname == "comp":
                a, u = args[0]
                idx = int(args[1][0])
                return np.asarray(a, dtype=float)[:, idx], u
            if fname == "von_mises":
                a, u = args[0]
                return von_mises_stress(a), u
            if fname == "principal_max":
                a, u = args[0]
                return principal_values(a)[:, -1], u
            if fname == "principal_min":
                a, u = args[0]
                return principal_values(a)[:, 0], u
            if fname == "trace":
                a, u = args[0]
                return tensor_invariants(a)["I1"], u
            if fname == "abs":
                a, u = args[0]
                return np.abs(a), u
            if fname == "sqrt":
                a, u = args[0]
                return np.sqrt(np.maximum(a, 0.0)), (f"sqrt({u})" if u else "")
            raise ValueError(f"unknown calculator function {fname!r}")
        raise ValueError(f"unsupported expression syntax: {ast.dump(node)}")

    values, out_unit = _eval(tree.body)
    arr = np.asarray(values, dtype=float)
    return FormulaResult(
        name=output_name,
        expression=expression,
        association=inferred_assoc[0] or "point",
        values=arr,
        unit=out_unit,
        division_by_zero_count=div_zero[0],
        warnings=warnings,
    )


def time_envelope(meshes: list, field_name: str, *, mode: str = "max") -> np.ndarray:
    """Compute element-wise time envelope (``max``, ``min``, ``abs_max``) across steps."""
    if not meshes:
        raise ValueError("time_envelope requires at least one mesh")
    stacked = np.stack([field_array(m, field_name)[1] for m in meshes], axis=0)
    if mode == "max":
        return stacked.max(axis=0)
    if mode == "min":
        return stacked.min(axis=0)
    if mode == "abs_max":
        return np.abs(stacked).max(axis=0)
    raise ValueError("mode must be 'max', 'min' or 'abs_max'")


def reduce_field(
    mesh,
    field_name: str,
    *,
    region: Optional[str] = None,
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> dict[str, Any]:
    """Engineering reductions: extrema with entity IDs, sums, moments and flux balance."""
    assoc, arr = field_array(mesh, field_name)
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])

    if region is not None:
        cells = _region_cell_indices(mesh, region)
        if assoc == "point":
            used = set()
            offset = 0
            cset = set(int(c) for c in cells)
            for b in mesh.cells:
                data = np.asarray(b.data)
                for li, row in enumerate(data):
                    if (offset + li) in cset:
                        used.update(int(n) for n in row)
                offset += len(b)
            indices = np.array(sorted(used), dtype=np.int64)
        else:
            indices = cells
    else:
        indices = np.arange(len(arr), dtype=np.int64)

    if len(indices) == 0:
        raise ValueError(f"region {region!r} has no {assoc} entities")

    sub = arr[indices]
    mag = sub if sub.ndim == 1 else np.linalg.norm(sub, axis=1)
    min_pos = int(np.argmin(mag))
    max_pos = int(np.argmax(mag))
    result: dict[str, Any] = {
        "field": field_name,
        "association": assoc,
        "region": region or "<all>",
        "count": int(len(indices)),
        "min": float(mag[min_pos]),
        "min_entity": int(indices[min_pos]),
        "max": float(mag[max_pos]),
        "max_entity": int(indices[max_pos]),
        "mean": float(mag.mean()),
        "sum": sub.sum(axis=0).tolist() if sub.ndim > 1 else float(sub.sum()),
    }

    # Reaction moments about origin for 3-vector point fields
    if assoc == "point" and sub.ndim == 2 and sub.shape[1] == 3:
        r = pts[indices] - np.asarray(origin, dtype=float)
        moment = np.cross(r, sub).sum(axis=0)
        result["moment_about_origin"] = moment.tolist()
        result["origin"] = list(origin)

    # Surface flux integral (int v . n dA) for 3-vector fields on 2D facets
    if sub.ndim == 2 and sub.shape[1] == 3:
        flux = 0.0
        area = 0.0
        cset = (
            set(int(c) for c in _region_cell_indices(mesh, region))
            if region is not None
            else None
        )
        offset = 0
        for b in mesh.cells:
            if b.dim == 2:
                data = np.asarray(b.data, dtype=np.int64)
                for li, row in enumerate(data):
                    gid = offset + li
                    if cset is not None and gid not in cset:
                        continue
                    tris = (
                        [(row[0], row[1], row[2])]
                        if len(row) == 3
                        else [
                            (row[0], row[k], row[k + 1]) for k in range(1, len(row) - 1)
                        ]
                    )
                    for a_i, b_i, c_i in tris:
                        n_area = 0.5 * np.cross(
                            pts[b_i] - pts[a_i], pts[c_i] - pts[a_i]
                        )
                        area += float(np.linalg.norm(n_area))
                        if assoc == "point":
                            v_avg = (arr[a_i] + arr[b_i] + arr[c_i]) / 3.0
                        else:
                            v_avg = arr[gid]
                        flux += float(np.dot(v_avg, n_area))
            offset += len(b)
        if area > 0.0:
            result["surface_area"] = area
            result["surface_flux"] = flux
            result["normal_orientation"] = "cell_winding"

    return result
