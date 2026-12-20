"""Surface-supported quantities and admissibility checks for three grids."""

from __future__ import annotations

import base64
import io
from dataclasses import asdict, dataclass

import numpy as np

import meshioplusplus as mio

from .results_display import field_values
from .studies import ConvergenceEstimate, mesh_convergence_estimate


@dataclass(frozen=True)
class Support:
    """A plane through origin, or a cylindrical wall about the given axis."""

    origin: tuple
    axis: tuple
    tolerance: float = 1e-8
    radius: float = 0.0

    def distances(self, points):
        axis = np.asarray(self.axis, float)
        origin = np.asarray(self.origin, float)
        if (
            axis.shape != (3,)
            or origin.shape != (3,)
            or not np.isfinite([axis, origin]).all()
            or not np.linalg.norm(axis)
        ):
            raise ValueError("Supply XYZ coordinates and a nonzero axis")
        if (
            not np.isfinite([self.tolerance, self.radius]).all()
            or min(self.tolerance, self.radius) < 0
        ):
            raise ValueError("Radius and distance tolerance must be nonnegative")
        axis = axis / np.linalg.norm(axis)
        delta = points - origin
        axial = delta @ axis
        if not self.radius:
            return np.abs(axial)
        return np.abs(
            np.linalg.norm(delta - axial[:, None] * axis, axis=1) - self.radius
        )


def surface_average(mesh, support, field, component=None):
    """Integrate a linear nodal field over matching exterior triangles and split quads."""
    surface = mio.extract_surface(mesh) if any(b.dim == 3 for b in mesh.cells) else mesh
    association, values = field_values(surface, field, component)
    if association != "point":
        raise ValueError("Choose a nodal quantity")
    points = np.zeros((len(surface.points), 3))
    points[:, : surface.points.shape[1]] = surface.points
    on = support.distances(points) <= support.tolerance
    area = integral = 0.0
    for block in surface.cells:
        if block.dim != 2:
            continue
        if block.type not in ("triangle", "quad"):
            raise ValueError("Use linear triangles or quads for surface integration")
        ids = np.asarray(block.data, int)
        ids = ids[on[ids].all(axis=1)]
        if not len(ids):
            continue
        if block.type == "quad":
            ids = np.vstack((ids[:, [0, 1, 2]], ids[:, [0, 2, 3]]))
        a, b, c = points[ids].transpose(1, 0, 2)
        weights = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
        if not np.isfinite(values[ids]).all():
            raise ValueError("Nonfinite field on the selected support")
        area += float(weights.sum())
        integral += float(weights @ values[ids].mean(axis=1))
    return area, integral / area if area else None


def track(cases, support, field, component=None, reference_area=None):
    """Cases are (document, h, elapsed seconds, peak MiB) in any order."""
    if len(cases) != 3 or len({doc.doc_id for doc, *_ in cases}) != 3:
        raise ValueError("Choose three distinct documents")
    rows = []
    for doc, h, elapsed, peak in sorted(cases, key=lambda case: case[1], reverse=True):
        if (
            not np.isfinite(h)
            or h <= 0
            or any(
                v is not None and (not np.isfinite(v) or v < 0) for v in (elapsed, peak)
            )
        ):
            raise ValueError("Use positive h and nonnegative costs")
        mesh = doc.mesh
        dim = max((b.dim for b in mesh.cells), default=0)
        area, value = surface_average(mesh, support, field, component)
        rows.append(
            dict(
                document=doc.name,
                h=h,
                elements=sum(len(b) for b in mesh.cells if b.dim == dim),
                seconds=elapsed,
                peak_MiB=peak,
                area=area,
                value=value,
            )
        )
    if reference_area is None:
        reference_area = rows[0]["area"]
    if not np.isfinite(reference_area) or reference_area <= 0:
        raise ValueError("No reference area. Check the support on the coarsest grid.")
    for row in rows:
        row["lost_area"] = max(0.0, reference_area - row["area"])
        row["coverage"] = row["area"] / reference_area
    return rows


def diagnose(sizes, values, tolerance=0.0):
    """Absolute per-run solver errors can add when differencing two grids."""
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("Solver uncertainty must be finite and nonnegative")
    if (
        len(sizes) != 3
        or len(values) != 3
        or not np.isfinite(sizes).all()
        or min(sizes) <= 0
    ):
        raise ValueError("Supply three positive mesh sizes and three responses")
    order = np.argsort(sizes)[::-1]
    sizes = [float(sizes[i]) for i in order]
    values = [None if values[i] is None else float(values[i]) for i in order]
    if any(v is not None and not np.isfinite(v) for v in values):
        raise ValueError("Use finite responses")
    ratios = [sizes[i] / sizes[i + 1] for i in range(2)]
    unequal = not bool(np.isclose(*ratios, rtol=1e-6, atol=0.0))
    if None in values:
        est = ConvergenceEstimate(
            False, "Missing support on a grid. Estimate withheld.", False
        )
    else:
        try:
            est = mesh_convergence_estimate(sizes, values)
        except (OverflowError, ZeroDivisionError, ValueError):
            est = ConvergenceEstimate(
                False,
                "Refinement ratios are ill-conditioned. Estimate withheld.",
                False,
            )
        if est.valid and min(abs(v) for v in np.diff(values)) <= 2 * tolerance:
            est = ConvergenceEstimate(
                False,
                "Changes are within the solver tolerance floor. Estimate withheld.",
                est.monotonic,
            )
    data = dict(
        sizes=sizes,
        values=values,
        ratios=ratios,
        refinement="unequal" if unequal else "uniform",
        solver_tolerance=tolerance,
        **asdict(est),
    )
    return est, data


def draw(figure, data):
    ax = figure.subplots()
    ax.plot(data["sizes"], data["values"], "o-", color="#146694")
    if data["solver_tolerance"]:
        for h, v in zip(data["sizes"], data["values"]):
            if v is not None:
                ax.errorbar(
                    h,
                    v,
                    yerr=data["solver_tolerance"],
                    fmt="none",
                    color="#be571c",
                    capsize=4,
                )
    if data["valid"]:
        ax.axhline(
            data["richardson_extrapolated"],
            ls="--",
            color="#188361",
            label="Extrapolated",
        )
        ax.legend()
    ax.set(
        xlabel="Characteristic size h",
        ylabel=data.get("quantity", "Response"),
        title="Grid convergence",
    )
    ax.grid(alpha=0.22)
    return ax


def chart_png(data):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(5.6, 2.7), layout="constrained")
    draw(fig, data)
    stream = io.BytesIO()
    fig.savefig(stream, format="png", dpi=100)
    return base64.b64encode(stream.getvalue()).decode("ascii")
