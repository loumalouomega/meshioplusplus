"""Offline sample gallery (no Qt).

Samples include generated closed-form fields and bundled CalculiX recordings.
They require no solver or network.  A sample states what it should contain (point and cell counts and
the range of its field) independently of the code that builds it, so
:func:`verify` can tell a damaged or edited copy from the original.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import meshioplusplus as mio


@dataclass
class Sample:
    key: str
    title: str
    description: str
    dims: tuple
    size: tuple
    cell_type: str
    field_name: str
    expected_points: int
    expected_cells: int
    expected_range: tuple  # (min, max) of the field (norm for a vector)
    solution: str  # where the recorded output comes from
    dependencies: tuple = ()  # optional packages needed beyond meshio++
    download_bytes: int = 0
    recording: str = ""

    def build(self):
        """A fresh model carrying the recorded field."""
        if self.recording:
            import gzip
            from importlib.resources import files
            from io import BytesIO

            data = files(__package__).joinpath("samples", self.recording).read_bytes()
            return mio.read(
                BytesIO(gzip.decompress(data)), file_format="frd", time_step=0
            )
        mesh = mio.box(dims=self.dims, size=self.size, cell_type=self.cell_type)
        mesh.point_data[self.field_name] = _FIELDS[self.key](mesh.points, self.size)
        return mesh


def _plate_temperature(p, size):
    # steady conduction between a hot face at x = 0 and a cold one at x = L
    return 100.0 * (1.0 - p[:, 0] / size[0])


def _cantilever_displacement(p, size):
    # Euler-Bernoulli tip load P with E I = 1, P = 1: v(x) = -P x^2 (3L - x) / 6 EI
    x, length = p[:, 0], size[0]
    out = np.zeros_like(p)
    out[:, 1] = -(x * x * (3.0 * length - x)) / 6.0
    return out


def _channel_velocity(p, size):
    # plane Poiseuille flow between walls at y = 0 and y = H, peak speed 1.5
    y, h = p[:, 1], size[1]
    out = np.zeros_like(p)
    out[:, 0] = 6.0 * (y / h) * (1.0 - y / h)
    return out


_FIELDS = {
    "plate": _plate_temperature,
    "cantilever": _cantilever_displacement,
    "channel": _channel_velocity,
}

SAMPLES = [
    Sample(
        "plate",
        "Heated plate",
        "Steady conduction through a tetrahedral plate, hot at one end.",
        (8, 8, 1),
        (8.0, 8.0, 1.0),
        "tetra",
        "temperature",
        162,
        384,
        (0.0, 100.0),
        "closed form: linear temperature between the end faces",
    ),
    Sample(
        "cantilever",
        "Tip-loaded cantilever",
        "Hexahedral beam fixed at one end; the recorded displacement is the "
        "Euler-Bernoulli deflection.",
        (12, 2, 2),
        (12.0, 2.0, 2.0),
        "hexahedron",
        "displacement",
        117,
        48,
        (0.0, 12.0**2 * (3 * 12.0 - 12.0) / 6.0),
        "closed form: v(x) = -P x^2 (3L - x) / 6EI with P = 1, EI = 1",
    ),
    Sample(
        "channel",
        "Channel flow",
        "Plane Poiseuille flow in a hexahedral channel.",
        (10, 4, 1),
        (10.0, 2.0, 1.0),
        "hexahedron",
        "velocity",
        110,
        40,
        (0.0, 1.5),
        "closed form: parabolic profile with peak speed 1.5",
    ),
    Sample(
        "ccx_heat",
        "CalculiX heat transfer",
        "Two DC3D8 elements at time 0.5 with nodal temperature and heat flux.",
        (2, 1, 1),
        (2.0, 1.0, 1.0),
        "hexahedron",
        "NDTEMP",
        12,
        2,
        (81.6099, 100.0),
        "CalculiX 2.23 · heat.frd · first increment",
        recording="heat.frd.gz",
    ),
    Sample(
        "ccx_beam",
        "CalculiX cantilever",
        "Static C3D8I cantilever with displacement, stress and strain.",
        (12, 2, 2),
        (6.0, 1.0, 1.0),
        "hexahedron",
        "DISP",
        117,
        48,
        (0.0, 0.7446612522770348),
        "CalculiX 2.23 · cantilever_static.frd · static step",
        recording="cantilever_static.frd.gz",
    ),
]


def by_key(key: str) -> Sample:
    for s in SAMPLES:
        if s.key == key:
            return s
    raise KeyError(f"no sample {key!r}")


def catalogue():
    """One row per sample for a gallery table: key, title, counts, field
    range, dependencies and download size (always offline)."""
    return [
        dict(
            key=s.key,
            title=s.title,
            points=s.expected_points,
            cells=s.expected_cells,
            field=s.field_name,
            range=s.expected_range,
            dependencies=list(s.dependencies),
            download_bytes=s.download_bytes,
            solution=s.solution,
            recording=s.recording,
        )
        for s in SAMPLES
    ]


def missing_dependencies(sample: Sample) -> list:
    """Packages the sample needs that cannot be imported here."""
    import importlib.util

    return [m for m in sample.dependencies if importlib.util.find_spec(m) is None]


def verify(sample: Sample, mesh) -> list:
    """Differences between ``mesh`` and what the sample promises; empty when
    it matches. Checks the counts, the field's presence and its range."""
    problems = []
    if len(mesh.points) != sample.expected_points:
        problems.append(f"{len(mesh.points)} points, expected {sample.expected_points}")
    cells = sum(len(b.data) for b in mesh.cells)
    if cells != sample.expected_cells:
        problems.append(f"{cells} cells, expected {sample.expected_cells}")
    data = (mesh.point_data or {}).get(sample.field_name)
    if data is None:
        problems.append(f"field {sample.field_name!r} is missing")
        return problems
    values = np.asarray(data, float)
    if (
        values.ndim not in (1, 2)
        or len(values) != sample.expected_points
        or not np.isfinite(values).all()
    ):
        problems.append(f"Invalid values for {sample.field_name!r}")
        return problems
    norm = np.linalg.norm(values, axis=1) if values.ndim == 2 else np.abs(values)
    lo, hi = sample.expected_range
    tol = 1e-9 * max(1.0, abs(hi))
    if values.ndim == 1:
        low, high = float(values.min()), float(values.max())
    else:
        low, high = float(norm.min()), float(norm.max())
    if abs(low - lo) > tol or abs(high - hi) > tol:
        problems.append(
            f"field range {low:.6g} to {high:.6g}, expected {lo:.6g} to {hi:.6g}"
        )
    return problems
