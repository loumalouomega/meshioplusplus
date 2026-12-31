"""The relation every operation of ``meshioplusplus.__all__`` is held to.

A metamorphic relation compares an operation with itself, so it needs no right answer::

    op(T(mesh)) == T(op(mesh))

for a similarity ``T``: a rotation and a translation (``turn``), a scale by a power of
two (``grow`` and ``shrink``, where the arithmetic is exact, so what differs is a
tolerance with a hidden length in it), or a scale and a translation along the axes
(``place``, for what is defined on an axis-aligned lattice). ``RELATIONS`` holds a
:class:`Rel` per operation, ``COVERED`` the operations another test of
``test_metamorphic_ops.py`` checks, and ``EXEMPT`` the rest, each with its reason.
"""

import functools
import inspect

import numpy as np

import meshioplusplus as mio

# --------------------------------------------------------------------------- #
# Similarities
# --------------------------------------------------------------------------- #


#: Where the six components of a stored symmetric tensor go.
_ORDERS = {
    "m": ((0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)),
    "i": ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)),
}


class Similarity:
    """``p -> s R p + t``, and what it does to other quantities."""

    def __init__(self, scale=1.0, angles=(0.0, 0.0, 0.0), shift=(0.0, 0.0, 0.0)):
        a, b, c = angles
        rx = [[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]]
        ry = [[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]]
        rz = [[np.cos(c), -np.sin(c), 0], [np.sin(c), np.cos(c), 0], [0, 0, 1]]
        self.r = np.array(rz) @ np.array(ry) @ np.array(rx)
        self.s = float(scale)
        self.t = np.array(shift, dtype=float)

    def point(self, p):
        return self.s * np.asarray(p, dtype=float) @ self.r.T + self.t

    def vector(self, v, power=0):
        v = np.asarray(v, dtype=float)
        rows = v if v.shape[-1] == 3 else v.reshape(-1, 3)
        return (self.s**power * rows @ self.r.T).reshape(v.shape)

    def tensor(self, t, power=0):
        t = np.asarray(t, dtype=float)
        full = t.reshape(t.shape[: t.ndim - 1 if t.shape[-1] == 9 else -2] + (3, 3))
        out = self.s**power * np.einsum("ij,...jk,lk->...il", self.r, full, self.r)
        return out.reshape(t.shape)

    def length(self, x, power=1):
        return x * self.s**power

    def data(self, value, kind):
        """``value`` as the similarity turns it. A kind is the power of the length a
        scalar has, or one of

        * ``"p"``, a point; ``("v", k)``, a vector; ``("t", k)``, a row-major tensor;
        * ``("m", k)``, a symmetric tensor as ``xx xy yy xz yz zz`` (Medit's order), and
          ``("i", k)``, as ``xx yy zz xy yz zx``;
        * ``"map"``, a 4x4 matrix that moves points, and ``"frame"``, one whose columns
          are a frame's axes and origin;
        * a list of ``(columns, kind)``, for a row of different things.
        """
        value = np.asarray(value, dtype=float)
        if isinstance(kind, list):
            out, at = [], 0
            for width, part in kind:
                out.append(self.data(value[..., at : at + width], part))
                at += width
            return np.concatenate(out, axis=-1)
        if kind == "p":
            return self.point(value)
        if kind in ("map", "frame"):
            a = (
                value.reshape(value.shape[:-1] + (4, 4))
                if value.shape[-1] == 16
                else value
            )
            out = a.copy()
            if kind == "map":
                m = np.eye(4)
                m[:3, :3], m[:3, 3] = self.s * self.r, self.t
                out = m @ a @ np.linalg.inv(m)
            else:
                out[..., :3, :3] = self.r @ a[..., :3, :3]
                out[..., :3, 3] = self.point(a[..., :3, 3])
            return out.reshape(value.shape)
        if isinstance(kind, tuple):
            name, power = kind
            if name == "v":
                return self.vector(value, power)
            if name == "t":
                return self.tensor(value, power)
            order = _ORDERS[name]
            full = np.zeros(value.shape[:-1] + (3, 3))
            for k, (a, b) in enumerate(order):
                full[..., a, b] = full[..., b, a] = value[..., k]
            full = self.s**power * self.r @ full @ self.r.T
            return np.stack([full[..., a, b] for a, b in order], axis=-1)
        return self.length(value, kind)

    def mesh(self, mesh):
        """A copy of ``mesh`` with its points and its data moved along."""
        kinds = INPUT_KINDS
        out = mesh.copy()
        out.points = self.point(mesh.points)
        for name, value in mesh.point_data.items():
            if np.issubdtype(np.asarray(value).dtype, np.floating):
                out.point_data[name] = self.data(value, kinds.get(name, 0))
        for name, blocks in mesh.cell_data.items():
            if np.issubdtype(np.asarray(blocks[0]).dtype, np.floating):
                out.cell_data[name] = [self.data(b, kinds.get(name, 0)) for b in blocks]
        return out


MOTIONS = {
    "turn": Similarity(angles=(0.7, -1.1, 2.3), shift=(3.0, -2.0, 1.5)),
    "grow": Similarity(scale=1024.0),
    "shrink": Similarity(scale=1.0 / 1024.0),
    "place": Similarity(scale=4.0, shift=(8.0, -16.0, 32.0)),
}
FREE = ("turn", "grow", "shrink")
SCALES = ("grow", "shrink")
AXES = ("grow", "shrink", "place")

# --------------------------------------------------------------------------- #
# Meshes: small, in general position, with one array of every kind
# --------------------------------------------------------------------------- #

INPUT_KINDS = {
    "f": 0,  # a scalar field
    "g": 0,
    "h": 1,  # a size
    "v": ("v", 0),  # a vector field
    "u": ("v", 1),  # a displacement
    "s": ("t", 0),  # a tensor field
    "c": 0,
    "w": ("v", 0),
    "normals": ("v", 0),
}


def _bend(points):
    """A smooth map that leaves no plane, no parallel edges and no ties."""
    x, y, z = np.asarray(points, dtype=float).T
    return np.stack(
        [
            x + 0.06 * np.sin(1.3 * y + 0.4) + 0.05 * z * y,
            y + 0.07 * np.sin(1.1 * z + 0.9) - 0.04 * x * z,
            z + 0.05 * np.sin(1.7 * x + 0.2) + 0.03 * x * y,
        ],
        axis=1,
    )


def _with_data(mesh, regions=True):
    p = np.asarray(mesh.points, dtype=float)
    x, y, z = p.T
    mesh.point_data["f"] = np.sin(1.1 * x) + 0.7 * y * z + 0.2 * z
    mesh.point_data["g"] = 0.3 * x - y + 0.8 * z
    mesh.point_data["h"] = 0.4 + 0.1 * np.cos(x + y)
    mesh.point_data["v"] = np.stack([y - 0.4 * z, -x + 0.3 * z * z, 0.5 * x + y], 1)
    mesh.point_data["u"] = 0.02 * np.stack([np.sin(y), np.cos(z), np.sin(x + z)], 1)
    base = np.stack([x, y, z, y, z, x, z, x, y], 1)
    mesh.point_data["s"] = base + np.tile(np.eye(3).ravel(), (len(p), 1))
    mesh.cell_data["c"], mesh.cell_data["w"], mesh.cell_data["id"] = [], [], []
    total = 0
    for block in mesh.cells:
        m = np.array([p[_corners(c)].mean(0) for c in block.data])  # fmt: skip
        mesh.cell_data["c"].append(m[:, 0] + 0.5 * m[:, 1] ** 2)
        mesh.cell_data["w"].append(np.stack([m[:, 2], m[:, 0], 1 - m[:, 1]], 1))
        mesh.cell_data["id"].append(np.arange(total, total + len(m)) // 5)
        total += len(m)
    if regions:
        mesh.regions = [
            mio.Region("left", "cell", np.arange(total // 2)),
            mio.Region("right", "cell", np.arange(total // 2, total)),
            mio.Region("some", "point", np.arange(0, len(p), 3)),
        ]
    return mesh


def _corners(cell):
    """The points of a cell, one of a polyhedron block as well."""
    if isinstance(cell[0], (list, tuple, np.ndarray)):
        return np.unique(np.concatenate([np.ravel(f) for f in cell]).astype(int))
    return np.asarray(cell, int)


@functools.lru_cache(maxsize=None)
def make(name):
    return _MAKERS[name]()


def _hex(n=3):
    g = mio.grid((n, n, n), spacing=(0.5, 0.45, 0.55))
    return _with_data(mio.Mesh(_bend(g.points), [(b.type, b.data) for b in g.cells]))


def _tet(n=3):
    g = mio.convert_cells(mio.grid((n, n, n), spacing=(0.5, 0.45, 0.55)), "simplexify")
    return _with_data(mio.Mesh(_bend(g.points), [(b.type, b.data) for b in g.cells]))


def _mixed():
    """Tetrahedra, a wedge, hexahedra and a polyhedron, block by block."""
    hexes = mio.grid((4, 1, 1), spacing=(0.5, 0.45, 0.55))
    c = np.asarray(hexes.cells[0].data)
    a, b = c[2], c[3]
    wedges = [
        [a[0], a[1], a[2], a[4], a[5], a[6]],
        [a[0], a[2], a[3], a[4], a[6], a[7]],
    ]
    tets = [
        [b[0], b[1], b[3], b[4]], [b[1], b[2], b[3], b[6]], [b[1], b[4], b[5], b[6]],
        [b[3], b[4], b[6], b[7]], [b[1], b[3], b[4], b[6]],
    ]  # fmt: skip
    q = c[0]
    faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]  # fmt: skip
    poly = [[[int(q[i]) for i in f] for f in faces]]
    return _with_data(
        mio.Mesh(
            _bend(hexes.points),
            [
                ("tetra", np.array(tets)),
                ("wedge", np.array(wedges)),
                ("hexahedron", c[1:2]),
                ("polyhedron8", poly),
            ],
        )
    )


def _shell(subdivisions=2):
    """A closed triangle surface with no symmetry."""
    s = mio.icosa_sphere(1.0, subdivisions)
    p = np.asarray(s.points) * [1.3, 1.0, 0.8]
    return _with_data(mio.Mesh(_bend(p), [("triangle", s.cells[0].data)]))


def _patch(n=6):
    """An open, curved triangle surface."""
    r = mio.rectangle((n, n), (2.0, 1.7), cell_type="triangle")
    p = np.asarray(r.points).copy()
    p[:, 2] = 0.3 * np.sin(1.7 * p[:, 0]) * np.cos(1.1 * p[:, 1])
    return _with_data(mio.Mesh(_bend(p), [("triangle", r.cells[0].data)]))


def _quads(n=5):
    r = mio.rectangle((n, n), (2.0, 1.7))
    p = np.asarray(r.points).copy()
    p[:, 2] = 0.3 * np.sin(1.7 * p[:, 0]) * np.cos(1.1 * p[:, 1])
    return _with_data(mio.Mesh(_bend(p), [("quad", r.cells[0].data)]))


def _flat(n=5):
    """A plane triangle mesh, its interior moved."""
    r = mio.rectangle((n, n), (2.0, 1.7), cell_type="triangle")
    p = np.asarray(r.points).copy()
    inner = (p[:, 0] > 0.01) & (p[:, 0] < 1.99) & (p[:, 1] > 0.01) & (p[:, 1] < 1.69)
    rng = np.random.default_rng(3)
    p[inner, :2] += rng.uniform(-0.07, 0.07, (int(inner.sum()), 2))
    return _with_data(mio.Mesh(p, [("triangle", r.cells[0].data)]))


def _box():
    """A solid with sharp edges: the skin of a box turned out of its axes."""
    b = mio.box_surface((4, 3, 3), (2.0, 1.5, 1.2), cell_type="triangle")
    m = Similarity(angles=(0.3, 0.5, -0.4)).mesh(b)
    # as measured: an exact plane is fitted to rounding, which nothing can be said of
    noise = np.random.default_rng(7).uniform(-3e-4, 3e-4, np.shape(m.points))
    return _with_data(mio.Mesh(m.points + noise, [("triangle", m.cells[0].data)]))


def _tet10():
    m = mio.convert_cells(make("tet"), "elevate")
    return m


def _cloud():
    rng = np.random.default_rng(11)
    d = rng.normal(size=(300, 3))
    p = d / np.linalg.norm(d, axis=1)[:, None] * [1.3, 1.0, 0.8]
    m = mio.Mesh(p, [("vertex", np.arange(len(p))[:, None])])
    n = d / np.linalg.norm(d, axis=1)[:, None] / [1.3, 1.0, 0.8]
    m.point_data["normals"] = n / np.linalg.norm(n, axis=1)[:, None]
    return m


_MAKERS = {
    "hex": _hex,
    "tet": _tet,
    "tet2": lambda: _tet(2),
    "mixed": _mixed,
    "shell": _shell,
    "patch": _patch,
    "quads": _quads,
    "flat": _flat,
    "box": _box,
    "tet10": _tet10,
    "cloud": _cloud,
    "none": lambda: None,
}


class Rel:
    """How an operation is run, and how its result moves.

    ``run(mesh, T)`` calls it on a mesh ``T`` has already moved, with every length,
    point and direction among its arguments taken through ``T``. ``KINDS`` and ``UNITS``
    say what its results measure (default: a pure number); ``skip`` names what is not
    compared, and ``why`` says why a relation is narrower than it could be.
    """

    def __init__(self, run, on="tet", skip=(), motions=FREE, why="", tol=1e-8):
        self.run, self.on, self.skip = run, on, set(skip)
        self.motions, self.why, self.tol = motions, why, tol


#: What a result measures, by the last part of its name, for every operation.
KINDS = {
    **INPUT_KINDS,
    "area": 2,
    "volume": 3,
    "length": 1,
    "centroid": "p",
    "total_area": 2,
    "surface_area": 2,
    "unsigned_volume": 3,
    "signed_volume": 3,
    "volume_before": 3,
    "volume_after": 3,
    "skin_volume": 3,
    "area_before": 2,
    "area_after": 2,
    "slave_area": 2,
    "master_area": 2,
    "overlap_area": 2,
    "component_area": 2,
    "component_diagonal": 1,
    "interface:measure": 2,
    "quality:volume": 3,
    "quality:size": 3,
    "quality:diagonal": 1,
    "quality:min_edge": 1,
    "quality:max_edge": 1,
    "fvm:min_pyramid_height": 1,
    "fit:patch_extent": 1,
    "fit:patch_form_error": 1,
    "fit:patch_max": 1,
    "fit:patch_rms": 1,
    "fit:patch_sigma": 1,
    "fit:patch_tolerance": 1,
    "fit:max": 1,
    "fit:rms": 1,
    "fit:patch_params": [(3, "p"), (3, ("v", 0)), (2, 1), (2, 0)],
    "normals": ("v", 0),
    "normal": ("v", 0),
    "dir": ("v", 0),
    "metric": ("m", -2),
    "origin": "p",
    "spacing": 1,
    "root_size": 1,
    "cell_size": 1,
    "time_step": 2,
    "max_displacement": 1,
    "max_move": 1,
    "max_deviation": 1,
    "max_boundary_deviation": 1,
    "sigma_spatial_used": 1,
    "sdf:distance": 1,
    "deviation:distance": 1,
    "suggested_range": 1,
    "histogram_edges": 1,
    "thickness:distance": 1,
    "shrinkwrap:distance": 1,
    "geodesic:distance": 1,
    "path:distance": 1,
    "skeleton:radius": 1,
    "max_distance": 1,
    "total_length": 1,
    "edge_lengths": 1,
    "tolerance": 1,
    "hmin": 1,
    "hmax": 1,
    "hausd": 1,
    "hausdorff_to_skin": 1,
    "min_size": 1,
    "max_size": 1,
}


def _handles(mesh, T):
    ids = np.arange(0, len(mesh.points), 7)
    base = np.stack([np.sin(ids), np.cos(ids), 0 * ids + 0.3], 1)
    return ids, T.vector(0.03 * base, 1)


def _deform_arap(m, T):
    ids, d = _handles(m, T)
    return mio.deform_arap(
        m, handle_points=ids, handle_positions=m.points[ids] + d, return_report=True
    )


def _deform_rbf(m, T):
    ids, d = _handles(m, T)
    return mio.deform_rbf(m, m.points[ids], d, kernel="tps", return_report=True)


def _deform_cage(m, T):
    cage = T.mesh(mio.icosa_sphere(4.0, 1))
    bent = T.mesh(mio.icosa_sphere(4.0, 1))
    bent.points = T.point(
        np.asarray(mio.icosa_sphere(4.0, 1).points) * [1.1, 0.9, 1.05]
    )
    return mio.deform_cage(m, cage, bent, return_report=True)


def _segmented(m, **options):
    return mio.segment(m, feature_angle=25.0, **options)


def _fitted(m, T):
    return mio.fit_primitives(
        _segmented(m), tolerance=T.length(0.01), relative=False, types=("plane",)
    )


def _rays(m, T):
    a = np.linspace(0, 5, 12)
    d = np.stack([np.cos(a), np.sin(a), 0.2 * a - 0.5], 1)
    return mio.cast_rays(m, T.point(-3 * d + 0.05), T.vector(d), all_hits=True)


def _queries(T, n=20):
    rng = np.random.default_rng(5)
    return T.point(rng.uniform(0.15, 1.1, (n, 3)))


def _steps(m, T):
    out = []
    for k in range(6):
        step = m.copy()
        for name in ("f", "v"):
            step.point_data[name] = m.point_data[name] * (1 + 0.1 * k * k)
        out.append((0.5 * k, step))
    return out


def _outer(m, T):
    """``m`` with its boundary named, as mesh motion wants it."""
    m = m.copy()
    skin = mio.extract_surface(m, record_parent_ids=True)
    m.regions = [mio.Region("wall", "point", np.unique(skin.cells[0].data))]
    return m


def _transform(m, T):
    # T(op(mesh)) with op = "turn by 40 degrees about z": conjugate it by T.
    a = np.eye(4)
    c, s = np.cos(0.7), np.sin(0.7)
    a[:3, :3] = [[c, -s, 0], [s, c, 0], [0, 0, 1]]
    mat = np.eye(4)
    mat[:3, :3], mat[:3, 3] = T.s * T.r, T.t
    return mio.transform(m, matrix=mat @ a @ np.linalg.inv(mat))


_ELEMENTS = [
    {"name": "a", "fit": "plane", "patch": 0},
    {"name": "b", "fit": "plane", "patch": 2},
]

_DISTANCES = ("min", "max", "mean", "rms", "sigma")

#: What the results of an operation measure where ``KINDS`` does not say it.
UNITS = {
    "check_tetrahedra": {"min_volume": 3, "max_volume": 3},
    "check_curved_jacobian": {
        "curved:bound": 3,
        "curved:sampled": 3,
        "min_bound": 3,
        "min_sampled": 3,
    },
    "diagnose": {"quality:volume": 2, "quality:size": 2},
    "repair_ladder": {"quality:volume": 2, "quality:size": 2, "signed_volume": 3},
    "mass_properties": {
        "measure": 3,
        "mass": 3,
        "centre": "p",
        "inertia": ("i", 5),
        "principal_moments": 5,
        "gyration_radii": 1,
    },
    "data_integrate": {"domain_measure_per_component": 3, "total_per_component": 3},
    "diff": {"points": 0},
    "refine_patches": {
        "refine:hausdorff": 1,
        "refine:patch_max": 1,
        "refine:patch_rms": 1,
        "hausdorff_max": 1,
        "hausdorff_rms": 1,
        "energy": 2,
        "initial_energy": 2,
    },
    "decimate": {"max_error_applied": 4},
    "decimate_volume": {"max_error_applied": 4},
    "compute_curvature": {
        "curvature:area": 2,
        "curvature:gaussian": -2,
        "curvature:mean": -1,
        "curvature:principal": -1,
    },
    "find_symmetry_plane": {
        "rms": 1,
        "candidate_rms": 1,
        "tolerance": 1,
        "origin": "p",
    },
    "hausdorff_distance": {
        **{f"{s}{d}": 1 for d in ("a_to_b", "b_to_a") for s in ("", "mean_", "rms_")},
        "distance": 1,
        "worst_point_a": "p",
        "worst_point_b": "p",
    },
    "exaggerate": {"clamp": 1, "radius": 1},
    "deviation": {**dict.fromkeys(_DISTANCES, 1), "percentiles": 1},
    "deviation_regions": {"extreme": 1, "mean": 1},
    "thickness": {
        **dict.fromkeys(_DISTANCES, 1),
        "max_distance": 1,
        "p2": 1,
        "p95": 1,
        "min_point": "p",
    },
    "silhouette": {
        "perimeter": 1,
        "min_height": 1,
        "max_height": 1,
        "silhouette:extent": 1,
        "section:offset": 1,
        "silhouette:normal": ("v", 0),
    },
    "sections": {"section:offset": 1},
    "mortar_interface": {"d": 2, "m": 2, "gap": 1, "max_gap": 1},
    "contact_pairs": {"gap": 1, "closest_point": "p"},
    "tile": {"root_error": 1},
    "fit_curves": {
        "sketch:frames": "frame",
        "frames": "frame",
        "start": 1,
        "end": 1,
        "centre": 1,
        "radius": 1,
        "residual": 1,
        "max_residual": 1,
        "tolerance": 1,
        "sketch:params": [(7, 1), (1, 0), (1, 1), (1, 0)],
    },
    "boundary_layer": {"min_thickness": 1, "max_thickness": 1},
    "gradient": {"f:gradient": ("v", -1)},
    "hessian": {"f:hessian": ("t", -2)},
    "metric_from_hessian": {"hess": ("t", -2)},
    "prepare_metric": {"hess": ("t", -2)},
    "estimate_error": {"error:zz": 0.5, "global_error": 0.5},
    "error_size": {"error:zz": 0.5, "size": 1, "min_size": 1, "max_size": 1},
    "vortex_criteria": {
        "vortex:delta": -6,
        "vortex:enstrophy": -2,
        "vortex:lambda2": -2,
        "vortex:q": -2,
    },
    "tensor_invariants": {"s_deviatoric": ("t", 0)},
    "streamlines": {"IntegrationTime": 1},
    "vector_field_topology": {"vf:eigenvalues_real": -1, "vf:eigenvalues_imag": -1},
    "critical_points": {"cp:eigenvalues": -2},
    "auto_align": {"matrix": "map"},
    "helmholtz_hodge": {
        "field/w:exact": 1,
        "field/w:coexact": 1,
        "w:divergence": -1,
        "w:potential": 1,
        "w:curl": ("v", -1),
        "w:stream": 1,
        "w:coexact": ("v", 0),
        "w:exact": ("v", 0),
        "energy": 2,
        "energy_exact": 2,
        "energy_coexact": 2,
    },
    "dec_operators": {"star0": 2, "star2": -2},
    "sequence_dmd": {"dmd:mode_0_real": -1.5, "dmd:amplitudes": 1.5, "time_step": 0},
    "intrinsic_delaunay": {"1": 2},
    "laplacian_eigenmodes": {
        "laplacian:modes": -1,
        "laplacian:eigenvalues": -2,
        "eigenvalues": -2,
    },
    "spectral_descriptors": {
        "laplacian:modes": -1,
        "laplacian:eigenvalues": -2,
        "spectral:hks": -2,
        "spectral:scales": 2,
        "scales": 2,
    },
    "evaluate_cells": {"gradients/f": ("v", -1)},
    "cast_rays": {"distance": 1, "point": "p"},
    "sample_distance": {"0": 1, "": 1},
    "measure": {"point": "p", "form_error": 1},
    "measure_table": {"point": "p", "form_error": 1},
    "align_datums": {"1": "map"},
    "cut_level_set": {"measure": 3},
    "cut_quadrature": {"quadrature:weight": 3, "sum_weights": 3},
    "delaunay_2d": {"longest_edge": 1},
    "triangulate_polygon_2d": {"0": 1},
    "edge_vectors": {"": [(3, ("v", 1)), (1, 1)]},
    "multiscale_graph": {"features": [(3, ("v", 1)), (1, 1)], "positions": "p"},
    "iga_evaluate": {"derivatives": ("v", 1), "hessians": ("v", 1)},
    "iga_closest_point": {"distances": 1},
    "iga_refine": {"control_points": "p"},
    "iga_sample": {"control_points": "p"},
    "iga_remove_knots": {"control_points": "p"},
    "iga_bezier_extract": {"control_points": "p"},
    "constrain_primitives": {"face_tolerance": 1, "distance": 1},
    "adapt_volume": {"region_volume_change": 3},
    "sequence_statistics": {"v:mean": ("v", 0)},
    "sequence_pod": {
        "pod:mode_0": -1.5,
        "pod:singular_values": 1.5,
        "pod:time_coefficients": 1.5,
        "total_energy": 3,
    },
    "reconstruct_surface": {"max_distance": 1},
    "register_rigid": {"0": "map", "initial_rms": 1, "rms": 1},
    "register_landmarks": {"0": "map", "residuals": 1, "rms": 1},
    "compute_sdf": {
        "sdf:origin": "p",
        "sdf:spacing": 1,
        "sdf:bounds": [(3, "p"), (3, "p")],
    },
    "convert_coordinates": {"coords:cylindrical": [(1, 1), (1, 0), (1, 1)]},
}

RELATIONS = {
    # topology, subdivision and conversion
    "refine": Rel(lambda m, T: mio.refine(m, cells=[0, 7, 30], record_levels=True)),
    "undo_green": Rel(
        lambda m, T: mio.undo_green(
            mio.refine(m, cells=[3], record_hierarchy=True, record_levels=True)
        )
    ),
    "subdivide": Rel(lambda m, T: mio.subdivide(m, record_parent_ids=True)),
    "subdivide_surface": Rel(
        lambda m, T: mio.subdivide_surface(m, return_report=True), on="patch"
    ),
    "convert_cells": Rel(
        lambda m, T: mio.convert_cells(m, "simplexify", record_parent_ids=True),
        on="mixed",
    ),
    "change_basis": Rel(
        lambda m, T: mio.change_basis(m, "bezier", return_report=True), on="tet10"
    ),
    "tessellate": Rel(
        lambda m, T: mio.tessellate(m, levels=2, record_stencil=False), on="tet10"
    ),
    "poly_to_tet": Rel(
        lambda m, T: mio.poly_to_tet(m, record_parent_ids=True, return_report=True),
        on="mixed",
    ),
    "tet_to_poly": Rel(lambda m, T: mio.tet_to_poly(m, return_report=True)),
    "agglomerate": Rel(lambda m, T: mio.agglomerate(m, 6, return_report=True)),
    "extract_surface": Rel(
        lambda m, T: mio.extract_surface(m, record_parent_ids=True), on="mixed"
    ),
    "extract_skin": Rel(lambda m, T: mio.extract_skin(m), on="mixed"),
    "cells_to_sides": Rel(
        lambda m, T: mio.cells_to_sides(
            mio.merge([m, mio.extract_skin(m)], weld=True, atol=T.length(1e-6)),
            return_report=True,
        ),
        on="mixed",
    ),
    "sides_to_cells": Rel(
        lambda m, T: mio.sides_to_cells(
            mio.cells_to_sides(
                mio.merge([m, mio.extract_skin(m)], weld=True, atol=T.length(1e-6))
            ),
            return_report=True,
        ),
        on="mixed",
    ),
    "reorder": Rel(lambda m, T: mio.reorder(m, "rcm", return_permutation=True)),
    "compute_bandwidth": Rel(lambda m, T: mio.compute_bandwidth(m)),
    "partition": Rel(
        lambda m, T: mio.partition(m, 3, record_ids=True),
        motions=AXES,
        why="without a graph partitioner it bisects along the axes",
    ),
    "merge": Rel(lambda m, T: mio.merge([m, m], weld=True, atol=T.length(1e-6))),
    "merge_partitions": Rel(
        lambda m, T: mio.merge_partitions(
            list(mio.partition(m, 3, ghost_layers=1)), return_report=True
        ),
        motions=AXES,
        why="see partition",
    ),
    "split": Rel(lambda m, T: mio.split(m, "type"), on="mixed"),
    "split_interface": Rel(
        lambda m, T: mio.split_interface(
            m,
            mio.find_interface(m, "left", "right", return_report=True)[1]["side_a"],
            return_report=True,
        )
    ),
    "find_interface": Rel(
        lambda m, T: mio.find_interface(m, "left", "right", return_report=True)
    ),
    "region_adjacency": Rel(lambda m, T: mio.region_adjacency(m)),
    "edit_regions": Rel(
        lambda m, T: mio.edit_regions(
            m, [{"op": "union", "inputs": ["left", "right"], "output": "all"}]
        )
    ),
    "select": Rel(
        lambda m, T: mio.select(
            m,
            "ball",
            sphere=(T.point([0.7, 0.7, 0.8]), T.length(0.6)),
            return_report=True,
        )
    ),
    "clean": Rel(
        lambda m, T: mio.clean(
            mio.merge([m, m]), weld=True, atol=T.length(1e-6), return_report=True
        )
    ),
    "check_conformity": Rel(lambda m, T: mio.check_conformity(m, return_report=True)),
    "diff": Rel(lambda m, T: mio.diff(m, mio.data_drop(m, "point", ["f"])), on="mixed"),
    "meshes_equal": Rel(
        lambda m, T: mio.meshes_equal(m, mio.reorder(m), unordered=True)
    ),
    "data_info": Rel(
        lambda m, T: mio.data_info(
            mio.data_manage(m, keep=[("point", "f"), ("cell", "c")])["mesh"]
        )
    ),
    # measures and quality
    "compute_stats": Rel(
        lambda m, T: mio.compute_stats(m),
        on="mixed",
        skip=["bbox_min", "bbox_max", "extent"],
    ),
    "compute_quality": Rel(lambda m, T: mio.compute_quality(m), on="mixed"),
    "attach_quality": Rel(lambda m, T: mio.attach_quality(m), on="mixed"),
    "check_quality": Rel(lambda m, T: mio.check_quality(m), on="mixed"),
    "compute_fvm_quality": Rel(lambda m, T: mio.compute_fvm_quality(m), on="mixed"),
    "attach_fvm_quality": Rel(lambda m, T: mio.attach_fvm_quality(m), on="mixed"),
    "check_tetrahedra": Rel(lambda m, T: mio.check_tetrahedra(m)),
    "check_curved_jacobian": Rel(
        lambda m, T: mio.check_curved_jacobian(m, return_report=True),
        on="tet10",
        skip=["worst_cell"],
    ),
    "diagnose": Rel(lambda m, T: mio.diagnose(m), on="patch"),
    "surface_watertight_check": Rel(
        lambda m, T: mio.surface_watertight_check(m), on="shell"
    ),
    "mass_properties": Rel(
        lambda m, T: mio.mass_properties(m), on="mixed", skip=["principal_axes"]
    ),
    "geometry_descriptors": Rel(
        lambda m, T: mio.geometry_descriptors(m),
        skip=[f"{a}_{b}" for a in ("extent", "centroid") for b in "xyz"],
    ),
    "data_integrate": Rel(lambda m, T: mio.data_integrate(m, ["c"])),
    "data_statistics": Rel(lambda m, T: mio.data_statistics(m, ["f", "g"])),
    "hausdorff_distance": Rel(
        lambda m, T: mio.hausdorff_distance(m, mio.smooth(m, iterations=3)), on="shell"
    ),
    "feature_edges": Rel(
        lambda m, T: mio.feature_edges(m, return_report=True), on="box"
    ),
    "find_intersections": Rel(
        lambda m, T: mio.find_intersections(
            m,
            T.mesh(mio.icosa_sphere(0.9, 1, center=(0.8, 0.1, 0.2))),
            return_report=True,
        ),
        on="shell",
    ),
    "find_symmetry_plane": Rel(
        lambda m, T: mio.find_symmetry_plane(m, tolerance=T.length(0.02)),
        on="box",
        skip=["candidate_rms"],
        tol=1e-3,
    ),
    # surfaces
    "compute_normals": Rel(
        lambda m, T: mio.compute_normals(m, cell_normals=True, return_report=True),
        on="shell",
    ),
    "compute_curvature": Rel(
        lambda m, T: mio.compute_curvature(
            m, record_area=True, record_principal=True, return_report=True
        ),
        on="shell",
    ),
    "flip_normals": Rel(
        lambda m, T: mio.flip_normals(m, return_report=True), on="shell"
    ),
    "fix_cell_orientation": Rel(
        lambda m, T: mio.fix_cell_orientation(m, return_report=True), on="mixed"
    ),
    "smooth": Rel(lambda m, T: mio.smooth(m, return_report=True), on="patch"),
    "denoise_surface": Rel(
        lambda m, T: mio.denoise_surface(m, return_report=True), on="shell"
    ),
    "decimate": Rel(
        lambda m, T: mio.decimate(m, ratio=0.5, return_report=True), on="shell"
    ),
    "remesh": Rel(lambda m, T: mio.remesh(m, 40, return_report=True), on="shell"),
    "adapt_surface": Rel(
        lambda m, T: mio.adapt_surface(
            m,
            hmin=T.length(0.4),
            hmax=T.length(0.8),
            max_iterations=2,
            return_report=True,
        ),
        on="shell",
        motions=SCALES,
        why="halves of a split edge tie, and rounding orders them",
    ),
    "clean_quads": Rel(lambda m, T: mio.clean_quads(m, return_report=True), on="quads"),
    "segment": Rel(lambda m, T: mio.segment(m, return_report=True), on="box"),
    "fit_primitives": Rel(
        lambda m, T: mio.fit_primitives(
            _segmented(m), tolerance=T.length(0.01), relative=False, return_report=True
        ),
        on="box",
    ),
    "refine_patches": Rel(
        lambda m, T: mio.refine_patches(
            _segmented(m), tolerance=T.length(0.01), relative=False, return_report=True
        ),
        on="box",
    ),
    "constrain_primitives": Rel(
        lambda m, T: mio.constrain_primitives(
            _fitted(m, T),
            face_tolerance=T.length(0.05),
            distance_tolerance=T.length(0.05),
            return_report=True,
        ),
        on="box",
    ),
    "align_datums": Rel(
        lambda m, T: mio.align_datums(
            mio.measure(_segmented(m), {"elements": _ELEMENTS})[0], "a", "b"
        ),
        on="box",
        motions=SCALES,
        skip=["measure:table"],
        why="its result lies along the axes, wherever the part was",
    ),
    "auto_align": Rel(
        lambda m, T: mio.auto_align(m, return_report=True),
        on="box",
        motions=SCALES,
        why="a box looks the same from four sides",
    ),
    "recognize_holes": Rel(
        lambda m, T: mio.recognize_holes(
            _fitted(m, T), tolerance=T.length(0.01), return_report=True
        ),
        on="box",
    ),
    "measure": Rel(
        lambda m, T: mio.measure(
            _segmented(m),
            {
                "elements": _ELEMENTS,
                "dimensions": [{"name": "ab", "type": "angle", "between": ["a", "b"]}],
            },
        ),
        on="box",
        skip=["measure:table"],
        motions=AXES,
        why="its fits have a tolerance that is a share of the bounding box",
    ),
    "measure_table": Rel(
        lambda m, T: mio.measure_table(
            mio.measure(_segmented(m), {"elements": _ELEMENTS})[0]
        ),
        on="box",
        motions=AXES,
        why="see measure",
    ),
    "fit_cad": Rel(
        lambda m, T: mio.fit_cad(m, backend="native", return_report=True),
        on="box",
        motions=AXES,
        why="its tolerance and mesh size are shares of the bounding box",
    ),
    "fit_cad_iterate": Rel(
        lambda m, T: mio.fit_cad_iterate(
            m, backend="native", max_rounds=1, return_report=True
        ),
        on="box",
        motions=AXES,
        why="its tolerance and mesh size are shares of the bounding box",
    ),
    "face_support": Rel(
        lambda m, T: mio.face_support(
            mio.fit_cad(m, backend="native"),
            m,
            tolerance=T.length(0.01),
            return_report=True,
        ),
        on="box",
        motions=AXES,
        why="its tolerance and mesh size are shares of the bounding box",
    ),
    "parameterize": Rel(
        lambda m, T: mio.parameterize(m, return_report=True), on="patch"
    ),
    "fill_holes": Rel(
        lambda m, T: mio.fill_holes(m, max_hole_size=0.0, return_report=True),
        on="patch",
    ),
    "repair": Rel(lambda m, T: mio.repair(m, return_report=True), on="shell"),
    "repair_ladder": Rel(
        lambda m, T: mio.repair_ladder(m, return_report=True), on="shell"
    ),
    "stitch": Rel(
        lambda m, T: mio.stitch(mio.merge([m, _moved(m, T, 5.0)]), return_report=True),
        on="patch",
    ),
    "split_non_manifold": Rel(
        lambda m, T: mio.split_non_manifold(m, return_report=True), on="shell"
    ),
    "remove_degenerate_faces": Rel(
        lambda m, T: mio.remove_degenerate_faces(
            m, needle_ratio=0.8, cap_angle=95.0, return_report=True
        ),
        on="shell",
    ),
    "remove_islands": Rel(
        lambda m, T: mio.remove_islands(
            mio.merge([m, T.mesh(mio.icosa_sphere(0.05, 1, center=(3, 0, 0)))]),
            min_diagonal=0.1,
            return_report=True,
        ),
        on="shell",
        skip=["component_diagonal"],
    ),
    "resolve_self_intersections": Rel(
        lambda m, T: mio.resolve_self_intersections(m, return_report=True), on="shell"
    ),
    "offset_surface": Rel(
        lambda m, T: mio.offset_surface(m, T.length(0.05), return_report=True),
        on="shell",
    ),
    "thicken": Rel(
        lambda m, T: mio.thicken(m, T.length(0.05), return_report=True), on="patch"
    ),
    "hollow": Rel(
        lambda m, T: mio.hollow(m, T.length(0.05), return_report=True), on="shell"
    ),
    "thickness": Rel(
        lambda m, T: mio.thickness(m, max_distance=T.length(4.0), return_report=True),
        on="shell",
    ),
    "extract_skeleton": Rel(
        lambda m, T: mio.extract_skeleton(m, return_report=True), on="shell"
    ),
    "shrinkwrap": Rel(
        lambda m, T: mio.shrinkwrap(
            m,
            T.mesh(mio.icosa_sphere(1.5, 2)),
            record_distance=True,
            return_report=True,
        ),
        on="shell",
    ),
    "deviation": Rel(
        lambda m, T: mio.deviation(
            m, T.mesh(mio.icosa_sphere(1.0, 2)), return_report=True
        ),
        on="shell",
        skip=["suggested_range"],
    ),
    "deviation_regions": Rel(
        lambda m, T: mio.deviation_regions(
            mio.deviation(m, T.mesh(mio.icosa_sphere(1.0, 2))),
            T.length(0.1),
            return_report=True,
        ),
        on="shell",
        skip=["bounds"],
    ),
    "exaggerate": Rel(
        lambda m, T: mio.exaggerate(
            mio.deviation(m, T.mesh(mio.icosa_sphere(1.0, 2))),
            clamp=T.length(0.2),
            smooth_fraction=0.0,
            return_report=True,
        ),
        on="shell",
    ),
    "mesh_boolean": Rel(
        lambda m, T: mio.mesh_boolean(
            m,
            T.mesh(mio.icosa_sphere(0.9, 1, center=(0.8, 0.1, 0.2))),
            return_report=True,
        ),
        on="shell",
    ),
    "tetrahedralize": Rel(
        lambda m, T: mio.tetrahedralize(m, backend="native", return_report=True),
        on="box",
        motions=SCALES,
        why="it fills with a lattice along the axes",
    ),
    "mesh_domain": Rel(
        lambda m, T: mio.mesh_domain(m, hsiz=T.length(0.5), return_report=True),
        on="flat",
    ),
    "silhouette": Rel(
        lambda m, T: mio.silhouette(m, T.vector([0, 0, 1.0]), return_report=True),
        on="shell",
        skip=[
            "points",
            "min_height",
            "max_height",
            "section:offset",
            "silhouette:extent",
        ],
    ),
    "mortar_interface": Rel(
        lambda m, T: mio.mortar_interface(
            m, mio.flip_normals(mio.subdivide_surface(m)), sparse=False
        ),
        on="patch",
        skip=["num_quadrature"],
    ),
    "contact_pairs": Rel(
        lambda m, T: mio.contact_pairs(
            m, "some", "right", master_mesh=_moved(m, T, 0.05), tolerance=T.length(3.0)
        ),
        on="patch",
    ),
    "match_periodic_nodes": Rel(
        lambda m, T: mio.match_periodic_nodes(
            _with_copy(m, T),
            "some",
            "copy",
            translate=T.vector([5.0, 0, 0], 1),
            atol=T.length(1e-6),
            return_report=True,
        ),
        on="patch",
    ),
    "tile": Rel(
        lambda m, T: _tiled(m, T),
        on="shell",
        motions=SCALES,
        skip=["num_bytes"],
        why="its octree is along the axes",
    ),
    "bake_texture": Rel(
        lambda m, T: mio.bake_texture(
            mio.parameterize(m), "f", size=(32, 32), return_report=True
        ),
        on="patch",
    ),
    "colorize": Rel(lambda m, T: mio.colorize(m, "f", return_report=True)),
    # cuts and extrusions
    "clip": Rel(
        lambda m, T: mio.clip(
            m,
            T.point([0.1, 0.0, 0.1]),
            T.vector([1, 0.3, 0.2]),
            cap=False,
            return_report=True,
        ),
        on="shell",
    ),
    "crop": Rel(
        lambda m, T: mio.crop(
            m,
            plane=(T.point([0.7, 0.7, 0.8]), T.vector([1, 0.3, 0.2])),
            record_ids=True,
        )
    ),
    "slice": Rel(
        lambda m, T: mio.slice(
            m, T.point([0.7, 0.7, 0.8]), T.vector([1, 0.3, 0.2]), record_parent_ids=True
        )
    ),
    "sections": Rel(
        lambda m, T: mio.sections(
            m,
            T.vector([0, 0, 1.0]),
            T.length(np.array([-0.31, 0.02, 0.27])) + T.t @ T.vector([0, 0, 1.0]),
        ),
        on="shell",
        skip=["section:offset"],
    ),
    "fit_curves": Rel(
        lambda m, T: mio.fit_curves(
            mio.slice(m, T.point([0, 0, 0.1]), T.vector([0, 0, 1.0]), chain=True),
            normal=T.vector([0, 0, 1.0]),
            tolerance=T.length(0.005),
            return_report=True,
        ),
        on="shell",
        motions=SCALES,
        why="its frame has the origin's projection for its own",
    ),
    "isosurface": Rel(lambda m, T: mio.isosurface(m, "f", [0.9, 1.3])),
    "discretize_levelset": Rel(
        lambda m, T: mio.discretize_levelset(m, "g", return_report=True)
    ),
    "cut_level_set": Rel(
        lambda m, T: mio.cut_level_set(m, level_sets=["g"], return_report=True)
    ),
    "cut_quadrature": Rel(
        lambda m, T: mio.cut_quadrature(m, level_sets=["g"], return_report=True)
    ),
    "extrude": Rel(
        lambda m, T: mio.extrude(
            m, T.vector([0.1, 0.2, 1.0], 1), num_layers=2, return_report=True
        ),
        on="flat",
    ),
    "revolve": Rel(
        lambda m, T: mio.revolve(
            m,
            axis=T.vector([0, 1.0, 0]),
            axis_point=T.point([-1.0, 0, 0]),
            num_layers=8,
            return_report=True,
        ),
        on="flat",
    ),
    "sweep_path": Rel(
        lambda m, T: mio.sweep_path(
            m,
            T.mesh(mio.helix(5.0, 2.0, 0.5, 12)),
            up=T.vector([0, 0, 1.0]),
            in_place=True,
            return_report=True,
        ),
        on="flat",
    ),
    "loft": Rel(
        lambda m, T: mio.loft(
            [m, _moved(m, T, 1.0), _moved(m, T, 2.2)], return_report=True
        ),
        on="flat",
    ),
    "mirror": Rel(
        lambda m, T: mio.mirror(
            m, T.point([-1.0, 0, 0]), T.vector([1.0, 0.2, 0]), return_report=True
        )
    ),
    "transform": Rel(_transform),
    "boundary_layer": Rel(
        lambda m, T: mio.boundary_layer(m, T.length(0.02), return_report=True),
        on="shell",
    ),
    "sweep_hex": Rel(
        lambda m, T: mio.sweep_hex(_can(T), return_report=True), on="none"
    ),
    "pillow_hex": Rel(
        lambda m, T: mio.pillow_hex(m, iterations=0, return_report=True), on="hex"
    ),
    # volume improvement
    "optimize_volume": Rel(
        lambda m, T: mio.optimize_volume(m, max_iterations=2, return_report=True)
    ),
    "decimate_volume": Rel(
        lambda m, T: mio.decimate_volume(m, ratio=0.7, return_report=True),
        motions=SCALES,
        why="collapsing an inner point onto the skin costs zero but for rounding, which orders those edges",
    ),
    "adapt_volume": Rel(
        lambda m, T: mio.adapt_volume(
            m,
            hmin=T.length(0.3),
            hmax=T.length(0.7),
            hausd=T.length(0.01),
            max_iterations=2,
            smooth=False,
            return_report=True,
        )
    ),
    "adapt": Rel(lambda m, T: mio.adapt(m, hsiz=T.length(0.5), return_report=True)),
    "untangle": Rel(lambda m, T: mio.untangle(m, return_report=True), on="hex"),
    "untangle_curved": Rel(
        lambda m, T: mio.untangle_curved(m, return_report=True), on="tet10"
    ),
    "morph": Rel(
        lambda m, T: mio.morph(m, m.point_data["u"], return_report=True), on="tet"
    ),
    "move": Rel(
        lambda m, T: mio.move(
            _outer(m, T), m.point_data["u"], "wall", return_report=True
        )
    ),
    "deform_arap": Rel(_deform_arap, on="shell"),
    "deform_rbf": Rel(_deform_rbf),
    "deform_cage": Rel(_deform_cage),
    "deform_ffd": Rel(
        lambda m, T: mio.deform_ffd(
            m,
            (3, 3, 3),
            T.vector(0.05 * np.sin(np.arange(81.0)).reshape(27, 3), 1),
            return_report=True,
        ),
        motions=AXES,
        why="its control lattice is the bounding box, along the axes",
    ),
    "sobolev_deform": Rel(
        lambda m, T: mio.sobolev_deform(m, "u", T.length(0.3), return_report=True),
        on="shell",
    ),
    # fields
    "gradient": Rel(lambda m, T: mio.gradient(m, "f", return_report=True)),
    "hessian": Rel(lambda m, T: mio.hessian(m, "f", return_report=True)),
    "metric_from_hessian": Rel(
        lambda m, T: mio.metric_from_hessian(
            mio.hessian(m, "f", location="point", output="hess"),
            "hess",
            hmin=T.length(1e-3),
            hmax=T.length(1.0),
        )
    ),
    "prepare_metric": Rel(
        lambda m, T: mio.prepare_metric(
            _with_metric(m, T),
            "metric",
            hmin=T.length(0.01),
            hmax=T.length(1.0),
            return_report=True,
        ),
        on="tet",
    ),
    "error_metric": Rel(lambda m, T: mio.error_metric(m, "f", 200, return_report=True)),
    "estimate_error": Rel(lambda m, T: mio.estimate_error(m, "f", return_report=True)),
    "error_size": Rel(
        lambda m, T: mio.error_size(
            mio.estimate_error(m, "f"),
            target_error=T.length(0.05, 0.5),
            return_report=True,
        )
    ),
    "vortex_criteria": Rel(
        lambda m, T: mio.vortex_criteria(m, "v", return_report=True)
    ),
    "tensor_invariants": Rel(lambda m, T: mio.tensor_invariants(m, keys=["s"])),
    "streamlines": Rel(
        lambda m, T: mio.streamlines(
            m,
            "v",
            seed_points=_queries(T),
            step=T.length(0.02),
            max_length=0.5,
            return_report=True,
        ),
        motions=AXES,
        why="its lengths are shares of the bounding box",
    ),
    "critical_points": Rel(
        lambda m, T: mio.critical_points(_swirl(m, T), "bowl", return_report=True)
    ),
    "vector_field_topology": Rel(
        lambda m, T: mio.vector_field_topology(
            _swirl(m, T), "swirl", return_report=True
        ),
        motions=SCALES,
        why="its lengths are shares of the bounding box, and rounding decides the last step",
    ),
    "helmholtz_hodge": Rel(
        lambda m, T: mio.helmholtz_hodge(m, "w", location="cell", return_report=True),
        on="shell",
        skip=["w:harmonic", "energy_harmonic"],
    ),
    "mesh_operator": Rel(
        lambda m, T: mio.mesh_operator(m, sparse=False, return_report=True), on="shell"
    ),
    "dec_operators": Rel(lambda m, T: mio.dec_operators(m, sparse=False), on="shell"),
    "intrinsic_delaunay": Rel(
        lambda m, T: mio.intrinsic_delaunay(m, sparse=False, return_report=True),
        on="shell",
    ),
    "laplacian_eigenmodes": Rel(
        lambda m, T: mio.laplacian_eigenmodes(m, 6, return_report=True), on="shell"
    ),
    "spectral_descriptors": Rel(
        lambda m, T: mio.spectral_descriptors(
            m, num_modes=8, num_scales=4, return_report=True
        ),
        on="shell",
    ),
    "geodesic_distance": Rel(
        lambda m, T: mio.geodesic_distance(m, sources=[0, 9], return_report=True),
        on="shell",
    ),
    "geodesic_voronoi": Rel(
        lambda m, T: mio.geodesic_voronoi(m, sources=[0, 9, 40], return_report=True),
        on="shell",
    ),
    "shortest_path": Rel(
        lambda m, T: mio.shortest_path(m, source=0, target=50, return_report=True),
        on="shell",
    ),
    "smooth_field": Rel(
        lambda m, T: mio.smooth_field(m, "f", T.length(0.3), return_report=True),
        on="shell",
    ),
    "interpolate": Rel(
        lambda m, T: mio.interpolate(
            m,
            _moved(T.mesh(make("tet2")), T, 0.05),
            "barycentric",
            on_conflict="overwrite",
        )
    ),
    "conservative_interpolate": Rel(
        lambda m, T: mio.conservative_interpolate(
            m,
            _moved(T.mesh(make("tet2")), T, 0.05),
            arrays=["c"],
            on_conflict="overwrite",
        )
    ),
    "transfer_operator": Rel(
        lambda m, T: (
            mio.transfer_operator(
                T.mesh(make("tet2")), m, sparse=False, return_report=True
            )
            if False
            else mio.transfer_operator(
                m, _shrunk(m, T), sparse=False, return_report=True
            )
        )
    ),
    "locate_points": Rel(lambda m, T: mio.locate_points(m, _queries(T))),
    "evaluate_cells": Rel(
        lambda m, T: mio.evaluate_cells(
            m,
            [0, 5],
            [[0.2, 0.3, 0.1], [0.25, 0.25, 0.25]],
            fields=["f"],
            derivatives=True,
        )
    ),
    "cast_rays": Rel(_rays, on="shell"),
    "sample_distance": Rel(
        lambda m, T: mio.sample_distance(m, _queries(T)), on="shell"
    ),
    "distance_to_surface": Rel(
        lambda m, T: mio.distance_to_surface(
            T.mesh(make("tet2")), m, record_inside=True, return_report=True
        ),
        on="shell",
    ),
    "cell_data_to_point_data": Rel(
        lambda m, T: mio.cell_data_to_point_data(m, weighted=True)
    ),
    "point_data_to_cell_data": Rel(lambda m, T: mio.point_data_to_cell_data(m)),
    "points_to_ip": Rel(
        lambda m, T: mio.points_to_ip(m, arrays=["f", "v"], return_report=True)
    ),
    "ip_to_points": Rel(
        lambda m, T: mio.ip_to_points(
            mio.points_to_ip(m, arrays=["f", "v"]), return_report=True
        )
    ),
    "ip_to_cells": Rel(
        lambda m, T: mio.ip_to_cells(mio.points_to_ip(m), return_report=True)
    ),
    "data_calc": Rel(lambda m, T: mio.data_calc(m, "2 * f + g", output="k")),
    "data_condition": Rel(
        lambda m, T: mio.data_condition(m, keys=["f"], mode="normalize")
    ),
    "data_drop": Rel(lambda m, T: mio.data_drop(m, "point", ["f"])),
    "data_keep": Rel(lambda m, T: mio.data_keep(m, "point", ["f"])),
    "data_manage": Rel(lambda m, T: mio.data_manage(m, drop=[("point", "f")])),
    "data_rename": Rel(lambda m, T: mio.data_rename(m, "point", "f", "f2")),
    "blend_steps": Rel(
        lambda m, T: mio.blend_steps(m, _moved(m, T, 1.0), 0.25, blend_points=True)
    ),
    "sequence_statistics": Rel(
        lambda m, T: _on_disk(
            mio.sequence_statistics, m, T, arrays=["f", "v"], stats=("mean",)
        )
    ),
    "sequence_derivative": Rel(
        lambda m, T: _on_disk(mio.sequence_derivative, m, T, array="f")
    ),
    "sequence_pod": Rel(
        lambda m, T: mio.sequence_pod(
            _steps(m, T), "f", num_modes=1, return_report=True
        )
    ),
    "sequence_dmd": Rel(
        lambda m, T: mio.sequence_dmd(_steps(m, T), "f", return_report=True)
    ),
    # point clouds
    "convex_hull": Rel(
        lambda m, T: mio.convex_hull(m.points, return_report=True),
        on="cloud",
        skip=["data"],
    ),
    "delaunay_3d": Rel(
        lambda m, T: mio.delaunay_3d(m.points, return_report=True), on="cloud"
    ),
    "delaunay_2d": Rel(
        lambda m, T: mio.delaunay_2d(np.asarray(m.points)[:, :2], return_report=True),
        on="flat",
        motions=SCALES,
        why="it reads the first two coordinates",
        skip=["points"],
    ),
    "estimate_normals": Rel(
        lambda m, T: mio.estimate_normals(
            m.points, record_variation=True, return_report=True
        ),
        on="cloud",
    ),
    "filter_points": Rel(
        lambda m, T: mio.filter_points(
            m, statistical_k=8, min_distance=T.length(0.1), return_report=True
        ),
        on="cloud",
    ),
    "subsample_points": Rel(
        lambda m, T: mio.subsample_points(m, 100, record_ids=True), on="cloud"
    ),
    "reconstruct_surface": Rel(
        lambda m, T: mio.reconstruct_surface(
            m, cell_size=T.length(0.23), return_report=True
        ),
        on="cloud",
        motions=AXES,
        why="it samples a lattice along the axes",
        skip=["num_lattice_points", "num_undefined"],
    ),
    "proximity_graph": Rel(
        lambda m, T: mio.proximity_graph(m, radius=T.length(0.3)), on="cloud"
    ),
    "register_rigid": Rel(
        lambda m, T: mio.register_rigid(m, T.mesh(mio.icosa_sphere(1.0, 2))), on="shell"
    ),
    "register_landmarks": Rel(
        lambda m, T: mio.register_landmarks(m.points[:9], m.points[20:29]), on="cloud"
    ),
    # lattices
    "voxelize": Rel(
        lambda m, T: mio.voxelize(
            m, resolution=(8, 7, 6), fill="inside", return_report=True
        ),
        on="shell",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "octree": Rel(
        lambda m, T: mio.octree(m, max_level=3, return_report=True),
        on="shell",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "octree_mesh": Rel(
        lambda m, T: mio.octree_mesh(
            m, max_size=T.length(0.8), min_size=T.length(0.8), return_report=True
        ),
        on="shell",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "compute_sdf": Rel(
        lambda m, T: mio.compute_sdf(
            m, resolution=(8, 7, 6), record_inside=True, return_report=True
        ),
        on="shell",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "remesh_volume": Rel(
        lambda m, T: mio.remesh_volume(m, cell_size=T.length(0.4), return_report=True),
        on="shell",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "wrap": Rel(
        lambda m, T: mio.wrap(m, cell_size=0.08, return_report=True),
        on="shell",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "sample_grid": Rel(
        lambda m, T: _sampled(m, T), motions=AXES, why="a lattice along the axes"
    ),
    "convert_coordinates": Rel(
        lambda m, T: mio.convert_coordinates(
            m,
            "cylindrical",
            axis=T.vector([0, 0, 1.0]),
            origin=T.point([-1, 0, 0]),
            reference=T.vector([1.0, 0, 0]),
            return_report=True,
        ),
    ),
    # graphs, samples and small helpers
    "adjacency": Rel(lambda m, T: mio.adjacency(m)),
    "edge_index": Rel(lambda m, T: mio.edge_index(m)),
    "edge_vectors": Rel(lambda m, T: mio.edge_vectors(m.points, mio.edge_index(m))),
    "feature_matrix": Rel(
        lambda m, T: mio.feature_matrix(m, fields=["f"], coords=False)
    ),
    "bistride_hierarchy": Rel(
        lambda m, T: mio.bistride_hierarchy(mio.edge_index(m), m.points)
    ),
    "multiscale_graph": Rel(
        lambda m, T: [
            {
                "edges": level.edge_index,
                "positions": level.points,
                "features": level.edge_features,
                "weights": level.prolongation and level.prolongation[2],
            }
            for level in mio.multiscale_graph(m, num_levels=2).levels
        ]
    ),
    "partition_labels": Rel(
        lambda m, T: mio.partition_labels(m, 3), motions=AXES, why="see partition"
    ),
    "select_points": Rel(lambda m, T: mio.select_points(m, 50), on="cloud"),
    "triangulate_polygon_2d": Rel(
        lambda m, T: mio.triangulate_polygon_2d(
            T.length(
                np.array([[0.0, 0.0], [2.0, 0.1], [2.2, 1.4], [0.9, 0.8], [0.1, 1.7]])
            ),
            target_size=T.length(0.4),
        ),
        on="none",
        motions=SCALES,
        why="a polygon of the plane",
    ),
    "to_grid": Rel(
        lambda m, T: mio.to_grid(_lattice(T)),
        on="none",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "from_grid": Rel(
        lambda m, T: mio.from_grid(mio.to_grid(_lattice(T))),
        on="none",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "interpolate_grid": Rel(
        lambda m, T: mio.interpolate_grid(_values(), _spec(T), _queries(T)),
        on="none",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "resample_grid": Rel(
        lambda m, T: mio.resample_grid(_values(), _spec(T), _spec(T, 7)),
        on="none",
        motions=AXES,
        why="a lattice along the axes",
    ),
    "scatter_grid": Rel(
        lambda m, T: mio.scatter_grid(
            mio.sample_grid(m, _spec(T), fields=["f"]),
            T.mesh(make("tet2")),
            on_conflict="overwrite",
        ),
        motions=AXES,
        why="a lattice along the axes",
    ),
    "render_image": Rel(
        lambda m, T: mio.render_image(m, 96, 72, color_by="f"),
        on="shell",
        motions=AXES,
        why="the camera looks along fixed directions",
    ),
    "render_text": Rel(
        lambda m, T: mio.render_text(m, 40, 20, color_by="f"),
        on="shell",
        motions=AXES,
        why="the camera looks along fixed directions",
    ),
    "apply_operations": Rel(
        lambda m, T: mio.apply_operations(m, [{"Op": "ExtractSurface"}])
    ),
    # isogeometric models
    "iga_evaluate": Rel(
        lambda m, T: mio.iga_evaluate(
            _nurbs(T), [[0.2, 0.3], [0.7, 0.9]], derivatives=1
        ),
        on="none",
    ),
    "iga_closest_point": Rel(
        lambda m, T: mio.iga_closest_point(_nurbs(T), _queries(T)), on="none"
    ),
    "iga_refine": Rel(lambda m, T: mio.iga_refine(_nurbs(T), 2, elevate=1), on="none"),
    "iga_sample": Rel(lambda m, T: mio.iga_sample(_nurbs(T), 4), on="none"),
    "iga_remove_knots": Rel(
        lambda m, T: mio.iga_remove_knots(
            mio.iga_refine(_nurbs(T), 2), 0, [0.5], tolerance=T.length(1e-6)
        ),
        on="none",
    ),
    "iga_bezier_extract": Rel(
        lambda m, T: mio.iga_bezier_extract(_nurbs(T, 1)), on="none"
    ),
}

#: The parametric shapes: made with their lengths and centre taken through ``T``.
SHAPES = """annulus ball box box_points box_surface capsule circle cone cube_sphere cylinder
disk fichera geo_sphere grid helix honeycomb icosa_sphere line lshape moebius ngon
octa_sphere pipe plate_with_hole platonic rectangle reference_triangle solid_torus
sphere_points spherical_shell tetra_sphere torus tube uv_sphere""".split()

_LENGTHS = {
    "radius", "inner_radius", "outer_radius", "major_radius", "minor_radius", "height",
    "width", "pitch", "edge", "size", "spacing",
}  # fmt: skip


def _shape(name):
    make_it = getattr(mio, name)
    parameters = inspect.signature(make_it).parameters

    def run(_, T):
        options = {"dims": (2, 3, 2)} if name == "grid" else {}
        for key, parameter in parameters.items():
            if key in _LENGTHS:
                value = np.asarray(parameter.default, dtype=float) * T.s
                options[key] = tuple(value) if value.ndim else float(value)
            elif key in ("center", "origin", "start", "end"):
                options[key] = tuple(T.point(parameter.default))
        return make_it(**options)

    return Rel(run, on="none", motions=AXES, why="it is made along the axes")


RELATIONS.update((name, _shape(name)) for name in SHAPES)

#: Why the rest of the public names is held to no relation here.
EXEMPT = {
    "arrow_view": "a handoff to another library, by reference",
    "convert_units": "it changes the unit itself; tests/python/test_units.py",
    "mesh_cad_surface": "it reads a CAD model, whose geometry no mesh transform moves",
    "project_to_cad": "it reads a CAD model, whose geometry no mesh transform moves",
    "profile_solid": "it needs OpenCASCADE and takes a sketch, not a mesh",
    "profile_features_from_text": "it parses text",
    "power_spectrum": "it takes an array and a lattice; wavenumbers are its axis",
    "reference_cells": "a table of constants",
    "remesh_quads": "its backends (QuadriFlow, Instant Meshes) are optional and seeded",
    "screenshot": "the optional viewer draws it",
    "snapshot": "render_image or render_text, written to a file",
    "view": "interactive",
    "tui": "interactive",
    "mesh_widget": "interactive",
    "run_pipeline": "it runs the operations on files",
    "run_sequence_pipeline": "it runs the operations on files",
    "resample_sequence": "blend_steps on files",
    "sequence_entries": "it lists files",
    "read_sequence": "it reads files",
    "expand_grid": "it takes an array only",
    "squeeze_grid": "it takes an array only",
    "progress_context": "it reports progress",
    "register_format": "the format registry",
    "deregister_format": "the format registry",
    "formats": "the format registry",
    "detect": "it reads a file's first bytes",
    "sniff_format": "it reads a file's first bytes",
    "provenance_to_prov": "metadata",
    "write_ro_crate": "metadata",
    "field_unit": "metadata",
    "set_field_unit": "metadata",
    "mesh_crs": "metadata",
    "set_mesh_crs": "metadata",
    "complex_pairs": "it pairs names of arrays",
}
#: The same for whole families, by the start of the name.
EXEMPT_PREFIXES = {
    "has_": "a probe of what is installed",
    "to_": "a handoff to another library, by value",
    "from_": "a handoff from another library, by value",
    "read": "input and output; tests/python/test_conformance.py",
    "write": "input and output; tests/python/test_conformance.py",
}
EXEMPT_SUFFIXES = {
    "_backends": "a probe of what is installed",
    "_providers": "a probe of what is installed",
    "_names": "a probe of what is installed",
    "_has_cutcells": "a probe of what is installed",
    "_to_xarray": "a handoff to another library, by value",
}


def _moved(m, T, height):
    out = m.copy()
    out.points = np.asarray(m.points) + T.vector([0, 0, height], 1)
    return out


def _shrunk(m, T):
    out = m.copy()
    c = np.asarray(m.points).mean(0)
    out.points = c + 0.9 * (np.asarray(m.points) - c)
    return out


def _with_copy(m, T):
    out = mio.merge([m, _moved_by(m, T, [5.0, 0, 0])], source_tag=False)
    n = len(m.points)
    ids = np.arange(0, n, 3)
    out.regions = [
        mio.Region("some", "point", ids),
        mio.Region("copy", "point", ids + n),
    ]
    return out


def _moved_by(m, T, d):
    out = m.copy()
    out.points = np.asarray(m.points) + T.vector(d, 1)
    return out


def _swirl(m, T):
    """A linear field with one zero inside the mesh."""
    out = m.copy()
    p = (np.asarray(m.points) - T.t) @ T.r / T.s
    d = p - [0.72, 0.66, 0.81]
    a = np.array([[-0.4, -1.0, 0.1], [1.1, -0.3, 0.2], [0.0, 0.1, 0.9]])
    out.point_data["swirl"] = T.vector(d @ a.T)
    out.point_data["bowl"] = np.einsum("ij,ij,j->i", d, d, [1.0, 1.4, 0.6])
    return out


def _with_metric(m, T):
    return mio.metric_from_hessian(
        mio.hessian(m, "f", location="point", output="hess"),
        "hess",
        hmin=T.length(1e-3),
        hmax=T.length(1.0),
    )


def _sampled(m, T):
    return mio.from_grid(mio.sample_grid(m, _spec(T), fields=["f"]))


def _can(T):
    skin = mio.extrude(make("flat"), (0, 0, 1.0), num_layers=3)
    skin = mio.extract_surface(skin)
    p = np.asarray(skin.points)
    tri = next(i for i, b in enumerate(skin.cells) if b.type == "triangle")
    start = sum(len(b.data) for b in skin.cells[:tri])
    z = p[np.asarray(skin.cells[tri].data)][:, :, 2]
    skin.regions = [
        mio.Region("source", "cell", start + np.flatnonzero(z.max(1) < 1e-9)),
        mio.Region("target", "cell", start + np.flatnonzero(z.min(1) > 1 - 1e-9)),
    ]
    return T.mesh(skin)


def _tiled(m, T):
    import tempfile

    with tempfile.TemporaryDirectory() as folder:
        return mio.tile(m, folder + "/t", max_triangles=100)


def _on_disk(run, m, T, **options):
    import tempfile

    with tempfile.TemporaryDirectory() as folder:
        mio.write_sequence(folder + "/s.pvd", _steps(m, T))
        out = run(folder + "/s.pvd", **options)
        return out if isinstance(out, mio.Mesh) else list(out)


def _spec(T, n=5):
    size = T.length(0.8 / (n - 1))
    return mio.GridSpec(T.point([0.1, 0.1, 0.1]), np.full(3, size), np.full(3, n))


def _values():
    return np.sin(np.arange(216.0)).reshape(6, 6, 6)


def _lattice(T):
    out = mio.grid((3, 4, 2), origin=tuple(T.point([0, 0, 0])), spacing=(T.s,) * 3)
    out.point_data["f"] = np.sin(np.arange(float(len(out.points))))
    return out


def _nurbs(T, degree=2):
    """A quarter annulus (or a bilinear strip) whose control points leave the plane."""
    q = np.sqrt(0.5)
    points = [
        [1, 0, 0], [1, 1, 0.2], [0, 1, 0], [2, 0, 0.3], [2, 2, 0], [0, 2, 0.1],
    ]  # fmt: skip
    u = [0, 0, 0, 1, 1, 1] if degree == 2 else [0, 0, 0.5, 1, 1]
    return {
        "patches": [
            {
                "degrees": [degree, 1],
                "knots": [u, [0, 0, 1, 1]],
                "control_points": T.point(points),
                "weights": np.array([1.0, q, 1.0, 1.0, q, 1.0]),
            }
        ]
    }
