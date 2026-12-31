"""Open3D bridge (roadmap 4.3): a surface, a point set or a tetrahedral mesh.

A surface becomes an ``open3d.t.geometry.TriangleMesh`` and a point set an
``open3d.t.geometry.PointCloud``: the tensor classes hold named attributes of any
dtype and take a numpy buffer as it is, where the legacy ``open3d.geometry``
classes copy into their own vectors and hold a colour and a normal only
(``.to_legacy()`` gives those). Tetrahedra have a legacy class alone.

The payloads come from :mod:`._interop`, which import nothing.
"""

from __future__ import annotations

import numpy as np

from ._interop import (
    REGION_PREFIX,
    InteropError,
    _copy_note,
    _emit,
    _importable,
    _prepare_data_array,
    _region_payload,
    _regions_from_masks,
    _require,
    _to_triangles_payload,
)

KINDS = ("auto", "triangles", "points", "tetra")

#: Attribute names Open3D itself reads, so no data array may take them unasked.
_GEOMETRY = ("positions", "indices")


def has_open3d() -> bool:
    """Whether Open3D is installed (``pip install meshioplusplus[open3d]``)."""
    return _importable("open3d")


def _named_attributes(data):
    """``(name, array)`` for every array, plus the ones Open3D reads by name.

    ``normals`` is a three-column float array called ``normals`` in any case, and
    ``colors`` the first array with a colour's name (never a guess from its
    values), three columns of it.
    """
    from ._viewer import _COLOR_NAME_RE

    out = dict(data)
    for name, values in data.items():
        if values.ndim != 2:
            continue
        if name.lower() == "normals" and values.shape[1] == 3:
            out.setdefault("normals", values)
        elif _COLOR_NAME_RE.search(name) and values.shape[1] in (3, 4):
            out.setdefault("colors", values[:, :3])
    return out


def _to_points_payload(mesh, zero_copy_only=False):
    """``(positions, data, masks, notes)`` of a mesh's points."""
    notes, shared = [], {}
    points = np.asarray(mesh.points)
    if points.ndim == 1:
        points = points.reshape(-1, 1)
    n, dim = points.shape
    if (
        dim != 3
        or points.dtype not in (np.float32, np.float64)
        or not points.flags["C_CONTIGUOUS"]
    ):
        _copy_note(
            "to_open3d",
            "points",
            f"points are {dim}D {points.dtype} and Open3D needs 3 float columns",
            notes,
            shared,
            zero_copy_only,
        )
        filled = np.zeros((n, 3), dtype=np.float64)
        filled[:, : min(dim, 3)] = points[:, : min(dim, 3)]
        points = filled
    data = {}
    for name in sorted(mesh.point_data):
        got = _prepare_data_array(
            "to_open3d",
            f"point_data:{name}",
            mesh.point_data[name],
            notes,
            shared,
            zero_copy_only,
        )
        if got is not None:
            data[name] = got
    if mesh.cell_data and any(cell.type != "vertex" for cell in mesh.cells):
        notes.append("cells and cell_data were dropped: a point cloud has none")
    masks, _ = _region_payload(mesh, n, np.empty(0, dtype=np.int64), notes)
    return points, data, {k: v for k, v in masks.items() if k[0] == "point"}, notes


def _to_tetra_payload(mesh):
    """``(points, tetrahedra, notes)``: volume cells split where they are not one."""
    from ._convert_cells import _LINEAR_BASE, convert_cells

    notes = []
    volume = [cell for cell in mesh.cells if cell.dim == 3]
    if not volume:
        raise ValueError("meshio++: to_open3d: the mesh has no volume cells")
    if len(volume) != len(mesh.cells):
        notes.append("cells other than volume cells were dropped")
    if any(cell.type in _LINEAR_BASE for cell in volume):
        notes.append("higher-order volume cells were linearized")
        mesh = convert_cells(mesh, "linearize")
    if any(cell.dim == 3 and cell.type != "tetra" for cell in mesh.cells):
        notes.append("volume cells were split into tetrahedra")
        mesh = convert_cells(mesh, "simplexify")
    if mesh.point_data or mesh.cell_data or mesh.regions:
        notes.append("data and regions were dropped: a TetraMesh holds none")
    tetra = np.concatenate(
        [np.asarray(c.data) for c in mesh.cells if c.type == "tetra"]
    )
    points = np.zeros((len(mesh.points), 3), dtype=np.float64)
    raw = np.asarray(mesh.points)
    points[:, : raw.shape[1]] = raw
    return points, tetra, notes


def to_open3d(mesh, kind: str = "auto", zero_copy_only: bool = False):
    """Convert a mesh to an Open3D geometry, sharing buffers.

    Parameters
    ----------
    mesh :
        the mesh to convert (unmodified).
    kind :
        ``"triangles"`` gives an ``open3d.t.geometry.TriangleMesh`` of the
        surface, reached as :func:`~meshioplusplus.to_trimesh` reaches its own;
        ``"points"`` an ``open3d.t.geometry.PointCloud`` of the points;
        ``"tetra"`` an ``open3d.geometry.TetraMesh``, which holds coordinates and
        cells only. ``"auto"`` is ``"points"`` for a mesh with no cell of
        dimension 2 or 3, else ``"triangles"``.
    zero_copy_only :
        when true, raise instead of copying an array. A ``TetraMesh`` always
        copies.

    Returns
    -------
    open3d.t.geometry.TriangleMesh, open3d.t.geometry.PointCloud or open3d.geometry.TetraMesh
        with every data array as an attribute of its name and every point and
        cell region as a ``region:<name>`` mask. An array called ``normals``, and
        the first with a colour's name, are Open3D's ``normals`` and ``colors``
        too.

    Raises
    ------
    ImportError
        when Open3D is not installed.
    InteropError
        under ``zero_copy_only`` when an array would be copied.
    ValueError
        for an unknown ``kind``, or a mesh with none of what it asks for.
    """
    if kind not in KINDS:
        raise ValueError(
            f"meshio++: to_open3d: unknown kind '{kind}' (expected one of {', '.join(KINDS)})"
        )
    o3d = _require("open3d", "open3d", "to_open3d")
    if kind == "auto":
        solid = any(cell.dim >= 2 for cell in mesh.cells)
        kind = "triangles" if solid else "points"

    if kind == "tetra":
        if zero_copy_only:
            raise InteropError(
                "meshio++: to_open3d: open3d.geometry.TetraMesh copies its arrays"
            )
        points, tetra, notes = _to_tetra_payload(mesh)
        _emit("to_open3d", notes)
        return o3d.geometry.TetraMesh(
            o3d.utility.Vector3dVector(points),
            o3d.utility.Vector4iVector(tetra.astype(np.int32)),
        )

    def tensor(values):
        # Shares the buffer, and holds a reference to it for as long as it lives.
        return o3d.core.Tensor.from_numpy(np.ascontiguousarray(values))

    def fill(target, data, masks, notes):
        for name, values in _named_attributes(data).items():
            if name in _GEOMETRY:
                notes.append(f"'{name}' was dropped: Open3D keeps the name for itself")
                continue
            target[name] = tensor(values)
        for name, mask in masks.items():
            target[REGION_PREFIX + name] = tensor(mask)

    if kind == "points":
        points, data, masks, notes = _to_points_payload(mesh, zero_copy_only)
        out = o3d.t.geometry.PointCloud(tensor(points))
        fill(out.point, data, {name: m for (_, name), m in masks.items()}, notes)
        _emit("to_open3d", notes)
        return out

    payload = _to_triangles_payload(mesh, zero_copy_only, "to_open3d", "Open3D")
    out = o3d.t.geometry.TriangleMesh(tensor(payload.vertices), tensor(payload.faces))
    notes = list(payload.notes)
    masks = payload.region_masks
    fill(
        out.vertex,
        payload.vertex_data,
        {name: m for (kind_, name), m in masks.items() if kind_ == "point"},
        notes,
    )
    fill(
        out.triangle,
        payload.face_data,
        {name: m for (kind_, name), m in masks.items() if kind_ == "cell"},
        notes,
    )
    _emit("to_open3d", notes)
    return out


def _attributes(items):
    """The attributes of an Open3D tensor map as numpy, without the repeated ones."""
    arrays = {str(k): v.cpu().numpy() for k, v in items if str(k) not in _GEOMETRY}
    for extra in ("normals", "colors"):
        # to_open3d gives an array Open3D's own name beside the mesh's.
        if extra in arrays and any(
            name != extra and np.shares_memory(arrays[extra], values)
            for name, values in arrays.items()
        ):
            del arrays[extra]
    return arrays


def from_open3d(geometry):
    """Convert an Open3D geometry to a mesh.

    Takes a ``TriangleMesh``, ``PointCloud`` or ``LineSet`` of either API and a
    ``TetraMesh``. Attributes become point and cell data, and ``region:<name>``
    masks become regions again (without their ``dim`` and ``tag``, which Open3D
    has no place for).

    Raises
    ------
    ImportError
        when Open3D is not installed.
    TypeError
        for any other object.
    """
    o3d = _require("open3d", "open3d", "from_open3d")

    from ._mesh import Mesh

    legacy, tensors = o3d.geometry, o3d.t.geometry
    if isinstance(geometry, legacy.TetraMesh):
        points = np.array(geometry.vertices, dtype=np.float64)
        tetra = np.array(geometry.tetras, dtype=np.int64)
        return Mesh(points, [("tetra", tetra)])
    float64 = o3d.core.float64
    if isinstance(geometry, legacy.TriangleMesh):
        geometry = tensors.TriangleMesh.from_legacy(geometry, vertex_dtype=float64)
    elif isinstance(geometry, legacy.PointCloud):
        geometry = tensors.PointCloud.from_legacy(geometry, dtype=float64)
    elif isinstance(geometry, legacy.LineSet):
        geometry = tensors.LineSet.from_legacy(geometry, float_dtype=float64)

    if isinstance(geometry, tensors.PointCloud):
        points, cells, celltype = geometry.point, None, None
    elif isinstance(geometry, tensors.TriangleMesh):
        points, cells, celltype = geometry.vertex, geometry.triangle, "triangle"
    elif isinstance(geometry, tensors.LineSet):
        points, cells, celltype = geometry.point, geometry.line, "line"
    else:
        raise TypeError(
            "meshio++: from_open3d takes a TriangleMesh, PointCloud, LineSet or "
            f"TetraMesh, not {type(geometry).__name__}"
        )

    notes: list = []
    point_data = _attributes(points.items())
    regions = _regions_from_masks(point_data, "point", {}, notes)
    blocks, cell_data = [], {}
    if cells is not None and "indices" in cells:
        flat = _attributes(cells.items())
        regions += _regions_from_masks(flat, "cell", {}, notes)
        indices = np.ascontiguousarray(cells["indices"].cpu().numpy(), dtype=np.int64)
        blocks = [(celltype, indices)]
        cell_data = {name: [values] for name, values in flat.items()}
    coordinates = (
        points["positions"].cpu().numpy() if "positions" in points else np.empty((0, 3))
    )
    return Mesh(
        coordinates, blocks, point_data=point_data, cell_data=cell_data, regions=regions
    )
