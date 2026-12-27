"""meshio++ ``Mesh`` to ``vtkUnstructuredGrid``, copying only what must change.

Python never loops over cells here. Points, point data and the connectivity of
a single-block mesh are handed to VTK *without a copy* (``numpy_to_vtk`` with
``deep=False`` keeps a reference to the numpy owner on the VTK array), so the
cost of showing a mesh read by the core is the VTK upload, not Python. Copies
are made only where the layouts differ:

* 2-D points are padded to 3 components;
* several cell blocks are concatenated into one connectivity array, and the
  offsets and cell types are built with numpy;
* higher-order Lagrange types are permuted into VTK's node order with the same
  table the VTU writer uses (``meshio_to_vtk_order``);
* cell data is concatenated block by block, in block-major (global) order.

Polyhedra are not passed to VTK as ``VTK_POLYHEDRON``: a mesh holding them is
drawn by its boundary (``kind="surface"``), as the browser viewer does.
"""

from __future__ import annotations

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from vtkmodules.vtkCommonCore import vtkIdTypeArray, vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkUnstructuredGrid

import meshioplusplus as mio
from meshioplusplus._skin import _CELL_FACES
from meshioplusplus._ragged import csr_of
from meshioplusplus._vtk_common import meshio_to_vtk_order, meshio_to_vtk_type

_ID = (
    np.dtype(np.int64)
    if vtkIdTypeArray().GetDataTypeSize() == 8
    else np.dtype(np.int32)
)

#: Data name used for the global (block-major) index of the source cell.
PARENT_CELL = "surface:parent_cell"


def _has_polyhedra(mesh) -> bool:
    return any(b.type.startswith("polyhedron") for b in mesh.cells)


def isolated_mesh(mesh, cells):
    """Crop before surface extraction so even interior cells have visible faces."""
    from .layers import _extract_cells_submesh

    sizes = [len(block) for block in mesh.cells]
    data = dict(mesh.cell_data)
    data[PARENT_CELL] = np.split(
        np.arange(sum(sizes), dtype=np.int64), np.cumsum(sizes)[:-1]
    )
    tagged = mio.Mesh(
        mesh.points, mesh.cells, point_data=dict(mesh.point_data), cell_data=data
    )
    return _extract_cells_submesh(tagged, np.asarray(cells, dtype=np.int64))


def _polyhedral_surface(mesh):
    """``extract_surface`` for a mesh holding polyhedra, which the library's
    does not take: the faces used by one volume cell only, as triangle, quad
    and polygon blocks over the points they use, with ``surface:parent_cell``."""
    faces, parents, seen = [], [], {}
    base = 0
    for block in mesh.cells:
        if block.type.startswith("polyhedron"):
            cells = block.data
        elif block.type in _CELL_FACES:
            table = _CELL_FACES[block.type]
            cells = (
                [np.asarray(row)[list(ids[:n])] for _, n, ids in table]
                for row in block.data
            )
        else:
            cells = None
        if cells is not None:
            for i, cell in enumerate(cells):
                for face in cell:
                    face = np.asarray(face, dtype=np.int64)
                    key = tuple(sorted(face.tolist()))
                    seen[key] = seen.get(key, 0) + 1
                    faces.append(face)
                    parents.append(base + i)
        base += len(block.data)
    boundary = [i for i, f in enumerate(faces) if seen[tuple(sorted(f.tolist()))] == 1]
    used = np.unique(np.concatenate([faces[i] for i in boundary]))
    renumber = np.full(len(mesh.points), -1, dtype=np.int64)
    renumber[used] = np.arange(len(used))
    blocks, owners = [], []
    for size in sorted({len(faces[i]) for i in boundary}):
        rows = [i for i in boundary if len(faces[i]) == size]
        kind = {3: "triangle", 4: "quad"}.get(size, "polygon")
        blocks.append((kind, renumber[np.stack([faces[i] for i in rows])]))
        owners.append(np.array([parents[i] for i in rows], dtype=np.int64))
    return mio.Mesh(
        np.asarray(mesh.points)[used],
        blocks,
        point_data={k: np.asarray(v)[used] for k, v in mesh.point_data.items()},
        cell_data={PARENT_CELL: owners},
    )


def surface_of(mesh):
    """The boundary of ``mesh`` with its cell data carried through
    ``surface:parent_cell`` (``extract_surface`` itself drops cell data)."""
    if not mesh.cells or max(b.dim for b in mesh.cells) < 3:
        return mesh
    if _has_polyhedra(mesh):
        surf = _polyhedral_surface(mesh)
    else:
        surf = mio.extract_surface(mesh, record_parent_ids=True)
    parent = np.concatenate([np.asarray(d) for d in surf.cell_data[PARENT_CELL]])
    for key, blocks in mesh.cell_data.items():
        flat = np.concatenate([np.asarray(b) for b in blocks])
        values = flat[parent]
        sizes = [len(b) for b in surf.cells]
        surf.cell_data[key] = np.split(values, np.cumsum(sizes)[:-1])
    return surf


def _points(mesh):
    pts = np.asarray(mesh.points)
    if pts.ndim != 2 or pts.shape[1] > 3:
        raise ValueError(f"points must have shape (n, 2) or (n, 3), got {pts.shape}")
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]), dtype=pts.dtype)])
    if pts.dtype not in (np.float32, np.float64):
        pts = pts.astype(np.float64)
    pts = np.ascontiguousarray(pts)
    vtk_points = vtkPoints()
    vtk_points.SetData(numpy_to_vtk(pts, deep=False))
    return vtk_points


def _block_rows(block):
    """(connectivity, per-cell sizes) of one block, in VTK node order."""
    csr = csr_of(block.data) if block.type.startswith("polygon") else None
    if csr is not None:
        flat, offsets, _ = csr
        return np.asarray(flat), np.diff(np.asarray(offsets))
    data = np.asarray(block.data)
    if data.ndim != 2:
        rows = [np.asarray(r) for r in block.data]
        return np.concatenate(rows) if rows else np.zeros(0, _ID), np.array(
            [len(r) for r in rows]
        )
    perm = meshio_to_vtk_order(block.type)
    if perm is not None:
        data = data[:, perm]
    return data.reshape(-1), np.full(len(data), data.shape[1])


def _cells(mesh, grid):
    conns, sizes, types = [], [], []
    for block in mesh.cells:
        vtk_type = meshio_to_vtk_type.get(block.type)
        if vtk_type is None:
            raise ValueError(f"cell type {block.type!r} has no VTK equivalent")
        conn, size = _block_rows(block)
        conns.append(conn)
        sizes.append(size)
        types.append(np.full(len(size), vtk_type, dtype=np.uint8))
    if not conns:
        return
    conn = conns[0] if len(conns) == 1 else np.concatenate(conns)
    conn = np.ascontiguousarray(conn, dtype=_ID)  # no copy for one int64 block
    offsets = np.zeros(sum(len(s) for s in sizes) + 1, dtype=_ID)
    np.cumsum(np.concatenate(sizes), out=offsets[1:])
    cell_array = vtkCellArray()
    cell_array.SetData(
        numpy_to_vtkIdTypeArray(offsets, deep=False),
        numpy_to_vtkIdTypeArray(conn, deep=False),
    )
    cell_types = np.concatenate(types)
    grid.SetCells(
        numpy_to_vtk(cell_types, deep=False, array_type=3), cell_array
    )  # 3 == VTK_UNSIGNED_CHAR


def _data_array(name, values):
    values = np.asarray(values)
    if values.dtype == bool:
        values = values.astype(np.uint8)
    if values.dtype.kind not in "iuf" or values.ndim > 2:
        if values.ndim == 3:  # tensors: flatten the trailing axes
            values = values.reshape(len(values), -1)
        else:
            return None
    array = numpy_to_vtk(np.ascontiguousarray(values), deep=False)
    array.SetName(name)
    return array


def mesh_to_vtk(mesh, kind: str = "volume") -> vtkUnstructuredGrid:
    """Build a ``vtkUnstructuredGrid`` for ``mesh``.

    ``kind="surface"`` draws the boundary of a volume mesh, cell data carried
    across; a mesh holding polyhedra is always drawn that way. Arrays VTK
    cannot hold (strings, objects) are skipped.
    """
    if kind not in ("volume", "surface"):
        raise ValueError("kind must be 'volume' or 'surface'")
    if kind == "surface" or _has_polyhedra(mesh):
        mesh = surface_of(mesh)
    grid = vtkUnstructuredGrid()
    grid.SetPoints(_points(mesh))
    _cells(mesh, grid)
    for name, values in mesh.point_data.items():
        array = _data_array(name, values)
        if array is not None:
            grid.GetPointData().AddArray(array)
    for name, blocks in mesh.cell_data.items():
        if len(blocks) != len(mesh.cells):
            continue
        parts = [np.asarray(b) for b in blocks]
        array = _data_array(
            name, parts[0] if len(parts) == 1 else np.concatenate(parts)
        )
        if array is not None:
            grid.GetCellData().AddArray(array)
    return grid
