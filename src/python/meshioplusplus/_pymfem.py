"""PyMFEM bridge (roadmap 4.16): a mesh and its data as MFEM objects and back.

MFEM builds a mesh from its own file format and prints it the same way, and that
format holds everything the two share: attributes, attribute sets, curved nodes of any
order, NURBS patches and grid functions. So the bridge is our MFEM reader and writer
(:mod:`.mfem`) with a temporary directory between, which keeps one set of node
orderings in the tree.
"""

from __future__ import annotations

import copy
import pathlib
import tempfile
from typing import Any, NamedTuple

import numpy as np

from ._interop import InteropError, _emit, _importable
from ._mesh import Mesh


def has_mfem() -> bool:
    """Whether PyMFEM is installed (``pip install mfem``)."""
    return _importable("mfem.ser")


def _require_mfem(op):
    try:
        import mfem.ser
    except ImportError as e:
        raise ImportError(
            f"meshio++: {op}: PyMFEM is not installed; install it with "
            "`pip install mfem`"
        ) from e
    return mfem.ser


class MfemMesh(NamedTuple):
    """What :func:`to_mfem` gives: the mesh, and what it carried."""

    #: ``mfem.ser.Mesh``.
    mesh: Any
    #: Region name to ``(dimension, attributes)``.
    names: dict = {}
    #: Array name to ``mfem.ser.GridFunction``. They refer to ``mesh``: keep it.
    functions: dict = {}


def _to_mfem_payload(mesh, data=True):
    """The mesh to write, and the file name of every array (pure: no MFEM)."""
    from .mfem._mfem import _sanitise

    notes: list = []
    out = copy.copy(mesh)
    out.field_data = {}
    keep: list = [{}, {}]
    names: dict = {}
    taken: set = set()
    if data:
        for kind, arrays in enumerate((mesh.point_data, mesh.cell_data)):
            for name, values in arrays.items():
                if ":" in name:
                    continue  # another format's own bookkeeping
                parts = values if kind else [values]
                if not all(
                    np.issubdtype(np.asarray(p).dtype, np.number) for p in parts
                ):
                    notes.append(f"'{name}' was dropped: it holds no numbers")
                    continue
                stem = _sanitise(name)
                if stem in taken:
                    notes.append(
                        f"{'cell' if kind else 'point'} data '{name}' was dropped: "
                        "another array has that name"
                    )
                    continue
                taken.add(stem)
                names[name] = stem
                keep[kind][name] = values
    if "mfem:attribute" in mesh.cell_data:
        keep[1]["mfem:attribute"] = mesh.cell_data["mfem:attribute"]
    out.point_data, out.cell_data = keep
    return out, names, notes


def to_mfem(mesh, *, data: bool = True) -> MfemMesh:
    """Convert a mesh to an MFEM mesh, with its regions as attribute sets.

    Parameters
    ----------
    mesh :
        the mesh to convert (unmodified). Its cells of the highest dimension are the
        elements, those one dimension lower and the facets of side regions the
        boundary; quadratic and VTK Lagrange cells become a curved mesh. MFEM makes
        the whole boundary, with attribute 1, for a mesh that has none of it.
    data :
        make a ``GridFunction`` of every array: ``H1`` at the mesh's order for
        ``point_data``, piecewise constant for ``cell_data``.

    Returns
    -------
    MfemMesh
        ``(mesh, names, functions)``. ``names`` maps a region's name to its dimension
        and attributes: an MFEM coefficient or marker takes those.

    Raises
    ------
    ImportError
        when PyMFEM is not installed.
    WriteError
        for a mesh without cells MFEM can hold.
    """
    from . import mfem as _format

    ser = _require_mfem("to_mfem")

    payload, stems, notes = _to_mfem_payload(mesh, data)
    _emit("to_mfem", notes)
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "mesh.mesh"
        _format.write(str(path), payload, grid_functions=bool(stems))
        # Edges, no re-marking for refinement (which renumbers), fixed orientation.
        out = ser.Mesh(str(path), 1, 0, True)
        functions = {}
        for name, stem in stems.items():
            file = path.with_name(f"mesh.{stem}.gf")
            if file.exists():
                functions[name] = ser.GridFunction(out, str(file))
    names = {}
    if hasattr(out, "attribute_sets"):
        dim = out.Dimension()
        for d, sets in ((dim, out.attribute_sets), (dim - 1, out.bdr_attribute_sets)):
            for name in sets.GetAttributeSetNames():
                names[name] = (d, sets.GetAttributeSet(name).ToList())
    return MfemMesh(out, names, functions)


def from_mfem(obj, functions=None) -> Mesh:
    """Convert an MFEM mesh, and grid functions on it, to a mesh.

    Parameters
    ----------
    obj :
        the :class:`MfemMesh` of :func:`to_mfem`, or an ``mfem.ser.Mesh``. A
        ``ParMesh`` gives this rank's part.
    functions :
        name to ``GridFunction``: ``H1`` fields become ``point_data`` (raising the
        cells' order to theirs), piecewise constant ones ``cell_data``. Those of
        ``obj`` when not given.

    Returns
    -------
    Mesh
        with the attributes as ``cell_data["mfem:attribute"]`` and as
        ``attribute_<n>``/``boundary_<n>`` cell regions, and a cell region for every
        attribute set.

    Raises
    ------
    ImportError
        when PyMFEM is not installed.
    InteropError
        for a grid function of another mesh.
    """
    from . import mfem as _format

    _require_mfem("from_mfem")

    if isinstance(obj, MfemMesh):
        functions = obj.functions if functions is None else functions
        obj = obj.mesh
    functions = functions or {}
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "mesh.mesh"
        obj.Print(str(path), 17)
        files = {}
        for i, (name, function) in enumerate(functions.items()):
            if function.FESpace().GetMesh().GetNE() != obj.GetNE():
                raise InteropError(
                    f"meshio++: from_mfem: '{name}' is a function on another mesh"
                )
            files[name] = str(path.with_name(f"{i}.gf"))
            function.Save(files[name], 17)
        return _format.read(str(path), grid_functions=files or None)
