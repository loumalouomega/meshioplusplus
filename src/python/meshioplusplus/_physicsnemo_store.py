"""What the ``pmsh`` and ``zarr`` packages share: PhysicsNeMo's two mesh stores.

Both are directories whose arrays are files or directories named as the data are, both
hold what ``physicsnemo._to_physicsnemo_payload`` makes of a mesh, and both have a native
writer and reader (``formats/pmsh.hpp``, ``formats/zarr.hpp``) beside a Python twin.
"""

from __future__ import annotations

import os

import numpy as np

#: What a file name cannot hold: a separator, and on Windows more.
_FORBIDDEN = '/\\<>:"|?*' if os.name == "nt" else "/\\"

DATA_GROUPS = ("point_data", "cell_data", "global_data")


def is_name(name: str) -> bool:
    """Whether ``name`` is one file or directory name and nothing else."""
    return bool(name) and name not in (".", "..") and not set(name) & set("/\\\0")


def safe_names(payload, reserved):
    """Rename the arrays of ``payload`` (in place) whose names cannot name a file.

    A separator or a control character becomes ``_``; ``.``, ``..``, a name of
    ``reserved`` and one that is taken get a ``_`` at the end. Returns a note for each.
    The native twin is ``detail::store_safe_names``.
    """
    notes = []
    for group in DATA_GROUPS:
        taken = set(reserved)
        out = {}
        for name in sorted(payload[group]):
            safe = "".join("_" if c in _FORBIDDEN or c < " " else c for c in name)
            while safe in ("", ".", "..") or safe in taken:
                safe += "_"
            taken.add(safe)
            out[safe] = payload[group][name]
            if safe != name:
                notes.append(
                    f"{group} '{name}' is stored as '{safe}': the names of a store are "
                    "file names"
                )
        payload[group] = out
    return notes


def native_dim(manifold_dim) -> int:
    """``manifold_dim`` for the core: -1 is ``"auto"``."""
    return -1 if manifold_dim == "auto" else int(manifold_dim)


def _numeric(values) -> bool:
    try:
        return np.asarray(values).dtype.kind in "fiub"
    except Exception:  # a ragged list: no array, and so not numeric
        return False


def numeric_mesh(mesh):
    """``mesh`` without the data that no store can hold, and a note for each dropped."""
    from ._mesh import Mesh

    notes = []
    kept = {}
    for attribute in ("point_data", "cell_data", "field_data"):
        kept[attribute] = {}
        for name, values in getattr(mesh, attribute).items():
            arrays = values if attribute == "cell_data" else [values]
            if all(_numeric(a) for a in arrays):
                kept[attribute][name] = values
            else:
                notes.append(f"{attribute} '{name}' is non-numeric and was dropped")
    if not notes:
        return mesh, notes
    out = Mesh(mesh.points, mesh.cells, **kept)
    for region in mesh.regions:
        out.regions.append(region)
    return out, notes


def retype(mesh, retyped):
    """Give arrays that the core read as a wider type the one they have in the store."""
    for group, name, dtype in retyped:
        if group == "cell_data":
            mesh.cell_data[name] = [a.astype(dtype) for a in mesh.cell_data[name]]
        else:
            data = mesh.point_data if group == "point_data" else mesh.field_data
            if name in data:
                data[name] = np.asarray(data[name]).astype(dtype)
    return mesh
