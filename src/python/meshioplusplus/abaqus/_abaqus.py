"""
I/O for Abaqus inp files.
"""

import numpy as np

from .. import _provenance
from .._common import short_number
from .._exceptions import WriteError
from .._files import open_file
from .._mesh import Mesh
from ._types import (  # noqa: F401  (the tables were here)
    abaqus_to_meshio_type,
    meshio_to_abaqus_type,
    written_type,
)

# The most characters Abaqus and CalculiX read of a number on a data line, and the most entries
# they read on one of ``*ELEMENT``.
_NUMBER_WIDTH = 20
_ENTRIES_PER_LINE = 16


# Abaqus face identifier (S1..S6) -> the meshio++ local facet index of
# `detail/cell_faces.hpp` (3-D) / `cell_edges.hpp` (2-D). The two numberings
# genuinely differ -- Abaqus C3D8 S1 is the 1-2-3-4 face, i.e. local nodes
# {0,1,2,3}, which is meshio++'s face 4 -- so this is the Python twin of the
# C++ table and the two must stay in step. Shell SPOS/SNEG name a side rather
# than a facet and map to 0/1 (see doc/regions.md).
_ABAQUS_FACE_ORDER = {
    "tetra": [3, 0, 1, 2],
    "tetra10": [3, 0, 1, 2],
    "hexahedron": [4, 5, 2, 1, 3, 0],
    "hexahedron20": [4, 5, 2, 1, 3, 0],
    "wedge": [0, 1, 2, 3, 4],
    "wedge15": [0, 1, 2, 3, 4],
    "pyramid": [0, 1, 2, 3, 4],
    "pyramid13": [0, 1, 2, 3, 4],
    "triangle": [0, 1, 2],
    "triangle6": [0, 1, 2],
    "quad": [0, 1, 2, 3],
    "quad8": [0, 1, 2, 3],
    "quad9": [0, 1, 2, 3],
}


def _face_index(cell_type, face):
    """Abaqus face identifier -> local facet index, or None."""
    face = face.strip().upper()
    if face == "SPOS":
        return 0
    if face == "SNEG":
        return 1
    if face[:1] not in ("S", "E") or not face[1:].isdigit():
        return None
    # Shells name their edges E1, E2, ...; plane elements theirs S1, S2, ...
    if face[0] == "E" and not cell_type.startswith(("triangle", "quad")):
        return None
    order = _ABAQUS_FACE_ORDER.get(cell_type)
    n = int(face[1:]) - 1
    if order is None or n < 0 or n >= len(order):
        return None
    return order[n]


def _face_name(cell_type, facet, shell=False):
    """The inverse of :func:`_face_index`, for the writers; ``shell`` names the edges of a
    shell."""
    order = _ABAQUS_FACE_ORDER.get(cell_type)
    if order is None:
        return None
    for n, f in enumerate(order):
        if f == facet:
            return f"{'E' if shell else 'S'}{n + 1}"
    return None


def _label(name):
    """A set's or surface's name, in quotes when it holds what would end it or starts as a
    number does."""
    if name and not name[0].isdigit() and not any(c in " ,=\t" for c in name):
        return name
    return f'"{name}"'


def read(filename):
    """Reads a Abaqus inp file."""
    from ._abaqus_assembly import read_deck

    return read_deck(filename)


def read_buffer(f):
    """Reads an Abaqus input deck from a text stream."""
    return read(f)


def write(
    filename,
    mesh: Mesh,
    float_fmt: str | None = None,
    translate_cell_names: bool = True,
) -> None:
    planar = mesh.points.shape[1] == 2
    with open_file(filename, "wt") as f:
        f.write("*HEADING\n")
        f.write("Abaqus DataFile Version 6.14\n")
        f.write(_provenance.render_lines(_provenance.SlotTier.BLOCK, ""))
        f.write("*NODE\n")
        for k, x in enumerate(mesh.points.tolist()):
            row = (
                (
                    short_number(v, _NUMBER_WIDTH)
                    if float_fmt is None
                    else f"{v:{float_fmt}}"
                )
                for v in x
            )
            f.write(f"{k + 1}, {', '.join(row)}\n")
        eid = 0
        for cell_block in mesh.cells:
            cell_type = cell_block.type
            node_idcs = cell_block.data
            name = (
                written_type(cell_type, planar) if translate_cell_names else cell_type
            )
            if name is None:
                raise WriteError(
                    f"Format 'abaqus' has no cell type for '{cell_type}' cells"
                )
            f.write(f"*ELEMENT, TYPE={name}\n")
            for row in node_idcs:
                eid += 1
                entries = [str(eid)] + [str(nid + 1) for nid in row.tolist()]
                lines = (
                    ",".join(entries[i : i + _ENTRIES_PER_LINE])
                    for i in range(0, len(entries), _ENTRIES_PER_LINE)
                )
                f.write(",\n".join(lines) + "\n")

        nnl = 8
        offset = 0
        for ic in range(len(mesh.cells)):
            for k, v in mesh.cell_sets.items():
                if len(v[ic]) > 0:
                    els = [str(i + 1 + offset) for i in v[ic]]
                    f.write(f"*ELSET, ELSET={_label(k)}\n")
                    f.write(
                        ",\n".join(
                            ",".join(els[i : i + nnl]) for i in range(0, len(els), nnl)
                        )
                        + "\n"
                    )
            offset += len(mesh.cells[ic].data)

        for k, v in mesh.point_sets.items():
            nds = [str(i + 1) for i in v]
            f.write(f"*NSET, NSET={_label(k)}\n")
            f.write(
                ",\n".join(",".join(nds[i : i + nnl]) for i in range(0, len(nds), nnl))
                + "\n"
            )

        # Side regions -> *SURFACE. They have no point_sets/cell_sets
        # equivalent, so this is the only way they leave the mesh.
        bases = np.cumsum([0] + [len(c.data) for c in mesh.cells])
        for region in getattr(mesh, "regions", []):
            if region.kind != "side":
                continue
            f.write(f"*SURFACE, NAME={_label(region.name)}, TYPE=ELEMENT\n")
            for g, facet in np.asarray(region.entries).reshape(-1, 2):
                b = int(np.searchsorted(bases, g, side="right") - 1)
                if b < 0 or b >= len(mesh.cells):
                    continue
                cell_type = mesh.cells[b].type
                shell = not planar and cell_type.startswith(("triangle", "quad"))
                face = _face_name(cell_type, int(facet), shell)
                if face is not None:
                    f.write(f"{int(g) + 1}, {face}\n")

        # https://github.com/nschloe/meshio/issues/747#issuecomment-643479921
        # f.write("*END")


# NOTE: format registration now lives in meshioplusplus/abaqus/__init__.py, which wraps
# the reader/writer above with the C++-backed fast paths.
