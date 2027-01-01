"""
I/O for Abaqus inp files.
"""

import numpy as np

from .. import _provenance
from .._files import open_file
from .._mesh import Mesh

abaqus_to_meshio_type = {
    # trusses
    "T2D2": "line",
    "T2D2H": "line",
    "T2D3": "line3",
    "T2D3H": "line3",
    "T3D2": "line",
    "T3D2H": "line",
    "T3D3": "line3",
    "T3D3H": "line3",
    # beams
    "B21": "line",
    "B21H": "line",
    "B22": "line3",
    "B22H": "line3",
    "B31": "line",
    "B31H": "line",
    "B32": "line3",
    "B32H": "line3",
    "B33": "line3",
    "B33H": "line3",
    # surfaces
    "CPS4": "quad",
    "CPS4R": "quad",
    "S4": "quad",
    "S4R": "quad",
    "S4RS": "quad",
    "S4RSW": "quad",
    "S4R5": "quad",
    "S8R": "quad8",
    "S8R5": "quad8",
    "S9R5": "quad9",
    # "QUAD": "quad",
    # "QUAD4": "quad",
    # "QUAD5": "quad5",
    # "QUAD8": "quad8",
    # "QUAD9": "quad9",
    #
    "CPS3": "triangle",
    "STRI3": "triangle",
    "S3": "triangle",
    "S3R": "triangle",
    "S3RS": "triangle",
    "R3D3": "triangle",
    # "TRI7": "triangle7",
    # 'TRISHELL': 'triangle',
    # 'TRISHELL3': 'triangle',
    # 'TRISHELL7': 'triangle',
    #
    "STRI65": "triangle6",
    # 'TRISHELL6': 'triangle6',
    # volumes
    "C3D8": "hexahedron",
    "C3D8H": "hexahedron",
    "C3D8I": "hexahedron",
    "C3D8IH": "hexahedron",
    "C3D8R": "hexahedron",
    "C3D8RH": "hexahedron",
    # "HEX9": "hexahedron9",
    "C3D20": "hexahedron20",
    "C3D20H": "hexahedron20",
    "C3D20R": "hexahedron20",
    "C3D20RH": "hexahedron20",
    # "HEX27": "hexahedron27",
    #
    # C3D4H before C3D4: the writer's inverse keeps the last name per cell type.
    "C3D4H": "tetra",
    "C3D4": "tetra",
    # "TETRA8": "tetra8",
    "C3D10": "tetra10",
    "C3D10H": "tetra10",
    "C3D10I": "tetra10",
    "C3D10M": "tetra10",
    "C3D10MH": "tetra10",
    # "TETRA14": "tetra14",
    #
    # "PYRAMID": "pyramid",
    "C3D6": "wedge",
    "C3D15": "wedge15",
    #
    # 4-node bilinear displacement and pore pressure
    "CAX4P": "quad",
    # 6-node quadratic
    "CPE6": "triangle6",
}
meshio_to_abaqus_type = {v: k for k, v in abaqus_to_meshio_type.items()}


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
    if not face.startswith("S") or not face[1:].isdigit():
        return None
    order = _ABAQUS_FACE_ORDER.get(cell_type)
    n = int(face[1:]) - 1
    if order is None or n < 0 or n >= len(order):
        return None
    return order[n]


def _face_name(cell_type, facet):
    """The inverse of :func:`_face_index`, for the writer."""
    order = _ABAQUS_FACE_ORDER.get(cell_type)
    if order is None:
        return None
    for n, f in enumerate(order):
        if f == facet:
            return f"S{n + 1}"
    return None


def read(filename):
    """Reads a Abaqus inp file."""
    from ._abaqus_assembly import read_deck

    return read_deck(filename)


def read_buffer(f):
    """Reads an Abaqus input deck from a text stream."""
    return read(f)


def write(
    filename, mesh: Mesh, float_fmt: str = ".16e", translate_cell_names: bool = True
) -> None:
    with open_file(filename, "wt") as f:
        f.write("*HEADING\n")
        f.write("Abaqus DataFile Version 6.14\n")
        f.write(_provenance.render_lines(_provenance.SlotTier.BLOCK, ""))
        f.write("*NODE\n")
        fmt = ", ".join(["{}"] + ["{:" + float_fmt + "}"] * mesh.points.shape[1]) + "\n"
        for k, x in enumerate(mesh.points):
            f.write(fmt.format(k + 1, *x))
        eid = 0
        for cell_block in mesh.cells:
            cell_type = cell_block.type
            node_idcs = cell_block.data
            name = (
                meshio_to_abaqus_type[cell_type] if translate_cell_names else cell_type
            )
            f.write(f"*ELEMENT, TYPE={name}\n")
            for row in node_idcs:
                eid += 1
                nids_strs = (str(nid + 1) for nid in row.tolist())
                f.write(str(eid) + "," + ",".join(nids_strs) + "\n")

        nnl = 8
        offset = 0
        for ic in range(len(mesh.cells)):
            for k, v in mesh.cell_sets.items():
                if len(v[ic]) > 0:
                    els = [str(i + 1 + offset) for i in v[ic]]
                    f.write(f"*ELSET, ELSET={k}\n")
                    f.write(
                        ",\n".join(
                            ",".join(els[i : i + nnl]) for i in range(0, len(els), nnl)
                        )
                        + "\n"
                    )
            offset += len(mesh.cells[ic].data)

        for k, v in mesh.point_sets.items():
            nds = [str(i + 1) for i in v]
            f.write(f"*NSET, NSET={k}\n")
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
            f.write(f"*SURFACE, NAME={region.name}, TYPE=ELEMENT\n")
            for g, facet in np.asarray(region.entries).reshape(-1, 2):
                b = int(np.searchsorted(bases, g, side="right") - 1)
                if b < 0 or b >= len(mesh.cells):
                    continue
                face = _face_name(mesh.cells[b].type, int(facet))
                if face is not None:
                    f.write(f"{int(g) + 1}, {face}\n")

        # https://github.com/nschloe/meshio/issues/747#issuecomment-643479921
        # f.write("*END")


# NOTE: format registration now lives in meshioplusplus/abaqus/__init__.py, which wraps
# the reader/writer above with the C++-backed fast paths.
