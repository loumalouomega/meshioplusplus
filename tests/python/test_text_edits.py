"""Edits that mean nothing must not change what a text format reads.

Every writable text format writes small meshes; each file is then changed the way
editors, version control and people do (line ends, trailing blanks, comments between
the lines) and has to read as before, in the C++ core and in the Python reference.
"""

import importlib

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._helpers import _writer_map

P = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0], [2, 1, 0.0]])
MESHES = {
    "mixed": mio.Mesh(
        P, [("triangle", [[0, 1, 2], [0, 2, 3]]), ("quad", [[1, 4, 5, 2]])]
    ),
    "triangles": mio.Mesh(P[:4], [("triangle", [[0, 1, 2], [0, 2, 3]])]),
    "planar": mio.Mesh(P[:4, :2], [("triangle", [[0, 1, 2], [0, 2, 3]])]),
    "tetrahedra": mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1.0]]),
        [("tetra", [[0, 1, 2, 3], [1, 2, 3, 4]])],
    ),
}

EDITS = {
    "crlf": lambda text: text.replace("\n", "\r\n"),
    "trailing-blanks": lambda text: text.replace("\n", "  \n"),
    "no-final-newline": lambda text: text.rstrip("\n"),
    "blank-lines-at-the-end": lambda text: text + "\n\n",
}
#: The comment line of the formats that take one between any two lines.
COMMENTS = {
    "abaqus": "** note",
    "ansys": "! note",
    "lsdyna": "$ note",
    "marc": "$ note",
    "medit": "# note",
    "nastran": "$ note",
    "netgen": "# note",
    "obj": "# note",
    "off": "# note",
    "permas": "! note",
    "tetgen": "# note",
}
#: Edits that do mean something: (format, edit).
EXEMPT = {("abaqus_fil", "trailing-blanks"): "records of 80 characters"}


def _readers(fmt):
    yield "core", lambda path: mio.read(path, file_format=fmt)
    try:
        module = importlib.import_module(f"meshioplusplus.{fmt}")
    except ImportError:
        return
    twin = getattr(module, "_py_read", None)
    if twin is not None:
        yield "python", twin


def _what(mesh):
    def text(values):
        return repr(np.asarray(values).tolist())

    return (
        np.round(np.asarray(mesh.points, dtype=float), 9).tolist(),
        [(c.type, text(c.data)) for c in mesh.cells],
        {k: text(v) for k, v in mesh.point_data.items()},
        {k: [text(b) for b in v] for k, v in mesh.cell_data.items()},
        sorted((r.name, r.kind, text(r.entries)) for r in mesh.regions),
    )


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("fmt", sorted(_writer_map))
def test_edits_change_nothing(fmt, tmp_path):
    seen = 0
    wrong = []
    for name, mesh in MESHES.items():
        path = tmp_path / f"{name}.txt"
        try:
            mio.write(path, mesh, file_format=fmt)
            text = path.read_bytes().decode("ascii")
        except Exception:  # not a cell type of this format, or not one text file
            continue
        if "\0" in text:
            continue
        edits = {k: f for k, f in EDITS.items() if (fmt, k) not in EXEMPT}
        if fmt in COMMENTS:
            lines = text.split("\n")
            for k in range(1, len(lines)):
                edited = "\n".join([*lines[:k], COMMENTS[fmt], *lines[k:]])
                edits[f"comment-{k}"] = lambda _, edited=edited: edited
        for engine, reader in _readers(fmt):
            path.write_bytes(text.encode())
            try:
                expected = _what(reader(path))
            except Exception:  # needs its sidecar files or another entry point
                continue
            for edit, change in edits.items():
                path.write_bytes(change(text).encode())
                seen += 1
                try:
                    same = _what(reader(path)) == expected
                except Exception as exc:
                    wrong.append(f"{engine}, {name}, {edit}: {exc!r}"[:200])
                else:
                    if not same:
                        wrong.append(f"{engine}, {name}, {edit}: reads differently")
    assert not wrong, "\n".join(wrong[:20])
    if not seen:
        pytest.skip("not a text format, or not one file")
