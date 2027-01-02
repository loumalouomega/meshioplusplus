"""Every VTK file kind meshio++ writes, opened by VTK's own readers.

One table: each kind, in each encoding its writer offers, by both engines. VTK
must open the file without an error and see the same points, cells and data. The
tests of a single format cover its details; this one covers that none is missing
(roadmap 2.3.7.5).

Skipped where ``vtk`` is not installed, unless ``MESHIOPLUSPLUS_REQUIRE_VTK`` is
set: the CI job that exists for these checks cannot pass by skipping.
"""

import importlib
import os

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._fallback import set_strict_core

if os.environ.get("MESHIOPLUSPLUS_REQUIRE_VTK"):
    import vtk
else:
    vtk = pytest.importorskip("vtk")

from vtkmodules.util.numpy_support import vtk_to_numpy  # noqa: E402


def _data(mesh):
    n = len(mesh.points)
    mesh.point_data["u"] = np.arange(n, dtype=np.float64) / 7
    mesh.point_data["w"] = np.arange(3 * n, dtype=np.float32).reshape(n, 3)
    first = 0
    mesh.cell_data["id"] = []
    for block in mesh.cells:
        mesh.cell_data["id"].append(np.arange(first, first + len(block)))
        first += len(block)
    return mesh


def _lattice(kind):
    """3 x 2 x 1 hexahedra: a uniform, a rectilinear or a curvilinear grid."""
    x, y, z = [np.arange(n, dtype=np.float64) for n in (4, 3, 2)]
    if kind != "uniform":
        x = x**2
    grid = np.array([[a, b, c] for c in z for b in y for a in x])
    if kind == "curvilinear":
        grid[:, 0] += 0.25 * grid[:, 1]
    node = np.arange(24).reshape(2, 3, 4)
    corners = [
        node[k, j, i]
        for k, j, i in (
            (slice(0, 1), slice(0, 2), slice(0, 3)),
            (slice(0, 1), slice(0, 2), slice(1, 4)),
            (slice(0, 1), slice(1, 3), slice(1, 4)),
            (slice(0, 1), slice(1, 3), slice(0, 3)),
        )
    ]
    corners += [c + 12 for c in corners]
    cells = np.stack([c.ravel() for c in corners], axis=1)
    dims = {"meshio:structured:0": np.array([4, 3, 2])}
    return _data(mio.Mesh(grid, [("hexahedron", cells)], field_data=dims))


def _surface():
    points = np.array([[i, j, i * j] for j in range(3) for i in range(3)], float)
    return _data(
        mio.Mesh(
            points,
            [
                ("triangle", np.array([[0, 1, 4], [0, 4, 3]])),
                ("quad", np.array([[1, 2, 5, 4], [3, 4, 7, 6], [4, 5, 8, 7]])),
            ],
        )
    )


def _volume():
    points = np.array(
        [[i, j, k] for k in range(2) for j in range(2) for i in range(3)]
        + [[0.5, 0.5, 2.0], [3.0, 0.5, 0.5]],
        float,
    )
    return _data(
        mio.Mesh(
            points,
            [
                ("hexahedron", np.array([[0, 1, 4, 3, 6, 7, 10, 9]])),
                ("pyramid", np.array([[6, 7, 10, 9, 12]])),
                ("wedge", np.array([[1, 2, 13, 7, 8, 13]])[:0]),
                ("tetra", np.array([[1, 2, 4, 7], [2, 5, 4, 13]])),
            ],
        )
    )


def _parts(mesh):
    """The mesh in two contiguous pieces, for the partitioned kinds."""
    n = sum(len(block) for block in mesh.cells)
    mesh.cell_data["partition:part"] = [
        (ids >= n // 2).astype(np.int64) for ids in mesh.cell_data["id"]
    ]
    return mesh


XML = [{"binary": False}, {"compression": None}, {"compression": "zlib"}]
TWO = [{"binary": False}, {"binary": True}]

# (extension, mesh, VTK's reader, the write options to try)
KINDS = {
    "vtk-unstructured": (".vtk", _volume, "vtkUnstructuredGridReader", TWO),
    "vtk-surface": (".vtk", _surface, "vtkUnstructuredGridReader", TWO),
    "vtu": (".vtu", _volume, "vtkXMLUnstructuredGridReader", XML),
    "vtp": (".vtp", _surface, "vtkXMLPolyDataReader", XML),
    "vti": (
        ".vti",
        lambda: _lattice("uniform"),
        "vtkXMLImageDataReader",
        XML,
    ),
    "vtr": (
        ".vtr",
        lambda: _lattice("rectilinear"),
        "vtkXMLRectilinearGridReader",
        XML,
    ),
    "vts": (
        ".vts",
        lambda: _lattice("curvilinear"),
        "vtkXMLStructuredGridReader",
        XML,
    ),
    "vtm": (".vtm", _volume, "vtkXMLMultiBlockDataReader", [{}]),
    "vtpd": (
        ".vtpd",
        lambda: _parts(_volume()),
        "vtkXMLPartitionedDataSetReader",
        [{}],
    ),
    "vtpc": (
        ".vtpc",
        _volume,
        "vtkXMLPartitionedDataSetCollectionReader",
        [{}],
    ),
    "pvtu": (
        ".pvtu",
        lambda: _parts(_volume()),
        "vtkXMLPUnstructuredGridReader",
        [{}],
    ),
    "pvtp": (".pvtp", lambda: _parts(_surface()), "vtkXMLPPolyDataReader", [{}]),
    "pvti": (
        ".pvti",
        lambda: _lattice("uniform"),
        "vtkXMLPImageDataReader",
        [{}],
    ),
    "pvtr": (
        ".pvtr",
        lambda: _lattice("rectilinear"),
        "vtkXMLPRectilinearGridReader",
        [{}],
    ),
    "pvts": (
        ".pvts",
        lambda: _lattice("curvilinear"),
        "vtkXMLPStructuredGridReader",
        [{}],
    ),
    "vtkhdf-unstructured": (".vtkhdf", _volume, "vtkHDFReader", [{}]),
    "vtkhdf-polydata": (
        ".vtkhdf",
        _surface,
        "vtkHDFReader",
        [{"dataset_type": "PolyData"}],
    ),
    "vtkhdf-image": (
        ".vtkhdf",
        lambda: _lattice("uniform"),
        "vtkHDFReader",
        [{"dataset_type": "ImageData"}],
    ),
    "vtkhdf-rectilinear": (
        ".vtkhdf",
        lambda: _lattice("rectilinear"),
        "vtkHDFReader",
        [{"dataset_type": "RectilinearGrid"}],
    ),
    "vtkhdf-structured": (
        ".vtkhdf",
        lambda: _lattice("curvilinear"),
        "vtkHDFReader",
        [{"dataset_type": "StructuredGrid"}],
    ),
    "vtkhdf-multiblock": (
        ".vtkhdf",
        _volume,
        "vtkHDFReader",
        [{"dataset_type": "MultiBlockDataSet"}],
    ),
    "vtkhdf-collection": (
        ".vtkhdf",
        _volume,
        "vtkHDFReader",
        [{"dataset_type": "PartitionedDataSetCollection"}],
    ),
}
CASES = [
    pytest.param(kind, options, id="-".join([kind, *map(str, options.values())]))
    for kind, (_, _, _, variants) in KINDS.items()
    for options in variants
]


def _leaves(output):
    if not output.IsA("vtkCompositeDataSet"):
        return [output]
    iterator = output.NewIterator()
    iterator.SkipEmptyNodesOn()
    iterator.InitTraversal()
    found = []
    while not iterator.IsDoneWithTraversal():
        found.append(iterator.GetCurrentDataObject())
        iterator.GoToNextItem()
    return found


def _open(name, path):
    """The leaf data sets VTK reads, or a failure carrying what it printed."""
    messages = []
    reader = getattr(vtk, name)()
    observer = "ErrorEvent"
    reader.AddObserver(observer, lambda *_: messages.append("the reader failed"))
    window = vtk.vtkStringOutputWindow()
    before = vtk.vtkOutputWindow.GetInstance()
    vtk.vtkOutputWindow.SetInstance(window)
    try:
        reader.SetFileName(str(path))
        reader.Update()
    finally:
        vtk.vtkOutputWindow.SetInstance(before)
    text = window.GetOutput()
    assert not messages and "ERR" not in text.upper().split("|")[0], text
    return _leaves(reader.GetOutputDataObject(0))


def _write(engine, path, mesh, options):
    """The writer a caller gets, held to the C++ core, or the Python twin."""
    if engine == "core":
        set_strict_core(True)
        try:
            mio.write(path, mesh, **options)
        finally:
            set_strict_core(None)
        return
    fmt = mio.extension_to_filetypes[path.suffix][0]
    twin = {"vtk": "_main"}.get(fmt, f"_{fmt}")
    try:
        module = importlib.import_module(f"meshioplusplus.{fmt}.{twin}")
    except ModuleNotFoundError:
        pytest.skip(f"{fmt} has one engine")
    module.write(path, mesh, **options)


@pytest.mark.parametrize("engine", ["core", "python"])
@pytest.mark.parametrize("kind, options", CASES)
def test_vtk_sees_what_was_written(tmp_path, engine, kind, options):
    extension, make, reader, _ = KINDS[kind]
    mesh = make()
    path = tmp_path / f"a{extension}"
    _write(engine, path, mesh, options)
    leaves = _open(reader, path)
    assert leaves

    n_cells = sum(len(block) for block in mesh.cells)
    seen = np.zeros(n_cells, dtype=int)
    centres = np.concatenate([mesh.points[b.data].mean(axis=1) for b in mesh.cells])
    where = {tuple(np.round(p, 9)): i for i, p in enumerate(mesh.points)}
    for leaf in leaves:
        ids = vtk_to_numpy(leaf.GetCellData().GetArray("id")).astype(int)
        assert len(ids) == leaf.GetNumberOfCells()
        for cell, original in enumerate(ids):
            seen[original] += 1
            points = leaf.GetCell(cell).GetPoints()
            centre = np.mean(
                [points.GetPoint(i) for i in range(points.GetNumberOfPoints())], axis=0
            )
            np.testing.assert_allclose(centre, centres[original], atol=1e-6)
        rows = [
            where[tuple(np.round(leaf.GetPoint(i), 9))]
            for i in range(leaf.GetNumberOfPoints())
        ]
        for name in ("u", "w"):
            array = vtk_to_numpy(leaf.GetPointData().GetArray(name))
            np.testing.assert_allclose(array, mesh.point_data[name][rows], rtol=1e-6)
    np.testing.assert_array_equal(seen, 1)


def test_every_vtk_extension_is_in_the_table():
    """A new VTK format needs a row (`.pvd` has a reader in ParaView only)."""
    written = {
        extension
        for extension, formats in mio.extension_to_filetypes.items()
        if formats[0] in mio._helpers._writer_map
        and extension.startswith((".vt", ".pvt", ".pvd"))
    }
    assert written - {row[0] for row in KINDS.values()} <= {".pvd"}
