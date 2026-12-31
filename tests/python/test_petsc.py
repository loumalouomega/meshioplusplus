"""The PETSc DMPlex bridge (roadmap 4.16.1): the payload anywhere, the rest where
petsc4py is."""

import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import Mesh, Region, _petsc
from meshioplusplus._interop import InteropError

LINEAR = sorted(_petsc._POLYTOPES)


def _reference(cell_type):
    return {
        "line": lambda: meshioplusplus.line(n=3),
        "triangle": lambda: meshioplusplus.rectangle((2, 1), cell_type="triangle"),
        "quad": lambda: meshioplusplus.rectangle((2, 1), cell_type="quad"),
        "tetra": lambda: meshioplusplus.box(cell_type="tetra"),
        "hexahedron": lambda: meshioplusplus.box((2, 1, 1)),
        "wedge": lambda: meshioplusplus.box((1, 1, 1), cell_type="wedge"),
        "pyramid": lambda: Mesh(
            [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1.0]],
            [("pyramid", [[0, 1, 2, 3, 4], [0, 3, 2, 1, 5]])],
        ),
    }[cell_type]()


def _mixed():
    """One of each volume cell around a hexahedron, face to face."""
    points = [[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1)]
    points += [[0.5, 0.5, 2], [2, 0, 0], [2, 0, 1], [0.5, 2, 1]]
    return Mesh(
        np.array(points, dtype=float),
        [
            ("hexahedron", [[0, 1, 3, 2, 4, 5, 7, 6]]),
            ("pyramid", [[4, 5, 7, 6, 8]]),
            ("wedge", [[1, 9, 3, 5, 10, 7]]),
            ("tetra", [[6, 7, 11, 8]]),
        ],
        cell_data={"c": [[1.0], [2.0], [3.0], [4.0]]},
        regions=[
            Region("caps", "side", [[1, 1], [2, 0], [0, 4]], tag=4),
            Region("odd", "cell", [0, 2], tag=9),
        ],
    )


def _tagged(n=2, cell_type="tetra"):
    mesh = meshioplusplus.box((n, n, n), cell_type=cell_type)
    points = np.asarray(mesh.points)
    cells = np.asarray(mesh.cells[0].data)
    top = [
        (c, f)
        for c, row in enumerate(cells.tolist())
        for f, corners in enumerate(_petsc._facets(cell_type))
        if (points[[row[i] for i in corners], 2] == 1).all()
    ]
    half = len(cells) // 2
    return Mesh(
        points,
        [(cell_type, cells)],
        point_data={"T": points[:, 0] * 2 + 1, "u": points * [1, 2, 3]},
        cell_data={
            "rho": [np.arange(float(len(cells)))],
            "id": [np.arange(len(cells))],
        },
        regions=[
            Region("left", "cell", np.arange(half + 3), dim=3, tag=7),
            Region("right", "cell", np.arange(half, len(cells))),
            Region("top", "side", top, tag=3),
            Region("corner", "point", [0, 1]),
        ],
    )


def _same_regions(back, mesh):
    assert {r.name for r in back.regions} == {r.name for r in mesh.regions}
    for region in back.regions:
        other = next(r for r in mesh.regions if r.name == region.name)
        assert region.kind == other.kind
        mine = np.asarray(region.entries).reshape(len(region.entries), -1)
        theirs = np.asarray(other.entries).reshape(len(other.entries), -1)
        assert sorted(mine.tolist()) == sorted(theirs.tolist())


# --------------------------------------------------------------------------- #
# the payload: numpy alone                                                    #
# --------------------------------------------------------------------------- #
def test_payload_sets_and_names():
    payload = _petsc._to_dmplex_payload(_tagged())
    assert payload.names == {
        "left": ("Cell Sets", 7),
        "right": ("Cell Sets", 8),
        "top": ("Face Sets", 3),
        "corner": ("Vertex Sets", 1),
    }
    # A label keeps both values of the three cells that are in two regions.
    assert set(payload.cell_sets[7]) & set(payload.cell_sets[8]) == {24, 25, 26}
    top = np.concatenate(payload.face_sets[3])
    assert top.shape == (8, 3) and (payload.points[top][:, :, 2] == 1).all()
    assert list(payload.point_data) == ["T", "u"]
    assert list(payload.cell_data) == ["rho"]
    assert any("cell_data:id was dropped" in note for note in payload.notes)


@pytest.mark.parametrize("cell_type", LINEAR)
def test_the_order_of_a_volume_cell_is_a_mirror_image(cell_type):
    """What PETSc calls positive is what we call inverted, and the order undoes itself."""
    order = _petsc._POLYTOPES[cell_type][1]
    assert [order[i] for i in order] == list(range(len(order)))
    mesh = _reference(cell_type)
    ((_, rows),) = _petsc._to_dmplex_payload(mesh).cells
    np.testing.assert_array_equal(rows[:, list(order)], mesh.cells[0].data)
    if cell_type in ("tetra", "hexahedron", "wedge", "pyramid"):
        x = np.asarray(mesh.points)[rows]
        base = 4 if cell_type in ("hexahedron", "pyramid") else 3
        normal = np.cross(x[:, 1] - x[:, 0], x[:, base - 1] - x[:, 0])
        up = x[:, base:].mean(axis=1) - x[:, :base].mean(axis=1)
        assert ((normal * up).sum(axis=1) < 0).all()


def test_payload_of_a_gmsh_like_mesh():
    """Boundary cells become faces, mid-edge nodes and loose points go."""
    mesh = meshioplusplus.convert_cells(
        Mesh(
            [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [5, 5, 5.0]],
            [("line", [[0, 1], [1, 2]]), ("triangle", [[0, 1, 2], [0, 2, 3]])],
            regions=[
                Region("wall", "cell", [0, 1], tag=2),
                Region("body", "cell", [2, 3], tag=2),
                Region("loose", "point", [2, 4]),
            ],
        ),
        "elevate",
    )
    payload = _petsc._to_dmplex_payload(mesh)
    assert payload.vertices.tolist() == [0, 1, 2, 3]
    assert payload.names["wall"] == ("Face Sets", 2)
    assert payload.names["body"] == ("Cell Sets", 2)
    assert np.concatenate(payload.face_sets[2]).tolist() == [[0, 1], [1, 2]]
    assert payload.vertex_sets[payload.names["loose"][1]].tolist() == [2]
    text = " ".join(payload.notes)
    assert "'triangle6' cells kept their corners" in text
    assert "point(s) that are no cell's corner were dropped" in text


@pytest.mark.parametrize(
    "mesh, words",
    [
        (Mesh([[0.0, 0, 0]], []), "no cells"),
        (Mesh(np.zeros((5, 3)), [("polygon", [[0, 1, 2, 3, 4]])]), "simplexify"),
    ],
)
def test_payload_refuses_by_name(mesh, words):
    with pytest.raises(InteropError, match=words):
        _petsc._to_dmplex_payload(mesh)


def test_missing_petsc_names_where_to_get_it():
    if _petsc.has_petsc():
        pytest.skip("petsc4py is installed")
    with pytest.raises(ImportError, match="conda-forge petsc4py"):
        meshioplusplus.to_petsc_dmplex(_tagged())


# --------------------------------------------------------------------------- #
# gated                                                                       #
# --------------------------------------------------------------------------- #
@pytest.fixture
def PETSc():
    return pytest.importorskip("petsc4py.PETSc")


@pytest.mark.parametrize("make", [*LINEAR, "mixed"])
def test_petsc_accepts_every_cell(PETSc, make):
    """PETSc's own checks of symmetry, faces and geometry, and outward normals."""
    mesh = _mixed() if make == "mixed" else _reference(make)
    dm = meshioplusplus.to_petsc_dmplex(mesh).dm
    options = PETSc.Options()
    options["check_dm_plex_check_all"] = ""
    dm.setOptionsPrefix("check_")
    dm.setFromOptions()
    del options["check_dm_plex_check_all"]
    if dm.getDimension() < 3:
        return
    for c in range(*dm.getHeightStratum(0)):
        volume, centre, _ = dm.computeCellGeometryFVM(c)
        assert volume > 0
        for face, turn in zip(dm.getCone(c), dm.getConeOrientation(c)):
            _, at, normal = dm.computeCellGeometryFVM(int(face))
            assert np.dot(normal, at - centre) * (1 if turn >= 0 else -1) > 0


@pytest.mark.parametrize("make", [*LINEAR, "mixed"])
def test_round_trip(PETSc, make):
    mesh = _mixed() if make == "mixed" else _reference(make)
    mesh.point_data["f"] = np.sin(np.arange(float(len(mesh.points))))
    back = meshioplusplus.from_petsc_dmplex(meshioplusplus.to_petsc_dmplex(mesh))
    np.testing.assert_array_equal(back.points, mesh.points)
    assert [c.type for c in back.cells] == [c.type for c in mesh.cells]
    for ours, theirs in zip(back.cells, mesh.cells):
        np.testing.assert_array_equal(ours.data, theirs.data)
    np.testing.assert_array_equal(back.point_data["f"], mesh.point_data["f"])
    if make == "mixed":
        assert np.concatenate(back.cell_data["c"]).tolist() == [1, 2, 3, 4]
        _same_regions(back, mesh)


def test_labels_and_vectors(PETSc):
    mesh = _tagged()
    out = meshioplusplus.to_petsc_dmplex(mesh)
    label, value = out.names["top"]
    faces = out.dm.getStratumIS(label, value).getIndices()
    area = [out.dm.computeCellGeometryFVM(int(f)) for f in faces]
    assert sum(a for a, _, _ in area) == pytest.approx(1.0)
    assert all(centre[2] == 1 for _, centre, _ in area)
    assert out.vectors["u"].getSize() == 3 * len(mesh.points)
    back = meshioplusplus.from_petsc_dmplex(out)
    _same_regions(back, mesh)
    assert {r.name: r.tag for r in back.regions}["left"] == 7
    np.testing.assert_array_equal(back.point_data["u"], mesh.point_data["u"])
    np.testing.assert_array_equal(back.cell_data["rho"][0], mesh.cell_data["rho"][0])
    bare = meshioplusplus.from_petsc_dmplex(out.dm)
    assert {r.name for r in bare.regions} == {"cell_7", "cell_8", "face_3", "vertex_1"}


def test_a_mesh_petsc_made(PETSc):
    """Its box, whose ``marker`` label holds faces, edges and vertices."""
    dm = PETSc.DMPlex().createBoxMesh(
        [3, 2, 2], simplex=False, comm=PETSc.COMM_SELF, interpolate=True
    )
    mesh = meshioplusplus.from_petsc_dmplex(dm)
    assert [(c.type, len(c.data)) for c in mesh.cells] == [("hexahedron", 12)]
    quality = meshioplusplus.mass_properties(mesh)["total"]["measure"]
    assert quality == pytest.approx(1.0)
    faces = [r for r in mesh.regions if r.name.startswith("face_")]
    assert sum(len(r.entries) for r in faces) == 32
    marker = next(r for r in mesh.regions if r.name == "marker_1")
    assert marker.kind == "side" and len(marker.entries) == 32


@pytest.mark.parametrize("base", ["line", "triangle", "quad"])
@pytest.mark.parametrize("tensor", [0, 1])
def test_cells_petsc_extruded(PETSc, base, tensor):
    """Extruded cells may have polytopes of their own, numbered another way."""
    transform = PETSc.DMPlexTransform().create(PETSc.COMM_SELF)
    dm = meshioplusplus.to_petsc_dmplex(_reference(base)).dm
    transform.setDM(dm)
    transform.setType("extrude")
    options = PETSc.Options("dm_plex_transform_extrude_")
    options["layers"], options["thickness"] = 2, 1.0
    options["use_tensor"], options["normal"] = tensor, "0,0,1"
    transform.setFromOptions()
    transform.setUp()
    mesh = meshioplusplus.from_petsc_dmplex(transform.apply(dm))
    kind = {"line": "quad", "triangle": "wedge", "quad": "hexahedron"}[base]
    assert {c.type for c in mesh.cells} == {kind}
    x = np.asarray(mesh.points)[np.concatenate([c.data for c in mesh.cells])]
    if base == "line":
        size = np.linalg.norm(np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 1]), axis=1)
        assert size.sum() / 2 == pytest.approx(np.ptp(mesh.points[:, 0]))
    else:
        assert meshioplusplus.mass_properties(mesh)["total"][
            "measure"
        ] == pytest.approx(1.0)


def test_poisson(PETSc):
    """P1 on our tetrahedra with PETSc's sections, labels and solver: the solution
    of a linear problem is exact at the vertices."""
    out = meshioplusplus.to_petsc_dmplex(_tagged(3), data=False)
    dm = out.dm
    dm.markBoundaryFaces("boundary", 1)
    dm.labelComplete(dm.getLabel("boundary"))
    dm.setNumFields(1)
    section = dm.createSection([1], [1, 0, 0, 0])
    dm.setLocalSection(section)
    matrix = dm.createMat()
    v0, v1 = dm.getDepthStratum(0)
    x = dm.getCoordinatesLocal().array.reshape(-1, 3)
    for c in range(*dm.getHeightStratum(0)):
        closure = dm.getTransitiveClosure(c)[0]
        rows = closure[(closure >= v0) & (closure < v1)] - v0
        jacobian = np.hstack([np.ones((4, 1)), x[rows]])
        gradients = np.linalg.inv(jacobian)[1:]
        volume = dm.computeCellGeometryFVM(c)[0]
        matrix.setValues(rows, rows, volume * gradients.T @ gradients, addv=True)
    matrix.assemble()
    exact = 1 + x @ [1.0, -2.0, 3.0]
    fixed = dm.getStratumIS("boundary", 1).getIndices()
    fixed = fixed[(fixed >= v0) & (fixed < v1)] - v0
    assert 0 < len(fixed) < len(x)
    solution, load = dm.createGlobalVec(), dm.createGlobalVec()
    solution.array[fixed] = exact[fixed]
    matrix.zeroRowsColumns(fixed.astype(PETSc.IntType), 1.0, solution, load)
    solver = PETSc.KSP().create(PETSc.COMM_SELF)
    solver.setOperators(matrix)
    solver.setTolerances(rtol=1e-12)
    solver.solve(load, solution)
    solution.setName("phi")
    back = meshioplusplus.from_petsc_dmplex(dm, [solution])
    np.testing.assert_allclose(back.point_data["phi"], exact, atol=1e-9)


@pytest.mark.parametrize("cell_type", ["tetra", "wedge"])
def test_two_ranks(tmp_path, cell_type):
    """Rank 0 has the mesh; after PETSc distributes it the pieces hold every cell
    once, with its labels, overlap or not."""
    pytest.importorskip("petsc4py")
    mpirun = shutil.which("mpirun")
    if mpirun is None:
        pytest.skip("no mpirun")
    script = tmp_path / "ranks.py"
    script.write_text(_RANKS.replace("CELL", cell_type))
    env = dict(
        os.environ,
        OMPI_ALLOW_RUN_AS_ROOT="1",
        OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1",
        OMPI_MCA_rmaps_base_oversubscribe="1",
        PRTE_MCA_rmaps_default_mapping_policy=":oversubscribe",
    )
    done = subprocess.run(
        [mpirun, "-n", "2", sys.executable, str(script)],
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert done.returncode == 0, done.stdout + done.stderr
    assert "all good" in done.stdout


_RANKS = """
import meshioplusplus as mio, numpy as np
from petsc4py import PETSc

comm = PETSc.COMM_WORLD
for overlap in (0, 1):
    mesh = None
    if comm.rank == 0:
        mesh = mio.box((4, 2, 2), cell_type="CELL")
        n = len(mesh.cells[0].data)
        mesh.regions = [
            mio.Region("half", "cell", np.arange(n // 2), tag=5),
            mio.Region("ends", "side", [[0, 0], [n - 1, 1]], tag=6),
        ]
    out = mio.to_petsc_dmplex(mesh, comm)
    out.dm.distribute(overlap=overlap)
    piece = mio.from_petsc_dmplex(out.dm, names=out.names)
    volume = mio.mass_properties(piece)["total"]["measure"]
    sizes = {r.name: len(r.entries) for r in piece.regions}
    rows = comm.tompi4py().gather((volume, len(piece.cells[0].data), sizes))
    if comm.rank == 0:
        assert abs(sum(r[0] for r in rows) - 1) < 1e-12, rows
        assert sum(r[1] for r in rows) == n and min(r[1] for r in rows) > 0, rows
        assert sum(r[2].get("half", 0) for r in rows) == n // 2, rows
        assert sum(r[2].get("ends", 0) for r in rows) >= 2, rows
if comm.rank == 0:
    print("all good")
"""
