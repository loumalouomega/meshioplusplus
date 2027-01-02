"""The DOLFINx bridge (roadmap 4.3): the payload anywhere, the rest where DOLFINx is."""

import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import Mesh, Region, _dolfinx
from meshioplusplus._interop import InteropError

TYPES = sorted(_dolfinx._CELLS)


def _reference(cell_type):
    """Two cells of ``cell_type`` that share a facet, with the nodes in place."""
    base = {
        "line": lambda: meshioplusplus.line(n=3),
        "triangle": lambda: meshioplusplus.rectangle((1, 1), cell_type="triangle"),
        "quad": lambda: meshioplusplus.rectangle((2, 1), cell_type="quad"),
        "tetra": lambda: meshioplusplus.box(cell_type="tetra"),
        "hexahedron": lambda: meshioplusplus.box((2, 1, 1)),
        "wedge": lambda: meshioplusplus.box((1, 1, 1), cell_type="wedge"),
        "pyramid": lambda: Mesh(
            [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1.0]],
            [("pyramid", [[0, 1, 2, 3, 4], [0, 3, 2, 1, 5]])],
        ),
    }
    linear = cell_type.rstrip("0123456789")
    mesh = base[linear]()
    if cell_type == "pyramid14":  # pyramid13 and the centre of the base
        mesh = meshioplusplus.convert_cells(mesh, "elevate")
        n = len(mesh.points)
        rows = np.asarray(mesh.cells[0].data)
        mesh = Mesh(
            np.vstack([mesh.points, [[0.5, 0.5, 0]]]),
            [("pyramid14", np.hstack([rows, np.full((2, 1), n)]))],
        )
    elif cell_type != linear:
        mesh = meshioplusplus.convert_cells(mesh, "elevate", full=True)
    mesh = Mesh(
        mesh.points,
        [(c.type, c.data) for c in mesh.cells if c.dim == mesh.cells[0].dim],
    )
    assert {c.type for c in mesh.cells} == {cell_type}
    return mesh


def _version(dolfinx):
    return tuple(int(n) for n in dolfinx.__version__.split(".")[:2])


def _tagged():
    mesh = meshioplusplus.box((2, 2, 2), cell_type="tetra")
    n = len(mesh.cells[0].data)
    points = np.asarray(mesh.points)
    top = [
        (c, f)
        for c, row in enumerate(np.asarray(mesh.cells[0].data).tolist())
        for f, corners in enumerate(_dolfinx._local_facets("tetra"))
        if (points[[row[i] for i in corners], 2] == 1).all()
    ]
    return Mesh(
        points,
        [("tetra", mesh.cells[0].data)],
        point_data={"T": points[:, 0] * 2 + 1, "u": points * [1, 2, 3]},
        cell_data={"rho": [np.arange(float(n))], "id": [np.arange(n)]},
        regions=[
            Region("left", "cell", np.arange(n // 2), dim=3, tag=7),
            Region("right", "cell", np.arange(n // 2, n)),
            Region("top", "side", top, tag=3),
        ],
    )


# --------------------------------------------------------------------------- #
# the payload: numpy alone                                                    #
# --------------------------------------------------------------------------- #
def test_payload_tags_and_names():
    payload = _dolfinx._to_dolfinx_payload(_tagged())
    assert payload.names == {"left": (3, 7), "right": (3, 8), "top": (2, 3)}
    assert set(payload.cell_tags) == {7, 8}
    assert payload.facets.shape == (8, 3)
    assert set(payload.facet_tags) == {3}
    assert (payload.points[payload.facets][:, :, 2] == 1).all()
    assert list(payload.point_data) == ["T", "u"]
    assert list(payload.cell_data) == ["rho"]
    assert any("cell_data:id was dropped" in note for note in payload.notes)


def test_payload_takes_facet_cells_as_facets():
    """A gmsh file's boundary is a block of lines or triangles, not a side region."""
    mesh = Mesh(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]],
        [("line", [[0, 1], [1, 2]]), ("triangle", [[0, 1, 2], [0, 2, 3]])],
        regions=[
            Region("wall", "cell", [0, 1], tag=2),
            Region("body", "cell", [2, 3], tag=2),
        ],
    )
    payload = _dolfinx._to_dolfinx_payload(mesh)
    assert payload.points.shape == (4, 2)  # z is zero everywhere
    assert payload.names == {"wall": (1, 2), "body": (2, 2)}
    assert payload.facets.tolist() == [[0, 1], [1, 2]]
    assert payload.cell_tags.tolist() == [2, 2]
    assert _dolfinx._to_dolfinx_payload(mesh, gdim=3).points.shape == (4, 3)


def test_payload_says_which_region_an_overlap_keeps():
    mesh = _tagged()
    mesh.regions.append(Region("all", "cell", np.arange(48)))
    mesh.regions.append(Region("corner", "point", [0]))
    payload = _dolfinx._to_dolfinx_payload(mesh)
    assert any("of region 'all' keep the tag" in note for note in payload.notes)
    assert any("point region 'corner'" in note for note in payload.notes)
    assert payload.cell_tags[0] == 7


@pytest.mark.parametrize(
    "mesh, words",
    [
        (Mesh([[0.0, 0, 0]], []), "no cells"),
        (
            Mesh(
                np.zeros((5, 3)),
                [("triangle", [[0, 1, 2]]), ("quad", [[0, 1, 2, 3]])],
            ),
            "quad, triangle; convert_cells",
        ),
        (Mesh(np.zeros((8, 3)), [("quad8", [list(range(8))])]), "full=True"),
        (Mesh(np.zeros((10, 3)), [("triangle10", [list(range(10))])]), "triangle10"),
    ],
)
def test_payload_refuses_by_name(mesh, words):
    with pytest.raises(InteropError, match=words):
        _dolfinx._to_dolfinx_payload(mesh)


def test_missing_dolfinx_names_where_to_get_it():
    if _dolfinx.has_dolfinx():
        pytest.skip("DOLFINx is installed")
    with pytest.raises(ImportError, match="conda-forge fenics-dolfinx"):
        meshioplusplus.to_dolfinx(_tagged())


# --------------------------------------------------------------------------- #
# gated                                                                       #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("cell_type", TYPES)
def test_node_order_is_dolfinx_own(cell_type):
    """The table is DOLFINx's, and each node is where basix has it."""
    dolfinx = pytest.importorskip("dolfinx")
    import basix
    import basix.ufl
    from dolfinx.io.utils import cell_perm_vtk

    cell, degree, perm = _dolfinx._CELLS[cell_type]
    kind = getattr(dolfinx.mesh.CellType, cell)
    try:
        assert tuple(cell_perm_vtk(kind, len(perm))) == perm
    except RuntimeError:  # DOLFINx 0.10 knows no order-2 prism or pyramid
        assert cell in ("prism", "pyramid") and degree == 2

    mesh = _reference(cell_type)
    element = basix.ufl.element(
        "Lagrange", cell, degree, lagrange_variant=basix.LagrangeVariant.equispaced
    )
    reference = element.basix_element.points
    corners = basix.geometry(basix.CellType[cell])
    for row in np.asarray(mesh.cells[0].data):
        nodes = np.asarray(mesh.points)[row[list(perm)]]
        # the cells here are affine, so the corners say where every node is
        one = np.ones((len(corners), 1))
        affine = np.linalg.lstsq(
            np.hstack([corners, one]), nodes[: len(corners)], rcond=None
        )[0]
        ones = np.ones((len(reference), 1))
        np.testing.assert_allclose(
            np.hstack([reference, ones]) @ affine, nodes, atol=1e-12
        )


@pytest.mark.parametrize("cell_type", TYPES)
def test_round_trip_of_every_cell_type(cell_type):
    dolfinx = pytest.importorskip("dolfinx")
    if cell_type == "wedge18" and _version(dolfinx) < (0, 11):
        with pytest.raises(InteropError, match="crashes on"):
            meshioplusplus.to_dolfinx(_reference(cell_type))
        return
    mesh = _reference(cell_type)
    mesh.point_data["f"] = np.sin(np.arange(float(len(mesh.points))))
    mesh.cell_data["c"] = [np.arange(float(len(c.data))) for c in mesh.cells]
    result = meshioplusplus.to_dolfinx(mesh)
    assert result.mesh.topology.index_map(result.mesh.topology.dim).size_local == len(
        mesh.cells[0].data
    )
    back = meshioplusplus.from_dolfinx(result)
    dim = back.points.shape[1]
    np.testing.assert_array_equal(back.points, np.asarray(mesh.points)[:, :dim])
    assert back.cells[0].type == cell_type
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    np.testing.assert_allclose(back.point_data["f"], mesh.point_data["f"], atol=1e-14)
    np.testing.assert_array_equal(back.cell_data["c"][0], mesh.cell_data["c"][0])


def test_tags_and_functions():
    pytest.importorskip("dolfinx")
    import dolfinx.fem
    import ufl

    mesh = _tagged()
    out = meshioplusplus.to_dolfinx(mesh)
    ds = ufl.Measure("ds", domain=out.mesh, subdomain_data=out.facet_tags)
    dx = ufl.Measure("dx", domain=out.mesh, subdomain_data=out.cell_tags)

    def integral(form):
        return dolfinx.fem.assemble_scalar(dolfinx.fem.form(form))

    one = dolfinx.fem.Constant(out.mesh, 1.0)
    assert integral(one * ds(out.names["top"][1])) == pytest.approx(1.0)
    left = integral(one * dx(out.names["left"][1]))
    right = integral(one * dx(out.names["right"][1]))
    assert left + right == pytest.approx(1.0)
    assert left == pytest.approx(
        meshioplusplus.mass_properties(mesh, region="left")["total"]["measure"]
    )
    # T = 2x + 1 and u = (x, 2y, 3z)
    assert integral(out.functions["T"] * ufl.dx) == pytest.approx(2.0)
    assert integral(ufl.div(out.functions["u"]) * ufl.dx) == pytest.approx(6.0)
    assert integral(out.functions["rho"] * ufl.dx) == pytest.approx(47 / 2)

    back = meshioplusplus.from_dolfinx(out)
    assert {(r.name, r.kind, r.tag) for r in back.regions} == {
        ("left", "cell", 7),
        ("right", "cell", 8),
        ("top", "side", 3),
    }
    for region in back.regions:
        entries = next(r.entries for r in mesh.regions if r.name == region.name)
        np.testing.assert_array_equal(region.entries, entries)
    np.testing.assert_allclose(back.point_data["u"], mesh.point_data["u"], atol=1e-14)
    np.testing.assert_array_equal(back.cell_data["rho"][0], mesh.cell_data["rho"][0])


@pytest.mark.parametrize("cell_type", ["hexahedron27", "quad9", "triangle6"])
def test_second_order_facet_tags(cell_type):
    pytest.importorskip("dolfinx")

    mesh = _reference(cell_type)
    mesh.regions = [Region("side", "side", [[0, 0]], tag=5)]
    out = meshioplusplus.to_dolfinx(mesh)
    assert out.facet_tags.values.tolist() == [5]
    back = meshioplusplus.from_dolfinx(out)
    assert back.regions[0].entries.tolist() == [[0, 0]]


def test_two_ranks(tmp_path):
    """Rank 0 has the mesh; the pieces hold every cell once, with its tag."""
    pytest.importorskip("dolfinx")
    mpirun = shutil.which("mpirun")
    if mpirun is None:
        pytest.skip("no mpirun")
    script = tmp_path / "ranks.py"
    script.write_text(_RANKS)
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
import dolfinx.fem, ufl
from mpi4py import MPI

comm = MPI.COMM_WORLD
mesh = None
if comm.rank == 0:
    mesh = mio.box((4, 4, 4), cell_type="tetra")
    n = len(mesh.cells[0].data)
    mesh.point_data["x"] = mesh.points[:, 0].copy()
    mesh.cell_data["c"] = [np.arange(float(n))]
    mesh.regions = [
        mio.Region("half", "cell", np.arange(n // 2), tag=4),
        mio.Region("some", "side", [[0, 0], [n - 1, 0]], tag=6),
    ]
out = mio.to_dolfinx(mesh, comm)
total = lambda v: comm.allreduce(v, MPI.SUM)
integral = lambda f: total(dolfinx.fem.assemble_scalar(dolfinx.fem.form(f)))
back = mio.from_dolfinx(out)
n = 384
assert abs(integral(out.functions["x"] * ufl.dx) - 0.5) < 1e-12
assert abs(integral(out.functions["c"] * ufl.dx) - (n - 1) / 2) < 1e-9
assert total(len(back.cells[0].data)) == n
np.testing.assert_allclose(back.point_data["x"], back.points[:, 0], atol=1e-14)
cells = comm.allgather(back.cell_data["c"][0])
assert sorted(np.concatenate(cells)) == list(range(n))
half = [r for r in back.regions if r.name == "half"]
found = back.cell_data["c"][0][half[0].entries] if half else np.empty(0)
assert sorted(np.concatenate(comm.allgather(found))) == list(range(n // 2))
assert out.names == {"half": (3, 4), "some": (2, 6)}
if comm.rank == 0:
    print("all good")
"""


def test_a_dolfinx_mesh_of_its_own():
    """Not made by to_dolfinx: a built-in mesh with a function of another space."""
    pytest.importorskip("dolfinx")
    import dolfinx.fem
    import dolfinx.mesh
    from mpi4py import MPI

    cube = dolfinx.mesh.create_unit_cube(MPI.COMM_SELF, 2, 2, 2)
    space = dolfinx.fem.functionspace(cube, ("Lagrange", 2))
    f = dolfinx.fem.Function(space, name="f")
    f.interpolate(lambda x: x[0] + 2 * x[1])
    mesh = meshioplusplus.from_dolfinx(cube, [f])
    assert (len(mesh.points), len(mesh.cells[0].data)) == (27, 48)
    assert meshioplusplus.compute_stats(mesh)["signed_volume"] != 0
    np.testing.assert_allclose(
        mesh.point_data["f"], mesh.points[:, 0] + 2 * mesh.points[:, 1], atol=1e-14
    )
