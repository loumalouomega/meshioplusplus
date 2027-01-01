"""LS-DYNA d3plot state databases: both engines, lasso-python's real test
families, two trimmed LS-DYNA families from Ansys' example data (SPH and
erosion) and the families ``tools/gen_d3plot_reference.py`` writes with
lasso-python, every state checked against lasso-python's own reading (frozen
in ``lasso_reference.npz``); airbags and rigid roads on a file built here."""

import pathlib
import shutil
import struct

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus.lsdyna_d3plot import _d3plot as py_d3plot

MESHES = pathlib.Path(__file__).parent / "meshes" / "lsdyna_d3plot"
FAMILIES = sorted(MESHES.glob("*/*/d3plot"))
REFERENCE = MESHES / "lasso_reference.npz"
SHELL_SOLID = MESHES / "generated" / "shell_solid" / "d3plot"


def _id(path):
    return f"{path.parent.parent.name}/{path.parent.name}"


@pytest.mark.parametrize("reader", [_core.lsdyna_d3plot_read, py_d3plot.read])
@pytest.mark.parametrize(
    "family_word,width", [(23, 9), (40, 9), (28, 6), (31, 5), (37, 2)]
)
@pytest.mark.parametrize("part", [False, True])
@pytest.mark.parametrize("endian", ["<", ">"])
def test_int64_min_connectivity_and_parts_are_read_errors(
    tmp_path, reader, family_word, width, part, endian
):
    header = [0] * 64
    header[11], header[15], header[16], header[51] = 1, 4, 1, 1
    header[family_word] = 1
    row = [1] * width
    row[-1 if part else 0] = -(1 << 63)
    path = tmp_path / "d3plot"
    flags = struct.pack(endian + "11q", 11, *([0] * 10)) if family_word == 37 else b""
    path.write_bytes(
        struct.pack(endian + "64q", *header)
        + flags
        + struct.pack(endian + "3d", 0, 0, 0)
        + struct.pack(endian + f"{width}q", *row)
    )
    with pytest.raises(meshioplusplus.ReadError, match="one-based index"):
        reader(str(path))  # native entry point, no fallback to hide an overflow


@pytest.mark.parametrize("reader", [_core.lsdyna_d3plot_read, py_d3plot.read])
@pytest.mark.parametrize(
    "first,count", [(-(1 << 63), 1), (1, (1 << 63) - 1), (1, -1), (3, 1), (0, 1)]
)
def test_airbag_particle_range_is_checked_before_iteration(
    tmp_path, reader, first, count
):
    header = [0] * 64
    header[11], header[15], header[54] = 1, 4, 1
    path = tmp_path / "d3plot"
    path.write_bytes(
        struct.pack("<64q", *header)
        + struct.pack("<4q", 4, 0, 2, 0)  # geometry, variables, particles, state
        + struct.pack("<4q", 1, 1, 1, 1)  # variable types
        + bytes(4 * 8 * 8)  # four eight-character names, one character per word
        + struct.pack("<4q", first, count, 77, 1)
    )
    with pytest.raises(meshioplusplus.ReadError, match="outside the particle table"):
        reader(str(path))


@pytest.fixture(params=["core", "python"])
def engine(request):
    if request.param == "core":
        return meshioplusplus.lsdyna_d3plot
    return py_d3plot


def _same(a, b):
    np.testing.assert_array_equal(a.points, b.points)
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for x, y in zip(a.cells, b.cells):
        np.testing.assert_array_equal(x.data, y.data)
    for mine, theirs in ((a.point_data, b.point_data), (a.field_data, b.field_data)):
        assert sorted(mine) == sorted(theirs)
        for name in mine:
            assert np.asarray(mine[name]).dtype == np.asarray(theirs[name]).dtype
            np.testing.assert_array_equal(mine[name], theirs[name])
    assert sorted(a.cell_data) == sorted(b.cell_data)
    for name in a.cell_data:
        for x, y in zip(a.cell_data[name], b.cell_data[name]):
            assert x.dtype == y.dtype
            np.testing.assert_array_equal(x, y)
    assert sorted(
        (r.kind, r.name, r.dim, r.tag, tuple(r.entries)) for r in a.regions
    ) == sorted((r.kind, r.name, r.dim, r.tag, tuple(r.entries)) for r in b.regions)


@pytest.mark.parametrize("path", FAMILIES, ids=[_id(p) for p in FAMILIES])
@pytest.mark.parametrize("step", [0, 1, -1])
def test_engines_agree_on_every_family(path, step):
    step = min(step, len(py_d3plot.time_values(path)) - 1)
    _same(
        meshioplusplus.lsdyna_d3plot.read(path, time_step=step),
        py_d3plot.read(path, time_step=step),
    )


@pytest.mark.parametrize("path", FAMILIES, ids=[_id(p) for p in FAMILIES])
def test_every_state_matches_lasso(engine, path):
    """The done-when: displacement, plastic strain, stress and deletion match
    lasso-python on every state (the generated shell + solid families delete
    shells and a solid along the way)."""
    ref = np.load(REFERENCE)
    key = _id(path)
    times = engine.time_values(path)
    np.testing.assert_allclose(times, ref[f"{key}:times"], rtol=1e-7)
    coords = ref[f"{key}:coords"].astype(np.float64)
    for step in range(len(times)):
        mesh = engine.read(path, time_step=step)
        np.testing.assert_array_equal(mesh.points, coords)
        if f"{key}:disp" in ref:
            np.testing.assert_array_equal(
                mesh.point_data["displacement"],
                ref[f"{key}:disp"][step].astype(np.float64) - coords,
            )
        for family, cell_types in (
            (
                "solid",
                {
                    "hexahedron",
                    "wedge",
                    "tetra",
                    "pyramid",
                    "tetra10",
                    "hexahedron20",
                    "hexahedron27",
                },
            ),
            ("shell", {"quad", "triangle", "quad8"}),
        ):
            if f"{key}:{family}_ids" not in ref or len(ref[f"{key}:{family}_ids"]) == 0:
                continue
            by_eid = {}
            for b, cells in enumerate(mesh.cells):
                if cells.type not in cell_types:
                    continue
                for i, e in enumerate(mesh.cell_data["lsdyna:eid"][b].tolist()):
                    by_eid[e] = (b, i)
            order = [by_eid[int(e)] for e in ref[f"{key}:{family}_ids"]]
            if f"{key}:{family}_eps" in ref:
                expected = ref[f"{key}:{family}_eps"][step]
                expected = expected.reshape(len(order), -1)
                got = np.array(
                    [mesh.cell_data["effective_plastic_strain"][b][i] for b, i in order]
                ).reshape(len(order), -1)
                np.testing.assert_array_equal(got[:, : expected.shape[1]], expected)
            if f"{key}:{family}_stress" in ref:
                expected = ref[f"{key}:{family}_stress"][step]
                n, p, w = expected.shape
                layout = mesh.field_data.get(
                    "lsdyna_d3plot:layout:stress", np.array([1, 6])
                )
                got = np.array([mesh.cell_data["stress"][b][i] for b, i in order])
                got = got.reshape(n, layout[0], layout[1])[:, :p, :w]
                np.testing.assert_array_equal(got, expected)
            if f"{key}:{family}_alive" in ref:
                expected = (ref[f"{key}:{family}_alive"][step] != 0).astype(np.int8)
                got = np.array([mesh.cell_data["lsdyna:alive"][b][i] for b, i in order])
                np.testing.assert_array_equal(got, expected)


def test_shell_solid_family_deletes_and_yields(engine):
    first = engine.read(SHELL_SOLID, time_step=0)
    last = engine.read(SHELL_SOLID, time_step=-1)
    assert [c.type for c in first.cells] == [
        "hexahedron",
        "wedge",
        "tetra",
        "line",
        "quad",
        "triangle",
    ]
    alive = np.concatenate(last.cell_data["lsdyna:alive"])
    assert alive.dtype == np.int8
    assert alive.sum() == len(alive) - 4  # three shells and the tetrahedron
    eps = np.concatenate([a[:, 0] for a in last.cell_data["effective_plastic_strain"]])
    assert np.nanmax(eps) > 0.0
    assert not np.any(np.concatenate(first.cell_data["lsdyna:alive"]) == 0)
    names = {r.name: r.tag for r in first.regions}
    assert names == {"block": 100, "plate": 200, "struts": 300}
    np.testing.assert_array_equal(
        last.field_data["lsdyna_d3plot:layout:stress"], [3, 6]
    )
    assert last.field_data["meshio:time"][0] == pytest.approx(3.0e-3)


def test_precision_and_splitting_do_not_change_the_reading(engine):
    single = engine.read(SHELL_SOLID, time_step=2)
    split = engine.read(
        MESHES / "generated" / "shell_solid_split" / "d3plot", time_step=2
    )
    double = engine.read(
        MESHES / "generated" / "shell_solid_double" / "d3plot", time_step=2
    )
    _same(single, split)
    # double precision carries more digits of the same (float32-born) values
    np.testing.assert_allclose(
        double.point_data["displacement"],
        single.point_data["displacement"],
        rtol=1e-6,
        atol=1e-7,
    )


def test_sequence_metadata_and_family_glob(tmp_path):
    folder = MESHES / "generated" / "shell_solid_split"
    times = meshioplusplus.read_metadata(folder / "d3plot")["time_values"]
    assert len(times) == 4
    assert _core.read_metadata(str(folder / "d3plot"))["time_values"] == times
    entries = meshioplusplus.sequence_entries(str(folder / "d3plot*"))
    assert [e["step"] for e in entries] == [0, 1, 2, 3]
    assert {pathlib.Path(e["path"]).name for e in entries} == {"d3plot"}


def test_selective_read(engine):
    mesh = engine.read(SHELL_SOLID, arrays=["displacement"], time_step=1)
    assert "displacement" in mesh.point_data and "stress" not in mesh.cell_data
    bare = engine.read(SHELL_SOLID, points_only=True)
    assert "displacement" not in bare.point_data
    assert "meshio:time" in bare.field_data


def test_found_by_name_and_by_content(tmp_path):
    assert meshioplusplus.read(SHELL_SOLID).cells
    path = tmp_path / "crash.bin"
    shutil.copy(SHELL_SOLID, path)
    assert meshioplusplus.sniff_format(path) == "lsdyna_d3plot"
    assert _core.sniff_format(str(path)) == "lsdyna_d3plot"
    big = MESHES / "generated" / "shell_solid_double" / "d3plot"
    assert _core.sniff_format(str(big)) == "lsdyna_d3plot"


def test_a_family_member_is_refused_by_name(engine):
    member = MESHES / "generated" / "shell_solid_split" / "d3plot02"
    with pytest.raises(meshioplusplus.ReadError, match="open the base file"):
        engine.read(member)
    with pytest.raises(meshioplusplus.ReadError, match="open the base file"):
        meshioplusplus.read(member)


def test_truncated_family_is_refused(engine, tmp_path):
    data = SHELL_SOLID.read_bytes()
    path = tmp_path / "d3plot"
    path.write_bytes(data[:300])
    with pytest.raises(meshioplusplus.ReadError):
        engine.read(path)


def test_refused_features_are_named(engine, tmp_path):
    data = bytearray(SHELL_SOLID.read_bytes())
    path = tmp_path / "d3plot"
    femzip = bytearray(data)
    femzip[51 * 4 : 52 * 4] = (76_893_465).to_bytes(4, "little")
    path.write_bytes(bytes(femzip))
    with pytest.raises(meshioplusplus.ReadError, match="femzip"):
        engine.read(path)
    intfor = bytearray(data)
    intfor[11 * 4 : 12 * 4] = (4).to_bytes(4, "little")
    path.write_bytes(bytes(intfor))
    with pytest.raises(meshioplusplus.ReadError, match="intfor"):
        engine.read(path)


def test_d3part_reads_as_a_d3plot(engine, tmp_path):
    """A d3part (file type 5, the parts a *DATABASE_BINARY_D3PART selects)
    has the d3plot's layout."""
    for member in SHELL_SOLID.parent.iterdir():
        data = bytearray(member.read_bytes())
        if member.name == "d3plot":
            data[11 * 4 : 12 * 4] = (5).to_bytes(4, "little")
        (tmp_path / member.name.replace("d3plot", "d3part")).write_bytes(bytes(data))
    part = tmp_path / "d3part"
    assert meshioplusplus.sniff_format(part) == "lsdyna_d3plot"
    for step in (0, -1):
        _same(
            engine.read(part, time_step=step), engine.read(SHELL_SOLID, time_step=step)
        )


BIRD = MESHES / "dyna" / "bird_strike" / "d3plot"
PROJECTILE = MESHES / "dyna" / "projectile" / "d3plot"
QUADRATIC = MESHES / "generated" / "quadratic_rigid" / "d3plot"


def test_sph_particles_match_lasso(engine):
    """SPH particles (a bird strike: 701 particles on composite shells) are
    vertices with their variables, as lasso-python reads them; the element
    deletion flags come before them in a state."""
    ref = np.load(REFERENCE)
    mesh = engine.read(BIRD)
    b = [c.type for c in mesh.cells].index("vertex")
    np.testing.assert_array_equal(
        mesh.cells[b].data[:, 0], ref["dyna/bird_strike:sph_nodes"]
    )
    for ours, theirs in (
        ("sph_radius", "sph_radius"),
        ("sph_pressure", "sph_pressure"),
        ("stress", "sph_stress"),
        ("effective_plastic_strain", "sph_eps"),
        ("density", "sph_density"),
        ("internal_energy", "sph_internal_energy"),
        ("sph_neighbors", "sph_neighbors"),
        ("strain", "sph_strain"),
        ("strain_rate", "sph_strainrate"),
        ("mass", "sph_mass"),
    ):
        expected = ref["dyna/bird_strike:" + theirs][0]
        width = int(np.prod(expected.shape[1:]))
        got = mesh.cell_data[ours][b].reshape(len(expected), -1)[:, :width]
        np.testing.assert_array_equal(got.reshape(expected.shape), expected)
    np.testing.assert_array_equal(
        mesh.cell_data["lsdyna:alive"][b] == 0, ref["dyna/bird_strike:sph_deletion"][0]
    )
    shells = np.concatenate(
        [
            a
            for a, c in zip(mesh.cell_data["lsdyna:alive"], mesh.cells)
            if c.type != "vertex"
        ]
    )
    assert (shells == 1).all()


def test_erosion_of_a_real_run(engine):
    """The projectile family: elements eroded by LS-DYNA (18, then 614)."""
    dead = [
        int(
            (
                np.concatenate(
                    engine.read(PROJECTILE, time_step=k).cell_data["lsdyna:alive"]
                )
                == 0
            ).sum()
        )
        for k in range(2)
    ]
    assert dead == [18, 614]


def test_quadratic_solids_and_rigid_bodies(engine):
    """20- and 27-node hexahedra in VTK's node order (LS-DYNA's), and the
    motion of a rigid body, as lasso-python wrote them."""
    ref = np.load(REFERENCE)
    mesh = engine.read(QUADRATIC, time_step=-1)
    assert [(c.type, c.data.tolist()) for c in mesh.cells] == [
        ("hexahedron20", [list(range(20))]),
        ("hexahedron27", [list(range(20, 47))]),
    ]
    # the edge nodes are the edges' midpoints, the face nodes the faces' centres
    pts = mesh.points
    hex27 = pts[20:47]
    np.testing.assert_allclose(hex27[8], (hex27[0] + hex27[1]) / 2)
    np.testing.assert_allclose(hex27[20], hex27[[0, 3, 7, 4]].mean(0))
    np.testing.assert_allclose(hex27[26], hex27[:8].mean(0))
    assert mesh.field_data["lsdyna:rigid_body_part"].tolist() == [20]
    for ours, theirs in (
        ("coordinates", "rigid_coordinates"),
        ("rotation", "rigid_rotation"),
        ("velocity", "rigid_velocity"),
        ("rotational_velocity", "rigid_rot_velocity"),
        ("acceleration", "rigid_acceleration"),
        ("rotational_acceleration", "rigid_rot_acceleration"),
    ):
        np.testing.assert_array_equal(
            mesh.field_data["lsdyna:rigid_body_" + ours],
            ref["generated/quadratic_rigid:" + theirs][-1],
        )


def _particles_family():
    """One shell on nodes 1-4 (part 1), SPH particles on nodes 5 and 6
    (material 2), an airbag (id 77) of two particles, a one-segment rigid road
    (id 9) and a reduced rigid body: NDIM 9, two states, laid out as the
    database manual (and lasso-python's reader) says. lasso-python cannot
    write airbags or roads, and no real file with them was available."""
    out = []

    def i(v):
        out.append(struct.pack("<i", v))

    def f(v):
        out.append(struct.pack("<f", v))

    head = {11: 1, 15: 9, 16: 6, 17: 6, 20: 1, 31: 1, 32: 1, 33: 7, 36: -10001}
    head.update({37: 2, 43: 1000, 44: 1000, 51: 2, 54: 1})
    for k in range(64):
        if k < 10:
            out.append(b"    ")
        elif k == 14:
            f(971.0)
        else:
            i(head.get(k, 0))
    for v in (11, 1, 1, 6, 1, 1, 1, 1, 0, 1, 0):  # SPH flags
        i(v)
    for v in (4, 5, 2, 2):  # airbag: geometry, particle, bag variables, particles
        i(v)
    names = ["Start", "Npart", "Bag ID", "NGas", "GasC ID", "Pos x", "Pos y"]
    names += ["Pos z", "Mass", "Act Gas", "Bag Vol"]
    for t in (1, 1, 1, 1, 1, 2, 2, 2, 2, 1, 2):
        i(t)
    for name in names:
        for c in name.ljust(8)[:8]:
            i(ord(c))
    coords = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (5, 0, 0), (6, 0, 0)]
    for c in coords:
        for x in c:
            f(x)
    for v in (1, 2, 3, 4, 1):  # the shell
        i(v)
    for v in (1, 2, 1, 5, 0):  # a rigid body: part 2, node 5, no active node
        i(v)
    for v in (5, 2, 6, 2):  # SPH (node, material)
        i(v)
    for v in (1, 2, 77, 1):  # airbag 77: particles 1..2
        i(v)
    for v in (4, 1, 1, 1, 101, 102, 103, 104):  # road nodes
        i(v)
    for c in ((0, 0, -1), (2, 0, -1), (2, 2, -1), (0, 2, -1)):
        for x in c:
            f(x)
    for v in (9, 1, 101, 102, 103, 104):  # road 9, one segment
        i(v)
    f(-999999.0)
    for k in range(2):
        f(0.5 * k)
        for c in coords:
            f(c[0])
            f(c[1])
            f(c[2] + 0.1 * k)
        for c in range(6):
            f(10.0 * k + c)
        f(0.25 * k)
        f(1.0)  # the shell lives
        for p in range(2):  # SPH: material (negative once deleted), variables
            f(-2.0 if (k == 1 and p == 1) else 2.0)
            for v in range(13):
                f(100.0 * k + 10.0 * p + v)
        i(2 if k == 0 else 1)  # airbag: active gas (an integer), volume
        f(3.0 + k)
        for p in range(2):  # particles: gas id (an integer), x, y, z, mass
            i(1)
            f(10.0 + p)
            f(20.0 + k)
            f(30.0)
            f(0.5 + p)
        for v in (0.0, 0.0, -0.1 * k, 0.0, 0.0, -1.0):  # road: displacement, velocity
            f(v)
        for v in range(12):  # rigid body: coordinates, rotation
            f(k + v / 10.0)
    return b"".join(out)


def test_airbags_rigid_roads_and_sph_deletion(engine, tmp_path):
    path = tmp_path / "d3plot"
    path.write_bytes(_particles_family())
    mesh = engine.read(path, time_step=1)
    assert [(c.type, c.data.tolist()) for c in mesh.cells] == [
        ("quad", [[0, 1, 2, 3]]),
        ("vertex", [[4], [5]]),  # SPH
        ("vertex", [[6], [7]]),  # airbag particles
        ("quad", [[8, 9, 10, 11]]),  # the road
    ]
    np.testing.assert_allclose(mesh.points[6:8], [[10, 21, 30], [11, 21, 30]])
    np.testing.assert_allclose(mesh.points[8], [0, 0, -1])
    assert np.isnan(mesh.point_data["displacement"][6:]).all()
    assert [a.tolist() for a in mesh.cell_data["lsdyna:alive"]] == [
        [1],
        [1, 0],
        [1, 1],
        [1],
    ]
    assert [a.tolist() for a in mesh.cell_data["lsdyna:part"]] == [
        [1],
        [2, 2],
        [77, 77],
        [9],
    ]
    np.testing.assert_array_equal(mesh.cell_data["sph_radius"][1], [100.0, 110.0])
    np.testing.assert_array_equal(mesh.cell_data["airbag_gasc_id"][2], [1.0, 1.0])
    np.testing.assert_array_equal(mesh.cell_data["airbag_mass"][2], [0.5, 1.5])
    assert mesh.field_data["lsdyna:airbag:act_gas"].tolist() == [1.0]
    assert mesh.field_data["lsdyna:airbag:bag_vol"].tolist() == [4.0]
    np.testing.assert_allclose(mesh.field_data["lsdyna:road_velocity"], [[0, 0, -1]])
    np.testing.assert_allclose(
        mesh.field_data["lsdyna:rigid_body_coordinates"], [[1.0, 1.1, 1.2]], rtol=1e-6
    )
    assert "lsdyna:rigid_body_velocity" not in mesh.field_data  # reduced (NDIM 9)
    names = {r.name: r.entries.tolist() for r in mesh.regions}
    assert names == {
        "Part 1": [0],
        "Part 2": [1, 2],
        "Airbag 77": [3, 4],
        "Rigid road 9": [5],
    }


# -- writing -----------------------------------------------------------------

from meshioplusplus.lsdyna_d3plot import _write as py_write  # noqa: E402


def _model(nstates=1):
    """Solids (8-point stress), a beam and shells (2 layers) in two parts."""
    rng = np.random.default_rng(3)
    points = np.array(
        [
            [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
            [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
            [2, 0, 0], [2, 1, 0], [0.5, 0.5, 2],
        ],
        dtype=float,
    )  # fmt: skip
    cells = [
        ("hexahedron", np.arange(8)[None]),
        ("wedge", np.array([[0, 1, 2, 4, 5, 6]])),
        ("line", np.array([[0, 1], [1, 2]])),
        ("quad", np.array([[1, 8, 9, 2]])),
        ("triangle", np.array([[0, 1, 2]])),
    ]
    steps = []
    for k in range(nstates):
        mesh = meshioplusplus.Mesh(points, cells)
        mesh.point_data["displacement"] = rng.random((11, 3)) * 0.1 * (k + 1)
        mesh.point_data["velocity"] = rng.random((11, 3))
        mesh.cell_data["stress"] = [
            rng.random((1, 48)),
            rng.random((1, 6)),
            np.zeros((2, 6)),
            rng.random((1, 12)),
            rng.random((1, 12)),
        ]
        mesh.cell_data["effective_plastic_strain"] = [
            rng.random((1, 8)),
            rng.random((1, 1)),
            np.zeros((2, 1)),
            rng.random((1, 2)),
            rng.random((1, 2)),
        ]
        mesh.cell_data["beam_axial_force"] = [
            np.zeros(1), np.zeros(1), np.array([1.5, 2.5]), np.zeros(1), np.zeros(1)
        ]  # fmt: skip
        mesh.cell_data["lsdyna:alive"] = [
            np.array([1], np.int8), np.array([0], np.int8), np.array([1, 0], np.int8),
            np.array([1], np.int8), np.array([k % 2], np.int8),
        ]  # fmt: skip
        mesh.field_data["lsdyna_d3plot:layout:stress"] = np.array([2, 6])
        mesh.field_data["global_kinetic_energy"] = np.array([3.5 + k])
        mesh.field_data["meshio:time"] = np.array([0.125 * k])
        mesh.regions = [
            meshioplusplus.Region("bricks", "cell", np.array([0, 1]), dim=3, tag=3),
            meshioplusplus.Region("skin", "cell", np.array([4, 5]), dim=2, tag=9),
        ]
        steps.append((0.125 * k, mesh))
    return steps


def _family(path):
    return sorted(p.name for p in path.parent.iterdir() if p.name.startswith(path.name))


def test_written_state_engines_agree_and_round_trip(tmp_path):
    ((_, mesh),) = _model()
    core, twin = tmp_path / "core" / "d3plot", tmp_path / "twin" / "d3plot"
    core.parent.mkdir()
    twin.parent.mkdir()
    _core.lsdyna_d3plot_write(str(core), mesh)
    py_write.write(str(twin), mesh)
    assert core.read_bytes() == twin.read_bytes()
    assert meshioplusplus.sniff_format(str(core)) == "lsdyna_d3plot"
    for read in (meshioplusplus.read, py_d3plot.read):
        back = read(str(core))
        assert [c.type for c in back.cells] == [
            "hexahedron",
            "wedge",
            "line",
            "quad",
            "triangle",
        ]
        np.testing.assert_allclose(back.points, mesh.points, atol=1e-6)
        np.testing.assert_allclose(
            back.point_data["displacement"], mesh.point_data["displacement"], atol=1e-6
        )
        np.testing.assert_allclose(
            back.point_data["velocity"], mesh.point_data["velocity"], atol=1e-6
        )
        np.testing.assert_allclose(
            back.cell_data["stress"][0], mesh.cell_data["stress"][0], atol=1e-6
        )
        np.testing.assert_allclose(
            back.cell_data["stress"][3][:, :12], mesh.cell_data["stress"][3], atol=1e-6
        )
        np.testing.assert_array_equal(back.cell_data["lsdyna:alive"][2], [1, 0])
        np.testing.assert_allclose(back.cell_data["beam_axial_force"][2], [1.5, 2.5])
        assert back.field_data["global_kinetic_energy"][0] == pytest.approx(3.5)
        assert sorted((r.name, r.tag) for r in back.regions) == [
            ("Part 10", 10),
            ("bricks", 3),
            ("skin", 9),
        ]
        assert back.cell_data["lsdyna:part"][0][0] == 3


def test_written_family_splits_by_size_and_replaces_stale_members(tmp_path):
    steps = _model(5)
    folder = tmp_path / "run"
    folder.mkdir()
    stale = folder / "d3plot99"
    stale.write_bytes(b"\x01" * 16)
    paths = {}
    for name, factory in (
        ("core", lambda p: meshioplusplus.lsdyna_d3plot.SeriesWriter(p, 1500)),
        ("twin", lambda p: py_write.SeriesWriter(p, 1500)),
    ):
        target = tmp_path / name
        target.mkdir()
        stale_copy = target / "d3plot99"
        stale_copy.write_bytes(b"\x01" * 16)
        with factory(str(target / "d3plot")) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        paths[name] = target
    names = _family(paths["core"] / "d3plot")
    assert names == _family(paths["twin"] / "d3plot")
    assert len(names) > 1 and "d3plot99" not in names
    for name in names:
        assert (paths["core"] / name).read_bytes() == (
            paths["twin"] / name
        ).read_bytes()
    times = meshioplusplus.lsdyna_d3plot.time_values(str(paths["core"] / "d3plot"))
    assert times == pytest.approx([0.125 * k for k in range(5)])
    back = meshioplusplus.read(str(paths["core"] / "d3plot"), time_step=3)
    np.testing.assert_allclose(
        back.point_data["displacement"],
        steps[3][1].point_data["displacement"],
        atol=1e-6,
    )


def test_written_series_via_write_sequence_and_refusals(tmp_path):
    steps = _model(3)
    target = tmp_path / "d3plot"
    meshioplusplus.write_sequence(target, steps, file_format="lsdyna_d3plot")
    assert len(meshioplusplus.lsdyna_d3plot.time_values(str(target))) == 3
    other = _model()[0][1]
    other.cells = other.cells[:2]
    for writer in (meshioplusplus.lsdyna_d3plot.SeriesWriter, py_write.SeriesWriter):
        w = writer(str(tmp_path / "bad" / "d3plot"))
        w.write(0.0, steps[0][1])
        with pytest.raises(Exception, match="differ"):
            w.write(1.0, other)
    empty = meshioplusplus.Mesh(np.zeros((9, 3)), [("quad9", np.arange(9)[None])])
    for write in (_core.lsdyna_d3plot_write, py_write.write):
        with pytest.raises(Exception, match="no solid, beam, shell or SPH"):
            write(str(tmp_path / "empty"), empty)


def test_written_family_reads_in_lasso_python(tmp_path):
    lasso = pytest.importorskip("lasso.dyna")
    steps = _model(3)
    target = tmp_path / "d3plot"
    meshioplusplus.write_sequence(target, steps, file_format="lsdyna_d3plot")
    d3 = lasso.D3plot(str(target))
    A = lasso.ArrayType
    np.testing.assert_allclose(
        d3.arrays[A.global_timesteps], [0.0, 0.125, 0.25], atol=1e-6
    )
    assert d3.arrays[A.node_displacement].shape == (3, 11, 3)
    assert d3.arrays[A.element_solid_node_indexes].shape == (2, 8)
    assert d3.arrays[A.element_shell_stress].shape == (3, 2, 2, 6)
    assert sorted(int(i) for i in d3.arrays[A.part_ids]) == [3, 9, 10]


def test_a_d3part_is_written_with_its_file_type(tmp_path):
    """The name decides: ``d3part`` writes file type 5, with the layout of a ``d3plot``;
    its numbered members belong to it."""
    ((_, mesh),) = _model()
    for label, write in (("core", _core.lsdyna_d3plot_write), ("twin", py_write.write)):
        folder = tmp_path / label
        folder.mkdir()
        write(str(folder / "d3part"), mesh)
        data = (folder / "d3part").read_bytes()
        assert struct.unpack_from("<i", data, 4 * 11)[0] == 5
        back = meshioplusplus.read(str(folder / "d3part"))
        np.testing.assert_allclose(back.points, mesh.points, atol=1e-6)
    assert (tmp_path / "core" / "d3part").read_bytes() == (
        tmp_path / "twin" / "d3part"
    ).read_bytes()
    plot = tmp_path / "plot"
    plot.mkdir()
    py_write.write(str(plot / "d3plot"), mesh)
    assert struct.unpack_from("<i", (plot / "d3plot").read_bytes(), 44)[0] == 1
    # a family of several files: the members are found from the base name alone
    steps = _model(4)
    for label, factory in (
        ("core", lambda p: meshioplusplus.lsdyna_d3plot.SeriesWriter(p, 1500)),
        ("twin", lambda p: py_write.SeriesWriter(p, 1500)),
    ):
        folder = tmp_path / ("family_" + label)
        folder.mkdir()
        with factory(str(folder / "d3part")) as writer:
            for time, state in steps:
                writer.write(time, state)
        assert (folder / "d3part01").exists()
        assert meshioplusplus._files.is_d3plot_member(folder / "d3part01")
        assert meshioplusplus.sniff_format(str(folder / "d3part")) == "lsdyna_d3plot"
        assert (
            len(meshioplusplus.lsdyna_d3plot.time_values(str(folder / "d3part"))) == 4
        )


def _same_family(a, b):
    assert [(c.type, c.data.tolist()) for c in a.cells] == [
        (c.type, c.data.tolist()) for c in b.cells
    ]
    np.testing.assert_allclose(a.points, b.points, atol=1e-6)
    assert {r.name: r.entries.tolist() for r in a.regions} == {
        r.name: r.entries.tolist() for r in b.regions
    }
    for name, arrays in b.cell_data.items():
        for x, y in zip(a.cell_data[name], arrays):
            np.testing.assert_allclose(x, y, atol=1e-6, equal_nan=True)
    for name in b.field_data:
        if name.startswith(("lsdyna:airbag:", "lsdyna:road_", "lsdyna:rigid_body_")):
            np.testing.assert_allclose(
                a.field_data[name], b.field_data[name], rtol=1e-6
            )


@pytest.mark.parametrize("step", [0, 1])
def test_airbags_and_roads_are_written_back(tmp_path, step):
    """A read file's airbag particles (``Airbag <id>`` vertices) and rigid road segments
    (``Rigid road <id>`` quads) go back to their own sections, not to the nodes and SPH
    particles their points would suggest."""
    source = tmp_path / "src" / "d3plot"
    source.parent.mkdir()
    source.write_bytes(_particles_family())
    mesh = meshioplusplus.lsdyna_d3plot.read(source, time_step=step)
    core, twin = tmp_path / "core" / "d3plot", tmp_path / "twin" / "d3plot"
    core.parent.mkdir()
    twin.parent.mkdir()
    _core.lsdyna_d3plot_write(str(core), mesh)
    py_write.write(str(twin), mesh)
    assert core.read_bytes() == twin.read_bytes()
    for read in (meshioplusplus.lsdyna_d3plot.read, py_d3plot.read):
        back = read(str(core))
        _same_family(back, mesh)
        # six nodes, two SPH particles, two airbag particles and the road's four nodes
        assert len(back.points) == len(mesh.points) == 12
        assert (
            back.point_data["lsdyna:nid"][:6] == mesh.point_data["lsdyna:nid"][:6]
        ).all()
        assert (back.point_data["lsdyna:nid"][6:] == -1).all()
        assert "Airbag 77" in {r.name for r in back.regions}
    # a family of its own: the reduced rigid body (NDIM 9) keeps coordinates and rotation
    assert "lsdyna:rigid_body_velocity" not in back.field_data
    header = struct.unpack_from("<64i", core.read_bytes())
    assert header[15] == 9 and header[54] == 1


def test_airbags_and_roads_from_scratch(tmp_path):
    points = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [5, 5, 5], [6, 5, 5], [7, 5, 5],
         [0, 0, -1], [1, 0, -1], [1, 1, -1], [0, 1, -1]],
        dtype=float,
    )  # fmt: skip
    mesh = meshioplusplus.Mesh(
        points,
        [
            ("quad", np.array([[0, 1, 2, 3]])),
            ("vertex", np.array([[4], [5], [6]])),
            ("quad", np.array([[7, 8, 9, 10]])),
        ],
    )
    mesh.cell_data["lsdyna:part"] = [np.array([2]), np.array([8, 8, 9]), np.array([4])]
    mesh.cell_data["airbag_mass"] = [
        np.zeros(1),
        np.array([0.5, 1.5, 2.5]),
        np.zeros(1),
    ]
    mesh.cell_data["velocity"] = [
        np.zeros((1, 3)),
        np.arange(9.0).reshape(3, 3),
        np.zeros((1, 3)),
    ]
    mesh.field_data["lsdyna:airbag:bag_vol"] = np.array([3.0, 4.0])
    mesh.field_data["lsdyna:road_displacement"] = np.array([[0.0, 0.0, -0.5]])
    mesh.field_data["lsdyna:road_velocity"] = np.array([[0.0, 0.0, -2.0]])
    mesh.regions = [
        meshioplusplus.Region("skin", "cell", np.array([0]), 2, 2),
        meshioplusplus.Region("Airbag 8", "cell", np.array([1, 2]), 0, 8),
        meshioplusplus.Region("Airbag 9", "cell", np.array([3]), 0, 9),
        meshioplusplus.Region("Rigid road 4", "cell", np.array([4]), 2, 4),
    ]
    core, twin = tmp_path / "core" / "d3plot", tmp_path / "twin" / "d3plot"
    core.parent.mkdir()
    twin.parent.mkdir()
    _core.lsdyna_d3plot_write(str(core), mesh)
    py_write.write(str(twin), mesh)
    assert core.read_bytes() == twin.read_bytes()
    for read in (meshioplusplus.lsdyna_d3plot.read, py_d3plot.read):
        back = read(str(core))
        np.testing.assert_allclose(back.cell_data["airbag_mass"][1], [0.5, 1.5, 2.5])
        np.testing.assert_allclose(
            back.cell_data["velocity"][1], np.arange(9.0).reshape(3, 3)
        )
        np.testing.assert_allclose(back.field_data["lsdyna:airbag:bag_vol"], [3.0, 4.0])
        np.testing.assert_allclose(back.points[4:7], points[4:7])
        np.testing.assert_allclose(
            back.field_data["lsdyna:road_velocity"], [[0, 0, -2]]
        )
        regions = {r.name: r.entries.tolist() for r in back.regions}
        assert regions["Airbag 8"] == [1, 2] and regions["Airbag 9"] == [3]
        assert regions["Rigid road 4"] == [4]


_FIXTURES = pathlib.Path(__file__).parent / "meshes" / "lsdyna_d3plot"
_ROUND_TRIP = [
    "generated/shell_solid",
    "lasso/d3plot_beamip",
    "lasso/d3plot_node_temperature",
    "lasso/d3plot_solid_int",
    "dyna/projectile",
    "dyna/bird_strike",
    "generated/quadratic_rigid",
]


def _same_state(a, b):
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for name, value in a.point_data.items():
        np.testing.assert_allclose(
            np.nan_to_num(b.point_data[name]),
            np.nan_to_num(value),
            rtol=1e-5,
            atol=1e-5,
        )
    for name, blocks in a.cell_data.items():
        for x, y in zip(blocks, b.cell_data[name]):
            assert np.shape(x) == np.shape(y), name
            np.testing.assert_allclose(
                np.nan_to_num(y.astype(float)),
                np.nan_to_num(x.astype(float)),
                rtol=1e-5,
                atol=1e-4,
                err_msg=name,
            )
    for name in a.field_data:
        assert name in b.field_data, name


@pytest.mark.parametrize("name", _ROUND_TRIP)
@pytest.mark.parametrize("double", [False, True])
def test_written_family_keeps_what_the_reader_returns(tmp_path, name, double):
    """read(write(read(f))) keeps every variable of the last state of a real or
    generated family, in single and double precision, and both engines write the
    same bytes."""
    source = py_d3plot.read(str(_FIXTURES / name / "d3plot"), time_step=-1)
    core, twin = tmp_path / "core", tmp_path / "twin"
    core.mkdir()
    twin.mkdir()
    _core.lsdyna_d3plot_write(str(core / "d3plot"), source, double=double)
    py_write.write(str(twin / "d3plot"), source, double=double)
    assert (core / "d3plot").read_bytes() == (twin / "d3plot").read_bytes()
    for read in (meshioplusplus.read, py_d3plot.read):
        _same_state(source, read(str(core / "d3plot")))


def test_the_public_writer_passes_double_on(tmp_path):
    """``write(double=True)`` gave the flag to the core as its file size limit, so
    the file had single precision."""
    source = py_d3plot.read(str(_FIXTURES / "lasso" / "d3plot_beamip" / "d3plot"))
    for double in (False, True):
        folder, twin = tmp_path / f"{double}", tmp_path / f"twin-{double}"
        folder.mkdir()
        twin.mkdir()
        meshioplusplus.lsdyna_d3plot.write(folder / "d3plot", source, double=double)
        py_write.write(str(twin / "d3plot"), source, double=double)
        assert [p.name for p in folder.iterdir()] == ["d3plot"]
        data = (folder / "d3plot").read_bytes()
        assert data == (twin / "d3plot").read_bytes()
        # The file type (1, a d3plot), the twelfth word of the header.
        assert struct.unpack_from(
            "<q" if double else "<i", data, 88 if double else 44
        ) == (1,)


def test_written_higher_order_cells_round_trip(tmp_path):
    rng = np.random.default_rng(5)
    mesh = meshioplusplus.Mesh(
        rng.random((60, 3)),
        [
            ("hexahedron20", np.arange(20)[None]),
            ("hexahedron27", np.arange(20, 47)[None]),
            ("quad8", np.arange(47, 55)[None]),
            ("tetra10", np.arange(10)[None]),
        ],
    )
    core, twin = tmp_path / "core", tmp_path / "twin"
    core.mkdir()
    twin.mkdir()
    _core.lsdyna_d3plot_write(str(core / "d3plot"), mesh)
    py_write.write(str(twin / "d3plot"), mesh)
    assert (core / "d3plot").read_bytes() == (twin / "d3plot").read_bytes()
    for read in (meshioplusplus.read, py_d3plot.read):
        back = read(str(core / "d3plot"))
        got = {c.type: c.data[0] for c in back.cells}
        for block in mesh.cells:
            np.testing.assert_array_equal(got[block.type], block.data[0])


def test_written_family_with_every_variable_reads_in_lasso_python(tmp_path):
    lasso = pytest.importorskip("lasso.dyna")
    source = py_d3plot.read(str(_FIXTURES / "lasso" / "d3plot_beamip" / "d3plot"))
    target = tmp_path / "d3plot"
    meshioplusplus.write(target, source, file_format="lsdyna_d3plot")
    d3 = lasso.D3plot(str(target))
    A = lasso.ArrayType
    assert (
        d3.arrays[A.element_beam_axial_stress].shape[-1] == 3
        or d3.arrays[A.element_beam_axial_stress].ndim == 3
    )
    double = tmp_path / "double" / "d3plot"
    double.parent.mkdir()
    meshioplusplus.lsdyna_d3plot.write(double, source, double=True)
    assert lasso.D3plot(str(double)).header.wordsize == 8


def _thick_shell_mesh(strain=False):
    """A solid, a thick shell (bricks the reader marks), a shell and a beam; the thick shell
    and the shell share their two layers."""
    points = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1],
         [0, 1, 1], [2, 0, 0], [2, 1, 0], [2, 0, 0.1], [2, 1, 0.1], [3, 0, 0], [3, 1, 0],
         [3, 1, 0.1], [3, 0, 0.1]],
        dtype=float,
    )  # fmt: skip
    cells = [
        ("hexahedron", np.arange(8)[None]),
        ("hexahedron", np.array([[8, 12, 13, 9, 10, 15, 14, 11]])),
        ("quad", np.array([[1, 8, 9, 2]])),
        ("line", np.array([[0, 8]])),
    ]
    mesh = meshioplusplus.Mesh(points, cells)
    rng = np.random.default_rng(11)
    mesh.cell_data["lsdyna:thick_shell"] = [
        np.zeros(1, np.int8),
        np.ones(1, np.int8),
        np.zeros(1, np.int8),
        np.zeros(1, np.int8),
    ]
    mesh.cell_data["stress"] = [
        rng.random((1, 48)),
        rng.random((1, 12)),
        rng.random((1, 12)),
        np.zeros((1, 6)),
    ]
    mesh.cell_data["effective_plastic_strain"] = [
        rng.random((1, 8)),
        rng.random((1, 2)),
        rng.random((1, 2)),
        np.zeros((1, 1)),
    ]
    mesh.cell_data["lsdyna:part"] = [
        np.array([1]),
        np.array([5]),
        np.array([6]),
        np.array([7]),
    ]
    mesh.field_data["lsdyna_d3plot:layout:stress"] = np.array([2, 6])
    mesh.field_data["lsdyna_d3plot:layout:effective_plastic_strain"] = np.array([2, 1])
    mesh.field_data["meshio:time"] = np.array([0.5])
    if strain:
        mesh.cell_data["strain_inner"] = [
            np.zeros((1, 6)),
            rng.random((1, 6)),
            rng.random((1, 6)),
            np.zeros((1, 6)),
        ]
        mesh.cell_data["strain_outer"] = [
            np.zeros((1, 6)),
            rng.random((1, 6)),
            rng.random((1, 6)),
            np.zeros((1, 6)),
        ]
    return mesh


@pytest.mark.parametrize("strain", [False, True])
def test_thick_shells_are_written_and_marked(tmp_path, strain):
    mesh = _thick_shell_mesh(strain)
    core, twin = tmp_path / "core" / "d3plot", tmp_path / "twin" / "d3plot"
    core.parent.mkdir()
    twin.parent.mkdir()
    _core.lsdyna_d3plot_write(str(core), mesh)
    py_write.write(str(twin), mesh)
    assert core.read_bytes() == twin.read_bytes()
    header = struct.unpack_from("<64i", core.read_bytes())
    assert (
        header[40] == 1 and header[41] == 1 and header[42] == 14 + (12 if strain else 0)
    )  # 2 layers of 7, the strains
    assert header[23] == 1 and header[31] == 1  # one solid, one shell
    for read in (meshioplusplus.lsdyna_d3plot.read, py_d3plot.read):
        back = read(str(core))
        assert sorted(c.type for c in back.cells) == [
            "hexahedron",
            "hexahedron",
            "line",
            "quad",
        ]
        marks = {
            int(p[0]): int(m[0])
            for p, m in zip(
                back.cell_data["lsdyna:part"], back.cell_data["lsdyna:thick_shell"]
            )
        }
        assert marks == {1: 0, 5: 1, 6: 0, 7: 0}
        by_part = {int(p[0]): i for i, p in enumerate(back.cell_data["lsdyna:part"])}
        t, sh = by_part[5], by_part[6]
        np.testing.assert_allclose(
            back.cell_data["stress"][t][:, :12], mesh.cell_data["stress"][1], atol=1e-6
        )
        np.testing.assert_allclose(
            back.cell_data["effective_plastic_strain"][t][:, :2],
            mesh.cell_data["effective_plastic_strain"][1],
            atol=1e-6,
        )
        np.testing.assert_allclose(
            back.cell_data["stress"][sh][:, :12], mesh.cell_data["stress"][2], atol=1e-6
        )
        if strain:
            np.testing.assert_allclose(
                back.cell_data["strain_inner"][t],
                mesh.cell_data["strain_inner"][1],
                atol=1e-6,
            )
        # the thick shell comes back as the brick it was written from
        np.testing.assert_array_equal(back.cells[t].data[0].shape, (8,))


def test_thick_shells_read_in_lasso_python(tmp_path):
    lasso = pytest.importorskip("lasso.dyna")
    mesh = _thick_shell_mesh()
    target = tmp_path / "d3plot"
    meshioplusplus.write(target, mesh, file_format="lsdyna_d3plot")
    d3 = lasso.D3plot(str(target))
    A = lasso.ArrayType
    assert d3.arrays[A.element_tshell_node_indexes].shape == (1, 8)
    assert len(d3.arrays[A.element_tshell_part_indexes]) == 1
    assert d3.arrays[A.element_tshell_stress].shape[-1] == 6
