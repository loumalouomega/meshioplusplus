"""Eclipse corner-point grids: ``.grdecl`` decks and ``.egrid`` files (roadmap 2.4.11).

``eclipse_grid.py`` writes the fixtures. The same files were read with ``xtgeo`` 4.29,
an independent reader: the same corners, active cells, bulk volume and properties, for
its files read here and for ours read there."""

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus.egrid import _egrid
from meshioplusplus.grdecl import _grdecl

from . import eclipse_grid as eg

ENGINES = ["core", "python"]


@pytest.fixture(params=ENGINES)
def engine(request, monkeypatch):
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    return request.param


def module(fmt, engine):
    if engine == "core":
        return getattr(mio, fmt)
    return {"grdecl": _grdecl, "egrid": _egrid}[fmt]


def volumes(mesh):
    """Of each hexahedron, by the six tetrahedra around a diagonal."""
    p = np.asarray(mesh.points)[np.asarray(mesh.cells[0].data)]
    out = np.zeros(len(p))
    for a, b in ((1, 2), (2, 3), (3, 7), (7, 4), (4, 5), (5, 1)):
        u, v, w = p[:, a] - p[:, 0], p[:, b] - p[:, 0], p[:, 6] - p[:, 0]
        out += np.einsum("ij,ij->i", u, np.cross(v, w)) / 6
    return out


def fixture(fmt, folder):
    return eg.write_grdecl(folder) if fmt == "grdecl" else eg.write_egrid(folder)


def check_grid(mesh):
    assert [c.type for c in mesh.cells] == ["hexahedron"]
    assert len(mesh.cells[0]) == eg.num_cells()
    # One point where neighbours agree, two across the fault.
    assert len(mesh.points) == eg.num_points()
    np.testing.assert_allclose(volumes(mesh), eg.cell_volumes(), atol=1e-9)
    z = np.asarray(mesh.points)[np.asarray(mesh.cells[0].data)][:, :, 2]
    assert z[0].tolist() == [50.0] * 4 + [52.0] * 4
    assert z[2].tolist() == [51.5] * 4 + [53.5] * 4
    # Tilted pillars.
    first = np.asarray(mesh.points)[mesh.cells[0].data[0]]
    np.testing.assert_allclose(first[0], [12.5, 0, 50])
    np.testing.assert_allclose(first[6], [23.0, 20, 52])
    assert mesh.cell_data["eclipse:actnum"][0].tolist() == eg.actnum().tolist()
    assert mesh.field_data["eclipse:dims"].tolist() == list(eg.DIMS)
    assert mesh.field_data["eclipse:mapaxes"].tolist() == eg.MAPAXES.tolist()
    np.testing.assert_array_equal(mesh.field_data["eclipse:coord"], eg.pillars())
    assert mesh.field_data["eclipse:nnc"].tolist() == eg.NNC.tolist()
    np.testing.assert_allclose(mesh.field_data["eclipse:nnc_trans"], eg.TRANS)


def test_grdecl_read(tmp_path, engine):
    mesh = module("grdecl", engine).read(eg.write_grdecl(tmp_path))
    check_grid(mesh)
    data = mesh.cell_data
    assert sorted(data) == ["PERMX", "PORO", "SATNUM", "eclipse:actnum"]
    np.testing.assert_array_equal(data["PORO"][0], eg.porosity())
    assert data["PERMX"][0].tolist() == [150.0] * 36
    # The BOX overwrites its cells, but not the one it defaults.
    satnum = [1] * 12 + [2] * 12 + [3] * 12
    satnum[12:16] = [7, 7, 2, 9]
    assert data["SATNUM"][0].dtype == np.int32
    assert data["SATNUM"][0].tolist() == satnum


@pytest.mark.parametrize("order", [">", "<"])
@pytest.mark.parametrize("unified", [True, False])
def test_egrid_read(tmp_path, engine, unified, order):
    path = eg.write_egrid(tmp_path, unified, order)
    fmt = module("egrid", engine)
    assert fmt.time_values(path) == eg.TIMES
    on = eg.actnum() != 0
    for step in (0, 2, -2):
        mesh = fmt.read(path, time_step=step)
        check_grid(mesh)
        k = step % 3
        assert mesh.field_data["meshio:time"].tolist() == [eg.TIMES[k]]
        data = mesh.cell_data
        pressure = data["PRESSURE"][0]
        assert pressure.dtype == np.float32
        np.testing.assert_array_equal(pressure[on], eg.pressure(k)[on])
        assert np.isnan(pressure[~on]).all()
        assert (data["SATNUM"][0] == np.where(on, eg.satnum(), 0)).all()
        # PORV has a value for every cell.
        assert np.isfinite(data["PORV"][0]).all()
    with pytest.raises(mio.ReadError, match="out of range"):
        fmt.read(path, time_step=3)
    alone = fmt.read(path, siblings=False)
    assert list(alone.cell_data) == ["eclipse:actnum"]
    assert "meshio:time" not in alone.field_data


def test_selective_read(tmp_path, engine):
    for fmt in ("grdecl", "egrid"):
        path = fixture(fmt, tmp_path)
        mesh = module(fmt, engine).read(path, arrays=["PORO"])
        assert list(mesh.cell_data) == ["PORO"]
        mesh = module(fmt, engine).read(path, points_only=True)
        assert not mesh.cell_data
        assert len(mesh.cells[0]) == eg.num_cells()


@pytest.mark.parametrize("fmt", ["grdecl", "egrid"])
def test_options(tmp_path, engine, fmt):
    read = module(fmt, engine).read
    path = fixture(fmt, tmp_path)
    full = read(path)
    active = np.flatnonzero(eg.actnum())
    mesh = read(path, drop_inactive=True)
    assert mesh.cell_data["eclipse:cell"][0].tolist() == active.tolist()
    np.testing.assert_array_equal(
        mesh.cell_data["PORO"][0], full.cell_data["PORO"][0][active]
    )
    np.testing.assert_allclose(volumes(mesh), eg.cell_volumes()[active], atol=1e-9)
    assert len(np.unique(mesh.cells[0].data)) == len(mesh.points)

    # MAPAXES turns the grid by 90 degrees about its origin, and keeps volumes.
    mesh = read(path, mapaxes=True)
    x, y, z = np.asarray(full.points).T
    np.testing.assert_allclose(
        mesh.points, np.column_stack([1000 - y, 2000 + x, z]), atol=1e-9
    )
    np.testing.assert_allclose(volumes(mesh), eg.cell_volumes(), atol=1e-6)
    assert "eclipse:mapaxes" not in mesh.field_data

    # The third layer is 1 thick: a tolerance of 1 closes it, 0.9 does not.
    assert len(read(path, pinch_tolerance=0.4).points) == eg.num_points()
    assert len(read(path, pinch_tolerance=1.0).points) < eg.num_points()
    with pytest.raises(mio.ReadError, match="tolerance"):
        read(path, pinch_tolerance=-1.0)


@pytest.mark.parametrize("mirror", [False, True])
def test_volumes_are_positive_whichever_way_the_axes_turn(tmp_path, engine, mirror):
    """Depth is positive down: with x east and y north the file's axes are left-handed
    or right-handed as its j axis runs."""
    lines = eg.pillars()
    if mirror:
        lines[:, [1, 4]] *= -1
    deck = "SPECGRID\n4 3 3 /\nCOORD\n" + eg._numbers(lines.reshape(-1))
    deck += "ZCORN\n" + eg._numbers(eg.zcorn())
    path = tmp_path / "a.grdecl"
    path.write_text(deck)
    fmt = module("grdecl", engine)
    mesh = fmt.read(path)
    np.testing.assert_allclose(volumes(mesh), eg.cell_volumes(), atol=1e-9)
    fmt.write(tmp_path / "b.grdecl", mesh)
    back = fmt.read(tmp_path / "b.grdecl")
    np.testing.assert_array_equal(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)


@pytest.mark.parametrize("target", ["grdecl", "egrid"])
@pytest.mark.parametrize("source", ["grdecl", "egrid"])
def test_round_trip(tmp_path, engine, source, target):
    mesh = module(source, engine).read(fixture(source, tmp_path))
    fmt = module(target, engine)
    path = tmp_path / f"out.{target}"
    fmt.write(path, mesh)
    back = fmt.read(path)
    check_grid(back)
    np.testing.assert_array_equal(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    assert set(back.cell_data) == set(mesh.cell_data)
    on = eg.actnum() != 0
    for name, blocks in mesh.cell_data.items():
        keep = slice(None) if target == "grdecl" or name == "PORV" else on
        np.testing.assert_array_equal(back.cell_data[name][0][keep], blocks[0][keep])


def test_engines_agree(tmp_path, monkeypatch):
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    for fmt in ("grdecl", "egrid"):
        path = fixture(fmt, tmp_path)
        for options in (
            {},
            {"drop_inactive": True, "mapaxes": True},
            {"pinch_tolerance": 1.0},
        ):
            a = module(fmt, "core").read(path, **options)
            b = module(fmt, "python").read(path, **options)
            np.testing.assert_array_equal(a.points, b.points)
            np.testing.assert_array_equal(a.cells[0].data, b.cells[0].data)
            assert set(a.cell_data) == set(b.cell_data)
            assert set(a.field_data) == set(b.field_data)
            for name in a.cell_data:
                assert a.cell_data[name][0].dtype == b.cell_data[name][0].dtype
                np.testing.assert_array_equal(
                    a.cell_data[name][0], b.cell_data[name][0]
                )
            for name in a.field_data:
                np.testing.assert_array_equal(a.field_data[name], b.field_data[name])
        module(fmt, "core").write(tmp_path / f"a.{fmt}", a)
        module(fmt, "python").write(tmp_path / f"b.{fmt}", a)
        assert (tmp_path / f"a.{fmt}").read_bytes() == (
            tmp_path / f"b.{fmt}"
        ).read_bytes()
    assert (tmp_path / "a.init").read_bytes() == (tmp_path / "b.init").read_bytes()


def test_write_a_mesh_from_elsewhere(tmp_path, engine):
    """Any lattice of hexahedra, with ``dims`` or the structured annotation."""
    for fmt in ("grdecl", "egrid"):
        write, read = module(fmt, engine).write, module(fmt, engine).read
        mesh = mio.grid((3, 2, 4), (1.0, 2.0, 0.5))
        mesh.field_data.clear()
        mesh.cell_data = {"PORO": [np.arange(24.0)], "a name": [np.arange(24.0)]}
        path = tmp_path / f"grid.{fmt}"
        with pytest.raises(mio.WriteError, match="dims"):
            write(path, mesh)
        write(path, mesh, dims=(3, 2, 4))
        back = read(path)
        np.testing.assert_allclose(volumes(back), np.full(24, 1.0))
        assert back.cell_data["PORO"][0].tolist() == list(range(24))
        assert list(back.cell_data) == ["PORO"]
        with pytest.raises(mio.WriteError, match="order|line"):
            write(path, mesh, dims=(2, 3, 4))
        with pytest.raises(mio.WriteError, match="24"):
            write(path, mesh, dims=(2, 2, 4))
        mesh.points = np.array(mesh.points)
        mesh.points[17, 0] += 0.3
        with pytest.raises(mio.WriteError, match="line"):
            write(path, mesh, dims=(3, 2, 4))
        with pytest.raises(mio.WriteError, match="triangle"):
            triangle = mio.Mesh([[0.0, 0, 0]] * 3, [("triangle", [[0, 1, 2]])])
            write(path, triangle, dims=(1, 1, 1))


def test_vtu_and_registry(tmp_path):
    path = eg.write_egrid(tmp_path)
    meta = mio.read_metadata(path)
    assert meta["format"] == "egrid"
    assert list(meta["time_values"]) == eg.TIMES
    assert module("egrid", "python").read(path).time_values == eg.TIMES
    mesh = mio.read(path, time_step=1)
    mio.write(tmp_path / "a.vtu", mesh)
    back = mio.read(tmp_path / "a.vtu")
    np.testing.assert_allclose(volumes(back), eg.cell_volumes(), atol=1e-9)
    times = [t for t, _ in mio.read_sequence(path)]
    assert times == eg.TIMES


DECK = "SPECGRID\n1 1 1 1 F /\nCOORD\n{coord}\n/\nZCORN\n{zcorn}\n/\n{more}\n"
COORD = "0 0 0 0 0 9  1 0 0 1 0 9  0 1 0 0 1 9  1 1 0 1 1 9"


def deck(more="", coord=COORD, zcorn="4*1 4*2"):
    return DECK.format(coord=coord, zcorn=zcorn, more=more)


@pytest.mark.parametrize(
    "text, match",
    [
        ("PORO\n1 /\n", "SPECGRID"),
        ("SPECGRID\n1 1 1 /\nDX\n1 /\n", "COORD"),
        ("SPECGRID\n1 1 /\n", "along each axis"),
        ("SPECGRID\n0 1 1 /\n", "out of range"),
        ("SPECGRID\n2000000000 2000000000 2000000000 /\n", "out of range"),
        ("SPECGRID\n1 1 1 1 T /\n", "cylindrical"),
        ("SPECGRID\n1 1 1 2 F /\n", "NUMRES"),
        ("hello\n", "keyword"),
        (deck(zcorn="4*1 3*2"), "ZCORN has 7"),
        (deck(zcorn="4*1 4*"), "missing"),
        (deck("PORO\n99999999999999*1 /"), "repeat counts"),
        (deck("BOX\n1 2 1 1 1 1 /"), "BOX"),
        (deck("NNC\n1 1 1 1 1 2 3 /\n/"), "outside the grid"),
        (deck("SATNUM\n1.5 /"), "not an integer"),
        (deck("INCLUDE\n'nothere.inc' /"), "does not exist"),
        (deck("INCLUDE\n'self.grdecl' /\nINCLUDE\n'self.grdecl' /"), "INCLUDE"),
        (deck("PORO\n'open 1 /"), "quoted"),
    ],
)
def test_bad_decks(tmp_path, engine, text, match):
    path = tmp_path / "self.grdecl"
    path.write_text(text)
    with pytest.raises(mio.ReadError, match=match):
        module("grdecl", engine).read(path)


def test_deck_oddities(tmp_path, engine, caplog):
    path = tmp_path / "a.grdecl"
    path.write_text(
        deck(
            "EQUALS\n 'PORO' 0.3 /\n/\nMESSAGES\n 2* 100 /\nPORO\r\n .25 /\r\n"
            "TITLE\nany words / at all\nINCLUDE\nsub/b.inc /\nLAST\n"
        )
    )
    (tmp_path / "sub").mkdir()
    # Relative to the deck, as Eclipse has it.
    (tmp_path / "sub" / "b.inc").write_text("PERMX\n1.5D+1 / comment\nENDINC\njunk\n")
    mesh = module("grdecl", engine).read(path)
    assert mesh.cell_data["PORO"][0].tolist() == [0.25]
    assert mesh.cell_data["PERMX"][0].tolist() == [15.0]
    assert "eclipse:actnum" not in mesh.cell_data


def test_bad_egrids(tmp_path, engine):
    read = module("egrid", engine).read
    path = eg.write_egrid(tmp_path)
    good = path.read_bytes()

    def fails(data, match):
        path.write_bytes(data)
        with pytest.raises(mio.ReadError, match=match):
            read(path)

    fails(b"", "unformatted")
    fails(b"FILEHEAD         100 INTE\n", "unformatted")
    fails(good[: len(good) // 3], "values but the grid needs|GRIDHEAD")
    fails(good.replace(b"GRIDHEAD", b"GRIDHEAX"), "GRIDHEAD")
    fails(good.replace(b"NNC1    ", b"NNC1    ").replace(b"REAL", b"XXXX"), "XXXX")
    huge = eg.array("GRIDHEAD", "INTE", [1] + [2_000_000_000] * 3)
    fails(huge, "out of range")
    # A restart file cut short by a crash still gives its complete steps.
    path.write_bytes(good)
    steps = (tmp_path / "CASE.UNRST").read_bytes()
    (tmp_path / "CASE.UNRST").write_bytes(steps[:-60])
    assert module("egrid", engine).time_values(path) == eg.TIMES


def test_local_refinements_are_left_out(tmp_path, engine):
    path = eg.write_egrid(tmp_path)
    extra = b"".join(
        [
            eg.array("LGR", "CHAR", ["FINE"]),
            eg.array("GRIDHEAD", "INTE", [1, 1, 1, 1] + [0] * 96),
            eg.array("ENDLGR", "INTE", []),
            eg.array("NNCHEAD", "INTE", [1, 1] + [0] * 8),
            eg.array("NNC1", "INTE", [1]),
            eg.array("NNC2", "INTE", [1]),
        ]
    )
    path.write_bytes(path.read_bytes() + extra)
    check_grid(module("egrid", engine).read(path))
