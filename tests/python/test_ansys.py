import pathlib

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus.ansys import _ansys

from . import helpers

_ROUND_TRIP = [
    helpers.tri_mesh,
    helpers.tri_mesh_2d,
    helpers.quad_mesh,
    helpers.tri_quad_mesh,
    helpers.tet_mesh,
    helpers.hex_mesh,
    helpers.pyramid_mesh,
    helpers.wedge_mesh,
]


def _cell_set(mesh, dim):
    """(type, sorted nodes) of every cell of dimension ``dim``, as points."""
    out = []
    for block in mesh.cells:
        if block.dim != dim:
            continue
        for row in np.asarray(block.data):
            out.append(
                (block.type, tuple(sorted(map(tuple, mesh.points[row].tolist()))))
            )
    return sorted(out)


@pytest.mark.parametrize("mesh", _ROUND_TRIP)
@pytest.mark.parametrize("binary", [False, True])
@pytest.mark.parametrize("engine", ["core", "python"])
def test(mesh, binary, engine, tmp_path):
    """A written file reads back as the same cells (rebuilt from their faces)
    plus the boundary facets; a planar mesh as 2-D points."""
    path = tmp_path / "out.msh"
    if engine == "core":
        meshioplusplus.ansys.write(path, mesh, binary=binary)
    else:
        _ansys.write(path, mesh, binary=binary)
    out = meshioplusplus.ansys.read(path)
    dim = max(b.dim for b in mesh.cells)
    assert out.points.shape[1] == dim
    points = np.asarray(mesh.points)[:, :dim]
    np.testing.assert_allclose(out.points, points, rtol=0, atol=1e-15)
    ref = meshioplusplus.Mesh(points, mesh.cells)
    assert _cell_set(out, dim) == _cell_set(ref, dim)
    # every boundary facet comes back as a (dim - 1) cell in a wall zone
    assert any(b.dim == dim - 1 for b in out.cells)
    assert "ansys:zone" in out.cell_data


def test_engines_write_the_same_bytes(tmp_path):
    for mesh in _ROUND_TRIP + [meshioplusplus.read(p) for p in sorted(_FLUENT_FILES())]:
        for binary in (False, True):
            a, b = tmp_path / "a.msh", tmp_path / "b.msh"
            meshioplusplus.ansys.write(a, mesh, binary=binary)
            _ansys.write(b, mesh, binary=binary)
            assert a.read_bytes() == b.read_bytes()


@pytest.mark.parametrize("binary", [False, True])
def test_mixed_cell_types_in_one_zone_keep_order_and_bytes(tmp_path, binary):
    """Exercise the mixed-type list, not the default one-zone-per-block path."""
    mesh = meshioplusplus.Mesh(
        helpers.tri_quad_mesh.points[:, :2].copy(),
        [(block.type, block.data.copy()) for block in helpers.tri_quad_mesh.cells],
        cell_data={
            "ansys:zone": [
                np.full(len(block.data), 7, dtype=np.int64)
                for block in helpers.tri_quad_mesh.cells
            ]
        },
    )
    native, reference = tmp_path / "native.msh", tmp_path / "reference.msh"
    _core.ansys_write(str(native), mesh, binary)
    _ansys.write(reference, mesh, binary=binary)
    assert native.read_bytes() == reference.read_bytes()
    result = _core.ansys_read(str(native))
    assert _cell_set(result, 2) == _cell_set(mesh, 2)
    for block, zones in zip(result.cells, result.cell_data["ansys:zone"]):
        if block.dim == 2:
            np.testing.assert_array_equal(zones, np.full(len(block.data), 7))


def test_an_empty_mesh_is_refused(tmp_path):
    with pytest.raises(meshioplusplus.WriteError):
        meshioplusplus.ansys.write(tmp_path / "e.msh", helpers.empty_mesh)


@pytest.mark.parametrize("engine", ["core", "python"])
def test_a_surface_off_the_xy_plane_is_refused(engine, tmp_path):
    """A 2-D Fluent mesh lies in z = 0; a 3-D surface is not dropped to it."""
    mesh = meshioplusplus.Mesh(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.5]], [("triangle", [[0, 1, 2]])]
    )
    write = meshioplusplus.ansys.write if engine == "core" else _ansys.write
    with pytest.raises(meshioplusplus.WriteError, match="z = 0 plane"):
        write(tmp_path / "s.msh", mesh)
    if engine == "core":
        with pytest.raises(meshioplusplus.WriteError, match="z = 0 plane"):
            _core.ansys_write(str(tmp_path / "s.msh"), mesh, True)


def _FLUENT_FILES():
    return (pathlib.Path(__file__).resolve().parent / "meshes" / "ansys").glob("*.msh")


# --- malformed-input / error-path coverage ---


def test_ansys_garbage_raises(tmp_path):
    p = tmp_path / "bad.msh"
    p.write_text("this is not an ansys mesh file\n")
    with pytest.raises(meshioplusplus.ReadError):
        meshioplusplus.read(p, file_format="ansys")


# Fluent meshes whose cells exist only through their faces
# (tools/gen_feconv_quirk_fixtures.py).
_FLUENT = pathlib.Path(__file__).resolve().parent / "meshes" / "ansys"


def _core_read(path):
    from meshioplusplus import _core

    return _core.ansys_read(str(path))


_READERS = pytest.mark.parametrize(
    "reader", [_core_read, _ansys.read], ids=["core", "python"]
)


def _regions(mesh):
    return {r.name: (r.dim, r.tag, len(r.entries)) for r in mesh.regions}


@_READERS
def test_cells_from_faces_3d(reader):
    mesh = reader(_FLUENT / "cells3d.msh")
    types = [c.type for c in mesh.cells]
    assert types == [
        "tetra",
        "hexahedron",
        "polyhedron8",
        "wedge",
        "pyramid",
        "triangle",
        "quad",
    ]
    assert len(mesh.cells[0].data) == 2
    helpers.assert_well_formed(mesh)
    # The polyhedron keeps its seven faces, each wound outward.
    (poly,) = mesh.cells[2].data
    assert len(poly) == 7
    pts = mesh.points
    centre = pts[np.unique(np.concatenate(poly))].mean(axis=0)
    for f in poly:
        f = np.asarray(f)
        normal = np.cross(pts[f[1]] - pts[f[0]], pts[f[2]] - pts[f[0]])
        assert np.dot(normal, pts[f].mean(axis=0) - centre) > 0
    # Boundary faces are kept and wound outward; the interior face is not.
    assert sum(len(c.data) for c in mesh.cells[5:]) == 29
    owners = [set(np.asarray(c).tolist()) for b in mesh.cells[:2] for c in b.data]
    owners += [set(np.unique(np.concatenate(poly)).tolist())]
    owners += [set(np.asarray(c).tolist()) for b in mesh.cells[3:5] for c in b.data]
    for block in mesh.cells[5:]:
        for f in np.asarray(block.data):
            (cell,) = [c for c in owners if set(f.tolist()) <= c]
            normal = np.cross(pts[f[1]] - pts[f[0]], pts[f[2]] - pts[f[0]])
            inside = pts[sorted(cell)].mean(axis=0)
            assert np.dot(normal, pts[f].mean(axis=0) - inside) > 0
    zones = [np.asarray(z).tolist() for z in mesh.cell_data["ansys:zone"]]
    assert zones[:5] == [[4, 4], [4], [4], [4], [4]]
    assert _regions(mesh) == {"block-of-cells": (3, 4, 6), "outer-walls": (2, 3, 29)}


@_READERS
@pytest.mark.parametrize("name", ["tgrid2d", "gambit2d"])
def test_cells_from_edges_2d(reader, name):
    mesh = reader(_FLUENT / f"{name}.msh")
    assert mesh.points.shape == (5, 2)
    np.testing.assert_array_equal(mesh.points[3], [0.0, 1.0])
    assert [c.type for c in mesh.cells] == ["triangle", "quad", "line"]

    # counter-clockwise, from whichever node the cell's first edge starts at
    def rotations(ring):
        return [ring[k:] + ring[:k] for k in range(len(ring))]

    assert np.asarray(mesh.cells[0].data)[0].tolist() in rotations([1, 4, 2])
    assert np.asarray(mesh.cells[1].data)[0].tolist() in rotations([0, 1, 2, 3])
    assert len(mesh.cells[2].data) == 5
    regions = _regions(mesh)
    assert regions["plate"] == (2, 10, 2)


@_READERS
def test_binary_sections(reader):
    mesh = reader(_FLUENT / "binary3d.msh")
    assert [c.type for c in mesh.cells] == ["tetra", "triangle"]
    assert len(mesh.cells[0].data) == 2 and len(mesh.cells[1].data) == 6
    helpers.assert_well_formed(mesh)
    assert _regions(mesh)["tets"] == (3, 4, 2)


def test_engines_agree_on_the_fixtures():
    for path in sorted(_FLUENT.glob("*.msh")):
        a, b = _core_read(path), _ansys.read(path)
        np.testing.assert_array_equal(a.points, b.points)
        assert [c.type for c in a.cells] == [c.type for c in b.cells]
        for x, y in zip(a.cells, b.cells):
            if x.type.startswith("polyhedron"):
                assert [[list(f) for f in c] for c in x.data] == [
                    [list(f) for f in c] for c in y.data
                ]
            else:
                np.testing.assert_array_equal(x.data, y.data)
        assert _regions(a) == _regions(b)


@pytest.mark.parametrize("engine", ["core", "python"])
def test_a_case_and_its_data(tmp_path, engine, monkeypatch):
    """A .cas is read as a .msh is; its .dat's ASCII (300) and binary (3300) data
    sections become cell data by cell id and boundary-face id (roadmap 2.4.1)."""
    import struct

    from meshioplusplus import _fallback
    from meshioplusplus.ansys import _ansys

    mesh = meshioplusplus.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], dtype=float),
        [("tetra", np.array([[0, 1, 2, 3], [1, 2, 3, 4]]))],
    )
    cas = tmp_path / "run.cas"
    meshioplusplus.ansys.write(cas, mesh)
    probe = _ansys._read_mesh(str(cas))
    block_ids, block_volume, cell_zones = probe._fluent_ids
    cell_zone = sorted(cell_zones)[0]
    surface = [i for i, v in enumerate(block_volume) if not v][0]
    face_zone = int(np.asarray(probe.cell_data["ansys:zone"][surface])[0])
    faces = sorted(block_ids[surface])
    (tmp_path / "run.dat").write_bytes(
        b'(0 "data")\n'
        + f"(300 (1 {cell_zone} 1 0 0 1 2)\n(\n101.5\n202.5\n))\n".encode()
        + f"(3300 (114 {cell_zone} 3 0 0 1 2)\n(".encode()
        + struct.pack("<6d", 1, 2, 3, 4, 5, 6)
        + b")\nEnd of Binary Section 3300)\n"
        + f"(300 (1 {face_zone} 1 0 0 {faces[0]} {faces[0]})\n(\n7.0\n))\n".encode()
    )
    if engine == "core":
        monkeypatch.setattr(_fallback, "_strict", True)
        out = meshioplusplus.ansys.read(cas)
    else:
        out = _ansys.read(str(cas))
    volume = [i for i, b in enumerate(out.cells) if b.type == "tetra"][0]
    assert np.allclose(out.cell_data["pressure"][volume], [101.5, 202.5])
    assert np.allclose(out.cell_data["wall_velocity"][volume], [[1, 2, 3], [4, 5, 6]])
    face_values = np.concatenate(
        [
            np.asarray(out.cell_data["pressure"][i])
            for i, b in enumerate(out.cells)
            if b.type != "tetra"
        ]
    )
    assert np.count_nonzero(face_values == 7.0) == 1
    assert np.isnan(face_values).sum() == len(face_values) - 1
    assert any(k.startswith("fluent:zone_type:") for k in out.field_data)
    plain = (
        meshioplusplus.ansys.read(cas, sibling_data=False)
        if engine == "core"
        else _ansys.read(str(cas), sibling_data=False)
    )
    assert "pressure" not in plain.cell_data


# The sum of each variable on each zone of room.cas / room.dat, by VTK 9.7.3's
# vtkFLUENTReader, which leaves out body_forces (two components).
_ROOM = {
    "pressure": {2: 133146.2192, 4: 8745.7584, 5: 4207.7794, 6: -424.9632, 7: 429.4637},
    "x_velocity": {2: 374.9637, 4: -9.1487, 5: 0.1489, 6: -0.0988, 7: 0, 8: 0.3361},
    "y_velocity": {2: -201.7398, 4: 161.297, 5: -404.6576, 6: 367.5044, 7: -50},
    "temperature": {2: 1234298.4618, 4: 70330.7986, 5: 28315.0667, 6: 28519.4357},
    "enthalpy": {2: -59430437.6934, 4: 1168100.7056, 5: -1508760.7451},
    "tke": {2: 656.5483, 4: 19.0781, 5: 23.0854, 6: 45.5933, 7: 3.75},
    "ted": {2: 6416.2167, 4: 187.0471, 5: 879.768, 6: 2450.8236, 7: 26.9526},
    "density": {2: 5383.5821, 7: 12.4723},
    "mu_lam": {2: 0.0776},
    "mu_turb": {2: 16.4459},
    "mass_flux": {4: 0, 5: 0, 6: 0, 7: -1.2472, 8: 1.2472},
    "wall_shear": {4: [0.0062, -0.0879, 0], 5: [0, 0.3422, 0], 6: [0, -0.407, 0]},
    "yplus": {4: 60701.6611, 5: 18282.2091, 6: 25459.3227},
    "mach": {8: 0.0023},
}


@pytest.mark.parametrize("engine", ["core", "python"])
def test_a_case_fluent_wrote(tmp_path, engine, monkeypatch):
    import gzip

    from meshioplusplus import _fallback

    for name in ("room.cas", "room.dat"):
        packed = _FLUENT.parent / "fluent_vtk" / f"{name}.gz"
        (tmp_path / name).write_bytes(gzip.decompress(packed.read_bytes()))
    if engine == "core":
        monkeypatch.setattr(_fallback, "_strict", True)
        mesh = meshioplusplus.ansys.read(tmp_path / "room.cas")
    else:
        mesh = _ansys.read(str(tmp_path / "room.cas"))
    assert [(c.type, len(c.data)) for c in mesh.cells] == [
        ("quad", 4338),
        ("line", 232),
        ("line", 100),
        ("line", 100),
        ("line", 10),
        ("line", 10),
    ]
    zone = np.concatenate(mesh.cell_data["ansys:zone"]).astype(int)
    assert len(mesh.cell_data) == 21
    for name, sums in _ROOM.items():
        values = np.concatenate(mesh.cell_data[name])
        for z, total in sums.items():
            np.testing.assert_allclose(values[zone == z].sum(0), total, atol=1e-3)
    assert np.isnan(np.concatenate(mesh.cell_data["mach"])[zone != 8]).all()


def test_a_compressed_case_brings_its_data():
    packed = _FLUENT.parent / "fluent_vtk" / "room.cas.gz"
    mesh = meshioplusplus.read(packed)
    assert len(mesh.cell_data) == 21


def test_the_name_of_every_variable(tmp_path):
    """Both engines name a data sub-section alike, whatever its id."""
    mesh = meshioplusplus.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float),
        [("tetra", np.array([[0, 1, 2, 3]]))],
    )
    cas = tmp_path / "run.cas"
    meshioplusplus.ansys.write(cas, mesh)
    zone = sorted(_ansys._read_mesh(str(cas))._fluent_ids[2])[0]
    with open(tmp_path / "run.dat", "w") as f:
        for i in range(1, 8300):
            f.write(f"(300 ({i} {zone} 1 0 0 1 1)(\n{i}\n))\n")
    a = _core.ansys_read(str(cas)).cell_data
    b = _ansys.read(str(cas)).cell_data
    assert {k: v[0][0] for k, v in a.items()} == {k: v[0][0] for k, v in b.items()}
    for name, i in (
        ("pressure", 1),
        ("temperature", 3),
        ("z_velocity", 113),
        ("y_07", 207),
        ("uds_m2_49", 849),
        ("fluent:999", 999),
    ):
        assert b[name][0][0] == i


@pytest.mark.parametrize("binary", [True, False])
def test_the_data_of_a_case(tmp_path, binary, capfd):
    """A `.cas` gets a `.dat`, byte for byte the same from both engines."""
    points = [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]]
    mesh = meshioplusplus.Mesh(
        np.array(points, dtype=float),
        [("quad", [[0, 1, 4, 3], [1, 2, 5, 4]]), ("line", [[0, 1]])],
        cell_data={
            "pressure": [np.array([1.5, 2.5]), np.array([3.5])],
            "wall_shear": [np.full((2, 2), np.nan), np.array([[4.0, 5.0]])],
            "temperature": [np.array([7, 8], np.float32), np.array([9], np.float32)],
            "fluent:4321": [np.array([1, 2]), np.array([3])],
            "colour": [np.array([1.0, 2.0]), np.array([3.0])],
        },
    )
    for name, fn in (("core", meshioplusplus.ansys.write), ("python", _ansys.write)):
        (tmp_path / name).mkdir()
        fn(tmp_path / name / "a.cas", mesh, binary=binary)
        assert "not written: colour" in capfd.readouterr().err.replace("\n", "")
    for name in ("a.cas", "a.dat"):
        one, two = tmp_path / "core" / name, tmp_path / "python" / name
        assert one.read_bytes() == two.read_bytes()
    for read in (meshioplusplus.ansys.read, _ansys.read):
        back = read(tmp_path / "core" / "a.cas")
        assert set(back.cell_data) == set(mesh.cell_data) - {"colour"} | {"ansys:zone"}
        for k in ("pressure", "wall_shear", "temperature", "fluent:4321"):
            for a, b in zip(mesh.cell_data[k], back.cell_data[k]):
                np.testing.assert_array_equal(np.asarray(a, dtype=float), b)
