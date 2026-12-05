"""Abaqus parts, assembly and instances onto `/` region paths (roadmap 8.5).

``assembly_instances.inp`` is written by hand in the layout Abaqus/CAE
exports: two parts, three instances (one translated and rotated, one
translated), assembly-level nodes, sets that reach instances through
``INSTANCE=`` and ``<instance>.<id or set>``, and surfaces.
"""

import pathlib

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus.abaqus import _abaqus

FIXTURE = pathlib.Path(__file__).parent / "meshes" / "abaqus" / "assembly_instances.inp"


def _lfs(path):
    if path.stat().st_size < 1024 and path.read_bytes().startswith(b"version https"):
        pytest.skip(f"{path.name} is a Git LFS pointer")
    return path


@pytest.fixture(params=["core", "python"])
def read(request, monkeypatch):
    if request.param == "core":
        from meshioplusplus import _fallback

        monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
        monkeypatch.setattr(_fallback, "_strict", True)
        return lambda p: mio.read(p, file_format="abaqus")
    return _abaqus.read


def _regions(mesh):
    return {(r.name, r.kind): np.asarray(r.entries).tolist() for r in mesh.regions}


CUBE = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ],
    dtype=float,
)


def test_instances_place_their_parts(read):
    mesh = read(_lfs(FIXTURE))
    assert [c.type for c in mesh.cells] == ["hexahedron", "hexahedron", "line"]
    np.testing.assert_array_equal(mesh.points[:8], CUBE)
    # Brick-2: translated by (2, 0, 0), then turned 90 degrees about the z axis
    # through (2, 0, 0): (x, y, z) -> (2 - y, x, z).
    expect = np.column_stack([2 - CUBE[:, 1], CUBE[:, 0], CUBE[:, 2]])
    np.testing.assert_allclose(mesh.points[8:16], expect, atol=1e-15)
    np.testing.assert_array_equal(mesh.points[16:18], [[0, 0, 5], [0, 0, 7]])
    np.testing.assert_array_equal(mesh.points[18], [10, 10, 10])  # assembly node
    np.testing.assert_array_equal(mesh.cells[1].data, [np.arange(8, 16)])
    np.testing.assert_array_equal(mesh.cells[2].data, [[16, 17]])


def test_regions_are_paths_under_the_assembly(read):
    assert _regions(read(_lfs(FIXTURE))) == {
        ("Assembly/Brick-1", "cell"): [0],
        ("Assembly/Brick-1/Base", "point"): [0, 1, 2, 3],
        ("Assembly/Brick-1/Body", "cell"): [0],
        ("Assembly/Brick-1/_Top_S2", "cell"): [0],
        ("Assembly/Brick-1/Top", "side"): [[0, 5]],
        ("Assembly/Brick-2", "cell"): [1],
        ("Assembly/Brick-2/Base", "point"): [8, 9, 10, 11],
        ("Assembly/Brick-2/Body", "cell"): [1],
        ("Assembly/Brick-2/_Top_S2", "cell"): [1],
        ("Assembly/Brick-2/Top", "side"): [[1, 5]],
        ("Assembly/Rod-1", "cell"): [2],
        ("Assembly/Rod-1/Ends", "point"): [16, 17],
        ("Assembly/RP", "point"): [18],
        ("Assembly/Fixed", "point"): [0, 1],
        ("Assembly/Both", "point"): [0, 1, 2, 3, 10],
        ("Assembly/Bricks", "cell"): [0, 1],
        ("Assembly/_Load_S2", "cell"): [1],
        ("Assembly/Load", "side"): [[1, 5]],
    }


def test_transforms_and_parts_are_field_data(read):
    mesh = read(_lfs(FIXTURE))
    np.testing.assert_array_equal(
        mesh.field_data["abaqus:transform:Assembly/Brick-1"], np.eye(4)
    )
    rod = np.eye(4)
    rod[2, 3] = 5.0
    np.testing.assert_array_equal(
        mesh.field_data["abaqus:transform:Assembly/Rod-1"], rod
    )
    brick2 = np.array(
        [[0, -1, 0, 2], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=float
    )
    np.testing.assert_allclose(
        mesh.field_data["abaqus:transform:Assembly/Brick-2"], brick2, atol=1e-15
    )
    parts = {
        k.split(":", 2)[2]: bytes(np.asarray(v, dtype=np.uint8)).decode()
        for k, v in mesh.field_data.items()
        if k.startswith("abaqus:part:")
    }
    assert parts == {
        "Assembly/Brick-1": "Brick",
        "Assembly/Brick-2": "Brick",
        "Assembly/Rod-1": "Rod",
    }


def test_engines_agree():
    core = mio.read(_lfs(FIXTURE), file_format="abaqus")
    python = _abaqus.read(FIXTURE)
    np.testing.assert_allclose(core.points, python.points, rtol=0, atol=1e-14)
    assert _regions(core) == _regions(python)
    assert sorted(core.field_data) == sorted(python.field_data)


DECK = """*Heading
*Part, name=Plate
*Node
1, 0., 0.
2, 1., 0.
3, 1., 1.
4, 0., 1.
*Element, type=CPS4
1, 1, 2, 3, 4
*Nset, nset=Corner
1,
*End Part
*Assembly, name=Model
*Instance, name=Plate-A, part=Plate
*End Instance
*Instance, name=Plate-B, part=plate
3., 0., 0.
*End Instance
*Nset, nset=Corners
Plate-A.Corner, Plate-B.Corner
*End Assembly
"""


def test_a_planar_deck_stays_planar(read, tmp_path):
    path = tmp_path / "plate.inp"
    path.write_text(DECK)
    mesh = read(path)
    assert mesh.points.shape == (8, 2)
    np.testing.assert_array_equal(mesh.points[4:], [[3, 0], [4, 0], [4, 1], [3, 1]])
    regions = _regions(mesh)
    # Part names are case-insensitive, as Abaqus's are.
    assert regions[("Model/Plate-B", "cell")] == [1]
    assert regions[("Model/Corners", "point")] == [0, 4]


def test_parts_without_instances_are_placed_under_their_names(read, tmp_path):
    path = tmp_path / "parts.inp"
    path.write_text(DECK.split("*Assembly")[0])
    regions = _regions(read(path))
    assert regions == {("Plate", "cell"): [0], ("Plate/Corner", "point"): [0]}


def test_a_python_buffer_reads_a_part_based_deck():
    import io

    mesh = _abaqus.read(io.StringIO(DECK))
    assert len(mesh.points) == 8


@pytest.mark.parametrize(
    "edit, match",
    [
        (lambda d: d.replace("part=plate", "part=Beam"), "unknown part 'Beam'"),
        (
            lambda d: d.replace("3., 0., 0.\n", "3., 0., 0.\n0., 0., 0., 0.\n"),
            "7 values",
        ),
        (lambda d: d.replace("*End Part\n", ""), "no \\*END PART"),
        (lambda d: d.replace("Plate-B.Corner", "Plate-C.Corner"), "unknown instance"),
        (lambda d: d.replace("Plate-B.Corner", "Plate-B.Edge"), "unknown NSET 'Edge'"),
    ],
)
def test_malformed_decks_are_refused_by_name(read, tmp_path, edit, match):
    path = tmp_path / "bad.inp"
    path.write_text(edit(DECK))
    with pytest.raises(mio.ReadError, match=match):
        read(path)


def test_a_flat_deck_keeps_its_names(read, tmp_path):
    path = tmp_path / "flat.inp"
    path.write_text(
        "*Node\n1, 0., 0., 0.\n2, 1., 0., 0.\n*Element, type=T3D2, elset=Bar\n"
        "1, 1, 2\n*Nset, nset=Ends\n1, 2\n"
    )
    mesh = read(path)
    assert set(_regions(mesh)) == {("Bar", "cell"), ("Ends", "point")}
    assert not any(k.startswith("abaqus:") for k in mesh.field_data)
