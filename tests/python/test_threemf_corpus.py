"""3MF packages of the 3MF Consortium (lib3mf's test files), PrusaSlicer on ours, and
packages that try to hurt the reader (roadmap 2.4.5)."""

import pathlib
import shutil
import subprocess
import warnings
import zipfile

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _core, _fallback
from meshioplusplus.threemf import _threemf

HERE = pathlib.Path(__file__).parent / "meshes" / "3mf_consortium"
HAS_ZLIB = getattr(_core, "__has_zlib__", False)

#: file: build items and their triangles, points, what a reader is told is left out
READ = {
    "HierarchicalComponent.3mf": ({"object_3": 12}, 8, ()),
    "Replaces_PP_701_04.3mf": ({"object_3": 12}, 8, ("slices",)),
    "2ProductionBoxes_OneSliceFile.3mf": (
        {"Sliced": 12, "Sliced_1": 13},
        17,
        ("slices",),
    ),
    "Box_Simple.3mf": ({"Box": 12}, 8, ("beams",)),
    "Pass.3mf": ({"Box": 12}, 8, ()),
    "Box_OverridePositive.3mf": ({"Box": 12}, 8, ()),
    "Box_ExtensionCustom.3mf": ({"Box": 12}, 8, ()),
    "MultiSliceStack_TwoFiles.3mf": ({"Box 1": 12, "Box 2": 12}, 16, ("slices",)),
    "3mfbase10_box.3mf": ({"object_4": 12}, 8, ("texture2dgroup",)),
    "3mfbase12_holed_cube.3mf": ({"CubeHole": 144}, 64, ()),
}
REFUSED = {
    "Unsupported.3mf": "extension 'us' .*ExtensionUnsupported",
    "NotListed.3mf": "extension 'xxx' .no namespace",
    "Slice_MustFail_TooRefsTooDeep.3mf": "names object 2",
}


@pytest.fixture(params=["core", "python"])
def read(request, monkeypatch):
    if request.param == "core":
        if not HAS_ZLIB:
            pytest.skip("the core reads deflated packages only with zlib")
        monkeypatch.setattr(_fallback, "_strict", True)
        return mio.threemf.read
    return _threemf.read


def _quiet(read, path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return read(path)


def test_every_file_is_listed():
    assert {p.name for p in HERE.glob("*.3mf")} == set(READ) | set(REFUSED)


@pytest.mark.parametrize("name", sorted(READ))
def test_counts(read, name):
    items, points, _ = READ[name]
    mesh = _quiet(read, HERE / name)
    assert len(mesh.points) == points
    assert {r.name: len(r.entries) for r in mesh.regions} == items
    assert [(b.type, len(b.data)) for b in mesh.cells] == [
        ("triangle", sum(items.values()))
    ]


@pytest.mark.parametrize("name", sorted(READ))
def test_what_is_left_out_is_said(name):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        _threemf.read(HERE / name)
    assert len(seen) == len(READ[name][2])
    for warning, word in zip(seen, READ[name][2]):
        assert word in str(warning.message)


@pytest.mark.parametrize("name", sorted(REFUSED))
def test_refusals(read, name):
    with pytest.raises(mio.ReadError, match=REFUSED[name]):
        read(HERE / name)


def test_colours_and_unit(read):
    box = _quiet(read, HERE / "3mfbase10_box.3mf")
    colours = np.asarray(box.cell_data["3mf:color"][0])
    assert colours[:10].tolist() == [[0, 128, 0, 255]] * 10
    assert colours[10:].tolist() == [[0, 0, 0, 0]] * 2  # textured
    holed = read(HERE / "3mfbase12_holed_cube.3mf")
    assert np.allclose(holed.field_data["meshio:length_unit"], [0.0254])


def test_items_in_other_parts_are_placed(read):
    mesh = _quiet(read, HERE / "2ProductionBoxes_OneSliceFile.3mf")
    tris = np.asarray(mesh.cells[0].data)
    first, second = (
        mesh.points[np.unique(tris[np.asarray(r.entries)])] for r in mesh.regions
    )
    # The items of the root model differ by 110 in x.
    assert np.allclose(second.min(axis=0) - first.min(axis=0), [110, 0, 0], atol=1e-3)


# lib3mf refuses these two for their slices, which meshio++ does not read.
_SLICES = {"2ProductionBoxes_OneSliceFile.3mf", "MultiSliceStack_TwoFiles.3mf"}


@pytest.mark.parametrize("name", sorted(set(READ) - _SLICES))
def test_lib3mf_agrees(name):
    lib3mf = pytest.importorskip("lib3mf")
    model = lib3mf.get_wrapper().CreateModel()
    reader = model.QueryReader("3mf")
    reader.SetStrictModeActive(False)
    reader.ReadFromFile(str(HERE / name))
    box = model.GetOutbox()
    points = _quiet(_threemf.read, HERE / name).points
    assert np.allclose(points.min(axis=0), list(box.MinCoordinate), atol=1e-4)
    assert np.allclose(points.max(axis=0), list(box.MaxCoordinate), atol=1e-4)


def _package(path, resources, build, extra=()):
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("3D/3dmodel.model", _model(resources, build))
        for name, text in extra:
            z.writestr(name, text)


def _model(resources, build, attributes=""):
    return (
        '<model xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" '
        'xmlns:p="http://schemas.microsoft.com/3dmanufacturing/production/2015/06" '
        'xmlns:m="http://schemas.microsoft.com/3dmanufacturing/material/2015/02" '
        f"{attributes}><resources>{resources}</resources><build>{build}</build></model>"
    )


TRIANGLE = (
    '<vertices><vertex x="0" y="0" z="0"/><vertex x="1" y="0" z="0"/>'
    '<vertex x="0" y="1" z="0"/></vertices><triangles>'
    '<triangle v1="0" v2="1" v3="2"/></triangles>'
)


@pytest.mark.parametrize(
    "text, rgba",
    [
        ("#0a0B0c", [10, 11, 12, 255]),
        ("#0A0B0C0D", [10, 11, 12, 13]),
        ("#GG0000", [0, 0, 0, 255]),
        ("0A0B0C0", [0, 0, 0, 255]),
        ("red", [0, 0, 0, 255]),
    ],
)
def test_colour_strings(tmp_path, read, text, rgba):
    path = tmp_path / "c.3mf"
    _package(
        path,
        f'<m:colorgroup id="1"><m:color color="{text}"/></m:colorgroup>'
        f'<object id="2" pid="1" pindex="0"><mesh>{TRIANGLE}</mesh></object>',
        '<item objectid="2"/>',
    )
    assert np.asarray(read(path).cell_data["3mf:color"][0]).tolist() == [rgba]


def test_a_part_that_is_missing(tmp_path, read):
    path = tmp_path / "m.3mf"
    _package(path, "", '<item objectid="1" p:path="/3D/none.model"/>')
    with pytest.raises(mio.ReadError, match="no model part '3D/none.model'"):
        read(path)


def test_components_cannot_multiply_without_end(tmp_path, read, monkeypatch):
    """Sixty levels of two components each: 2**60 empty objects in 5 kB."""
    monkeypatch.setenv("MESHIOPLUSPLUS_MAX_READ_ALLOC_MB", "1")
    resources = "".join(
        f'<object id="{k}"><components><component objectid="{k + 1}"/>'
        f'<component objectid="{k + 1}"/></components></object>'
        for k in range(1, 60)
    )
    path = tmp_path / "bomb.3mf"
    _package(
        path,
        resources + '<object id="60"><components/></object>',
        '<item objectid="1"/>',
    )
    with pytest.raises(mio.ReadError, match="a 3MF build expands past"):
        read(path)


def _two_boxes():
    corners = np.array(
        [[x, y, z] for z in (0, 10) for y in (0, 10) for x in (0, 10)], dtype=float
    )
    quads = np.array(
        [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 4, 6, 2],
            [1, 3, 7, 5],
        ]
    )
    tris = np.vstack([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    colours = np.array([[255, 0, 0, 255]] * 12 + [[0, 0, 255, 255]] * 12, np.uint8)
    return mio.Mesh(
        np.vstack([corners, corners * [1, 1, 2] + [20, 0, 0]]),
        [("triangle", np.vstack([tris, tris + 8]))],
        cell_data={"3mf:color": [colours]},
        regions=[
            mio.Region("red part", "cell", np.arange(12)),
            mio.Region("blue part", "cell", np.arange(12, 24)),
        ],
    )


@pytest.mark.skipif(shutil.which("prusa-slicer") is None, reason="needs PrusaSlicer")
def test_prusa_slicer_opens_what_we_write(tmp_path):
    path = tmp_path / "two.3mf"
    mio.write(path, _two_boxes())
    out = subprocess.run(
        ["prusa-slicer", "--info", str(path)],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    values = [line.split("=")[1].strip() for line in out.splitlines() if "=" in line]
    keys = [line.split("=")[0].strip() for line in out.splitlines() if "=" in line]
    got = {}
    for key, value in zip(keys, values):
        got.setdefault(key, []).append(value)
    assert got["number_of_facets"] == ["12", "12"]
    assert got["manifold"] == ["yes", "yes"]
    assert sorted(round(float(v)) for v in got["volume"]) == [1000, 2000]
    # Its own export of the plate, with both of our readers.
    back = tmp_path / "back.3mf"
    subprocess.run(
        ["prusa-slicer", "--export-3mf", "-o", str(back), str(path)],
        capture_output=True,
        check=True,
    )
    for engine in (mio.threemf.read, _threemf.read):
        plate = engine(back)
        assert sorted(len(r.entries) for r in plate.regions) == [12, 12]
