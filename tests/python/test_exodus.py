import pathlib

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus.exodus import _exodus as py_exodus

from . import helpers
from .exodus_fixture import (
    BLOCK_IDS,
    BLOCK_NAMES,
    NODE_SET_IDS,
    NODE_SETS,
    QA_RECORD,
    SIDE_SET_EXPECTED,
    SIDE_SET_ID,
    SIDE_SET_NAME,
    SPHERE_ATTRIBUTE_NAME,
    SPHERE_BLOCK_NODES,
    SPHERE_POINTS,
    SPHERE_RADII,
    TIME_VALUES,
    temperature_at,
    write_fixture,
    write_sphere_fixture,
)

netCDF4 = pytest.importorskip("netCDF4")

_HAS_CPP = getattr(_core, "__has_netcdf__", False)


@pytest.fixture
def seacas_file(tmp_path):
    """A SEACAS/Cubit-shaped file: qa_records, 2 same-type blocks, sets, 3 steps."""
    return write_fixture(tmp_path / "seacas.exo")


def _readers():
    """The C++ core and the pure-Python twin, which must agree.

    Both are exercised directly rather than through the shim, because the shim
    silently falls back on any core failure -- which is precisely what hid the
    `qa_records` throw for as long as it did.
    """
    readers = [pytest.param(py_exodus.read, id="python")]
    if _HAS_CPP:
        readers.append(
            pytest.param(
                lambda p, time_step=0: _core.exodus_read(str(p), time_step=time_step),
                id="cpp",
            )
        )
    return readers


@pytest.fixture
def sphere_file(tmp_path):
    """A peridynamics-shaped file: 2-D, NUL-padded SPHERE elem_type, attributes."""
    return write_sphere_fixture(tmp_path / "spheres.exo")


def _writers():
    """The C++ core writer and the pure-Python twin, which must agree."""
    writers = [pytest.param(py_exodus.write, id="python")]
    if _HAS_CPP:
        writers.append(
            pytest.param(lambda p, m: _core.exodus_write(str(p), m), id="cpp")
        )
    return writers


test_set = [
    helpers.empty_mesh,
    helpers.tri_mesh,
    helpers.tri_mesh_2d,
    helpers.triangle6_mesh,
    helpers.quad_mesh,
    helpers.quad8_mesh,
    helpers.tri_quad_mesh,
    helpers.tet_mesh,
    helpers.tet10_mesh,
    helpers.hex_mesh,
    helpers.hex20_mesh,
    helpers.add_point_data(helpers.tri_mesh, 1),
    helpers.add_point_data(helpers.tri_mesh, 2),
    helpers.add_point_data(helpers.tri_mesh, 3),
    helpers.add_point_sets(helpers.tri_mesh),
    helpers.add_point_sets(helpers.tet_mesh),
]


@pytest.mark.parametrize("mesh", test_set)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path, meshioplusplus.exodus.write, meshioplusplus.exodus.read, mesh, 1.0e-15
    )


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.e")
    # With additional, insignificant suffix:
    helpers.generic_io(tmp_path / "test.0.e")


# ---------------------------------------------------------------------------- #
# Real-world (SEACAS/Cubit-shaped) files. See tests/python/exodus_fixture.py --  #
# meshio++'s own writer cannot emit qa_records/eb_names/side sets, so a          #
# round-trip test could not have caught any of this.                            #
# ---------------------------------------------------------------------------- #


@pytest.mark.parametrize("reader", _readers())
def test_qa_records_do_not_fail_the_read(reader, seacas_file):
    """The regression: this used to throw, making the format unusable in WASM."""
    mesh = reader(seacas_file)
    assert len(mesh.points) == 12
    assert [cb.type for cb in mesh.cells] == ["hexahedron", "hexahedron"]
    # Provenance is preserved, not silently dropped -- it rides the ExodusInfo
    # side channel on the C++ path (NDArray has no string dtype). QA records have
    # their own slot, so they do not end up in (and grow) `info`.
    assert list(mesh.info) == []
    assert mesh.qa_records == [QA_RECORD]


@pytest.mark.parametrize("reader", _readers())
def test_element_blocks_become_named_cell_regions(reader, seacas_file):
    mesh = reader(seacas_file)
    cell_regions = {r.name: r for r in mesh.regions if r.kind == "cell"}
    assert sorted(cell_regions) == sorted(BLOCK_NAMES)
    # Both blocks are HEX8: they must NOT collapse together. Each holds exactly
    # its own cell, and carries its own Exodus block id as the tag.
    for k, name in enumerate(BLOCK_NAMES):
        region = cell_regions[name]
        assert region.entries.tolist() == [k], f"{name} must hold only its own cell"
        assert region.tag == BLOCK_IDS[k]
        assert region.dim == 3


@pytest.mark.parametrize("reader", _readers())
def test_node_sets_become_point_regions(reader, seacas_file):
    mesh = reader(seacas_file)
    point_regions = {r.name: r for r in mesh.regions if r.kind == "point"}
    assert sorted(point_regions) == sorted(NODE_SETS)
    for k, (name, nodes) in enumerate(NODE_SETS.items()):
        # Entries are canonicalized (sorted) by AddRegion, so compare as sets.
        assert sorted(point_regions[name].entries.tolist()) == sorted(nodes)
        assert point_regions[name].tag == NODE_SET_IDS[k]
    # point_sets is a compat view over the same regions.
    assert sorted(mesh.point_sets) == sorted(NODE_SETS)


@pytest.mark.parametrize("reader", _readers())
def test_side_sets_become_side_regions_with_remapped_facets(reader, seacas_file):
    mesh = reader(seacas_file)
    side_regions = [r for r in mesh.regions if r.kind == "side"]
    assert len(side_regions) == 1
    region = side_regions[0]
    assert region.name == SIDE_SET_NAME
    assert region.tag == SIDE_SET_ID
    # The two entries use DIFFERENT Exodus side numbers (4 and 2), so an
    # identity side->facet mapping would give a visibly wrong answer here.
    assert [tuple(row) for row in region.entries.tolist()] == SIDE_SET_EXPECTED


def test_side_facets_match_cell_faces(seacas_file):
    """Pin the exo_face_index table against the actual face topology.

    The mapping is only correct if the facet it names really is the face the
    Exodus side number described -- assert that by node set, not by trusting the
    transcription.
    """
    from meshioplusplus._regions import block_bases
    from meshioplusplus._skin import _CELL_FACES

    mesh = py_exodus.read(seacas_file)
    region = next(r for r in mesh.regions if r.kind == "side")
    bases = block_bases(mesh.cells)
    for cell, facet in region.entries.tolist():
        # Side entries are GLOBAL block-major cell indices; resolve through the
        # same bases the reader used rather than assuming one cell per block.
        b = int(np.searchsorted(bases, cell, side="right")) - 1
        row = mesh.cells[b].data[cell - bases[b]]
        # _CELL_FACES rows are (face_type, num_corners, local_node_indices).
        _, _, local = _CELL_FACES[mesh.cells[b].type][facet]
        face_nodes = {int(row[i]) for i in local}
        # Both side-set facets were chosen to be end faces, i.e. exactly the
        # nodes of the matching node set.
        expected = set(NODE_SETS["left"] if cell == 0 else NODE_SETS["right"])
        assert face_nodes == expected, f"cell {cell} facet {facet} is the wrong face"


@pytest.mark.parametrize("reader", _readers())
@pytest.mark.parametrize("step", [0, 1, 2, -1, -3])
def test_time_step_selects_the_requested_step(reader, step, seacas_file):
    mesh = reader(seacas_file, time_step=step)
    expected = temperature_at(step % len(TIME_VALUES))
    assert np.allclose(mesh.point_data["temperature"], expected)


@pytest.mark.parametrize("reader", _readers())
@pytest.mark.parametrize("step", [3, 7, -4])
def test_out_of_range_time_step_is_an_error_naming_the_count(reader, step, seacas_file):
    """Never a silent clamp: returning step 0 for a bad request is the failure
    mode this option exists to remove."""
    with pytest.raises(Exception, match=r"3 steps"):
        reader(seacas_file, time_step=step)


def test_cpp_matches_python(seacas_file):
    """The two paths must be interchangeable, since the shim swaps them freely."""
    if not _HAS_CPP:
        pytest.skip("core built without netCDF")
    for step in (0, 1, 2):
        cpp = _core.exodus_read(str(seacas_file), time_step=step)
        py = py_exodus.read(seacas_file, time_step=step)
        assert np.allclose(cpp.points, py.points)
        assert [cb.type for cb in cpp.cells] == [cb.type for cb in py.cells]
        for a, b in zip(cpp.cells, py.cells):
            assert np.array_equal(a.data, b.data)
        assert np.allclose(cpp.point_data["temperature"], py.point_data["temperature"])
        assert list(cpp.info) == list(py.info)
        assert cpp.qa_records == py.qa_records

        # Regions are compared as a set: AddRegion canonicalizes entries, but
        # the two readers build the list in a different order (blocks first vs
        # sets first), which is not part of the contract.
        def key(regions):
            return sorted(
                (
                    r.name,
                    r.kind,
                    r.dim,
                    r.tag,
                    tuple(map(tuple, np.atleast_2d(r.entries))),
                )
                for r in regions
            )

        assert key(cpp.regions) == key(py.regions)


def test_generic_read_and_metadata_report_time_steps(seacas_file):
    mesh = meshioplusplus.read(seacas_file, time_step=-1)
    assert np.allclose(mesh.point_data["temperature"], temperature_at(2))

    meta = meshioplusplus.read_metadata(seacas_file)
    assert meta["format"] == "exodus"
    assert list(meta["time_values"]) == TIME_VALUES


def test_reader_supports_options():
    """Exodus is now an options-aware reader; before this change it was not."""
    if not _HAS_CPP:
        pytest.skip("core built without netCDF")
    assert _core.reader_supports_options("exodus")


# ---------------------------------------------------------------------------- #
# Peridynamics-shaped files: SPHERE elements, 2-D coordinates and per-element    #
# attributes. See tests/python/exodus_fixture.py's SPHERE_FIXTURE_FACTS.         #
# ---------------------------------------------------------------------------- #

ATTRIBUTE_KEY = "exodus:attr:" + SPHERE_ATTRIBUTE_NAME


@pytest.mark.parametrize("reader", _readers())
def test_nul_terminated_elem_type_is_read(reader, sphere_file):
    """The regression: an `elem_type` of "SPHERE\\0" must still be SPHERE.

    NetCDF.jl counts the terminating NUL as part of the attribute, so the C++
    reader compared 7 characters against its type table and failed with
    "unknown element type SPHERE" -- the NUL invisible in the message, because
    `what()` is a `const char*`. netCDF4-python strips it, so only the C++ path
    (and therefore only WASM, which has no Python fallback) ever failed.
    """
    mesh = reader(sphere_file)
    assert [cb.type for cb in mesh.cells] == ["vertex", "vertex"]
    for block, nodes in zip(mesh.cells, SPHERE_BLOCK_NODES):
        assert block.data.reshape(-1).tolist() == nodes


@pytest.mark.parametrize("reader", _readers())
def test_two_dimensional_points_pad_to_three_components(reader, sphere_file):
    """num_dim=2 with coordx/coordy and no coordz -- z fills with zeros."""
    mesh = reader(sphere_file)
    assert mesh.points.shape == (len(SPHERE_POINTS), 3)
    assert np.allclose(mesh.points[:, :2], SPHERE_POINTS)
    assert np.all(mesh.points[:, 2] == 0.0)


@pytest.mark.parametrize("reader", _readers())
def test_element_attributes_become_prefixed_cell_data(reader, sphere_file):
    """A SPHERE's radius lives in `attrib{k}`; it must reach the user as data.

    The prefix keeps it apart from a same-named element *variable*, which is a
    genuinely different concept (attributes are constant in time).
    """
    mesh = reader(sphere_file)
    assert ATTRIBUTE_KEY in mesh.cell_data
    values = mesh.cell_data[ATTRIBUTE_KEY]
    assert len(values) == len(mesh.cells), "one array per cell block"
    assert values[0].tolist() == SPHERE_RADII
    # Block 2 carries no attribute at all -- NaN, since a cell_data array must
    # cover every block and there is no value to report.
    assert np.all(np.isnan(values[1]))


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_element_attributes_round_trip(reader, writer, sphere_file, tmp_path):
    """Both writers must put attributes back where both readers find them."""
    mesh = py_exodus.read(sphere_file)
    out = tmp_path / "out.exo"
    writer(out, mesh)

    back = reader(out)
    values = back.cell_data[ATTRIBUTE_KEY]
    assert values[0].tolist() == SPHERE_RADII
    # The all-NaN block must NOT gain an attribute of its own: that NaN means
    # "this block never had one", so writing it back would be inventing data.
    assert np.all(np.isnan(values[1]))
    with netCDF4.Dataset(out) as nc:
        assert "num_att_in_blk1" in nc.dimensions
        assert "num_att_in_blk2" not in nc.dimensions


@pytest.mark.parametrize("writer", _writers())
def test_non_scalar_element_attribute_is_an_error(writer, sphere_file, tmp_path):
    """An Exodus attribute is one value per element -- a vector cannot go there."""
    mesh = py_exodus.read(sphere_file)
    mesh.cell_data[ATTRIBUTE_KEY] = [np.zeros((len(cb.data), 2)) for cb in mesh.cells]
    with pytest.raises(Exception, match="scalar"):
        writer(tmp_path / "bad.exo", mesh)


def test_cpp_matches_python_on_spheres(sphere_file):
    """The shim swaps the two paths freely, so they must agree on this file too."""
    if not _HAS_CPP:
        pytest.skip("core built without netCDF")
    cpp = _core.exodus_read(str(sphere_file))
    py = py_exodus.read(sphere_file)
    assert np.allclose(cpp.points, py.points)
    assert [cb.type for cb in cpp.cells] == [cb.type for cb in py.cells]
    for a, b in zip(cpp.cells, py.cells):
        assert np.array_equal(a.data, b.data)
    assert sorted(cpp.cell_data) == sorted(py.cell_data)
    for name, arrays in cpp.cell_data.items():
        for a, b in zip(arrays, py.cell_data[name]):
            assert np.array_equal(a, b, equal_nan=True)


def test_generic_read_handles_spheres(sphere_file):
    """The public entry point, i.e. what the CLI and every consumer goes through."""
    mesh = meshioplusplus.read(sphere_file)
    assert [cb.type for cb in mesh.cells] == ["vertex", "vertex"]
    assert mesh.cell_data[ATTRIBUTE_KEY][0].tolist() == SPHERE_RADII


# ---------------------------------------------------------------------------- #
# The real PeriLab output from VSCode-MDPA-Preview#63. Everything above          #
# constructs the failing shape; this is the file that actually failed. See       #
# tests/python/meshes/exodus/README.md for provenance and licensing.             #
# ---------------------------------------------------------------------------- #

PERILAB_FILE = (
    pathlib.Path(__file__).resolve().parent
    / "meshes"
    / "exodus"
    / "DCBmodel_PD_solid.e"
)

#: 4 SPHERE element blocks, in file order.
PERILAB_BLOCK_SIZES = [216, 216, 36, 36]
PERILAB_POINT_DATA = [
    "Cauchy Stressxx",
    "Cauchy Stressxy",
    "Cauchy Stressyx",
    "Cauchy Stressyy",
    "Damage",
    "Displacementsx",
    "Displacementsy",
    "Forcesx",
    "Forcesy",
]
PERILAB_NUM_STEPS = 10


@pytest.fixture
def perilab_file():
    """The reference file, having checked it is not an unfetched LFS pointer.

    A hard failure with a readable message rather than a skip: the two CI jobs
    that run this suite (`test`, `coverage`) both check out with `lfs: true`, so
    a pointer here means the checkout is broken, and skipping would let that
    look green. The netCDF error you get from reading a 130-byte pointer says
    nothing about the cause.
    """
    with open(PERILAB_FILE, "rb") as f:
        if f.read(24).startswith(b"version https://git-lfs"):
            pytest.fail(f"{PERILAB_FILE.name} is a Git-LFS pointer; run `git lfs pull`")
    return PERILAB_FILE


def test_the_reference_file_still_carries_a_nul_terminated_elem_type(perilab_file):
    """Guard the fixture's defining property, not just the code that reads it.

    Everything below passes just as well against a file whose `elem_type` is a
    plain 6-character "SPHERE" — so if this file were ever re-fetched from an
    upstream that had switched netCDF writers, the regression suite would go on
    passing while testing nothing. The classic-format encoding of an attribute
    is `[nc_type][nelems][value]`, so assert the recorded length is 7, i.e. that
    the terminating NUL is genuinely counted in.
    """
    import struct

    blob = perilab_file.read_bytes()
    assert not blob.startswith(
        b"version https://git-lfs"
    ), "the fixture is an unfetched Git-LFS pointer; run `git lfs pull`"
    padded = struct.pack(">II", 2, 7) + b"SPHERE\x00"  # 2 = NC_CHAR
    plain = struct.pack(">II", 2, 6) + b"SPHERE"
    assert blob.count(padded) == len(PERILAB_BLOCK_SIZES)
    assert blob.count(plain) == 0, "no block may have the plain 6-character form"


@pytest.mark.parametrize("reader", _readers())
def test_perilab_reference_file(reader, perilab_file):
    """The end-to-end regression: this read used to fail on the C++ path.

    `Exodus: unknown element type SPHERE` — on a type both tables had mapped to
    `vertex` all along. Only the C++ reader compared the NUL too, so this was
    invisible from Python and fatal in WASM, which has no fallback.
    """
    mesh = reader(perilab_file)

    assert [cb.type for cb in mesh.cells] == ["vertex"] * len(PERILAB_BLOCK_SIZES)
    assert [len(cb.data) for cb in mesh.cells] == PERILAB_BLOCK_SIZES
    # num_dim = 2 (coordx/coordy, no coordz): points pad out to three columns.
    assert mesh.points.shape == (504, 3)
    assert np.all(mesh.points[:, 2] == 0.0)

    assert sorted(mesh.point_data) == PERILAB_POINT_DATA
    # None of these recombine: `categorize()` only pairs names ending in an
    # UPPERCASE X/Y/Z, and PeriLab writes "Displacementsx".
    assert mesh.point_data["Damage"].shape == (504,)

    cell_regions = {r.name: r for r in mesh.regions if r.kind == "cell"}
    assert sorted(cell_regions) == ["block_1", "block_2", "block_3", "block_4"]
    for name, size in zip(sorted(cell_regions), PERILAB_BLOCK_SIZES):
        # A SPHERE is topologically a point, so its blocks are dimension 0.
        assert len(cell_regions[name].entries) == size
        assert cell_regions[name].dim == 0
    point_regions = [r for r in mesh.regions if r.kind == "point"]
    assert len(point_regions) == 2
    assert all(len(r.entries) == 36 for r in point_regions)

    # qa_records/info_records: real provenance, the thing that used to throw.
    assert any(
        "PeriLab" in line
        for line in list(mesh.info) + [f for r in mesh.qa_records for f in r]
    )


@pytest.mark.parametrize("reader", _readers())
def test_perilab_reference_file_time_steps(reader, perilab_file):
    """A genuine 10-step run: the damage field is what makes a wrong step visible."""
    first = reader(perilab_file, time_step=0)
    last = reader(perilab_file, time_step=-1)
    # Undamaged at t=0 and cracked at the end -- so a reader silently pinned to
    # step 0 (the pre-v8.6.0 behaviour) would fail this, not merely differ.
    assert np.nanmax(first.point_data["Damage"]) == 0.0
    assert np.nanmax(last.point_data["Damage"]) == pytest.approx(0.48148148, abs=1e-7)

    meta = meshioplusplus.read_metadata(perilab_file)
    assert meta["format"] == "exodus"
    assert len(meta["time_values"]) == PERILAB_NUM_STEPS
    assert meta["time_values"][0] == 0.0


def test_perilab_reference_file_cpp_matches_python(perilab_file):
    """The shim swaps the paths freely, so they must agree on the real file too."""
    if not _HAS_CPP:
        pytest.skip("core built without netCDF")
    cpp = _core.exodus_read(str(perilab_file))
    py = py_exodus.read(perilab_file)
    assert np.array_equal(cpp.points, py.points)
    assert [cb.type for cb in cpp.cells] == [cb.type for cb in py.cells]
    for a, b in zip(cpp.cells, py.cells):
        assert np.array_equal(a.data, b.data)
    assert sorted(cpp.point_data) == sorted(py.point_data)
    for name in cpp.point_data:
        assert np.array_equal(cpp.point_data[name], py.point_data[name])
    assert list(cpp.info) == list(py.info)
    assert cpp.qa_records == py.qa_records

    def key(regions):
        return sorted(
            (r.name, r.kind, r.dim, r.tag, tuple(map(tuple, np.atleast_2d(r.entries))))
            for r in regions
        )

    assert key(cpp.regions) == key(py.regions)


# ---------------------------------------------------------------------------- #
# v9.9.0: the three things this writer used to drop -- ordinary cell_data,       #
# block names, and the time value. Both writers must agree, so every case is     #
# parametrized over both and read back with both readers.                       #
# ---------------------------------------------------------------------------- #


def _two_block_mesh():
    """Two same-type blocks, so a per-block element variable has real structure."""
    return meshioplusplus.Mesh(
        np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
            ]
        ),
        [
            ("triangle", np.array([[0, 1, 2]])),
            ("triangle", np.array([[0, 2, 3], [1, 4, 2]])),
        ],
    )


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_cell_data_round_trips_as_element_variables(reader, writer, tmp_path):
    """The regression: this writer emitted no `vals_elem_var` at all."""
    mesh = _two_block_mesh()
    mesh.cell_data["material"] = [
        np.array([7.0]),
        np.array([8.0, 9.0]),
    ]
    out = tmp_path / "ev.exo"
    writer(out, mesh)

    back = reader(out)
    assert "material" in back.cell_data, "ordinary cell_data was dropped"
    values = back.cell_data["material"]
    assert len(values) == len(mesh.cells)
    assert values[0].ravel().tolist() == [7.0]
    assert values[1].ravel().tolist() == [8.0, 9.0]


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_multi_component_cell_data_round_trips(reader, writer, tmp_path):
    """A vector cell field is one element variable per component."""
    mesh = _two_block_mesh()
    mesh.cell_data["stress"] = [
        np.array([[0.0, 1.0, 2.0]]),
        np.array([[3.0, 4.0, 5.0], [6.0, 7.0, 8.0]]),
    ]
    out = tmp_path / "vec.exo"
    writer(out, mesh)

    back = reader(out)
    values = back.cell_data["stress"]
    assert values[0].shape == (1, 3)
    assert values[1].shape == (2, 3)
    assert values[0].tolist() == [[0.0, 1.0, 2.0]]
    assert values[1].tolist() == [[3.0, 4.0, 5.0], [6.0, 7.0, 8.0]]


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_arrays_are_the_scalars_the_exodus_library_knows(reader, writer, tmp_path):
    """Exodus has scalar variables only, found by the names of the file's storage
    model (`file_size`). SEACAS's tools read nothing of a file that mixes the two."""
    mesh = _two_block_mesh()
    n = len(mesh.points)
    long = "a name of more than thirty-three characters"
    mesh.point_data = {
        "T": np.arange(n, dtype=float),
        "U": np.arange(3 * n, dtype=np.float32).reshape(n, 3),
        "one": np.arange(n, dtype=np.int32).reshape(n, 1),
        "tensor": np.arange(4 * n, dtype=float).reshape(n, 2, 2),
        long: np.arange(2 * n, dtype=np.int64).reshape(n, 2),
    }
    mesh.cell_data = {
        "F": [np.arange(4.0).reshape(1, 2, 2), np.arange(8.0).reshape(2, 2, 2)]
    }
    out = tmp_path / "scalars.exo"
    writer(out, mesh)
    with netCDF4.Dataset(out) as nc:
        assert nc.file_size == 1
        nc.set_auto_mask(False)
        assert "coord" not in nc.variables
        np.testing.assert_array_equal(nc["coordy"][:], mesh.points[:, 1])

        def names(key):
            return [b"".join(row).decode().rstrip("\0") for row in nc[key][:]]

        assert names("name_nod_var") == ["T", "UX", "UY", "UZ"] + [
            f"{long}_1",
            f"{long}_2",
            "one",
            "tensor_1",
            "tensor_2",
            "tensor_3",
            "tensor_4",
        ]
        assert names("name_elem_var") == ["F_1", "F_2", "F_3", "F_4"]
        assert nc["elem_var_tab"].shape == (2, 4)
        for k in range(11):
            var = nc[f"vals_nod_var{k + 1}"]
            assert var.dimensions == ("time_step", "num_nodes")
        np.testing.assert_array_equal(
            nc["vals_nod_var3"][0], mesh.point_data["U"][:, 1]
        )
        np.testing.assert_array_equal(nc["vals_elem_var2eb2"][0], [1.0, 5.0])

    back = reader(out)
    assert set(back.point_data) == set(mesh.point_data)
    for name, values in mesh.point_data.items():
        assert back.point_data[name].dtype == values.dtype, name
        np.testing.assert_array_equal(back.point_data[name], values)
    for got, want in zip(back.cell_data["F"], mesh.cell_data["F"]):
        np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize("reader", _readers())
def test_components_a_tool_renamed_stay_scalars(reader, tmp_path):
    """The shapes are only used while the names are those the writer gave."""
    mesh = _two_block_mesh()
    n = len(mesh.points)
    mesh.point_data = {"a": np.arange(2.0 * n).reshape(n, 2)}
    out = tmp_path / "renamed.exo"
    py_exodus.write(out, mesh)
    with netCDF4.Dataset(out, "r+") as nc:
        nc["name_nod_var"][1, 0] = b"b"
    back = reader(out)
    assert sorted(back.point_data) == ["a_1", "b_2"]
    np.testing.assert_array_equal(back.point_data["b_2"], mesh.point_data["a"][:, 1])
    # An attribute that describes more than there is.
    for bad in ([0, 1, 9], [0, 5, 2], [-1, 1, 2], [0], [0, 1, 0]):
        with netCDF4.Dataset(out, "r+") as nc:
            nc["name_nod_var"][1, 0] = b"a"
            nc["name_nod_var"].setncattr("meshio_shapes", np.array(bad, dtype="i8"))
        assert sorted(reader(out).point_data) == ["a_1", "a_2"]


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_block_names_round_trip_through_cell_regions(reader, writer, tmp_path):
    """A block name used to come back as the reader's synthetic "Block N"."""
    from meshioplusplus._regions import Region

    mesh = _two_block_mesh()
    mesh.regions = [
        Region("inner", "cell", np.array([0]), dim=2),
        Region("outer", "cell", np.array([1, 2]), dim=2),
    ]
    out = tmp_path / "named.exo"
    writer(out, mesh)

    back = reader(out)
    names = {r.name for r in back.regions if r.kind == "cell"}
    assert "inner" in names and "outer" in names, f"got {names}"


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_time_value_comes_from_field_data(reader, writer, tmp_path):
    """`time_whole` was hard-coded 0, so a labelled frame lost its time."""
    mesh = _two_block_mesh()
    mesh.field_data["exodus:time"] = np.array([2.5])
    out = tmp_path / "t.exo"
    writer(out, mesh)

    with netCDF4.Dataset(out) as nc:
        assert float(nc.variables["time_whole"][0]) == pytest.approx(2.5)

    # And it comes back as `exodus:time`, so a frame survives a round trip.
    back = reader(out)
    assert back.field_data["exodus:time"].ravel()[0] == pytest.approx(2.5)


def test_a_region_less_mesh_still_writes_no_eb_names(tmp_path):
    """`eb_names` is written only when a block actually has a name."""
    py_exodus.write(tmp_path / "plain.exo", _two_block_mesh())
    with netCDF4.Dataset(tmp_path / "plain.exo") as nc:
        assert "eb_names" not in nc.variables


def _quadratic_cells():
    """A unit hexahedron20/hexahedron27/wedge15, each in meshio++ (VTK) order."""
    c = np.array(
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
    edges = [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4)]
    edges += [(0, 4), (1, 5), (2, 6), (3, 7)]
    faces = [
        (0, 4, 7, 3),
        (1, 2, 6, 5),
        (0, 1, 5, 4),
        (3, 7, 6, 2),
        (0, 3, 2, 1),
        (4, 5, 6, 7),
    ]
    h20 = np.vstack([c] + [(c[a] + c[b])[None] / 2 for a, b in edges])
    h27 = np.vstack(
        [h20] + [c[list(f)].mean(0)[None] for f in faces] + [c.mean(0)[None]]
    )
    w = c[[0, 1, 3, 4, 5, 7]]
    w_edges = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]
    w15 = np.vstack([w] + [(w[a] + w[b])[None] / 2 for a, b in w_edges])
    quads = [(0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)]
    w18 = np.vstack([w15] + [w[list(q)].mean(0)[None] for q in quads])
    return {
        "hexahedron20": h20,
        "hexahedron27": h27,
        "wedge15": w15,
        "wedge18": w18,
    }


@pytest.mark.parametrize("engine", ["cpp", "python"])
@pytest.mark.parametrize(
    "cell_type", ["hexahedron20", "hexahedron27", "wedge15", "wedge18"]
)
def test_quadratic_solids_are_written_in_seacas_order(tmp_path, engine, cell_type):
    # SEACAS lists the vertical mid-edges before the top ring (Hex27: body
    # centre first, then the face centres). VTK's own Exodus reader applies the
    # same tables, so it must place every node back at its coordinate.
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import vtk_to_numpy

    pts = _quadratic_cells()[cell_type]
    mesh = meshioplusplus.Mesh(pts, [(cell_type, np.arange(len(pts))[None])])
    out = str(tmp_path / "q.exo")
    if engine == "cpp":
        _core.exodus_write(out, mesh)
    else:
        py_exodus.write(out, mesh)
    reader = vtk.vtkExodusIIReader()
    reader.SetFileName(out)
    reader.UpdateInformation()
    reader.SetAllArrayStatus(reader.ELEM_BLOCK, 1)
    reader.Update()
    block = reader.GetOutput().GetBlock(0).GetBlock(0)
    cell = block.GetCell(0)
    ids = [cell.GetPointId(i) for i in range(cell.GetNumberOfPoints())]
    np.testing.assert_array_equal(vtk_to_numpy(block.GetPoints().GetData())[ids], pts)
    back = meshioplusplus.read(out)
    np.testing.assert_array_equal(back.points[back.cells[0].data[0]], pts)


def test_global_variables_round_trip(tmp_path):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    mesh = meshioplusplus.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]]))],
        field_data={
            "exodus:global:residual": np.array([0.5]),
            "exodus:global:iterations": np.array([7.0]),
        },
    )
    path = tmp_path / "g.e"
    meshioplusplus.write(path, mesh, file_format="exodus")
    back = meshioplusplus.read(path)
    assert back.field_data["exodus:global:residual"].tolist() == [0.5]
    assert back.field_data["exodus:global:iterations"].tolist() == [7.0]
    import netCDF4

    with netCDF4.Dataset(path) as nc:
        names = sorted(
            b"".join(c).decode().rstrip("\x00") for c in nc["name_glo_var"][:]
        )
    assert names == ["iterations", "residual"]


def _polyhedral_mesh():
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
            [2, 0, 0],
        ],
        float,
    )
    cube = [
        [
            np.array(f)
            for f in (
                [0, 3, 2, 1],
                [4, 5, 6, 7],
                [0, 1, 5, 4],
                [1, 2, 6, 5],
                [2, 3, 7, 6],
                [3, 0, 4, 7],
            )
        ]
    ]
    polys = [np.array([1, 8, 2]), np.array([1, 8, 2, 5])]
    return meshioplusplus.Mesh(pts, [("polygon", polys), ("polyhedron8", cube)])


def test_nsided_and_nfaced_blocks_round_trip(tmp_path):
    path = tmp_path / "p.e"
    meshioplusplus.write(path, _polyhedral_mesh(), file_format="exodus")
    back = meshioplusplus.read(path)
    assert [c.type for c in back.cells] == ["polygon", "polyhedron8"]
    assert [list(map(int, r)) for r in back.cells[0].data] == [[1, 8, 2], [1, 8, 2, 5]]
    faces = [list(map(int, f)) for f in back.cells[1].data[0]]
    assert faces[0] == [0, 3, 2, 1] and len(faces) == 6


def test_set_variables_round_trip(tmp_path):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], float)
    mesh = meshioplusplus.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))],
        regions=[meshioplusplus.Region("inlet", "point", np.array([0, 2]))],
        field_data={"exodus:nset:inlet:temperature": np.array([300.0, 310.0])},
    )
    path = tmp_path / "s.e"
    meshioplusplus.write(path, mesh, file_format="exodus")
    back = meshioplusplus.read(path)
    assert back.field_data["exodus:nset:inlet:temperature"].tolist() == [300.0, 310.0]


def test_info_records_are_written_back(tmp_path):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    mesh = meshioplusplus.Mesh(
        pts, [("triangle", np.array([[0, 1, 2]]))], info=["made by a test", "twice"]
    )
    path = tmp_path / "i.e"
    meshioplusplus.write(path, mesh, file_format="exodus")
    assert meshioplusplus.read(path).info == ["made by a test", "twice"]
    import netCDF4

    with netCDF4.Dataset(path) as nc:
        assert "info_records" in nc.variables


def _writers():
    writers = [pytest.param(py_exodus.write, id="python")]
    if _HAS_CPP:
        writers.append(
            pytest.param(lambda p, m: _core.exodus_write(str(p), m), id="cpp")
        )
    return writers


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_qa_and_info_records_round_trip_without_growing(
    tmp_path, seacas_file, reader, writer
):
    mesh = reader(seacas_file)
    mesh.info = ["a note"]
    for k in range(2):
        path = tmp_path / f"r{k}.e"
        writer(path, mesh)
        mesh = reader(path)
        assert list(mesh.info) == ["a note"]
        assert mesh.qa_records == [QA_RECORD]
    import netCDF4

    with netCDF4.Dataset(path) as nc:
        assert nc.variables["qa_records"].shape == (1, 4, 33)


@pytest.mark.parametrize("writer", _writers())
def test_qa_strings_are_cut_to_32_bytes_and_a_bad_record_is_refused(tmp_path, writer):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    mesh = meshioplusplus.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))])
    mesh.qa_records = [["x" * 40, "1", "2026/12/02", "08:00:00"]]
    writer(tmp_path / "q.e", mesh)
    assert py_exodus.read(tmp_path / "q.e").qa_records[0][0] == "x" * 32
    mesh.qa_records = [["only", "three", "fields"]]
    with pytest.raises((ValueError, meshioplusplus.WriteError), match="four strings"):
        writer(tmp_path / "bad.e", mesh)


# --- number maps as the global ids of doc/ghosts.md ---------------------------


def _numbered_mesh():
    points = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [2, 0, 0]]
    )
    mesh = meshioplusplus.Mesh(
        points,
        [("triangle", np.array([[0, 1, 2], [0, 2, 3]])), ("line", np.array([[1, 4]]))],
        point_data={
            "global:node_id": np.array([11, 12, 13, 14, 15], dtype=np.int64),
            "T": np.arange(5.0),
        },
        cell_data={
            "global:cell_id": [np.array([101, 102]), np.array([7])],
            "p": [np.array([1.0, 2.0]), np.array([3.0])],
        },
    )
    return mesh


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_number_maps_round_trip_as_global_ids(reader, writer, tmp_path):
    netCDF4 = pytest.importorskip("netCDF4")
    path = tmp_path / "numbered.e"
    writer(str(path), _numbered_mesh())
    with netCDF4.Dataset(str(path)) as nc:
        assert list(nc.variables["node_num_map"][:]) == [11, 12, 13, 14, 15]
        assert list(nc.variables["elem_num_map"][:]) == [101, 102, 7]
        # the ids are the maps, not nodal or element variables as well
        names = [
            b"".join(r).decode().rstrip("\x00") for r in nc.variables["name_nod_var"][:]
        ]
        assert names == ["T"]
    back = reader(str(path))
    assert list(back.point_data["global:node_id"]) == [11, 12, 13, 14, 15]
    assert [list(b) for b in back.cell_data["global:cell_id"]] == [[101, 102], [7]]
    np.testing.assert_allclose(back.point_data["T"], np.arange(5.0))


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_identity_number_maps_are_not_kept(reader, writer, tmp_path):
    pytest.importorskip("netCDF4")
    mesh = _numbered_mesh()
    mesh.point_data["global:node_id"] = np.arange(1, 6)
    mesh.cell_data["global:cell_id"] = [np.array([1, 2]), np.array([3])]
    path = tmp_path / "identity.e"
    writer(str(path), mesh)
    back = reader(str(path))
    assert "global:node_id" not in back.point_data
    assert "global:cell_id" not in back.cell_data


def _assembly_mesh():
    from meshioplusplus._regions import Region

    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1.0]])
    mesh = meshioplusplus.Mesh(
        pts, [("tetra", np.array([[0, 1, 2, 3]])), ("tetra", np.array([[1, 2, 3, 4]]))]
    )
    mesh.regions = [
        Region("fuel", "cell", np.array([0]), dim=3, tag=10),
        Region("clad", "cell", np.array([1]), dim=3, tag=20),
        Region("inlet", "point", np.array([0, 1]), tag=5),
    ]
    mesh.exodus_assemblies = [
        {"name": "core", "id": 100, "type": 1, "members": ["fuel", "clad"]},
        {"name": "top", "id": 200, "type": 16, "members": ["core"]},
        {"name": "bcs", "id": 300, "type": 2, "members": ["inlet"]},
    ]
    return mesh


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_assemblies_round_trip(tmp_path, reader, writer):
    import netCDF4

    mesh = _assembly_mesh()
    path = tmp_path / "a.e"
    writer(path, mesh)
    with netCDF4.Dataset(path) as nc:
        var = nc.variables["assembly_entity100"]
        assert var.getncattr("_type") == 1
        assert var.getncattr("_typename").rstrip("\0") == "element block"
        assert len(var[:]) == 2
    back = reader(path)
    assert back.exodus_assemblies == mesh.exodus_assemblies


@pytest.mark.parametrize("writer", _writers())
def test_an_assembly_member_the_mesh_lacks_is_dropped(tmp_path, writer, capfd):
    mesh = _assembly_mesh()
    mesh.exodus_assemblies[0]["members"].append("ghost")
    mesh.exodus_assemblies.append(
        {"name": "empty", "id": 400, "type": 3, "members": ["x"]}
    )
    writer(tmp_path / "a.e", mesh)
    back = py_exodus.read(tmp_path / "a.e")
    assert back.exodus_assemblies[0]["members"] == ["fuel", "clad"]
    assert "empty" not in [a["name"] for a in back.exodus_assemblies]
    assert "dropped" in capfd.readouterr().err


def _regions_of(mesh):
    return {(r.name, r.kind): np.asarray(r.entries).tolist() for r in mesh.regions}


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_assemblies_are_regions_named_by_their_path(tmp_path, reader, writer):
    # Roadmap 8.5: an assembly is the union of its members, under the assembly
    # that lists it.
    writer(tmp_path / "a.e", _assembly_mesh())
    back = reader(tmp_path / "a.e")
    regions = _regions_of(back)
    assert regions[("top/core", "cell")] == [0, 1]
    assert regions[("top", "cell")] == [0, 1]
    assert regions[("bcs", "point")] == [0, 1]
    # The blocks and sets keep their names.
    assert regions[("fuel", "cell")] == [0]
    assert regions[("inlet", "point")] == [0, 1]
    assert "meshio:tree" not in back.field_data


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_assembly_regions_go_back_as_assemblies(tmp_path, reader, writer):
    import netCDF4

    writer(tmp_path / "a.e", _assembly_mesh())
    first = reader(tmp_path / "a.e")
    writer(tmp_path / "b.e", first)
    with netCDF4.Dataset(tmp_path / "b.e") as nc:
        names = [
            b"".join(r).decode().rstrip("\x00") for r in nc.variables["ns_names"][:]
        ]
        assert names == ["inlet"]  # not "bcs": that is the assembly
        blocks = [
            b"".join(r).decode().rstrip("\x00") for r in nc.variables["eb_names"][:]
        ]
        assert blocks == ["fuel", "clad"]
    second = reader(tmp_path / "b.e")
    assert second.exodus_assemblies == first.exodus_assemblies
    assert _regions_of(second) == _regions_of(first)


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_a_single_block_assembly_does_not_rename_its_block(tmp_path, reader, writer):
    mesh = _assembly_mesh()
    mesh.exodus_assemblies = [
        {"name": "a_fuel_only", "id": 1, "type": 1, "members": ["fuel"]}
    ]
    writer(tmp_path / "a.e", mesh)
    first = reader(tmp_path / "a.e")
    assert _regions_of(first)[("a_fuel_only", "cell")] == [0]
    writer(tmp_path / "b.e", first)
    second = reader(tmp_path / "b.e")
    assert second.exodus_assemblies == mesh.exodus_assemblies
    assert ("fuel", "cell") in _regions_of(second)


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_a_mixed_assembly_is_an_empty_tree_node(tmp_path, reader, writer):
    mesh = _assembly_mesh()
    mesh.exodus_assemblies = [
        {"name": "core", "id": 1, "type": 1, "members": ["fuel", "clad"]},
        {"name": "bcs", "id": 2, "type": 2, "members": ["inlet"]},
        {"name": "solids", "id": 10, "type": 16, "members": ["core"]},
        {"name": "sets", "id": 20, "type": 16, "members": ["bcs"]},
        {"name": "everything", "id": 30, "type": 16, "members": ["core", "bcs"]},
    ]
    writer(tmp_path / "a.e", mesh)
    back = reader(tmp_path / "a.e")
    regions = _regions_of(back)
    # The first assembly listing a member is its parent.
    assert regions[("solids/core", "cell")] == [0, 1]
    assert regions[("sets/bcs", "point")] == [0, 1]
    assert ("everything", "cell") not in regions
    assert list(back.field_data["meshio:tree"]) == ["everything"]


_FROM_REGIONS = {
    # what the regions hold, by block -> the assemblies written
    "nested": (
        {
            "b0": [0],
            "b1": [1],
            "b2": [2],
            "top": [0, 1, 2],
            "top/core": [0, 1],
            "top/rest": [2],
        },
        [
            ("top", 16, ["core", "rest"]),
            ("core", 1, ["b0", "b1"]),
            ("rest", 1, ["b2"]),
        ],
    ),
    "flat": ({"b0": [0], "pair": [0, 1]}, [("pair", 1, ["b0", "Block 1"])]),
    "a parent that holds more": (
        {"top": [0, 1, 2], "top/core": [0, 1]},
        [
            ("top", 1, ["Block 0", "Block 1", "Block 2"]),
            ("top/core", 1, ["Block 0", "Block 1"]),
        ],
    ),
    "one leaf name twice": (
        {"a": [0, 1], "a/x": [0, 1], "b": [1, 2], "b/x": [1, 2]},
        [
            ("a", 1, ["Block 0", "Block 1"]),
            ("a/x", 1, ["Block 0", "Block 1"]),
            ("b", 1, ["Block 1", "Block 2"]),
            ("b/x", 1, ["Block 1", "Block 2"]),
        ],
    ),
    "a parent of the block names": (
        {"m": [0, 1], "m/p": [0], "m/q": [1]},
        [("m", 1, ["m/p", "m/q"])],
    ),
    "three levels": (
        {"a": [0, 1], "a/b": [0, 1], "a/b/c": [0, 1]},
        [("a", 16, ["b"]), ("b", 16, ["c"]), ("c", 1, ["Block 0", "Block 1"])],
    ),
    "nothing to say": ({"b0": [0], "b1": [1]}, []),
}


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
@pytest.mark.parametrize("case", _FROM_REGIONS)
def test_regions_of_whole_blocks_are_assemblies(tmp_path, reader, writer, case):
    # A mesh of another format has its hierarchy in its regions alone.
    held, assemblies = _FROM_REGIONS[case]
    hexes = meshioplusplus.box((6, 1, 1))
    data = np.asarray(hexes.cells[0].data)
    mesh = meshioplusplus.Mesh(
        hexes.points, [("hexahedron", data[k : k + 2]) for k in (0, 2, 4)]
    )
    mesh.regions = [
        meshioplusplus.Region(
            name, "cell", [c for b in blocks for c in (2 * b, 2 * b + 1)]
        )
        for name, blocks in held.items()
    ] + [meshioplusplus.Region("odd/part", "cell", [1, 2])]
    writer(tmp_path / "a.e", mesh)
    back = reader(tmp_path / "a.e")
    got = [(a["name"], a["type"], a["members"]) for a in back.exodus_assemblies]
    assert got == assemblies
    regions = {r.name: list(r.entries) for r in back.regions}
    for r in mesh.regions[:-1]:
        assert regions[r.name] == list(r.entries)
    assert "odd/part" not in regions  # part of a block: Exodus has no such group
    writer(tmp_path / "b.e", back)
    assert reader(tmp_path / "b.e").exodus_assemblies == back.exodus_assemblies


@pytest.mark.parametrize("writer", _writers())
@pytest.mark.parametrize("reader", _readers())
def test_a_nested_hierarchy_survives_vtpc(tmp_path, reader, writer):
    # roadmap 2.4.10.2
    from meshioplusplus.vtpc import _vtpc

    vtpc = _vtpc if reader is py_exodus.read else meshioplusplus.vtpc
    writer(tmp_path / "a.e", _assembly_mesh())
    first = reader(tmp_path / "a.e")
    vtpc.write(tmp_path / "a.vtpc", first)
    writer(tmp_path / "b.e", vtpc.read(tmp_path / "a.vtpc"))
    second = reader(tmp_path / "b.e")

    def cells(mesh):
        return {r.name: list(r.entries) for r in mesh.regions if r.kind == "cell"}

    assert cells(second) == cells(first)


def test_assembly_cycles_end():
    from meshioplusplus.exodus._exodus import _assembly_paths

    assemblies = [
        {"name": "a", "id": 1, "type": 16, "members": ["b"]},
        {"name": "b", "id": 2, "type": 16, "members": ["a"]},
    ]
    assert _assembly_paths(assemblies) == ["b/a", "a/b"]


def test_assembly_regions_engines_agree(tmp_path):
    pytest.importorskip("netCDF4")
    mesh = _assembly_mesh()
    mesh.exodus_assemblies.append(
        {"name": "everything", "id": 30, "type": 16, "members": ["core", "bcs"]}
    )
    py_exodus.write(tmp_path / "a.e", mesh)
    core = meshioplusplus.read(tmp_path / "a.e", file_format="exodus")
    python = py_exodus.read(tmp_path / "a.e")
    assert _regions_of(core) == _regions_of(python)
    assert sorted(core.field_data) == sorted(python.field_data)
