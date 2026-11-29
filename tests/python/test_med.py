import copy
import pathlib
import tempfile

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus.med._med import numpy_to_med_type
from meshioplusplus.med._med41 import (
    FieldBitmaskWriter,
    _bit_set,
    _bit_test,
    decode_entity_mask,
    decode_geo_mask,
)

from . import helpers

h5py = pytest.importorskip("h5py")


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.line_mesh,
        helpers.tri_mesh_2d,
        helpers.tri_mesh,
        helpers.triangle6_mesh,
        helpers.quad_mesh,
        helpers.quad8_mesh,
        helpers.quad_tri_mesh,
        helpers.tet_mesh,
        helpers.tet10_mesh,
        helpers.hex_mesh,
        helpers.hex20_mesh,
        helpers.add_point_data(helpers.tri_mesh, 1),
        helpers.add_point_data(helpers.tri_mesh, 2),
        helpers.add_point_data(helpers.tri_mesh, 3),
        helpers.add_point_data(helpers.hex_mesh, 3),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (2,), np.float64)]),
        helpers.add_cell_data(helpers.tri_mesh, [("a", (3,), np.float64)]),
    ],
)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path, meshioplusplus.med.write, meshioplusplus.med.read, mesh, 1.0e-15
    )


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.med")
    # With additional, insignificant suffix:
    helpers.generic_io(tmp_path / "test.0.med")


def test_reference_file_with_mixed_cells(tmp_path):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"
    mesh = meshioplusplus.read(filename)

    # Points
    assert np.isclose(mesh.points.sum(), 16.53169892762988)

    # CellBlock
    ref_num_cells = {"pyramid": 18, "quad": 18, "line": 17, "tetra": 63, "triangle": 4}
    assert {
        cell_block.type: len(cell_block) for cell_block in mesh.cells
    } == ref_num_cells

    # Point tags
    assert mesh.point_data["point_tags"].sum() == 52
    ref_point_tags_info = {2: ["Side"], 3: ["Side", "Top"], 4: ["Top"]}
    assert mesh.point_tags == ref_point_tags_info

    # Cell tags
    ref_sum_cell_tags = {
        "pyramid": -116,
        "quad": -75,
        "line": -48,
        "tetra": -24,
        "triangle": -30,
    }
    assert {
        c.type: sum(d) for c, d in zip(mesh.cells, mesh.cell_data["cell_tags"])
    } == ref_sum_cell_tags
    ref_cell_tags_info = {
        -6: ["Top circle"],
        -7: ["Top", "Top and down"],
        -8: ["Top and down"],
        -9: ["A", "B"],
        -10: ["B"],
        -11: ["B", "C"],
        -12: ["C"],
    }
    assert mesh.cell_tags == ref_cell_tags_info

    helpers.write_read(
        tmp_path, meshioplusplus.med.write, meshioplusplus.med.read, mesh, 1.0e-15
    )


def test_reference_file_with_point_cell_data(tmp_path):
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "box.med"

    mesh = meshioplusplus.read(filename)

    # Points
    assert np.isclose(mesh.points.sum(), 12)

    # CellBlock
    assert {cell_block.type: len(cell_block) for cell_block in mesh.cells} == {
        "hexahedron": 1
    }

    # Point data
    data_u = mesh.point_data["resu____DEPL"]
    assert data_u.shape == (8, 3)
    assert np.isclose(data_u.sum(), 12)

    # Cell data
    # ELNO (1 data point for every node of each element)
    data_eps = mesh.cell_data["resu____EPSI_ELNO"][0]
    assert data_eps.shape == (1, 8, 6)  # (n_cells, n_nodes_per_element, n_components)
    data_eps_mean = np.mean(data_eps, axis=1)[0]
    eps_ref = np.array([1, 0, 0, 0.5, 0.5, 0])
    assert np.allclose(data_eps_mean, eps_ref)

    data_sig = mesh.cell_data["resu____SIEF_ELNO"][0]
    assert data_sig.shape == (1, 8, 6)  # (n_cells, n_nodes_per_element, n_components)
    data_sig_mean = np.mean(data_sig, axis=1)[0]
    sig_ref = np.array(
        [7328.44611253, 2645.87030114, 2034.06063679, 1202.6, 569.752, 0]
    )
    assert np.allclose(data_sig_mean, sig_ref)

    data_psi = mesh.cell_data["resu____ENEL_ELNO"][0]
    assert data_psi.shape == (1, 8, 1)  # (n_cells, n_nodes_per_element, n_components)

    # ELEM (1 data point for each element)
    data_psi_elem = mesh.cell_data["resu____ENEL_ELEM"][0]
    assert np.isclose(np.mean(data_psi, axis=1)[0, 0], data_psi_elem[0])

    helpers.write_read(
        tmp_path, meshioplusplus.med.write, meshioplusplus.med.read, mesh, 1.0e-15
    )


def test_read_med_without_fas(tmp_path):
    """Un fichier MED sans section FAS ne doit pas crasher."""
    filename = tmp_path / "no_fas.med"

    # Créer un MED minimal sans FAS avec h5py
    with h5py.File(filename, "w") as f:
        info = f.create_group("INFOS_GENERALES")
        info.attrs.create("MAJ", 3)
        info.attrs.create("MIN", 0)
        info.attrs.create("REL", 0)

        ens = f.create_group("ENS_MAA")
        maa = ens.create_group("mesh")
        maa.attrs.create("DIM", 2)
        maa.attrs.create("ESP", 2)
        maa.attrs.create("REP", 0)
        maa.attrs.create("UNT", np.bytes_(""))
        maa.attrs.create("UNI", np.bytes_(""))
        maa.attrs.create("SRT", 1)
        maa.attrs.create("NOM", np.bytes_(f"{'X':<16}{'Y':<16}"))
        maa.attrs.create("DES", np.bytes_("test"))
        maa.attrs.create("TYP", 0)

        step = maa.create_group("-0000000000000000001-0000000000000000001")
        step.attrs.create("CGT", 1)
        step.attrs.create("NDT", -1)
        step.attrs.create("NOR", -1)
        step.attrs.create("PDT", -1.0)

        # 3 points, 1 triangle - pas de FAS
        noe = step.create_group("NOE")
        noe.attrs.create("CGT", 1)
        noe.attrs.create("CGS", 1)
        noe.attrs.create("PFL", np.bytes_("MED_NO_PROFILE_INTERNAL"))
        pts = np.array([0.0, 0.0, 1.0, 0.0, 0.0, 1.0])  # 3 points × 2D, Fortran order
        coo = noe.create_dataset("COO", data=pts)
        coo.attrs.create("CGT", 1)
        coo.attrs.create("NBR", 3)

        mai = step.create_group("MAI")
        mai.attrs.create("CGT", 1)
        tr3 = mai.create_group("TR3")
        tr3.attrs.create("CGT", 1)
        tr3.attrs.create("CGS", 1)
        tr3.attrs.create("PFL", np.bytes_("MED_NO_PROFILE_INTERNAL"))
        nod = tr3.create_dataset("NOD", data=np.array([1, 2, 3]))  # 1-indexed
        nod.attrs.create("CGT", 1)
        nod.attrs.create("NBR", 1)

    # Doit lire sans crasher
    mesh = meshioplusplus.med.read(filename)
    assert len(mesh.points) == 3
    assert len(mesh.cells) == 1
    assert mesh.cells[0].type == "triangle"


def test_read_med_without_gro(tmp_path):
    """Une famille sans sous-groupe GRO ne doit pas crasher."""
    filename = tmp_path / "no_gro.med"

    # Écrire un mesh normal puis modifier le FAS
    mesh = helpers.tri_mesh
    meshioplusplus.med.write(filename, mesh)

    # Ajouter une famille SANS GRO dans le FAS
    with h5py.File(filename, "a") as f:
        fas_mesh = None
        if "FAS" in f:
            for key in f["FAS"]:
                fas_mesh = f["FAS"][key]
                break

        if fas_mesh is not None:
            if "ELEME" not in fas_mesh:
                fas_mesh.create_group("ELEME")
            eleme = fas_mesh["ELEME"]
            fam = eleme.create_group("FAM_NO_GRO")
            fam.attrs.create("NUM", -99)
            # Pas de GRO ici

    mesh_out = meshioplusplus.med.read(filename)
    assert len(mesh_out.points) > 0
    assert len(mesh_out.cells) > 0


def test_write_multi_blocks_same_type_with_cell_data(tmp_path):
    """Multiple blocks of the same type with cell_data must be merged."""
    from meshioplusplus._mesh import CellBlock

    points = np.array(
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [2.0, 0.0],
            [2.0, 1.0],
        ]
    )

    cells = [
        CellBlock("triangle", np.array([[0, 1, 2], [1, 3, 2]])),
        CellBlock("triangle", np.array([[1, 4, 5], [1, 5, 3]])),
    ]

    cell_data = {
        "cell_tags": [
            np.array([-1, -1]),
            np.array([-2, -2]),
        ]
    }

    mesh = meshioplusplus.Mesh(points, cells, cell_data=cell_data)
    filename = tmp_path / "multi_blocks.med"

    meshioplusplus.med.write(filename, mesh)

    # Re-read: triangles are merged into 1 block
    mesh_out = meshioplusplus.med.read(filename)
    total_tri = sum(len(c.data) for c in mesh_out.cells if c.type == "triangle")
    assert total_tri == 4

    # Cell tags must be merged in the correct order
    assert "cell_tags" in mesh_out.cell_data
    tags = np.concatenate(
        [
            t
            for c, t in zip(mesh_out.cells, mesh_out.cell_data["cell_tags"])
            if c.type == "triangle"
        ]
    )
    assert np.array_equal(tags, np.array([-1, -1, -2, -2]))


def test_python_writer_keeps_every_block_of_a_field_in_one_step(tmp_path):
    """One field over several blocks is one timestep, not one per block.

    The h5py writer (what a build without HDF5 uses) numbered the steps of a
    cell field by (block, step) entry, so each block's values opened a step of
    their own and read back as ``c[0] - 0`` .. ``c[k] - 0``, each on one block.
    """
    from meshioplusplus.med import _med

    mesh = meshioplusplus.Mesh(
        np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]]),
        [("triangle", [[0, 1, 2], [1, 3, 2]]), ("line", [[0, 1]])],
        cell_data={"c": [np.array([1.5, 2.5]), np.array([3.5])]},
    )
    path = tmp_path / "blocks.med"
    _med.write(path, mesh)
    back = _med.read(path)
    assert sorted(k for k in back.cell_data if k != "cell_tags") == ["c"]
    by_type = {b.type: d for b, d in zip(back.cells, back.cell_data["c"])}
    assert list(by_type["triangle"]) == [1.5, 2.5]
    assert list(by_type["line"]) == [3.5]


def test_read_med_partial_cell_data(tmp_path):
    """A field defined on only one cell type must not crash."""
    filename = tmp_path / "partial.med"

    from meshioplusplus._mesh import CellBlock

    points = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
    )

    cells = [
        CellBlock("triangle", np.array([[0, 1, 2]])),
        CellBlock("tetra", np.array([[0, 1, 2, 3]])),
    ]

    mesh = meshioplusplus.Mesh(points, cells)
    meshioplusplus.med.write(filename, mesh)

    # Add a CHA field only on tetra via h5py
    with h5py.File(filename, "a") as f:
        if "CHA" not in f:
            f.create_group("CHA")

        field = f["CHA"].create_group("test_field")
        field.attrs.create("MAI", np.bytes_("mesh"))
        field.attrs.create("TYP", 6)
        field.attrs.create("UNI", np.bytes_(""))
        field.attrs.create("UNT", np.bytes_(""))
        field.attrs.create("NCO", 1)
        field.attrs.create("NOM", np.bytes_(f"{'':<16}"))

        step = field.create_group("0000000000000000000100000000000000000001")
        step.attrs.create("NDT", 1)
        step.attrs.create("NOR", 1)
        step.attrs.create("PDT", 0.0)
        step.attrs.create("RDT", -1)
        step.attrs.create("ROR", -1)

        profile = "MED_NO_PROFILE_INTERNAL"
        typ = step.create_group("MAI.TE4")
        typ.attrs.create("GAU", np.bytes_(""))
        typ.attrs.create("PFL", np.bytes_(profile))
        pfl = typ.create_group(profile)
        pfl.attrs.create("NBR", 1)
        pfl.attrs.create("NGA", 1)
        pfl.attrs.create("GAU", np.bytes_(""))
        pfl.create_dataset("CO", data=np.array([42.0]))

    # Must read without TypeError: len() of unsized object
    mesh_out = meshioplusplus.med.read(filename)
    assert len(mesh_out.cells) >= 2

    # Field must exist on tetra, None on triangle
    assert "test_field" in mesh_out.cell_data
    field_data = mesh_out.cell_data["test_field"]
    tetra_idx = next(i for i, c in enumerate(mesh_out.cells) if c.type == "tetra")
    assert field_data[tetra_idx] is not None
    assert np.isclose(field_data[tetra_idx].flat[0], 42.0)


def test_read_metadata_reports_both_steps_of_a_multi_step_field(tmp_path):
    """roadmap §1 tier B1: read_med_metadata is a native path over ENS_MAA/MAI
    attributes and CHA/<field>/<step> PDTs, never a full read -- and unlike
    ``med.read`` it never throws on a multi-step field, since a metadata call
    declining to report the very thing it exists to report would defeat its
    purpose."""
    core = pytest.importorskip("meshioplusplus._core")
    if not getattr(core, "__has_hdf5__", False):
        pytest.skip(
            "core built without HDF5 -- read_med_metadata is C++-only, no Python fallback"
        )

    from meshioplusplus._mesh import CellBlock

    filename = tmp_path / "two_step.med"

    points = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    cells = [CellBlock("triangle", np.array([[0, 1, 2]]))]
    mesh = meshioplusplus.Mesh(points, cells)
    meshioplusplus.med.write(filename, mesh)

    def _write_step(field, ndt, pdt):
        step = field.create_group(f"{ndt:020d}{-1:020d}")
        step.attrs.create("NDT", ndt)
        step.attrs.create("NOR", -1)
        step.attrs.create("PDT", pdt)
        step.attrs.create("RDT", -1)
        step.attrs.create("ROR", -1)
        profile = "MED_NO_PROFILE_INTERNAL"
        noe = step.create_group("NOE")
        noe.attrs.create("GAU", np.bytes_(""))
        noe.attrs.create("PFL", np.bytes_(profile))
        pfl = noe.create_group(profile)
        pfl.attrs.create("NBR", 3)
        pfl.attrs.create("NGA", 1)
        pfl.attrs.create("GAU", np.bytes_(""))
        pfl.create_dataset("CO", data=np.array([0.0, 1.0, 2.0]))

    with h5py.File(filename, "a") as f:
        cha = f.require_group("CHA")
        field = cha.create_group("temperature")
        field.attrs.create("MAI", np.bytes_("mesh"))
        field.attrs.create("TYP", 6)
        field.attrs.create("UNI", np.bytes_(""))
        field.attrs.create("UNT", np.bytes_(""))
        field.attrs.create("NCO", 1)
        field.attrs.create("NOM", np.bytes_(f"{'':<16}"))
        _write_step(field, 1, 0.0)
        _write_step(field, 2, 2.5)

    meta = meshioplusplus.read_metadata(filename, "med")
    assert meta["fell_back_to_full_read"] is False
    assert meta["format"] == "med"
    assert meta["time_values"] == [0.0, 2.5]
    assert meta["num_points"] == 3
    assert "temperature" in meta["point_data_names"]


@pytest.mark.parametrize(
    "dtype, expected_med_type",
    [
        (np.float32, 4),  # MED_FLOAT32
        (np.float64, 6),  # MED_FLOAT64
        (np.int32, 24),  # MED_INT32
        (np.int64, 26),  # MED_INT64
    ],
)
def test_med_type_mapping(dtype, expected_med_type):
    """Check that numpy dtype maps to the correct MED type constant."""
    data = np.array([1, 2, 3], dtype=dtype)
    result = numpy_to_med_type[data.dtype]
    assert result == expected_med_type, (
        f"dtype={dtype.__name__}: " f"expected {expected_med_type}, got {result}"
    )


def test_med_type_mapping_unknown_dtype():
    """Unsupported dtype should raise KeyError."""
    data = np.array([1, 2, 3], dtype=np.complex128)
    with pytest.raises(KeyError):
        _ = numpy_to_med_type[data.dtype]


@pytest.mark.parametrize(
    "dtype, expected_med_type",
    [
        (np.float32, 4),  # MED_FLOAT32
        (np.float64, 6),  # MED_FLOAT64
        (np.int32, 24),  # MED_INT32
        (np.int64, 26),  # MED_INT64
    ],
)
def test_med_type_preserved_after_write_read(tmp_path, dtype, expected_med_type):
    """
    Check that TYP written in HDF5 matches the expected MED type
    after a meshio write.
    """
    filename = tmp_path / f"test_roundtrip_{dtype.__name__}.med"

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    for key in mesh.point_data:
        mesh.point_data[key] = mesh.point_data[key].astype(dtype)

    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "r") as f:
        if "CHA" in f:
            for field_name in f["CHA"]:
                written_type = f["CHA"][field_name].attrs.get("TYP")
                if written_type is not None:
                    assert written_type == expected_med_type, (
                        f"Field '{field_name}', dtype={dtype.__name__}: "
                        f"TYP={written_type}, expected={expected_med_type}"
                    )


@pytest.mark.parametrize(
    "med_version, expected",
    [
        ("4.1.0", (4, 1, 0)),
        ("4.0.0", (4, 0, 0)),
        ("3.0.0", (3, 0, 0)),
    ],
)
def test_med_version_written(tmp_path, med_version, expected):
    """Check that the specified MED version is written to the HDF5 file."""
    filename = tmp_path / f"test_v{med_version}.med"
    mesh = helpers.tri_mesh
    meshioplusplus.med.write(filename, mesh, med_version=med_version)

    with h5py.File(filename, "r") as f:
        info = f["INFOS_GENERALES"]
        assert int(info.attrs["MAJ"]) == expected[0]
        assert int(info.attrs["MIN"]) == expected[1]
        assert int(info.attrs["REL"]) == expected[2]


def test_med_version_default(tmp_path):
    """Default MED version should be 4.1.0."""
    filename = tmp_path / "test_default.med"
    mesh = helpers.tri_mesh
    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "r") as f:
        info = f["INFOS_GENERALES"]
        assert int(info.attrs["MAJ"]) == 4
        assert int(info.attrs["MIN"]) == 1
        assert int(info.attrs["REL"]) == 0


def test_bit_set():
    """_bit_set sets the correct bit position."""
    mask = np.uint32(0)
    mask = _bit_set(mask, 0)  # bit 0 -> 0b00001 = 1
    assert int(mask) == 1

    mask = _bit_set(mask, 1)  # bit 1 -> 0b00011 = 3
    assert int(mask) == 3

    mask = _bit_set(mask, 3)  # bit 3 -> 0b01011 = 11
    assert int(mask) == 11


def test_bit_test():
    """_bit_test detects whether a bit is set."""
    mask = np.uint32(0b00101)  # bits 0 and 2 set
    assert _bit_test(mask, 0) is True
    assert _bit_test(mask, 1) is False
    assert _bit_test(mask, 2) is True
    assert _bit_test(mask, 3) is False


def test_decode_entity_mask_empty():
    """A zero mask yields no entities."""
    result = decode_entity_mask(np.uint32(0))
    assert result == []


def test_decode_entity_mask_node():
    """Bit 3 = MED_NODE."""
    mask = np.uint32(0b001000)
    result = decode_entity_mask(mask)
    assert result == ["MED_NODE"]


def test_decode_entity_mask_cell():
    """Bit 0 = MED_CELL."""
    mask = np.uint32(0b000001)
    result = decode_entity_mask(mask)
    assert result == ["MED_CELL"]


def test_decode_entity_mask_multiple():
    """Bits 0 and 3 = MED_CELL + MED_NODE."""
    mask = np.uint32(0b001001)  # bits 0 and 3
    result = decode_entity_mask(mask)
    assert "MED_CELL" in result
    assert "MED_NODE" in result
    assert len(result) == 2


def test_decode_geo_mask_triangle():
    """MED_TRIA3 is at position 4 in MED_CELL."""
    # bit 4 -> 0b010000 = 16
    mask = np.uint32(1 << 4)
    result = decode_geo_mask("MED_CELL", mask)
    assert result == ["MED_TRIA3"]


def test_decode_geo_mask_empty():
    """A zero mask yields no geometry types."""
    result = decode_geo_mask("MED_CELL", np.uint32(0))
    assert result == []


def test_bitmask_writer_notify_node():
    """After notify on MED_NODE, the global entity mask must have bit 3 set."""
    writer = FieldBitmaskWriter()
    step = "0000000000000000000100000000000000000001"
    writer.notify("MED_NODE", "MED_NO_GEOTYPE", step)

    assert _bit_test(writer._g_entity, 3)


def test_bitmask_writer_notify_cell():
    """After notify on MED_CELL/MED_TRIA3, bit 0 (entity) and bit 4 (geo) must be set."""
    writer = FieldBitmaskWriter()
    step = "0000000000000000000100000000000000000001"
    writer.notify("MED_CELL", "MED_TRIA3", step)

    assert _bit_test(writer._g_entity, 0)
    # MED_TRIA3 is at index 4 in MED_CELL
    assert _bit_test(writer._g_geo["MED_CELL"], 4)


def test_bitmask_writer_notify_multiple_steps():
    """Multiple time steps must be tracked separately."""
    writer = FieldBitmaskWriter()
    step1 = "0000000000000000000100000000000000000001"
    step2 = "0000000000000000000200000000000000000002"

    writer.notify("MED_NODE", "MED_NO_GEOTYPE", step1)
    writer.notify("MED_CELL", "MED_TRIA3", step2)

    # step1: only MED_NODE (bit 3)
    assert _bit_test(writer._s_entity[step1], 3)
    assert not _bit_test(writer._s_entity[step1], 0)

    # step2: only MED_CELL (bit 0)
    assert _bit_test(writer._s_entity[step2], 0)
    assert not _bit_test(writer._s_entity[step2], 3)


def test_bitmask_writer_flush(tmp_path):
    """flush() must write LEN, LGN, LNA, LAA attributes to the HDF5 field group."""
    filename = tmp_path / "test_bitmask.med"
    writer = FieldBitmaskWriter()
    step = "0000000000000000000100000000000000000001"
    writer.notify("MED_NODE", "MED_NO_GEOTYPE", step)

    with h5py.File(filename, "w") as f:
        field_grp = f.create_group("test_field")
        field_grp.create_group(step)  # step group must exist
        writer.flush(field_grp)

    with h5py.File(filename, "r") as f:
        grp = f["test_field"]

        # LEN = global entity mask
        assert "LEN" in grp.attrs
        len_mask = np.uint32(int(grp.attrs["LEN"]))
        assert _bit_test(len_mask, 3)  # MED_NODE = bit 3

        # LNA = number of time steps where MED_NODE is present
        assert "LNA" in grp.attrs

        # LAA = number of time steps where all entity types are present
        assert "LAA" in grp.attrs
        assert int(grp.attrs["LAA"]) == 1


def test_bitmask_written_in_real_med_file(tmp_path):
    """After a full Python meshio write, bitmask attributes must exist in CHA
    fields.

    Calls the pure-Python writer directly rather than through
    ``meshioplusplus.med.write``, which would dispatch a plain single-array
    mesh like this one straight to the C++ path -- since v9.20.0 both engines
    write the bitmask, but exercising the Python engine's own
    ``FieldBitmaskWriter`` specifically is still the point of this test.
    """
    from meshioplusplus.med._med import write as _py_write

    filename = tmp_path / "test_bitmask_full.med"

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    _py_write(filename, mesh)

    with h5py.File(filename, "r") as f:
        assert "CHA" in f
        for field_name in f["CHA"]:
            field_grp = f["CHA"][field_name]

            assert (
                "LEN" in field_grp.attrs
            ), f"Field '{field_name}': LEN attribute missing"

            assert (
                "LAA" in field_grp.attrs
            ), f"Field '{field_name}': LAA attribute missing"

            # LEN mask must have MED_NODE (bit 3) set
            len_mask = np.uint32(int(field_grp.attrs["LEN"]))
            assert _bit_test(
                len_mask, 3
            ), f"Field '{field_name}': MED_NODE bit not set in LEN"


def test_polygonal_cells():
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "voronoi_hex.med"

    mesh = meshioplusplus.read(filename)

    # Points
    assert np.isclose(mesh.points.sum(), 3.869519702231004)

    # Number of points
    assert len(mesh.points) == 124

    # CellBlock: 60 polygons
    ref_num_cells = {"polygon": 60}
    assert {
        cell_block.type: len(cell_block) for cell_block in mesh.cells
    } == ref_num_cells

    # Polygons must have between 4 and 7 vertices
    for cell_block in mesh.cells:
        if cell_block.type == "polygon":
            sizes = [len(cell) for cell in cell_block.data]
            assert min(sizes) == 4
            assert max(sizes) == 7

    # Point data and cell data must be present
    assert "point_tags" in mesh.point_data
    assert "cell_tags" in mesh.cell_data


def test_polygonal_cells_write_read(tmp_path):
    """Round-trip: read polygon mesh, write it, read it back."""
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "voronoi_hex.med"

    mesh = meshioplusplus.read(filename)
    out = tmp_path / "polygons_roundtrip.med"
    meshioplusplus.med.write(out, mesh)

    mesh2 = meshioplusplus.med.read(out)
    assert len(mesh2.points) == len(mesh.points)
    assert np.allclose(mesh2.points, mesh.points)

    # Same number of polygon cells
    orig_count = sum(len(c) for c in mesh.cells if c.type == "polygon")
    read_count = sum(len(c) for c in mesh2.cells if c.type == "polygon")
    assert orig_count == read_count

    # Same polygon sizes
    for cb1, cb2 in zip(mesh.cells, mesh2.cells):
        if cb1.type == "polygon":
            sizes1 = [len(c) for c in cb1.data]
            sizes2 = [len(c) for c in cb2.data]
            assert sizes1 == sizes2


def test_family_group_names_round_trip(tmp_path):
    """Family group names must survive a write/read round-trip."""
    filename = tmp_path / "fam_round_trip.med"
    mesh = helpers.tri_mesh
    mesh.point_tags = {-1: ["alpha", "beta"], -2: ["gamma"]}
    meshioplusplus.med.write(filename, mesh)

    mesh_out = meshioplusplus.med.read(filename)
    assert mesh_out.point_tags == {-1: ["alpha", "beta"], -2: ["gamma"]}


def test_family_with_no_groups_omits_GRO(tmp_path):
    """A family with an empty group list must NOT create a GRO subgroup."""
    filename = tmp_path / "fam_empty.med"
    mesh = helpers.tri_mesh
    mesh.point_tags = {-42: []}
    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "r") as f:
        family = f["FAS/mesh/NOEUD/FAM_-42_"]
        assert "GRO" not in family
        assert int(family.attrs["NUM"]) == -42


def test_nom_dataset_dtype_is_array_i1_80(tmp_path):
    """
    The GRO/NOM dataset must have the dtype H5T_ARRAY{[80] char},
    i.e. np.dtype(('i1', (80,))).
    """
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"
    filename_out = tmp_path / "input_code_aster.med"

    mesh_out = meshioplusplus.med.read(filename)
    meshioplusplus.med.write(filename_out, mesh_out)

    with h5py.File(filename_out, "r") as f:
        mesh_name = list(f["ENS_MAA"].keys())[0]
        fas = f["FAS"][mesh_name]
        for section in ("NOEUD", "ELEME"):
            if section not in fas:
                continue
            for gname, grp in fas[section].items():
                if "GRO" not in grp:
                    continue
                nom_ds = grp["GRO"]["NOM"]
                assert nom_ds.dtype == np.dtype(("i1", (80,))), (
                    f"FAS/{section}/{gname}/GRO/NOM : "
                    f"expected dtype ('i1', (80,)), got {nom_ds.dtype}"
                )


def test_nom_dataset_padded_with_spaces(tmp_path):
    """
    The padding of GRO/NOM must be spaces (0x20),
    not zeros (0x00).
    """
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"
    filename_out = tmp_path / "input_code_aster.med"

    mesh_out = meshioplusplus.med.read(filename)
    meshioplusplus.med.write(filename_out, mesh_out)

    with h5py.File(filename_out, "r") as f:
        mesh_name = list(f["ENS_MAA"].keys())[0]
        fas = f["FAS"][mesh_name]
        for section in ("NOEUD", "ELEME"):
            if section not in fas:
                continue
            for gname, grp in fas[section].items():
                if "GRO" not in grp:
                    continue
                nom_data = grp["GRO"]["NOM"][()]
                for row in nom_data:
                    row_bytes = bytes(row)
                    name_str = row_bytes.decode("latin-1").rstrip()
                    end_idx = len(name_str)
                    padding = row_bytes[end_idx:]
                    assert all(b == ord(" ") for b in padding), (
                        f"FAS/{section}/{gname}/GRO/NOM : "
                        f"padding must be spaces (0x20), "
                        f"found {[hex(b) for b in padding[:5]]}"
                    )


def test_empty_family_has_no_gro(tmp_path):
    """
    A family without group names must NOT have
    a GRO subgroup according to the MED spec.
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    points = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    cells = [CellBlock("triangle", np.array([[0, 1, 2]]))]
    mesh = Mesh(
        points,
        cells,
        point_data={"point_tags": np.array([0, 0, 0])},
    )
    mesh.point_tags = {-1: []}  # family with no names
    mesh.cell_tags = {}

    filename = tmp_path / "empty_family.med"
    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "r") as f:
        mesh_name = list(f["ENS_MAA"].keys())[0]
        fas = f["FAS"][mesh_name]
        if "NOEUD" in fas:
            for gname, grp in fas["NOEUD"].items():
                if grp.attrs.get("NUM", 0) == -1:
                    assert "GRO" not in grp, (
                        f"Family '{gname}' without names must not "
                        f"have a GRO subgroup"
                    )


def test_family_name_too_long_raises_write_error(tmp_path):
    """
    A family name > 80 bytes must raise a WriteError.
    """
    from meshioplusplus._exceptions import WriteError
    from meshioplusplus._mesh import CellBlock, Mesh

    points = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    cells = [CellBlock("triangle", np.array([[0, 1, 2]]))]
    mesh = Mesh(
        points,
        cells,
        point_data={"point_tags": np.array([-1, -1, -1])},
    )
    mesh.point_tags = {-1: ["A" * 81]}  # 81 characters > 80
    mesh.cell_tags = {}

    filename = tmp_path / "toolong.med"
    with pytest.raises(WriteError, match="too long"):
        meshioplusplus.med.write(filename, mesh)


def test_metadata_defaults_roundtrip(tmp_path):
    """A bare mesh (no metadata set) must come back with the documented
    defaults. This single test covers every default/empty branch of write():
    `getattr(..., "mesh")`, the `numpy_void_str` fallback for empty units, and
    the default description string. Those branches are otherwise executed but
    never asserted, so a broken default would go unnoticed.
    """
    filename = tmp_path / "defaults.med"
    meshioplusplus.med.write(filename, helpers.tri_mesh)  # not mutated -> no deepcopy

    out = meshioplusplus.med.read(filename)

    assert out.mesh_name == "mesh"
    assert out.description == "Mesh created with meshio++"
    assert out.unit_time == ""
    assert out.unit_coords == ""


@pytest.mark.parametrize(
    "attr, med_key, value",
    [
        ("description", "DES", "My simulation mesh"),
        ("unit_time", "UNT", "s"),
        ("unit_coords", "UNI", "m"),
    ],
)
def test_metadata_custom_roundtrip(tmp_path, attr, med_key, value):
    """A custom value set on the Mesh object must survive the full loop:
    write (write-side getattr picks it up) -> read (read-side reads it back)
    -> write again (the value read from disk is re-written). The final HDF5
    check proves write() did not silently fall back to its default.
    """
    f1 = tmp_path / "custom_a.med"
    f2 = tmp_path / "custom_b.med"

    mesh = copy.deepcopy(helpers.tri_mesh)
    setattr(mesh, attr, value)
    meshioplusplus.med.write(f1, mesh)

    # Read side: the attribute is reconstructed on the Mesh object.
    out = meshioplusplus.med.read(f1)
    assert getattr(out, attr) == value

    # Write side: the value must be written back, not overwritten by a default.
    meshioplusplus.med.write(f2, out)
    with h5py.File(f2, "r") as f:
        name = next(iter(f["ENS_MAA"]))
        stored = f["ENS_MAA"][name].attrs[med_key].decode().rstrip("\x00")
        assert stored == value


def test_mesh_name_roundtrip(tmp_path):
    """The mesh name is stored as the ENS_MAA group key (not as an attribute),
    so it has its own code path and gets its own test. Setting `mesh_name` and
    letting write() build the file keeps ENS_MAA/<name> and FAS/<name>
    consistent -- unlike a manual HDF5 group rename, which would leave a
    dangling FAS group.
    """
    f1 = tmp_path / "name_a.med"
    f2 = tmp_path / "name_b.med"

    mesh = copy.deepcopy(helpers.tri_mesh)
    mesh.mesh_name = "my_custom_mesh"
    meshioplusplus.med.write(f1, mesh)

    out = meshioplusplus.med.read(f1)
    assert out.mesh_name == "my_custom_mesh"

    # The custom name must be preserved on the next write, and the default
    # name "mesh" must not reappear.
    meshioplusplus.med.write(f2, out)
    with h5py.File(f2, "r") as f:
        assert "my_custom_mesh" in f["ENS_MAA"]
        assert "mesh" not in f["ENS_MAA"]


def test_read_strips_surrounding_whitespace(tmp_path):
    """MED files written by other tools (e.g. Salome) may pad fixed-width
    string fields. This justifies the `.strip()` cleanup in read(). We inject
    leading/trailing spaces directly into the HDF5 attribute (spaces survive
    the storage round-trip, unlike trailing NULs which both numpy and h5py
    drop) and check that read() returns the trimmed value.
    """
    filename = tmp_path / "padded.med"
    meshioplusplus.med.write(filename, helpers.tri_mesh)

    with h5py.File(filename, "a") as f:
        name = next(iter(f["ENS_MAA"]))
        f["ENS_MAA"][name].attrs["DES"] = np.bytes_("   Salome mesh   ")

    out = meshioplusplus.med.read(filename)
    assert out.description == "Salome mesh"


def test_point_tag_groups_attribute_exists_after_read():
    """
    After reading, the Mesh must have the point_tag_groups attribute.
    """
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"
    mesh_out = meshioplusplus.med.read(filename)
    assert hasattr(
        mesh_out, "point_tag_groups"
    ), "The Mesh must have the point_tag_groups attribute"
    assert isinstance(
        mesh_out.point_tag_groups, dict
    ), "point_tag_groups must be a dict"


def test_cell_tag_groups_attribute_exists_after_read():
    """
    After reading, the Mesh must have the cell_tag_groups attribute.
    """
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"
    mesh_out = meshioplusplus.med.read(filename)
    assert hasattr(
        mesh_out, "cell_tag_groups"
    ), "The Mesh must have the cell_tag_groups attribute"
    assert isinstance(mesh_out.cell_tag_groups, dict), "cell_tag_groups must be a dict"


def test_parse_med_field_name_single():
    """
    _parse_med_field_name sur un nom sans pattern
    doit retourner (name, None, None).
    """
    from meshioplusplus.med._med import _parse_med_field_name

    base, idx, pdt = _parse_med_field_name("Temperature")
    assert base == "Temperature"
    assert idx is None
    assert pdt is None


def test_parse_med_field_name_multi():
    """
    _parse_med_field_name doit décomposer 'Temperature[2] - 1.5'
    en ('Temperature', 2, 1.5).
    """
    from meshioplusplus.med._med import _parse_med_field_name

    base, idx, pdt = _parse_med_field_name("Temperature[2] - 1.5")
    assert base == "Temperature"
    assert idx == 2
    assert pdt == pytest.approx(1.5)


def test_multi_timestep_grouped_under_single_hdf5_field(tmp_path):
    """
    Plusieurs timesteps d'un même champ doivent être écrits
    sous un seul groupe HDF5 dans CHA, pas comme des champs séparés.
    Sans PR16, chaque 'Temperature[i] - t' créait un groupe séparé.
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    points = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ]
    )
    cells = [CellBlock("triangle", np.array([[0, 1, 2], [1, 3, 2]]))]
    mesh = Mesh(
        points,
        cells,
        point_data={
            "Temperature[0] - 0.0": np.array([1.0, 2.0, 3.0, 4.0]),
            "Temperature[1] - 1.0": np.array([5.0, 6.0, 7.0, 8.0]),
        },
    )
    filename = tmp_path / "multi_ts.med"
    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "r") as f:
        assert "CHA" in f, "Le groupe CHA doit exister"
        cha_keys = list(f["CHA"].keys())

        assert (
            "Temperature" in cha_keys
        ), "Les timesteps doivent être regroupés sous 'Temperature'"
        assert (
            "Temperature[0] - 0.0" not in cha_keys
        ), "Le nom avec [0] ne doit pas être un champ séparé"
        assert (
            "Temperature[1] - 1.0" not in cha_keys
        ), "Le nom avec [1] ne doit pas être un champ séparé"
        assert (
            len(f["CHA"]["Temperature"].keys()) == 2
        ), "Il doit y avoir exactement 2 sous-groupes de timestep"


def test_no_cha_group_when_no_fields(tmp_path):
    """
    Sans champs, le groupe CHA ne doit pas être créé.
    Sans PR16, CHA était toujours créé même vide.
    """
    mesh = helpers.tri_mesh
    filename = tmp_path / "no_fields.med"
    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "r") as f:
        assert (
            "CHA" not in f
        ), "Le groupe CHA ne doit pas exister quand il n'y a pas de champs"


def test_multi_timestep_roundtrip_box(tmp_path):
    """
    Un fichier MED avec plusieurs timesteps doit survivre
    à un cycle read→write avec les bonnes valeurs.
    On utilise box.med qui contient déjà des champs.
    """
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "box.med"
    filename_out = tmp_path / "box_roundtrip.med"

    mesh_out = meshioplusplus.med.read(filename)
    meshioplusplus.med.write(filename_out, mesh_out)

    mesh_rt = meshioplusplus.med.read(filename_out)

    for key in mesh_out.point_data:
        if key == "point_tags":
            continue
        assert (
            key in mesh_rt.point_data
        ), f"Le champ nodal '{key}' doit être présent après round-trip"
        assert np.allclose(
            mesh_out.point_data[key],
            mesh_rt.point_data[key],
            equal_nan=True,
        ), f"Les valeurs du champ '{key}' doivent être identiques après round-trip"


def test_field_units_preserved_after_read(tmp_path):
    """
    Field units (UNI, UNT) must be read and stored in
    field_data['med:field_units'].
    Without PR14, these were ignored on read.
    """
    filename = tmp_path / "field_units.med"

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "a") as f:
        for field_name in f["CHA"]:
            f["CHA"][field_name].attrs["UNI"] = np.bytes_("Pa")
            f["CHA"][field_name].attrs["UNT"] = np.bytes_("s")

    mesh_out = meshioplusplus.med.read(filename)

    assert (
        "med:field_units" in mesh_out.field_data
    ), "field_data must contain 'med:field_units' after read"
    for field_name, (uni, unt) in mesh_out.field_data["med:field_units"].items():
        assert uni == np.bytes_(
            "Pa"
        ), f"UNI of field '{field_name}': expected b'Pa', got {uni}"
        assert unt == np.bytes_(
            "s"
        ), f"UNT of field '{field_name}': expected b's', got {unt}"


def test_field_units_roundtrip(tmp_path):
    """
    Field units must survive a read->write cycle.
    Without PR14, write() always overwrote units with empty strings.
    """
    filename1 = tmp_path / "field_units_orig.med"
    filename2 = tmp_path / "field_units_rt.med"

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    meshioplusplus.med.write(filename1, mesh)

    with h5py.File(filename1, "a") as f:
        for field_name in f["CHA"]:
            f["CHA"][field_name].attrs["UNI"] = np.bytes_("MPa")
            f["CHA"][field_name].attrs["UNT"] = np.bytes_("s")

    mesh_out = meshioplusplus.med.read(filename1)
    meshioplusplus.med.write(filename2, mesh_out)

    with h5py.File(filename2, "r") as f:
        for field_name in f["CHA"]:
            assert f["CHA"][field_name].attrs["UNI"] == np.bytes_(
                "MPa"
            ), f"UNI of field '{field_name}' must be preserved after round-trip"
            assert f["CHA"][field_name].attrs["UNT"] == np.bytes_(
                "s"
            ), f"UNT of field '{field_name}' must be preserved after round-trip"


def test_step_metadata_preserved_after_read(tmp_path):
    """
    Timestep metadata NDT, NOR, PDT must be read and stored in
    field_data['med:step_meta'].
    Without PR14, these were ignored on read.
    """
    filename = tmp_path / "step_meta.med"

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    meshioplusplus.med.write(filename, mesh)

    with h5py.File(filename, "a") as f:
        for field_name in f["CHA"]:
            ts_name = list(f["CHA"][field_name].keys())[0]
            f["CHA"][field_name][ts_name].attrs["NDT"] = 7
            f["CHA"][field_name][ts_name].attrs["NOR"] = 3
            f["CHA"][field_name][ts_name].attrs["PDT"] = 2.5

    mesh_out = meshioplusplus.med.read(filename)

    assert (
        "med:step_meta" in mesh_out.field_data
    ), "field_data must contain 'med:step_meta' after read"
    for field_name, meta_list in mesh_out.field_data["med:step_meta"].items():
        assert len(meta_list) >= 1
        meta = meta_list[0]
        assert meta["ndt"] == 7, f"NDT expected 7, got {meta['ndt']}"
        assert meta["nor"] == 3, f"NOR expected 3, got {meta['nor']}"
        assert meta["pdt"] == pytest.approx(2.5), f"PDT expected 2.5, got {meta['pdt']}"


def test_step_metadata_roundtrip(tmp_path):
    """
    NDT, NOR, PDT must survive a read->write cycle.
    Without PR14, write() always overwrote them with 1/1/0.0.
    """
    filename1 = tmp_path / "step_meta_orig.med"
    filename2 = tmp_path / "step_meta_rt.med"

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    meshioplusplus.med.write(filename1, mesh)

    with h5py.File(filename1, "a") as f:
        for field_name in f["CHA"]:
            ts_name = list(f["CHA"][field_name].keys())[0]
            f["CHA"][field_name][ts_name].attrs["NDT"] = 10
            f["CHA"][field_name][ts_name].attrs["NOR"] = 5
            f["CHA"][field_name][ts_name].attrs["PDT"] = 3.14

    mesh_out = meshioplusplus.med.read(filename1)
    meshioplusplus.med.write(filename2, mesh_out)

    with h5py.File(filename2, "r") as f:
        for field_name in f["CHA"]:
            ts_name = list(f["CHA"][field_name].keys())[0]
            ts = f["CHA"][field_name][ts_name]
            assert ts.attrs["NDT"] == 10, "NDT must be preserved after round-trip"
            assert ts.attrs["NOR"] == 5, "NOR must be preserved after round-trip"
            assert ts.attrs["PDT"] == pytest.approx(
                3.14
            ), "PDT must be preserved after round-trip"


def test_metadata_latin1_roundtrip(tmp_path):
    """Non-ASCII Latin-1 metadata (µm, °C, French accents) must round-trip.
    MED stores strings as 8-bit char arrays, so Latin-1 is the supported
    encoding. Plain ASCII and Latin-1 supplements must both be preserved
    without UnicodeEncodeError on write.
    """
    filename = tmp_path / "latin1.med"
    mesh = copy.deepcopy(helpers.tri_mesh)
    mesh.unit_coords = "µm"
    mesh.unit_time = "µs"
    mesh.description = "Maillage généré par Salome"

    meshioplusplus.med.write(filename, mesh)
    out = meshioplusplus.med.read(filename)

    assert out.unit_coords == "µm"
    assert out.unit_time == "µs"
    assert out.description == "Maillage généré par Salome"


def test_med_multi_write_read_two_meshes(tmp_path):
    """
    write_med_multi must write two meshes and read_med_multi must
    return them with the correct number of points and cells.
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    mesh1 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
    )
    mesh2 = Mesh(
        np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.0],
            ]
        ),
        [CellBlock("triangle", np.array([[0, 1, 2], [1, 3, 2]]))],
    )

    filename = tmp_path / "two_meshes.med"
    meshioplusplus.med.write_med_multi(
        filename, [mesh1, mesh2], mesh_names=["mesh_a", "mesh_b"]
    )

    meshes, names = meshioplusplus.med.read_med_multi(filename)

    assert names == ["mesh_a", "mesh_b"], f"Mesh names must be preserved, got {names}"
    assert len(meshes[0].points) == 3, "mesh_a must have 3 points"
    assert len(meshes[1].points) == 4, "mesh_b must have 4 points"
    assert len(meshes[0].cells[0].data) == 1, "mesh_a must have 1 triangle"
    assert len(meshes[1].cells[0].data) == 2, "mesh_b must have 2 triangles"


def test_med_multi_default_mesh_names(tmp_path):
    """
    Without explicit mesh_names, meshes must be named mesh_0, mesh_1, etc.
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    mesh1 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
    )
    mesh2 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
    )

    filename = tmp_path / "default_names.med"
    meshioplusplus.med.write_med_multi(filename, [mesh1, mesh2])

    meshes, names = meshioplusplus.med.read_med_multi(filename)
    assert "mesh_0" in names, f"Default name 'mesh_0' expected, got {names}"
    assert "mesh_1" in names, f"Default name 'mesh_1' expected, got {names}"


def test_med_multi_field_collision_disambiguated(tmp_path):
    """
    When two meshes have a field with the same name, the HDF5 group
    must be disambiguated with @<mesh_name> suffix.
    On read-back, the field name must be the original (without @).
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    mesh1 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
        point_data={"pressure": np.array([1.0, 2.0, 3.0])},
    )
    mesh2 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
        point_data={"pressure": np.array([4.0, 5.0, 6.0])},
    )

    filename = tmp_path / "collision.med"
    meshioplusplus.med.write_med_multi(
        filename, [mesh1, mesh2], mesh_names=["m1", "m2"]
    )

    # HDF5 must use @suffix for collision
    with h5py.File(filename, "r") as f:
        cha_keys = list(f["CHA"].keys())
        assert (
            "pressure" in cha_keys or "pressure@m1" in cha_keys
        ), f"Expected 'pressure' or 'pressure@m1' in CHA, got {cha_keys}"
        assert (
            "pressure@m2" in cha_keys
        ), f"Expected 'pressure@m2' in CHA, got {cha_keys}"

    # Read-back must restore original field name without @
    meshes, names = meshioplusplus.med.read_med_multi(filename)
    assert (
        "pressure" in meshes[0].point_data
    ), "Field 'pressure' must be restored without @ suffix on read"
    assert (
        "pressure" in meshes[1].point_data
    ), "Field 'pressure' must be restored without @ suffix on read"
    assert not any(
        "@" in k for k in meshes[0].point_data
    ), "No @ suffix must appear in point_data keys after read"
    assert not any(
        "@" in k for k in meshes[1].point_data
    ), "No @ suffix must appear in point_data keys after read"


def test_med_multi_reference_multiblock_field_shares_one_step(tmp_path):
    """Every block of one field step lands in the same step group.

    Regression (Windows, HDF5-less builds): the reference multi-writer used
    to open one step per block, which the reader expanded with None for the
    absent blocks -- writing the result to VTU then crashed on None.astype.
    Uses the reference path directly so it also runs where the native core
    would otherwise hide it.
    """
    from meshioplusplus._mesh import CellBlock, Mesh
    from meshioplusplus.med._medmulti import read_med_multi as reference_read
    from meshioplusplus.med._medmulti import write_med_multi as reference_write

    mesh = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        [
            CellBlock("triangle", np.array([[0, 1, 2]])),
            CellBlock("tetra", np.array([[0, 1, 2, 3]])),
        ],
        cell_data={"c": [np.array([1.0]), np.array([2.0])]},
    )
    path = tmp_path / "multiblock.med"
    reference_write(path, [mesh, mesh], ["a", "b"])
    with h5py.File(path, "r") as f:
        steps = list(f["CHA"]["c@a"].keys())
        assert len(steps) == 1, f"one field step must stay one group, got {steps}"
        supports = sorted(f["CHA"]["c@a"][steps[0]].keys())
        assert supports == ["MAI.TE4", "MAI.TR3"], supports
    meshes, names = reference_read(path)
    assert names == ["a", "b"]
    for back in meshes:
        assert all(
            block is not None for block in back.cell_data["c"]
        ), "every block of the step must carry data, never None"
        np.testing.assert_array_equal(np.concatenate(back.cell_data["c"]), [1.0, 2.0])


def test_med_multi_no_field_collision(tmp_path):
    """
    When two meshes have different field names, no @ suffix must be used.
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    mesh1 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
        point_data={"temperature": np.array([1.0, 2.0, 3.0])},
    )
    mesh2 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
        point_data={"pressure": np.array([4.0, 5.0, 6.0])},
    )

    filename = tmp_path / "no_collision.med"
    meshioplusplus.med.write_med_multi(
        filename, [mesh1, mesh2], mesh_names=["m1", "m2"]
    )

    with h5py.File(filename, "r") as f:
        cha_keys = list(f["CHA"].keys())
        assert (
            "temperature" in cha_keys
        ), "Field 'temperature' must not be renamed when no collision"
        assert (
            "pressure" in cha_keys
        ), "Field 'pressure' must not be renamed when no collision"
        assert not any(
            "@" in k for k in cha_keys
        ), f"No @ suffix expected when no collision, got {cha_keys}"


def test_med_multi_points_preserved(tmp_path):
    """
    Point coordinates must be exactly preserved after a write/read round-trip.
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    pts1 = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    pts2 = np.array([[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [2.0, 1.0, 0.0]])

    mesh1 = Mesh(pts1, [CellBlock("triangle", np.array([[0, 1, 2]]))])
    mesh2 = Mesh(pts2, [CellBlock("triangle", np.array([[0, 1, 2]]))])

    filename = tmp_path / "points.med"
    meshioplusplus.med.write_med_multi(
        filename, [mesh1, mesh2], mesh_names=["m1", "m2"]
    )

    meshes, _ = meshioplusplus.med.read_med_multi(filename)
    assert np.allclose(
        meshes[0].points, pts1
    ), "Points of mesh1 must be preserved after round-trip"
    assert np.allclose(
        meshes[1].points, pts2
    ), "Points of mesh2 must be preserved after round-trip"


def test_med_multi_hdf5_structure(tmp_path):
    """
    The HDF5 file must contain ENS_MAA with all mesh names
    and FAS with one group per mesh.
    """
    from meshioplusplus._mesh import CellBlock, Mesh

    mesh1 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
    )
    mesh2 = Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [CellBlock("triangle", np.array([[0, 1, 2]]))],
    )

    filename = tmp_path / "structure.med"
    meshioplusplus.med.write_med_multi(
        filename, [mesh1, mesh2], mesh_names=["alpha", "beta"]
    )

    with h5py.File(filename, "r") as f:
        assert "ENS_MAA" in f, "ENS_MAA must exist"
        assert "alpha" in f["ENS_MAA"], "alpha must be in ENS_MAA"
        assert "beta" in f["ENS_MAA"], "beta must be in ENS_MAA"
        assert "FAS" in f, "FAS must exist"
        assert "alpha" in f["FAS"], "alpha must be in FAS"
        assert "beta" in f["FAS"], "beta must be in FAS"
        assert "INFOS_GENERALES" in f, "INFOS_GENERALES must exist"


# Reference cells in meshio (VTK) ordering + the MED (MEDCoupling INTERP_KERNEL
# CellModel.cxx) face definitions for each 3D type.
_MED_ORIENT_REF = {
    "tetra": (
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float),
        [[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]],
    ),
    "pyramid": (
        np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, 1]], float),
        [[0, 1, 2, 3], [0, 4, 1], [1, 4, 2], [2, 4, 3], [3, 4, 0]],
    ),
    "wedge": (
        np.array(
            [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1]], float
        ),
        [[0, 1, 2], [3, 5, 4], [0, 3, 4, 1], [1, 4, 5, 2], [2, 5, 3, 0]],
    ),
    "hexahedron": (
        np.array(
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
            float,
        ),
        [
            [0, 1, 2, 3],
            [4, 7, 6, 5],
            [0, 4, 5, 1],
            [1, 5, 6, 2],
            [2, 6, 7, 3],
            [3, 7, 4, 0],
        ],
    ),
}


def _all_med_faces_outward(pts, perm, med_faces):
    """True iff, after applying ``perm``, every MED-defined face points outward."""
    h = pts[perm]
    centroid = h.mean(axis=0)
    for f in med_faces:
        fp = h[f]
        normal = np.cross(fp[1] - fp[0], fp[2] - fp[0])
        if np.dot(normal, fp.mean(axis=0) - centroid) <= 0:
            return False
    return True


def test_med_node_perm_matches_medcoupling_faces():
    """The meshio<->MED 3D node permutations must produce valid MED cells: after
    permutation, every face defined by MEDCoupling's INTERP_KERNEL cell model
    (CellModel.cxx) must point outward. Pins the ordering to the authoritative
    MED source, independent of any reference .med file."""
    from meshioplusplus.med._med import _med_node_perm

    for cell_type, (pts, med_faces) in _MED_ORIENT_REF.items():
        assert _all_med_faces_outward(
            pts, _med_node_perm[cell_type], med_faces
        ), f"{cell_type}: MED faces not all outward after permutation"


def test_identity_perm_is_not_med_orientation():
    """Negative control: the identity permutation must NOT yield valid MED cells.
    Guards against a future change silently dropping a permutation to
    [0, 1, 2, ...] (meshio order), which would still be wrong for MED."""
    for cell_type, (pts, med_faces) in _MED_ORIENT_REF.items():
        identity = list(range(len(pts)))
        assert not _all_med_faces_outward(pts, identity, med_faces), (
            f"{cell_type}: identity permutation unexpectedly passed the MED "
            "outward-face check (the check is not discriminating)"
        )


# --- roadmap §1 "MED quadratic 3-D node ordering is not converted" ---
#
# meshio's own edge order per type (_convert_cells.py's _ELEVATE), giving
# each quadratic reference element's mid-edge nodes as exact midpoints of
# the SAME corner coordinates _MED_ORIENT_REF already uses:
_MESHIO_EDGES = {
    "tetra10": [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)],
    "pyramid13": [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)],
    "wedge15": [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)],
    "hexahedron20": [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ],
}

# MED's own edge order per type, transcribed verbatim from MEDCoupling's
# INTERP_KERNEL/CellModel.cxx `_little_sons_con` tables (NORM_TETRA10,
# NORM_PYRA13, NORM_PENTA15, NORM_HEXA20) -- independent of meshio's own
# edge convention above, which is what makes the check below a genuine
# cross-check rather than a restatement of the permutation under test.
_MED_EDGES = {
    "tetra10": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
    "pyramid13": [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (0, 4),
        (1, 4),
        (2, 4),
        (3, 4),
    ],
    "wedge15": [
        (0, 1),
        (1, 2),
        (2, 0),
        (3, 4),
        (4, 5),
        (5, 3),
        (0, 3),
        (1, 4),
        (2, 5),
    ],
    "hexahedron20": [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ],
}


def _base_type(qtype):
    """ "tetra10" -> "tetra", "hexahedron20" -> "hexahedron", etc."""
    return qtype.rstrip("0123456789")


def _quadratic_med_orient_ref():
    """Builds each quadratic type's reference element in meshio ordering:
    the base type's corners from `_MED_ORIENT_REF`, plus mid-edge nodes at
    the exact arithmetic midpoint of their two corners per `_MESHIO_EDGES`."""
    out = {}
    for qtype, edges in _MESHIO_EDGES.items():
        corners, _ = _MED_ORIENT_REF[_base_type(qtype)]
        mids = np.array([(corners[a] + corners[b]) / 2.0 for a, b in edges])
        out[qtype] = np.vstack([corners, mids])
    return out


def test_med_quadratic_node_perm_mid_edges_match_medcoupling():
    """The quadratic meshio<->MED permutations must place every mid-edge node
    at the exact midpoint of the two MED corners MEDCoupling's own edge table
    (CellModel.cxx `_little_sons_con`) says that MED slot sits between -- a
    check independent of meshio's own edge convention, since it uses MED's
    edge table, not meshio's, to decide what each permuted slot should equal.
    """
    from meshioplusplus.med._med import _med_node_perm

    ref = _quadratic_med_orient_ref()
    for cell_type, pts in ref.items():
        perm = _med_node_perm[cell_type]
        med_pts = pts[perm]
        n_corners = len(_MED_ORIENT_REF[_base_type(cell_type)][0])
        for slot, (a, b) in enumerate(_MED_EDGES[cell_type], start=n_corners):
            expected = (med_pts[a] + med_pts[b]) / 2.0
            np.testing.assert_allclose(
                med_pts[slot],
                expected,
                atol=1e-12,
                err_msg=f"{cell_type}: MED mid-edge slot {slot} (MED corners {a},{b})",
            )


def test_med_quadratic_corner_faces_still_outward():
    """Sanity check: the quadratic permutations' corner portion must be
    unchanged from the linear sibling's, so the existing outward-face check
    still passes when applied to just the corner sub-permutation."""
    from meshioplusplus.med._med import _med_node_perm

    for qtype in _MESHIO_EDGES:
        pts, med_faces = _MED_ORIENT_REF[_base_type(qtype)]
        n_corners = len(pts)
        corner_perm = _med_node_perm[qtype][:n_corners]
        assert _all_med_faces_outward(
            pts, corner_perm, med_faces
        ), f"{qtype}: corner portion of the quadratic permutation is not MED-outward"


def test_med_multi_3d_orientation_and_roundtrip(tmp_path):
    """Multi-mesh MED: 3D cells are written in MED orientation, and the
    multi-mesh reader applies the inverse permutation so a write->read round-trip
    is identity. Exercises the multi-mesh write AND read directions."""
    from meshioplusplus._mesh import CellBlock, Mesh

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
        ],
        float,
    )
    hexa = np.array([[0, 1, 2, 3, 4, 5, 6, 7]])  # meshio (positive) order
    m1 = Mesh(pts, [CellBlock("hexahedron", hexa.copy())])
    m2 = Mesh(pts + 2.0, [CellBlock("hexahedron", hexa.copy())])

    filename = tmp_path / "multi.med"
    meshioplusplus.med.write_med_multi(filename, [m1, m2], mesh_names=["a", "b"])

    # on-disk: hexes are in MED (negative-orientation) order for BOTH meshes
    def corner_jac(conn, P):
        return float(
            np.dot(
                P[conn[1]] - P[conn[0]],
                np.cross(P[conn[3]] - P[conn[0]], P[conn[4]] - P[conn[0]]),
            )
        )

    with h5py.File(filename, "r") as f:
        for name, P in (("a", pts), ("b", pts + 2.0)):
            m = f["ENS_MAA"][name]
            if "NOE" not in m:
                m = m[list(m.keys())[0]]
            conn = m["MAI"]["HE8"]["NOD"][()].reshape(1, -1, order="F") - 1
            assert corner_jac(conn[0], P) < 0, f"{name}: hex not MED-oriented on disk"

    # multi-mesh read applies the inverse perm -> round-trip identity
    meshes, names = meshioplusplus.med.read_med_multi(filename)
    by_name = dict(zip(names, meshes))
    for name, orig in (("a", m1), ("b", m2)):
        np.testing.assert_array_equal(orig.cells[0].data, by_name[name].cells[0].data)


def test_gmsh_physical_groups_written_as_med_families(tmp_path):
    """Gmsh stores groups as cell_data["gmsh:physical"] (an integer id per
    cell), not as cell_sets. The MED writer must bridge these into MED
    families/groups, otherwise a .msh -> .med conversion drops all groups.
    Here two blocks carry distinct physical ids and no names -> fallback
    "group_<id>" labels."""
    from meshioplusplus._mesh import CellBlock, Mesh

    pts = np.array([[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]], float)
    cells = [
        CellBlock("line", np.array([[0, 1], [1, 2]])),
        CellBlock("quad", np.array([[0, 1, 4, 3], [1, 2, 5, 4]])),
    ]
    cell_data = {"gmsh:physical": [np.array([200, 300]), np.array([100, 100])]}
    mesh = Mesh(pts, cells, cell_data=cell_data)

    filename = tmp_path / "phys.med"
    meshioplusplus.write(filename, mesh)
    back = meshioplusplus.read(filename)

    # every physical id became a group with the right cells. Looked up by
    # CELL TYPE, not a fixed block index: MED reorders MAI blocks
    # alphabetically by type code on read through the C++ path (see
    # doc/formats/med.md), so block *position* does not survive a
    # round-trip even though block *identity* (and therefore group
    # membership) does.
    assert set(back.cell_sets) == {"group_100", "group_200", "group_300"}
    line_idx = [i for i, cb in enumerate(back.cells) if cb.type == "line"][0]
    quad_idx = [i for i, cb in enumerate(back.cells) if cb.type == "quad"][0]
    # group_100 -> both quads; group_200/300 -> one line each.
    np.testing.assert_array_equal(back.cell_sets["group_100"][quad_idx], [0, 1])
    np.testing.assert_array_equal(back.cell_sets["group_200"][line_idx], [0])
    np.testing.assert_array_equal(back.cell_sets["group_300"][line_idx], [1])


def test_gmsh_physical_groups_use_field_data_names(tmp_path):
    """When the .msh had $PhysicalNames, the readable group name comes from
    field_data ({name: [physical_id, dim]}) instead of the "group_<id>"
    fallback."""
    from meshioplusplus._mesh import CellBlock, Mesh

    pts = np.array([[0, 0], [1, 0], [0, 1]], float)
    cells = [CellBlock("triangle", np.array([[0, 1, 2]]))]
    mesh = Mesh(
        pts,
        cells,
        cell_data={"gmsh:physical": [np.array([7])]},
        field_data={"my_surface": np.array([7, 2])},
    )

    filename = tmp_path / "named.med"
    meshioplusplus.write(filename, mesh)
    back = meshioplusplus.read(filename)

    assert "my_surface" in back.cell_sets
    np.testing.assert_array_equal(back.cell_sets["my_surface"][0], [0])


def test_gmsh_physical_and_cell_sets_both_preserved(tmp_path):
    """Gmsh 4.1 can carry BOTH: a named group in cell_sets AND an un-named
    physical id only in gmsh:physical. Both must survive to MED — the
    gmsh:physical bridge must not be skipped just because cell_sets is
    non-empty (and must not duplicate the already-named group)."""
    from meshioplusplus._mesh import CellBlock, Mesh

    pts = np.array([[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]], float)
    cells = [CellBlock("triangle", np.array([[0, 1, 3], [1, 2, 4], [2, 5, 4]]))]
    # cell 0 -> named group "surf" (physical 7); cells 1,2 -> un-named physical 9
    mesh = Mesh(
        pts,
        cells,
        cell_data={"gmsh:physical": [np.array([7, 9, 9])]},
        cell_sets={"surf": [np.array([0])]},
        field_data={"surf": np.array([7, 2])},
    )

    filename = tmp_path / "mixed.med"
    meshioplusplus.write(filename, mesh)
    back = meshioplusplus.read(filename)

    # the named group survives, un-named physical 9 becomes group_9,
    # and "surf" is NOT duplicated as group_7
    assert "surf" in back.cell_sets
    assert "group_9" in back.cell_sets
    assert "group_7" not in back.cell_sets
    np.testing.assert_array_equal(back.cell_sets["surf"][0], [0])
    np.testing.assert_array_equal(back.cell_sets["group_9"][0], [1, 2])


# --------------------------------------------------------------------------- #
# The C++ writer's single-timestep CHA field support (point_data/cell_data)   #
# -- previously ANY point_data/cell_data beyond point_tags/cell_tags threw    #
# and deferred the whole write to Python.                                    #
# --------------------------------------------------------------------------- #


def test_cpp_writes_plain_point_and_cell_data():
    """A plain data-carrying mesh must go through the C++ writer. Since
    v9.20.0 both engines write the MED 4.1 bitmask (LEN/...), so its presence
    no longer distinguishes them -- assert the C++ path was actually taken by
    checking it accepted the write at all (nothing here needs a Python
    fallback: no units, no multi-timestep metadata, no med:nom)."""
    core = pytest.importorskip("meshioplusplus._core")
    if not getattr(core, "__has_hdf5__", False):
        pytest.skip("core built without HDF5")

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    mesh = copy.deepcopy(mesh)
    mesh.cell_data["stress"] = [np.array([42.0, 43.0])]

    with tempfile.TemporaryDirectory() as d:
        path = pathlib.Path(d) / "plain.med"
        meshioplusplus.med.write(path, mesh)
        with h5py.File(path, "r") as f:
            field = next(iter(f["CHA"].values()))
            assert "LEN" in field.attrs, "both engines now write the MED 4.1 bitmask"

        back = meshioplusplus.med.read(path)
        assert "stress" in back.cell_data
        np.testing.assert_allclose(back.cell_data["stress"][0], [42.0, 43.0])


def test_cpp_bitmask_matches_python_bitmask():
    """Closes roadmap §1's MED-4.1-bitmask item: the C++ writer used to emit
    none of LEN/LGC/LGN/LCA/LNA/LAA at all. Write the SAME field-carrying mesh
    through both engines and compare every bitmask attribute -- dtype, byte
    order and value -- not just presence."""
    core = pytest.importorskip("meshioplusplus._core")
    if not getattr(core, "__has_hdf5__", False):
        pytest.skip("core built without HDF5")

    from meshioplusplus.med._med import write as _py_write

    mesh = copy.deepcopy(helpers.tri_mesh)
    mesh.point_data["temperature"] = np.arange(len(mesh.points), dtype=np.float64)
    mesh.cell_data["stress"] = [np.arange(len(mesh.cells[0].data), dtype=np.int32)]

    with tempfile.TemporaryDirectory() as d:
        cpp_path = pathlib.Path(d) / "cpp.med"
        py_path = pathlib.Path(d) / "python.med"
        meshioplusplus.med.write(cpp_path, mesh)  # dispatches to the C++ path
        _py_write(py_path, mesh)

        with h5py.File(cpp_path, "r") as fc, h5py.File(py_path, "r") as fp:
            for name in ("temperature", "stress"):
                cf = fc["CHA"][name]
                pf = fp["CHA"][name]
                for attr in ("LEN", "LAA"):
                    assert attr in cf.attrs, f"{name}: C++ missing {attr}"
                    assert int(cf.attrs[attr]) == int(pf.attrs[attr]), (
                        name,
                        attr,
                        int(cf.attrs[attr]),
                        int(pf.attrs[attr]),
                    )
                # One of LGC/LGN (+ its L*A count) applies depending on
                # whether the field is nodal or cell.
                geo_attr = "LGN" if "LGN" in pf.attrs else "LGC"
                all_attr = "LNA" if geo_attr == "LGN" else "LCA"
                assert geo_attr in cf.attrs, f"{name}: C++ missing {geo_attr}"
                assert int(cf.attrs[geo_attr]) == int(pf.attrs[geo_attr]), (
                    name,
                    geo_attr,
                )
                assert int(cf.attrs[all_attr]) == int(pf.attrs[all_attr]), (
                    name,
                    all_attr,
                )
                # Byte order: both engines pin LEN/LG* to big-endian int32.
                for mask_attr in (
                    attr for attr in cf.attrs if attr.startswith("LG") or attr == "LEN"
                ):
                    assert cf.attrs[mask_attr].dtype.byteorder in (">", "="), (
                        name,
                        mask_attr,
                        cf.attrs[mask_attr].dtype,
                    )

        # Values must also be right, not merely equal between engines: a
        # scalar point field is MED_NODE (bit 3) with MED_NO_GEOTYPE (LGN
        # bit 0); the int32 cell field over `triangle` is MED_CELL (bit 0)
        # with MED_TRIA3 set in LGC.
        with h5py.File(cpp_path, "r") as fc:
            temp = fc["CHA"]["temperature"]
            assert _bit_test(np.uint32(int(temp.attrs["LEN"])), 3)
            assert _bit_test(np.uint32(int(temp.attrs["LGN"])), 0)
            assert int(temp.attrs["LNA"]) == 1
            assert int(temp.attrs["LAA"]) == 1

            stress = fc["CHA"]["stress"]
            assert _bit_test(np.uint32(int(stress.attrs["LEN"])), 0)
            assert "MED_TRIA3" in decode_geo_mask(
                "MED_CELL", np.uint32(int(stress.attrs["LGC"]))
            )
            assert int(stress.attrs["LCA"]) == 1
            assert int(stress.attrs["LAA"]) == 1


def test_vector_field_round_trip(tmp_path):
    """A genuine (n, 3) point field must keep its shape through a MED
    round-trip, and its NOM must carry one 16-char slot per component (v9.9.0;
    both writers previously wrote a single blank slot for any k)."""
    import h5py

    from meshioplusplus.med._med import write as _py_write_med

    mesh = copy.deepcopy(helpers.tri_mesh)
    n = len(mesh.points)
    mesh.point_data["velocity"] = np.arange(n * 3, dtype=np.float64).reshape(n, 3)

    for writer, tag in ((meshioplusplus.med.write, "shim"), (_py_write_med, "python")):
        p = tmp_path / f"vec_{tag}.med"
        writer(p, mesh)
        back = meshioplusplus.med.read(p)
        assert back.point_data["velocity"].shape == (n, 3), tag
        np.testing.assert_allclose(
            back.point_data["velocity"], mesh.point_data["velocity"]
        )
        with h5py.File(p, "r") as f:
            nom = bytes(f["CHA"]["velocity"].attrs["NOM"])
        # 16 chars per component, not a fixed 16.
        assert len(nom) == 48, (tag, len(nom), nom)
        assert nom[:16].strip() == b"V1", (tag, nom)
        assert nom[16:32].strip() == b"V2", (tag, nom)
        assert nom[32:].strip() == b"V3", (tag, nom)


def test_scalar_field_nom_is_still_one_blank_slot(tmp_path):
    """The k == 1 NOM output is unchanged by the v9.9.0 per-component work."""
    import h5py

    mesh = copy.deepcopy(helpers.tri_mesh)
    mesh.point_data["temperature"] = np.arange(len(mesh.points), dtype=np.float64)
    p = tmp_path / "scalar.med"
    meshioplusplus.med.write(p, mesh)
    with h5py.File(p, "r") as f:
        nom = bytes(f["CHA"]["temperature"].attrs["NOM"])
    assert nom == b" " * 16, nom


def test_mis_shaped_field_is_rejected_on_write(tmp_path):
    """The write-side guard: a field's row count IS its entity count. A
    flattened (3n,) vector used to write NBR=3n against n points, producing a
    file this very reader rejects."""
    core = pytest.importorskip("meshioplusplus._core")
    if not getattr(core, "__has_hdf5__", False):
        pytest.skip("core built without HDF5")

    mesh = copy.deepcopy(helpers.tri_mesh)
    n = len(mesh.points)
    mesh.point_data["velocity"] = np.arange(n * 3, dtype=np.float64)
    # Direct _core call: the shim would silently fall back to the Python
    # writer, which reshapes rather than raising.
    with pytest.raises(Exception, match="rows"):
        core.med_write(
            str(tmp_path / "bad.med"),
            mesh,
            {},
            {},
            [],
            "mesh",
            "",
            "",
            "",
            {},
            {},
            "4.1.0",
        )


def test_cpp_matches_python_for_plain_fields():
    """The C++ and Python writers must agree on plain field values (though not
    on the bitmask, units, or component-name metadata the Python writer alone
    carries)."""
    core = pytest.importorskip("meshioplusplus._core")
    if not getattr(core, "__has_hdf5__", False):
        pytest.skip("core built without HDF5")
    from meshioplusplus.med._med import write as _py_write

    mesh = helpers.add_point_data(helpers.tri_mesh, 1)
    mesh = copy.deepcopy(mesh)
    mesh.cell_data["stress"] = [np.array([42.0, 43.0])]

    with tempfile.TemporaryDirectory() as d:
        cpp_path = pathlib.Path(d) / "cpp.med"
        py_path = pathlib.Path(d) / "py.med"
        meshioplusplus.med.write(cpp_path, mesh)  # C++ path (no bitmask)
        _py_write(py_path, mesh)  # Python path (bitmask, forced explicitly)

        cpp_back = meshioplusplus.med.read(cpp_path)
        py_back = meshioplusplus.med.read(py_path)
        for name, value in mesh.point_data.items():
            np.testing.assert_allclose(cpp_back.point_data[name], value)
            np.testing.assert_allclose(py_back.point_data[name], value)
        np.testing.assert_allclose(cpp_back.cell_data["stress"][0], [42.0, 43.0])
        np.testing.assert_allclose(py_back.cell_data["stress"][0], [42.0, 43.0])


def test_names_encoding_a_timestep_defer_to_python():
    """ "Name[idx] - pdt"-encoded array names must go through the Python
    writer, which groups them under one field -- the C++ writer has no
    notion of this convention and would write two unrelated fields."""
    from meshioplusplus._mesh import CellBlock, Mesh
    from meshioplusplus.med import _names_encode_a_timestep

    points = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    cells = [CellBlock("triangle", np.array([[0, 1, 2]]))]

    plain = Mesh(points, cells, point_data={"temperature": np.array([1.0, 2.0, 3.0])})
    assert not _names_encode_a_timestep(plain)

    encoded = Mesh(
        points,
        cells,
        point_data={
            "Temperature[0] - 0.0": np.array([1.0, 2.0, 3.0]),
            "Temperature[1] - 1.0": np.array([4.0, 5.0, 6.0]),
        },
    )
    assert _names_encode_a_timestep(encoded)

    with tempfile.TemporaryDirectory() as d:
        path = pathlib.Path(d) / "encoded.med"
        meshioplusplus.med.write(path, encoded)
        with h5py.File(path, "r") as f:
            # Grouped under one field -- the signature of the Python writer
            # actually having handled this, not the C++ one.
            assert list(f["CHA"].keys()) == ["Temperature"]


# --------------------------------------------------------------------------- #
# Named regions (v9.6.0): families/GRO group names attach as `.regions`, one  #
# per group name, on both read (med_attach_point_regions/                    #
# med_attach_cell_regions) and write (med_point_regions_to_tags/              #
# med_cell_regions_to_tags, only when the mesh carries no native              #
# point_tags/cell_tags -- native data always wins). See doc/regions.md and    #
# tests/python/test_region_roundtrip.py for the cross-format matrix entry.    #
# --------------------------------------------------------------------------- #


def test_reference_file_regions_match_families(tmp_path):
    """cylinder.med's regions must mirror its `point_tags`/`cell_tags`
    exactly -- same group names, same membership -- since both are derived
    from the same FAS family tables."""
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"
    mesh = meshioplusplus.read(filename)

    point_region_names = {r.name for r in mesh.regions if r.kind == "point"}
    cell_region_names = {r.name for r in mesh.regions if r.kind == "cell"}
    assert point_region_names == {"Side", "Top"}
    assert cell_region_names == {
        "Top circle",
        "Top",
        "Top and down",
        "A",
        "B",
        "C",
    }

    # point_sets/cell_sets are compat views over the same regions.
    assert set(mesh.point_sets) == point_region_names
    assert set(mesh.cell_sets) == cell_region_names
    for r in mesh.regions:
        if r.kind == "point":
            np.testing.assert_array_equal(mesh.point_sets[r.name], r.entries)


def test_cpp_regions_match_python_fallback(tmp_path):
    """The C++ reader's regions and the pure-Python fallback reader's
    point_sets/cell_sets-derived regions must describe the same groups for
    the same file."""
    from meshioplusplus.med._med import read as _py_read

    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"

    cpp_mesh = meshioplusplus.med.read(filename)
    py_mesh = _py_read(filename)

    assert set(cpp_mesh.point_sets) == set(py_mesh.point_sets)
    for name in cpp_mesh.point_sets:
        np.testing.assert_array_equal(
            np.sort(cpp_mesh.point_sets[name]), np.sort(py_mesh.point_sets[name])
        )
    assert set(cpp_mesh.cell_sets) == set(py_mesh.cell_sets)
    for name in cpp_mesh.cell_sets:
        for cpp_block, py_block in zip(
            cpp_mesh.cell_sets[name], py_mesh.cell_sets[name]
        ):
            np.testing.assert_array_equal(np.sort(cpp_block), np.sort(py_block))


def test_regions_only_mesh_write_synthesizes_families_via_cpp(tmp_path):
    """A mesh carrying only named regions (no native `point_tags`/
    `cell_tags`, e.g. one read from Abaqus) used to write silently with no
    groups at all through the C++ path: `mesh.point_tags`/`cell_tags` were
    empty, so neither `FAM` nor `FAS` were written, and nothing about the
    write ever raised to trigger the Python `_ensure_med_families`
    bridging. The C++ writer now synthesizes families from `.regions`
    directly."""
    core = pytest.importorskip("meshioplusplus._core")
    if not getattr(core, "__has_hdf5__", False):
        pytest.skip("core built without HDF5")

    mesh = meshioplusplus.Mesh(
        [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]],
        [("triangle", [[0, 1, 2]])],
    )
    mesh.point_sets = {"corner": np.array([0])}
    mesh.cell_sets = {"skin": [np.array([0])]}
    assert "point_tags" not in mesh.point_data
    assert "cell_tags" not in mesh.cell_data

    path = tmp_path / "regions_only.med"
    # Bypass the shim entirely: a direct _core.med_write call with no
    # point_tags/cell_tags (exactly what the shim passes for a mesh with no
    # native family data) must not silently drop the sets.
    core.med_write(str(path), mesh, {}, {}, [], "mesh", "", "", "", {}, {}, "4.1.0")

    back = meshioplusplus.med.read(path)
    assert "corner" in back.point_sets
    np.testing.assert_array_equal(back.point_sets["corner"], [0])
    assert "skin" in back.cell_sets
    np.testing.assert_array_equal(back.cell_sets["skin"][0], [0])


def test_cpp_synthesized_families_match_ensure_med_families(tmp_path):
    """The C++ writer's region->family synthesis
    (`med_point_regions_to_tags`/`med_cell_regions_to_tags`) must produce
    the exact same family ids and group names as the Python fallback's
    `_ensure_med_families` for the same mesh -- both implement the same
    first-encounter combo algorithm."""
    core = pytest.importorskip("meshioplusplus._core")
    if not getattr(core, "__has_hdf5__", False):
        pytest.skip("core built without HDF5")
    from meshioplusplus.med._med import write as _py_write

    mesh = meshioplusplus.Mesh(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5, 0.5, 1.0],
        ],
        [("tetra", [[0, 1, 2, 4], [0, 2, 3, 4]])],
        regions=[
            meshioplusplus.Region("A", "point", [0]),
            meshioplusplus.Region("B", "point", [0, 3]),
            meshioplusplus.Region("solid", "cell", [0, 1]),
        ],
    )

    cpp_path = tmp_path / "cpp.med"
    py_path = tmp_path / "py.med"
    meshioplusplus.med.write(cpp_path, mesh)  # C++ synthesis path
    _py_write(py_path, mesh)  # Python `_ensure_med_families` path

    def dump_families(f, section):
        fas = f[f"FAS/mesh/{section}"]
        out = {}
        for gname, grp in fas.items():
            if gname == "FAMILLE_ZERO":
                continue
            num = int(grp.attrs["NUM"])
            if "GRO" in grp:
                nom = grp["GRO"]["NOM"][()]
                names = sorted(
                    "".join(chr(c) for c in row).strip().rstrip("\x00") for row in nom
                )
            else:
                names = []
            out[gname] = (num, tuple(names))
        return out

    with h5py.File(cpp_path, "r") as fc, h5py.File(py_path, "r") as fp:
        assert dump_families(fc, "NOEUD") == dump_families(fp, "NOEUD")
        assert dump_families(fc, "ELEME") == dump_families(fp, "ELEME")


def test_multi_group_family_creates_multiple_regions(tmp_path):
    """A single point/cell belonging to several regions must create one
    family per unique *combination* of names, and each name must still
    resolve to its own region on read."""
    mesh = meshioplusplus.Mesh(
        [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        [("triangle", [[0, 1, 2], [0, 2, 3]])],
        regions=[
            meshioplusplus.Region("A", "cell", [0]),
            meshioplusplus.Region("B", "cell", [0, 1]),  # cell 0 in A and B
        ],
    )
    path = tmp_path / "multi_group.med"
    meshioplusplus.med.write(path, mesh)
    back = meshioplusplus.med.read(path)

    np.testing.assert_array_equal(back.cell_sets["A"][0], [0])
    np.testing.assert_array_equal(back.cell_sets["B"][0], [0, 1])
    # Two distinct combinations (A+B) and (B alone) -> two families.
    with h5py.File(path, "r") as f:
        families = [g for g in f["FAS/mesh/ELEME"] if g != "FAMILLE_ZERO"]
        assert len(families) == 2


def test_side_regions_are_dropped_with_a_warning(tmp_path):
    """MED has no facet-group concept; a `Side` region must be dropped
    rather than silently corrupting a `Point`/`Cell` family, and it must
    not prevent the other regions from being written."""
    mesh = meshioplusplus.Mesh(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5, 0.5, 1.0],
        ],
        [("tetra", [[0, 1, 2, 4], [0, 2, 3, 4]])],
        regions=[
            meshioplusplus.Region("solid", "cell", [0, 1]),
            meshioplusplus.Region("wall", "side", [[0, 1], [1, 3]], dim=2),
        ],
    )
    path = tmp_path / "side_regions.med"
    meshioplusplus.med.write(path, mesh)

    back = meshioplusplus.med.read(path)
    assert "solid" in back.cell_sets
    assert not any(r.kind == "side" for r in back.regions)


# --------------------------------------------------------------------------- #
# Global numbering (v9.6.0): the optional `NUM` datasets Salome/Code_Aster/    #
# Kratos write, carried as `point_data`/`cell_data["med:num"]`. Cell `NUM`    #
# is only carried when *every* block has it; absent NUM changes nothing.      #
# --------------------------------------------------------------------------- #


def test_reference_file_num_matches_h5py_ground_truth():
    """cylinder.med carries `NUM` on `NOE` and every `MAI` block; reading it
    must expose the exact same values as `med:num`."""
    this_dir = pathlib.Path(__file__).resolve().parent
    filename = this_dir / "meshes" / "med" / "cylinder.med"

    with h5py.File(filename, "r") as f:
        step = next(iter(f["ENS_MAA"]["Cylinder"].values()))
        expected_point_num = step["NOE"]["NUM"][()]
        expected_cell_num_by_type = {
            name: grp["NUM"][()] for name, grp in step["MAI"].items()
        }

    from meshioplusplus.med._med import meshio_to_med_type

    mesh = meshioplusplus.read(filename)
    np.testing.assert_array_equal(mesh.point_data["med:num"], expected_point_num)

    assert "med:num" in mesh.cell_data
    for cell_block, num in zip(mesh.cells, mesh.cell_data["med:num"]):
        med_type = meshio_to_med_type[cell_block.type]
        np.testing.assert_array_equal(num, expected_cell_num_by_type[med_type])


def test_med_num_roundtrip(tmp_path):
    mesh = copy.deepcopy(helpers.tri_mesh)
    mesh.point_data["med:num"] = np.arange(1, len(mesh.points) + 1, dtype=np.int32)
    mesh.cell_data["med:num"] = [
        np.arange(100, 100 + len(cb.data), dtype=np.int32) for cb in mesh.cells
    ]

    path = tmp_path / "num_roundtrip.med"
    meshioplusplus.med.write(path, mesh)
    back = meshioplusplus.med.read(path)

    np.testing.assert_array_equal(
        back.point_data["med:num"], mesh.point_data["med:num"]
    )
    for a, b in zip(back.cell_data["med:num"], mesh.cell_data["med:num"]):
        np.testing.assert_array_equal(a, b)

    # med:num must not leak into CHA as an ordinary field.
    with h5py.File(path, "r") as f:
        assert "CHA" not in f


def test_no_med_num_writes_no_num_dataset(tmp_path):
    """A mesh with no `med:num` must not gain a `NUM` dataset anywhere --
    the feature costs an existing file nothing."""
    path = tmp_path / "no_num.med"
    meshioplusplus.med.write(path, helpers.tri_mesh)

    found = []
    with h5py.File(path, "r") as f:
        f.visititems(
            lambda name, obj: (
                found.append(name)
                if isinstance(obj, h5py.Dataset) and name.rsplit("/", 1)[-1] == "NUM"
                else None
            )
        )
    assert found == []


def test_partial_cell_num_is_ignored(tmp_path):
    """Cell `NUM` present on only some blocks is not a mesh-wide global
    numbering; it must be dropped (with a warning), not fabricated or
    partially reported."""
    from meshioplusplus._mesh import CellBlock

    points = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    )
    cells = [
        CellBlock("triangle", np.array([[0, 1, 2]])),
        CellBlock("tetra", np.array([[0, 1, 2, 3]])),
    ]
    mesh = meshioplusplus.Mesh(points, cells)
    mesh.cell_data["med:num"] = [
        np.array([10], dtype=np.int32),
        np.array([20], dtype=np.int32),
    ]

    path = tmp_path / "partial_num.med"
    meshioplusplus.med.write(path, mesh)

    step = "-0000000000000000001-0000000000000000001"
    with h5py.File(path, "a") as f:
        del f["ENS_MAA"]["mesh"][step]["MAI"]["TR3"]["NUM"]

    back = meshioplusplus.med.read(path)
    assert "med:num" not in back.cell_data
    assert len(back.cells) == 2


# --------------------------------------------------------------------------- #
# MED version check (v9.6.0): a file written by a MED major version newer     #
# than 4 must be rejected with a clear, named error -- twinned in C++ and     #
# Python so neither silently misreads it after the other declines.            #
# --------------------------------------------------------------------------- #


def test_newer_med_version_is_rejected_by_both_paths(tmp_path):
    from meshioplusplus._exceptions import ReadError
    from meshioplusplus.med._med import read as _py_read

    path = tmp_path / "newer.med"
    meshioplusplus.med.write(path, helpers.tri_mesh)
    with h5py.File(path, "a") as f:
        f["INFOS_GENERALES"].attrs.modify("MAJ", 5)

    with pytest.raises(ReadError, match="newer than the MED 4.1"):
        meshioplusplus.med.read(path)  # C++ path when built with HDF5
    with pytest.raises(ReadError, match="newer than the MED 4.1"):
        _py_read(path)  # Python path directly


def test_older_med_version_still_reads(tmp_path):
    """Only a *newer* major version is rejected -- the repo's own fixtures
    include MED 3.x files (see cylinder.med) that must keep reading."""
    path = tmp_path / "older.med"
    meshioplusplus.med.write(path, helpers.tri_mesh)
    with h5py.File(path, "a") as f:
        f["INFOS_GENERALES"].attrs.modify("MAJ", 3)

    mesh = meshioplusplus.med.read(path)
    assert len(mesh.points) == len(helpers.tri_mesh.points)


# --------------------------------------------------------------------------- #
# Type table extras (v9.6.0)                                                  #
# --------------------------------------------------------------------------- #


def test_line4_roundtrip(tmp_path):
    mesh = meshioplusplus.Mesh(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
        [("line4", [[0, 1, 2, 3]])],
    )
    path = tmp_path / "line4.med"
    meshioplusplus.med.write(path, mesh)
    back = meshioplusplus.med.read(path)
    assert back.cells[0].type == "line4"
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)


@pytest.mark.parametrize("engine", ["core", "python"])
def test_hexa27_and_penta18_from_the_med_library(engine):
    """``hexa27_penta18.med`` was written by MED-fichier itself
    (tools/gen_med_quadratic_fixture.py): a unit HEXA27 and PENTA18 whose nodes
    are the meshio++ reference elements in MED order. Both engines must read
    them back as the reference elements, face and body centres included."""
    from meshioplusplus.med._med import read as _py_read

    from .test_node_order import _is_valid, _reference

    path = pathlib.Path(__file__).parent / "meshes" / "med" / "hexa27_penta18.med"
    if path.read_bytes().startswith(b"version https://git-lfs"):
        pytest.skip("LFS fixture not fetched")
    mesh = meshioplusplus.med.read(path) if engine == "core" else _py_read(path)
    blocks = {b.type: b.data for b in mesh.cells}
    assert set(blocks) == {"hexahedron27", "wedge18"}
    for cell_type, offset in (("hexahedron27", 0.0), ("wedge18", 2.0)):
        nodes = mesh.points[blocks[cell_type][0]]
        np.testing.assert_allclose(nodes, _reference(cell_type) + [offset, 0.0, 0.0])
        assert _is_valid(nodes, cell_type)


@pytest.mark.parametrize("engine", ["core", "python"])
def test_hexa27_and_penta18_write_in_med_order(tmp_path, engine):
    """The writer puts each node in the MED slot the MED library's own file
    uses; hexahedron27's table is not its own inverse, so this also catches a
    writer that reuses the read table."""
    from meshioplusplus import _node_order
    from meshioplusplus.med._med import write as _py_write

    from .test_node_order import _reference

    points = np.vstack(
        [_reference("hexahedron27"), _reference("wedge18") + [2.0, 0, 0]]
    )
    mesh = meshioplusplus.Mesh(
        points,
        [("hexahedron27", [np.arange(27)]), ("wedge18", [np.arange(27, 45)])],
    )
    path = tmp_path / "q.med"
    (meshioplusplus.med.write if engine == "core" else _py_write)(path, mesh)
    with h5py.File(path, "r") as f:
        mesh_group = next(iter(f["ENS_MAA"].values()))
        mai = next(iter(mesh_group.values()))["MAI"]
        h27 = mai["H27/NOD"][()]
        p18 = mai["P18/NOD"][()]
    np.testing.assert_array_equal(
        h27, 1 + np.array(_node_order.node_order("med", "hexahedron27").from_meshio)
    )
    np.testing.assert_array_equal(
        p18, 28 + np.array(_node_order.node_order("med", "wedge18").from_meshio)
    )
    back = meshioplusplus.med.read(path)
    np.testing.assert_array_equal(back.cells_dict["hexahedron27"], [np.arange(27)])
    np.testing.assert_array_equal(back.cells_dict["wedge18"], [np.arange(27, 45)])


def _series_mesh(scale):
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], float)
    return meshioplusplus.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))],
        point_data={"T": scale * np.arange(4.0)},
        cell_data={"p": [scale * np.array([1.0, 2.0])]},
    )


@pytest.mark.parametrize("engine", ["core", "python"])
def test_series_writer_writes_a_step_group_per_step(tmp_path, engine):
    from meshioplusplus.med import _med

    if (
        not _core.__has_hdf5__
    ):  # reading the steps back needs the core, for either writer
        pytest.skip("needs the C++ HDF5-enabled core")
    path = tmp_path / "series.med"
    cls = meshioplusplus.med.SeriesWriter if engine == "core" else _med.SeriesWriter
    with cls(str(path)) as writer:
        for t in (0.0, 0.5, 2.0):
            writer.write(t, _series_mesh(1.0 + t))
    meta = meshioplusplus.read_metadata(str(path), file_format="med")
    assert meta["time_values"] == [0.0, 0.5, 2.0]
    # step 0 is the default read, which surfaces every step under "Name[i] - pdt" keys
    first = meshioplusplus.med.read(str(path))
    assert sorted(n for n in first.point_data if n.startswith("T[")) == [
        "T[0] - 0",
        "T[1] - 0.5",
        "T[2] - 2",
    ]
    for k, t in ((1, 0.5), (2, 2.0)):
        mesh = meshioplusplus.med.read(str(path), time_step=k)
        np.testing.assert_allclose(mesh.point_data["T"], (1.0 + t) * np.arange(4.0))
        np.testing.assert_allclose(
            mesh.cell_data["p"][0], (1.0 + t) * np.array([1.0, 2.0])
        )


# --------------------------------------------------------------------------- #
# The multi-mesh reference reader reads each mesh exactly as `read` reads a   #
# single one (roadmap 3.4.8): `med:num`, family-0 fill of a missing cell FAM,  #
# point/cell sets, and the one-step and version checks, like the C++ reader.  #
# --------------------------------------------------------------------------- #


def _num_and_sets_file(tmp_path):
    """One mesh with `med:num` and named point/cell sets, written by `write`
    (which turns the sets into families); the multi-mesh reader reads a
    one-mesh file too."""
    from meshioplusplus._mesh import CellBlock, Mesh

    points = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    )
    mesh = Mesh(
        points,
        [
            CellBlock("triangle", np.array([[0, 1, 2]])),
            CellBlock("tetra", np.array([[0, 1, 2, 3]])),
        ],
    )
    mesh.point_data["med:num"] = np.arange(1, 5, dtype=np.int32)
    mesh.cell_data["med:num"] = [
        np.array([100], dtype=np.int32),
        np.array([200], dtype=np.int32),
    ]
    mesh.point_sets = {"tip": np.array([3])}
    mesh.cell_sets = {"skin": [np.array([0]), np.array([], dtype=int)]}
    mesh.cell_sets["solid"] = [np.array([], dtype=int), np.array([0])]
    path = tmp_path / "num_and_sets.med"
    meshioplusplus.med.write(path, mesh)
    return path


def _only_step(group):
    (step,) = group.keys()
    return group[step]


def test_med_multi_reference_reader_matches_single_read(tmp_path):
    from meshioplusplus.med._med import read as reference_single
    from meshioplusplus.med._medmulti import read_med_multi as reference_multi

    path = _num_and_sets_file(tmp_path)
    single = reference_single(path)
    (multi,), names = reference_multi(path)
    assert names == ["mesh"]
    np.testing.assert_array_equal(multi.point_data["med:num"], [1, 2, 3, 4])
    assert [list(b) for b in multi.cell_data["med:num"]] == [[100], [200]]
    assert sorted(multi.point_sets) == sorted(single.point_sets) == ["tip"]
    assert sorted(multi.cell_sets) == sorted(single.cell_sets) == ["skin", "solid"]
    for key in ("point_tags", "med:num"):
        np.testing.assert_array_equal(multi.point_data[key], single.point_data[key])
    for key in ("cell_tags", "med:num"):
        assert len(multi.cell_data[key]) == len(multi.cells)
        for a, b in zip(multi.cell_data[key], single.cell_data[key]):
            np.testing.assert_array_equal(a, b)


def test_med_multi_reference_reader_fills_a_missing_cell_fam_with_zero(tmp_path):
    from meshioplusplus.med._medmulti import read_med_multi as reference_multi

    path = _num_and_sets_file(tmp_path)
    with h5py.File(path, "a") as f:
        del _only_step(f["ENS_MAA"]["mesh"])["MAI"]["TE4"]["FAM"]
    (mesh,), _ = reference_multi(path)
    tags = mesh.cell_data["cell_tags"]
    assert len(tags) == len(mesh.cells)
    np.testing.assert_array_equal(tags[1], [0])


def test_med_multi_reference_reader_rejects_two_steps(tmp_path):
    from meshioplusplus.med._medmulti import read_med_multi as reference_multi

    path = _num_and_sets_file(tmp_path)
    with h5py.File(path, "a") as f:
        group = f["ENS_MAA"]["mesh"]
        group.copy(_only_step(group), "0000000000000000001-0000000000000000001")
    with pytest.raises(meshioplusplus.ReadError, match="exactly 1 time-step"):
        reference_multi(path)
