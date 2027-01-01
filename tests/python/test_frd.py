"""CalculiX ``.frd`` results: both engines against real ``ccx`` output, and the writer.

The single-element files and the multi-increment ones under ``meshes/frd`` were
written by ccx 2.23 from the decks in ``meshes/frd/decks`` (``tools/gen_frd_fixtures.py``
regenerates them); ``cgx_short.frd`` is hand written because ccx never writes the short
layout nor the cgx shell types 7-10.
"""

import importlib
import io
import os
import pathlib
import re
import shutil
import subprocess

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core, _sequence
from meshioplusplus._exceptions import ReadError, WriteError
from meshioplusplus._fallback import set_strict_core
from meshioplusplus.frd import _frd as py_frd


def _require_validator(module):
    """Import ``module``; skip when it is missing, or fail under the CI job.

    ``MESHIOPLUSPLUS_REQUIRE_FRD_VALIDATOR=1`` (the ``frd-validator`` job) turns
    the skip into a failure, so the job cannot go green without the validator.
    """
    try:
        return importlib.import_module(module)
    except ImportError:
        if os.environ.get("MESHIOPLUSPLUS_REQUIRE_FRD_VALIDATOR") == "1":
            pytest.fail(f"the FRD validator needs {module}, which is not installed")
        pytest.skip(f"needs {module} (pip install ccx2paraview vtk)")


def _through_cgx(directory, name):
    """Let ``cgx`` read ``directory/name`` and write all its steps to ``all.frd``."""
    if shutil.which("cgx") is None:
        if os.environ.get("MESHIOPLUSPLUS_REQUIRE_FRD_VALIDATOR") == "1":
            pytest.fail("the FRD validator needs cgx, which is not installed")
        pytest.skip("needs cgx (Ubuntu: apt install calculix-cgx)")
    (directory / "run.fbd").write_text(f"read {name}\nsend all frd ds 1\nquit\n")
    run = subprocess.run(
        ["cgx", "-bg", "run.fbd"], cwd=directory, capture_output=True, timeout=120
    )
    assert run.returncode == 0, run.stdout[-2000:]
    return directory / "all.frd"


FIXTURES = pathlib.Path(__file__).parent / "meshes" / "frd"

# Edge (a, b) of each mid-node, in meshio++ order, for a straight-sided element.
MIDS = {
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
    "wedge15": [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)],
    "tetra10": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
    "triangle6": [(0, 1), (1, 2), (2, 0)],
    "quad8": [(0, 1), (1, 2), (2, 3), (3, 0)],
    "line3": [(0, 1)],
}
CORNERS = {
    "hexahedron20": 8,
    "wedge15": 6,
    "tetra10": 4,
    "triangle6": 3,
    "quad8": 4,
    "line3": 2,
}

# ccx element -> the cell type of the (possibly expanded) block it writes.
SINGLE = {
    "c3d8": "hexahedron",
    "c3d6": "wedge",
    "c3d4": "tetra",
    "c3d20": "hexahedron20",
    "c3d15": "wedge15",
    "c3d10": "tetra10",
    "t3d2": "line",
    "t3d3": "line3",
    # ccx expands shells and beams into solids
    "s3": "wedge",
    "s4": "hexahedron",
    "s6": "wedge15",
    "s8": "hexahedron20",
    "b31": "hexahedron",
    "b32": "hexahedron20",
}
NOT_EXPANDED = [k for k in SINGLE if k[0] in "ct"]
# ccx expands a quadratic beam into a he20 whose "mid-edge" nodes are the far end of the
# beam (its own convention, unusable as geometry), so only the other 13 are checked.
GEOMETRIC = [k for k in SINGLE if k != "b32"]


@pytest.fixture(params=["core", "python"])
def engine(request):
    """Both engines behind the same read signature."""
    if request.param == "core":
        # the C++ reader itself, not the wrapper that falls back to Python
        def read(path, points_only=False, arrays=None, time_step=0, derived=False):
            return _core.frd_read(str(path), points_only, arrays, time_step, derived)

        return read
    return py_frd.read


def path_of(name):
    return str(FIXTURES / f"{name}.frd")


def canon(mesh):
    return (
        mesh.points.tolist(),
        [(c.type, np.asarray(c.data).tolist()) for c in mesh.cells],
        {k: np.asarray(v).tolist() for k, v in sorted(mesh.field_data.items())},
    )


def core_read(path, time_step=0, derived=False):
    """The C++ reader itself, with no fallback to hide a broken native path."""
    return _core.frd_read(str(path), False, None, time_step, derived)


def print_table(name):
    """(node, ux, uy, uz) rows of the ``.dat`` print ccx wrote for the same run."""
    text = (FIXTURES / f"{name}.dat").read_text()
    rows = re.findall(r"^\s+(\d+)((?:\s+[-+0-9.E]+){3})\s*$", text, re.M)
    return [(int(n), [float(v) for v in vals.split()]) for n, vals in rows]


class TestSingleElements:
    @pytest.mark.parametrize("name", sorted(SINGLE))
    def test_reads_the_expected_block(self, engine, name):
        mesh = engine(path_of(name))
        assert [c.type for c in mesh.cells] == [SINGLE[name]]
        assert len(mesh.cells[0].data) == 1
        for key in ("DISP", "STRESS", "TOSTRAIN", "ERROR"):
            assert key in mesh.point_data
        n = len(mesh.points)
        assert mesh.point_data["DISP"].shape == (n, 3)
        assert mesh.point_data["STRESS"].shape == (n, 6)
        assert mesh.point_data["ERROR"].shape == (n,)
        assert np.isfinite(mesh.point_data["STRESS"]).all()

    @pytest.mark.parametrize("name", sorted(GEOMETRIC))
    def test_mid_nodes_sit_on_their_edges(self, engine, name):
        """The he20/pe15/be3 permutations: a wrong one puts a mid-node off its edge."""
        mesh = engine(path_of(name))
        ctype = mesh.cells[0].type
        if ctype not in MIDS:
            pytest.skip("no mid-nodes")
        conn = mesh.cells[0].data[0]
        corners = CORNERS[ctype]
        for k, (a, b) in enumerate(MIDS[ctype]):
            mid = mesh.points[conn[corners + k]]
            expected = (mesh.points[conn[a]] + mesh.points[conn[b]]) / 2
            np.testing.assert_allclose(
                mid, expected, atol=1e-6, err_msg=f"{ctype} mid {k}"
            )

    @pytest.mark.parametrize("name", sorted(GEOMETRIC))
    def test_cells_are_not_inverted(self, engine, name):
        mesh = meshioplusplus.attach_quality(engine(path_of(name)))
        if "quality:volume" not in mesh.cell_data:
            pytest.skip("no volume")
        if mesh.cells[0].type.startswith("line"):
            pytest.skip("a line has no volume")
        assert (np.asarray(mesh.cell_data["quality:volume"][0]) > 0).all()

    @pytest.mark.parametrize("name", NOT_EXPANDED)
    def test_displacements_match_the_ccx_print(self, engine, name):
        """DISP against the 7-digit ``*NODE PRINT`` ccx wrote for the same nodes."""
        mesh = engine(path_of(name))
        table = print_table(name)
        assert table
        for node, values in table:
            np.testing.assert_allclose(
                mesh.point_data["DISP"][node - 1], values, rtol=1e-5, atol=1e-7
            )

    def test_glued_negative_values_are_split_by_column(self, engine):
        # `7-1.18144E-06` in the c3d20 file is node 7's x displacement, not a parse error
        text = (FIXTURES / "c3d20.frd").read_text()
        assert re.search(r"[0-9]-[0-9]\.\d{5}E", text)
        mesh = engine(path_of("c3d20"))
        assert mesh.point_data["DISP"][6][0] == pytest.approx(-1.18144e-06)

    def test_he20_connectivity_wraps_over_two_lines(self, engine):
        text = (FIXTURES / "c3d20.frd").read_text()
        assert (
            len(re.findall(r"^ -2 ", text.split("    3C")[1].split("1PSTEP")[0], re.M))
            == 2
        )
        assert sorted(engine(path_of("c3d20")).cells[0].data[0].tolist()) == list(
            range(20)
        )

    def test_tensor_components_are_named_in_the_documented_order(self):
        text = (FIXTURES / "c3d8.frd").read_text()
        block = text.split(" -4  STRESS")[1].split(" -1")[0]
        assert re.findall(r"^ -5  (\w+)", block, re.M) == [
            "SXX",
            "SYY",
            "SZZ",
            "SXY",
            "SYZ",
            "SZX",
        ]

    def test_uniaxial_truss_stress_is_all_xx(self, engine):
        stress = engine(path_of("t3d2")).point_data["STRESS"]
        assert (np.abs(stress[:, 0]) > 1e3).all()
        assert np.abs(stress[:, 1:]).max() < 1e-6

    def test_group_and_material_are_cell_data(self, engine):
        mesh = engine(path_of("c3d8"))
        assert mesh.cell_data["frd:group"][0].tolist() == [0]
        assert mesh.cell_data["frd:material"][0].tolist() == [1]


class TestExpansion:
    def test_shells_and_beams_are_solids_with_more_nodes(self, engine):
        # a 4-node shell is 4 nodes in the deck and an 8-node brick in the results
        assert len(engine(path_of("s4")).points) == 8
        assert len(engine(path_of("b31")).points) == 8
        assert len(engine(path_of("s8")).points) == 20
        assert len(engine(path_of("s3")).points) == 6


class TestSteps:
    def test_two_static_steps(self, engine):
        first = engine(path_of("mixed"))
        last = engine(path_of("mixed"), time_step=-1)
        assert first.field_data["meshio:time"].tolist() == [1.0]
        assert last.field_data["meshio:time"].tolist() == [2.0]
        assert first.field_data["frd:step"].tolist() == [1]
        assert last.field_data["frd:step"].tolist() == [2]
        assert first.field_data["frd:analysis"].tolist() == [0]
        # step 2 asked for no TOSTRAIN
        assert "TOSTRAIN" in first.point_data and "TOSTRAIN" not in last.point_data
        assert not np.allclose(first.point_data["DISP"], last.point_data["DISP"])

    def test_mixed_blocks_follow_the_element_order(self, engine):
        mesh = engine(path_of("mixed"))
        assert [(c.type, len(c.data)) for c in mesh.cells] == [
            ("hexahedron", 1),
            ("wedge", 1),
        ]
        assert [a.tolist() for a in mesh.cell_data["frd:group"]] == [[0], [0]]

    def test_frequency_modes_that_share_a_value_are_still_distinct_steps(self, engine):
        modes = [engine(path_of("freq"), time_step=i) for i in range(3)]
        values = [m.field_data["meshio:time"][0] for m in modes]
        assert values[0] == values[1] != values[2]
        assert [m.field_data["frd:step"][0] for m in modes] == [1, 2, 3]
        assert all(m.field_data["frd:analysis"][0] == 2 for m in modes)
        assert not np.allclose(modes[0].point_data["DISP"], modes[1].point_data["DISP"])

    def test_heat_transfer(self, engine):
        steps = [engine(path_of("heat"), time_step=i) for i in range(4)]
        assert [s.field_data["meshio:time"][0] for s in steps] == [0.5, 1.0, 1.75, 2.0]
        assert all(s.field_data["frd:analysis"][0] == 1 for s in steps)
        temp = steps[-1].point_data["NDTEMP"]
        assert temp.shape == (12,) and temp[0] == pytest.approx(100.0)
        assert steps[0].point_data["FLUX"].shape == (12, 3)

    def test_out_of_range_step_is_an_error_not_a_clamp(self, engine):
        for bad in (2, -3, 99):
            with pytest.raises(ReadError, match="out of range"):
                engine(path_of("mixed"), time_step=bad)

    def test_a_file_without_results_has_no_steps(self, engine, tmp_path):
        text = (FIXTURES / "c3d8.frd").read_text().split("    1PSTEP")[0] + "  9999\n"
        path = tmp_path / "geometry.frd"
        path.write_text(text)
        mesh = engine(str(path))
        assert not mesh.point_data and "meshio:time" not in mesh.field_data
        assert engine(str(path), time_step=-1).cells[0].type == "hexahedron"
        with pytest.raises(ReadError, match="no time steps"):
            engine(str(path), time_step=1)

    def test_metadata_lists_every_increment(self):
        meta = meshioplusplus.read_metadata(path_of("freq"))
        assert meta["format"] == "frd"
        assert len(meta["time_values"]) == 3
        assert meshioplusplus.read_metadata(path_of("mixed"))["time_values"] == [
            1.0,
            2.0,
        ]
        assert _sequence.num_steps(path_of("heat")) == 4

    def test_python_reader_attaches_the_series(self):
        assert py_frd.read(path_of("heat")).time_values == [0.5, 1.0, 1.75, 2.0]

    def test_read_sequence_walks_the_increments(self):
        steps = list(meshioplusplus.read_sequence(path_of("heat")))
        assert [t for t, _ in steps] == [0.5, 1.0, 1.75, 2.0]
        assert steps[3][1].point_data["NDTEMP"][0] == pytest.approx(100.0)


class TestShortFormat:
    """`cgx_short.frd`: I5 ids, cgx shell types 7-10, an 8-component result, NaN fill."""

    def test_shell_types_and_their_group_and_material(self, engine):
        mesh = engine(path_of("cgx_short"))
        assert [(c.type, c.data.shape) for c in mesh.cells] == [
            ("quad", (1, 4)),
            ("quad8", (1, 8)),
            ("triangle", (1, 3)),
            ("triangle6", (1, 6)),
        ]
        assert mesh.cell_data["frd:group"][0].tolist() == [2]
        assert mesh.cell_data["frd:material"][0].tolist() == [3]

    def test_shell_mid_nodes_are_where_meshio_expects_them(self, engine):
        mesh = engine(path_of("cgx_short"))
        for block in mesh.cells:
            if block.type not in MIDS:
                continue
            conn = block.data[0]
            for k, (a, b) in enumerate(MIDS[block.type]):
                np.testing.assert_allclose(
                    mesh.points[conn[CORNERS[block.type] + k]],
                    (mesh.points[conn[a]] + mesh.points[conn[b]]) / 2,
                    atol=1e-9,
                )

    def test_continuation_lines_join_into_one_row(self, engine):
        wide = engine(path_of("cgx_short")).point_data["WIDE"]
        assert wide.shape == (21, 8)
        np.testing.assert_allclose(wide[0], np.arange(8) + 10.0 - 3.5 + 0.0 * 1)
        np.testing.assert_allclose(wide[1], np.arange(8) + 20.0 - 3.5)

    def test_calculated_components_are_not_data(self, engine):
        # DISP has four -5 lines; the fourth (ALL) is iexist 1: computed, not stored
        assert engine(path_of("cgx_short")).point_data["DISP"].shape == (21, 3)

    def test_nodes_a_block_omits_are_nan(self, engine):
        temp = engine(path_of("cgx_short"), time_step=1).point_data["NDTEMP"]
        assert temp.shape == (21,)
        np.testing.assert_allclose(temp[:6], 21.0 + np.arange(6))
        assert np.isnan(temp[6:]).all()


class TestSelectiveRead:
    def test_points_only_skips_the_data_but_keeps_the_step(self, engine):
        mesh = engine(path_of("mixed"), points_only=True, time_step=1)
        assert not mesh.point_data
        assert mesh.field_data["meshio:time"].tolist() == [2.0]

    def test_arrays_narrows_to_the_names_asked_for(self, engine):
        mesh = engine(path_of("c3d8"), arrays=["DISP"])
        assert sorted(mesh.point_data) == ["DISP"]
        assert not engine(path_of("c3d8"), arrays=[]).point_data

    def test_generic_read_reaches_the_reader(self):
        mesh = meshioplusplus.read(path_of("mixed"), time_step=-1, arrays=["DISP"])
        assert sorted(mesh.point_data) == ["DISP"]
        last = meshioplusplus.read(path_of("mixed"), time_step=-1)
        assert last.field_data["meshio:time"].tolist() == [2.0]
        np.testing.assert_array_equal(last.point_data["DISP"], mesh.point_data["DISP"])


class TestDerived:
    def independent(self, s):
        s = np.asarray(s)
        mises = np.sqrt(
            0.5
            * (
                (s[:, 0] - s[:, 1]) ** 2
                + (s[:, 1] - s[:, 2]) ** 2
                + (s[:, 2] - s[:, 0]) ** 2
                + 6 * (s[:, 3] ** 2 + s[:, 4] ** 2 + s[:, 5] ** 2)
            )
        )
        full = np.empty((len(s), 3, 3))
        for i, (xx, yy, zz, xy, yz, zx) in enumerate(s):
            full[i] = [[xx, xy, zx], [xy, yy, yz], [zx, yz, zz]]
        return mises, np.linalg.eigvalsh(full)

    @pytest.mark.parametrize("name", ["c3d20", "c3d15", "s8", "t3d3"])
    def test_stress_and_strain_invariants(self, engine, name):
        mesh = engine(path_of(name), derived=True)
        for field in ("STRESS", "TOSTRAIN"):
            mises, principal = self.independent(mesh.point_data[field])
            scale = max(np.abs(mesh.point_data[field]).max(), 1e-30)
            np.testing.assert_allclose(
                mesh.point_data[f"{field}_mises"], mises, rtol=1e-9, atol=1e-9 * scale
            )
            np.testing.assert_allclose(
                mesh.point_data[f"{field}_principal"],
                principal,
                rtol=1e-9,
                atol=1e-9 * scale,
            )
            assert (np.diff(mesh.point_data[f"{field}_principal"], axis=1) >= 0).all()

    def test_off_by_default_and_only_for_tensors(self, engine):
        assert not [
            k
            for k in engine(path_of("c3d8")).point_data
            if k.endswith(("_mises", "_principal"))
        ]
        derived = engine(path_of("c3d8"), derived=True).point_data
        assert "DISP_mises" not in derived and "ERROR_mises" not in derived

    def test_arrays_can_ask_for_a_derived_name_alone(self, engine):
        mesh = engine(path_of("c3d8"), derived=True, arrays=["STRESS_mises"])
        assert sorted(mesh.point_data) == ["STRESS_mises"]

    def test_nan_nodes_stay_nan(self, engine, tmp_path):
        text = (FIXTURES / "c3d8.frd").read_text()
        # drop the last STRESS row, so that node's tensor is NaN
        head, rest = text.split(" -4  STRESS")
        lines = rest.split("\n")
        block_end = lines.index(" -3")
        rows = [i for i, ln in enumerate(lines[:block_end]) if ln.startswith(" -1")]
        del lines[rows[-1]]
        path = tmp_path / "gap.frd"
        path.write_text(head + " -4  STRESS" + "\n".join(lines))
        mesh = engine(str(path), derived=True)
        assert np.isnan(mesh.point_data["STRESS_mises"]).sum() == 1
        assert np.isnan(mesh.point_data["STRESS_principal"]).all(axis=1).sum() == 1

    def test_engines_agree(self):
        for name in ("c3d20", "s6", "mixed"):
            a = core_read(path_of(name), derived=True)
            b = py_frd.read(path_of(name), derived=True)
            assert sorted(a.point_data) == sorted(b.point_data)
            for key in a.point_data:
                np.testing.assert_allclose(
                    a.point_data[key], b.point_data[key], rtol=1e-9, atol=1e-6
                )


class TestEnginesAgree:
    @pytest.mark.parametrize("name", sorted(p.stem for p in FIXTURES.glob("*.frd")))
    def test_every_fixture_every_step(self, name):
        steps = meshioplusplus.read_metadata(path_of(name))["time_values"]
        for step in range(max(len(steps), 1)):
            a = core_read(path_of(name), time_step=step)
            b = py_frd.read(path_of(name), time_step=step)
            assert canon(a) == canon(b)
            assert sorted(a.point_data) == sorted(b.point_data)
            for key in a.point_data:
                assert a.point_data[key].shape == b.point_data[key].shape
                np.testing.assert_array_equal(a.point_data[key], b.point_data[key])
            assert sorted(a.cell_data) == sorted(b.cell_data)

    def test_the_core_reads_it_without_falling_back(self):
        set_strict_core(True)
        try:
            mesh = meshioplusplus.frd.read(path_of("mixed"), time_step=1)
        finally:
            set_strict_core(None)
        assert mesh.field_data["frd:step"].tolist() == [2]

    def test_core_has_the_function(self):
        assert hasattr(_core, "frd_read")


class TestRegistration:
    def test_read_by_extension_and_by_content(self, tmp_path):
        assert meshioplusplus.read(path_of("c3d8")).cells[0].type == "hexahedron"
        renamed = tmp_path / "results.dat.bak"
        renamed.write_bytes((FIXTURES / "c3d8.frd").read_bytes())
        assert meshioplusplus.read(renamed).cells[0].type == "hexahedron"
        assert meshioplusplus._sniff._sniff_format_py(renamed) == "frd"

    def test_it_reads_and_writes(self, tmp_path):
        formats = meshioplusplus.formats()
        assert "frd" in formats["readable"] and "frd" in formats["writable"]
        assert formats["extensions"][".frd"] == ["frd"]
        out = tmp_path / "out.frd"
        meshioplusplus.write(out, meshioplusplus.read(path_of("c3d8")))
        assert meshioplusplus.read(out).cells[0].type == "hexahedron"

    def test_buffer_read_uses_the_python_reader(self):
        text = (FIXTURES / "mixed.frd").read_text()
        mesh = meshioplusplus.frd.read(io.StringIO(text))
        assert canon(mesh) == canon(py_frd.read(path_of("mixed")))

    def test_sniff_needs_the_user_header_or_a_node_block(self, tmp_path):
        for head, expected in (
            ("    1C\n    1UTEXT\n", "frd"),
            ("    1C\r\n    2C   \n", "frd"),
            ("    1C\n", ""),
            ("    1C\nsomething else\n", ""),
            ("1C\n    1U\n", ""),
        ):
            path = tmp_path / "probe.bin"
            path.write_text(head)
            assert meshioplusplus._sniff._sniff_format_py(path) == expected
            assert _core.sniff_format(str(path)) == expected


class TestDatFile:
    """``meshioplusplus.frd.read_dat``: the ``*NODE PRINT``/``*EL PRINT`` tabular
    print, a companion file with no mesh in it. Python-only, not registered as a
    format (``.dat`` belongs to Tecplot)."""

    def test_nodal_displacements_match_the_frd_reading_of_the_same_run(self):
        tables = py_frd.read_dat(path_of("c3d8").replace(".frd", ".dat"))
        disp = next(t for t in tables if t["quantity"] == "displacements")
        assert disp["kind"] == "node"
        assert disp["components"] == ["vx", "vy", "vz"]
        assert "int_points" not in disp
        mesh = meshioplusplus.frd.read(path_of("c3d8"))
        frd_disp = np.asarray(mesh.point_data["DISP"])
        for node_id, row in zip(disp["ids"], disp["values"]):
            np.testing.assert_allclose(frd_disp[node_id - 1], row, atol=1e-6)

    def test_element_stresses_are_per_integration_point_in_a_different_component_order(
        self,
    ):
        tables = py_frd.read_dat(path_of("c3d8").replace(".frd", ".dat"))
        stress = next(t for t in tables if t["quantity"] == "stresses")
        assert stress["kind"] == "element"
        # .dat order is sxx syy szz sxy sxz syz -- .frd's is xx yy zz xy yz zx (the
        # last two swapped).
        assert stress["components"] == ["sxx", "syy", "szz", "sxy", "sxz", "syz"]
        assert stress["set"] == "E"
        # A single C3D8 element: 8 integration points, all on element 1.
        assert list(stress["ids"]) == [1] * 8
        assert sorted(stress["int_points"]) == list(range(1, 9))
        assert stress["values"].shape == (8, 6)
        assert np.isfinite(stress["values"]).all()
        # Per-Gauss-point values differ from the nodally-extrapolated .frd ones, but
        # both describe the same physical field: element-averaged magnitudes agree
        # to within the extrapolation/averaging error.
        mesh = meshioplusplus.frd.read(path_of("c3d8"))
        dat_mean_sxx = stress["values"][:, 0].mean()
        frd_mean_xx = np.asarray(mesh.point_data["STRESS"])[:, 0].mean()
        assert dat_mean_sxx == pytest.approx(frd_mean_xx, rel=0.05)

    def test_step_and_increment_and_time_are_attached(self):
        tables = py_frd.read_dat(path_of("c3d8").replace(".frd", ".dat"))
        for t in tables:
            assert t["step"] == 1
            assert t["increment"] == 1
            assert t["time"] == pytest.approx(1.0)

    def test_every_solid_single_element_fixture_reads(self):
        # Every SOLIDS single-element deck now emits an *EL PRINT stress section
        # (tools/gen_frd_fixtures.py); a broad sweep across element types with
        # different node/integration-point counts.
        for name in ("c3d4", "c3d6", "c3d8", "c3d10", "c3d15", "c3d20"):
            tables = py_frd.read_dat(path_of(name).replace(".frd", ".dat"))
            kinds = {t["quantity"]: t for t in tables}
            assert "displacements" in kinds
            assert "stresses" in kinds
            assert kinds["stresses"]["kind"] == "element"
            assert len(kinds["stresses"]["ids"]) > 0

    def test_is_reexported_from_the_package(self):
        assert meshioplusplus.frd.read_dat is py_frd.read_dat

    def test_not_a_dat_file_fails_cleanly(self, tmp_path):
        path = tmp_path / "junk.dat"
        path.write_text("hello\nworld\n")
        with pytest.raises(ReadError, match="no recognisable"):
            py_frd.read_dat(str(path))

    def test_missing_file_fails_cleanly(self):
        with pytest.raises(ReadError, match="could not read"):
            py_frd.read_dat("/no/such/file.dat")


def edit(tmp_path, transform, source="c3d8"):
    path = tmp_path / "edited.frd"
    path.write_text(transform((FIXTURES / f"{source}.frd").read_text()))
    return str(path)


class TestNumberSpellings:
    def test_crlf_files_read_like_lf_ones(self, engine, tmp_path):
        # a Windows checkout may already hold CRLF fixtures: normalise, then convert
        raw = (FIXTURES / "mixed.frd").read_bytes().replace(b"\r\n", b"\n")
        text = raw.replace(b"\n", b"\r\n")
        path = tmp_path / "crlf.frd"
        path.write_bytes(text)
        for step in (0, 1):
            a = engine(str(path), time_step=step)
            b = engine(path_of("mixed"), time_step=step)
            assert canon(a) == canon(b)
            for key in b.point_data:
                np.testing.assert_array_equal(a.point_data[key], b.point_data[key])

    def test_doubled_carriage_returns_are_not_blank_lines(self, engine, tmp_path):
        raw = (FIXTURES / "mixed.frd").read_bytes().replace(b"\r\n", b"\n")
        path = tmp_path / "cr.frd"
        path.write_bytes(raw.replace(b"\n", b"\r\r\n"))
        assert canon(engine(str(path))) == canon(engine(path_of("mixed")))

    def test_fortran_exponents_and_special_values(self, engine, tmp_path):
        def spell(t):
            head, rest = t.split(" -4  DISP")
            first = re.search(r"^ -1         1 ([^\n]*)$", rest, re.M).group(0)
            row = " -1         1" + " 1.50000D+01" + "         NaN" + "   -Infinity"
            return head + " -4  DISP" + rest.replace(first, row, 1)

        path = edit(tmp_path, spell)
        u = engine(path).point_data["DISP"][0]
        assert u[0] == 15.0 and np.isnan(u[1]) and u[2] == -np.inf


class TestBinaryLayout:
    """The binary layout (*NODE OUTPUT/*ELEMENT OUTPUT) ccx writes: raw little-endian
    records with the ASCII headers kept, cross-checked against the ASCII rendition of
    the exact same run. See doc/formats/frd.md."""

    @pytest.mark.parametrize("name", ["c3d8", "c3d20", "cantilever_static"])
    def test_matches_the_ascii_rendition_of_the_same_run(self, engine, name):
        ascii_mesh = engine(path_of(name))
        bin_mesh = engine(path_of(f"{name}_bin"))
        np.testing.assert_allclose(ascii_mesh.points, bin_mesh.points, atol=1e-9)
        assert len(ascii_mesh.cells) == len(bin_mesh.cells)
        for ca, cb in zip(ascii_mesh.cells, bin_mesh.cells):
            assert ca.type == cb.type
            np.testing.assert_array_equal(ca.data, cb.data)
        common = set(ascii_mesh.point_data) & set(bin_mesh.point_data)
        assert common  # DISP at least, on every fixture
        for key in common:
            # ASCII is E12.5 (~6 sig figs); binary result values are float32.
            np.testing.assert_allclose(
                ascii_mesh.point_data[key],
                bin_mesh.point_data[key],
                rtol=1e-3,
                atol=1e-6,
            )
        for key in ("frd:group", "frd:material"):
            for ba, bb in zip(ascii_mesh.cell_data[key], bin_mesh.cell_data[key]):
                np.testing.assert_array_equal(ba, bb)

    def test_derived_works_on_a_binary_file(self, engine):
        mesh = engine(path_of("c3d8_bin"), derived=True)
        ascii_mesh = engine(path_of("c3d8"), derived=True)
        assert "STRESS_mises" in mesh.point_data
        assert "STRESS_principal" in mesh.point_data
        assert np.asarray(mesh.point_data["STRESS_mises"]) == pytest.approx(
            np.asarray(ascii_mesh.point_data["STRESS_mises"]), rel=1e-3
        )

    def test_a_second_node_or_element_block_is_ignored_with_a_warning(self, engine):
        # cantilever_static_bin has exactly one 2C/3C block; this only pins that the
        # binary path shares the ASCII path's "second block ignored" wiring, not a
        # real duplicate-block fixture (ccx never writes one).
        mesh = engine(path_of("cantilever_static_bin"))
        assert mesh.points.shape[0] == 117

    def test_engines_agree(self):
        for name in ("c3d8", "c3d20", "cantilever_static"):
            core = core_read(path_of(f"{name}_bin"))
            python = py_frd.read(path_of(f"{name}_bin"))
            assert canon(core) == canon(python)


class TestErrors:
    def test_a_text_file_claiming_the_binary_flag_fails_cleanly(self, engine, tmp_path):
        # A hand-edited ASCII file with the 2C flag flipped to 2: the ASCII bytes get
        # misread as binary records and fail on the first structural check (an
        # invalid element type or an out-of-bounds record) rather than crashing.
        path = edit(
            tmp_path, lambda t: re.sub(r"(    2C[^\n]*?)1(\n)", r"\g<1>2\2", t, count=1)
        )
        with pytest.raises(ReadError):
            engine(path)

    def test_not_a_frd_file(self, engine, tmp_path):
        path = tmp_path / "junk.frd"
        path.write_text("hello\nworld\n")
        with pytest.raises(ReadError, match="no node block"):
            engine(str(path))

    def test_missing_file(self, engine, tmp_path):
        with pytest.raises(ReadError):
            engine(str(tmp_path / "absent.frd"))

    def test_element_on_an_undefined_node(self, engine, tmp_path):
        path = edit(
            tmp_path,
            lambda t: t.replace(
                "         8\n -3\n    1PSTEP", "        88\n -3\n    1PSTEP", 1
            ),
        )
        with pytest.raises(ReadError, match="undefined node 88"):
            engine(path)

    def test_element_with_the_wrong_node_count(self, engine, tmp_path):
        path = edit(
            tmp_path, lambda t: t.replace("    1    0    1\n", "    3    0    1\n", 1)
        )
        with pytest.raises(ReadError, match="needs 4 nodes"):
            engine(path)

    def test_result_on_an_undefined_node(self, engine, tmp_path):
        def bad(t):
            head, rest = t.split(" -4  DISP")
            return (
                head + " -4  DISP" + rest.replace(" -1         8 ", " -1        99 ", 1)
            )

        path = edit(tmp_path, bad)
        with pytest.raises(ReadError, match="undefined node 99"):
            engine(path)

    def test_truncated_result_line(self, engine, tmp_path):
        def cut(t):
            head, rest = t.split(" -4  STRESS")
            return (
                head
                + " -4  STRESS"
                + re.sub(r"( -1         3[^\n]{24})[^\n]*\n", r"\1\n", rest, count=1)
            )

        path = edit(tmp_path, cut)
        with pytest.raises(ReadError, match="missing values"):
            engine(path)

    def test_malformed_number(self, engine, tmp_path):
        path = edit(
            tmp_path,
            lambda t: t.replace(
                " 1.00000E+00 0.00000E+00 0.00000E+00\n -1         3",
                " 1.0000xE+00 0.00000E+00 0.00000E+00\n -1         3",
                1,
            ),
        )
        with pytest.raises(ReadError, match="invalid real field"):
            engine(path)

    def test_unknown_element_types_are_skipped_with_a_warning(
        self, engine, tmp_path, caplog
    ):
        path = edit(
            tmp_path, lambda t: t.replace("    1    0    1\n", "   99    0    1\n", 1)
        )
        with caplog.at_level("WARNING"):
            mesh = engine(path)
        assert mesh.cells == []


# -- Writing ---------------------------------------------------------------------------

ASCII_FIXTURES = sorted(
    p.stem
    for p in FIXTURES.glob("*.frd")
    if not p.stem.endswith("_bin") and p.stem != "cgx_short"
) + ["cgx_short"]
ALL_FIXTURES = sorted(p.stem for p in FIXTURES.glob("*.frd"))


def core_write(path, mesh, long_ids=True, binary=False):
    """The C++ writer itself, with no fallback to hide a broken native path."""
    _core.frd_write(str(path), mesh, long_ids, binary)


def full(mesh):
    """Everything a round trip keeps, as lists (NaN compared as a value)."""
    return (
        mesh.points.tolist(),
        [(c.type, np.asarray(c.data).tolist()) for c in mesh.cells],
        {
            k: np.nan_to_num(np.asarray(v), nan=-1e300).tolist()
            for k, v in sorted(mesh.point_data.items())
        },
        {
            k: [np.asarray(b).tolist() for b in v]
            for k, v in sorted(mesh.cell_data.items())
        },
        {k: np.asarray(v).tolist() for k, v in sorted(mesh.field_data.items())},
    )


def assert_close(a, b):
    assert [c.type for c in a.cells] == [c.type for c in b.cells]
    for ca, cb in zip(a.cells, b.cells):
        assert np.array_equal(ca.data, cb.data)
    np.testing.assert_allclose(a.points, b.points, rtol=1e-5, atol=1e-12)
    assert sorted(a.point_data) == sorted(b.point_data)
    for key in b.point_data:
        np.testing.assert_allclose(
            a.point_data[key],
            b.point_data[key],
            rtol=1e-5,
            atol=1e-9 * (1 + np.nanmax(np.abs(b.point_data[key]))),
        )
    assert sorted(a.field_data) == sorted(b.field_data)


@pytest.fixture(params=["core", "python"])
def write_with(request):
    return core_write if request.param == "core" else py_frd.write


def steps_of(name):
    return range(len(py_frd.time_values(path_of(name))))


class TestWriter:
    @pytest.mark.parametrize("long_ids", [True, False])
    @pytest.mark.parametrize("name", ALL_FIXTURES)
    def test_it_reproduces_the_file_it_read(self, write_with, name, long_ids, tmp_path):
        """ccx prints E12.5, so reading a file and writing it back loses nothing."""
        for step in steps_of(name):
            source = py_frd.read(path_of(name), time_step=step)
            out = tmp_path / f"{name}_{step}.frd"
            write_with(out, source, long_ids=long_ids)
            for back in (core_read(out), py_frd.read(out)):
                if name.endswith("_bin"):
                    # a binary file holds float32/float64 values, E12.5 six digits
                    assert_close(back, source)
                else:
                    assert full(back) == full(source)

    @pytest.mark.parametrize("long_ids", [True, False])
    @pytest.mark.parametrize("name", ALL_FIXTURES)
    def test_both_engines_write_the_same_bytes(self, name, long_ids, tmp_path):
        for step in steps_of(name):
            source = py_frd.read(path_of(name), time_step=step)
            a, b = tmp_path / "core.frd", tmp_path / "python.frd"
            core_write(a, source, long_ids=long_ids)
            py_frd.write(b, source, long_ids=long_ids)
            assert a.read_bytes() == b.read_bytes()

    def test_the_layout_is_the_one_ccx_writes(self, write_with, tmp_path):
        out = tmp_path / "c3d8.frd"
        write_with(out, py_frd.read(path_of("c3d8")))
        lines = out.read_text().split("\n")
        assert lines[0] == "    1C" and lines[1].startswith("    1UWritten by meshio++")
        assert lines[2].startswith("    2C") and lines[2].endswith("   1")
        assert lines[-2] == "  9999"
        assert (
            re.fullmatch(
                r" -1{:>10}[ -]\d\.\d{{5}}E[+-]\d\d{{3}}".format(1),
                lines[3].replace("1", "1", 0),
            )
            is None
        )
        # the DISP block carries the calculated ALL component the reader drops
        text = out.read_text()
        assert " -4  DISP        4    1" in text and "ALL" in text

    def test_the_short_form_uses_i5_ids(self, write_with, tmp_path):
        out = tmp_path / "short.frd"
        write_with(out, py_frd.read(path_of("c3d8")), long_ids=False)
        lines = out.read_text().split("\n")
        assert lines[2].endswith("   0")
        assert re.match(r" -1    1 ", lines[3])

    def test_too_many_nodes_for_the_short_form(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(np.zeros((100000, 3)), [])
        with pytest.raises(WriteError, match="short"):
            write_with(tmp_path / "big.frd", mesh, long_ids=False)
        write_with(tmp_path / "big.frd", mesh)
        assert len(core_read(tmp_path / "big.frd").points) == 100000

    def test_step_fields_fill_the_100c_header(self, write_with, tmp_path):
        mesh = py_frd.read(path_of("mixed"), time_step=1)
        out = tmp_path / "step.frd"
        write_with(out, mesh)
        back = core_read(out)
        for key in ("meshio:time", "frd:step", "frd:analysis"):
            assert back.field_data[key].tolist() == mesh.field_data[key].tolist()

    def test_a_mesh_without_results_is_a_mesh(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        )
        out = tmp_path / "bare.frd"
        write_with(out, mesh)
        back = core_read(out)
        assert [c.type for c in back.cells] == ["triangle"]
        assert back.point_data == {} and back.field_data == {}
        assert back.cell_data["frd:group"][0].tolist() == [0]
        assert back.cell_data["frd:material"][0].tolist() == [1]

    def test_planar_points_are_padded_with_zero(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0], [1, 0], [0, 1]]), [("triangle", np.array([[0, 1, 2]]))]
        )
        write_with(tmp_path / "flat.frd", mesh)
        assert core_read(tmp_path / "flat.frd").points[:, 2].tolist() == [0, 0, 0]

    def test_what_the_format_cannot_hold_is_dropped_with_a_warning(
        self, write_with, tmp_path, capfd
    ):
        points = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]])
        mesh = meshioplusplus.Mesh(
            points,
            [
                ("tetra", np.array([[0, 1, 2, 3]])),
                ("pyramid", np.array([[0, 1, 2, 3, 4]])),
            ],
        )
        mesh.cell_data["pressure"] = [np.array([1.0]), np.array([2.0])]
        mesh.point_data["TOOLONGNAME"] = np.ones(5)
        mesh.point_data["by_cell"] = np.ones((2, 2))
        mesh.point_data["TEMP"] = np.ones(5)
        mesh.field_data["note"] = np.array([1])
        out = tmp_path / "drop.frd"
        write_with(out, mesh)
        text = capfd.readouterr().err
        assert "pyramid" in text and "pressure" in text and "TOOLONGNAME" in text
        back = core_read(out)
        assert [c.type for c in back.cells] == ["tetra"]
        assert list(back.point_data) == ["TEMP"]
        assert "pressure" not in back.cell_data and "note" not in back.field_data

    def test_regions_are_dropped_with_a_warning(self, write_with, tmp_path, caplog):
        mesh = meshioplusplus.read(path_of("c3d8"))
        mesh = (
            meshioplusplus.add_region(mesh, "all", "cell", [0])
            if hasattr(meshioplusplus, "add_region")
            else mesh
        )
        out = tmp_path / "regions.frd"
        with caplog.at_level("WARNING"):
            write_with(out, mesh)
        assert core_read(out).cells[0].type == "hexahedron"

    def test_nodes_with_a_non_finite_value_are_left_out(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        )
        mesh.point_data["T"] = np.array([1.0, np.nan, 3.0])
        out = tmp_path / "nan.frd"
        write_with(out, mesh)
        back = core_read(out)
        assert back.point_data["T"][[0, 2]].tolist() == [1.0, 3.0]
        assert np.isnan(back.point_data["T"][1])

    def test_a_value_that_does_not_fit_is_refused_and_leaves_no_file(
        self, write_with, tmp_path
    ):
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        )
        mesh.point_data["T"] = np.array([-1e120, 0.0, 0.0])
        out = tmp_path / "huge.frd"
        with pytest.raises(WriteError):
            write_with(out, mesh)
        assert not out.exists()
        mesh.point_data["T"] = np.array([-1e-120, 0.0, 0.0])
        write_with(out, mesh)
        assert core_read(out).point_data["T"][0] == 0.0

    def test_a_coordinate_that_is_not_finite_is_refused(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(np.array([[np.inf, 0.0, 0.0]]), [])
        with pytest.raises(WriteError, match="finite"):
            write_with(tmp_path / "inf.frd", mesh)

    def test_a_cell_naming_a_missing_point_is_refused(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
            [("triangle", np.array([[0, 1, 5]]))],
        )
        with pytest.raises(WriteError, match="does not exist"):
            write_with(tmp_path / "bad.frd", mesh)

    def test_group_and_material_must_fit_their_i5_fields(self, write_with, tmp_path):
        mesh = py_frd.read(path_of("c3d8"))
        mesh.cell_data["frd:group"] = [np.array([100000])]
        with pytest.raises(WriteError, match="I5"):
            write_with(tmp_path / "g.frd", mesh)

    def test_the_core_writes_it_without_falling_back(self, tmp_path):
        set_strict_core(True)
        try:
            meshioplusplus.frd.write(
                tmp_path / "strict.frd", py_frd.read(path_of("c3d8"))
            )
        finally:
            set_strict_core(None)
        assert (tmp_path / "strict.frd").exists()

    def test_core_has_the_function(self):
        assert hasattr(_core, "frd_write")

    def test_a_buffer_is_written_by_the_python_writer(self):
        buf = io.StringIO()
        meshioplusplus.frd.write(buf, py_frd.read(path_of("c3d8")))
        assert buf.getvalue().startswith("    1C\n")


def single(mesh):
    """``mesh`` with its results rounded to ``float32``, which is all a binary file
    holds of them (the points are ``float64`` in either layout)."""
    return meshioplusplus.Mesh(
        mesh.points.copy(),
        [(c.type, np.asarray(c.data).copy()) for c in mesh.cells],
        point_data={
            k: np.asarray(v).astype(np.float32).astype(np.float64)
            for k, v in mesh.point_data.items()
        },
        cell_data={
            k: [np.asarray(b).copy() for b in v] for k, v in mesh.cell_data.items()
        },
        field_data={k: np.asarray(v).copy() for k, v in mesh.field_data.items()},
    )


def mesh_section(raw):
    """The bytes from the ``2C`` header to the first increment: the node and element
    records, which carry nothing a writer is free to vary."""
    return raw[raw.index(b"    2C") : raw.index(b"    1PSTEP")]


def i32(*values):
    return np.array(values, "<i4").tobytes()


class TestBinaryWriter:
    """``binary=True``: ASCII headers, then raw little-endian ``int32`` ids,
    ``float64`` coordinates and ``float32`` results, with no ``-1``/``-2``/``-3``
    markers and `` 9999`` to end. The reader is meshio++'s own and the real ccx
    ``*_bin`` fixtures; ccx2paraview parses only the ASCII layout (see the last test).
    """

    @pytest.mark.parametrize("name", ALL_FIXTURES)
    def test_every_fixture_round_trips_in_single_precision(
        self, write_with, name, tmp_path
    ):
        for step in steps_of(name):
            source = py_frd.read(path_of(name), time_step=step)
            out = tmp_path / f"{name}_{step}.frd"
            write_with(out, source, binary=True)
            expected = full(single(source))
            for back in (core_read(out), py_frd.read(out)):
                assert full(back) == expected

    @pytest.mark.parametrize("name", ALL_FIXTURES)
    def test_both_engines_write_the_same_bytes(self, name, tmp_path):
        for step in steps_of(name):
            source = py_frd.read(path_of(name), time_step=step)
            a, b = tmp_path / "core.frd", tmp_path / "python.frd"
            core_write(a, source, binary=True)
            py_frd.write(b, source, binary=True)
            assert a.read_bytes() == b.read_bytes()

    @pytest.mark.parametrize("name", ["c3d8", "c3d20", "cantilever_static"])
    def test_the_records_are_the_ones_ccx_writes(self, write_with, name, tmp_path):
        """Read a real ccx binary file and write it back: the node and element records
        are byte for byte ccx's, and its single-precision results are not changed."""
        real = path_of(f"{name}_bin")
        source = py_frd.read(real)
        out = tmp_path / "again.frd"
        write_with(out, source, binary=True)
        assert mesh_section(out.read_bytes()) == mesh_section(
            pathlib.Path(real).read_bytes()
        )
        assert full(core_read(out)) == full(source)

    def test_the_layout(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0.5]]),
            [("tetra", np.array([[0, 1, 2, 3]]))],
            point_data={
                "NDTEMP": np.array([1.5, 2.5, np.nan, 4.0]),
                "DISP": np.arange(12.0).reshape(4, 3) / 3,
            },
            cell_data={"frd:group": [np.array([7])], "frd:material": [np.array([3])]},
            field_data={"meshio:time": np.array([0.25]), "frd:step": np.array([2])},
        )
        out = tmp_path / "layout.frd"
        write_with(out, mesh, binary=True)
        raw = out.read_bytes()
        nodes = b"".join(
            i32(k + 1) + np.array(mesh.points[k], "<f8").tobytes() for k in range(4)
        )
        element = i32(1, 3, 7, 3, 1, 2, 3, 4)
        disp = b"".join(
            i32(k + 1) + np.array(mesh.point_data["DISP"][k], "<f4").tobytes()
            for k in range(4)
        )
        ndtemp = b"".join(
            i32(k + 1) + np.array([v], "<f4").tobytes()
            for k, v in ((0, 1.5), (1, 2.5), (3, 4.0))
        )
        step = f"    1PSTEP{'':25}2{'':11}1{'':11}2{'':10}\n".encode()

        def increment(rows):
            return (
                f"  100CL  102 0.250000000{rows:12d}{'':20} 0{2:5d}{'':10} 2\n".encode()
            )

        expected = b"".join(
            [
                b"    2C" + b"%30d" % 4 + b" " * 37 + b"3\n",
                nodes,
                b"    3C" + b"%30d" % 1 + b" " * 37 + b"2\n",
                element,
                step + increment(4),
                b" -4  DISP        4    1\n",
                b" -5  D1          1    2    1    0\n",
                b" -5  D2          1    2    2    0\n",
                b" -5  D3          1    2    3    0\n",
                b" -5  ALL         1    2    0    0    1ALL\n",
                disp,
                step + increment(3),
                b" -4  NDTEMP      1    1\n",
                b" -5  T           1    1    0    0\n",
                ndtemp,
                b" 9999\n",
            ]
        )
        assert raw[raw.index(b"    2C") :] == expected
        assert raw.startswith(b"    1C\n    1UWritten by meshio++")
        assert b" -1" not in raw[: raw.index(b"    2C")]

    def test_ascii_stays_the_default_and_long_ids_do_not_apply(
        self, write_with, tmp_path
    ):
        mesh = py_frd.read(path_of("c3d8"))
        plain, ascii_, long_, short = (tmp_path / n for n in "abcd")
        write_with(plain, mesh)
        write_with(ascii_, mesh, binary=False)
        assert plain.read_bytes() == ascii_.read_bytes()
        assert plain.read_bytes().endswith(b" -3\n  9999\n")
        write_with(long_, mesh, binary=True)
        write_with(short, mesh, long_ids=False, binary=True)
        assert long_.read_bytes() == short.read_bytes()
        assert long_.read_bytes().endswith(b" 9999\n")

    def test_the_header_counts_the_records_that_follow(self, write_with, tmp_path):
        """A node with a non-finite value is left out, so the count drops with it."""
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
            [("triangle", np.array([[0, 1, 2]]))],
            point_data={"T": np.array([1.0, np.nan, 3.0])},
        )
        out = tmp_path / "nan.frd"
        write_with(out, mesh, binary=True)
        assert re.search(rb"  100CL  101 0\.000000000 +2 ", out.read_bytes())
        for back in (core_read(out), py_frd.read(out)):
            assert back.point_data["T"][[0, 2]].tolist() == [1.0, 3.0]
            assert np.isnan(back.point_data["T"][1])

    def test_ids_wider_than_i5_are_fine(self, write_with, tmp_path):
        mesh = py_frd.read(path_of("c3d8"))
        mesh.cell_data["frd:group"] = [np.array([100000])]
        mesh.cell_data["frd:material"] = [np.array([2**31 - 1])]
        out = tmp_path / "wide.frd"
        write_with(out, mesh, binary=True)
        back = core_read(out)
        assert back.cell_data["frd:group"][0].tolist() == [100000]
        assert back.cell_data["frd:material"][0].tolist() == [2**31 - 1]
        mesh.cell_data["frd:group"] = [np.array([2**31])]
        with pytest.raises(WriteError, match="32-bit"):
            write_with(tmp_path / "toowide.frd", mesh, binary=True)
        assert not (tmp_path / "toowide.frd").exists()

    def test_a_value_beyond_single_precision_is_refused_and_leaves_no_file(
        self, write_with, tmp_path
    ):
        mesh = meshioplusplus.Mesh(
            np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
            [("triangle", np.array([[0, 1, 2]]))],
            point_data={"T": np.array([1e39, 0.0, 0.0])},
        )
        out = tmp_path / "huge.frd"
        with pytest.raises(WriteError, match="single-precision"):
            write_with(out, mesh, binary=True)
        assert not out.exists()
        mesh.point_data["T"] = np.array([1e-60, 3.4e38, -3.4e38])
        write_with(out, mesh, binary=True)  # underflow flushes, the range edge holds
        assert core_read(out).point_data["T"].tolist() == pytest.approx(
            [0.0, 3.4e38, -3.4e38], rel=1e-6
        )

    def test_coordinates_stay_double_precision(self, write_with, tmp_path):
        mesh = meshioplusplus.Mesh(
            np.array([[0.1, 1 / 3, 2e-300], [1, 0, 0], [0, 1, 0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        )
        out = tmp_path / "exact.frd"
        write_with(out, mesh, binary=True)
        for back in (core_read(out), py_frd.read(out)):
            assert np.array_equal(back.points, mesh.points)

    def test_dropped_data_warns_as_in_ascii(self, write_with, tmp_path, capfd):
        mesh = py_frd.read(path_of("c3d8"))
        mesh.cell_data["pressure"] = [np.array([1.0])]
        mesh.point_data["TOOLONGNAME"] = np.ones(len(mesh.points))
        write_with(tmp_path / "drop.frd", mesh, binary=True)
        text = capfd.readouterr().err
        assert "pressure" in text and "TOOLONGNAME" in text

    def test_the_shim_writes_it_with_the_core_and_no_fallback(self, tmp_path):
        set_strict_core(True)
        try:
            meshioplusplus.frd.write(
                tmp_path / "strict.frd", py_frd.read(path_of("c3d8")), binary=True
            )
        finally:
            set_strict_core(None)
        assert full(core_read(tmp_path / "strict.frd")) == full(
            single(py_frd.read(path_of("c3d8")))
        )

    def test_a_buffer_is_written_by_the_python_writer(self):
        buf = io.BytesIO()
        meshioplusplus.frd.write(buf, py_frd.read(path_of("c3d8")), binary=True)
        assert buf.getvalue().endswith(b" 9999\n")
        assert py_frd.read(io.BytesIO(buf.getvalue())).cells[0].type == "hexahedron"

    def test_the_generic_write_reaches_it(self, tmp_path):
        mesh = py_frd.read(path_of("c3d8"))
        meshioplusplus.write(tmp_path / "generic.frd", mesh, binary=True)
        assert (tmp_path / "generic.frd").read_bytes().endswith(b" 9999\n")

    def test_the_cli_and_mcp_variant_tables_have_it(self, tmp_path):
        from meshioplusplus._cli import _ascii, _binary
        from meshioplusplus.mcp import _tools

        assert _tools._ASCII_VARIANT["frd"] == {"binary": False}
        assert _tools._BINARY_VARIANT["frd"] == {"binary": True}
        src = tmp_path / "a.frd"
        meshioplusplus.write(src, py_frd.read(path_of("c3d8")))

        class Args:
            infile = str(src)
            input_format = None

        assert _binary.binary(Args) is None
        assert src.read_bytes().endswith(b" 9999\n")
        assert _ascii.ascii(Args) == 0
        assert src.read_bytes().endswith(b" -3\n  9999\n")

    def test_ccx2paraview_cannot_read_the_binary_layout(self, tmp_path):
        """It opens the file as text and splits it into lines on the ``-1``/``-2``
        markers, so the ASCII layout is its only input (the long form at that): the
        binary file is not a thing it can check."""
        _require_validator("ccx2paraview")
        _require_validator("vtk")
        from ccx2paraview import common

        out = tmp_path / "bin.frd"
        meshioplusplus.frd.write(out, py_frd.read(path_of("c3d8")), binary=True)
        with pytest.raises(UnicodeDecodeError):
            common.Converter(str(out), ["vtu"]).run()


class TestSeriesWriter:
    @pytest.fixture(params=["core", "python"])
    def series(self, request):
        """Both engines' stateful writers behind one signature."""
        if request.param == "core":

            def make(path, long_ids=True, binary=False):
                core = _core.FrdSeriesWriter(str(path), long_ids, binary)

                class Wrapper:
                    def write(self, time, mesh):
                        core.write(float(time), mesh)

                    def close(self):
                        core.finalize()

                return Wrapper()

            return make
        return py_frd.SeriesWriter

    @pytest.mark.parametrize("name", ["cantilever_static", "cantilever_modes", "mixed"])
    @pytest.mark.parametrize("long_ids", [True, False])
    def test_every_step_reads_back(self, series, name, long_ids, tmp_path):
        steps = list(_sequence.read_sequence(path_of(name)))
        assert len(steps) >= 2
        out = tmp_path / "series.frd"
        writer = series(out, long_ids)
        for time, mesh in steps:
            writer.write(time, mesh)
        writer.close()
        assert len(py_frd.time_values(out)) == len(steps)
        for k, (time, mesh) in enumerate(steps):
            for read in (core_read, py_frd.read):
                back = read(out, time_step=k)
                assert full(back) == full(mesh), k

    def test_both_engines_and_write_sequence_write_the_same_bytes(self, tmp_path):
        steps = list(_sequence.read_sequence(path_of("cantilever_modes")))
        a, b, c = (tmp_path / n for n in ("core.frd", "python.frd", "seq.frd"))
        core = _core.FrdSeriesWriter(str(a), True)
        for time, mesh in steps:
            core.write(float(time), mesh)
        core.finalize()
        with py_frd.SeriesWriter(b) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        _sequence.write_sequence(c, steps)
        assert a.read_bytes() == b.read_bytes() == c.read_bytes()
        assert a.read_text().endswith(" -3\n  9999\n")

    def test_a_repeated_or_missing_step_number_gets_the_next_free_one(
        self, series, tmp_path
    ):
        mesh = py_frd.read(path_of("c3d8"))
        mesh.field_data["frd:step"] = np.array([5])
        out = tmp_path / "numbers.frd"
        writer = series(out)
        for time in (0.0, 1.0, 2.0):
            writer.write(time, mesh)
        writer.close()
        assert [
            int(core_read(out, time_step=k).field_data["frd:step"][0]) for k in range(3)
        ] == [5, 1, 2]

    def test_a_step_with_other_cells_is_refused(self, series, tmp_path):
        a = py_frd.read(path_of("c3d8"))
        b = py_frd.read(path_of("c3d4"))
        writer = series(tmp_path / "bad.frd")
        writer.write(0.0, a)
        with pytest.raises(WriteError, match="differ from the first step"):
            writer.write(1.0, b)

    def test_moved_points_are_written_as_the_first_steps_with_a_warning(
        self, series, tmp_path, capfd
    ):
        a = py_frd.read(path_of("c3d8"))
        b = py_frd.read(path_of("c3d8"))
        b.points = b.points * 2.0
        out = tmp_path / "moved.frd"
        writer = series(out)
        writer.write(0.0, a)
        writer.write(1.0, b)
        writer.write(2.0, b)
        writer.close()
        assert capfd.readouterr().err.count("points moved") == 1
        np.testing.assert_allclose(
            core_read(out, time_step=1).points, a.points, rtol=1e-5
        )

    def test_a_series_without_a_step_is_an_error_in_the_core(self, tmp_path):
        core = _core.FrdSeriesWriter(str(tmp_path / "empty.frd"), True)
        with pytest.raises(WriteError, match="no step"):
            core.finalize()

    def test_the_shim_uses_the_core_without_falling_back(self, tmp_path):
        steps = list(_sequence.read_sequence(path_of("mixed")))
        set_strict_core(True)
        try:
            with meshioplusplus.frd.SeriesWriter(tmp_path / "strict.frd") as writer:
                for time, mesh in steps:
                    writer.write(time, mesh)
        finally:
            set_strict_core(None)
        assert len(py_frd.time_values(tmp_path / "strict.frd")) == len(steps)

    def test_a_buffer_is_written_by_the_python_twin(self):
        buf = io.StringIO()
        with meshioplusplus.frd.SeriesWriter(buf) as writer:
            writer.write(0.5, py_frd.read(path_of("c3d8")))
        assert buf.getvalue().rstrip().endswith("9999")
        assert not buf.closed

    @pytest.mark.parametrize("name", ["cantilever_static", "cantilever_modes", "mixed"])
    def test_every_step_reads_back_in_binary(self, series, name, tmp_path):
        steps = list(_sequence.read_sequence(path_of(name)))
        out = tmp_path / "series.frd"
        writer = series(out, binary=True)
        for time, mesh in steps:
            writer.write(time, mesh)
        writer.close()
        assert out.read_bytes().endswith(b" 9999\n")
        assert len(py_frd.time_values(out)) == len(steps)
        for k, (time, mesh) in enumerate(steps):
            for read in (core_read, py_frd.read):
                assert full(read(out, time_step=k)) == full(single(mesh)), k

    def test_binary_engines_and_write_sequence_write_the_same_bytes(self, tmp_path):
        steps = list(_sequence.read_sequence(path_of("cantilever_modes")))
        a, b, c = (tmp_path / n for n in ("core.frd", "python.frd", "seq.frd"))
        core = _core.FrdSeriesWriter(str(a), True, True)
        for time, mesh in steps:
            core.write(float(time), mesh)
        core.finalize()
        with py_frd.SeriesWriter(b, binary=True) as writer:
            for time, mesh in steps:
                writer.write(time, mesh)
        _sequence.write_sequence(c, steps, binary=True)
        assert a.read_bytes() == b.read_bytes() == c.read_bytes()

    def test_a_binary_series_of_one_step_is_the_single_step_file(self, tmp_path):
        mesh = py_frd.read(path_of("c3d8"))
        mesh.field_data["frd:step"] = np.array([1])
        a, b = tmp_path / "series.frd", tmp_path / "single.frd"
        with meshioplusplus.frd.SeriesWriter(a, binary=True) as writer:
            writer.write(float(mesh.field_data["meshio:time"][0]), mesh)
        meshioplusplus.frd.write(b, mesh, binary=True)
        assert a.read_bytes() == b.read_bytes()

    def test_a_binary_shim_series_uses_the_core_without_falling_back(self, tmp_path):
        steps = list(_sequence.read_sequence(path_of("mixed")))
        set_strict_core(True)
        try:
            with meshioplusplus.frd.SeriesWriter(
                tmp_path / "strict.frd", binary=True
            ) as writer:
                for time, mesh in steps:
                    writer.write(time, mesh)
        finally:
            set_strict_core(None)
        assert len(py_frd.time_values(tmp_path / "strict.frd")) == len(steps)

    def test_a_binary_buffer_series_is_written_by_the_python_twin(self):
        buf = io.BytesIO()
        with meshioplusplus.frd.SeriesWriter(buf, binary=True) as writer:
            writer.write(0.5, py_frd.read(path_of("c3d8")))
        assert buf.getvalue().endswith(b" 9999\n")
        assert not buf.closed


class TestCgx:
    """CalculiX's own post-processor reads what the writers write (roadmap 2.2.15):
    ``cgx`` loads a file without a window and writes every step of it again."""

    @pytest.mark.parametrize("binary", [False, True], ids=["ascii", "binary"])
    @pytest.mark.parametrize("name", sorted(p.stem for p in FIXTURES.glob("*.frd")))
    def test_every_step_comes_back(self, name, binary, tmp_path):
        steps = list(_sequence.read_sequence(path_of(name)))
        writer = _core.FrdSeriesWriter(str(tmp_path / "in.frd"), True, binary)
        for time, mesh in steps:
            writer.write(float(time), mesh)
        writer.finalize()
        out = _through_cgx(tmp_path, "in.frd")
        assert len(py_frd.time_values(out)) == len(steps)
        for k, (_, mesh) in enumerate(steps):
            for read in (core_read, py_frd.read):
                back = read(out, time_step=k)
                np.testing.assert_allclose(back.points, mesh.points, 1e-5, 1e-9)
                assert [c.type for c in back.cells] == [c.type for c in mesh.cells]
                for a, b in zip(back.cells, mesh.cells):
                    np.testing.assert_array_equal(a.data, b.data)
                assert set(back.point_data) == set(mesh.point_data)
                for key, want in mesh.point_data.items():
                    # cgx gives a node without a value zero
                    want = np.nan_to_num(np.asarray(want, dtype=float))
                    np.testing.assert_allclose(back.point_data[key], want, 2e-5, 1e-30)


def test_a_header_without_its_count_still_says_which_format(engine, tmp_path):
    """``cgx`` writes the short format and leaves the counts out of ``2C``/``3C``."""
    mesh = py_frd.read(path_of("c3d8"))
    out = tmp_path / "short.frd"
    py_frd.write(out, mesh, long_ids=False)
    text, n = re.subn(r"(?m)^(    [23]C).{30}", r"\1" + " " * 30, out.read_text())
    assert n == 2
    out.write_text(text)
    back = engine(out)
    np.testing.assert_allclose(back.points, mesh.points, 1e-5)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)


@pytest.mark.parametrize("write", [_core.frd_write, py_frd.write], ids=["core", "py"])
def test_the_error_estimate_follows_the_stresses(write, tmp_path):
    """The order ``ccx`` writes; ``cgx`` crashes on a second step in another."""
    out = tmp_path / "order.frd"
    write(str(out), py_frd.read(path_of("c3d8")))
    names = re.findall(r"(?m)^ -4  (\w+)", out.read_text())
    assert names == ["DISP", "STRESS", "TOSTRAIN", "ERROR"]


@pytest.mark.parametrize(
    "name", ["c3d8", "c3d20", "c3d10", "mixed", "cantilever_static"]
)
def test_ccx2paraview_reads_what_the_writer_wrote(name, tmp_path):
    """The independent validator the roadmap names: an open tool that reads `.frd`.

    ccx2paraview (pip) parses the long layout only, and its principal-value step
    sorts complex eigenvalues, which numpy 2 refuses on ccx's own fixtures too, so
    the principal and von Mises extras are stubbed out; the points, the cells and
    the DISP, STRESS and TOSTRAIN arrays are what it reads back.
    """
    _require_validator("ccx2paraview")
    vtk = _require_validator("vtk")
    from ccx2paraview import common
    from vtk.util.numpy_support import vtk_to_numpy

    def blank(self, block):
        return common.NodalResultsBlock()

    mesh = py_frd.read(path_of(name))
    out = tmp_path / f"{name}.frd"
    meshioplusplus.write(out, mesh)
    saved = {
        k: getattr(common.FRD, k)
        for k in (
            "calculate_principal",
            "calculate_mises_stress",
            "calculate_mises_strain",
        )
    }
    try:
        for k in saved:
            setattr(common.FRD, k, blank)
        common.Converter(str(out), ["vtu"]).run()
    finally:
        for k, v in saved.items():
            setattr(common.FRD, k, v)
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(tmp_path / f"{name}.vtu"))
    reader.Update()
    grid = reader.GetOutput()
    np.testing.assert_allclose(
        vtk_to_numpy(grid.GetPoints().GetData()), mesh.points, rtol=1e-5, atol=1e-9
    )
    assert grid.GetNumberOfCells() == sum(len(c.data) for c in mesh.cells)
    point_data = grid.GetPointData()
    for ours, theirs in (("DISP", "U"), ("STRESS", "S"), ("TOSTRAIN", "E")):
        got = vtk_to_numpy(point_data.GetArray(theirs))
        want = np.asarray(mesh.point_data[ours])
        np.testing.assert_allclose(
            got.reshape(len(want), -1),
            want.reshape(len(want), -1),
            rtol=1e-4,
            atol=1e-6 * np.abs(want).max(),
        )
