"""Tests for Phase 3 multi-solver case exporters and round-trip importers (19.3)."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")


def _two_material_cantilever():
    from meshioplusplus_gui.problem import (
        BoundaryCondition,
        Material,
        ProblemDefinition,
        SectionAssignment,
    )

    mesh = mio.box(dims=(4, 2, 2), size=(2.0, 0.5, 0.5), cell_type="tetra")
    pts = np.asarray(mesh.points, dtype=float)
    tets = np.asarray(mesh.cells[0].data, dtype=np.int64)
    centers = pts[tets].mean(axis=1)
    left = np.where(centers[:, 0] < 1.0)[0]
    right = np.where(centers[:, 0] >= 1.0)[0]
    fixed_nodes = np.where(pts[:, 0] < 1e-6)[0]
    tip_nodes = np.where(pts[:, 0] > 2.0 - 1e-6)[0]
    mesh.cell_sets = {
        "left_half": [left.astype(np.int64)],
        "right_half": [right.astype(np.int64)],
    }
    mesh.point_sets = {
        "fixed_end": fixed_nodes.astype(np.int64),
        "tip_load": tip_nodes.astype(np.int64),
    }

    prob = ProblemDefinition(
        problem_type="linear_elasticity", name="two_mat_cantilever"
    )
    prob.materials["steel"] = Material(
        name="steel",
        properties={
            "YOUNG_MODULUS": 2.1e11,
            "POISSON_RATIO": 0.3,
            "DENSITY": 7850.0,
        },
    )
    prob.materials["aluminum"] = Material(
        name="aluminum",
        properties={
            "YOUNG_MODULUS": 7.0e10,
            "POISSON_RATIO": 0.33,
            "DENSITY": 2700.0,
        },
    )
    prob.sections = [
        SectionAssignment(region="left_half", material="steel", property_id=1),
        SectionAssignment(region="right_half", material="aluminum", property_id=2),
    ]
    prob.conditions = [
        BoundaryCondition(
            name="clamp",
            kind="displacement",
            region="fixed_end",
            value=[0.0, 0.0, 0.0],
        ),
        BoundaryCondition(
            name="tip_force",
            kind="force",
            region="tip_load",
            value=[0.0, -1000.0, 0.0],
        ),
    ]
    return mesh, prob


@pytest.mark.parametrize("solver", ["calculix", "openfoam", "elmer", "su2", "febio"])
def test_19_3_1_multi_solver_exporters(tmp_path, solver):
    from meshioplusplus_gui.multi_solver_export import export_solver_case

    mesh, prob = _two_material_cantilever()
    out_dir = tmp_path / solver
    out_dir.mkdir()
    user_note = out_dir / "user_notes.txt"
    user_note.write_text("keep me\n", encoding="utf-8")

    rep = export_solver_case(solver, mesh, prob, out_dir)
    assert rep.output_dir == out_dir
    assert (out_dir / "case_manifest.json").is_file()
    assert user_note.read_text(encoding="utf-8") == "keep me\n"

    if solver == "calculix":
        deck = (out_dir / "two_mat_cantilever.inp").read_text(encoding="utf-8")
        assert "*MATERIAL, NAME=steel" in deck
        assert "*MATERIAL, NAME=aluminum" in deck
        assert "*SOLID SECTION, ELSET=left_half, MATERIAL=steel" in deck
        assert "*BOUNDARY" in deck and "*CLOAD" in deck
    elif solver == "openfoam":
        assert (out_dir / "system" / "controlDict").is_file()
        assert (out_dir / "0" / "U").is_file()
    elif solver == "elmer":
        sif = (out_dir / "two_mat_cantilever.sif").read_text(encoding="utf-8")
        assert 'Name = "steel"' in sif and "Boundary Condition 1" in sif
    elif solver == "su2":
        cfg = (out_dir / "two_mat_cantilever.cfg").read_text(encoding="utf-8")
        assert "SOLVER= ELASTICITY" in cfg
        assert "MARKER_CLAMPED= ( fixed_end )" in cfg
    elif solver == "febio":
        feb = out_dir / "two_mat_cantilever.feb"
        tree = ET.parse(feb)
        assert tree.getroot().tag == "febio_spec"
        mats = tree.getroot().findall("./Material/material")
        assert len(mats) == 2

    # Re-export after modifying a parameter produces a unified diff
    prob.materials["steel"].properties["YOUNG_MODULUS"] = 2.0e11
    rep2 = export_solver_case(solver, mesh, prob, out_dir)
    assert rep2.diff_against_previous


def test_19_3_2_kratos_case_roundtrip_import(tmp_path):
    from meshioplusplus_gui.solver_export import export_kratos_case
    from meshioplusplus_gui.solver_import import import_kratos_case

    mesh, prob = _two_material_cantilever()
    out_dir = tmp_path / "kratos_case"
    export_kratos_case(mesh, prob, out_dir)

    # Inject a custom solver block that must be preserved on import
    pp_path = out_dir / "ProjectParameters.json"
    pp = json.loads(pp_path.read_text(encoding="utf-8"))
    pp["output_processes"] = {"vtk_output": [{"enabled": True}]}
    pp_path.write_text(json.dumps(pp, indent=2), encoding="utf-8")

    imported = import_kratos_case(out_dir)
    assert imported.solver == "kratos"
    assert len(imported.mesh.points) == len(mesh.points)
    assert set(imported.problem.materials.keys()) == {"steel", "aluminum"}
    assert len(imported.problem.sections) == 2
    assert len(imported.problem.conditions) == 2
    assert (
        imported.preserved_sections["output_processes"]["vtk_output"][0]["enabled"]
        is True
    )


def test_19_3_2_calculix_case_roundtrip_import(tmp_path):
    from meshioplusplus_gui.multi_solver_export import export_calculix_case
    from meshioplusplus_gui.solver_import import import_calculix_case

    mesh, prob = _two_material_cantilever()
    out_dir = tmp_path / "ccx_case"
    export_calculix_case(mesh, prob, out_dir)

    # Append a custom unrecognized card to verify preservation
    deck_path = out_dir / "two_mat_cantilever.inp"
    deck_path.write_text(
        deck_path.read_text(encoding="utf-8")
        + "\n*CONTROLS, PARAMETERS=TIME INCREMENTATION\n8, 10\n",
        encoding="utf-8",
    )

    imported = import_calculix_case(deck_path)
    assert imported.solver == "calculix"
    assert len(imported.mesh.points) == len(mesh.points)
    assert set(imported.problem.materials.keys()) == {"steel", "aluminum"}
    assert len(imported.problem.sections) == 2
    assert len(imported.problem.conditions) == 2
    assert any(
        "*CONTROLS" in card for card in imported.preserved_sections["preserved_cards"]
    )
