"""Case preflight validation and Kratos structural MDPA exporter (18.4.5).

Nothing here imports Qt or VTK. Stages a complete Kratos structural case
(``<model>.mdpa``, ``ProjectParameters.json``, ``StructuralMaterials.json``,
``case_manifest.json``), diffs against a previous export, preserves unrelated
user files in the target directory, and refuses publication when blocking
preflight errors exist.
"""

from __future__ import annotations

import difflib
import json
import shutil
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import meshioplusplus as mio

from .problem import PreflightIssue, ProblemDefinition
from .project import atomic_write_text, sha256_file
from .quality import review_quality


@dataclass
class ExportReport:
    """Result of staging or publishing a solver case."""

    adapter: str
    output_dir: Path
    files_written: list[str]
    manifest: dict[str, Any]
    issues: list[PreflightIssue] = field(default_factory=list)
    loss_report: list[str] = field(default_factory=list)
    diff_against_previous: dict[str, str] = field(default_factory=dict)


def preflight_case(
    mesh,
    problem: ProblemDefinition,
    *,
    check_mesh_quality: bool = True,
) -> list[PreflightIssue]:
    """Run all blocking and advisory preflight checks before exporting a case."""
    issues = problem.validate(mesh)
    if check_mesh_quality:
        qrev = review_quality(mesh, profile="structural")
        inv = [f for f in qrev.failures if f.metric == "signed_tet_volume"]
        if inv:
            issues.append(
                PreflightIssue(
                    severity="error",
                    code="inverted_elements",
                    message=f"{len(inv)} inverted tetrahedral element(s) detected",
                    affected_ids=[f.original_id for f in inv[:50]],
                )
            )
        elif qrev.failures:
            issues.append(
                PreflightIssue(
                    severity="warning",
                    code="mesh_quality_warning",
                    message=f"{len(qrev.failures)} element(s) below structural quality thresholds",
                    affected_ids=[f.original_id for f in qrev.failures[:50]],
                )
            )
    return issues


def _kratos_materials_json(problem: ProblemDefinition) -> dict[str, Any]:
    entries = []
    for sec in sorted(problem.sections, key=lambda s: s.property_id):
        mat = problem.materials[sec.material]
        variables = dict(mat.properties)
        if sec.thickness is not None:
            variables["THICKNESS"] = float(sec.thickness)
        if sec.beam_profile:
            variables["BEAM_PROFILE"] = dict(sec.beam_profile)
        variables["LOCAL_FRAME"] = sec.frame.to_dict()
        entries.append(
            {
                "model_part_name": f"Structure.{sec.region}",
                "properties_id": int(sec.property_id),
                "Material": {
                    "name": mat.name,
                    "version": mat.version,
                    "provenance": mat.provenance,
                    "constitutive_law": {
                        "name": (
                            "LinearElastic3DLaw"
                            if sec.section_type == "solid"
                            else "LinearElasticPlaneStress2DLaw"
                        )
                    },
                    "Variables": variables,
                    "Tables": {},
                },
            }
        )
    return {"properties": entries}


def _kratos_project_parameters(
    problem: ProblemDefinition, model_part_filename: str
) -> tuple[dict[str, Any], list[str]]:
    loss_report: list[str] = []
    constraints = []
    loads = []
    for bc in problem.conditions:
        sub_name = f"Structure.{bc.region}"
        if bc.kind == "displacement":
            vals = (
                list(bc.value)
                if isinstance(bc.value, (list, tuple))
                else [bc.value, bc.value, bc.value]
            )
            constraints.append(
                {
                    "python_module": "assign_vector_variable_process",
                    "kratos_module": "KratosMultiphysics",
                    "process_name": "AssignVectorVariableProcess",
                    "Parameters": {
                        "model_part_name": sub_name,
                        "variable_name": "DISPLACEMENT",
                        "constrained": [v is not None for v in vals],
                        "value": [0.0 if v is None else float(v) for v in vals],
                    },
                }
            )
        elif bc.kind in ("force", "pressure"):
            loads.append(
                {
                    "python_module": "assign_vector_by_direction_to_condition_process",
                    "kratos_module": "KratosMultiphysics",
                    "process_name": "AssignVectorByDirectionToConditionProcess",
                    "Parameters": {
                        "model_part_name": sub_name,
                        "variable_name": (
                            "SURFACE_LOAD"
                            if bc.kind == "force"
                            else "POSITIVE_FACE_PRESSURE"
                        ),
                        "distribution": bc.distribution,
                        "value": bc.value,
                    },
                }
            )
        else:
            loss_report.append(
                f"condition {bc.name!r} of kind {bc.kind!r} exported as generic metadata"
            )

    stage = problem.stages[0]
    params = {
        "problem_data": {
            "problem_name": problem.name,
            "parallel_type": "OpenMP",
            "echo_level": 1,
            "start_time": 0.0,
            "end_time": float(stage.end_time),
            "units": {
                "length": problem.length_unit,
                "force": problem.force_unit,
                "time": problem.time_unit,
            },
        },
        "solver_settings": {
            "solver_type": "Static",
            "model_part_name": "Structure",
            "domain_size": 3,
            "time_stepping": {"time_step": float(stage.time_step)},
            "model_import_settings": {
                "input_type": "mdpa",
                "input_filename": model_part_filename,
            },
            "material_import_settings": {
                "materials_filename": "StructuralMaterials.json"
            },
            "analysis_type": "linear",
            "convergence_tolerance": float(stage.convergence_tolerance),
        },
        "processes": {
            "constraints_process_list": constraints,
            "loads_process_list": loads,
        },
    }
    return params, loss_report


def _diff_dirs(
    prev_dir: Path, staged_dir: Path, filenames: list[str]
) -> dict[str, str]:
    diffs: dict[str, str] = {}
    for fname in filenames:
        old = prev_dir / fname
        new = staged_dir / fname
        if old.is_file() and new.is_file():
            old_lines = old.read_text(encoding="utf-8", errors="replace").splitlines(
                True
            )
            new_lines = new.read_text(encoding="utf-8", errors="replace").splitlines(
                True
            )
            delta = "".join(
                difflib.unified_diff(
                    old_lines,
                    new_lines,
                    fromfile=f"prev/{fname}",
                    tofile=f"new/{fname}",
                )
            )
            if delta:
                diffs[fname] = delta
    return diffs


def export_kratos_case(
    mesh,
    problem: ProblemDefinition,
    output_dir: str | Path,
    *,
    model_name: Optional[str] = None,
    stage_only: bool = False,
    check_mesh_quality: bool = True,
) -> ExportReport:
    """Validate and export a Kratos structural case (MDPA + JSON settings).

    Refuses to publish a partial case if any blocking preflight error is found.
    When ``output_dir`` already exists, computes a unified diff against the
    previous export and preserves unrelated user files.
    """
    issues = preflight_case(mesh, problem, check_mesh_quality=check_mesh_quality)
    errors = [iss for iss in issues if iss.severity == "error"]
    if errors:
        summary = "; ".join(f"[{e.code}] {e.message}" for e in errors)
        raise ValueError(
            f"preflight validation failed ({len(errors)} error(s)): {summary}"
        )

    out_dir = Path(output_dir)
    base = model_name or problem.name.replace(" ", "_") or "model"
    mdpa_name = f"{base}.mdpa"
    params_name = "ProjectParameters.json"
    mats_name = "StructuralMaterials.json"
    manifest_name = "case_manifest.json"
    managed = [mdpa_name, params_name, mats_name, manifest_name]

    with tempfile.TemporaryDirectory(prefix="miogui_kratos_") as tmp:
        staged = Path(tmp)
        mio.write(staged / mdpa_name, mesh, file_format="mdpa")
        mats_doc = _kratos_materials_json(problem)
        params_doc, loss_report = _kratos_project_parameters(problem, base)

        atomic_write_text(
            staged / mats_name, json.dumps(mats_doc, indent=2, sort_keys=True) + "\n"
        )
        atomic_write_text(
            staged / params_name,
            json.dumps(params_doc, indent=2, sort_keys=True) + "\n",
        )
        manifest = {
            "adapter": "kratos_structural",
            "problem_name": problem.name,
            "problem_type": problem.problem_type,
            "units": {
                "length": problem.length_unit,
                "force": problem.force_unit,
                "time": problem.time_unit,
            },
            "files": {
                fname: sha256_file(staged / fname)
                for fname in (mdpa_name, params_name, mats_name)
            },
            "loss_report": loss_report,
        }
        atomic_write_text(
            staged / manifest_name,
            json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        )

        diffs = _diff_dirs(out_dir, staged, managed) if out_dir.is_dir() else {}
        if not stage_only:
            out_dir.mkdir(parents=True, exist_ok=True)
            for fname in managed:
                shutil.copy2(staged / fname, out_dir / fname)

    return ExportReport(
        adapter="kratos_structural",
        output_dir=out_dir,
        files_written=managed if not stage_only else [],
        manifest=manifest,
        issues=issues,
        loss_report=loss_report,
        diff_against_previous=diffs,
    )
