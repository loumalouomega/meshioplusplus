"""Round-trip solver case importers for Kratos Multiphysics and CalculiX/Abaqus (19.3.2).

Nothing here imports Qt or VTK. Parses existing Kratos ``ProjectParameters.json``
+ ``StructuralMaterials.json`` + ``.mdpa`` and CalculiX ``.inp`` decks back into
:class:`~meshioplusplus_gui.problem.ProblemDefinition` while preserving any
unrecognized solver sections in ``ImportedCase.preserved_sections`` so editing
and re-exporting never silently discards custom blocks.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import meshioplusplus as mio

from .problem import (
    AnalysisStage,
    BoundaryCondition,
    LocalFrame,
    Material,
    ProblemDefinition,
    SectionAssignment,
)


@dataclass
class ImportedCase:
    """Result of importing an existing solver case."""

    solver: str
    mesh: Any
    problem: ProblemDefinition
    preserved_sections: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


def _strip_model_part_prefix(name: str, root: str = "Structure") -> str:
    prefix = f"{root}."
    return name[len(prefix) :] if name.startswith(prefix) else name


def import_kratos_case(case_path: str | Path) -> ImportedCase:
    """Import a Kratos case directory (or ``ProjectParameters.json``) into ``ProblemDefinition``."""
    p = Path(case_path)
    if p.is_dir():
        params_path = p / "ProjectParameters.json"
        case_dir = p
    else:
        params_path = p
        case_dir = p.parent
    if not params_path.is_file():
        raise FileNotFoundError(
            f"Kratos ProjectParameters.json not found at {params_path}"
        )

    params = json.loads(params_path.read_text(encoding="utf-8"))
    pdata = params.get("problem_data") or {}
    sset = params.get("solver_settings") or {}
    procs = params.get("processes") or {}
    root_mp = str(sset.get("model_part_name", "Structure"))

    # Read MDPA mesh
    import_cfg = sset.get("model_import_settings") or {}
    input_fn = str(import_cfg.get("input_filename", ""))
    mdpa_path = case_dir / (
        input_fn if input_fn.endswith(".mdpa") else f"{input_fn}.mdpa"
    )
    if not mdpa_path.is_file():
        candidates = sorted(case_dir.glob("*.mdpa"))
        if not candidates:
            raise FileNotFoundError(f"no .mdpa mesh found in {case_dir}")
        mdpa_path = candidates[0]
    mesh = mio.read(str(mdpa_path), file_format="mdpa")

    units = pdata.get("units") or {}
    problem = ProblemDefinition(
        problem_type="linear_elasticity",
        name=str(pdata.get("problem_name", mdpa_path.stem)),
        length_unit=str(units.get("length", "m")),
        force_unit=str(units.get("force", "N")),
        time_unit=str(units.get("time", "s")),
    )
    t_step = float((sset.get("time_stepping") or {}).get("time_step", 1.0))
    end_t = float(pdata.get("end_time", 1.0))
    conv_tol = float(sset.get("convergence_tolerance", 1e-6))
    problem.stages = [
        AnalysisStage(
            name="stage_1",
            problem_type="linear_elasticity",
            end_time=end_t,
            time_step=t_step,
            convergence_tolerance=conv_tol,
        )
    ]

    # Materials and sections
    warnings: list[str] = []
    mat_fn = str(
        (sset.get("material_import_settings") or {}).get(
            "materials_filename", "StructuralMaterials.json"
        )
    )
    mat_path = case_dir / mat_fn
    if mat_path.is_file():
        mat_data = json.loads(mat_path.read_text(encoding="utf-8"))
        for entry in mat_data.get("properties") or []:
            mp_name = _strip_model_part_prefix(
                str(entry.get("model_part_name", "")), root_mp
            )
            prop_id = int(entry.get("properties_id", 1))
            mblock = entry.get("Material") or {}
            mname = str(mblock.get("name", f"mat_{prop_id}"))
            variables = dict(mblock.get("Variables") or {})
            thickness = variables.pop("THICKNESS", None)
            beam_profile = variables.pop("BEAM_PROFILE", None)
            frame_raw = variables.pop("LOCAL_FRAME", None)
            frame = (
                LocalFrame.from_dict(frame_raw)
                if isinstance(frame_raw, dict)
                else LocalFrame()
            )
            mat = Material(
                name=mname,
                properties={
                    k: float(v)
                    for k, v in variables.items()
                    if isinstance(v, (int, float))
                },
                version=str(mblock.get("version", "1.0")),
                provenance=str(mblock.get("provenance", "imported:kratos")),
            )
            problem.materials[mat.name] = mat
            law = str((mblock.get("constitutive_law") or {}).get("name", ""))
            sec_type = "shell" if "2D" in law or thickness is not None else "solid"
            problem.sections.append(
                SectionAssignment(
                    region=mp_name,
                    material=mat.name,
                    section_type=sec_type,
                    property_id=prop_id,
                    thickness=float(thickness) if thickness is not None else None,
                    beam_profile=(
                        beam_profile if isinstance(beam_profile, dict) else None
                    ),
                    frame=frame,
                )
            )
    else:
        warnings.append(
            f"materials file {mat_fn!r} not found; imported without materials"
        )

    # Constraints & loads
    for idx, proc in enumerate(procs.get("constraints_process_list") or [], start=1):
        p_params = proc.get("Parameters") or {}
        region = _strip_model_part_prefix(
            str(p_params.get("model_part_name", "")), root_mp
        )
        constrained = p_params.get("constrained") or [True, True, True]
        values = p_params.get("value") or [0.0, 0.0, 0.0]
        bc_val = [float(v) if bool(c) else None for c, v in zip(constrained, values)]
        problem.conditions.append(
            BoundaryCondition(
                name=f"constraint_{idx}",
                kind="displacement",
                region=region,
                value=bc_val,
            )
        )

    for idx, proc in enumerate(procs.get("loads_process_list") or [], start=1):
        p_params = proc.get("Parameters") or {}
        region = _strip_model_part_prefix(
            str(p_params.get("model_part_name", "")), root_mp
        )
        var = str(p_params.get("variable_name", "SURFACE_LOAD"))
        kind = "pressure" if "PRESSURE" in var.upper() else "force"
        problem.conditions.append(
            BoundaryCondition(
                name=f"load_{idx}",
                kind=kind,
                region=region,
                value=p_params.get("value", 0.0),
                distribution=str(p_params.get("distribution", "uniform")),
            )
        )

    known_top = {"problem_data", "solver_settings", "processes"}
    preserved = {k: v for k, v in params.items() if k not in known_top}
    return ImportedCase(
        solver="kratos",
        mesh=mesh,
        problem=problem,
        preserved_sections=preserved,
        warnings=warnings,
    )


def _parse_inp_header(line: str) -> tuple[str, dict[str, str]]:
    parts = [p.strip() for p in line[1:].split(",") if p.strip()]
    keyword = parts[0].upper() if parts else ""
    opts: dict[str, str] = {}
    for p in parts[1:]:
        if "=" in p:
            k, v = p.split("=", 1)
            opts[k.strip().upper()] = v.strip()
        else:
            opts[p.upper()] = "1"
    return keyword, opts


def import_calculix_case(inp_path: str | Path) -> ImportedCase:
    """Import a CalculiX / Abaqus ``.inp`` deck back into ``ProblemDefinition``."""
    deck_path = Path(inp_path)
    if not deck_path.is_file():
        raise FileNotFoundError(f"CalculiX deck not found at {deck_path}")

    raw_lines = deck_path.read_text(encoding="utf-8", errors="replace").splitlines()
    blocks: list[tuple[str, dict[str, str], list[str], str]] = []
    cur_kw: str | None = None
    cur_opts: dict[str, str] = {}
    cur_data: list[str] = []
    cur_header = ""

    for line in raw_lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("**"):
            continue
        if stripped.startswith("*"):
            if cur_kw is not None:
                blocks.append((cur_kw, cur_opts, cur_data, cur_header))
            cur_kw, cur_opts = _parse_inp_header(stripped)
            cur_data = []
            cur_header = stripped
        elif cur_kw is not None:
            cur_data.append(stripped)
    if cur_kw is not None:
        blocks.append((cur_kw, cur_opts, cur_data, cur_header))

    # Locate mesh file via *INCLUDE or read deck directly
    mesh_file = deck_path
    for kw, opts, _data, _hdr in blocks:
        if kw == "INCLUDE" and "INPUT" in opts:
            cand = deck_path.parent / opts["INPUT"]
            if cand.is_file():
                mesh_file = cand
                break
    mesh = mio.read(str(mesh_file), file_format="abaqus")

    problem_type = "linear_elasticity"
    for kw, opts, _data, _hdr in blocks:
        if kw == "HEAT TRANSFER":
            problem_type = "steady_heat" if "STEADY STATE" in opts else "transient_heat"
        elif kw == "FREQUENCY":
            problem_type = "modal"

    problem = ProblemDefinition(problem_type=problem_type, name=deck_path.stem)
    cur_mat: Material | None = None
    sec_id = 1
    bc_idx = 1
    preserved_cards: list[str] = []
    known_kws = {
        "INCLUDE",
        "MATERIAL",
        "ELASTIC",
        "DENSITY",
        "CONDUCTIVITY",
        "SPECIFIC HEAT",
        "EXPANSION",
        "SOLID SECTION",
        "SHELL SECTION",
        "STEP",
        "STATIC",
        "HEAT TRANSFER",
        "FREQUENCY",
        "BOUNDARY",
        "CLOAD",
        "DLOAD",
        "NODE FILE",
        "EL FILE",
        "END STEP",
        "NODE",
        "ELEMENT",
        "NSET",
        "ELSET",
    }

    # Aggregate displacement DOFs per region
    disp_bcs: dict[str, list[Any]] = {}
    force_bcs: dict[str, list[float]] = {}

    for kw, opts, data, hdr in blocks:
        if kw == "MATERIAL":
            mname = opts.get("NAME", f"mat_{len(problem.materials) + 1}")
            cur_mat = Material(
                name=mname, properties={}, provenance="imported:calculix"
            )
            problem.materials[mname] = cur_mat
        elif kw == "ELASTIC" and cur_mat is not None and data:
            vals = [float(x.strip()) for x in data[0].split(",") if x.strip()]
            if len(vals) >= 2:
                cur_mat.properties["YOUNG_MODULUS"] = vals[0]
                cur_mat.properties["POISSON_RATIO"] = vals[1]
        elif kw == "DENSITY" and cur_mat is not None and data:
            cur_mat.properties["DENSITY"] = float(data[0].split(",")[0].strip())
        elif kw == "CONDUCTIVITY" and cur_mat is not None and data:
            cur_mat.properties["CONDUCTIVITY"] = float(data[0].split(",")[0].strip())
        elif kw == "SPECIFIC HEAT" and cur_mat is not None and data:
            cur_mat.properties["SPECIFIC_HEAT"] = float(data[0].split(",")[0].strip())
        elif kw == "EXPANSION" and cur_mat is not None and data:
            cur_mat.properties["THERMAL_EXPANSION_COEFFICIENT"] = float(
                data[0].split(",")[0].strip()
            )
        elif kw in ("SOLID SECTION", "SHELL SECTION"):
            region = opts.get("ELSET", "")
            mat_name = opts.get("MATERIAL", "")
            thick = (
                float(data[0].split(",")[0].strip())
                if kw == "SHELL SECTION" and data
                else None
            )
            problem.sections.append(
                SectionAssignment(
                    region=region,
                    material=mat_name,
                    section_type="shell" if kw == "SHELL SECTION" else "solid",
                    property_id=sec_id,
                    thickness=thick,
                )
            )
            sec_id += 1
        elif kw == "BOUNDARY":
            for row in data:
                parts = [x.strip() for x in row.split(",")]
                if len(parts) < 2:
                    continue
                reg = parts[0]
                d1 = int(parts[1])
                d2 = int(parts[2]) if len(parts) >= 3 and parts[2] else d1
                val = float(parts[3]) if len(parts) >= 4 and parts[3] else 0.0
                if d1 == 11:
                    problem.conditions.append(
                        BoundaryCondition(
                            name=f"temp_{bc_idx}",
                            kind="temperature",
                            region=reg,
                            value=val,
                        )
                    )
                    bc_idx += 1
                else:
                    vec = disp_bcs.setdefault(reg, [None, None, None])
                    for dof in range(max(1, d1), min(3, d2) + 1):
                        vec[dof - 1] = val
        elif kw == "CLOAD":
            for row in data:
                parts = [x.strip() for x in row.split(",")]
                if len(parts) < 3:
                    continue
                reg = parts[0]
                dof = int(parts[1])
                val = float(parts[2])
                vec = force_bcs.setdefault(reg, [0.0, 0.0, 0.0])
                if 1 <= dof <= 3:
                    vec[dof - 1] = val
        elif kw == "DLOAD":
            for row in data:
                parts = [x.strip() for x in row.split(",")]
                if len(parts) >= 3:
                    problem.conditions.append(
                        BoundaryCondition(
                            name=f"pressure_{bc_idx}",
                            kind="pressure",
                            region=parts[0],
                            value=float(parts[2]),
                        )
                    )
                    bc_idx += 1
        elif kw not in known_kws:
            preserved_cards.append("\n".join([hdr] + data))

    for reg, vec in disp_bcs.items():
        problem.conditions.append(
            BoundaryCondition(
                name=f"disp_{bc_idx}", kind="displacement", region=reg, value=vec
            )
        )
        bc_idx += 1
    for reg, vec in force_bcs.items():
        problem.conditions.append(
            BoundaryCondition(
                name=f"force_{bc_idx}", kind="force", region=reg, value=vec
            )
        )
        bc_idx += 1

    return ImportedCase(
        solver="calculix",
        mesh=mesh,
        problem=problem,
        preserved_sections={"preserved_cards": preserved_cards},
    )
