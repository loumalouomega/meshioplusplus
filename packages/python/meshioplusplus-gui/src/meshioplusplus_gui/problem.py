"""Problem types, materials, sections, boundary conditions and validation (18.4.1–18.4.3).

Nothing here imports Qt or VTK. Separates descriptive problem-type schemas from
solver adapters, copies chosen materials into each study so library edits never
mutate archived cases, integrates load resultants on facet normals, and audits
element compatibility, units, coverage, conflicts and rigid-body supports.
"""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

from .layers import _region_cell_indices

PROBLEM_SCHEMA_VERSION = 1

SUPPORTED_UNITS = {
    "length": {"m": 1.0, "mm": 1e-3, "cm": 1e-2, "in": 0.0254},
    "force": {"N": 1.0, "kN": 1e3, "MN": 1e6},
    "stress": {"Pa": 1.0, "kPa": 1e3, "MPa": 1e6, "GPa": 1e9},
    "time": {"s": 1.0, "ms": 1e-3, "min": 60.0, "h": 3600.0},
    "temperature": {"K": 1.0, "C": 1.0},
}


@dataclass
class ProblemTypeSpec:
    """Declarative problem type definition (physics, DOFs, elements, rules)."""

    name: str
    title: str
    dimensions: tuple[int, ...]
    dofs: tuple[str, ...]
    supported_elements: tuple[str, ...]
    required_material_props: tuple[str, ...]
    supported_conditions: tuple[str, ...]
    schema_version: int = PROBLEM_SCHEMA_VERSION
    defaults: dict[str, Any] = field(default_factory=dict)


BUILTIN_PROBLEM_TYPES: dict[str, ProblemTypeSpec] = {
    "linear_elasticity": ProblemTypeSpec(
        name="linear_elasticity",
        title="Linear Elasticity (Static Structural)",
        dimensions=(2, 3),
        dofs=("DISPLACEMENT",),
        supported_elements=(
            "tetra",
            "tetra10",
            "hexahedron",
            "hexahedron20",
            "wedge",
            "pyramid",
            "triangle",
            "quad",
            "line",
        ),
        required_material_props=("YOUNG_MODULUS", "POISSON_RATIO"),
        supported_conditions=("displacement", "force", "pressure", "gravity"),
        defaults={"solver_type": "static", "analysis_type": "linear"},
    ),
    "steady_heat": ProblemTypeSpec(
        name="steady_heat",
        title="Steady-State Heat Conduction",
        dimensions=(2, 3),
        dofs=("TEMPERATURE",),
        supported_elements=(
            "tetra",
            "hexahedron",
            "wedge",
            "triangle",
            "quad",
        ),
        required_material_props=("CONDUCTIVITY",),
        supported_conditions=("temperature", "flux", "convection"),
        defaults={"solver_type": "stationary"},
    ),
    "transient_heat": ProblemTypeSpec(
        name="transient_heat",
        title="Transient Heat Conduction",
        dimensions=(2, 3),
        dofs=("TEMPERATURE",),
        supported_elements=("tetra", "hexahedron", "wedge", "triangle", "quad"),
        required_material_props=("CONDUCTIVITY", "DENSITY", "SPECIFIC_HEAT"),
        supported_conditions=("temperature", "flux", "convection"),
        defaults={"solver_type": "transient", "time_step": 0.1, "end_time": 1.0},
    ),
    "modal": ProblemTypeSpec(
        name="modal",
        title="Modal / Eigenvalue Analysis",
        dimensions=(2, 3),
        dofs=("DISPLACEMENT",),
        supported_elements=("tetra", "hexahedron", "wedge", "triangle", "quad"),
        required_material_props=("YOUNG_MODULUS", "POISSON_RATIO", "DENSITY"),
        supported_conditions=("displacement",),
        defaults={"num_modes": 6},
    ),
    "thermal_expansion": ProblemTypeSpec(
        name="thermal_expansion",
        title="Coupled Thermal Expansion (Two-Stage)",
        dimensions=(2, 3),
        dofs=("TEMPERATURE", "DISPLACEMENT"),
        supported_elements=("tetra", "hexahedron", "wedge", "triangle", "quad"),
        required_material_props=(
            "YOUNG_MODULUS",
            "POISSON_RATIO",
            "CONDUCTIVITY",
            "THERMAL_EXPANSION",
        ),
        supported_conditions=(
            "temperature",
            "flux",
            "convection",
            "displacement",
            "force",
            "pressure",
        ),
        defaults={"reference_temperature": 293.15},
    ),
}


@dataclass
class AnalysisStage:
    """One analysis stage (with optional field handoff from a prior stage)."""

    name: str
    problem_type: str
    time_unit: str = "s"
    time_step: float = 1.0
    end_time: float = 1.0
    convergence_tolerance: float = 1e-6
    output_frequency: int = 1
    initial_conditions: dict[str, Any] = field(default_factory=dict)
    handoff_from: Optional[str] = None
    handoff_fields: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "problem_type": self.problem_type,
            "time_unit": self.time_unit,
            "time_step": self.time_step,
            "end_time": self.end_time,
            "convergence_tolerance": self.convergence_tolerance,
            "output_frequency": self.output_frequency,
            "initial_conditions": dict(self.initial_conditions),
            "handoff_from": self.handoff_from,
            "handoff_fields": list(self.handoff_fields),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> AnalysisStage:
        return cls(**data)


@dataclass
class Material:
    """A versioned material record with dimensional validation and optional tables."""

    name: str
    version: str = "1.0"
    provenance: str = "builtin"
    properties: dict[str, float] = field(default_factory=dict)
    units: dict[str, str] = field(
        default_factory=lambda: {"stress": "Pa", "density": "kg/m^3"}
    )
    temperature_tables: dict[str, list[tuple[float, float]]] = field(
        default_factory=dict
    )
    orthotropic_axes: Optional[list[list[float]]] = None

    def validate(self) -> list[str]:
        errors: list[str] = []
        E = self.properties.get("YOUNG_MODULUS")
        if E is not None and E <= 0.0:
            errors.append(f"material {self.name!r}: YOUNG_MODULUS must be > 0")
        nu = self.properties.get("POISSON_RATIO")
        if nu is not None and not (-1.0 < nu < 0.5):
            errors.append(
                f"material {self.name!r}: POISSON_RATIO {nu} outside (-1, 0.5)"
            )
        rho = self.properties.get("DENSITY")
        if rho is not None and rho <= 0.0:
            errors.append(f"material {self.name!r}: DENSITY must be > 0")
        k = self.properties.get("CONDUCTIVITY")
        if k is not None and k <= 0.0:
            errors.append(f"material {self.name!r}: CONDUCTIVITY must be > 0")
        return errors

    def evaluate_property(
        self, prop: str, temperature: Optional[float] = None
    ) -> float:
        if temperature is not None and prop in self.temperature_tables:
            table = sorted(self.temperature_tables[prop], key=lambda pair: pair[0])
            ts = np.array([p[0] for p in table], dtype=float)
            vs = np.array([p[1] for p in table], dtype=float)
            return float(np.interp(float(temperature), ts, vs))
        if prop not in self.properties:
            raise KeyError(f"material {self.name!r} has no property {prop!r}")
        return float(self.properties[prop])

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "version": self.version,
            "provenance": self.provenance,
            "properties": dict(self.properties),
            "units": dict(self.units),
            "temperature_tables": {
                k: [list(pair) for pair in v]
                for k, v in self.temperature_tables.items()
            },
            "orthotropic_axes": (
                [list(r) for r in self.orthotropic_axes]
                if self.orthotropic_axes is not None
                else None
            ),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> Material:
        return cls(
            name=str(data["name"]),
            version=str(data.get("version", "1.0")),
            provenance=str(data.get("provenance", "user")),
            properties={k: float(v) for k, v in (data.get("properties") or {}).items()},
            units=dict(data.get("units") or {}),
            temperature_tables={
                k: [(float(a), float(b)) for a, b in v]
                for k, v in (data.get("temperature_tables") or {}).items()
            },
            orthotropic_axes=data.get("orthotropic_axes"),
        )


class MaterialLibrary:
    """Searchable material library; selecting a material copies it into a case."""

    def __init__(self, materials: Optional[dict[str, Material]] = None):
        self.materials: dict[str, Material] = (
            dict(materials) if materials is not None else default_material_library()
        )

    def search(self, query: str = "") -> list[Material]:
        q = query.strip().casefold()
        return [
            m
            for name, m in sorted(self.materials.items())
            if not q or q in name.casefold() or q in m.provenance.casefold()
        ]

    def copy_for_case(self, name: str) -> Material:
        if name not in self.materials:
            raise KeyError(f"no material {name!r} in library")
        return copy.deepcopy(self.materials[name])


def default_material_library() -> dict[str, Material]:
    return {
        "Steel_S355": Material(
            name="Steel_S355",
            version="1.0",
            provenance="EN 10025-2",
            properties={
                "YOUNG_MODULUS": 210e9,
                "POISSON_RATIO": 0.30,
                "DENSITY": 7850.0,
                "CONDUCTIVITY": 45.0,
                "SPECIFIC_HEAT": 490.0,
                "THERMAL_EXPANSION": 1.2e-5,
            },
        ),
        "Aluminum_6061": Material(
            name="Aluminum_6061",
            version="1.0",
            provenance="ASM Handbook",
            properties={
                "YOUNG_MODULUS": 68.9e9,
                "POISSON_RATIO": 0.33,
                "DENSITY": 2700.0,
                "CONDUCTIVITY": 167.0,
                "SPECIFIC_HEAT": 896.0,
                "THERMAL_EXPANSION": 2.36e-5,
            },
        ),
        "Titanium_Ti6Al4V": Material(
            name="Titanium_Ti6Al4V",
            version="1.0",
            provenance="MMPDS",
            properties={
                "YOUNG_MODULUS": 113.8e9,
                "POISSON_RATIO": 0.342,
                "DENSITY": 4430.0,
                "CONDUCTIVITY": 6.7,
                "SPECIFIC_HEAT": 526.0,
                "THERMAL_EXPANSION": 8.6e-6,
            },
        ),
    }


@dataclass
class LocalFrame:
    """Right-handed local Cartesian coordinate frame."""

    name: str = "global"
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0)
    x_axis: tuple[float, float, float] = (1.0, 0.0, 0.0)
    y_axis: tuple[float, float, float] = (0.0, 1.0, 0.0)
    z_axis: tuple[float, float, float] = (0.0, 0.0, 1.0)

    def rotate(self, angle_deg: float, axis: str = "x") -> LocalFrame:
        """Rotate this frame around its local ``x``, ``y`` or ``z`` axis."""
        rad = math.radians(float(angle_deg))
        c, s = math.cos(rad), math.sin(rad)
        basis = np.array([self.x_axis, self.y_axis, self.z_axis], dtype=float)
        if axis == "x":
            rot = np.array([[1, 0, 0], [0, c, -s], [0, s, c]], dtype=float)
        elif axis == "y":
            rot = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]], dtype=float)
        elif axis == "z":
            rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], dtype=float)
        else:
            raise ValueError("axis must be 'x', 'y' or 'z'")
        new_basis = basis @ rot.T
        self.x_axis = tuple(float(v) for v in new_basis[0])
        self.y_axis = tuple(float(v) for v in new_basis[1])
        self.z_axis = tuple(float(v) for v in new_basis[2])
        return self

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "origin": list(self.origin),
            "x_axis": list(self.x_axis),
            "y_axis": list(self.y_axis),
            "z_axis": list(self.z_axis),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> LocalFrame:
        return cls(
            name=str(data.get("name", "global")),
            origin=tuple(float(v) for v in data.get("origin", (0, 0, 0))),
            x_axis=tuple(float(v) for v in data.get("x_axis", (1, 0, 0))),
            y_axis=tuple(float(v) for v in data.get("y_axis", (0, 1, 0))),
            z_axis=tuple(float(v) for v in data.get("z_axis", (0, 0, 1))),
        )


@dataclass
class SectionAssignment:
    """Assigns a case material, section geometry and local frame to a region."""

    property_id: int
    region: str
    material: str
    section_type: str = "solid"  # "solid", "shell", "beam"
    thickness: Optional[float] = None
    beam_profile: Optional[dict[str, float]] = None  # e.g. {"width": b, "height": h}
    frame: LocalFrame = field(default_factory=LocalFrame)
    priority: int = 0

    def strong_axis(self) -> tuple[float, float, float]:
        """For a rectangular beam, the local axis aligned with the larger dimension."""
        if self.beam_profile:
            w = float(self.beam_profile.get("width", 1.0))
            h = float(self.beam_profile.get("height", 1.0))
            return self.frame.z_axis if h >= w else self.frame.y_axis
        return self.frame.y_axis

    def to_dict(self) -> dict[str, Any]:
        return {
            "property_id": self.property_id,
            "region": self.region,
            "material": self.material,
            "section_type": self.section_type,
            "thickness": self.thickness,
            "beam_profile": dict(self.beam_profile) if self.beam_profile else None,
            "frame": self.frame.to_dict(),
            "priority": self.priority,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SectionAssignment:
        return cls(
            property_id=int(data["property_id"]),
            region=str(data["region"]),
            material=str(data["material"]),
            section_type=str(data.get("section_type", "solid")),
            thickness=data.get("thickness"),
            beam_profile=data.get("beam_profile"),
            frame=LocalFrame.from_dict(data.get("frame") or {}),
            priority=int(data.get("priority", 0)),
        )


@dataclass
class TimeFunction:
    """Scalar multiplier f(t): constant, ramp, piecewise table or periodic."""

    name: str
    kind: str = "constant"  # "constant", "ramp", "table", "periodic"
    value: float = 1.0
    t_start: float = 0.0
    t_end: float = 1.0
    table: list[tuple[float, float]] = field(default_factory=list)
    period: float = 1.0
    amplitude: float = 1.0
    extrapolation: str = "clamp"  # "clamp" or "zero"
    time_unit: str = "s"

    def evaluate(self, t: float) -> float:
        t = float(t)
        if self.kind == "constant":
            return float(self.value)
        if self.kind == "ramp":
            if t <= self.t_start:
                return 0.0
            if t >= self.t_end:
                return float(self.value)
            return float(self.value * (t - self.t_start) / (self.t_end - self.t_start))
        if self.kind == "periodic":
            return float(self.amplitude * math.sin(2.0 * math.pi * t / self.period))
        if self.kind == "table":
            if not self.table:
                return 0.0
            pts = sorted(self.table, key=lambda pair: pair[0])
            ts = np.array([p[0] for p in pts], dtype=float)
            vs = np.array([p[1] for p in pts], dtype=float)
            if self.extrapolation == "zero" and (t < ts[0] or t > ts[-1]):
                return 0.0
            return float(np.interp(t, ts, vs))
        raise ValueError(f"unknown time function kind {self.kind!r}")

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "kind": self.kind,
            "value": self.value,
            "t_start": self.t_start,
            "t_end": self.t_end,
            "table": [list(p) for p in self.table],
            "period": self.period,
            "amplitude": self.amplitude,
            "extrapolation": self.extrapolation,
            "time_unit": self.time_unit,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> TimeFunction:
        return cls(
            name=str(data["name"]),
            kind=str(data.get("kind", "constant")),
            value=float(data.get("value", 1.0)),
            t_start=float(data.get("t_start", 0.0)),
            t_end=float(data.get("t_end", 1.0)),
            table=[(float(a), float(b)) for a, b in (data.get("table") or ())],
            period=float(data.get("period", 1.0)),
            amplitude=float(data.get("amplitude", 1.0)),
            extrapolation=str(data.get("extrapolation", "clamp")),
            time_unit=str(data.get("time_unit", "s")),
        )


@dataclass
class BoundaryCondition:
    """A typed boundary condition or load attached to a named region."""

    name: str
    kind: str  # displacement, force, pressure, gravity, temperature, flux, convection, velocity, outlet
    region: str
    value: Any  # scalar or 3-vector (None components mean free DOF for displacement)
    stage: Optional[str] = None
    distribution: str = "traction"  # "traction" (per area) or "total_force"
    time_function: Optional[str] = None
    unit: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "kind": self.kind,
            "region": self.region,
            "value": self.value,
            "stage": self.stage,
            "distribution": self.distribution,
            "time_function": self.time_function,
            "unit": self.unit,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> BoundaryCondition:
        return cls(**data)


def integrate_load_resultant(mesh, bc: BoundaryCondition) -> dict[str, Any]:
    """Integrate force/pressure resultant over the 2D facets of ``bc.region``.

    For ``kind == "pressure"``, integrates ``p * n dA`` (so reversing facet
    normals flips the resultant sign, and refining the mesh preserves magnitude).
    For ``kind == "force"`` with ``distribution == "traction"``, integrates
    ``t dA``; with ``distribution == "total_force"``, returns the total vector
    directly alongside the region area.
    """
    cells = _region_cell_indices(mesh, bc.region)
    pts = np.asarray(mesh.points, dtype=float)
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])

    area = 0.0
    area_vec = np.zeros(3, dtype=float)
    offset = 0
    cell_set = set(int(c) for c in cells)
    for block in mesh.cells:
        if block.dim == 2:
            data = np.asarray(block.data, dtype=np.int64)
            for local_i, row in enumerate(data):
                if (offset + local_i) not in cell_set:
                    continue
                if len(row) == 3:
                    tris = [(row[0], row[1], row[2])]
                elif len(row) >= 4:
                    tris = [
                        (row[0], row[k], row[k + 1]) for k in range(1, len(row) - 1)
                    ]
                else:
                    continue
                for a, b, c in tris:
                    cross = 0.5 * np.cross(pts[b] - pts[a], pts[c] - pts[a])
                    area += float(np.linalg.norm(cross))
                    area_vec += cross
        offset += len(block)

    if bc.kind == "pressure":
        p = float(bc.value)
        resultant = p * area_vec
    elif bc.kind == "force":
        vec = np.asarray(bc.value, dtype=float).reshape(3)
        resultant = vec if bc.distribution == "total_force" else vec * area
    else:
        raise ValueError(
            f"resultant integration is for pressure/force, not {bc.kind!r}"
        )

    return {
        "region": bc.region,
        "area": area,
        "resultant": resultant.tolist(),
        "magnitude": float(np.linalg.norm(resultant)),
    }


@dataclass
class PreflightIssue:
    """One blocking error or warning from preflight case validation."""

    severity: str  # "error" or "warning"
    code: str
    message: str
    target: str = ""
    affected_ids: list[int] = field(default_factory=list)


@dataclass
class ProblemDefinition:
    """Complete simulation setup attached to a study (18.4.1–18.4.3)."""

    name: str = "Study"
    problem_type: str = "linear_elasticity"
    length_unit: str = "m"
    force_unit: str = "N"
    time_unit: str = "s"
    stages: list[AnalysisStage] = field(default_factory=list)
    materials: dict[str, Material] = field(default_factory=dict)
    sections: list[SectionAssignment] = field(default_factory=list)
    conditions: list[BoundaryCondition] = field(default_factory=list)
    time_functions: dict[str, TimeFunction] = field(default_factory=dict)
    stale: bool = False
    stale_reason: str = ""

    def __post_init__(self):
        if self.problem_type not in BUILTIN_PROBLEM_TYPES:
            raise ValueError(f"unknown problem type {self.problem_type!r}")
        if not self.stages:
            if self.problem_type == "thermal_expansion":
                self.stages = [
                    AnalysisStage("thermal", "steady_heat", time_unit=self.time_unit),
                    AnalysisStage(
                        "structural",
                        "linear_elasticity",
                        time_unit=self.time_unit,
                        handoff_from="thermal",
                        handoff_fields=["TEMPERATURE"],
                    ),
                ]
            else:
                self.stages = [
                    AnalysisStage(
                        "stage_1", self.problem_type, time_unit=self.time_unit
                    )
                ]

    def add_material_from_library(
        self, library: MaterialLibrary, name: str
    ) -> Material:
        mat = library.copy_for_case(name)
        self.materials[mat.name] = mat
        return mat

    def assign_section(self, assignment: SectionAssignment) -> None:
        self.sections.append(assignment)

    def add_condition(self, bc: BoundaryCondition) -> None:
        self.conditions.append(bc)

    def validate(self, mesh) -> list[PreflightIssue]:
        """Run full preflight validation on ``mesh`` and this problem definition."""
        issues: list[PreflightIssue] = []
        spec = BUILTIN_PROBLEM_TYPES[self.problem_type]

        # 1. Unit checks
        if self.length_unit not in SUPPORTED_UNITS["length"]:
            issues.append(
                PreflightIssue(
                    "error",
                    "unit_length",
                    f"unsupported length unit {self.length_unit!r}",
                )
            )
        if self.time_unit not in SUPPORTED_UNITS["time"]:
            issues.append(
                PreflightIssue(
                    "error", "unit_time", f"unsupported time unit {self.time_unit!r}"
                )
            )
        for st in self.stages:
            if st.time_unit != self.time_unit:
                issues.append(
                    PreflightIssue(
                        "error",
                        "stage_time_unit_mismatch",
                        f"stage {st.name!r} time_unit {st.time_unit!r} != study time_unit {self.time_unit!r}",
                        target=f"stage:{st.name}",
                    )
                )

        # 2. Element compatibility
        for b_idx, block in enumerate(mesh.cells):
            if block.type not in spec.supported_elements:
                issues.append(
                    PreflightIssue(
                        "error",
                        "unsupported_element",
                        f"block {b_idx} cell type {block.type!r} is not supported by {self.problem_type}",
                        target=f"block:{b_idx}",
                    )
                )

        # 3. Materials validation & required properties
        for mname, mat in self.materials.items():
            for err in mat.validate():
                issues.append(
                    PreflightIssue(
                        "error", "invalid_material", err, target=f"material:{mname}"
                    )
                )
            for req in spec.required_material_props:
                if req not in mat.properties and req not in mat.temperature_tables:
                    issues.append(
                        PreflightIssue(
                            "error",
                            "missing_material_property",
                            f"material {mname!r} is missing required property {req}",
                            target=f"material:{mname}",
                        )
                    )

        # 4. Duplicate property IDs, missing materials, uncovered volume elements
        seen_prop_ids: set[int] = set()
        covered_cells: set[int] = set()
        cell_owners: dict[int, list[SectionAssignment]] = {}
        for sec in self.sections:
            if sec.property_id in seen_prop_ids:
                issues.append(
                    PreflightIssue(
                        "error",
                        "duplicate_property_id",
                        f"duplicate property_id {sec.property_id}",
                        target=f"section:{sec.region}",
                    )
                )
            seen_prop_ids.add(sec.property_id)
            if sec.material not in self.materials:
                issues.append(
                    PreflightIssue(
                        "error",
                        "missing_material",
                        f"section on {sec.region!r} references unknown material {sec.material!r}",
                        target=f"section:{sec.region}",
                    )
                )
            idx = _region_cell_indices(mesh, sec.region)
            if len(idx) == 0:
                issues.append(
                    PreflightIssue(
                        "error",
                        "empty_section_region",
                        f"section region {sec.region!r} matches 0 elements",
                        target=f"section:{sec.region}",
                    )
                )
            for c in idx:
                ci = int(c)
                covered_cells.add(ci)
                cell_owners.setdefault(ci, []).append(sec)

        # Check conflicting assignments with same priority
        conflicting = [
            c
            for c, owners in cell_owners.items()
            if len(owners) > 1 and len({o.priority for o in owners}) < len(owners)
        ]
        if conflicting:
            issues.append(
                PreflightIssue(
                    "warning",
                    "conflicting_section_assignment",
                    f"{len(conflicting)} element(s) have conflicting section assignments with equal priority",
                    affected_ids=sorted(conflicting)[:50],
                )
            )

        # Check uncovered primary-dimension elements
        max_dim = max((b.dim for b in mesh.cells), default=0)
        primary_cells: list[int] = []
        offset = 0
        for b in mesh.cells:
            if b.dim == max_dim:
                primary_cells.extend(range(offset, offset + len(b)))
            offset += len(b)
        uncovered = [c for c in primary_cells if c not in covered_cells]
        if uncovered:
            issues.append(
                PreflightIssue(
                    "error",
                    "uncovered_elements",
                    f"{len(uncovered)} primary element(s) have no material/section assignment",
                    affected_ids=uncovered[:50],
                )
            )

        # 5. Boundary conditions: supported kinds, non-empty regions, conflicts, supports
        has_support = False
        prescribed_by_region: dict[
            tuple[str, str, Optional[str]], list[BoundaryCondition]
        ] = {}
        for bc in self.conditions:
            if bc.kind not in spec.supported_conditions:
                issues.append(
                    PreflightIssue(
                        "error",
                        "unsupported_condition",
                        f"condition {bc.name!r} of kind {bc.kind!r} not supported by {self.problem_type}",
                        target=f"bc:{bc.name}",
                    )
                )
            if bc.kind in ("displacement", "temperature"):
                has_support = True
                prescribed_by_region.setdefault(
                    (bc.region, bc.kind, bc.stage), []
                ).append(bc)
            if bc.time_function and bc.time_function not in self.time_functions:
                issues.append(
                    PreflightIssue(
                        "error",
                        "missing_time_function",
                        f"condition {bc.name!r} references unknown time function {bc.time_function!r}",
                        target=f"bc:{bc.name}",
                    )
                )
            # Check region exists in mesh (as region, cell_set or point_set)
            r_cells = _region_cell_indices(mesh, bc.region)
            has_pset = bc.region in (getattr(mesh, "point_sets", None) or {})
            has_reg_obj = any(
                r.name == bc.region for r in (getattr(mesh, "regions", None) or [])
            )
            if len(r_cells) == 0 and not has_pset and not has_reg_obj:
                issues.append(
                    PreflightIssue(
                        "error",
                        "missing_bc_region",
                        f"condition {bc.name!r} references missing/empty region {bc.region!r}",
                        target=f"bc:{bc.name}",
                    )
                )

        for (rname, kind, _stage), bcs in prescribed_by_region.items():
            if len(bcs) > 1:
                names = [b.name for b in bcs]
                issues.append(
                    PreflightIssue(
                        "error",
                        "conflicting_prescribed_bc",
                        f"conflicting prescribed {kind} conditions on region {rname!r}: {names}",
                        target=f"region:{rname}",
                    )
                )

        if not has_support:
            issues.append(
                PreflightIssue(
                    "error",
                    "missing_supports",
                    f"no essential boundary condition (support/fixed DOF) defined for {self.problem_type}",
                )
            )

        return issues

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": PROBLEM_SCHEMA_VERSION,
            "name": self.name,
            "problem_type": self.problem_type,
            "length_unit": self.length_unit,
            "force_unit": self.force_unit,
            "time_unit": self.time_unit,
            "stages": [s.to_dict() for s in self.stages],
            "materials": {k: m.to_dict() for k, m in self.materials.items()},
            "sections": [s.to_dict() for s in self.sections],
            "conditions": [c.to_dict() for c in self.conditions],
            "time_functions": {
                k: tf.to_dict() for k, tf in self.time_functions.items()
            },
            "stale": self.stale,
            "stale_reason": self.stale_reason,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> ProblemDefinition:
        return cls(
            name=str(data.get("name", "Study")),
            problem_type=str(data.get("problem_type", "linear_elasticity")),
            length_unit=str(data.get("length_unit", "m")),
            force_unit=str(data.get("force_unit", "N")),
            time_unit=str(data.get("time_unit", "s")),
            stages=[AnalysisStage.from_dict(s) for s in (data.get("stages") or ())],
            materials={
                k: Material.from_dict(v)
                for k, v in (data.get("materials") or {}).items()
            },
            sections=[
                SectionAssignment.from_dict(s) for s in (data.get("sections") or ())
            ],
            conditions=[
                BoundaryCondition.from_dict(c) for c in (data.get("conditions") or ())
            ],
            time_functions={
                k: TimeFunction.from_dict(v)
                for k, v in (data.get("time_functions") or {}).items()
            },
            stale=bool(data.get("stale", False)),
            stale_reason=str(data.get("stale_reason", "")),
        )
