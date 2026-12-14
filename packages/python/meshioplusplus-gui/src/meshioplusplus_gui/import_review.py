"""Import review, unit conversion vs relabelling and assembly instances (18.2.1).

Nothing here imports Qt or VTK. Reads lightweight metadata before loading heavy
files, converts or relabels units using ``meshioplusplus`` unit helpers, and
tracks repeated assembly instances with distinct IDs, transforms, suppression,
exploded-view offsets and a parts list (BOM).
"""

from __future__ import annotations

import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from .measurements import _triangle_soup

LENGTH_TO_METRES = {
    "m": 1.0,
    "mm": 1e-3,
    "cm": 1e-2,
    "in": 0.0254,
    "ft": 0.3048,
}


@dataclass
class ImportMetadata:
    """Lightweight pre-load summary of a mesh/CAD file."""

    path: str
    file_format: str
    file_size_bytes: int
    companions: list[str] = field(default_factory=list)
    num_points: Optional[int] = None
    num_cells: Optional[int] = None
    bounds: Optional[tuple[list[float], list[float]]] = None
    crs: Optional[str] = None
    units: Optional[str] = None
    unsupported_attributes: list[str] = field(default_factory=list)


def inspect_import_file(path: str | Path) -> ImportMetadata:
    """Inspect a file's format, companion files and lightweight metadata."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"no file at {p}")
    ext = p.suffix.lstrip(".").lower() or "unknown"
    companions = [
        str(cand.name)
        for cand in sorted(p.parent.glob(f"{p.stem}.*"))
        if cand != p and cand.is_file()
    ]
    num_points = num_cells = None
    bounds = None
    crs = None
    if hasattr(mio, "read_metadata"):
        try:
            meta = mio.read_metadata(str(p))
            if isinstance(meta, dict):
                num_points = meta.get("num_points")
                num_cells = meta.get("num_cells")
        except Exception:
            pass
    if num_points is None:
        mesh = mio.read(str(p))
        pts = np.asarray(mesh.points, dtype=float)
        num_points = int(len(pts))
        num_cells = int(sum(len(b) for b in mesh.cells))
        if len(pts):
            if pts.shape[1] < 3:
                pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
            bounds = (pts.min(axis=0).tolist(), pts.max(axis=0).tolist())
        if hasattr(mio, "mesh_crs"):
            try:
                crs = mio.mesh_crs(mesh)
            except Exception:
                crs = None
    return ImportMetadata(
        path=str(p),
        file_format=ext,
        file_size_bytes=int(p.stat().st_size),
        companions=companions,
        num_points=num_points,
        num_cells=num_cells,
        bounds=bounds,
        crs=crs,
    )


def scale_factor(source_unit: str, target_unit: str) -> float:
    if source_unit not in LENGTH_TO_METRES:
        raise ValueError(f"unsupported source unit {source_unit!r}")
    if target_unit not in LENGTH_TO_METRES:
        raise ValueError(f"unsupported target unit {target_unit!r}")
    return LENGTH_TO_METRES[source_unit] / LENGTH_TO_METRES[target_unit]


def apply_unit_import(
    mesh,
    *,
    source_unit: str = "mm",
    target_unit: str = "m",
    mode: str = "convert",  # "convert" scales coordinates; "relabel" keeps numeric values
    translation: tuple[float, float, float] = (0.0, 0.0, 0.0),
):
    """Convert or relabel a mesh's length units and apply an optional placement shift."""
    if mode not in ("convert", "relabel"):
        raise ValueError("mode must be 'convert' or 'relabel'")
    factor = scale_factor(source_unit, target_unit) if mode == "convert" else 1.0
    pts = np.asarray(mesh.points, dtype=float).copy()
    if pts.shape[1] < 3:
        pts = np.hstack([pts, np.zeros((len(pts), 3 - pts.shape[1]))])
    pts = pts * factor + np.asarray(translation, dtype=float)
    out = mio.Mesh(
        pts,
        [(b.type, np.array(b.data, copy=True)) for b in mesh.cells],
        point_data={k: np.array(v, copy=True) for k, v in mesh.point_data.items()},
        cell_data={
            k: [np.array(a, copy=True) for a in v] for k, v in mesh.cell_data.items()
        },
        cell_sets={
            k: [np.array(a, copy=True) for a in v]
            for k, v in (getattr(mesh, "cell_sets", None) or {}).items()
        },
        field_data=dict(getattr(mesh, "field_data", {}) or {}),
    )
    out.field_data["meshio:length_unit"] = np.array([target_unit])
    return out


@dataclass
class PartInstance:
    """One placed instance of a source part inside an assembly."""

    instance_id: str
    part_name: str
    source_path: str
    source_unit: str = "m"
    target_unit: str = "m"
    translation: tuple[float, float, float] = (0.0, 0.0, 0.0)
    suppressed: bool = False
    surface_area: float = 0.0
    bounds: tuple[list[float], list[float]] = field(
        default_factory=lambda: ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    )

    def to_dict(self) -> dict[str, Any]:
        return {
            "instance_id": self.instance_id,
            "part_name": self.part_name,
            "source_path": self.source_path,
            "source_unit": self.source_unit,
            "target_unit": self.target_unit,
            "translation": list(self.translation),
            "suppressed": self.suppressed,
            "surface_area": self.surface_area,
            "bounds": [list(self.bounds[0]), list(self.bounds[1])],
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> PartInstance:
        b = data.get("bounds") or ([0, 0, 0], [0, 0, 0])
        return cls(
            instance_id=str(data["instance_id"]),
            part_name=str(data["part_name"]),
            source_path=str(data["source_path"]),
            source_unit=str(data.get("source_unit", "m")),
            target_unit=str(data.get("target_unit", "m")),
            translation=tuple(float(v) for v in data.get("translation", (0, 0, 0))),
            suppressed=bool(data.get("suppressed", False)),
            surface_area=float(data.get("surface_area", 0.0)),
            bounds=(list(b[0]), list(b[1])),
        )


class AssemblyManager:
    """Tracks repeated part instances, exploded offsets and a BOM parts list."""

    def __init__(self, study_unit: str = "m"):
        self.study_unit = study_unit
        self.instances: dict[str, PartInstance] = {}

    def import_instance(
        self,
        session,
        path: str | Path,
        *,
        part_name: Optional[str] = None,
        source_unit: str = "mm",
        mode: str = "convert",
        translation: tuple[float, float, float] = (0.0, 0.0, 0.0),
    ) -> tuple[PartInstance, Any]:
        p = Path(path)
        raw = mio.read(str(p))
        placed = apply_unit_import(
            raw,
            source_unit=source_unit,
            target_unit=self.study_unit,
            mode=mode,
            translation=translation,
        )
        pname = part_name or p.stem
        doc = session.add(placed, pname, source=str(p))
        pts = np.asarray(placed.points, dtype=float)
        bounds = (pts.min(axis=0).tolist(), pts.max(axis=0).tolist())
        surf = (
            mio.extract_surface(placed)
            if any(b.dim == 3 for b in placed.cells)
            else placed
        )
        spts, tris = _triangle_soup(surf)
        area = (
            float(
                (
                    0.5
                    * np.linalg.norm(
                        np.cross(
                            spts[tris[:, 1]] - spts[tris[:, 0]],
                            spts[tris[:, 2]] - spts[tris[:, 0]],
                        ),
                        axis=1,
                    )
                ).sum()
            )
            if len(tris)
            else 0.0
        )
        inst = PartInstance(
            instance_id=f"{pname}_{uuid.uuid4().hex[:6]}",
            part_name=pname,
            source_path=str(p),
            source_unit=source_unit,
            target_unit=self.study_unit,
            translation=tuple(float(v) for v in translation),
            surface_area=area,
            bounds=bounds,
        )
        self.instances[inst.instance_id] = inst
        return inst, doc

    def exploded_offsets(self, factor: float = 0.5) -> dict[str, list[float]]:
        active = [i for i in self.instances.values() if not i.suppressed]
        if not active:
            return {}
        centers = {
            i.instance_id: 0.5 * (np.asarray(i.bounds[0]) + np.asarray(i.bounds[1]))
            for i in active
        }
        centroid = np.mean(list(centers.values()), axis=0)
        return {
            iid: ((c - centroid) * float(factor)).tolist() for iid, c in centers.items()
        }

    def parts_list(self) -> list[dict[str, Any]]:
        """Bill of materials grouping active instances by source path and part name."""
        grouped: dict[tuple[str, str], list[PartInstance]] = {}
        for inst in self.instances.values():
            if inst.suppressed:
                continue
            grouped.setdefault((inst.part_name, inst.source_path), []).append(inst)
        return [
            {
                "part_name": pname,
                "source_path": spath,
                "quantity": len(items),
                "instance_ids": [i.instance_id for i in items],
                "unit_surface_area": items[0].surface_area,
                "total_surface_area": sum(i.surface_area for i in items),
                "unit": self.study_unit,
            }
            for (pname, spath), items in sorted(grouped.items())
        ]
