"""Meshing recipes, provider availability and size estimation (18.3.1).

Nothing here imports Qt or VTK. Guides users from geometry/surface inputs to
compatible element families and installed providers, estimates cell counts from
size controls, stores named recipes and falls back cleanly (or gives a precise
explanation) when an optional provider is not installed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio


@dataclass
class ProviderInfo:
    """Installation status and capabilities of one meshing backend."""

    name: str
    available: bool
    supported_inputs: tuple[str, ...]
    element_families: tuple[str, ...]
    reason: str = ""


def provider_status() -> dict[str, ProviderInfo]:
    """Query which meshing providers are available in the active ``meshioplusplus`` build."""
    has_netgen = bool(getattr(mio, "__has_netgen__", False))
    has_mmg = bool(getattr(mio, "__has_mmg__", False))
    has_occt = bool(getattr(mio, "__has_occt__", False))
    return {
        "native": ProviderInfo(
            name="native",
            available=True,
            supported_inputs=("surface", "cad_json", "volume"),
            element_families=("triangle", "tetra", "wedge", "hexahedron"),
            reason="built-in C++ core",
        ),
        "netgen": ProviderInfo(
            name="netgen",
            available=has_netgen,
            supported_inputs=("surface", "cad_brep"),
            element_families=("triangle", "tetra", "tetra10"),
            reason=(
                "installed"
                if has_netgen
                else "install meshioplusplus-netgen or build with -DMESHIOPLUSPLUS_WITH_NETGEN=ON"
            ),
        ),
        "mmg": ProviderInfo(
            name="mmg",
            available=has_mmg,
            supported_inputs=("surface", "volume"),
            element_families=("triangle", "tetra"),
            reason=(
                "installed"
                if has_mmg
                else "install meshioplusplus-mmg or build with -DMESHIOPLUSPLUS_WITH_MMG=ON"
            ),
        ),
        "occt": ProviderInfo(
            name="occt",
            available=has_occt,
            supported_inputs=("step", "iges"),
            element_families=("triangle",),
            reason=(
                "installed"
                if has_occt
                else "install meshioplusplus-occt or build with OpenCASCADE"
            ),
        ),
    }


@dataclass
class MeshingRecipe:
    """Named, serializable meshing recipe with local size controls and units."""

    name: str
    target_size: float
    element_family: str = "triangle"  # "triangle", "tetra", "quad", "hexahedron"
    order: int = 1
    provider: str = "native"
    unit: str = "m"
    face_sizes: dict[int, float] = field(default_factory=dict)
    edge_sizes: dict[int, float] = field(default_factory=dict)
    curvature_factor: Optional[float] = None
    seed: int = 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "target_size": self.target_size,
            "element_family": self.element_family,
            "order": self.order,
            "provider": self.provider,
            "unit": self.unit,
            "face_sizes": {str(k): float(v) for k, v in self.face_sizes.items()},
            "edge_sizes": {str(k): float(v) for k, v in self.edge_sizes.items()},
            "curvature_factor": self.curvature_factor,
            "seed": self.seed,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> MeshingRecipe:
        return cls(
            name=str(data["name"]),
            target_size=float(data["target_size"]),
            element_family=str(data.get("element_family", "triangle")),
            order=int(data.get("order", 1)),
            provider=str(data.get("provider", "native")),
            unit=str(data.get("unit", "m")),
            face_sizes={
                int(k): float(v) for k, v in (data.get("face_sizes") or {}).items()
            },
            edge_sizes={
                int(k): float(v) for k, v in (data.get("edge_sizes") or {}).items()
            },
            curvature_factor=data.get("curvature_factor"),
            seed=int(data.get("seed", 0)),
        )


def estimate_cell_count(mesh, recipe: MeshingRecipe) -> int:
    """Estimate expected surface or volume cell count for ``recipe`` on ``mesh``."""
    pts = np.asarray(mesh.points, dtype=float)
    if len(pts) == 0 or recipe.target_size <= 0.0:
        return 0
    span = pts.max(axis=0) - pts.min(axis=0)
    h = float(recipe.target_size)
    if recipe.element_family in ("tetra", "hexahedron"):
        vol = float(np.prod(np.maximum(span, h)))
        cell_vol = (h**3) / (6.0 if recipe.element_family == "tetra" else 1.0)
        return max(1, int(round(vol / max(cell_vol, 1e-18))))
    # Surface area estimate from bounding box
    if len(span) == 2:
        area = float(span[0] * span[1])
    else:
        area = float(2.0 * (span[0] * span[1] + span[1] * span[2] + span[2] * span[0]))
    cell_area = (0.433 * h**2) if recipe.element_family == "triangle" else (h**2)
    return max(1, int(round(area / max(cell_area, 1e-18))))


def run_meshing_recipe(
    mesh, recipe: MeshingRecipe, *, allow_fallback: bool = True
) -> dict[str, Any]:
    """Execute ``recipe`` on ``mesh`` with provider availability check and fallback."""
    status = provider_status()
    prov = status.get(recipe.provider)
    used_provider = recipe.provider
    warnings: list[str] = []
    if prov is None or not prov.available:
        reason = (
            prov.reason if prov is not None else f"unknown provider {recipe.provider!r}"
        )
        if not allow_fallback:
            raise RuntimeError(
                f"meshing provider {recipe.provider!r} unavailable: {reason}"
            )
        used_provider = "native"
        warnings.append(
            f"provider {recipe.provider!r} unavailable ({reason}); fell back to 'native'"
        )

    is_cad = isinstance(getattr(mesh, "info", None), dict) and isinstance(
        mesh.info.get("brep"), dict
    )
    if is_cad and recipe.element_family == "triangle":
        kwargs: dict[str, Any] = {}
        if recipe.face_sizes:
            kwargs["face_sizes"] = dict(recipe.face_sizes)
        if recipe.edge_sizes:
            kwargs["edge_sizes"] = dict(recipe.edge_sizes)
        out = mio.mesh_cad_surface(mesh, recipe.target_size, **kwargs)
    elif recipe.element_family == "tetra":
        out = mio.tetrahedralize(mesh, max_size=recipe.target_size)
    else:
        out = mio.remesh(mesh, target_edge_length=recipe.target_size)

    return {
        "mesh": out,
        "recipe": recipe.name,
        "provider_used": used_provider,
        "estimated_cells": estimate_cell_count(mesh, recipe),
        "actual_cells": int(sum(len(b) for b in out.cells)),
        "warnings": warnings,
    }
