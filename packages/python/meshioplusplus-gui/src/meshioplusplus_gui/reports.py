"""Baseline/candidate comparison, PNG sequence export and HTML reports (18.6.6).

Nothing here imports Qt or VTK (PNG sequence export imports :mod:`.render` only
when invoked). Reports are self-contained HTML documents embedding source file
hashes, units, preparation/preflight checks, convergence summaries, comparison
tables and replay settings so they rebuild reproducibly after moving a study.
"""

from __future__ import annotations

import html
import json
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

import numpy as np

import meshioplusplus as mio

from .calculator import field_array
from .project import atomic_write_text


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


@dataclass
class ComparisonResult:
    """Signed and relative field comparison between baseline and candidate meshes."""

    field_name: str
    alignment: str  # "id" or "interpolate"
    signed_diff: np.ndarray
    relative_diff: np.ndarray
    max_abs_diff: float
    rms_diff: float
    max_rel_diff: Optional[float]
    coverage_fraction: float
    zero_reference_count: int
    pass_band: Optional[float] = None
    passed: bool = True

    def summary(self) -> dict[str, Any]:
        return {
            "field_name": self.field_name,
            "alignment": self.alignment,
            "max_abs_diff": self.max_abs_diff,
            "rms_diff": self.rms_diff,
            "max_rel_diff": self.max_rel_diff,
            "coverage_fraction": self.coverage_fraction,
            "zero_reference_count": self.zero_reference_count,
            "pass_band": self.pass_band,
            "passed": self.passed,
        }


def compare_results(
    baseline_mesh,
    candidate_mesh,
    field_name: str,
    *,
    transfer: str = "auto",
    component=None,
    source=None,
    target=None,
    zero_tol: float = 1e-12,
    pass_band: Optional[float] = None,
) -> ComparisonResult:
    """Compare ``field_name`` on ``candidate_mesh`` against ``baseline_mesh``.

    When point/cell counts match and ``transfer in ("auto", "id")``, aligns
    directly by entity ID; otherwise transfers ``candidate_mesh`` onto
    ``baseline_mesh`` via :func:`meshioplusplus.interpolate` (requiring explicit
    ``transfer="interpolate"`` or ``"auto"``). Zero baseline references are
    handled explicitly (NaN in relative diff, counted in ``zero_reference_count``).
    """
    assoc_b, arr_b = field_array(baseline_mesh, field_name)
    assoc_c, arr_c = field_array(candidate_mesh, field_name)
    if assoc_b != assoc_c:
        raise ValueError(
            f"field {field_name!r} association differs: {assoc_b} vs {assoc_c}"
        )

    same_shape = arr_b.shape == arr_c.shape
    if same_shape and transfer in ("auto", "id"):
        aligned_c = arr_c
        alignment = "id"
    elif transfer in ("auto", "interpolate"):
        if assoc_b != "point":
            raise ValueError("interpolation transfer requires a point field")
        bare = field_name.split(":", 1)[1] if ":" in field_name else field_name
        mapped = mio.interpolate(
            candidate_mesh,
            baseline_mesh,
            method="barycentric",
            arrays=[bare],
            default_value=float("nan"),
            on_conflict="overwrite",
        )
        aligned_c = np.asarray(mapped.point_data[bare], dtype=float)
        alignment = "interpolate"
    else:
        raise ValueError(
            f"mesh sizes differ ({arr_b.shape} vs {arr_c.shape}) and transfer={transfer!r} forbids interpolation"
        )

    from .field_units import convert, describe
    from .results_display import component_values

    aligned_c = convert(
        aligned_c,
        source or describe(candidate_mesh, field_name),
        target or describe(baseline_mesh, field_name),
    )
    if component is not None:
        aligned_c = component_values(aligned_c, component)
        arr_b = component_values(arr_b, component)
    diff = aligned_c - arr_b
    mag_b = np.abs(arr_b) if arr_b.ndim == 1 else np.linalg.norm(arr_b, axis=1)
    mag_diff = np.abs(diff) if diff.ndim == 1 else np.linalg.norm(diff, axis=1)
    valid = np.isfinite(mag_diff) & np.isfinite(mag_b)
    coverage = float(np.mean(valid)) if len(valid) else 0.0

    rel = np.full(len(mag_b), np.nan, dtype=float)
    nz = valid & (mag_b > zero_tol)
    zero_count = int(np.sum(valid & (mag_b <= zero_tol)))
    rel[nz] = mag_diff[nz] / mag_b[nz]

    max_abs = float(np.max(mag_diff[valid])) if np.any(valid) else float("nan")
    rms = (
        float(np.sqrt(np.mean(mag_diff[valid] ** 2))) if np.any(valid) else float("nan")
    )
    max_rel = float(np.max(rel[nz])) if np.any(nz) else None
    passed = (
        True
        if pass_band is None
        else (bool(np.isfinite(max_abs)) and max_abs <= pass_band)
    )

    return ComparisonResult(
        field_name=field_name,
        alignment=alignment,
        signed_diff=diff,
        relative_diff=rel,
        max_abs_diff=max_abs,
        rms_diff=rms,
        max_rel_diff=max_rel,
        coverage_fraction=coverage,
        zero_reference_count=zero_count,
        pass_band=pass_band,
        passed=passed,
    )


@dataclass
class SceneSpec:
    """Serializable scene settings for reproducible screenshots and animations."""

    name: str
    color_by: Optional[str] = None
    cmap: str = "rainbow"
    range: Optional[tuple[float, float]] = None
    camera: Optional[dict[str, Any]] = None
    size: tuple[int, int] = (800, 600)
    layers: list[dict[str, Any]] = field(default_factory=list)
    legends: list[dict[str, Any]] = field(default_factory=list)
    source_revisions: dict[str, str] = field(default_factory=dict)
    physical_time: Optional[float] = None
    solo_layer: Optional[str] = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "color_by": self.color_by,
            "cmap": self.cmap,
            "range": list(self.range) if self.range is not None else None,
            "camera": dict(self.camera) if self.camera else None,
            "size": list(self.size),
            "layers": [dict(layer) for layer in self.layers],
            "legends": [dict(leg) for leg in self.legends],
            "source_revisions": dict(self.source_revisions),
            "physical_time": self.physical_time,
            "solo_layer": self.solo_layer,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SceneSpec:
        rng = data.get("range")
        sz = data.get("size") or (800, 600)
        return cls(
            name=str(data["name"]),
            color_by=data.get("color_by"),
            cmap=str(data.get("cmap", "rainbow")),
            range=(float(rng[0]), float(rng[1])) if rng is not None else None,
            camera=dict(data["camera"]) if data.get("camera") else None,
            size=(int(sz[0]), int(sz[1])),
            layers=[dict(layer) for layer in (data.get("layers") or ())],
            legends=[dict(leg) for leg in (data.get("legends") or ())],
            source_revisions=dict(data.get("source_revisions") or {}),
            physical_time=data.get("physical_time"),
            solo_layer=data.get("solo_layer"),
        )


def export_png_sequence(
    session,
    output_dir: str | Path,
    *,
    steps: Optional[list[int]] = None,
    size: tuple[int, int] = (640, 480),
    prefix: str = "frame",
) -> list[Path]:
    """Render a series document to a fixed-resolution PNG sequence (no video encoder required)."""
    from .render import screenshot

    doc = session._require(None)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    if doc.series is None:
        target = out / f"{prefix}_0000.png"
        screenshot(session, str(target), size=size)
        return [target]

    step_list = (
        list(range(len(doc.series))) if steps is None else [int(s) for s in steps]
    )
    written: list[Path] = []
    orig_step = doc.step
    try:
        for idx, step in enumerate(step_list):
            session.set_step(step, doc.name)
            target = out / f"{prefix}_{idx:04d}.png"
            screenshot(session, str(target), size=size)
            written.append(target)
    finally:
        session.set_step(orig_step, doc.name)
    return written


@dataclass
class EngineeringReport:
    """Structured engineering report that renders to self-contained HTML and JSON."""

    title: str
    study_id: str = ""
    units: dict[str, str] = field(default_factory=dict)
    source_hashes: dict[str, str] = field(default_factory=dict)
    preflight_issues: list[dict[str, Any]] = field(default_factory=list)
    convergence: Optional[dict[str, Any]] = None
    comparisons: list[dict[str, Any]] = field(default_factory=list)
    tables: dict[str, list[dict[str, Any]]] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    replay_log: list[str] = field(default_factory=list)
    generated_at: str = field(default_factory=_utc_now)

    def to_html(self) -> str:
        esc = html.escape
        parts = [
            "<!DOCTYPE html>",
            "<html lang='en'><head><meta charset='utf-8'>",
            f"<title>{esc(self.title)}</title>",
            "<style>body{font-family:system-ui,sans-serif;max-width:960px;margin:2rem auto;padding:0 1rem;color:#1e293b;}"
            "table{border-collapse:collapse;width:100%;margin:1rem 0;}th,td{border:1px solid #cbd5e1;padding:6px 10px;text-align:left;}"
            "th{background:#f1f5f9;}code,pre{background:#f8fafc;padding:2px 5px;border-radius:3px;}"
            ".pass{color:#15803d;font-weight:bold;}.fail{color:#b91c1c;font-weight:bold;}</style>",
            "</head><body>",
            f"<h1>{esc(self.title)}</h1>",
            f"<p><strong>Study ID:</strong> <code>{esc(self.study_id)}</code> &middot; "
            f"<strong>Generated:</strong> {esc(self.generated_at)}</p>",
        ]
        if self.units:
            parts.append("<h2>Units</h2><ul>")
            for k, v in sorted(self.units.items()):
                parts.append(f"<li>{esc(k)}: <code>{esc(v)}</code></li>")
            parts.append("</ul>")
        if self.source_hashes:
            parts.append(
                "<h2>Source Checksums (SHA-256)</h2><table><tr><th>File</th><th>SHA-256</th></tr>"
            )
            for k, v in sorted(self.source_hashes.items()):
                parts.append(
                    f"<tr><td>{esc(k)}</td><td><code>{esc(v)}</code></td></tr>"
                )
            parts.append("</table>")
        if self.preflight_issues:
            parts.append(
                "<h2>Preflight Checks</h2><table><tr><th>Severity</th><th>Code</th><th>Message</th></tr>"
            )
            for iss in self.preflight_issues:
                parts.append(
                    f"<tr><td>{esc(str(iss.get('severity', '')))}</td>"
                    f"<td><code>{esc(str(iss.get('code', '')))}</code></td>"
                    f"<td>{esc(str(iss.get('message', '')))}</td></tr>"
                )
            parts.append("</table>")
        if self.convergence:
            parts.append("<h2>Convergence Evidence</h2>")
            info = self.convergence
            if "solver_tolerance" in info and "reason" in info:
                from .convergence import chart_png

                css = "pass" if info["valid"] else "fail"
                if info.get("coverage_warning"):
                    parts.append(f'<p class="fail">{esc(info["coverage_warning"])}</p>')
                parts.append(f'<p class="{css}">{esc(info["reason"])}</p>')
                parts.append(
                    f'<img alt="Response against characteristic mesh size" src="data:image/png;base64,{chart_png(info)}">'
                )
                if not info["valid"]:
                    info = {k: v for k, v in info.items() if v is not None}
            parts.append(f"<pre>{esc(json.dumps(info, indent=2))}</pre>")
        if self.comparisons:
            parts.append(
                "<h2>Result Comparisons</h2><table><tr><th>Field</th><th>Alignment</th>"
                "<th>Max |Δ|</th><th>RMS Δ</th><th>Max Rel</th><th>Status</th></tr>"
            )
            for comp in self.comparisons:
                cls = "pass" if comp.get("passed", True) else "fail"
                status = "PASS" if comp.get("passed", True) else "FAIL"
                parts.append(
                    f"<tr><td>{esc(str(comp['field_name']))}</td>"
                    f"<td>{esc(str(comp['alignment']))}</td>"
                    f"<td>{comp['max_abs_diff']:.6g}</td>"
                    f"<td>{comp['rms_diff']:.6g}</td>"
                    f"<td>{comp['max_rel_diff'] if comp['max_rel_diff'] is not None else 'n/a'}</td>"
                    f"<td class='{cls}'>{status}</td></tr>"
                )
            parts.append("</table>")
        for tname, rows in self.tables.items():
            parts.append(f"<h2>{esc(tname)}</h2>")
            if rows:
                cols = list(rows[0].keys())
                parts.append(
                    "<table><tr>"
                    + "".join(f"<th>{esc(str(c))}</th>" for c in cols)
                    + "</tr>"
                )
                for row in rows:
                    parts.append(
                        "<tr>"
                        + "".join(f"<td>{esc(str(row.get(c, '')))}</td>" for c in cols)
                        + "</tr>"
                    )
                parts.append("</table>")
        if self.notes:
            parts.append("<h2>Notes</h2><ul>")
            for note in self.notes:
                parts.append(f"<li>{esc(note)}</li>")
            parts.append("</ul>")
        if self.replay_log:
            parts.append(
                "<h2>Replay Log</h2><pre>" + esc("\n".join(self.replay_log)) + "</pre>"
            )
        parts.append("</body></html>\n")
        return "\n".join(parts)

    def save_html(self, path: str | Path) -> Path:
        out = Path(path)
        atomic_write_text(out, self.to_html())
        return out
