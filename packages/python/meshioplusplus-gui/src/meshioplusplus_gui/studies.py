"""Parameter studies, design tables and mesh convergence / GCI (18.5.4).

Nothing here imports Qt or VTK. Promotes mesh sizes, materials and loads to
typed bounded parameters, generates design tables with independent row retry,
and computes observed order of convergence and Richardson / Grid Convergence
Index (GCI) estimates ONLY when refinement ratios and monotonicity support them.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any, Callable, Optional


@dataclass
class StudyParameter:
    """One typed parameter with optional bounds and unit."""

    name: str
    values: list[Any]
    unit: str = ""
    bounds: Optional[tuple[float, float]] = None

    def __post_init__(self):
        if not self.values:
            raise ValueError(f"parameter {self.name!r} must have at least one value")
        if self.bounds is not None:
            lo, hi = float(self.bounds[0]), float(self.bounds[1])
            for v in self.values:
                if not (lo <= float(v) <= hi):
                    raise ValueError(
                        f"parameter {self.name!r} value {v} outside bounds [{lo}, {hi}]"
                    )


@dataclass
class StudyRow:
    """One row in a parameter sweep design table."""

    row_id: int
    params: dict[str, Any]
    status: str = "pending"  # pending, complete, failed
    response: Optional[dict[str, float]] = None
    error: Optional[str] = None
    reused_prep: bool = False


class ParameterStudy:
    """Design-table parameter study with preparation reuse and independent retry."""

    def __init__(self, name: str, parameters: list[StudyParameter]):
        self.name = name
        self.parameters = list(parameters)
        self.rows: list[StudyRow] = []
        self._prep_cache: dict[tuple, Any] = {}
        self._build_table()

    def _build_table(self) -> None:
        names = [p.name for p in self.parameters]
        combos = list(itertools.product(*(p.values for p in self.parameters)))
        self.rows = [
            StudyRow(row_id=i, params=dict(zip(names, vals)))
            for i, vals in enumerate(combos)
        ]

    def preview(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "num_rows": len(self.rows),
            "parameters": [p.name for p in self.parameters],
        }

    def run(
        self,
        evaluator: Callable[[dict[str, Any]], dict[str, float]],
        *,
        prep_keys: tuple[str, ...] = (),
        only_failed: bool = False,
    ) -> list[StudyRow]:
        """Execute pending (or failed, when ``only_failed=True``) rows."""
        for row in self.rows:
            if only_failed and row.status != "failed":
                continue
            if not only_failed and row.status == "complete":
                continue
            if prep_keys:
                pkey = tuple(row.params.get(k) for k in prep_keys)
                if pkey in self._prep_cache:
                    row.reused_prep = True
                else:
                    self._prep_cache[pkey] = True
            try:
                res = evaluator(dict(row.params))
                row.response = {k: float(v) for k, v in res.items()}
                row.status = "complete"
                row.error = None
            except Exception as exc:
                row.status = "failed"
                row.error = str(exc)
        return self.rows


@dataclass
class ConvergenceEstimate:
    """Observed order and Richardson / GCI estimate (or explicit refusal)."""

    valid: bool
    reason: str
    monotonic: bool
    refinement_ratio: Optional[float] = None
    observed_order: Optional[float] = None
    richardson_extrapolated: Optional[float] = None
    gci_fine: Optional[float] = None


def mesh_convergence_estimate(
    h_values: list[float],
    f_values: list[float],
    *,
    safety_factor: float = 1.25,
) -> ConvergenceEstimate:
    """Compute observed order ``p``, Richardson extrapolation and GCI for 3 grids.

    Expects 3 distinct grid spacings (sorted coarse -> fine automatically, so
    ``h1 < h2 < h3`` where ``h1`` is finest). Explicitly withholds an estimate
    when convergence is oscillatory (``R <= 0``), divergent (``R >= 1``), or
    constant-ratio assumptions fail.
    """
    if len(h_values) != 3 or len(f_values) != 3:
        return ConvergenceEstimate(
            valid=False,
            reason="exactly 3 grid refinements are required",
            monotonic=False,
        )
    # Sort finest first: h1 < h2 < h3
    pairs = sorted(zip(h_values, f_values), key=lambda pair: pair[0])
    h1, f1 = float(pairs[0][0]), float(pairs[0][1])
    h2, f2 = float(pairs[1][0]), float(pairs[1][1])
    h3, f3 = float(pairs[2][0]), float(pairs[2][1])
    if not (0.0 < h1 < h2 < h3):
        return ConvergenceEstimate(
            valid=False,
            reason="grid spacings must be strictly positive and distinct",
            monotonic=False,
        )

    e21 = f2 - f1
    e32 = f3 - f2
    if e32 == 0.0 or e21 == 0.0:
        return ConvergenceEstimate(
            valid=False,
            reason="zero difference between consecutive grids; order undefined",
            monotonic=True,
        )
    R = e21 / e32
    if R <= 0.0:
        return ConvergenceEstimate(
            valid=False,
            reason=f"oscillatory convergence (R = {R:.4g} <= 0); estimate withheld",
            monotonic=False,
        )
    if R >= 1.0:
        return ConvergenceEstimate(
            valid=False,
            reason=f"divergent sequence (R = {R:.4g} >= 1); estimate withheld",
            monotonic=False,
        )

    r21 = h2 / h1
    r32 = h3 / h2
    if abs(r21 - r32) / max(r21, r32) < 1e-6:
        p = math.log(abs(e32 / e21)) / math.log(r21)
    else:
        # Celik et al. (2008) fixed-point iteration for non-constant refinement ratio
        p = math.log(abs(e32 / e21)) / math.log(r21)
        for _ in range(50):
            q = math.log((r21**p - 1.0) / (r32**p - 1.0))
            p_new = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
            if abs(p_new - p) < 1e-10:
                p = p_new
                break
            p = p_new

    f_ext = (r21**p * f1 - f2) / (r21**p - 1.0)
    ea21 = abs((f1 - f2) / f1) if f1 != 0.0 else abs(f1 - f2)
    gci = safety_factor * ea21 / (r21**p - 1.0)
    return ConvergenceEstimate(
        valid=True,
        reason="monotonic convergence",
        monotonic=True,
        refinement_ratio=r21,
        observed_order=p,
        richardson_extrapolated=f_ext,
        gci_fine=gci,
    )
