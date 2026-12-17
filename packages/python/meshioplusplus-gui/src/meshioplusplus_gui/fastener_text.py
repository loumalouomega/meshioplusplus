"""Fastener patterns and load sharing from form values (no Qt)."""

from __future__ import annotations

import numpy as np

from . import connections as cn


def parse_points(text):
    rows = []
    for n, line in enumerate(text.splitlines(), 1):
        parts = line.split("#", 1)[0].replace(",", " ").split()
        if not parts:
            continue
        if len(parts) != 2:
            raise ValueError(f"line {n}: expected x y")
        try:
            rows.append([float(p) for p in parts])
        except ValueError:
            raise ValueError(f"line {n}: not a number")
    if not rows:
        raise ValueError("no fasteners")
    return np.array(rows)


def circular(centre, radius, count, start_deg=0.0):
    if count < 1 or radius <= 0:
        raise ValueError("a circular pattern needs a positive radius and count")
    return cn.circular_pattern(centre, radius, count, start_deg)


def analyse(points, force, moment, diameter, thickness, torque=0.0, k=0.2):
    """Per-fastener in-plane shear, the critical one, bearing stress and preload."""
    if diameter <= 0 or thickness <= 0:
        raise ValueError("diameter and thickness must be positive")
    share = cn.shear_share(points, force, moment)
    index, peak = cn.critical_fastener(share)
    return dict(
        share=share,
        magnitude=np.linalg.norm(share, axis=1),
        critical=index,
        peak=peak,
        bearing=cn.bearing_stress(peak, diameter, thickness),
        preload=cn.preload(torque, diameter, k) if torque else None,
    )
