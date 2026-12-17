"""Laminate analysis from ply text (no Qt)."""

from __future__ import annotations

import numpy as np

from .laminate import Layup, tsai_wu


def parse_plies(text):
    """``angle thickness`` per line, bottom to top."""
    out = []
    for n, line in enumerate(text.splitlines(), 1):
        parts = line.split("#", 1)[0].replace(",", " ").split()
        if not parts:
            continue
        if len(parts) != 2:
            raise ValueError(f"ply line {n}: expected angle thickness")
        try:
            angle, t = float(parts[0]), float(parts[1])
        except ValueError:
            raise ValueError(f"ply line {n}: not a number")
        if t <= 0:
            raise ValueError(f"ply line {n}: thickness must be positive")
        out.append((angle, t))
    if not out:
        raise ValueError("no plies")
    return out


def analyse(plies, material, strength, strain, curvature=(0, 0, 0), symmetric=False):
    """ABD summary and a Tsai-Wu index per ply at the given mid-plane strain.

    ``strength`` holds ``Xt, Xc, Yt, Yc, S``."""
    lay = Layup(plies, material, symmetric)
    sig = lay.ply_stresses(strain, curvature)
    index = [tsai_wu(s, **strength) for s in sig]
    worst = int(np.argmax(index))
    return dict(
        thickness=lay.thickness,
        ply_count=len(lay.plies),
        symmetric=lay.is_symmetric(),
        abd=lay.abd(),
        stresses=sig,
        index=index,
        worst=worst,
        failed=[i for i, v in enumerate(index) if v >= 1.0],
        angles=[a for a, _ in lay.plies],
    )
