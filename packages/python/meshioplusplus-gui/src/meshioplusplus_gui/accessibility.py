"""Contrast, colour-vision previews and keyboard picking helpers (no Qt)."""

from __future__ import annotations

import numpy as np

# Linear-RGB simulation matrices (Machado et al. 2009, severity 1.0).
CVD = {
    "protanopia": [
        [0.152286, 1.052583, -0.204868],
        [0.114503, 0.786281, 0.099216],
        [-0.003882, -0.048116, 1.051998],
    ],
    "deuteranopia": [
        [0.367322, 0.860646, -0.227968],
        [0.280085, 0.672501, 0.047413],
        [-0.011820, 0.042940, 0.968881],
    ],
    "tritanopia": [
        [1.255528, -0.076749, -0.178779],
        [-0.078411, 0.930809, 0.147602],
        [0.004733, 0.691367, 0.303900],
    ],
}


def _linear(c):
    c = np.asarray(c, float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def _srgb(c):
    c = np.clip(c, 0, 1)
    return np.where(c <= 0.0031308, c * 12.92, 1.055 * c ** (1 / 2.4) - 0.055)


def luminance(rgb):
    r, g, b = _linear(rgb)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast_ratio(fg, bg):
    a, b = sorted((luminance(fg), luminance(bg)), reverse=True)
    return float((a + 0.05) / (b + 0.05))


def passes(fg, bg, large=False):
    """WCAG AA: 4.5 for text, 3 for large text and plot lines."""
    return contrast_ratio(fg, bg) >= (3.0 if large else 4.5)


def simulate(rgb, kind):
    """Colour as seen with a colour-vision deficiency (rgb in 0..1)."""
    if kind not in CVD:
        raise ValueError(f"kind must be one of {sorted(CVD)}")
    return tuple(float(x) for x in _srgb(np.asarray(CVD[kind]) @ _linear(rgb)))


def distinguishable(colors, kind, min_delta=0.1):
    """Pairs of ``colors`` that look too alike under ``kind`` (Euclidean sRGB
    distance below ``min_delta``)."""
    s = [np.array(simulate(c, kind)) for c in colors]
    return [
        (i, j)
        for i in range(len(s))
        for j in range(i + 1, len(s))
        if np.linalg.norm(s[i] - s[j]) < min_delta
    ]


def status_label(level):
    """Colour is never the only cue: each status has a shape and text."""
    return {"ok": ("●", "OK"), "warning": ("▲", "Warning"), "error": ("■", "Error")}[
        level
    ]


def nearest_to_point(coords, point):
    """Keyboard alternative to picking: the row closest to typed coordinates."""
    d = np.linalg.norm(np.asarray(coords, float) - np.asarray(point, float), axis=1)
    return int(np.argmin(d))


def announce(entity, ident, value, unit="", last=None):
    """Screen-reader text once per change (None when unchanged)."""
    text = f"{entity} {ident}, {value:g}{(' ' + unit) if unit else ''}"
    return None if text == last else text


def table_rows(times, values):
    """A chart's samples as navigable rows."""
    return [(f"{t:g}", f"{v:g}") for t, v in zip(times, values)]


def composite_color(fg, bg, alpha):
    """Alpha-composite ``fg`` over ``bg`` (both RGB in 0..1)."""
    a = float(np.clip(alpha, 0.0, 1.0))
    f = np.asarray(fg, float)
    b = np.asarray(bg, float)
    return tuple(float(v) for v in (a * f + (1.0 - a) * b))


def check_translucent_contrast(
    text_rgb, overlay_rgb, overlay_alpha, geometry_rgb, *, large=False
):
    """Check annotation text contrast over a translucent overlay on rendered geometry (20.9.3)."""
    eff_bg = composite_color(overlay_rgb, geometry_rgb, overlay_alpha)
    ratio = contrast_ratio(text_rgb, eff_bg)
    threshold = 3.0 if large else 4.5
    return {
        "effective_bg": eff_bg,
        "ratio": float(ratio),
        "threshold": threshold,
        "passes": bool(ratio >= threshold),
    }


def locale_independent_float(text):
    """Parse a canonical decimal float independent of system locale (20.9.5)."""
    s = str(text).strip()
    if not s or "," in s:
        raise ValueError(f"expected locale-independent '.' decimal, got {text!r}")
    return float(s)


def format_canonical_float(value, precision=6):
    """Format a float using canonical '.' decimal and no grouping (20.9.5)."""
    return f"{float(value):.{int(precision)}g}"


def check_rtl_and_scaling(label, *, scale=1.0, base_font_pt=10.0, max_chars=48):
    """Check RTL script detection, font scaling and overflow cues (20.9.5)."""
    text = str(label)
    is_rtl = any(0x0590 <= ord(ch) <= 0x08FF for ch in text)
    scaled_pt = float(base_font_pt) * float(scale)
    truncated = len(text) > int(max_chars)
    return {
        "text": text,
        "is_rtl": is_rtl,
        "scale": float(scale),
        "scaled_font_pt": scaled_pt,
        "truncated": truncated,
        "direction": "rtl" if is_rtl else "ltr",
    }
