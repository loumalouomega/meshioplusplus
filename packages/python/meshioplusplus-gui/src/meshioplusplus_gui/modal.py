"""Modal correlation and harmonic superposition (no Qt)."""

from __future__ import annotations

import numpy as np


def mac(a, b, weights=None):
    """MAC of mode columns with an optional positive diagonal mass per DOF."""
    a, b = np.asarray(a), np.asarray(b)
    a, b = np.atleast_2d(a.T).T, np.atleast_2d(b.T).T
    if a.ndim != 2 or b.ndim != 2 or len(a) != len(b):
        raise ValueError("mode shapes need matching degrees of freedom")
    if not a.size or not b.size:
        raise ValueError("mode shapes must contain at least one degree of freedom")
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("mode shapes must be finite")
    if weights is not None:
        w = np.asarray(weights, float)
        if w.shape != (len(a),) or not np.isfinite(w).all() or np.any(w <= 0):
            raise ValueError("supply one finite positive mass per degree of freedom")
        root = np.sqrt(w)[:, None]
        a, b = a * root, b * root
    # Rescale each column before forming products to avoid overflow on large modes.
    left, right = np.max(np.abs(a), axis=0), np.max(np.abs(b), axis=0)
    if np.any(left == 0) or np.any(right == 0):
        raise ValueError("a mode shape is all zero")
    a, b = a / left, b / right
    num = np.abs(a.conj().T @ b) ** 2
    den = np.outer(np.sum(np.abs(a) ** 2, 0), np.sum(np.abs(b) ** 2, 0))
    return np.clip(num / den, 0, 1)


def match_modes(a, b, threshold=0.8, weights=None):
    """Greedy best pairs ``(i, j, mac)`` above the threshold."""
    return match_matrix(mac(a, b, weights), threshold)


def match_matrix(m, threshold):
    """Pair rows and columns of an already computed MAC matrix."""
    pairs, used = [], set()
    for i, j in sorted(np.ndindex(m.shape), key=lambda ij: -m[ij]):
        if m[i, j] < threshold:
            break
        if i not in [p[0] for p in pairs] and j not in used:
            pairs.append((i, j, float(m[i, j])))
            used.add(j)
    return sorted(pairs)


def _modal_amplitudes(freqs, modal_freqs, shapes, damping, drive):
    """Complex modal coordinates for unit harmonic force at the drive DOF."""
    w = 2 * np.pi * np.asarray(freqs, float)[:, None]
    wn = 2 * np.pi * np.asarray(modal_freqs, float)[None, :]
    return shapes[drive, :] / (wn**2 - w**2 + 2j * damping * wn * w)


def frf(freqs, modal_freqs, shapes, damping, drive, response):
    """Receptance at DOF ``response`` for a force at DOF ``drive`` by modal
    superposition with mass-normalised shapes (n_dof x n_modes)."""
    amplitudes = _modal_amplitudes(freqs, modal_freqs, shapes, damping, drive)
    return amplitudes @ shapes[response, :]


def operating_shape(frequency, modal_freqs, shapes, damping, drive):
    """Complex response at every DOF for just the selected frequency in Hz."""
    amplitudes = _modal_amplitudes([frequency], modal_freqs, shapes, damping, drive)
    return shapes @ amplitudes[0]


def harmonic_cycle(
    frequency, sensor, shape=None, *, phase=0, sine=False, normalise=False
):
    """One sensor period and the simultaneous nodal snapshot at phase in degrees.

    A cosine drive uses the real part of H exp(iθ), a sine drive the imaginary
    part. Both displays share one divisor, leaving the complex input unchanged.
    """
    if not np.isfinite(frequency) or frequency <= 0:
        raise ValueError("a harmonic cycle needs a positive frequency")
    if not np.isfinite(sensor) or not np.isfinite(phase):
        raise ValueError("sensor and phase must be finite")
    if shape is not None:
        shape = np.asarray(shape)
        if shape.ndim != 1 or not shape.size or not np.isfinite(shape).all():
            raise ValueError("expected finite nodal responses")
    divisor = 1.0
    if normalise:
        divisor = float(np.max(np.abs(shape)) if shape is not None else abs(sensor))
        if not divisor:
            raise ValueError("cannot normalise an all-zero response")
    project = np.imag if sine else np.real
    angles = np.linspace(0, 360, 361)
    rotation = np.exp(1j * np.deg2rad(phase))
    return dict(
        seconds=angles / 360 / frequency,
        trace=project(sensor * np.exp(1j * np.deg2rad(angles))) / divisor,
        instant=phase / 360 / frequency,
        value=float(project(sensor * rotation) / divisor),
        snapshot=None if shape is None else project(shape * rotation) / divisor,
        divisor=divisor,
    )


def resonance_peaks(freqs, h):
    mag = np.abs(h)
    i = np.flatnonzero((mag[1:-1] > mag[:-2]) & (mag[1:-1] > mag[2:])) + 1
    return [(float(freqs[k]), float(mag[k])) for k in i]


def modal_frequency(field_data, mode):
    """Natural frequency in Hz of the point field ``mode`` from the mesh's
    field data, or ``None`` when none is recorded.

    Looks for a scalar named ``<mode>_frequency``, ``frequency_<mode>`` or
    ``<mode>:frequency`` (Hz), then for ``<mode>_eigenvalue``,
    ``eigenvalue_<mode>`` or ``<mode>:eigenvalue`` (rad²/s², converted with
    ``sqrt(lambda) / 2 pi``; a negative eigenvalue raises ``ValueError``)."""
    for kind in ("frequency", "eigenvalue"):
        for key in (f"{mode}_{kind}", f"{kind}_{mode}", f"{mode}:{kind}"):
            if key not in field_data:
                continue
            raw = np.ravel(np.asarray(field_data[key], float))
            if not len(raw):
                continue
            value = float(raw[0])
            if not np.isfinite(value):
                raise ValueError(f"{key} must be finite")
            if value < 0:
                raise ValueError(f"{key} is negative")
            if kind == "frequency":
                return value
            return float(np.sqrt(value) / (2 * np.pi))
    return None


def mode_matrix(mesh, names, order):
    """Stack modes in node-major order, preserving relative complex phase."""
    columns = []
    for name in names:
        values = np.asarray(mesh.point_data[name])
        if values.ndim not in (1, 2) or len(values) != len(mesh.points):
            raise ValueError(f"{name}: expected one scalar or vector per node")
        column = values[order].reshape(-1)
        if columns and len(column) != len(columns[0]):
            raise ValueError("selected modes have different component counts")
        columns.append(column)
    if not columns:
        raise ValueError("select at least one mode in each set")
    return np.column_stack(columns)


def mode_catalogue(field_data, modes):
    """Read reported mode properties without inferring missing values."""
    rows = []
    for name in modes:
        flags = []
        try:
            hz = modal_frequency(field_data, name)
        except (TypeError, ValueError):
            hz = None
            flags.append("invalid frequency")
        if hz == 0:
            flags.append("rigid")
        row = dict(name=name, frequency=hz, flags=flags)
        for key in ("damping", "participation"):
            raw = field_data.get(f"{name}_{key}", [])
            try:
                values = np.asarray(raw, float).ravel()
                if not np.isfinite(values).all() or (
                    key == "damping" and len(values) > 1
                ):
                    raise ValueError
                row[key] = values.tolist()
            except (TypeError, ValueError):
                flags.append(f"invalid {key}")
                row[key] = []
        rows.append(row)
    known = sorted(
        (r["frequency"], i) for i, r in enumerate(rows) if r["frequency"] is not None
    )
    for (f, i), (g, j) in zip(known, known[1:]):
        if np.isclose(f, g, rtol=1e-6, atol=0):
            for k in (i, j):
                if "repeated" not in rows[k]["flags"]:
                    rows[k]["flags"].append("repeated")
    return rows


def response_channels(freqs, response, floor=1e-8):
    """Unwrap phase separately on each run above a relative amplitude floor."""
    f, z = np.asarray(freqs, float), np.asarray(response, complex)
    if f.ndim != 1 or len(f) < 2 or z.shape != f.shape:
        raise ValueError("supply at least two frequency and response samples")
    if not np.isfinite(f).all() or f[0] < 0 or np.any(np.diff(f) <= 0):
        raise ValueError("frequencies must be finite, increasing and non-negative")
    if not np.isfinite(z).all() or not 0 <= floor < 1:
        raise ValueError("use finite responses and a relative floor in [0, 1)")
    magnitude = np.abs(z)
    valid = magnitude > floor * magnitude.max()
    phase = np.full(len(z), np.nan)
    boundaries = np.flatnonzero(np.diff(np.r_[False, valid, False]))
    for start, end in boundaries.reshape(-1, 2):
        phase[start:end] = np.degrees(np.unwrap(np.angle(z[start:end])))
    return dict(magnitude=magnitude, real=z.real, imaginary=z.imag, phase=phase)
