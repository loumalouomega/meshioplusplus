"""Modal correlation and harmonic superposition (no Qt)."""

from __future__ import annotations

import numpy as np


def mac(a, b):
    """Modal assurance criterion matrix of mode shapes (columns)."""
    a, b = np.atleast_2d(a.T).T, np.atleast_2d(b.T).T
    num = np.abs(a.conj().T @ b) ** 2
    den = np.outer(np.sum(np.abs(a) ** 2, 0), np.sum(np.abs(b) ** 2, 0))
    return num / den


def match_modes(a, b, threshold=0.8):
    """Greedy best pairs ``(i, j, mac)`` above the threshold."""
    m = mac(a, b)
    pairs, used = [], set()
    for i, j in sorted(np.ndindex(m.shape), key=lambda ij: -m[ij]):
        if m[i, j] < threshold:
            break
        if i not in [p[0] for p in pairs] and j not in used:
            pairs.append((i, j, float(m[i, j])))
            used.add(j)
    return sorted(pairs)


def frf(freqs, modal_freqs, shapes, damping, drive, response):
    """Receptance at DOF ``response`` for a force at DOF ``drive`` by modal
    superposition with mass-normalised shapes (n_dof x n_modes)."""
    w = 2 * np.pi * np.asarray(freqs, float)[:, None]
    wn = 2 * np.pi * np.asarray(modal_freqs, float)[None, :]
    num = shapes[response, :] * shapes[drive, :]
    return (num / (wn**2 - w**2 + 2j * damping * wn * w)).sum(axis=1)


def resonance_peaks(freqs, h):
    mag = np.abs(h)
    i = np.flatnonzero((mag[1:-1] > mag[:-2]) & (mag[1:-1] > mag[2:])) + 1
    return [(float(freqs[k]), float(mag[k])) for k in i]
