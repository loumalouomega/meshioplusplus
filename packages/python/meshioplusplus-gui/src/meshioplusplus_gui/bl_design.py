"""Boundary-layer sizing from flow conditions (no Qt)."""

from __future__ import annotations

import numpy as np


def first_height(y_plus, velocity, length, nu, density=None):
    """Wall distance for a target y+ using a flat-plate skin-friction
    estimate (Cf = 0.026 Re^-1/7). ``nu`` is kinematic viscosity."""
    re = velocity * length / nu
    cf = 0.026 * re ** (-1 / 7)
    u_tau = velocity * np.sqrt(cf / 2)
    return float(y_plus * nu / u_tau)


def layers(first, ratio, count):
    """Heights and cumulative thickness of a geometric stack."""
    h = first * ratio ** np.arange(count)
    return h, np.cumsum(h)


def count_for_thickness(first, ratio, thickness):
    """Smallest layer count whose stack reaches ``thickness``."""
    if ratio == 1:
        return int(np.ceil(thickness / first))
    n = np.log(1 + thickness * (ratio - 1) / first) / np.log(ratio)
    return int(np.ceil(n))


def transition_ratio(last_layer, core_size):
    """Size jump from the last layer to the core mesh; near 1 is smooth."""
    return float(core_size / last_layer)


def collapsed(thickness_per_node, minimum):
    """Nodes whose achieved stack thickness fell below the target."""
    t = np.asarray(thickness_per_node, float)
    return np.flatnonzero(t < minimum)
