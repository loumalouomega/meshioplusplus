"""Classical laminate theory: ABD matrix, ply stresses and failure (no Qt)."""

from __future__ import annotations

import numpy as np


def q_matrix(E1, E2, G12, nu12):
    nu21 = nu12 * E2 / E1
    d = 1 - nu12 * nu21
    return np.array(
        [[E1 / d, nu12 * E2 / d, 0], [nu12 * E2 / d, E2 / d, 0], [0, 0, G12]]
    )


def transform(theta_deg):
    c, s = np.cos(np.radians(theta_deg)), np.sin(np.radians(theta_deg))
    return np.array(
        [
            [c * c, s * s, 2 * c * s],
            [s * s, c * c, -2 * c * s],
            [-c * s, c * s, c * c - s * s],
        ]
    )


def q_bar(q, theta_deg):
    T = transform(theta_deg)
    R = np.diag([1, 1, 2.0])
    return np.linalg.inv(T) @ q @ R @ T @ np.linalg.inv(R)


class Layup:
    """Plies listed bottom to top: ``(angle_deg, thickness)`` sharing one
    ``material`` ``dict(E1, E2, G12, nu12)``."""

    def __init__(self, plies, material, symmetric=False):
        plies = list(plies)
        if symmetric:
            plies = plies + plies[::-1]
        if not plies or any(t <= 0 for _, t in plies):
            raise ValueError("a layup needs plies with positive thickness")
        self.plies, self.material = plies, material
        self.q = q_matrix(**material)

    @property
    def thickness(self):
        return sum(t for _, t in self.plies)

    def z_levels(self):
        z = -self.thickness / 2
        out = [z]
        for _, t in self.plies:
            z += t
            out.append(z)
        return out

    def abd(self):
        z = self.z_levels()
        A, B, D = (np.zeros((3, 3)) for _ in range(3))
        for k, (a, _) in enumerate(self.plies):
            qb = q_bar(self.q, a)
            A += qb * (z[k + 1] - z[k])
            B += qb * (z[k + 1] ** 2 - z[k] ** 2) / 2
            D += qb * (z[k + 1] ** 3 - z[k] ** 3) / 3
        return np.block([[A, B], [B, D]])

    def is_symmetric(self):
        return bool(
            np.allclose(self.abd()[:3, 3:], 0, atol=1e-6 * np.abs(self.abd()).max())
        )

    def ply_stresses(self, strain, curvature=(0, 0, 0)):
        """Stresses in material axes at the middle of each ply."""
        z = self.z_levels()
        out = []
        for k, (a, _) in enumerate(self.plies):
            zm = (z[k] + z[k + 1]) / 2
            eps = np.asarray(strain, float) + zm * np.asarray(curvature, float)
            sigma = q_bar(self.q, a) @ eps
            out.append(transform(a) @ sigma)
        return np.array(out)


def tsai_wu(sigma, Xt, Xc, Yt, Yc, S):
    """Tsai-Wu failure index (>= 1 fails) for material-axis stress."""
    s1, s2, s6 = sigma
    F1, F2 = 1 / Xt - 1 / Xc, 1 / Yt - 1 / Yc
    F11, F22, F66 = 1 / (Xt * Xc), 1 / (Yt * Yc), 1 / S**2
    F12 = -0.5 * np.sqrt(F11 * F22)
    return (
        F1 * s1 + F2 * s2 + F11 * s1**2 + F22 * s2**2 + F66 * s6**2 + 2 * F12 * s1 * s2
    )
