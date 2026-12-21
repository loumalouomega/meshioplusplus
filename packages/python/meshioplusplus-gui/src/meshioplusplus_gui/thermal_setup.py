"""Dimensionless numbers and time-step guidance for thermal and flow cases."""

from __future__ import annotations


def biot(h, length, k):
    """Bi < 0.1 suggests a lumped (uniform-temperature) body."""
    return h * length / k


def reynolds(velocity, length, nu):
    return velocity * length / nu


def prandtl(nu, alpha):
    return nu / alpha


def nusselt_flat_plate(re, pr, laminar_limit=5e5):
    """Average Nusselt for a flat plate, laminar or turbulent correlation."""
    if re < laminar_limit:
        return 0.664 * re**0.5 * pr ** (1 / 3)
    return (0.037 * re**0.8 - 871) * pr ** (1 / 3)


def film_coefficient(nu_number, k_fluid, length):
    return nu_number * k_fluid / length


def fourier_step(alpha, dx, safety=0.5):
    """Largest stable explicit step: dt <= safety * dx^2 / (2 d alpha) with
    d = 1 (conservative 1-D bound)."""
    return safety * dx**2 / (2 * alpha)


def time_constant(rho, cp, volume, h, area):
    """Lumped-body time constant."""
    return rho * cp * volume / (h * area)


def regime(re):
    return "laminar" if re < 2300 else "transitional" if re < 4000 else "turbulent"


def recommend(bi, re):
    notes = []
    notes.append(
        "lumped model acceptable" if bi < 0.1 else "resolve temperature gradients"
    )
    notes.append(f"flow is {regime(re)}")
    return notes


def sensor_delay(tau, steps=5):
    """Time for a first-order sensor to reach 1 - exp(-steps)."""
    return float(tau * steps)


def report(velocity, length, nu, alpha, k_fluid, k_solid, rho, cp, volume, area, dx):
    """One coherent thermal-flow setup summary from physical inputs.

    Checks every input is positive, then chains Reynolds, Prandtl, Nusselt,
    film coefficient, Biot, the explicit step limit and the lumped time
    constant (using the wetted ``area`` and solid ``volume``)."""
    values = dict(
        velocity=velocity,
        length=length,
        nu=nu,
        alpha=alpha,
        k_fluid=k_fluid,
        k_solid=k_solid,
        rho=rho,
        cp=cp,
        volume=volume,
        area=area,
        dx=dx,
    )
    bad = [k for k, v in values.items() if not v > 0]
    if bad:
        raise ValueError("must be positive: " + ", ".join(sorted(bad)))
    re = reynolds(velocity, length, nu)
    pr = prandtl(nu, alpha)
    nu_number = nusselt_flat_plate(re, pr)
    h = film_coefficient(max(nu_number, 0.0), k_fluid, length)
    bi = biot(h, volume / area, k_solid)
    return dict(
        reynolds=re,
        regime=regime(re),
        prandtl=pr,
        nusselt=nu_number,
        film_coefficient=h,
        biot=bi,
        explicit_step=fourier_step(k_solid / (rho * cp), dx),
        time_constant=time_constant(rho, cp, volume, h, area) if h > 0 else None,
        notes=recommend(bi, re),
    )


def flux_balance(contributions, *, rel_tol=1e-3):
    """Balance worksheet for supplied mass or energy fluxes (20.29.5).

    Each item is a dict with ``patch``, ``quantity``, and signed ``value``
    (positive = into domain, negative = out of domain; ``None`` = missing).
    """
    missing = [str(c["patch"]) for c in contributions if c.get("value") is None]
    known = [c for c in contributions if c.get("value") is not None]
    total_in = sum(float(c["value"]) for c in known if float(c["value"]) > 0.0)
    total_out = sum(float(c["value"]) for c in known if float(c["value"]) < 0.0)
    net = total_in + total_out
    scale = max(abs(total_in), abs(total_out), 1e-12)
    return {
        "total_in": float(total_in),
        "total_out": float(total_out),
        "net": float(net),
        "relative_imbalance": float(abs(net) / scale),
        "balanced": bool(not missing and abs(net) / scale <= float(rel_tol)),
        "missing_patches": missing,
    }
