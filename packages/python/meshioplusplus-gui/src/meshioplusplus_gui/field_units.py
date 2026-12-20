"""Field quantities, affine SI conversions and local coordinate frames."""

from __future__ import annotations

import numpy as np

from meshioplusplus._units import field_unit, field_unit_from_text, field_unit_name

from .section_loads import checked_basis, stress_tensor

_TEMPERATURE = {
    "K": (1.0, 0.0),
    "degC": (1.0, 273.15),
    "degF": (5 / 9, 273.15 - 32 * 5 / 9),
}
_QUANTITIES = {
    tuple(field_unit_from_text(unit)[1:]): name
    for unit, name in [
        ("1", "dimensionless"),
        ("m", "length"),
        ("s", "time"),
        ("kg", "mass"),
        ("Pa", "pressure"),
        ("N", "force"),
        ("K", "temperature"),
        ("m/s", "velocity"),
        ("m/s^2", "acceleration"),
        ("J", "energy"),
        ("W", "power"),
        ("kg/m^3", "density"),
    ]
}


def describe(mesh, field, unit=None, basis=None):
    """Describe a field without modifying its array or core metadata."""
    name = field.split(":", 1)[-1]
    axes = np.eye(3) if basis is None else np.asarray(basis, float)
    checked_basis(axes)
    offset = 0.0
    raw = field_unit(mesh, name)
    delta = False
    if unit:
        delta = unit.startswith("delta_")
        key = unit[6:] if delta else unit
        if key in _TEMPERATURE:
            scale, offset = _TEMPERATURE[key]
            raw = (scale, tuple(field_unit_from_text("K")[1:]))
        else:
            data = field_unit_from_text(key)
            if delta or data is None:
                raise ValueError(f"Unknown field unit {unit!r}")
            raw = (float(data[0]), tuple(data[1:]))
    scale, dimensions = raw or (1.0, None)
    quantity = _QUANTITIES.get(
        dimensions, "unknown" if dimensions is None else str(dimensions)
    )
    return dict(
        unit=unit or field_unit_name(raw),
        quantity="temperature increment" if delta else quantity,
        scale=scale,
        offset=0.0 if delta else offset,
        basis=axes.tolist(),
    )


def specification(doc, field, mesh=None):
    return describe(
        doc.mesh if mesh is None else mesh, field, **doc.field_units.get(field, {})
    )


def convert(values, source, target):
    """Convert to the target unit and basis before component selection."""
    if source["quantity"] != target["quantity"]:
        raise ValueError(
            f"Incompatible quantities {source['quantity']} and {target['quantity']}"
        )
    a = np.asarray(values, float)
    rotation = np.asarray(target["basis"]).T @ np.asarray(source["basis"])
    if (
        a.ndim > 1
        and a.shape[1] != 1
        and not np.allclose(rotation, np.eye(3), atol=1e-12)
    ):
        if a.shape[1:] == (3,):
            a = a @ rotation.T
        else:
            t = stress_tensor(a, rotation).reshape(len(a), 9)
            a = t[:, [0, 4, 8, 1, 5, 2]] if a.shape[1:] == (6,) else t.reshape(a.shape)
    if source == target:
        return a
    return (
        a * (source["scale"] / target["scale"])
        + (source["offset"] - target["offset"]) / target["scale"]
    )


def log_conversion(session, field, source, target):
    if source != target:
        note = f"# Convert {field!r} {source['unit']!r} to {target['unit']!r}, axes {source['basis']} to {target['basis']}"
        if not session.log or session.log[-1] != note:
            session.record(note)
