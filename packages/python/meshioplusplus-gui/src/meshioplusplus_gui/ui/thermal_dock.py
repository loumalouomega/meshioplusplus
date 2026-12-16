"""Thermal and flow setup guidance from physical inputs."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QLabel,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import thermal_setup
from .parameter_help import group, parameter

# key, label, default (SI; air flowing over an aluminium block)
FIELDS = (
    ("velocity", "Flow velocity (m/s)", 5.0),
    ("length", "Flow length (m)", 0.1),
    ("nu", "Kinematic viscosity (m²/s)", 1.5e-5),
    ("alpha", "Fluid thermal diffusivity (m²/s)", 2.1e-5),
    ("k_fluid", "Fluid conductivity (W/m·K)", 0.026),
    ("k_solid", "Solid conductivity (W/m·K)", 200.0),
    ("rho", "Solid density (kg/m³)", 2700.0),
    ("cp", "Solid specific heat (J/kg·K)", 900.0),
    ("volume", "Solid volume (m³)", 1e-4),
    ("area", "Wetted area (m²)", 6e-3),
    ("dx", "Mesh size (m)", 2e-3),
)


class ThermalDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Thermal setup", window)
        self.setObjectName("thermalDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Flow conditions", "fluid")
        self.fields = {}
        for key, label, default in FIELDS:
            if key == "alpha":
                form = group(layout, "Heat transfer", "heat")
            if key == "rho":
                form = group(layout, "Thermal inertia and time step", "history")
            box = QDoubleSpinBox()
            box.setDecimals(9)
            box.setRange(0.0, 1e15)
            box.setValue(default)
            box.setAccessibleName(label)
            self.fields[key] = box
            parameter(form, label, box)
        self.button = QPushButton("Check setup")
        self.button.clicked.connect(self.check)
        layout.addWidget(self.button)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def check(self):
        try:
            res = thermal_setup.report(**{k: b.value() for k, b in self.fields.items()})
        except ValueError as exc:
            self.status.setText(f"Cannot check: {exc}")
            return None
        tc = res["time_constant"]
        self.status.setText(
            f"Re {res['reynolds']:.4g} ({res['regime']}); Pr {res['prandtl']:.3g}; "
            f"Nu {res['nusselt']:.4g}; h {res['film_coefficient']:.4g} W/m²K; "
            f"Bi {res['biot']:.3g}; explicit step ≤ {res['explicit_step']:.3g} s"
            + (f"; time constant {tc:.4g} s" if tc else "")
            + ". "
            + "; ".join(res["notes"])
        )
        return res
