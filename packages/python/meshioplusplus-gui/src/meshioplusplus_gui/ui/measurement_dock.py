"""Interactive measurement and dimension overlay dock (19.1.3)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional

import numpy as np
from PySide6.QtWidgets import (
    QDockWidget,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..measurements import (
    Dimension,
    export_dimensions_table,
    mass_properties,
    measure_angle,
    measure_distance,
    section_properties,
)
from ..render import Scene
from ..session import Session


@dataclass
class _OverlayEntry:
    label: str
    kind: str
    value: float
    unit: str
    points: list[tuple[float, float, float]]


class MeasurementDock(QDockWidget):
    """Dock for anchored distance/angle measurements, mass/section readouts, and 3D overlays."""

    def __init__(
        self,
        session: Session,
        scene: Optional[Scene] = None,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Measurements", parent)
        self.setObjectName("measurementDock")
        self.session = session
        self.scene = scene
        self._on_render = on_render
        self.dimensions: list[Dimension] = []
        self._overlays: list[_OverlayEntry] = []

        body = QWidget(self)
        root = QVBoxLayout(body)

        form = QFormLayout()
        self.label_edit = QLineEdit("L1")
        self.p1_spin = QSpinBox()
        self.p2_spin = QSpinBox()
        self.p3_spin = QSpinBox()
        for sb in (self.p1_spin, self.p2_spin, self.p3_spin):
            sb.setRange(0, 10_000_000)
        self.p2_spin.setValue(1)
        self.p3_spin.setValue(2)
        self.unit_edit = QLineEdit("m")

        pts_row = QHBoxLayout()
        pts_row.addWidget(QLabel("P1:"))
        pts_row.addWidget(self.p1_spin)
        pts_row.addWidget(QLabel("P2:"))
        pts_row.addWidget(self.p2_spin)
        pts_row.addWidget(QLabel("P3:"))
        pts_row.addWidget(self.p3_spin)

        form.addRow("Label:", self.label_edit)
        form.addRow("Point IDs:", pts_row)
        form.addRow("Unit:", self.unit_edit)
        root.addLayout(form)

        btn_row = QHBoxLayout()
        self.dist_btn = QPushButton("Distance (P1–P2)")
        self.dist_btn.clicked.connect(self.add_distance)
        self.angle_btn = QPushButton("Angle (P1–P2–P3)")
        self.angle_btn.clicked.connect(self.add_angle)
        self.mass_btn = QPushButton("Mass & Section")
        self.mass_btn.clicked.connect(self.compute_properties)
        btn_row.addWidget(self.dist_btn)
        btn_row.addWidget(self.angle_btn)
        btn_row.addWidget(self.mass_btn)
        root.addLayout(btn_row)

        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(["Label", "Kind", "Value", "Status"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        root.addWidget(self.table, 1)

        foot = QHBoxLayout()
        self.export_btn = QPushButton("Export CSV…")
        self.export_btn.clicked.connect(self._export_csv_dialog)
        self.clear_btn = QPushButton("Clear All")
        self.clear_btn.clicked.connect(self.clear_all)
        foot.addWidget(self.export_btn)
        foot.addWidget(self.clear_btn)
        root.addLayout(foot)

        self.props_label = QLabel("Mass & section properties will appear here.")
        self.props_label.setWordWrap(True)
        root.addWidget(self.props_label)

        self.setWidget(body)

    def _point3(self, mesh, idx: int) -> tuple[float, float, float]:
        pts = np.asarray(mesh.points, dtype=float)
        if idx < 0 or idx >= len(pts):
            raise IndexError(f"point index {idx} out of range (n={len(pts)})")
        p = pts[idx]
        return (
            float(p[0]),
            float(p[1]) if len(p) > 1 else 0.0,
            float(p[2]) if len(p) > 2 else 0.0,
        )

    def add_distance(
        self,
        p1_idx: Optional[int] = None,
        p2_idx: Optional[int] = None,
        label: Optional[str] = None,
    ) -> Optional[Dimension]:
        doc = self.session.document()
        if doc is None or len(doc.mesh.points) < 2:
            self.props_label.setText("Need an active mesh with at least 2 points.")
            return None
        i1 = self.p1_spin.value() if p1_idx is None else int(p1_idx)
        i2 = self.p2_spin.value() if p2_idx is None else int(p2_idx)
        a = self._point3(doc.mesh, i1)
        b = self._point3(doc.mesh, i2)
        unit = self.unit_edit.text().strip() or "m"
        lbl = label or self.label_edit.text().strip() or f"D{len(self.dimensions) + 1}"
        dim = measure_distance(
            a,
            b,
            label=lbl,
            unit=unit,
            document=doc.name,
        )
        dim.anchors.update({"p1": i1, "p2": i2})
        self.dimensions.append(dim)
        self._overlays.append(
            _OverlayEntry(dim.label, dim.kind, dim.value, dim.unit, [a, b])
        )
        self._refresh_table()
        self._sync_scene()
        return dim

    def add_angle(
        self,
        p1_idx: Optional[int] = None,
        p2_idx: Optional[int] = None,
        p3_idx: Optional[int] = None,
        label: Optional[str] = None,
    ) -> Optional[Dimension]:
        doc = self.session.document()
        if doc is None or len(doc.mesh.points) < 3:
            self.props_label.setText("Need an active mesh with at least 3 points.")
            return None
        i1 = self.p1_spin.value() if p1_idx is None else int(p1_idx)
        i2 = self.p2_spin.value() if p2_idx is None else int(p2_idx)
        i3 = self.p3_spin.value() if p3_idx is None else int(p3_idx)
        a = self._point3(doc.mesh, i1)
        b = self._point3(doc.mesh, i2)
        c = self._point3(doc.mesh, i3)
        lbl = label or self.label_edit.text().strip() or f"A{len(self.dimensions) + 1}"
        dim = measure_angle(
            a,
            b,
            c,
            label=lbl,
            document=doc.name,
        )
        dim.anchors.update({"p1": i1, "p2": i2, "p3": i3})
        self.dimensions.append(dim)
        self._overlays.append(
            _OverlayEntry(dim.label, dim.kind, dim.value, dim.unit, [a, b, c])
        )
        self._refresh_table()
        self._sync_scene()
        return dim

    def compute_properties(self) -> dict:
        doc = self.session.document()
        if doc is None or len(doc.mesh.points) == 0:
            self.props_label.setText("No active document.")
            return {}
        pts = np.asarray(doc.mesh.points, dtype=float)
        mid = 0.5 * (pts.min(axis=0) + pts.max(axis=0))
        origin = (
            float(mid[0]),
            float(mid[1]) if len(mid) > 1 else 0.0,
            float(mid[2]) if len(mid) > 2 else 0.0,
        )
        info: dict = {}
        try:
            mp = mass_properties(doc.mesh, unit=self.unit_edit.text().strip() or "m")
            info["mass"] = mp
        except Exception as exc:
            info["mass_error"] = str(exc)
        try:
            sp = section_properties(doc.mesh, origin=origin, normal=(1.0, 0.0, 0.0))
            info["section"] = sp
        except Exception as exc:
            info["section_error"] = str(exc)

        parts = []
        if "mass" in info:
            mp = info["mass"]
            parts.append(
                f"Area={mp.get('surface_area', 0.0):.4g}, "
                f"Vol={mp.get('volume', 0.0):.4g}, "
                f"Mass={mp.get('mass', 0.0):.4g}"
            )
        elif "mass_error" in info:
            parts.append(f"Mass: {info['mass_error']}")
        if "section" in info:
            sp = info["section"]
            parts.append(f"Mid-X section area={sp.get('area', 0.0):.4g}")
        self.props_label.setText(
            " | ".join(parts) if parts else "No properties computed."
        )
        return info

    def export_csv(self, path: str | Path) -> Path:
        return export_dimensions_table(self.dimensions, path)

    def _export_csv_dialog(self) -> None:
        if not self.dimensions:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export measurements", "measurements.csv", "CSV (*.csv)"
        )
        if path:
            self.export_csv(path)

    def clear_all(self) -> None:
        self.dimensions.clear()
        self._overlays.clear()
        self._refresh_table()
        if self.scene is not None:
            self.scene.clear_measurements()
            if self._on_render is not None:
                self._on_render()

    def _refresh_table(self) -> None:
        self.table.setRowCount(0)
        for dim in self.dimensions:
            r = self.table.rowCount()
            self.table.insertRow(r)
            self.table.setItem(r, 0, QTableWidgetItem(dim.label))
            self.table.setItem(r, 1, QTableWidgetItem(dim.kind))
            self.table.setItem(r, 2, QTableWidgetItem(dim.formatted()))
            self.table.setItem(r, 3, QTableWidgetItem(dim.status))

    def _sync_scene(self) -> None:
        if self.scene is not None:
            self.scene.sync_measurements(self._overlays)
            if self._on_render is not None:
                self._on_render()
