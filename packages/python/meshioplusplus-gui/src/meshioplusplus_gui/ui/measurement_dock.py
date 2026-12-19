"""Interactive measurement and dimension overlay dock (19.1.3)."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Optional

import numpy as np
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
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

from ..measurements import export_dimensions_table, mass_properties, section_properties
from ..render import Scene
from ..session import Session, call_text


@dataclass
class _OverlayEntry:
    label: str
    kind: str
    value: float
    unit: str
    points: list[tuple[float, float, float]]


class MeasurementDock(QDockWidget):
    """Dock for anchored distance/angle measurements, mass/section readouts, and 3D overlays."""

    instruction = Signal(str)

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
        self.pick_kind = None
        self._pending = []
        self._overlays: list[_OverlayEntry] = []

        body = QWidget(self)
        root = QVBoxLayout(body)

        form = QFormLayout()
        self.label_edit = QLineEdit()
        self.label_edit.setPlaceholderText("Automatic label")
        self.p1_spin = QSpinBox()
        self.p2_spin = QSpinBox()
        self.p3_spin = QSpinBox()
        for sb in (self.p1_spin, self.p2_spin, self.p3_spin):
            sb.setRange(0, 2147483647)
            sb.setFixedWidth(76)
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
        form.addRow("Point indices (zero-based)", pts_row)
        form.setRowWrapPolicy(QFormLayout.WrapLongRows)
        form.addRow("Unit:", self.unit_edit)
        root.addLayout(form)

        limits = QHBoxLayout()
        self.minimum, self.maximum = QLineEdit(), QLineEdit()
        for edit, text in ((self.minimum, "Minimum"), (self.maximum, "Maximum")):
            edit.setPlaceholderText(text)
            limits.addWidget(edit)
        form.addRow("Tolerance", limits)
        pick = QHBoxLayout()
        self.mode = QComboBox()
        self.mode.addItems(["Distance", "Angle", "Radius"])
        self.mode.currentIndexChanged.connect(self.cancel_pick)
        self.mode.currentTextChanged.connect(
            lambda kind: self.unit_edit.setEnabled(kind != "Angle")
        )
        pick.addWidget(self.mode)
        self.pick_button = QPushButton("Pick in view")
        self.pick_button.setCheckable(True)
        self.pick_button.toggled.connect(
            lambda on: self._begin(self.mode.currentText().lower() if on else None)
        )
        self.visibilityChanged.connect(
            lambda shown: None if shown else self.cancel_pick()
        )
        pick.addWidget(self.pick_button)
        manual = QPushButton("Use indices")
        manual.clicked.connect(lambda: self._from_form(self.mode.currentText().lower()))
        pick.addWidget(manual)
        root.addLayout(pick)
        self.mass_btn = QPushButton("Mass && Section")
        self.mass_btn.clicked.connect(self.compute_properties)
        root.addWidget(self.mass_btn)

        self.table = QTableWidget(0, 4)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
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
        self.refresh()

    @property
    def dimensions(self):
        return [d for d in self.session.dimensions if d.document == self.session.active]

    def _prompt(self, text):
        self.props_label.setText(text)
        self.instruction.emit(text)

    def _begin(self, kind):
        self._pending = []
        self.pick_kind = kind
        self.pick_button.setText("Cancel picking" if kind else "Pick in view")
        if kind:
            self._prompt("Pick the first node in the view or press Ctrl+G.")
        else:
            self.props_label.clear()

    def cancel_pick(self):
        self.pick_button.setChecked(False)

    def capture(self, hit):
        """Consume a viewport query while the dock owns the next two or three picks."""
        doc = self.session.document()
        if not self.pick_kind or doc is None:
            return
        if hit is None or hit.document != doc.name or not doc.view.visible:
            self._prompt("Pick a node on the active document.")
            return
        self.capture_node(doc, hit.point, hit.point_id)

    def capture_node(self, doc, index, node_id):
        if not doc.view.visible:
            self._prompt("Show the active document first.")
            return
        if doc.view.warp_field:
            self._prompt("Turn off deformation to pick reference nodes.")
            return
        if index in self._pending:
            self._prompt("Choose a different node.")
            return
        self._pending.append(index)
        spins = (self.p1_spin, self.p2_spin, self.p3_spin)
        spins[len(self._pending) - 1].setValue(index)
        total = 2 if self.pick_kind == "distance" else 3
        if len(self._pending) < total:
            prompt = f"Pick {len(self._pending) + 1} of {total}"
            self.props_label.setText(f"Node {node_id} selected · {prompt}")
            self.instruction.emit(prompt)
            return
        kind = self.pick_kind
        self.cancel_pick()
        self._from_form(kind)

    def _from_form(self, kind):
        self.cancel_pick()
        indices = [self.p1_spin.value(), self.p2_spin.value(), self.p3_spin.value()]
        return self._add(kind, indices[: 2 if kind == "distance" else 3])

    def _add(self, kind, indices, label=None):
        doc = self.session.document()
        if doc is None:
            self.props_label.setText("Open a mesh to measure.")
            return None
        try:
            band = None
            if self.minimum.text().strip() or self.maximum.text().strip():
                band = (float(self.minimum.text()), float(self.maximum.text()))
            code = call_text(
                "session",
                "measure_nodes",
                kind,
                indices,
                label=label
                or self.label_edit.text().strip()
                or f"M{len(self.dimensions) + 1}",
                document=doc.name,
                unit=self.unit_edit.text().strip() or "m",
                tolerance_band=band,
            )
            self.session.execute(code)
        except (ValueError, TypeError, IndexError) as exc:
            self.props_label.setText(str(exc))
            return None
        result = self.dimensions[-1]
        self.refresh()
        self.props_label.setText(result.status_reason or result.formatted())
        return result

    def add_distance(self, p1_idx=None, p2_idx=None, label=None):
        return self._add(
            "distance",
            [
                self.p1_spin.value() if p1_idx is None else p1_idx,
                self.p2_spin.value() if p2_idx is None else p2_idx,
            ],
            label,
        )

    def add_angle(self, p1_idx=None, p2_idx=None, p3_idx=None, label=None):
        indices = [
            spin.value() if idx is None else idx
            for spin, idx in zip(
                (self.p1_spin, self.p2_spin, self.p3_spin), (p1_idx, p2_idx, p3_idx)
            )
        ]
        return self._add("angle", indices, label)

    def refresh(self, *, render=True):
        doc = self.session.document()
        self._overlays.clear()
        if (
            doc
            and doc.view.visible
            and not doc.view.warp_field
            and (self.scene is None or self.scene.shows(doc))
        ):
            for dim in self.dimensions:
                pts = dim.anchors.get("reference_points")
                if not pts or dim.status == "stale":
                    continue
                xyz = [tuple(p) + (0.0,) * (3 - len(p)) for p in pts]
                if dim.kind == "radius":
                    xyz = [dim.anchors["center"], xyz[0]]
                self._overlays.append(
                    _OverlayEntry(dim.label, dim.kind, dim.value, dim.unit, xyz)
                )
        self._refresh_table()
        self._sync_scene(render)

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
        self.cancel_pick()
        if self.session.active is not None:
            self.session.execute(
                call_text("session", "clear_dimensions", document=self.session.active)
            )
        self.refresh()

    def _refresh_table(self) -> None:
        self.table.setRowCount(0)
        for dim in self.dimensions:
            r = self.table.rowCount()
            self.table.insertRow(r)
            self.table.setItem(r, 0, QTableWidgetItem(dim.label))
            self.table.setItem(r, 1, QTableWidgetItem(dim.kind))
            self.table.setItem(r, 2, QTableWidgetItem(dim.formatted()))
            status = QTableWidgetItem(dim.status.replace("_", " "))
            status.setToolTip(dim.status_reason)
            self.table.setItem(r, 3, status)

    def _sync_scene(self, render) -> None:
        if self.scene is not None:
            self.scene.sync_measurements(self._overlays)
            if render and self._on_render is not None:
                self._on_render()
