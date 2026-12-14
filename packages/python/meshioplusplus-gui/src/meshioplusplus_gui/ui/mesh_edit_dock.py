"""Interactive local mesh editing dock backed by undoable Session history (19.4.4)."""

from __future__ import annotations

from typing import Callable, Optional

from PySide6.QtWidgets import (
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from ..local_edit import (
    brush_paint_field,
    brush_paint_region,
    delete_and_cap_cells,
    move_vertex,
    split_edge,
    swap_edge,
)
from ..session import Session


class MeshEditDock(QDockWidget):
    """Direct local mesh editing panel (vertex move, edge swap/split, cap, 3D brush)."""

    def __init__(
        self,
        session: Session,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Local Mesh Edit", parent)
        self.setObjectName("meshEditDock")
        self.session = session
        self._on_render = on_render

        body = QWidget(self)
        root = QVBoxLayout(body)
        form = QFormLayout()

        # Vertex move controls
        self.vid_spin = QSpinBox()
        self.vid_spin.setRange(0, 10_000_000)
        self.vx = self._dspin(0.0)
        self.vy = self._dspin(0.0)
        self.vz = self._dspin(0.0)
        v_row = QHBoxLayout()
        v_row.addWidget(self.vid_spin)
        v_row.addWidget(self.vx)
        v_row.addWidget(self.vy)
        v_row.addWidget(self.vz)
        self.move_btn = QPushButton("Move Vertex")
        self.move_btn.clicked.connect(self.apply_move_vertex)
        form.addRow("Vertex (id, x, y, z):", v_row)
        form.addRow("", self.move_btn)

        # Edge swap / split controls
        self.e0_spin = QSpinBox()
        self.e1_spin = QSpinBox()
        for sb in (self.e0_spin, self.e1_spin):
            sb.setRange(0, 10_000_000)
        self.e1_spin.setValue(1)
        e_row = QHBoxLayout()
        e_row.addWidget(self.e0_spin)
        e_row.addWidget(self.e1_spin)
        self.swap_btn = QPushButton("Swap Edge")
        self.swap_btn.clicked.connect(self.apply_swap_edge)
        self.split_btn = QPushButton("Split Edge")
        self.split_btn.clicked.connect(self.apply_split_edge)
        e_row.addWidget(self.swap_btn)
        e_row.addWidget(self.split_btn)
        form.addRow("Edge (v0, v1):", e_row)

        # Delete & cap
        self.cell_id_spin = QSpinBox()
        self.cell_id_spin.setRange(0, 10_000_000)
        self.cap_btn = QPushButton("Delete & Cap Cell")
        self.cap_btn.clicked.connect(self.apply_delete_and_cap)
        c_row = QHBoxLayout()
        c_row.addWidget(self.cell_id_spin)
        c_row.addWidget(self.cap_btn)
        form.addRow("Cell ID:", c_row)

        # 3D brush controls
        self.bx = self._dspin(0.0)
        self.by = self._dspin(0.0)
        self.bz = self._dspin(0.0)
        self.bradius = self._dspin(0.5)
        self.bval = self._dspin(0.1)
        self.bfield = QLineEdit("sizing")
        self.bregion = QLineEdit("painted_region")
        b_row = QHBoxLayout()
        b_row.addWidget(self.bx)
        b_row.addWidget(self.by)
        b_row.addWidget(self.bz)
        form.addRow("Brush center:", b_row)
        form.addRow("Brush radius:", self.bradius)
        form.addRow("Field / Value:", self._pair(self.bfield, self.bval))
        form.addRow("Region name:", self.bregion)

        b_btns = QHBoxLayout()
        self.paint_field_btn = QPushButton("Paint Sizing Field")
        self.paint_field_btn.clicked.connect(self.apply_brush_field)
        self.paint_region_btn = QPushButton("Paint Region Tag")
        self.paint_region_btn.clicked.connect(self.apply_brush_region)
        b_btns.addWidget(self.paint_field_btn)
        b_btns.addWidget(self.paint_region_btn)
        form.addRow("", b_btns)

        root.addLayout(form)
        self.status_label = QLabel("All local edits support Undo / Redo.")
        self.status_label.setWordWrap(True)
        root.addWidget(self.status_label)
        root.addStretch(1)
        self.setWidget(body)

    @staticmethod
    def _dspin(val: float) -> QDoubleSpinBox:
        sb = QDoubleSpinBox()
        sb.setRange(-1e9, 1e9)
        sb.setDecimals(4)
        sb.setValue(val)
        return sb

    @staticmethod
    def _pair(w1: QWidget, w2: QWidget) -> QHBoxLayout:
        row = QHBoxLayout()
        row.addWidget(w1)
        row.addWidget(w2)
        return row

    def _commit(self, mesh, label: str) -> bool:
        doc = self.session.document()
        if doc is None:
            return False
        self.session._replace(doc, mesh)
        self.status_label.setText(label)
        if self._on_render is not None:
            self._on_render()
        return True

    def apply_move_vertex(
        self,
        vertex_id: Optional[int] = None,
        new_pos=None,
        *,
        locked_nodes=(),
    ) -> bool:
        doc = self.session.document()
        if doc is None:
            return False
        vid = self.vid_spin.value() if vertex_id is None else int(vertex_id)
        pos = (
            (self.vx.value(), self.vy.value(), self.vz.value())
            if new_pos is None
            else new_pos
        )
        try:
            updated = move_vertex(doc.mesh, vid, pos, locked_nodes=locked_nodes)
        except Exception as exc:
            self.status_label.setText(f"Move failed: {exc}")
            return False
        return self._commit(updated, f"Moved vertex {vid}.")

    def apply_swap_edge(
        self, v0: Optional[int] = None, v1: Optional[int] = None
    ) -> bool:
        doc = self.session.document()
        if doc is None:
            return False
        a = self.e0_spin.value() if v0 is None else int(v0)
        b = self.e1_spin.value() if v1 is None else int(v1)
        try:
            updated = swap_edge(doc.mesh, a, b)
        except Exception as exc:
            self.status_label.setText(f"Swap failed: {exc}")
            return False
        return self._commit(updated, f"Swapped edge ({a}, {b}).")

    def apply_split_edge(
        self, v0: Optional[int] = None, v1: Optional[int] = None
    ) -> bool:
        doc = self.session.document()
        if doc is None:
            return False
        a = self.e0_spin.value() if v0 is None else int(v0)
        b = self.e1_spin.value() if v1 is None else int(v1)
        try:
            updated = split_edge(doc.mesh, a, b)
        except Exception as exc:
            self.status_label.setText(f"Split failed: {exc}")
            return False
        return self._commit(updated, f"Split edge ({a}, {b}).")

    def apply_delete_and_cap(self, cell_indices=None) -> bool:
        doc = self.session.document()
        if doc is None:
            return False
        ids = (
            [self.cell_id_spin.value()] if cell_indices is None else list(cell_indices)
        )
        try:
            updated = delete_and_cap_cells(doc.mesh, ids)
        except Exception as exc:
            self.status_label.setText(f"Delete & cap failed: {exc}")
            return False
        return self._commit(updated, f"Deleted and capped {len(ids)} cell(s).")

    def apply_brush_field(
        self,
        center=None,
        radius: Optional[float] = None,
        value: Optional[float] = None,
        field_name: Optional[str] = None,
    ) -> bool:
        doc = self.session.document()
        if doc is None:
            return False
        c = (
            (self.bx.value(), self.by.value(), self.bz.value())
            if center is None
            else center
        )
        r = self.bradius.value() if radius is None else float(radius)
        val = self.bval.value() if value is None else float(value)
        fname = (
            self.bfield.text().strip() or "sizing" if field_name is None else field_name
        )
        updated = brush_paint_field(doc.mesh, c, r, val, field_name=fname)
        ok = self._commit(updated, f"Painted field {fname!r} within r={r:g}.")
        if ok:
            self.session.set_view(color_by=f"point:{fname}", document=doc.name)
        return ok

    def apply_brush_region(
        self,
        center=None,
        radius: Optional[float] = None,
        region_name: Optional[str] = None,
    ) -> bool:
        doc = self.session.document()
        if doc is None:
            return False
        c = (
            (self.bx.value(), self.by.value(), self.bz.value())
            if center is None
            else center
        )
        r = self.bradius.value() if radius is None else float(radius)
        rname = (
            self.bregion.text().strip() or "painted_region"
            if region_name is None
            else region_name
        )
        updated = brush_paint_region(doc.mesh, c, r, rname)
        return self._commit(updated, f"Painted region {rname!r} within r={r:g}.")
