"""Visual pipeline and node graph editor dock (19.4.1)."""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

from PySide6.QtCore import QRectF
from PySide6.QtGui import QBrush, QColor, QPen
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFileDialog,
    QGraphicsScene,
    QGraphicsView,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from ..operations import write_pipeline
from ..session import Session, call_text


def load_pipeline_step_catalogue() -> dict[str, dict[str, Any]]:
    """Load the bundled ``pipeline_steps.json`` specification keyed by step name."""
    spec_path = Path(__file__).resolve().parent.parent / "pipeline_steps.json"
    if not spec_path.is_file():
        return {}
    raw = json.loads(spec_path.read_text(encoding="utf-8"))
    steps = raw.get("steps") if isinstance(raw, dict) else raw
    out: dict[str, dict[str, Any]] = {}
    if isinstance(steps, list):
        for entry in steps:
            if isinstance(entry, dict) and "name" in entry:
                out[str(entry["name"])] = entry
    elif isinstance(steps, dict):
        for k, v in steps.items():
            out[str(k)] = v if isinstance(v, dict) else {}
    return out


@dataclass
class PipelineNode:
    """One operation node in the visual pipeline DAG."""

    node_id: str
    step: str
    params: dict[str, Any] = field(default_factory=dict)
    preview_summary: str = ""


class PipelineGraphDock(QDockWidget):
    """Interactive visual DAG editor over ``pipeline_steps.json`` with live preview and export."""

    def __init__(
        self,
        session: Session,
        on_render: Optional[Callable[[], None]] = None,
        parent: Optional[QWidget] = None,
    ):
        super().__init__("Pipeline Graph", parent)
        self.setObjectName("pipelineGraphDock")
        self.session = session
        self._on_render = on_render
        self.catalogue = load_pipeline_step_catalogue()
        self.nodes: list[PipelineNode] = []
        self._preview_cache: dict[str, Any] = {}

        body = QWidget(self)
        root = QVBoxLayout(body)

        add_row = QHBoxLayout()
        self.step_combo = QComboBox()
        names = sorted(self.catalogue.keys()) or [
            "clean",
            "smooth",
            "extract_surface",
            "extract_skin",
            "flip_normals",
        ]
        self.step_combo.addItems(names)
        self.params_edit = QLineEdit()
        self.params_edit.setPlaceholderText('JSON params, e.g. {"iterations": 3}')
        self.add_btn = QPushButton("Add Node")
        self.add_btn.clicked.connect(self.add_node_from_ui)
        add_row.addWidget(self.step_combo)
        add_row.addWidget(self.params_edit, 1)
        add_row.addWidget(self.add_btn)
        root.addLayout(add_row)

        self.graphics_scene = QGraphicsScene(self)
        self.graphics_view = QGraphicsView(self.graphics_scene)
        self.graphics_view.setMinimumHeight(130)
        root.addWidget(self.graphics_view, 2)

        self.node_list = QListWidget()
        self.node_list.currentRowChanged.connect(self._on_node_selected)
        root.addWidget(self.node_list, 1)

        btn_row = QHBoxLayout()
        self.preview_btn = QPushButton("Preview Node")
        self.preview_btn.clicked.connect(self.preview_selected)
        self.apply_btn = QPushButton("Apply Graph")
        self.apply_btn.clicked.connect(self.apply_graph)
        self.export_json_btn = QPushButton("Export JSON…")
        self.export_json_btn.clicked.connect(self._export_json_dialog)
        self.export_macro_btn = QPushButton("Export Macro…")
        self.export_macro_btn.clicked.connect(self._export_macro_dialog)
        self.clear_btn = QPushButton("Clear")
        self.clear_btn.clicked.connect(self.clear_graph)
        for b in (
            self.preview_btn,
            self.apply_btn,
            self.export_json_btn,
            self.export_macro_btn,
            self.clear_btn,
        ):
            btn_row.addWidget(b)
        root.addLayout(btn_row)

        self.status_label = QLabel("Add pipeline steps to build a reproducible DAG.")
        self.status_label.setWordWrap(True)
        root.addWidget(self.status_label)

        self.setWidget(body)
        self._redraw_dag()

    def add_node(
        self, step: str, params: Optional[dict[str, Any]] = None
    ) -> PipelineNode:
        node = PipelineNode(
            node_id=f"n{len(self.nodes) + 1}",
            step=str(step),
            params=dict(params or {}),
        )
        self.nodes.append(node)
        self._preview_cache.clear()
        self._refresh_list()
        self._redraw_dag()
        return node

    def add_node_from_ui(self) -> Optional[PipelineNode]:
        step = self.step_combo.currentText().strip()
        if not step:
            return None
        raw = self.params_edit.text().strip()
        params: dict[str, Any] = {}
        if raw:
            try:
                parsed = json.loads(raw)
                if not isinstance(parsed, dict):
                    raise ValueError("params must be a JSON object")
                params = parsed
            except Exception as exc:
                self.status_label.setText(f"Invalid params JSON: {exc}")
                return None
        self.params_edit.clear()
        return self.add_node(step, params)

    def clear_graph(self) -> None:
        self.nodes.clear()
        self._preview_cache.clear()
        self._refresh_list()
        self._redraw_dag()
        self.status_label.setText("Pipeline graph cleared.")

    def _refresh_list(self) -> None:
        self.node_list.clear()
        for node in self.nodes:
            p_txt = f" {json.dumps(node.params)}" if node.params else ""
            s_txt = f"  [{node.preview_summary}]" if node.preview_summary else ""
            self.node_list.addItem(f"{node.node_id}: {node.step}{p_txt}{s_txt}")

    def _redraw_dag(self) -> None:
        self.graphics_scene.clear()
        x = 10.0
        box_w, box_h, gap = 120.0, 44.0, 34.0
        pen = QPen(QColor("#4f8ef7"), 1.5)
        arrow_pen = QPen(QColor("#8aa0b8"), 2.0)
        brush = QBrush(QColor("#232833"))

        # Input node
        self.graphics_scene.addRect(QRectF(x, 20.0, 90.0, box_h), pen, brush)
        t0 = self.graphics_scene.addText("Input Mesh")
        t0.setDefaultTextColor(QColor("#e6edf3"))
        t0.setPos(x + 8.0, 30.0)
        prev_x = x + 90.0
        x = prev_x + gap

        for node in self.nodes:
            self.graphics_scene.addLine(prev_x, 42.0, x, 42.0, arrow_pen)
            self.graphics_scene.addRect(QRectF(x, 20.0, box_w, box_h), pen, brush)
            lbl = self.graphics_scene.addText(f"{node.node_id}: {node.step}")
            lbl.setDefaultTextColor(QColor("#e6edf3"))
            lbl.setPos(x + 6.0, 30.0)
            prev_x = x + box_w
            x = prev_x + gap

    def _on_node_selected(self, row: int) -> None:
        if 0 <= row < len(self.nodes):
            node = self.nodes[row]
            self.status_label.setText(
                f"Selected {node.node_id} ({node.step}): {node.preview_summary or 'not previewed'}"
            )

    def preview_node(self, index: int):
        """Evaluate the graph prefix through ``index`` without mutating the document."""
        import meshioplusplus as mio

        doc = self.session.document()
        if doc is None or not (0 <= index < len(self.nodes)):
            return None
        cur = doc.mesh
        for i in range(index + 1):
            node = self.nodes[i]
            fn = getattr(mio, node.step, None)
            if fn is None:
                self.status_label.setText(f"Unknown operation {node.step!r}")
                return None
            out = fn(cur, **node.params)
            if isinstance(out, mio.Mesh):
                cur = out
            node.preview_summary = (
                f"{len(cur.points)} pts, {sum(len(b) for b in cur.cells)} cells"
            )
            self._preview_cache[node.node_id] = cur
        self._refresh_list()
        self.status_label.setText(
            f"Previewed through {self.nodes[index].node_id}: {self.nodes[index].preview_summary}"
        )
        return cur

    def preview_selected(self):
        row = self.node_list.currentRow()
        if row < 0 and self.nodes:
            row = len(self.nodes) - 1
        return self.preview_node(row) if row >= 0 else None

    def apply_graph(self) -> int:
        """Apply every node in order through ``session.apply`` (logged & undoable)."""
        doc = self.session.document()
        if doc is None or not self.nodes:
            return 0
        applied = 0
        for node in self.nodes:
            self.session.apply(node.step, **node.params)
            applied += 1
        self.status_label.setText(f"Applied {applied} pipeline step(s) to {doc.name}.")
        if self._on_render is not None:
            self._on_render()
        return applied

    def export_json(
        self,
        path: str | Path,
        *,
        input_path: str = "input.vtu",
        output_path: str = "output.vtu",
    ) -> Path:
        out = Path(path)
        write_pipeline(out, self._commands(), input_path, output_path)
        self.status_label.setText(f"Exported JSON pipeline to {out.name}.")
        return out

    def _commands(self):
        return [
            call_text("session", "apply", node.step, **node.params)
            for node in self.nodes
        ]

    def export_macro(self, path: str | Path) -> Path:
        if Path(path).suffix.lower() == ".json":
            return self.export_json(path)
        lines = ["# Generated by meshioplusplus-gui Pipeline Graph", *self._commands()]
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("\n".join(lines) + "\n", encoding="utf-8")
        self.status_label.setText(f"Exported Python macro to {out.name}.")
        return out

    def _export_json_dialog(self) -> None:
        self._export_macro_dialog(json_only=True)

    def _export_macro_dialog(self, *, json_only=False) -> None:
        from .macro_files import choose_macro_path, choose_pipeline_output

        path = choose_macro_path(self, json_only=json_only)
        if not path:
            return
        try:
            if Path(path).suffix.lower() == ".json":
                doc = self.session.document()
                source, _ = QFileDialog.getOpenFileName(
                    self, "Choose pipeline input", str(doc.source or "") if doc else ""
                )
                if not source:
                    return
                target = choose_pipeline_output(self)
                if target:
                    self.export_json(path, input_path=source, output_path=target)
            else:
                self.export_macro(path)
        except (ValueError, TypeError, OSError) as exc:
            self.status_label.setText(f"Cannot export macro: {exc}")
