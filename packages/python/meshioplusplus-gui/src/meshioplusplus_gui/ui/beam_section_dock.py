"""Beam section editor: scaled outline preview and section properties."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QColor, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import beam_sections
from .parameter_help import parameter
from .tool_panels import section

DEFAULTS = {
    "rect": "b=0.05 h=0.1",
    "circle": "d=0.05",
    "tube": "d=0.05 t=0.004",
    "box": "b=0.08 h=0.1 t=0.005",
    "i": "b=0.1 h=0.2 tf=0.01 tw=0.006",
    "custom": "",
}


def parse_dimensions(text):
    """``'b=2 h=6'`` -> ``{'b': 2.0, 'h': 6.0}``."""
    out = {}
    for word in text.replace(",", " ").split():
        key, sep, value = word.partition("=")
        if not sep:
            raise ValueError(f"expected name=value, got {word!r}")
        out[key] = float(value)
    return out


def parse_members(text):
    """``name node_a node_b released_a released_b`` per line; a release list
    is comma separated DOF names or ``-`` for none."""
    out = {}
    for n, line in enumerate(text.splitlines(), 1):
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        if len(w) != 5:
            raise ValueError(f"line {n}: expected name a b released_a released_b")
        rel = [set() if x == "-" else set(x.split(",")) for x in w[3:]]
        out[w[0]] = (int(w[1]), int(w[2]), rel[0], rel[1])
    return out


class _Outline(QWidget):
    def __init__(self):
        super().__init__()
        self.setMinimumHeight(140)
        self.loops = []
        self.centroid = None

    def paintEvent(self, _event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        if not self.loops:
            return
        pts = np.vstack(self.loops)
        lo, hi = pts.min(0), pts.max(0)
        span = max((hi - lo).max(), 1e-12)
        scale = 0.85 * min(self.width(), self.height()) / span
        mid = (lo + hi) / 2

        def pos(v):  # y up on screen
            return QPointF(
                self.width() / 2 + (v[0] - mid[0]) * scale,
                self.height() / 2 - (v[1] - mid[1]) * scale,
            )

        p.setPen(QPen(QColor("#2a6f97"), 2))
        p.setBrush(QColor(42, 111, 151, 70))
        for loop in self.loops:
            p.drawPolygon(QPolygonF([pos(v) for v in loop]))
        if self.centroid is not None:
            p.setPen(QPen(QColor("#c1121f"), 2))
            c = pos(self.centroid)
            p.drawLine(c + QPointF(-6, 0), c + QPointF(6, 0))
            p.drawLine(c + QPointF(0, -6), c + QPointF(0, 6))


class BeamSectionDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Beam section", window)
        self.setObjectName("beamSectionDock")
        self.window = window
        self.result = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.kind = QComboBox()
        self.kind.addItems(list(DEFAULTS))
        self.kind.setAccessibleName("Profile")
        self.kind.currentTextChanged.connect(self._kind_changed)
        parameter(
            form,
            "Profile",
            self.kind,
            "Select the section shape to load its dimension names and example values.",
        )
        self.dims = QLineEdit(DEFAULTS["rect"])
        self.dims.setAccessibleName("Dimensions")
        parameter(
            form,
            "Dimensions",
            self.dims,
            "Enter name=value pairs in consistent length units. For a rectangle, b is width and h is height.",
        )
        self.outline_label = QLabel("Custom outline, one 'y z' pair per line")
        layout.addWidget(self.outline_label)
        self.points = QPlainTextEdit("0 0\n3 0\n3 1\n1 1\n1 3\n0 3")
        self.points.setMaximumHeight(70)
        self.points.setAccessibleName("Custom outline")
        layout.addWidget(self.points)
        self._kind_changed(self.kind.currentText())
        self.button = QPushButton("Compute the section")
        self.button.clicked.connect(self.compute)
        layout.addWidget(self.button)
        self.outline = _Outline()
        layout.addWidget(self.outline)
        options0 = section(layout, "Member releases")
        options0.addWidget(QLabel("Releases: name node_a node_b released_a released_b"))
        self.members = QPlainTextEdit("m1 1 2 - rz\nm2 2 3 rz -")
        self.members.setMaximumHeight(60)
        self.members.setAccessibleName("Members with releases")
        options0.addWidget(self.members)
        self.release_button = QPushButton("Check the releases")
        self.release_button.clicked.connect(self.check_releases)
        options0.addWidget(self.release_button)
        options1 = section(layout, "Beam chains")
        form = QFormLayout()
        options1.addLayout(form)
        options1.addWidget(QLabel("Chain nodes: x y z per line"))
        self.chain = QPlainTextEdit("0 0 0\n1 0 0\n1 1 0\n1 1 1")
        self.chain.setMaximumHeight(70)
        self.chain.setAccessibleName("Chain nodes")
        options1.addWidget(self.chain)
        self.chain_up = QLineEdit("0 0 1")
        self.chain_up.setAccessibleName("Start up vector")
        chain_form = QFormLayout()
        parameter(
            chain_form,
            "Start up vector",
            self.chain_up,
            "Enter three components to orient the first section along the beam chain.",
        )
        options1.addLayout(chain_form)
        self.chain_button = QPushButton("Propagate the frames and show the twists")
        self.chain_button.clicked.connect(self.check_chain)
        options1.addWidget(self.chain_button)
        self.chain_load = QPushButton(
            "Take the chain from the active model's line cells"
        )
        self.chain_load.clicked.connect(self.load_chain)
        options1.addWidget(self.chain_load)
        self.chain_draw = QPushButton("Draw the frames in the viewport")
        self.chain_draw.clicked.connect(self.draw_chain)
        options1.addWidget(self.chain_draw)
        options2 = section(layout, "Shell offsets")
        form = QFormLayout()
        options2.addLayout(form)
        self.shell_text = QLineEdit("0.01 middle")
        self.shell_text.setAccessibleName("Shell thickness and offset")
        shell_form = QFormLayout()
        parameter(
            shell_form,
            "Shell: thickness offset",
            self.shell_text,
            "Enter shell thickness and the offset of its reference surface in the same length units.",
        )
        options2.addLayout(shell_form)
        self.shell_button = QPushButton("Show the shell surface heights")
        self.shell_button.clicked.connect(self.check_shell)
        options2.addWidget(self.shell_button)
        self.shell_draw = QPushButton("Draw the shell thickness on the active model")
        self.shell_draw.clicked.connect(self.draw_shell)
        options2.addWidget(self.shell_draw)
        options3 = section(layout, "Shell orientation")
        form = QFormLayout()
        options3.addLayout(form)
        self.seed = QLineEdit("0")
        self.seed.setAccessibleName("Seed cell")
        seed_form = QFormLayout()
        parameter(
            seed_form,
            "Shell patch: seed cell",
            self.seed,
            "Index of the first cell used to trace the connected shell patch.",
        )
        options3.addLayout(seed_form)
        self.seed_pick = QPushButton("Seed cell = the face nearest the last click")
        self.seed_pick.clicked.connect(self.use_picked_seed)
        options3.addWidget(self.seed_pick)
        self.flip_preview = QPushButton("Preview the patch to reverse")
        self.flip_preview.clicked.connect(lambda: self.reverse_patch(True))
        options3.addWidget(self.flip_preview)
        self.flip_button = QPushButton("Reverse the normals of the patch")
        self.flip_button.clicked.connect(lambda: self.reverse_patch(False))
        options3.addWidget(self.flip_button)
        self.report = QLabel("")
        self.report.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.report.setWordWrap(True)
        layout.addWidget(self.report)

    def _kind_changed(self, kind):
        self.points.setVisible(kind == "custom")
        self.outline_label.setVisible(kind == "custom")
        self.dims.setText(DEFAULTS[kind])

    def compute(self):
        try:
            kind = self.kind.currentText()
            d = parse_dimensions(self.dims.text())
            if kind == "custom":
                d["points"] = [
                    [float(v) for v in line.split()]
                    for line in self.points.toPlainText().splitlines()
                    if line.strip()
                ]
            prof = beam_sections.profile(kind, **d)
            outer, hole = prof if isinstance(prof, tuple) else (prof, None)
            self.result = beam_sections.section_properties(outer, hole)
        except (ValueError, KeyError, TypeError) as exc:
            self.report.setText(f"Cannot compute: {exc}")
            return None
        r = self.result
        self.outline.loops = [outer] + ([hole] if hole is not None else [])
        self.outline.centroid = r["centroid"]
        self.outline.update()
        self.report.setText(
            f"Area {r['area']:.6g}; centroid ({r['centroid'][0]:.5g}, "
            f"{r['centroid'][1]:.5g})\n"
            f"Iyy {r['iyy']:.6g}, Izz {r['izz']:.6g}, Iyz {r['iyz']:.6g}\n"
            f"Principal I1 {r['i1']:.6g}, I2 {r['i2']:.6g} at "
            f"{r['principal_angle']:.2f} deg"
        )
        return r

    def check_releases(self):
        try:
            rows = beam_sections.check_releases(
                parse_members(self.members.toPlainText())
            )
        except ValueError as exc:
            self.report.setText(f"Cannot check: {exc}")
            return None
        self.report.setText(
            "\n".join(f"{who}: {why}" for who, why in rows) or "No mechanism found"
        )
        return rows

    def check_chain(self):
        try:
            pts = [
                [float(v) for v in line.split()]
                for line in self.chain.toPlainText().splitlines()
                if line.strip()
            ]
            up = [float(v) for v in self.chain_up.text().replace(",", " ").split()]
            r = beam_sections.chain_frames(pts, None, start_up=up)
        except (ValueError, TypeError) as exc:
            self.report.setText(f"Cannot propagate: {exc}")
            return None
        lines = [f"member {i + 1}: twist {t:.1f} deg" for i, t in enumerate(r["twist"])]
        lines += [f"member {i + 1}: {why}" for i, why in r["flags"]]
        self.report.setText("\n".join(lines))
        return r

    def check_shell(self):
        import numpy as np

        try:
            word = self.shell_text.text().split()
            if not 1 <= len(word) <= 2:
                raise ValueError("give a thickness and an offset")
            offset = word[1] if len(word) == 2 else "middle"
            try:
                offset = float(offset)
            except ValueError:
                pass
            r = beam_sections.shell_surfaces(
                np.zeros((1, 3)), [[0, 0, 1]], float(word[0]), offset
            )
        except (ValueError, TypeError) as exc:
            self.report.setText(f"Cannot place the surfaces: {exc}")
            return None
        self.report.setText(
            f"Along the normal from the reference surface: top {r['top'][0][2]:+.6g}, "
            f"bottom {r['bottom'][0][2]:+.6g}, mid-plane {r['middle'][0][2]:+.6g}"
        )
        return r

    def load_chain(self):
        """Fill the chain nodes from the active model's line cells, ordered
        along one open path, and propagate the frames along it."""
        try:
            mesh = self.window.session.document().mesh
            segs = [
                (int(r[0]), int(r[1]))
                for block in mesh.cells
                if block.type == "line"
                for r in block.data
            ]
            order = beam_sections.order_chain(segs)
        except (ValueError, TypeError, KeyError, AttributeError) as exc:
            self.report.setText(f"Cannot take the chain: {exc}")
            return None
        self.chain.setPlainText(
            "\n".join(
                " ".join(f"{float(v):.9g}" for v in mesh.points[i]) for i in order
            )
        )
        return self.check_chain()

    def draw_chain(self):
        r = self.check_chain()
        if r is None:
            return None
        scene = getattr(self.window, "scene", None)
        if scene is None:
            self.report.setText("There is no viewport to draw in")
            return None
        pts = [
            [float(v) for v in line.split()]
            for line in self.chain.toPlainText().splitlines()
            if line.strip()
        ]
        verts, segs = beam_sections.frame_overlay(pts, r["frames"])
        return scene.show_overlay_lines(verts, segs, color=(0.9, 0.5, 0.1))

    def draw_shell(self):
        """Draw the top and bottom surfaces of the active model's triangles
        and quadrilaterals at the typed thickness and offset."""
        try:
            word = self.shell_text.text().split()
            if not 1 <= len(word) <= 2:
                raise ValueError("give a thickness and an offset")
            offset = word[1] if len(word) == 2 else "middle"
            try:
                offset = float(offset)
            except ValueError:
                pass
            mesh = self.window.session.document().mesh
            faces = [
                [int(i) for i in row]
                for block in mesh.cells
                if block.type in ("triangle", "quad")
                for row in block.data
            ]
            verts, segs = beam_sections.shell_overlay(
                mesh.points, faces, float(word[0]), offset
            )
            scene = getattr(self.window, "scene", None)
            if scene is None:
                raise ValueError("there is no viewport to draw in")
        except (ValueError, TypeError, KeyError) as exc:
            self.report.setText(f"Cannot draw the shell: {exc}")
            return None
        drawn = scene.show_overlay_lines(verts, segs, color=(0.2, 0.7, 0.4))
        self.report.setText(f"Drew {len(faces)} face(s) at thickness {word[0]}")
        return drawn

    def reverse_patch(self, preview=True):
        try:
            rep = self.window.session.reverse_shell_patch(
                int(self.seed.text()), preview=preview
            )
        except (ValueError, KeyError) as exc:
            self.report.setText(f"Cannot reverse: {exc}")
            return None
        self.report.setText(
            ("Would reverse " if preview else "Reversed ")
            + f"{rep['count']} cell(s): "
            + ", ".join(str(c) for c in rep["cells"][:20])
            + (" ..." if rep["count"] > 20 else "")
        )
        return rep

    def use_picked_seed(self):
        """Set the seed to the shell cell (global number) nearest the last
        click in the viewport."""
        scene = getattr(self.window, "scene", None)
        pos = getattr(scene, "last_pick_position", None)
        if pos is None:
            self.report.setText("Click a point on the model first")
            return None
        try:
            mesh = self.window.session.document().mesh
            faces, numbers, offset = [], [], 0
            for block in mesh.cells:
                if block.type in ("triangle", "quad"):
                    for k, row in enumerate(block.data):
                        faces.append([int(i) for i in row])
                        numbers.append(offset + k)
                offset += len(block.data)
            cell = numbers[beam_sections.nearest_face(mesh.points, faces, pos)]
        except (ValueError, KeyError) as exc:
            self.report.setText(f"Cannot pick: {exc}")
            return None
        self.seed.setText(str(cell))
        self.report.setText(f"Seed cell {cell}")
        return cell
