"""Report the conformal interfaces between open surface documents."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .parameter_help import parameter
from .tool_panels import section


class TopologyDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Shared topology", window)
        self.setObjectName("topologyDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = QFormLayout()
        layout.addLayout(form)
        self.tolerance = QDoubleSpinBox()
        self.tolerance.setDecimals(9)
        self.tolerance.setRange(1e-12, 1e6)
        self.tolerance.setValue(1e-9)
        self.tolerance.setAccessibleName("Merge tolerance")
        parameter(form, "Merge tolerance", self.tolerance)
        self.button = QPushButton("Find shared faces")
        self.button.clicked.connect(self.analyse)
        layout.addWidget(self.button)
        self.select_button = QPushButton("Select shared cells of the active document")
        self.select_button.clicked.connect(self.select_shared)
        layout.addWidget(self.select_button)
        self.interfaces = QTableWidget(0, 3)
        self.interfaces.setHorizontalHeaderLabels(("Part", "Part", "Shared faces"))
        self.interfaces.setAccessibleName("Interfaces")
        layout.addWidget(self.interfaces)
        self.outer = QTableWidget(0, 2)
        self.outer.setHorizontalHeaderLabels(("Part", "Outer faces"))
        self.outer.setAccessibleName("Outer faces")
        layout.addWidget(self.outer)
        options0 = section(layout, "Cavities and caps")
        options0.addWidget(QLabel("Seed points, one 'x y z' per line"))
        self.seeds = QPlainTextEdit()
        self.seeds.setMaximumHeight(60)
        self.seeds.setAccessibleName("Seed points")
        options0.addWidget(self.seeds)
        self.seed_button = QPushButton("Classify the seeds")
        self.seed_button.clicked.connect(self.classify)
        options0.addWidget(self.seed_button)
        self.cap_picked_button = QPushButton("Cap the leak nearest the last click")
        self.cap_picked_button.clicked.connect(self.cap_picked_leak)
        self.cap_button = QPushButton("Cap the leaks temporarily")
        self.cap_button.clicked.connect(self.cap_leaks)
        options0.addWidget(self.cap_picked_button)
        options0.addWidget(self.cap_button)
        self.cavity_button = QPushButton("Preview the kept cavities")
        self.cavity_button.clicked.connect(self.preview_cavities)
        options0.addWidget(self.cavity_button)
        options1 = section(layout, "Flow domain and leaks")
        form = QFormLayout()
        options1.addLayout(form)
        self.axis = QComboBox()
        self.axis.addItems(("x", "y", "z"))
        self.axis.setAccessibleName("Flow direction")
        parameter(form, "Flow direction", self.axis)
        self.direction = QLineEdit()
        self.direction.setAccessibleName("Flow vector")
        self.direction.setPlaceholderText("dx dy dz (empty = use the axis above)")
        parameter(form, "Flow vector", self.direction)
        self.extents = {}
        for key, label, value in (
            ("up", "Upstream (body lengths)", 2.0),
            ("down", "Downstream (body lengths)", 5.0),
            ("side", "Lateral (body lengths)", 2.0),
        ):
            box = QDoubleSpinBox()
            box.setRange(0.0, 1e6)
            box.setValue(value)
            box.setAccessibleName(label)
            self.extents[key] = box
            parameter(form, label, box)
        self.domain_button = QPushButton(
            "Size the far field around the active document"
        )
        self.domain_button.clicked.connect(self.farfield)
        options1.addWidget(self.domain_button)
        self.show_leaks_button = QPushButton("Show leaks in viewport")
        self.show_leaks_button.clicked.connect(self.show_leaks)
        options1.addWidget(self.show_leaks_button)
        self.leaks = QTableWidget(0, 2)
        self.leaks.setHorizontalHeaderLabels(("Leak (open edges)", "Nodes"))
        self.leaks.setAccessibleName("Leaks")
        options1.addWidget(self.leaks)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def farfield(self):
        """Report the domain box sized in body lengths along the flow and its
        blockage ratio."""
        from .. import shared_topology as st

        try:
            doc = self.window.session._require(None)
            pts = np.asarray(doc.mesh.points, float)
            lo = np.zeros(3)
            hi = np.zeros(3)
            lo[: pts.shape[1]], hi[: pts.shape[1]] = pts.min(0), pts.max(0)
            words = self.direction.text().replace(",", " ").split()
            if words:
                if len(words) != 3:
                    raise ValueError("a flow vector has three numbers")
                tilt = st.oriented_farfield(
                    (
                        pts
                        if pts.shape[1] == 3
                        else np.hstack([pts, np.zeros((len(pts), 1))])
                    ),
                    [float(w) for w in words],
                    self.extents["up"].value(),
                    self.extents["down"].value(),
                    self.extents["side"].value(),
                )
                self.status.setText(
                    "Aligned box, "
                    + f"{np.ptp(tilt['corners'], axis=0).max():.4g} across at most; "
                    + f"blockage ratio {tilt['blockage']:.3g}"
                    + (" (high)" if tilt["blockage"] > 0.05 else "")
                )
                return tilt
            axis = self.axis.currentIndex()
            dlo, dhi = st.farfield_box(
                lo,
                hi,
                axis,
                self.extents["up"].value(),
                self.extents["down"].value(),
                self.extents["side"].value(),
            )
            ratio = st.blockage_ratio(lo, hi, dlo, dhi, axis)
        except Exception as exc:
            self.status.setText(f"Cannot size the far field: {exc}")
            return None
        self.status.setText(
            "Domain from ("
            + ", ".join(f"{v:.4g}" for v in dlo)
            + ") to ("
            + ", ".join(f"{v:.4g}" for v in dhi)
            + f"); blockage ratio {ratio:.3g}"
            + (" (high: walls will affect the flow)" if ratio > 0.05 else "")
        )
        return dict(low=dlo, high=dhi, blockage=ratio)

    def classify(self):
        """Report whether each seed is inside the combined shell."""
        try:
            seeds = []
            for n, line in enumerate(self.seeds.toPlainText().splitlines(), 1):
                nums = [float(w) for w in line.replace(",", " ").split()]
                if not nums:
                    continue
                if len(nums) != 3:
                    raise ValueError(f"line {n}: expected x y z")
                seeds.append(nums)
            if not seeds:
                raise ValueError("add at least one seed")
            if not self.window.session.documents:
                raise ValueError("open a surface document first")
            res = self.window.session.classify_seeds(
                seeds, tolerance=self.tolerance.value()
            )
        except ValueError as exc:
            self.status.setText(f"Cannot classify: {exc}")
            return None
        words = ["inside" if i else "outside" for i in res["inside"]]
        note = (
            ""
            if res["watertight"]
            else f" (the shell has {res['leaks']} leak(s): answers are unreliable)"
        )
        self.status.setText(
            "; ".join(f"seed {k + 1} {w}" for k, w in enumerate(words)) + note
        )
        scene = getattr(self.window, "scene", None)
        found = [x for x in res["suspect"] if x is not None]
        if scene is not None and found:
            # Mark the nearest opening of the first seed with a small cross.
            c = np.asarray(found[0]["centre"], float)
            pts = np.array([c + e for e in np.vstack([np.eye(3), -np.eye(3)]) * 0.05])
            path = np.asarray(found[0]["path"], float)
            scene.show_overlay_lines(
                np.vstack([pts, path]),
                [[0, 3], [1, 4], [2, 5], [6, 7], [7, 8]],
                color=(1.0, 0.2, 0.2),
            )
        if found:
            c = found[0]["centre"]
            self.status.setText(
                self.status.text()
                + f". Nearest opening to seed 1: leak {found[0]['leak'] + 1} at "
                + f"({c[0]:.4g}, {c[1]:.4g}, {c[2]:.4g}); the path to the "
                + "outside is drawn"
            )
        return res

    def cap_picked_leak(self):
        """Cap only the hole nearest the last click in the viewport."""
        scene = getattr(self.window, "scene", None)
        pos = getattr(scene, "last_pick_position", None)
        if pos is None:
            self.status.setText("Click the opening to cap in the viewport first")
            return None
        found = self.window.session.nearest_leak(pos, tolerance=self.tolerance.value())
        if found is None:
            self.status.setText("The shell has no leak to cap")
            return None
        res = self.window.session.cap_leaks(
            [found[0]], tolerance=self.tolerance.value()
        )
        self.status.setText(
            f"Capped leak {found[0] + 1} ({found[1]:.4g} from the click) in "
            + f"'{res['document']}'; close it to remove the cap"
        )
        return res

    def cap_leaks(self):
        """Add a ``caps`` document that closes every hole of the shell."""
        res = self.window.session.cap_leaks(tolerance=self.tolerance.value())
        if res is None:
            self.status.setText("The shell has no leak to cap")
            return None
        self.status.setText(
            f"Capped {res['caps']} leak(s) in '{res['document']}'; close it to "
            + "remove the caps"
        )
        return res

    def preview_cavities(self):
        """Outline the shell around each seed in green in the viewport."""
        seeds = []
        for line in self.seeds.toPlainText().splitlines():
            if line.strip():
                try:
                    seeds.append([float(w) for w in line.replace(",", " ").split()])
                except ValueError:
                    self.status.setText(f"Cannot read the seed '{line}'")
                    return None
                if len(seeds[-1]) != 3:
                    self.status.setText("Each seed needs three numbers")
                    return None
        if not seeds:
            self.status.setText("Type at least one seed point")
            return None
        res = self.window.session.preview_cavities(
            seeds, tolerance=self.tolerance.value()
        )
        kept = sum(k is not None for k in res["kept"])
        self.status.setText(
            f"{kept} of {len(seeds)} seed(s) lie inside a closed shell; "
            + f"{len(set(k for k in res['kept'] if k is not None))} of "
            + f"{res['shells']} shell(s) kept"
            + (f"; {len(res['voids'])} trapped void(s)" if res["voids"] else "")
        )
        scene = getattr(self.window, "scene", None)
        if scene is not None and res["edges"]:
            scene.show_overlay_lines(
                np.asarray(res["points"], float), res["edges"], color=(0.2, 0.8, 0.3)
            )
        return res

    def show_leaks(self):
        """Draw the open edges of the combined shell over the model."""
        report = getattr(self, "report", None)
        scene = getattr(self.window, "scene", None)
        if report is None:
            self.status.setText("Find shared faces first")
            return None
        if scene is None:
            self.status.setText("There is no viewport to draw in")
            return None
        if not report["leak_edges"]:
            scene.show_overlay_lines(None)
            self.status.setText("The shell has no leak")
            return 0
        n = scene.show_overlay_lines(
            report["leak_points"], report["leak_edges"], color=(1.0, 0.2, 0.2)
        )
        self.status.setText(f"Drew {n} leak edge(s)")
        return n

    def select_shared(self):
        """Put the active document's cells on a shared face into the working
        selection, which the viewport highlights."""
        report = getattr(self, "report", None)
        if report is None:
            self.status.setText("Find shared faces first")
            return None
        try:
            name = self.window.session._require(None).name
        except Exception as exc:
            self.status.setText(f"Cannot select: {exc}")
            return None
        cells = report["shared_cells"].get(name, [])
        if not cells:
            self.status.setText(f"{name} has no cell on a shared face")
            return []
        self.window.session.select_cells(cells)
        self.status.setText(f"Selected {len(cells)} shared cell(s) of {name}")
        return cells

    def analyse(self):
        s = self.window.session
        if len(s.documents) < 1:
            self.status.setText("Open at least one surface document")
            return None
        report = s.shared_interfaces(tolerance=self.tolerance.value())
        self.report = report
        self.interfaces.setRowCount(len(report["interfaces"]))
        for r, (pair, n) in enumerate(report["interfaces"].items()):
            for c, text in enumerate((pair[0], pair[1], str(n))):
                self.interfaces.setItem(r, c, QTableWidgetItem(text))
        self.outer.setRowCount(len(report["outer"]))
        for r, (name, n) in enumerate(report["outer"].items()):
            self.outer.setItem(r, 0, QTableWidgetItem(name))
            self.outer.setItem(r, 1, QTableWidgetItem(str(n)))
        self.leaks.setRowCount(len(report["leaks"]))
        for r, g in enumerate(report["leaks"]):
            nodes = ", ".join(str(n) for n in g["nodes"][:8])
            more = " ..." if len(g["nodes"]) > 8 else ""
            self.leaks.setItem(r, 0, QTableWidgetItem(str(g["edges"])))
            self.leaks.setItem(r, 1, QTableWidgetItem(nodes + more))
        self.status.setText(
            f"{len(report['leaks'])} leak(s); "
            f"{len(report['interfaces'])} interface(s); "
            f"{report['merged_nodes']} node(s) identified across parts"
        )
        return report
