"""Build an envelope and trace a governing value back to its source."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFormLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from .. import results_display as rd
from ..envelope import EXTREMES
from ..session import call_text


class EnvelopeDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Result envelope", window)
        self.setObjectName("envelopeDock")
        self.window = window
        self.key = None
        self.last_envelope = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.back = QPushButton("Back to envelope")
        self.back.clicked.connect(self.return_to_envelope)
        layout.addWidget(self.back)
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(Qt.PlainText)
        layout.addWidget(self.summary)
        self.mode = QComboBox()
        self.mode.setAccessibleName("Envelope sources")
        self.mode.currentIndexChanged.connect(self._mode)
        layout.addWidget(self.mode)
        self.cases = QListWidget()
        self.cases.setAccessibleName("Load cases in source order")
        layout.addWidget(self.cases)
        form = QFormLayout()
        layout.addLayout(form)
        self.extreme = QComboBox()
        for label, key in zip(
            ("Maximum", "Minimum", "Largest magnitude (signed)"), EXTREMES
        ):
            self.extreme.addItem(label, key)
        form.addRow("Extreme", self.extreme)
        self.transfer = QComboBox()
        self.transfer.setAccessibleName("Mesh transfer")
        self.transfer.addItem("Exact mesh and IDs only", None)
        self.transfer.addItem("Map nodes · barycentric", "barycentric")
        self.transfer.addItem("Map cells · conservative", "conservative")
        layout.addWidget(self.transfer)
        self.restart = QComboBox()
        self.restart.setAccessibleName("Duplicate restart times")
        self.restart.addItem("Keep first frame at equal times", "first")
        self.restart.addItem("Keep last frame at equal times", "last")
        layout.addWidget(self.restart)
        self.limit = QLineEdit()
        self.limit.setPlaceholderText("Optional upper limit")
        layout.addWidget(self.limit)
        self.build = QPushButton("Compute envelope")
        self.build.clicked.connect(self.compute)
        layout.addWidget(self.build)
        self.rank_label = QLabel("Top 10 · ID, value and source number")
        layout.addWidget(self.rank_label)
        self.ranking = QListWidget()
        self.ranking.setAccessibleName("Most extreme values by ID")
        self.ranking.itemClicked.connect(self.focus_entity)
        self.ranking.itemActivated.connect(self.focus_entity)
        self.ranking.setMaximumHeight(210)
        layout.addWidget(self.ranking)
        self.entity = QLineEdit()
        self.entity.setAccessibleName("Node or cell ID")
        self.entity.setPlaceholderText("Type an ID or use Query in the view")
        layout.addWidget(self.entity)
        self.notice = QLabel()
        self.notice.setWordWrap(True)
        self.notice.setTextFormat(Qt.PlainText)
        layout.addWidget(self.notice)
        self.jump = QPushButton("Open governing source")
        self.jump.clicked.connect(self.open_source)
        layout.addWidget(self.jump)
        self.trace = QPushButton("Plot reference trace")
        self.trace.clicked.connect(self.plot_trace)
        layout.addWidget(self.trace)
        layout.addStretch()
        self.entity.textChanged.connect(self.lookup)
        self.extreme.currentIndexChanged.connect(self.lookup)
        self.extreme.activated.connect(self.show_extreme)
        self.visibilityChanged.connect(self.refresh)

    def _mode(self):
        self.cases.setVisible(self.mode.currentData() in ("cases", "restart"))
        self.restart.setVisible(self.mode.currentData() == "restart")

    def refresh(self, *_):
        if self.isHidden():
            return
        session = self.window.session
        doc = session.document()
        field = doc.view.color_by if doc else None
        info = doc.envelope_info if doc else None
        key = (
            session.active,
            id(doc.mesh) if doc else None,
            tuple(session.documents),
            field,
            doc.view.component if doc else None,
            bool(info),
            id(doc.series) if doc else None,
        )
        if key == self.key:
            return
        self.key = key
        if info:
            self.last_envelope = doc.name
        previous = session.documents.get(self.last_envelope)
        self.back.setVisible(bool(not info and previous and previous.envelope_info))
        ready = bool(field and not rd.is_part(field))
        for widget in (self.mode, self.build, self.limit, self.transfer):
            widget.setVisible(ready and not info)
        for widget in (self.entity, self.jump, self.ranking, self.rank_label):
            widget.setVisible(bool(info))
        self.cases.hide()
        self.restart.hide()
        self.trace.setVisible(
            bool(info and all("time" in src for src in info["sources"]))
        )
        self.notice.clear()
        if info:
            kind = "node" if info["field"].startswith("point:") else "cell"
            label = rd.display_array_name(info["field"], info["component"])
            note = f"{label} · {len(info['sources'])} sources\nInspect a {kind} by ID or use Query."
            if info.get("limit") is not None:
                note += f"\nLimit > {info['limit']:g}"
            if info.get("restart"):
                note += (
                    f"\nEqual times keep {info['restart']} · first extreme wins ties"
                )
            if info.get("transfer"):
                errors = [
                    s["round_trip_max"]
                    for s in info["sources"]
                    if s.get("round_trip_max") is not None
                ]
                missing = sum(len(s.get("unmatched", [])) for s in info["sources"])
                err = f"{max(errors):.5g}" if errors else "unavailable"
                note += f"\n{info['transfer']} · {missing} unmapped samples · max round-trip error {err}"
            self.summary.setText(note)
            prefix = info["prefix"]
            for i, k in enumerate(EXTREMES):
                if field and field.split(":", 1)[-1].startswith(prefix + k):
                    self.extreme.setCurrentIndex(i)
            self.rank(doc, kind)
            self.lookup()
            return
        if not ready:
            self.summary.setText("Choose a numeric field in Documents → Colour by.")
            return
        self.summary.setText(
            rd.display_array_name(field, doc.view.component)
            + "\nUse consistent units. Choose a map for remeshing. First source wins ties."
        )
        self.mode.clear()
        if doc.series is not None:
            self.mode.addItem(f"All {len(doc.series)} time steps", "series")
        self.mode.addItem("Open cases · current frames", "cases")
        if doc.series is not None:
            self.mode.addItem("Restart segments · all checked series", "restart")
        self.cases.clear()
        for name, other in session.documents.items():
            if field in other.field_names():
                item = QListWidgetItem(name, self.cases)
                item.setCheckState(
                    Qt.Checked if other.view.visible or other is doc else Qt.Unchecked
                )
                if other is doc:
                    item.setFlags(item.flags() & ~Qt.ItemIsUserCheckable)
        self._mode()
        self.notice.setText(
            "The new mesh includes both bounds, signed peak, span, finite counts and governing sources."
        )

    def return_to_envelope(self):
        code = (
            call_text("session", "activate", self.last_envelope)
            + "\n"
            + call_text("session", "show_layers", isolate=True)
        )
        self.window.run_command(code, then=self.window._reset_camera)

    def focus_entity(self, item):
        doc = self.window.session.document()
        entity_id = item.data(Qt.UserRole)
        self.entity.setText(entity_id)
        kind = "node" if doc.envelope_info["field"].startswith("point:") else "cell"
        self.window.run_command(
            call_text("session", "find", kind, int(entity_id), document=doc.name)
        )

    def show_extreme(self):
        doc = self.window.session.document()
        if doc and doc.envelope_info:
            info = doc.envelope_info
            field = (
                info["field"].split(":", 1)[0]
                + ":"
                + info["prefix"]
                + self.extreme.currentData()
            )
            self.window._set_view(color_by=field, range=None)

    def rank(self, doc, kind):
        info = doc.envelope_info
        self.ranking.clear()
        key = self.extreme.currentData()
        name = info["field"].split(":", 1)[0] + ":" + info["prefix"] + key
        try:
            values = rd.field_values(doc.mesh, name)[1]
            sources = rd.field_values(doc.mesh, name + "_source")[1]
        except KeyError:
            self.entity.clear()
            return
        scores = (
            abs(values)
            if key == "signed_peak"
            else -values if key == "minimum" else values
        )
        valid = np.flatnonzero(np.isfinite(scores))
        if not len(valid):
            self.entity.clear()
            return
        n = min(10, len(valid))
        threshold = np.partition(scores[valid], len(valid) - n)[len(valid) - n]
        top = valid[scores[valid] > threshold]
        top = np.concatenate((top, valid[scores[valid] == threshold][: n - len(top)]))
        ids = rd.entity_ids(doc.mesh, kind)
        for i in top[np.argsort(-scores[top], kind="stable")]:
            number = int(sources[i])
            item = QListWidgetItem(
                f"{kind.title()} {ids[i]}     {values[i]:.6g}     #{number}",
                self.ranking,
            )
            item.setData(Qt.UserRole, str(ids[i]))
            if 1 <= number <= len(info["sources"]):
                item.setToolTip(info["sources"][number - 1]["name"])
        self.ranking.setCurrentRow(0)
        self.entity.setText(self.ranking.item(0).data(Qt.UserRole))

    def compute(self):
        doc = self.window.session.document()
        names = None
        if self.mode.currentData() in ("cases", "restart"):
            names = [
                self.cases.item(i).text()
                for i in range(self.cases.count())
                if self.cases.item(i).checkState() == Qt.Checked
            ]
            if self.mode.currentData() == "restart":
                names = [
                    n
                    for n in names
                    if self.window.session.documents[n].series is not None
                ]
            elif len(names) < 2:
                self.notice.setText("Select at least two cases with this field.")
                return
        try:
            limit = float(self.limit.text()) if self.limit.text().strip() else None
            if limit is not None and not np.isfinite(limit):
                raise ValueError
        except ValueError:
            self.notice.setText("Enter a finite upper limit or leave it empty.")
            return
        self.window.run_command(
            call_text(
                "session",
                "envelope",
                doc.view.color_by,
                component=doc.view.component,
                document=doc.name,
                documents=names,
                show=self.extreme.currentData(),
                limit=limit,
                transfer=self.transfer.currentData(),
                restart=(
                    self.restart.currentData()
                    if self.mode.currentData() == "restart"
                    else None
                ),
            ),
            background=True,
        )

    def pick(self, hit):
        doc = self.window.session.document()
        if (
            not self.isHidden()
            and doc
            and doc.envelope_info
            and hit
            and hit.document == doc.name
        ):
            node = doc.envelope_info["field"].startswith("point:")
            self.entity.setText(str(hit.point_id if node else hit.cell_id))

    def lookup(self, *_):
        doc = self.window.session.document()
        if not doc or not doc.envelope_info:
            return
        self.jump.setEnabled(False)
        try:
            result = self.window.session.governing_source(
                int(self.entity.text()), self.extreme.currentData()
            )
        except (ValueError, KeyError, IndexError):
            self.notice.setText("Enter a valid ID with a finite observation.")
            return
        msg = f"{result['value']:.7g}   ·   Source {result['number']}\n{result['name']}"
        if "step" in result:
            msg += f"   ·   Step {result['step'] + 1}   ·   t = {result['time']:.7g}"
        info = doc.envelope_info
        kind = "node" if info["field"].startswith("point:") else "cell"
        idx = rd.index_of_id(doc.mesh, kind, int(self.entity.text()))
        prefix = info["field"].split(":", 1)[0] + ":" + info["prefix"]
        for key, label in (
            ("samples", "Finite samples"),
            ("unmapped_samples", "Unmapped samples"),
            ("above_limit", "Above limit"),
            ("duration_above", "Time above"),
            ("observed_duration", "Observed time"),
            ("first_above", "First crossing"),
        ):
            if prefix + key in doc.field_names():
                value = rd.field_values(doc.mesh, prefix + key)[1][idx]
                if np.isfinite(value):
                    msg += f"\n{label}   {value:.7g}"
        if result.get("transfer"):
            msg += "\nInterpolated at reference location. Source IDs may differ."
        self.notice.setText(msg)
        case = self.window.session.documents.get(result["name"])
        available = (
            case
            and case.doc_id == result["id"]
            and ("step" not in result or case.series is not None)
        )
        self.jump.setEnabled(bool(available))
        if not available:
            self.notice.setText(msg + "\nOriginal case or time series unavailable.")

    def plot_trace(self):
        try:
            item = int(self.entity.text())
        except ValueError:
            self.notice.setText("Enter a reference ID")
            return
        self.window.run_command(
            call_text(
                "session", "envelope_trace", item, document=self.window.session.active
            ),
            background=True,
        )

    def open_source(self):
        self.window.run_command(
            call_text(
                "session",
                "governing_source",
                int(self.entity.text()),
                self.extreme.currentData(),
                document=self.window.session.active,
                open_source=True,
            ),
            background=True,
        )
