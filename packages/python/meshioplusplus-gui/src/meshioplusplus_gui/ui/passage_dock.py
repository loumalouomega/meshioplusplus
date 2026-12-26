"""Named ports, the fluid passage, its patch inventory and imprinting."""

from __future__ import annotations

from PySide6.QtWidgets import (
    QAbstractItemView,
    QFileDialog,
    QFormLayout,
    QListWidget,
    QListWidgetItem,
)

from ..commands_fluid import ROLES, LeakError
from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class PassageDock(ToolDock):
    def __init__(self, window):
        super().__init__("Fluid passage", "passageDock", window)
        self.ports = {}
        layout = section(self.layout_, "Openings and ports")
        self.button(layout, "Find openings", self.find)
        self.openings = self.table(layout, "Openings", ("Leak", "Centre", "Size"))
        form = QFormLayout()
        layout.addLayout(form)
        self.port_name = self.line("Port name", "inlet")
        self.role = self.combo("Port role", ROLES)
        form.addRow("Name", self.port_name)
        form.addRow("Role", self.role)
        self.button(layout, "Name selected opening", self.name_port)
        self.named = self.table(layout, "Named ports", ("Name", "Role", "Leak"))

        layout = section(self.layout_, "Passage")
        form = QFormLayout()
        layout.addLayout(form)
        self.seed = self.line("Seed point", "0 0 0")
        form.addRow("Seed", self.seed)
        self.extract_button = self.button(
            layout, "Cap ports and extract passage", self.extract
        )
        self.patches = self.table(
            layout, "Patch inventory", ("Patch", "Role", "Area", "Normal", "Source")
        )
        self.button(layout, "Export inventory", self.export)

        layout = section(self.layout_, "Imprint interfaces")
        self.solids = QListWidget()
        self.solids.setAccessibleName("CAD documents to imprint")
        self.solids.setSelectionMode(QAbstractItemView.MultiSelection)
        self.solids.setMaximumHeight(100)
        layout.addWidget(self.solids)
        self.separate = self.combo("Interface", ("shared", "separate"))
        layout.addWidget(self.separate)
        self.button(layout, "Imprint selected solids", self.imprint)
        self.finish()
        self.document_ = None

    def find(self):
        found = self.attempt("find openings", self.session.port_candidates)
        if found is None:
            return None
        fill_table(
            self.openings,
            [
                (p["leak"], " ".join(f"{v:.4g}" for v in p["centre"]), p["size"])
                for p in found
            ],
        )
        self.status.setText(f"{len(found)} opening(s)")
        return found

    def name_port(self):
        row = self.openings.currentRow()
        name = self.port_name.text().strip()
        if row < 0 or not name:
            self.status.setText("Select an opening and give it a name")
            return
        leak = int(self.openings.item(row, 0).text())
        self.ports = {k: v for k, v in self.ports.items() if v[1] != leak}
        self.ports[name] = (self.role.currentText(), leak)
        fill_table(self.named, [(k, r, i) for k, (r, i) in self.ports.items()])

    def extract(self):
        seed = self.attempt(
            "read the seed", lambda: [float(v) for v in self.seed.text().split()]
        )
        if seed is None:
            return None
        try:
            report = self.session.extract_passage(seed, dict(self.ports))
        except LeakError as exc:
            self.status.setText(f"Leak: {exc}")
            self.overlay(
                exc.path,
                [(i, i + 1) for i in range(len(exc.path) - 1)],
                color=(1.0, 0.2, 0.2),
            )
            return None
        except (ValueError, KeyError, RuntimeError) as exc:
            self.status.setText(f"Cannot extract: {exc}")
            return None
        self.session.record(f"session.extract_passage({seed!r}, {self.ports!r})")
        self.document_ = report["document"]
        fill_table(
            self.patches,
            [
                (
                    p["name"],
                    p["role"],
                    p["area"],
                    " ".join(f"{v:.3g}" for v in p["normal"]),
                    " ".join(p["source_faces"][:3]),
                )
                for p in report["patches"]
            ],
        )
        self.status.setText(
            f"{report['document']}: {report['trapped_voids']} trapped void(s)"
        )
        return report

    def export(self):
        if self.document_ is None:
            self.status.setText("Extract a passage first")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Patch inventory", "patches.json", "JSON (*.json)"
        )
        if path:
            self.run("export_patch_inventory", path, self.document_)

    def imprint(self):
        names = [i.text() for i in self.solids.selectedItems()]
        if len(names) < 2:
            self.status.setText("Select two or more CAD documents")
            return
        report = self.attempt(
            "imprint",
            lambda: self.session.imprint_interfaces(
                names, separate=self.separate.currentText() == "separate"
            ),
        )
        if report is not None:
            self.status.setText(
                f"{report['shared_faces']} shared face(s), area "
                f"{report['shared_area']:.5g}; {report['duplicate_walls']} duplicate "
                "wall(s)"
            )

    def refresh(self):
        chosen = {i.text() for i in self.solids.selectedItems()}
        self.solids.clear()
        for name, doc in self.session.documents.items():
            if hasattr(doc.mesh, "_solid_model"):
                item = QListWidgetItem(name, self.solids)
                item.setSelected(name in chosen)
