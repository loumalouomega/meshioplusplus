"""CAD revision review and boundary / contact coverage."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QFileDialog, QFormLayout

from ..layers import available_fields
from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class ReviewDock(ToolDock):
    def __init__(self, window):
        super().__init__("Review", "reviewDock", window)
        self._build_revision()
        self._build_coverage()
        self._build_contact()
        self._build_layers()
        self.finish()

    # -- CAD revision -------------------------------------------------------
    def _build_revision(self):
        layout = section(self.layout_, "CAD revision review")
        form = QFormLayout()
        layout.addLayout(form)
        self.old = self.combo("Old revision")
        self.new = self.combo("New revision")
        self.tolerance = self.number("Deviation tolerance", 1e-4, 0.0, 1e9)
        form.addRow("Old revision", self.old)
        form.addRow("New revision", self.new)
        form.addRow("Tolerance", self.tolerance)
        self.button(
            layout, "Refresh documents", lambda: self.sync_documents(self.old, self.new)
        )
        self.compare_button = self.button(layout, "Compare revisions", self.compare)
        self.deviations = self.table(
            layout,
            "Deviating face pairs",
            ("Direction", "Face", "Nearest face", "Max signed", "Faces"),
        )
        self.deviations.itemSelectionChanged.connect(self.show_row)
        self.mappings = self.table(
            layout,
            "Face mappings",
            ("Face", "Change", "Status", "Targets", "Affects"),
        )
        self.targets = self.line(
            "Chosen targets", hint="targets, comma separated (blank: as proposed)"
        )
        layout.addWidget(self.targets)
        self.button(layout, "Approve selected face", self.approve)
        self.button(layout, "Undo last decision", self.undo)
        self.button(layout, "Transfer assignments", self.transfer)
        self.button(layout, "Undo transfer", self.undo_transfer)
        self.button(layout, "Save decisions…", self.save)

    def compare(self):
        if not self.run(
            "review_revision",
            self.old.currentText(),
            self.new.currentText(),
            self.tolerance.value(),
        ):
            return None
        result = self.session.last_result
        fill_table(
            self.deviations,
            [
                (
                    r["direction"],
                    r["source"],
                    r["target"],
                    r["max_signed_deviation"],
                    r["faces"],
                )
                for r in result["rows"]
            ],
        )
        self._rows = result["rows"]
        self.fill_mappings()
        state = "export is blocked" if result["blocked"] else "export is open"
        self.status.setText(
            f"Largest deviation {result['max_deviation']:.4g}; uncovered area "
            f"{result['uncovered_area']:.4g}; {state}"
        )
        segments, points = [], []
        for r in result["rows"]:
            segments.append((len(points), len(points) + 1))
            points += [r["point"], r["closest_point"]]
        self.overlay(np.array(points) if points else None, segments)
        return result

    def fill_mappings(self):
        table = self.session._review_state()["table"]
        fill_table(
            self.mappings,
            [
                (
                    e.source_name,
                    e.change_kind,
                    e.status if e.approved else f"{e.status}: needs approval",
                    ", ".join(e.chosen_targets or e.targets),
                    "; ".join(
                        e.affected_assignments
                        + e.affected_dimensions
                        + e.affected_mesh_sizes
                    ),
                )
                for e in table.entries.values()
            ],
        )

    def show_row(self):
        row = self.deviations.currentRow()
        if row >= 0:
            self.run("show_deviation", row)

    def _current_face(self):
        row = self.mappings.currentRow()
        if row < 0:
            self.status.setText("Select a face mapping first")
            return None
        return self.mappings.item(row, 0).text()

    def approve(self):
        face = self._current_face()
        if face is None:
            return
        targets = [t.strip() for t in self.targets.text().split(",") if t.strip()]
        args = (face, targets) if targets else (face,)
        if self.run("approve_face", *args):
            self.fill_mappings()
            self.status.setText(f"Approved the mapping of {face}")

    def undo(self):
        if self.run("undo_face_decision"):
            self.fill_mappings()
            self.status.setText("Restored the previous mapping")

    def transfer(self):
        if self.run("transfer_reviewed_assignments"):
            self.status.setText("Assignments moved to the new revision")

    def undo_transfer(self):
        if self.run("undo_assignment_transfer"):
            self.status.setText("Assignments restored")

    def save(self, path=None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(
                self, "Save review decisions", "review.json", "JSON (*.json)"
            )
        if path and self.run("save_review", path):
            self.status.setText(f"Decisions saved to {path}")

    # -- coverage -----------------------------------------------------------
    def _build_coverage(self):
        layout = section(self.layout_, "Boundary coverage")
        form = QFormLayout()
        layout.addLayout(form)
        self.stage = self.combo("Load case", ["(all stages)"])
        self.free = self.line(
            "Free regions", hint="intentionally free, comma separated"
        )
        form.addRow("Load case", self.stage)
        form.addRow("Free regions", self.free)
        self.button(layout, "Classify boundary", self.classify)
        self.patches = self.table(
            layout,
            "Boundary patches",
            ("Status", "Area", "Normal", "Regions", "Conditions"),
        )
        self.patches.itemSelectionChanged.connect(self.show_patch)

    def _sync_stages(self):
        problem = self.session.problem
        names = [s.name for s in problem.stages] if problem else []
        current = self.stage.currentText()
        self.stage.clear()
        self.stage.addItems(["(all stages)", *names])
        if current in names:
            self.stage.setCurrentText(current)

    def classify(self):
        stage = self.stage.currentText()
        free = [t.strip() for t in self.free.text().split(",") if t.strip()]
        if not self.run(
            "boundary_coverage",
            None if stage == "(all stages)" else stage,
            tuple(free),
        ):
            return None
        report = self.session.last_result
        fill_table(
            self.patches,
            [
                (
                    p.status,
                    p.area,
                    " ".join(f"{v:.2f}" for v in p.normal),
                    ", ".join(p.regions),
                    ", ".join(p.conditions),
                )
                for p in report.patches
            ],
        )
        self.status.setText(
            "; ".join(f"{k} {v:.4g}" for k, v in report.by_status.items())
        )
        return report

    def show_patch(self):
        """Highlight the patch of the current row: its cells and its outline."""
        row = self.patches.currentRow()
        state = getattr(self.session, "_coverage", None)
        if row < 0 or state is None:
            return
        name, report = state
        patch = report.patches[row]
        self.run("select_patch", patch.patch_id)
        from ..interfaces import _extract_exterior_facets, _pts3

        mesh = self.session.documents[name].mesh
        points = _pts3(mesh)
        facets = _extract_exterior_facets(mesh)
        segments = []
        for i in patch.facet_indices:
            nodes = facets[i]["nodes"]
            segments += [
                (nodes[k], nodes[(k + 1) % len(nodes)]) for k in range(len(nodes))
            ]
        self.overlay(points, segments, color=patch.color)

    def refresh(self):
        self.sync_documents(self.old, self.new)
        self._sync_stages()
        self.sync_documents(self.layer_document)
        self._sync_fields()
        self.refresh_layers()

    # -- contact ------------------------------------------------------------
    def _build_contact(self):
        layout = section(self.layout_, "Contact coverage")
        form = QFormLayout()
        layout.addLayout(form)
        self.master = self.line("Master region")
        self.secondary = self.line("Secondary region")
        self.gap = self.number("Pairing tolerance", 1e-4, 0.0, 1e9)
        self.repair_name = self.line("Repair selection name", "unmatched")
        form.addRow("Master region", self.master)
        form.addRow("Secondary region", self.secondary)
        form.addRow("Tolerance", self.gap)
        form.addRow("Repair set", self.repair_name)
        self.button(layout, "Check contact", self.contact)
        self.button(layout, "Select unmatched for repair", self.repair)
        self.button(layout, "Cut the view through the pair", self.cut)

    def contact(self):
        if not self.run(
            "contact_coverage",
            self.master.text(),
            self.secondary.text(),
            self.gap.value(),
        ):
            return None
        row = self.session.last_result
        normal = "reversed" if row.reversed_normal else "opposed"
        self.status.setText(
            f"Gap {row.max_gap:.4g}, penetration {row.max_penetration:.4g}, "
            f"unmatched area {row.unmatched_master_area:.4g} + "
            f"{row.unmatched_secondary_area:.4g}; normals {normal}"
        )
        self._contact = row
        points, segments = [], []
        for a, b, _ in row.gap_segments:
            segments.append((len(points), len(points) + 1))
            points += [a, b]
        # Each side's mean normal, drawn from the middle of its gap segments.
        if points:
            pts = np.asarray(points, float)
            length = 0.15 * float(np.linalg.norm(np.ptp(pts, axis=0)) or 1.0)
            for start, normal_ in (
                (pts[0::2].mean(axis=0), row.master_normal),
                (pts[1::2].mean(axis=0), row.secondary_normal),
            ):
                segments.append((len(points), len(points) + 1))
                points += [start, start + length * np.asarray(normal_)]
        self.overlay(np.asarray(points, float) if points else None, segments)
        return row

    def repair(self):
        if self.run(
            "select_unmatched",
            self.master.text(),
            self.secondary.text(),
            self.repair_name.text() or "unmatched",
            self.gap.value(),
        ):
            self.status.setText(f"Saved selection {self.repair_name.text()}")

    def cut(self):
        """Section view through the middle of the checked pair."""
        row = getattr(self, "_contact", None)
        if row is None or not row.gap_segments:
            self.status.setText("Check a contact pair with matched facets first")
            return
        middle = np.mean([[a, b] for a, b, _ in row.gap_segments], axis=(0, 1))
        normal = np.asarray(row.master_normal, float)
        axis = np.eye(3)[int(np.argmin(np.abs(normal)))]
        cut = np.cross(normal, axis)
        scene = getattr(self.window, "scene", None)
        if scene is not None:
            scene.set_clip_plane(tuple(middle), tuple(cut))
            self.window._render_canvas()
        self.status.setText("Clipped through the contact pair")

    # -- result layers ------------------------------------------------------
    def _build_layers(self):
        layout = section(self.layout_, "Result layers")
        form = QFormLayout()
        layout.addLayout(form)
        self.layer_name = self.line("Layer name", "layer")
        self.layer_document = self.combo("Layer document")
        self.layer_document.currentTextChanged.connect(lambda _: self._sync_fields())
        self.layer_kind = self.combo(
            "Layer kind", ("contour", "threshold", "slice", "glyph")
        )
        self.layer_source = self.combo("Source field")
        self.layer_color = self.combo("Colour field")
        self.layer_cmap = self.combo("Colour map", _colormaps())
        self.layer_opacity = self.number("Layer opacity", 1.0, 0.0, 1.0, 2)
        self.layer_range = self.line("Colour range", hint="low high (blank: data)")
        self.layer_params = self.line(
            "Layer settings",
            hint="levels=1 2 | low=0 high=1 | origin=0 0 0 normal=0 0 1 | scale=1",
        )
        for label, widget in (
            ("Name", self.layer_name),
            ("Document", self.layer_document),
            ("Kind", self.layer_kind),
            ("Source field", self.layer_source),
            ("Colour field", self.layer_color),
            ("Colour map", self.layer_cmap),
            ("Opacity", self.layer_opacity),
            ("Range", self.layer_range),
            ("Settings", self.layer_params),
        ):
            form.addRow(label, widget)
        self.button(layout, "Add layer", self.add_layer)
        self.button(layout, "Apply to selected layer", self.update_layer)
        self.layers_table = self.table(
            layout,
            "Result layers",
            ("Layer", "Kind", "Source", "Colour", "Visible", "Locked", "Note"),
        )
        for text, slot in (
            ("Show / hide", self.toggle_layer),
            ("Solo", self.solo_layer),
            ("End solo", self.end_solo),
            ("Duplicate", self.duplicate_layer),
            ("Lock / unlock", self.lock_layer),
            ("Move up", lambda: self.move_layer(-1)),
            ("Move down", lambda: self.move_layer(1)),
            ("Remove", self.remove_layer),
        ):
            self.button(layout, text, slot)
        self.memory_label = self.line("Layer memory")
        self.memory_label.setReadOnly(True)
        layout.addWidget(self.memory_label)

    def _sync_fields(self):
        doc = self.session.documents.get(self.layer_document.currentText())
        specs = sorted(available_fields(doc.mesh)) if doc else []
        for box in (self.layer_source, self.layer_color):
            current = box.currentText()
            box.clear()
            box.addItems(specs)
            if current in specs:
                box.setCurrentText(current)

    def _layer_settings(self):
        params = {}
        for key, values in _parse_settings(self.layer_params.text()).items():
            if key in ("levels", "origin", "normal"):
                params[key] = [float(v) for v in values]
            elif key == "stride":
                params[key] = int(values[0])
            elif key == "mode":
                params[key] = values[0]
            else:
                params[key] = float(values[0])
        text = self.layer_range.text().split()
        return params, ([float(v) for v in text] if len(text) == 2 else None)

    def add_layer(self):
        settings = self.attempt("read the settings", self._layer_settings)
        if settings is None:
            return
        params, color_range = settings
        if self.run(
            "add_result_layer",
            self.layer_name.text(),
            self.layer_kind.currentText(),
            self.layer_source.currentText(),
            self.layer_color.currentText(),
            document=self.layer_document.currentText(),
            params=params,
            cmap=self.layer_cmap.currentText(),
            opacity=self.layer_opacity.value(),
            color_range=color_range,
        ):
            self.status.setText(f"Added layer {self.layer_name.text()}")

    def _selected_layer(self):
        row = self.layers_table.currentRow()
        if row < 0:
            self.status.setText("Select a layer first")
            return None
        return self.session.layer_stack.layers[row]

    def update_layer(self):
        layer = self._selected_layer()
        settings = self.attempt("read the settings", self._layer_settings)
        if layer is None or settings is None:
            return
        params, color_range = settings
        changes = dict(
            color_field=self.layer_color.currentText(),
            source_field=self.layer_source.currentText(),
            cmap=self.layer_cmap.currentText(),
            opacity=self.layer_opacity.value(),
            color_range=color_range,
        )
        if params:
            changes["params"] = params
        self.run("set_result_layer", layer.name, **changes)

    def toggle_layer(self):
        layer = self._selected_layer()
        if layer:
            self.run("set_result_layer", layer.name, visible=not layer.visible)

    def solo_layer(self):
        layer = self._selected_layer()
        if layer:
            self.run("solo_result_layer", layer.name)

    def end_solo(self):
        self.run("solo_result_layer", None)

    def duplicate_layer(self):
        layer = self._selected_layer()
        if layer:
            self.run("duplicate_result_layer", layer.name)

    def lock_layer(self):
        layer = self._selected_layer()
        if layer:
            self.run("lock_result_layer", layer.name, not layer.locked)

    def move_layer(self, step):
        layer = self._selected_layer()
        if layer is None:
            return
        names = [x.name for x in self.session.layer_stack.layers]
        k = names.index(layer.name)
        j = min(max(k + step, 0), len(names) - 1)
        names[k], names[j] = names[j], names[k]
        if self.run("reorder_result_layers", names):
            self.layers_table.selectRow(j)

    def remove_layer(self):
        layer = self._selected_layer()
        if layer:
            self.run("remove_result_layer", layer.name)

    def refresh_layers(self):
        stack = self.session.layer_stack
        fill_table(
            self.layers_table,
            [
                (
                    x.name,
                    x.kind,
                    x.source_field,
                    x.color_field,
                    "yes" if x.visible else "no",
                    "yes" if x.locked else "no",
                    f"missing {x.missing_source}" if x.missing_source else "",
                )
                for x in stack.layers
            ],
        )
        report = stack.memory_report()
        self.memory_label.setText(
            f"{report['total_bytes'] / 1024:.1f} KiB in "
            f"{len(report['cached_layers'])} derived mesh(es)"
        )


def _colormaps():
    from ..render import COLORMAPS

    return COLORMAPS


def _parse_settings(text: str) -> dict[str, list[str]]:
    """``"levels=1 2 scale=3"`` as ``{"levels": ["1", "2"], "scale": ["3"]}``."""
    out: dict[str, list[str]] = {}
    key = None
    for token in text.split():
        head, sep, tail = token.partition("=")
        if sep:
            key = head
            out[key] = [tail] if tail else []
        elif key is None:
            raise ValueError(f"expected name=value, got {token!r}")
        else:
            out[key].append(token)
    return out
