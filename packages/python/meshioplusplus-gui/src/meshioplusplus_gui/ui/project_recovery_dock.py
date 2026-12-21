"""Compare a project's autosave with its last complete save, then open one."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (
    QCheckBox,
    QDockWidget,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)


def describe(cmp):
    """Plain-text account of a ``compare_recovery`` result."""
    if not cmp["has_autosave"]:
        return f"No autosave. Last complete save: {cmp['saved_at'] or 'unknown'}."
    lines = [
        f"Last complete save: {cmp['saved_at'] or 'unknown'}",
        f"Autosave: {cmp['autosave_at'] or 'unknown'}"
        + (" (newer)" if cmp["newer"] else " (not newer)"),
    ]
    for key, title in (
        ("added", "Only in the autosave"),
        ("removed", "Missing from the autosave"),
        ("changed", "Different in the autosave"),
        ("unchanged", "Identical"),
    ):
        if cmp[key]:
            lines.append(f"{title}: {', '.join(cmp[key])}")
    ops = cmp.get("operations") or {}
    if ops.get("new"):
        head = (
            "Commands in the autosave (its log differs from the save)"
            if ops.get("diverged")
            else "Commands the autosave would bring back"
        )
        shown = ops["new"][-10:]
        lines.append(
            f"{head}: {len(ops['new'])}"
            + "".join(f"\n  {c.splitlines()[0][:100]}" for c in shown)
            + (
                f"\n  ... {len(ops['new']) - 10} earlier"
                if len(ops["new"]) > 10
                else ""
            )
        )
    return "\n".join(lines)


class ProjectRecoveryDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Project recovery", window)
        self.setObjectName("projectRecoveryDock")
        self.window = window
        self.comparison = None
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        self.path = QLineEdit()
        self.path.setPlaceholderText("Project manifest (.mioproj.json)")
        self.path.setAccessibleName("Project manifest")
        layout.addWidget(self.path)
        row = QHBoxLayout()
        layout.addLayout(row)
        self.compare_button = QPushButton("Compare the autosave")
        self.compare_button.clicked.connect(self.compare)
        row.addWidget(self.compare_button)
        self.open_saved = QPushButton("Open the last save")
        self.open_saved.clicked.connect(lambda: self.open(False))
        row.addWidget(self.open_saved)
        self.open_ro = QPushButton("Open read-only")
        self.open_ro.clicked.connect(lambda: self.open(False, read_only=True))
        row.addWidget(self.open_ro)
        self.open_auto = QPushButton("Open the autosave")
        self.open_auto.clicked.connect(lambda: self.open(True))
        row.addWidget(self.open_auto)
        self.branch_name = QLineEdit()
        self.branch_name.setPlaceholderText("Branch name")
        self.branch_name.setAccessibleName("Branch name")
        layout.addWidget(self.branch_name)
        brow = QHBoxLayout()
        layout.addLayout(brow)
        for text, slot in (
            ("Checkpoint", self.checkpoint),
            ("Fork a branch", self.fork),
            ("Switch to the branch", self.switch),
            ("Show the branches", self.show_branches),
            ("Compare with the branch", self.compare_branch),
        ):
            button = QPushButton(text)
            button.clicked.connect(slot)
            brow.addWidget(button)
        self.field_name = QLineEdit()
        self.field_name.setPlaceholderText("Field to copy from the branch")
        self.field_name.setAccessibleName("Field to copy")
        layout.addWidget(self.field_name)
        crow = QHBoxLayout()
        layout.addLayout(crow)
        self.copy_preview = QPushButton("Preview the copy")
        self.copy_preview.clicked.connect(lambda: self.copy_field(True))
        self.copy_button = QPushButton("Copy the field")
        self.copy_button.clicked.connect(lambda: self.copy_field(False))
        crow.addWidget(self.copy_preview)
        crow.addWidget(self.copy_button)
        self.copy_view_button = QPushButton("Copy the view of that name")
        self.copy_view_button.clicked.connect(lambda: self.copy_setup("view"))
        self.copy_assignments = QCheckBox("Also copy the regions it was assigned to")
        self.copy_assignments.setAccessibleName("Copy the assignments too")
        self.copy_material_button = QPushButton("Copy the material of that name")
        self.copy_material_button.clicked.connect(lambda: self.copy_setup("material"))
        crow.addWidget(self.copy_view_button)
        crow.addWidget(self.copy_material_button)
        layout.addWidget(self.copy_assignments)
        thumbs = QHBoxLayout()
        layout.addLayout(thumbs)
        self.saved_thumb = QLabel("")
        self.saved_thumb.setAccessibleName("Last save thumbnail")
        self.auto_thumb = QLabel("")
        self.auto_thumb.setAccessibleName("Autosave thumbnail")
        thumbs.addWidget(self.saved_thumb)
        thumbs.addWidget(self.auto_thumb)
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.report.setAccessibleName("Recovery report")
        layout.addWidget(self.report)

    def compare(self):
        try:
            self.comparison = self.window.session.compare_recovery(self.path.text())
        except (OSError, ValueError, KeyError) as exc:
            self.comparison = None
            self.report.setPlainText(f"Cannot compare: {exc}")
            return None
        self.report.setPlainText(describe(self.comparison) + self._migration_note())
        self._show_thumbnails()
        return self.comparison

    def _migration_note(self):
        from ..project_revisions import preview_migration, recovered_copy_path

        try:
            prev = preview_migration(self.path.text())
        except (OSError, ValueError):
            return ""
        if prev["status"] == "newer":
            return (
                f"\n\nThis project was written by a newer version (schema "
                f"{prev['version']}, supported {prev['supported']}). Open it read-only, "
                f"do not overwrite it, and save a recovered copy as "
                f"{recovered_copy_path(self.path.text()).name}."
            )
        if prev["status"] == "upgrade":
            return (
                f"\n\nOpening upgrades schema {prev['version']} to "
                f"{prev['supported']}, adding: {', '.join(prev['added']) or 'nothing'}."
            )
        return ""

    def _show_thumbnails(self):
        """Show the thumbnails kept beside the save and the autosave (empty
        when none was written, as for a project saved without a window)."""
        from ..project import AUTOSAVE_SUFFIX, thumbnail_path

        manifest = Path(self.path.text())
        auto = manifest.with_name(manifest.stem + AUTOSAVE_SUFFIX)
        shown = []
        for label, source, caption in (
            (self.saved_thumb, manifest, "Last save"),
            (self.auto_thumb, auto, "Autosave"),
        ):
            pix = QPixmap(str(thumbnail_path(source)))
            if pix.isNull():
                label.clear()
                label.setToolTip(f"{caption}: no thumbnail")
            else:
                label.setPixmap(pix.scaledToWidth(160))
                label.setToolTip(caption)
                shown.append(caption)
        return shown

    def open(self, use_autosave, read_only=False):
        try:
            info = self.window.session.open_project(
                self.path.text(), use_autosave=use_autosave, read_only=read_only
            )
        except (OSError, ValueError, KeyError) as exc:
            self.report.setPlainText(f"Cannot open: {exc}")
            return None
        self.window._refresh_panel()
        missing = getattr(info, "missing", None)
        self.report.setPlainText(
            "Opened the "
            + ("autosave" if use_autosave else "last save")
            + (
                " read-only; save a recovered copy under another name"
                if read_only
                else ""
            )
            + (f"; missing files: {', '.join(map(str, missing))}" if missing else ".")
        )
        return info

    def checkpoint(self):
        rid = self.window.session.commit_checkpoint()
        self.report.setPlainText(f"Checkpoint {rid}")
        return rid

    def fork(self):
        try:
            name = self.window.session.fork_branch(self.branch_name.text())
        except ValueError as exc:
            self.report.setPlainText(f"Cannot fork: {exc}")
            return None
        self.report.setPlainText(f"On branch {name}")
        return name

    def switch(self):
        try:
            rep = self.window.session.switch_branch(self.branch_name.text().strip())
        except KeyError:
            self.report.setPlainText("There is no such branch")
            return None
        self.window._refresh_panel()
        self.report.setPlainText(
            f"Switched to {rep['branch']}; changed: {', '.join(rep['changed']) or 'none'}"
            + (f"; missing here: {', '.join(rep['missing'])}" if rep["missing"] else "")
        )
        return rep

    def show_branches(self):
        rows = self.window.session.branch_report()
        lines = []
        for name, head, history, base, only in rows:
            line = f"{name}: head {head}, ancestry {' <- '.join(history)}"
            if name != rows[0][0]:
                line += (
                    f"; parted from {rows[0][0]} after {base}, "
                    f"first own commit {only[-1] if only else 'none yet'}"
                )
            lines.append(line)
        self.report.setPlainText("\n".join(lines))
        return rows

    def compare_branch(self):
        """Compare the active document on the typed branch with the first
        branch, by geometry, fields and sets."""
        session = self.window.session
        try:
            first = session.branch_report()[0][0]
            diff = session.compare_branches(first, self.branch_name.text().strip())
        except (KeyError, ValueError) as exc:
            self.report.setPlainText(f"Cannot compare: {exc}")
            return None
        g = diff["geometry"]
        lines = [
            f"Points {g['points'][0]} -> {g['points'][1]}, cells "
            f"{g['cells'][0]} -> {g['cells'][1]}; points "
            + ("identical" if g["same_points"] else "differ")
            + ", connectivity "
            + ("identical" if g["same_connectivity"] else "differs")
        ]
        for area in ("fields", "sets", "assignments", "run_inputs"):
            for kind, d in diff.get(area, {}).items():
                parts = [f"{k} {', '.join(v)}" for k, v in d.items() if v]
                if parts:
                    lines.append(f"{kind}: " + "; ".join(parts))
        self.report.setPlainText("\n".join(lines))
        return diff

    def copy_field(self, preview=True):
        try:
            rep = self.window.session.copy_field_from_branch(
                self.branch_name.text().strip(),
                self.field_name.text().strip(),
                preview=preview,
            )
        except (KeyError, ValueError) as exc:
            self.report.setPlainText(f"Cannot copy: {exc}")
            return None
        if not preview:
            self.window._refresh_panel()
        self.report.setPlainText(
            ("Would copy " if preview else "Copied ")
            + f"{self.field_name.text().strip()} ({rep['kind']} field of "
            f"{rep['length']} value(s))"
            + ("; it replaces the existing field" if rep["overwrites"] else "")
        )
        return rep

    def copy_setup(self, what):
        """Copy a saved view or a case material of the typed name from the
        typed branch's last checkpoint, saying what the copy overwrites and,
        for a material, which regions used it there."""
        session = self.window.session
        branch = self.branch_name.text().strip()
        name = self.field_name.text().strip()
        copy = (
            session.copy_view_from_branch
            if what == "view"
            else session.copy_material_from_branch
        )
        extra = {}
        if what == "material" and self.copy_assignments.isChecked():
            extra["assignments"] = True
        try:
            info = copy(branch, name, **extra)
        except (KeyError, ValueError) as exc:
            self.report.setPlainText(f"Cannot copy: {exc}")
            return None
        note = "; it replaces the one here" if info["overwrites"] else ""
        if what == "material" and "assigned" in info:
            note += (
                f"; assigned to {', '.join(info['assigned']) or 'no region'}"
                + (
                    f"; no such region here: {', '.join(info['skipped'])}"
                    if info["skipped"]
                    else ""
                )
                + (
                    f"; already has a section: {', '.join(info['kept'])}"
                    if info["kept"]
                    else ""
                )
            )
        elif what == "material" and info["used_by"]:
            note += (
                "; its assignments to " + ", ".join(info["used_by"]) + " are not copied"
            )
        self.report.setPlainText(f"Copied the {what} {name}{note}")
        return info
