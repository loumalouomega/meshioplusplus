"""Shared file choices for session and graph macro exports."""

from pathlib import Path

from PySide6.QtWidgets import QFileDialog, QMessageBox


def choose_macro_path(parent, *, json_only=False):
    pipeline = "CLI pipeline (*.json)"
    path, selected = QFileDialog.getSaveFileName(
        parent,
        "Export CLI pipeline" if json_only else "Save macro",
        filter=pipeline if json_only else f"Python (*.py);;{pipeline}",
    )
    if not path:
        return None
    if not Path(path).suffix:
        path += ".json" if json_only or selected == pipeline else ".py"
    allowed = (".json",) if json_only else (".json", ".py")
    if Path(path).suffix.lower() not in allowed:
        QMessageBox.warning(
            parent, "Export macro", "Choose a file ending in " + " or ".join(allowed)
        )
        return None
    return path


def choose_pipeline_output(parent):
    path, _ = QFileDialog.getSaveFileName(
        parent, "Choose pipeline output (written when run)"
    )
    return path
