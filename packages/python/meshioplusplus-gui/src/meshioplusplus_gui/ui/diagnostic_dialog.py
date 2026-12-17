"""Preview and save a diagnostic bundle that carries no model data."""

from __future__ import annotations

import platform
import sys

from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QFileDialog,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
)

from .. import diagnostics_bundle as db


def gather(window, include_log=False):
    """Versions, rendering backend and the steps taken; no documents, paths
    or mesh data. The log is included only on request and redacted."""
    import meshioplusplus as mio

    try:
        from PySide6 import __version__ as qt
    except ImportError:  # pragma: no cover
        qt = "unknown"
    try:
        from vtkmodules.vtkCommonCore import vtkVersion

        vtk = vtkVersion.GetVTKVersion()
    except ImportError:  # pragma: no cover
        vtk = "unknown"
    steps = [line.splitlines()[0][:80] for line in window.session.log]
    return db.collect(
        {
            "meshioplusplus": getattr(mio, "__version__", "unknown"),
            "python": sys.version.split()[0],
            "pyside6": qt,
            "vtk": vtk,
            "platform": platform.system(),
        },
        window.vtk_widget.GetRenderWindow().GetClassName(),
        [db.strip_literals(db.redact(s)) for s in steps],
        "\n".join(window.session.log),
        include_log=include_log,
        documents=len(window.session.documents),
    )


class DiagnosticDialog(QDialog):
    def __init__(self, window):
        super().__init__(window)
        self.setWindowTitle("Diagnostic bundle")
        self.window = window
        layout = QVBoxLayout(self)
        layout.addWidget(
            QLabel(
                "This is everything the bundle will contain. "
                "Model files and project data are never included."
            )
        )
        self.log_box = QCheckBox("Include the command log (home folders redacted)")
        self.log_box.toggled.connect(self.refresh)
        layout.addWidget(self.log_box)
        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        self.preview.setAccessibleName("Bundle contents")
        layout.addWidget(self.preview)
        self.save_button = QPushButton("Save bundle…")
        self.save_button.clicked.connect(self.save)
        layout.addWidget(self.save_button)
        self.refresh()

    def bundle(self):
        return gather(self.window, self.log_box.isChecked())

    def refresh(self, *_):
        self.preview.setPlainText(db.preview(self.bundle()))

    def save(self, path=None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(
                self, "Save bundle", "diagnostics.zip", "Zip (*.zip)"
            )
        if not path:
            return None
        return db.write(path, self.bundle())
