"""Docks of the physics set-up helpers (roadmap 20.24 to 20.29)."""

from __future__ import annotations

from .json_dock import JsonDock
from .physics_visual import (
    ConnectionsDesignDock,
    FlowThermalDock,
    LoadScheduleDock,
    MaterialTableDock,
    ProblemSchemaDock,
)
from .tool_panels import section


class SectionDesignDock(JsonDock):
    TITLE, NAME = "Sections and layups", "layupDesignDock"
    OPERATIONS = {
        "Beam section": (
            "beam_section_preview",
            {"kind": "rect", "b": 10.0, "h": 20.0, "roll_deg": 90.0},
        ),
        "Ply stack": (
            "ply_stack",
            {
                "plies": [[0, 0.125], [90, 0.125]],
                "symmetric": True,
                "material": {"E1": 140e3, "E2": 10e3, "G12": 5e3, "nu12": 0.3},
            },
        ),
        "Reverse shell": ("shell_reversal", {"seed": 0, "thickness": 0.1}),
    }

    def __init__(self, window):
        super().__init__(window)
        layout = section(self.layout_, "Draw on the model")
        self.thickness = self.number("Shell thickness", 0.1, 0.0, 1e9, 4)
        self.offset = self.combo("Reference surface", ("middle", "bottom", "top"))
        self.roll = self.line("Member rolls", "", "cell=degrees; ...")
        self.insertion = self.line("Insertion offset", "0 0", "local y z")
        self.releases = self.line("Member releases", "", "cell=rx,ry; ...")
        for w in (
            self.thickness,
            self.offset,
            self.roll,
            self.insertion,
            self.releases,
        ):
            layout.addWidget(w)
        self.button(layout, "Show shell faces", self.show_shell)
        self.button(layout, "Show beam frames", self.show_frames)

    def show_shell(self):
        out = self.attempt(
            "draw the shell",
            lambda: self.session.shell_faces(
                self.thickness.value(), self.offset.currentText()
            ),
        )
        if out is None:
            return None
        count = len(out["top"])
        points = list(out["top"]) + list(out["bottom"])
        segments = []
        for c in out["cells"]:
            for a, b in zip(c, c[1:] + c[:1]):
                segments += [(a, b), (a + count, b + count)]
        segments += [(i, i + count) for i in {n for c in out["cells"] for n in c}]
        self.overlay(points, segments, color=(0.2, 0.6, 0.9))
        self.status.setText(f"Top and bottom faces of {len(out['cells'])} cell(s)")
        return out

    def show_frames(self):
        def build():
            rolls = dict(
                part.split("=") for part in self.roll.text().split(";") if part.strip()
            )
            releases = dict(
                part.split("=")
                for part in self.releases.text().split(";")
                if part.strip()
            )
            return self.session.beam_frames(
                roll_deg={int(k): float(v) for k, v in rolls.items()},
                offset=tuple(float(v) for v in self.insertion.text().split()),
                releases={int(k): v.strip().split(",") for k, v in releases.items()},
            )

        out = self.attempt("draw the frames", build)
        if out is None:
            return None
        import numpy as np

        lengths = [np.linalg.norm(f["x"]) for f in out]
        points = self.session.document().mesh.points
        size = 0.1 * float(np.ptp(points, axis=0).max() or 1) * float(np.mean(lengths))
        vertices, segments = [], []
        for f in out:
            base = len(vertices)
            vertices.append(f["origin"])
            vertices += [f["origin"] + size * f[a] for a in ("x", "y", "z")]
            segments += [(base, base + k) for k in (1, 2, 3)]
        self.overlay(vertices, segments, color=(0.9, 0.5, 0.1))
        twisted = [f["cell"] for f in out if f["twisted"]]
        backwards = [f["cell"] for f in out if f["reversed"]]
        released = {f["cell"]: f["releases"] for f in out if f["releases"]}
        self.status.setText(
            f"{len(out)} frames; twisted {twisted}, reversed {backwards}, "
            f"released {released or 'none'}"
        )
        return out


__all__ = [
    "ConnectionsDesignDock",
    "FlowThermalDock",
    "LoadScheduleDock",
    "MaterialTableDock",
    "ProblemSchemaDock",
    "SectionDesignDock",
]
