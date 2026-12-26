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


__all__ = [
    "ConnectionsDesignDock",
    "FlowThermalDock",
    "LoadScheduleDock",
    "MaterialTableDock",
    "ProblemSchemaDock",
    "SectionDesignDock",
]
