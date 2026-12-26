"""Docks of the physics set-up helpers (roadmap 20.24 to 20.29)."""

from __future__ import annotations

from ..problem_schema import HEAT
from .json_dock import JsonDock

_HEAT_VALUES = {
    "conductivity": 45.0,
    "wall": "convection",
    "film_coefficient": 20.0,
    "ambient_temperature": 293.0,
}


class ProblemSchemaDock(JsonDock):
    TITLE, NAME = "Problem form", "problemSchemaDock"
    OPERATIONS = {
        "Preview form": ("problem_form", {"values": _HEAT_VALUES}),
        "Solver support": (
            "problem_support",
            {"values": _HEAT_VALUES, "solver": "calculix 2.10"},
        ),
        "Deck dry run": ("problem_deck_diff", {"values": _HEAT_VALUES}),
        "Migration preview": (
            "problem_migration",
            {"case": {"version": 1, "values": {"conductivity": 45.0, "h": 20.0}}},
        ),
    }


class MaterialTableDock(JsonDock):
    TITLE, NAME = "Material tables", "materialTableDock"
    OPERATIONS = {
        "Table": (
            "material_table",
            {"text": "T,E\n20,210000\n100,200000\n", "query": 60.0, "unit": "C"},
        ),
        "Orthotropic check": (
            "orthotropic_check",
            {"E1": 140e3, "E2": 10e3, "E3": 10e3, "G12": 5e3, "G13": 5e3,
             "G23": 3e3, "nu12": 0.3, "nu13": 0.3, "nu23": 0.4},
        ),
        "Cylinder frames": ("cylinder_frames", {"axis": [0, 0, 1], "origin": [0, 0, 0]}),
        "Library revisions": (
            "material_revisions",
            {"library": {"steel": {"E": 210000}}, "copies": {"steel": {"E": 200000}}},
        ),
    }


class SectionDesignDock(JsonDock):
    TITLE, NAME = "Sections and layups", "layupDesignDock"
    OPERATIONS = {
        "Beam section": (
            "beam_section_preview",
            {"kind": "rect", "b": 10.0, "h": 20.0, "roll_deg": 90.0},
        ),
        "Ply stack": (
            "ply_stack",
            {"plies": [[0, 0.125], [90, 0.125]], "symmetric": True,
             "material": {"E1": 140e3, "E2": 10e3, "G12": 5e3, "nu12": 0.3}},
        ),
        "Reverse shell": ("shell_reversal", {"seed": 0, "thickness": 0.1}),
    }


class LoadScheduleDock(JsonDock):
    TITLE, NAME = "Load schedule", "loadScheduleDock"
    OPERATIONS = {
        "Scrub stages": (
            "load_scrub",
            {"functions": {"F": [[0, 0], [1, 100], [2, 100], [3, 0]]},
             "boundaries": [0, 1, 2, 3]},
        ),
        "Combinations": (
            "load_combinations",
            {"cases": {"dead": 1.0, "wind": 2.0},
             "combinations": [{"name": "c1", "factors": {"dead": 1.35, "wind": 1.5}}],
             "kinds": {"dead": "linear", "wind": "linear"}},
        ),
        "Audit against deck": (
            "load_audit",
            {"functions": {"F": [[0, 0], [1, 100]]},
             "deck": {"F": [[0, 0], [1, 100]]}, "times": [0.5, 1.0]},
        ),
    }


class ConnectionsDesignDock(JsonDock):
    TITLE, NAME = "Connections", "fastenerDesignDock"
    OPERATIONS = {
        "Match holes": (
            "bolt_pattern",
            {"holes": [
                {"name": "a", "center": [0, 0, 0], "axis": [0, 0, 1], "diameter": 6},
                {"name": "b", "center": [0, 0, 5], "axis": [0, 0, 1], "diameter": 6},
            ]},
        ),
        "Deck and dependencies": (
            "fastener_deck",
            {"fasteners": [
                {"name": "bolt_1", "pair": [1, 2], "preload": 1000, "stage": "clamp",
                 "released": ["rz"], "footprint": "washer"},
            ]},
        ),
        "Result channels": (
            "fastener_channels",
            {"fasteners": [{"name": "bolt_1"}],
             "history": {"bolt_1": [[0, 100, 3, 4]]}},
        ),
    }


class FlowThermalDock(JsonDock):
    TITLE, NAME = "Thermal and flow case", "flowThermalDock"
    OPERATIONS = {
        "Map inlet profile": (
            "inlet_mapping",
            {"coords": [0, 0.25, 0.5, 0.75, 1], "table_x": [0, 0.5, 1],
             "table_v": [0, 1, 0], "shift": 0.1},
        ),
        "Temperature handoff": (
            "temperature_handoff",
            {"source": "thermal", "field": "T", "time": 10.0, "reference": 293.0,
             "radius": 0.5},
        ),
        "Balance worksheet": (
            "mass_balance",
            {"contributions": [
                {"patch": "inlet", "value": 1.0},
                {"patch": "outlet", "value": -1.0},
            ]},
        ),
    }


__all__ = [
    "HEAT", "ConnectionsDesignDock", "FlowThermalDock", "SectionDesignDock", "LoadScheduleDock",
    "MaterialTableDock", "ProblemSchemaDock",
]
