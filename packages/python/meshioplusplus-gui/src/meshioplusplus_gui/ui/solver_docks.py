"""Docks of the solver and analysis helpers (roadmap 20.30 to 20.36)."""

from __future__ import annotations

from .json_dock import JsonDock


class DeckAuditDock(JsonDock):
    TITLE, NAME = "Deck audit", "deckAuditDock"
    OPERATIONS = {
        "Include tree": ("deck_tree", {"path": "case.inp"}),
        "Compare decks": ("deck_compare", {"one": "case.inp", "two": "case_new.inp"}),
        "Line to entities": ("deck_line", {"path": "case.inp", "file": "case.inp", "line": 2}),
    }


class JobSimulationDock(JsonDock):
    TITLE, NAME = "Stage orchestration", "jobSimulationDock"
    OPERATIONS = {
        "Simulate": (
            "job_simulation",
            {"stages": "mesh: needs\nsolve: needs transfer\ntransfer: needs mesh\nreport: needs mesh", "fail": ["transfer"]},
        ),
        "Retry stage": ("job_retry", {"name": "transfer"}),
    }


class DesignStudyDock(JsonDock):
    TITLE, NAME = "Design exploration", "designStudyDock"
    OPERATIONS = {
        "Design": ("study_design", {"parameters": {"t": [1, 5], "w": [10, 20]}, "n": 12, "seed": 1}),
        "Pareto of records": (
            "study_analysis",
            {
                "rows": [{"t": 1}, {"t": 2}],
                "responses": {"mass": "m", "stress": "s"},
                "records": [{"outputs": {"m": [1], "s": [9]}}, {"outputs": {"m": [2], "s": [4]}}],
                "objectives": {"mass": "min", "stress": "min"},
            },
        ),
    }


class DerivedDataDock(JsonDock):
    TITLE, NAME = "Derived data", "derivedDataDock"
    OPERATIONS = {
        "Expressions": ("derived_recipes", {"sources": {"a": [1, 2], "b": [3, 4]}, "expressions": {"s": "a + b", "d": "s * 2"}}),
        "Rate on irregular times": ("derived_rate", {"times": [0, 1, 3, 4], "values": [0, 1, 9, 16]}),
    }


class StressDock(JsonDock):
    TITLE, NAME = "Integration points", "stressInspectDock"
    OPERATIONS = {
        "Quadrature points": ("integration_points", {}),
        "Compare methods": ("stress_methods", {"field": "s"}),
        "Node contributions": ("stress_node", {"field": "s", "node": 0}),
    }


class FlowViewDock(JsonDock):
    TITLE, NAME = "Vortex views", "flowViewDock"
    OPERATIONS = {"Criteria of a velocity field": ("flow_criterion_view", {"field": "u"})}


__all__ = ["DeckAuditDock", "DerivedDataDock", "DesignStudyDock", "FlowViewDock", "JobSimulationDock", "StressDock"]
