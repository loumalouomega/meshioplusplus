"""Docks of the solver and analysis helpers (roadmap 20.30 to 20.36)."""

from __future__ import annotations

from .analysis_visual import (
    DeckAuditDock,
    DerivedDataDock,
    DesignStudyDock,
    LargeModelDock,
    StressDock,
)
from .json_dock import JsonDock


class JobSimulationDock(JsonDock):
    TITLE, NAME = "Stage orchestration", "jobSimulationDock"
    OPERATIONS = {
        "Simulate": (
            "job_simulation",
            {
                "stages": "mesh: needs\nsolve: needs transfer\ntransfer: needs mesh\nreport: needs mesh",
                "fail": ["transfer"],
            },
        ),
        "Retry stage": ("job_retry", {"name": "transfer"}),
        "Edges and carried outputs": (
            "stage_edges",
            {"stages": "mesh: needs\nsolve: needs mesh"},
        ),
    }


class FlowViewDock(JsonDock):
    TITLE, NAME = "Vortex views", "flowViewDock"
    OPERATIONS = {
        "Criteria of a velocity field": ("flow_criterion_view", {"field": "u"})
    }


__all__ = [
    "DeckAuditDock",
    "DerivedDataDock",
    "DesignStudyDock",
    "FlowViewDock",
    "JobSimulationDock",
    "LargeModelDock",
    "StressDock",
]
