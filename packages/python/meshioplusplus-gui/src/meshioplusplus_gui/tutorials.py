"""Offline tutorials bound to observable model conditions (no Qt).

A step is complete when its condition holds in the session, so the ribbon,
keyboard shortcuts and the console all count. Conditions are names looked up
in :data:`CONDITIONS` (or ``log:<text>`` for a command in the log), keeping
progress serialisable.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import meshioplusplus as mio


def _has_document(s):
    return bool(s.documents)


def _has_history(s):
    return any(d.histories for d in s.documents.values())


def _has_selection_set(s):
    return bool(s.selection_sets)


def _has_series(s):
    return any(d.series is not None for d in s.documents.values())


def _has_observed(s):
    return any(c.get("observed") for d in s.documents.values() for c in d.histories)


CONDITIONS = {
    "document": _has_document,
    "history": _has_history,
    "selection_set": _has_selection_set,
    "series": _has_series,
    "observed": _has_observed,
}


def holds(condition: str, session) -> bool:
    if condition.startswith("log:"):
        needle = condition[4:]
        return any(needle in line for line in session.log)
    return CONDITIONS[condition](session)


@dataclass
class Step:
    text: str
    condition: str
    command: str = ""  # ribbon command identifier that usually does it
    needs: str = ""  # shown when a prerequisite is missing


@dataclass
class Tutorial:
    key: str
    title: str
    steps: list
    fixture: str = "box"  # which disposable model to add

    def make_fixture(self):
        return mio.box(dims=(4, 4, 1), size=(4.0, 4.0, 0.5), cell_type="tetra")


TUTORIALS = [
    Tutorial(
        "plate",
        "Sketch and inspect a plate",
        [
            Step("Open the tutorial plate", "document", "open"),
            Step(
                "Colour the plate by block",
                "log:color_by",
                "style",
                "Open the plate first",
            ),
            Step("Measure one edge", "log:measure", "measure", "Open the plate first"),
        ],
    ),
    Tutorial(
        "repair",
        "Repair a mesh",
        [
            Step("Open the tutorial plate", "document", "open"),
            Step("Clean the mesh", "log:clean", "", "Open the plate first"),
            Step(
                "Save the free edges as a set",
                "selection_set",
                "selections",
                "Clean the mesh first",
            ),
        ],
    ),
    Tutorial(
        "heat",
        "Set up a heat case",
        [
            Step("Open the tutorial plate", "document", "open"),
            Step("Define a problem", "log:problem", "problem", "Open the plate first"),
            Step("Run the case", "log:run", "runs", "Define a problem first"),
        ],
    ),
    Tutorial(
        "sensor",
        "Compare a sensor with the simulation",
        [
            Step("Open a time series", "series", "series"),
            Step("Plot a node history", "history", "history", "Open a series first"),
            Step(
                "Import the measurement",
                "observed",
                "import_history",
                "Plot a history first",
            ),
        ],
    ),
]


@dataclass
class Progress:
    """Where a person is in one tutorial; steps complete in order."""

    tutorial: Tutorial
    done: int = 0
    notes: list = field(default_factory=list)

    def update(self, session) -> int:
        while self.done < len(self.tutorial.steps) and holds(
            self.tutorial.steps[self.done].condition, session
        ):
            self.done += 1
        return self.done

    @property
    def finished(self) -> bool:
        return self.done >= len(self.tutorial.steps)

    @property
    def current(self):
        return None if self.finished else self.tutorial.steps[self.done]

    def blocked(self, session) -> str:
        """Why the current step cannot proceed yet, if a prerequisite is
        absent: the earlier step's hint when nothing is open."""
        step = self.current
        if step is None:
            return ""
        return step.needs if step.needs and not session.documents else ""

    def to_dict(self):
        return dict(key=self.tutorial.key, done=self.done)

    @classmethod
    def from_dict(cls, data):
        by_key = {t.key: t for t in TUTORIALS}
        tutorial = by_key[data["key"]]
        return cls(tutorial, max(0, min(int(data["done"]), len(tutorial.steps))))


def start(key, session):
    """Add the tutorial's disposable model; returns progress at step one."""
    tutorial = next(t for t in TUTORIALS if t.key == key)
    if key != "sensor":
        session.add(tutorial.make_fixture(), f"tutorial-{key}")
    return Progress(tutorial)


def remove_tutorial_data(session):
    """Delete only the documents the tutorials created."""
    names = [n for n in session.documents if n.startswith("tutorial-")]
    for n in names:
        session.close(n)
    return names


def keyboard_path(progress):
    """Command identifiers for the remaining steps, for a keyboard run."""
    return [s.command for s in progress.tutorial.steps[progress.done :] if s.command]
