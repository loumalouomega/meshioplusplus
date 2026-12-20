"""Offline tutorials bound to observable model conditions (no Qt).

A step is complete when its condition holds in the session, so the ribbon,
keyboard shortcuts and the console all count. Conditions are names looked up
in :data:`CONDITIONS` (or ``log:<text>`` for a command in the log), keeping
progress serialisable.
"""

from __future__ import annotations

import ast
from dataclasses import dataclass, field

import meshioplusplus as mio


def _has_document(s):
    return bool(s.documents)


def _has_history(s):
    doc = s.document()
    return bool(
        doc
        and any(
            c.get("entity") == "node" and not c.get("observed") for c in doc.histories
        )
    )


def _has_selection_set(s):
    return any(
        sel.document == s.active and (sel.ids or sel.query)
        for sel in s.selection_sets.values()
    )


def _has_series(s):
    return bool(s.document() and s.document().series is not None)


def _has_observed(s):
    return bool(s.document() and any(c.get("observed") for c in s.document().histories))


def _cleaned(s):
    doc = s.document()
    if not doc or not doc.undo:
        return False
    if doc.history.current.operation == "clean":
        return True
    # The console adopts an assignment as a generic revision.
    if doc.history.current.label != "edit" or not s.log:
        return False
    try:
        statements = ast.parse(s.log[-1]).body
    except SyntaxError:
        return False
    for stmt in statements:
        if isinstance(stmt, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "mesh" for t in stmt.targets
        ):
            call = stmt.value
            if (
                isinstance(call, ast.Call)
                and isinstance(call.func, ast.Attribute)
                and call.func.attr == "clean"
                and isinstance(call.func.value, ast.Name)
                and call.func.value.id == "mio"
            ):
                return True
    return False


def _heat(s):
    return bool(
        s.problem and s.problem.problem_type in ("steady_heat", "transient_heat")
    )


def _checked(s):
    doc = s.document()
    last = getattr(s, "last_preflight", None)
    return bool(
        doc
        and last
        and last[:2] == (doc.doc_id, doc.history.current_id)
        and last[2] is s.problem
    )


CONDITIONS = {
    "document": _has_document,
    "blocks": lambda s: bool(
        s.document() and s.document().view.color_by == "part:block"
    ),
    "distance": lambda s: any(
        d.document == s.active and d.kind == "distance" for d in s.dimensions
    ),
    "cleaned": _cleaned,
    "heat": _heat,
    "checked": _checked,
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
                "blocks",
                "style",
                "Open the plate first",
            ),
            Step("Measure one edge", "distance", "measure", "Open the plate first"),
        ],
    ),
    Tutorial(
        "repair",
        "Repair a mesh",
        [
            Step("Open the tutorial plate", "document", "open"),
            Step("Clean the mesh", "cleaned", "clean", "Open the plate first"),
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
            Step("Define a heat problem", "heat", "problem", "Open the plate first"),
            Step(
                "Run the preflight check",
                "checked",
                "preflight",
                "Define a heat problem first",
            ),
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

    document_id: str = ""

    def update(self, session) -> int:
        if self.blocked(session):
            return self.done
        if (
            not self.document_id
            and session.document()
            and (self.tutorial.key != "sensor" or _has_series(session))
        ):
            self.document_id = session.document().doc_id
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
        doc = session.document()
        if not doc:
            return step.needs
        if self.document_id and doc.doc_id != self.document_id:
            return "Activate the tutorial document first"
        if self.tutorial.key == "sensor":
            if self.done and not _has_series(session):
                return "Open a series first"
            if self.done >= 2 and not _has_history(session):
                return "Plot a history first"
        if step.condition == "checked" and not _heat(session):
            return step.needs
        return ""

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
    progress = Progress(tutorial)
    if key != "sensor":
        doc = add_fixture(tutorial, session)
        progress.document_id = doc.doc_id
    return progress


def add_fixture(tutorial, session):
    doc = session.add(tutorial.make_fixture(), f"tutorial-{tutorial.key}")
    doc.tutorial_key = tutorial.key
    return doc


class SensorSeries:
    """Small in-memory temperature series for the offline exercise."""

    times = (0.0, 1.0, 2.0)

    def __init__(self, tutorial):
        import numpy as np

        self.meshes = [tutorial.make_fixture() for t in self.times]
        for t, mesh in zip(self.times, self.meshes):
            mesh.point_data["T"] = np.full(len(mesh.points), 300.0 + t)

    def __len__(self):
        return len(self.times)

    def __getitem__(self, index):
        return self.times[index], self.meshes[index]


def sensor_example(session, progress):
    """Supply local inputs via the same series and CSV readers as user data."""
    from pathlib import Path
    from tempfile import TemporaryDirectory

    if getattr(session.document(), "tutorial_key", None) != "sensor" or not _has_series(
        session
    ):
        progress.done = 0
        series = SensorSeries(progress.tutorial)
        doc = session.add(series[0][1], "tutorial-sensor")
        doc.series = series
        doc.saved = doc.mesh
        doc.tutorial_key = "sensor"
        progress.document_id = doc.doc_id
        session.set_step(0)
    elif not _has_history(session):
        session.time_history("node", 1, "point:T")
    else:
        with TemporaryDirectory() as folder:
            path = Path(folder) / "sensor.csv"
            path.write_text("time,T\n0,300.1\n1,301.2\n2,302.1\n", encoding="utf-8")
            session.import_history(path, 0, [1])


def remove_tutorial_data(session):
    """Delete only the documents the tutorials created."""
    names = [
        n for n, doc in session.documents.items() if getattr(doc, "tutorial_key", None)
    ]
    for key, sel in list(session.selection_sets.items()):
        if sel.document in names:
            del session.selection_sets[key]
    for n in names:
        session.close(n)
    return names


def keyboard_path(progress):
    """Command identifiers for the remaining steps, for a keyboard run."""
    return [s.command for s in progress.tutorial.steps[progress.done :] if s.command]
