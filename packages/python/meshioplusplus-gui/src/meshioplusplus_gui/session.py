"""The GUI's model: documents, view state, the command log and macros.

Nothing here imports Qt or VTK. The window is a *shell* over this module: every
button press becomes a line of Python (``session.apply("remesh", ...)``) that
:meth:`Session.execute` runs in :attr:`Session.namespace`, the same namespace
the IPython console uses. A line that succeeds is appended to
:attr:`Session.log`, so a session can be saved as a macro and replayed without
a window (``meshioplusplus-gui --macro file.py --headless``).

A JSON macro runs the CLI settings pipeline on files. A Python macro is a script run in that namespace, where ``session``,
``mio`` (the ``meshioplusplus`` module) and ``np`` are predefined and ``mesh``
is the active document's mesh. Commands a macro runs are not logged one by
one: the log records the ``session.run_macro(...)`` call that ran it.
Rebinding ``mesh`` (``mesh = mio.clean(mesh)``) replaces the active document's
mesh, undoably.
"""

from __future__ import annotations

import json
import os
import tempfile
import threading
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

import numpy as np

import meshioplusplus as mio

from .commands_acceptance import AcceptanceCommands
from .commands_assembly import AssemblyCommands
from .commands_blocks import BlockCommands
from .commands_design import DesignCommands
from .commands_fluid import FluidCommands
from .commands_layer_inspect import LayerInspectCommands
from .commands_layers import LayerCommands
from .commands_patch import PatchCommands
from .commands_physics import PhysicsCommands
from .commands_review import ReviewCommands
from .commands_sheet import SheetCommands
from .commands_sizes import SizeCommands
from .commands_sketch import SketchCommands
from .commands_solver import SolverCommands
from .native_log import capture_warnings

#: Header written at the top of a saved macro, so it also runs as a script.
_MACRO_HEADER = (
    "# meshio++ GUI macro. Run it with `%macro run <file>` in the GUI console,\n"
    "# `meshioplusplus-gui --macro <file> --headless`, or from Python with\n"
    "# `Session().run_macro(<file>)`.\n"
)

#: Undo depth per document; meshes can be large, so it is bounded.
UNDO_DEPTH = 8

#: A mesh of at most this many cells opens with its edges drawn; a larger one
#: opens without (its edges would darken the surface), and *Edges* or
#: ``session.set_view(show_edges=True)`` draws them anyway.
EDGES_MAX_CELLS = 20_000


@dataclass
class ViewState:
    """How a document is drawn. Changed only through :class:`Session` commands."""

    color_by: Optional[str] = None
    kind: str = "volume"  # "volume" or "surface"
    show_edges: bool = False
    cmap: str = "rainbow"
    visible: bool = True
    range: Optional[tuple] = None  # fixed colour range (lo, hi); None fits the data
    representation: str = "surface"
    opacity: float = 1.0
    color: Optional[tuple] = None  # RGB override (0..1); None uses default blue
    edge_color: Optional[tuple] = None  # RGB override (0..1); None draws edges black
    locked: bool = False
    # Results display (see results_display.py): the component of a vector or
    # tensor ``color_by`` drawn ("x", "von_mises", ...; None: magnitude), the
    # point vector field the shape is warped by and its scale, the undeformed
    # outline, and min/max markers.
    component: Optional[str] = None
    warp_field: Optional[str] = None
    warp_scale: float = 1.0
    show_undeformed: bool = False
    show_extrema: bool = False
    # Model inspection: node or cell ID labels ("nodes", "cells"), shrunk
    # cells (1.0: off) and a mesh-check overlay ("free_edges",
    # "non_manifold"). ``color_by="part:<mode>"`` colours by block, cell type,
    # region or material.
    labels: Optional[str] = None
    shrink: float = 1.0
    mesh_check: Optional[str] = None
    field_filter: Optional[tuple] = None  # ("iso", *levels) or ("any"|"all", low, high)


@dataclass
class Document:
    """One mesh open in the session."""

    name: str
    mesh: Any
    source: Optional[str] = None
    view: ViewState = field(default_factory=ViewState)
    undo: list = field(default_factory=list)
    redo: list = field(default_factory=list)
    doc_id: str = field(default_factory=lambda: uuid.uuid4().hex[:12])
    #: Revision DAG with checkpoints, branching and disk spillover (18.1.4).
    history: Any = None
    #: B-rep faces and edges picked on this document (CAD ids, not cells).
    selection: dict = field(default_factory=lambda: {"faces": set(), "edges": set()})
    #: A transient dataset (``meshioplusplus.TimeSeries``) and its current step.
    series: Any = None
    step: int = 0
    envelope_info: Optional[dict] = None
    field_units: dict = field(default_factory=dict)
    #: Line probes (:class:`~.probe.ProbeSpec`), re-evaluated on each step.
    probes: list = field(default_factory=list)
    pinned_profiles: list = field(default_factory=list)
    #: Time histories (:meth:`Session.time_history`) drawn in the plot dock.
    histories: list = field(default_factory=list)
    event_settings: dict = field(default_factory=dict)
    #: The mesh as last read or written; ``None`` until the document is saved.
    saved: Any = field(default=None, repr=False)

    @property
    def modified(self) -> bool:
        """Whether the mesh differs from the one last read or written (an
        edit undone back to that mesh is not a modification)."""
        return self.mesh is not self.saved

    def __post_init__(self):
        if self.history is None and self.mesh is not None:
            from .history import DocumentHistory

            self.history = DocumentHistory(self.mesh, max_memory=UNDO_DEPTH)

    @property
    def time(self):
        """The current step's time, or ``None`` for a single mesh."""
        return None if self.series is None else self.series.times[self.step]

    def field_names(self) -> list[str]:
        """Point and cell data names, as ``"point:<name>"`` / ``"cell:<name>"``."""
        names = [f"point:{k}" for k in sorted(self.mesh.point_data)]
        names += [f"cell:{k}" for k in sorted(self.mesh.cell_data)]
        return names


def macro_dirs() -> list[Path]:
    """Folders searched for macros: ``$MESHIOPLUSPLUS_GUI_MACROS`` (``os.pathsep``
    separated), the user folder and ``./macros`` of the working directory."""
    dirs = []
    env = os.environ.get("MESHIOPLUSPLUS_GUI_MACROS")
    if env:
        dirs += [Path(p) for p in env.split(os.pathsep) if p]
    config = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))
    dirs.append(config / "meshioplusplus-gui" / "macros")
    dirs.append(Path.cwd() / "macros")
    return dirs


def find_macros() -> dict[str, Path]:
    """Map macro name (file stem) to path; earlier folders win on a name clash."""
    found: dict[str, Path] = {}
    for d in macro_dirs():
        if d.is_dir():
            for extension in (".py", ".json"):
                for p in sorted(d.glob("*" + extension)):
                    if p.is_file():
                        found.setdefault(p.stem, p)
    return found


def _run_pipeline_file(path: Path) -> dict:
    """Use the installed CLI in a child so a native writer failure cannot close the GUI."""
    import json
    import subprocess
    import sys

    # Avoid adding the working directory to the import path via python -c.
    entry = (
        "import sys\n"
        "if sys.path[:1] == ['']: del sys.path[0]\n"
        "from meshioplusplus._cli import main\n"
        "raise SystemExit(main())"
    )
    result = subprocess.run(
        [sys.executable, "-c", entry, "pipeline", str(path.absolute()), "--json"],
        capture_output=True,
        text=True,
        errors="replace",
    )
    if result.returncode:
        reason = (
            result.stderr.strip()
            or result.stdout.strip()
            or "The CLI stopped without a report."
        )
        raise ValueError(
            f"Pipeline {path.name} failed (exit {result.returncode}). {reason}"
        )
    return json.loads(result.stdout)


def call_text(target: str, method: str, /, *args, **kwargs) -> str:
    """The Python text of ``target.method(*args, **kwargs)``, from ``repr``s."""
    parts = [repr(a) for a in args] + [f"{k}={v!r}" for k, v in kwargs.items()]
    return f"{target}.{method}({', '.join(parts)})"


def _default_edges(doc: "Document") -> None:
    """Draw the edges of a new document when it is small enough to read them."""
    doc.view.show_edges = (
        not hasattr(doc.mesh, "_solid_model")
        and sum(len(b) for b in doc.mesh.cells) <= EDGES_MAX_CELLS
    )


def _bare_copy(mesh, rd):
    """``mesh``'s points and cells with its ID arrays only (they number the
    entities of a comparison as in the file)."""
    return mio.Mesh(
        mesh.points,
        mesh.cells,
        point_data={k: v for k, v in mesh.point_data.items() if k in rd.NODE_ID_KEYS},
        cell_data={k: v for k, v in mesh.cell_data.items() if k in rd.CELL_ID_KEYS},
    )


def _put(mesh, assoc: str, name: str, values) -> None:
    """Store per-entity ``values`` as a point array, or split into the cell
    blocks of a cell array."""
    if assoc == "point":
        mesh.point_data[name] = values
        return
    sizes = np.cumsum([len(b) for b in mesh.cells])[:-1]
    mesh.cell_data[name] = list(np.split(np.asarray(values), sizes))


def _revalidate_view(doc) -> None:
    """Drop view settings the document's current mesh no longer supports
    (after an edit or another time step)."""
    from . import results_display as rd

    view = doc.view
    names = doc.field_names()
    if view.color_by and not rd.is_part(view.color_by) and view.color_by not in names:
        view.color_by = None
    if rd.is_part(view.color_by):
        view.component = None
    if view.component is not None:
        options = (
            rd.component_options(rd.field_components(doc.mesh, view.color_by))
            if view.color_by
            else []
        )
        if view.component not in options:
            view.component = None
    if not view.color_by or rd.is_part(view.color_by):
        view.field_filter = None
    if view.warp_field and view.warp_field not in rd.displacement_fields(doc.mesh):
        view.warp_field = None


class Session(
    LayerCommands,
    ReviewCommands,
    SketchCommands,
    DesignCommands,
    AssemblyCommands,
    FluidCommands,
    SheetCommands,
    SizeCommands,
    BlockCommands,
    LayerInspectCommands,
    PatchCommands,
    AcceptanceCommands,
    PhysicsCommands,
    SolverCommands,
):
    """Documents plus the namespace their commands run in.

    Listeners registered with :meth:`subscribe` are called as
    ``listener(event, name)`` after each change, with ``event`` one of
    ``"added"``, ``"changed"``, ``"removed"``, ``"view"``, ``"active"``,
    ``"selection"``, ``"probe"``, ``"problem"`` (the problem definition
    changed), ``"progress"`` (see :attr:`progress`) and
    ``"result"`` (an operation returned something other than a mesh; see
    :attr:`last_result`).
    They run on the thread that executed the command; the window marshals
    them to the Qt thread itself.
    """

    def __init__(self, namespace: Optional[dict] = None):
        self.documents: dict[str, Document] = {}
        self.active: Optional[str] = None
        self.log: list[str] = []
        self._listeners: list[Callable[[str, Optional[str]], None]] = []
        self._log_listeners: list[Callable[[], None]] = []
        self._depth = 0
        self._lock = threading.RLock()
        self._cancel = mio.CancelToken()
        #: The last ``(fraction, stage)`` a running operation reported;
        #: ``fraction < 0`` is indeterminate.
        self.progress = (-1.0, "")
        #: The last non-mesh result of :meth:`apply` (a report, a number).
        self.last_result = None
        #: The library warnings of the last command run through :meth:`_run`.
        self.last_warnings: list = []
        #: The operation that produced :attr:`last_result`, when known.
        self.last_operation = ""
        #: Study metadata and Tier 18 state (all Qt/VTK-free).
        self.project_id: Optional[str] = None
        self.plugin_settings: dict[str, dict] = {}
        self.project_path: Optional[str] = None
        self.companions: list = []
        self.embedded_scripts: dict[str, str] = {}
        self.profiles_modified = False
        self.scenes_modified = False
        self.view_presets: dict[str, dict[str, Any]] = {}
        self.display_groups: dict[str, Any] = {}
        self.selection_sets: dict[str, Any] = {}
        self.dimensions: list = []
        self.cameras: dict[str, dict[str, Any]] = {}
        self.problem: Any = None
        self.runs: list = []
        self._preview: Any = None
        self._tx_stack: list[dict[str, Any]] = []
        #: Set by a window: ``provider(path, scale=, transparent=)`` captures
        #: its view for :meth:`screenshot`.
        self.screenshot_provider: Optional[Callable[..., None]] = None
        self.namespace = namespace if namespace is not None else {}
        self.namespace.update({"session": self, "mio": mio, "np": np, "mesh": None})

    def bind_namespace(self, namespace: dict) -> None:
        """Run commands in ``namespace`` from now on (the console's ``user_ns``),
        carrying the current names over."""
        namespace.update(self.namespace)
        self.namespace = namespace

    # -- events -----------------------------------------------------------
    def subscribe(self, listener: Callable[[str, Optional[str]], None]) -> None:
        self._listeners.append(listener)

    def _emit(self, event: str, name: Optional[str]) -> None:
        if event in ("added", "changed", "removed", "active"):
            self._sync_namespace()
        if event == "changed" and name in self.documents:
            if hasattr(self.documents[name].mesh, "_solid_model"):
                self.documents[name].selection = {"faces": set(), "edges": set()}
            _revalidate_view(self.documents[name])
            if self.dimensions:
                self.validate_dimensions(name)
        for listener in list(self._listeners):
            listener(event, name)

    def _sync_namespace(self) -> None:
        doc = self.document()
        self.namespace["mesh"] = doc.mesh if doc is not None else None

    # -- command execution -----------------------------------------------
    def execute(self, code: str, *, record: bool = True) -> None:
        """Run ``code`` in :attr:`namespace`; log it if it succeeds.

        Nested calls (a macro's own lines, a command calling another) are not
        logged, so the log replays to the same state.
        """
        with self._lock:
            self._depth += 1
            try:
                exec(compile(code, "<meshioplusplus-gui>", "exec"), self.namespace)
            finally:
                self._depth -= 1
            if self._depth == 0:
                self.adopt_namespace_mesh()
                if record:
                    self.record(code)

    def adopt_namespace_mesh(self) -> None:
        """If code rebound ``mesh`` to another ``Mesh``, make it the active
        document's mesh (undoable), so ``mesh = mio.clean(mesh)`` just works."""
        current = self.namespace.get("mesh")
        if not isinstance(current, mio.Mesh):
            return
        doc = self.documents.get(self.active) if self.active is not None else None
        if doc is None:
            self.add(current)
        elif current is not doc.mesh:
            self._replace(doc, current)

    def record(self, code: str) -> None:
        """Append already-executed code to the log (the console's hook uses it)."""
        code = code.strip("\n")
        if code:
            self.log.append(code)
            for listener in self._log_listeners:
                listener()

    def subscribe_log(self, listener: Callable[[], None]) -> None:
        """Call ``listener()`` after each command is appended to the log
        (on the thread that ran it)."""
        self._log_listeners.append(listener)

    # -- documents ----------------------------------------------------------
    def document(self, name: Optional[str] = None) -> Optional[Document]:
        name = self.active if name is None else name
        if name is None:
            return None
        try:
            return self.documents[name]
        except KeyError:
            raise KeyError(f"no document named {name!r}") from None

    def set_field_units(self, definitions, document=None):
        """Set project-local unit and basis overrides for the active result."""
        from .field_units import describe

        doc = self._require(document)
        for key, options in definitions.items():
            describe(doc.mesh, key, **options)
        doc.field_units = dict(definitions)
        self._emit("view", doc.name)

    def _unique(self, name: str) -> str:
        if name not in self.documents:
            return name
        i = 2
        while f"{name}-{i}" in self.documents:
            i += 1
        return f"{name}-{i}"

    def add(self, mesh, name: str = "mesh", source: Optional[str] = None) -> Document:
        """Add an in-memory mesh as a new, active document."""
        doc = Document(self._unique(name), mesh, source)
        _default_edges(doc)
        # A mesh read from a file starts saved; one made in memory does not.
        doc.saved = mesh if source is not None else None
        self.documents[doc.name] = doc
        self.active = doc.name
        self._emit("added", doc.name)
        return doc

    def open(self, path: str, name: Optional[str] = None, **read_kwargs) -> Document:
        """Read ``path`` with :func:`meshioplusplus.read` into a new document."""
        if Path(path).suffix.lower() in (".mppcad", ".brep"):
            return self.open_cad(path, name)
        mesh = mio.read(path, **read_kwargs)
        return self.add(mesh, name or Path(path).stem, source=str(path))

    def open_progressively(
        self, path: str, name: Optional[str] = None, arrays=None, **read_kwargs
    ):
        """Show the geometry first, then read the fields (``arrays`` narrows
        them). Returns a generator of documents: geometry only, then complete.
        Formats without selective reads deliver the full mesh at once."""
        first = mio.read(path, points_only=True, **read_kwargs)
        doc = self.add(first, name or Path(path).stem, source=str(path))
        yield doc
        if arrays is None or arrays:
            full = mio.read(path, arrays=arrays, **read_kwargs)
            doc.mesh = doc.saved = full
            self._emit("changed", doc.name)
            yield doc

    def save(self, path: str, document: Optional[str] = None, **write_kwargs) -> None:
        """Write a document with :func:`meshioplusplus.write`."""
        doc = self._require(document)
        from . import solid

        if solid.model(doc.mesh):
            if Path(path).suffix.lower() in solid.EXTENSIONS:
                solid.write(path, doc.mesh)
                if Path(path).suffix.lower() == ".mppcad":
                    doc.saved = doc.mesh
                return
            mio.write(path, doc.mesh, **write_kwargs)
            return
        mio.write(path, doc.mesh, **write_kwargs)
        doc.saved = doc.mesh

    def modified_documents(self) -> list[str]:
        """Names of the documents with changes not yet written."""
        return [name for name, doc in self.documents.items() if doc.modified]

    def screenshot(
        self,
        path: str,
        *,
        scale: int = 1,
        transparent: bool = False,
        size: tuple = (1200, 900),
    ) -> None:
        """Write the view to a PNG: the window's own view when one is open,
        otherwise an off-screen render of ``size`` pixels. ``scale``
        multiplies the resolution; ``transparent`` leaves the background out."""
        if self.screenshot_provider is not None:
            self.screenshot_provider(path, scale=scale, transparent=transparent)
            return
        from .render import screenshot

        screenshot(self, path, size, scale=scale, transparent=transparent)

    def close(self, document: Optional[str] = None) -> None:
        doc = self._require(document)
        self.dimensions[:] = [d for d in self.dimensions if d.document != doc.name]
        del self.documents[doc.name]
        if self.active == doc.name:
            self.active = next(reversed(self.documents), None)
        self._emit("removed", doc.name)

    def show_stand_in(self, mesh, document: Optional[str] = None) -> str:
        """Draw ``mesh`` as ``<name> [proxy]`` in place of a document."""
        doc = self._require(document)
        proxy_name = f"{doc.name} [proxy]"
        if proxy_name in self.documents:
            self.close(proxy_name)
        shown = self.add(mesh, proxy_name)
        self.documents.pop(shown.name)
        shown.name = proxy_name
        self.documents[proxy_name] = shown
        doc.view.visible = False
        self.activate(doc.name)
        self._emit("view", doc.name)
        return proxy_name

    def show_proxy(self, max_cells: int, document: Optional[str] = None) -> dict:
        """Display a decimated stand-in for a large document.

        Hides the document and adds ``<name> [proxy]`` holding at most
        ``max_cells`` cells (replacing an earlier proxy). With a budget that
        covers every cell, the proxy is removed and the document shown again.
        The document's own data is never changed. Returns the cells drawn and
        the document's total."""
        from . import reliability

        doc = self._require(document)
        total = sum(len(b.data) for b in doc.mesh.cells)
        proxy_name = f"{doc.name} [proxy]"
        if proxy_name in self.documents:
            self.close(proxy_name)
            self.activate(doc.name)
        if max_cells >= total:
            doc.view.visible = True
            self._emit("view", doc.name)
            return dict(drawn=total, total=total, proxy=None)
        proxy = reliability.build_decimated_proxy(doc.mesh, int(max_cells))
        self.show_stand_in(proxy.proxy_mesh, doc.name)
        drawn = sum(len(b.data) for b in proxy.proxy_mesh.cells)
        return dict(drawn=drawn, total=total, proxy=proxy_name)

    def activate(self, name: str) -> None:
        self._require(name)
        self.active = name
        self._emit("active", name)

    def _require(self, name: Optional[str]) -> Document:
        # A macro line may have rebound ``mesh`` before calling a command.
        self.adopt_namespace_mesh()
        doc = self.document(name)
        if doc is None:
            raise RuntimeError("no document is open")
        return doc

    # -- operations -----------------------------------------------------------
    def set_mesh(self, mesh, document: Optional[str] = None) -> None:
        """Replace a document's mesh, keeping the old one for :meth:`undo`."""
        self._replace(self._require(document), mesh)

    def _mark_dependents_stale(
        self, doc: Document, reason: str = "mesh modified"
    ) -> None:
        if self.problem is not None:
            self.problem.stale = True
            self.problem.stale_reason = reason

    def _replace(
        self,
        doc: Document,
        mesh,
        *,
        label: str = "edit",
        operation: str = "",
        params: Optional[dict] = None,
    ) -> None:
        in_tx = bool(self._tx_stack and self._tx_stack[-1]["document"] == doc.name)
        if not in_tx:
            doc.undo.append(doc.mesh)
            del doc.undo[:-UNDO_DEPTH]
            doc.redo.clear()
            if doc.history is not None:
                doc.history.push(mesh, label=label, operation=operation, params=params)
        doc.mesh = mesh
        self._mark_dependents_stale(doc, reason=label or operation or "mesh modified")
        self._emit("changed", doc.name)

    def apply(
        self,
        operation: str,
        /,
        *args,
        document: Optional[str] = None,
        as_new: Optional[str] = None,
        **kwargs,
    ):
        """Run ``mio.<operation>(mesh, *args, **kwargs)`` on a document (the
        active one, or ``document``).

        A returned mesh replaces the document's (undoable), or becomes a new
        document named ``as_new`` (and the source is hidden). ``document`` and ``as_new`` are the only
        keywords not passed to the operation. Anything else (a report, a number) is
        returned unchanged and the document is untouched.
        """
        doc = self._require(document)
        func = getattr(mio, operation, None)
        if func is None or not callable(func):
            raise AttributeError(f"meshioplusplus has no operation {operation!r}")
        result = self._run(func, doc.mesh, *args, **kwargs)
        return self._take(doc, result, as_new, operation=operation, params=dict(kwargs))

    def _run(self, func, *args, **kwargs):
        """Call ``func`` with progress reporting and cancellation installed.

        Operations that check the core's cancel token (tetrahedralize, the
        octree meshers, fit_cad, adapt/optimize_volume, sequences) stop with
        ``meshioplusplus.CancelledError`` after :meth:`cancel`; the document is
        then unchanged.
        """
        self._cancel.reset()
        self.progress = (-1.0, getattr(func, "__name__", ""))
        self._emit("progress", None)
        self.last_operation = getattr(func, "__name__", "")
        caught: list = []
        try:
            with capture_warnings() as caught:
                with mio.progress_context(self._on_progress, self._cancel):
                    return func(*args, **kwargs)
        finally:
            self.progress = (1.0, "")
            self._emit("progress", None)
            self.last_warnings = caught
            if caught:
                self._emit("warnings", None)

    def _on_progress(self, fraction, stage):
        self.progress = (float(fraction), str(stage))
        self._emit("progress", None)
        return None

    def cancel(self) -> None:
        """Ask the running operation to stop (safe from any thread)."""
        self._cancel.cancel()

    def _take(self, doc: Document, result, as_new, operation: str = "", params=None):
        if isinstance(result, tuple) and result and isinstance(result[0], mio.Mesh):
            mesh, rest = result[0], result[1:]  # (mesh, report) with return_report
            self._take(doc, mesh, as_new, operation=operation, params=params)
            self.last_result = rest[0] if len(rest) == 1 else rest
            self._emit("result", doc.name)
            return result
        if isinstance(result, mio.Mesh):
            if as_new:
                # The new document is drawn where its source is: hide the source.
                doc.view.visible = False
                self._emit("view", doc.name)
                self.add(result, as_new)
            else:
                self._replace(
                    doc,
                    result,
                    label=operation or "edit",
                    operation=operation,
                    params=params,
                )
        else:
            self.last_result = result
            self._emit("result", doc.name)
        return result

    def undo(self, document: Optional[str] = None) -> None:
        doc = self._require(document)
        if not doc.undo:
            raise RuntimeError(f"nothing to undo in {doc.name!r}")
        doc.redo.append(doc.mesh)
        doc.mesh = doc.undo.pop()
        if doc.history is not None and doc.history.can_undo():
            doc.history.undo()
        self._emit("changed", doc.name)

    def redo(self, document: Optional[str] = None) -> None:
        """Reapply the last undone edit on ``document``."""
        doc = self._require(document)
        if not doc.redo:
            raise RuntimeError(f"nothing to redo in {doc.name!r}")
        doc.undo.append(doc.mesh)
        doc.mesh = doc.redo.pop()
        if doc.history is not None and doc.history.can_redo():
            doc.history.redo()
        self._emit("changed", doc.name)

    # -- view -----------------------------------------------------------------
    def show_layers(self, *, isolate: bool = False) -> None:
        """Show the active document alone or all documents in one redraw."""
        active = self._require(None)
        for doc in self.documents.values():
            doc.view.visible = not isolate or doc is active
        self._emit("view", active.name)

    def set_view(self, document: Optional[str] = None, **changes) -> None:
        """Change how a document is drawn (``color_by``, ``kind``, ``show_edges``,
        ``cmap``, ``visible``, ``range``, ``representation``, ``opacity``,
        ``component``, ``warp_field``, ``warp_scale``, ``show_undeformed``,
        ``show_extrema``).

        Picking another ``color_by`` without a ``component`` keeps the
        component when the new field has it, and otherwise colours a tensor
        by von Mises and anything else by its magnitude."""
        from . import results_display as rd

        doc = self._require(document)
        changes = dict(changes)
        if "color_by" in changes and "component" not in changes:
            new = changes["color_by"]
            keep = doc.view.component
            if new is None or rd.is_part(new):
                changes["component"] = None
            elif new in doc.field_names():
                n = rd.field_components(doc.mesh, new)
                changes["component"] = (
                    keep
                    if keep is not None and keep in rd.component_options(n)
                    else rd.default_component(n)
                )
        field_name = changes.get("color_by", doc.view.color_by)
        if "field_filter" in changes:
            changes["field_filter"] = rd.field_filter_spec(
                field_name, changes["field_filter"]
            )
        elif (
            field_name != doc.view.color_by
            or changes.get("component", doc.view.component) != doc.view.component
        ):
            changes["field_filter"] = None
        for key, value in changes.items():
            if not hasattr(doc.view, key):
                raise TypeError(f"unknown view setting {key!r}")
            if (
                key == "color_by"
                and value is not None
                and value not in self.color_options(doc.name)
            ):
                raise ValueError(
                    f"{doc.name!r} has no field {value!r} "
                    f"(have {self.color_options(doc.name)})"
                )
            if key == "representation" and value not in (
                "surface",
                "wireframe",
                "points",
            ):
                raise ValueError("representation must be surface, wireframe or points")
            if key in ("color", "edge_color") and value is not None:
                value = tuple(float(v) for v in value)
                if len(value) != 3 or not all(0 <= v <= 1 for v in value):
                    raise ValueError("RGB colours need three values between 0 and 1")
            if key == "opacity":
                value = float(value)
                if not 0 <= value <= 1:
                    raise ValueError("opacity must be between 0 and 1")
            if key == "kind" and value not in ("volume", "surface"):
                raise ValueError("kind must be 'volume' or 'surface'")
            if key == "range" and value is not None:
                lo, hi = (float(v) for v in value)
                if not lo < hi:
                    raise ValueError("range must be (lo, hi) with lo < hi")
                value = (lo, hi)
            if key == "component" and value is not None:
                field_name = changes.get("color_by", doc.view.color_by)
                if not field_name or rd.is_part(field_name):
                    raise ValueError("a component needs a color_by field")
                options = rd.component_options(
                    rd.field_components(doc.mesh, field_name)
                )
                if value not in options:
                    raise ValueError(
                        f"{field_name!r} has no component {value!r} (have {options})"
                    )
            if key == "warp_field" and value is not None:
                fields = rd.displacement_fields(doc.mesh)
                if value not in fields:
                    raise ValueError(
                        f"{doc.name!r} has no point vector field {value!r} "
                        f"to warp by (have {fields})"
                    )
            if key == "warp_scale":
                value = float(value)
            if key in ("show_undeformed", "show_extrema"):
                value = bool(value)
            if key == "labels" and value not in (None, "nodes", "cells"):
                raise ValueError("labels must be None, 'nodes' or 'cells'")
            if key == "shrink":
                value = float(value)
                if not 0.0 < value <= 1.0:
                    raise ValueError("shrink must be in (0, 1]; 1 is off")
            if key == "mesh_check" and value not in (
                None,
                "free_edges",
                "non_manifold",
            ):
                raise ValueError(
                    "mesh_check must be None, 'free_edges' or 'non_manifold'"
                )
            setattr(doc.view, key, value)
        self._emit("view", doc.name)

    def extract_contours(self, field: str, levels, component=None, document=None):
        """Create a new document without changing the source geometry."""
        from . import results_display as rd

        doc = self._require(document)
        result = self._run(rd.extract_contours, doc.mesh, field, component, levels)
        self._take(doc, result, f"{doc.name}-contours")
        self.set_view(color_by="cell:iso:value", show_edges=False)
        return result

    # -- results display -------------------------------------------------------
    def _sections(self) -> list:
        problem = self.problem
        if problem is None:
            return []
        return [(s.region, s.material) for s in getattr(problem, "sections", [])]

    def color_options(self, document: Optional[str] = None) -> list[str]:
        """What a document can be coloured by: its fields, then the part
        colourings (``part:block``, ``part:cell_type``, ``part:region`` when
        it has regions, ``part:material`` when the problem assigns some)."""
        from . import results_display as rd

        doc = self._require(document)
        modes = rd.part_modes(doc.mesh, self._sections())
        return doc.field_names() + [f"part:{m}" for m in modes]

    def part_values(self, mode: str, document: Optional[str] = None):
        """``(codes, names)`` of a part colouring (see
        :func:`results_display.part_values`)."""
        from . import results_display as rd

        doc = self._require(document)
        return rd.part_values(doc.mesh, mode, self._sections())

    def find(self, entity: str, entity_id: int, document: Optional[str] = None):
        """Find node or cell ``entity_id`` (its original ID when the mesh has
        them, else its 1-based number): returns its index, location (on the
        drawn, possibly deformed shape), its nodes (a cell) and every field
        value there."""
        from . import results_display as rd

        doc = self._require(document)
        if entity not in ("node", "cell"):
            raise ValueError("entity must be 'node' or 'cell'")
        index = rd.index_of_id(doc.mesh, entity, entity_id)
        points = None
        if doc.view.warp_field:
            points = rd.warped_points(
                doc.mesh, doc.view.warp_field, doc.view.warp_scale
            )
        location = rd.entity_location(doc.mesh, entity, index, points)
        values = {}
        if entity == "node":
            for name, data in sorted(doc.mesh.point_data.items()):
                values[f"point:{name}"] = np.asarray(data)[index].tolist()
            nodes = [int(entity_id)]
            cell_type = None
        else:
            from .readout import _locate

            block, local = _locate(doc.mesh, index)
            for name, blocks in sorted(doc.mesh.cell_data.items()):
                if len(blocks) == len(doc.mesh.cells):
                    values[f"cell:{name}"] = np.asarray(blocks[block])[local].tolist()
            node_ids = rd.entity_ids(doc.mesh, "node")
            nodes = [int(node_ids[i]) for i in rd.cell_nodes(doc.mesh, index)]
            cell_type = str(doc.mesh.cells[block].type)
        result = {
            "document": doc.name,
            "entity": entity,
            "id": int(entity_id),
            "index": index,
            "location": [float(v) for v in location],
            "nodes": nodes,
            "cell_type": cell_type,
            "values": values,
        }
        self.last_result = result
        self._emit("find", doc.name)
        return result

    def deform(
        self,
        field: Optional[str] = None,
        scale="auto",
        undeformed: bool = True,
        document: Optional[str] = None,
    ) -> float:
        """Draw the deformed shape: points moved by ``scale`` times the point
        vector ``field`` (default: the field that looks like a displacement).
        ``scale="auto"`` makes the largest displacement a tenth of the model
        size. ``undeformed`` adds the original outline. Display only: the mesh
        is unchanged; ``set_view(warp_field=None)`` turns it off. Returns the
        scale used."""
        from . import results_display as rd

        doc = self._require(document)
        if field is None:
            field = rd.default_displacement(doc.mesh)
            if field is None:
                raise ValueError(
                    f"{doc.name!r} has no displacement-like point vector field "
                    f"(have {rd.displacement_fields(doc.mesh)}); name one"
                )
        if field not in rd.displacement_fields(doc.mesh):
            raise ValueError(f"{doc.name!r} has no point vector field {field!r}")
        value = rd.auto_warp_scale(doc.mesh, field) if scale == "auto" else float(scale)
        self.set_view(
            doc.name,
            warp_field=field,
            warp_scale=value,
            show_undeformed=bool(undeformed),
        )
        return value

    def extrema(self, document: Optional[str] = None, *, conversion=None) -> dict:
        """Where the coloured field (its component) is smallest and largest on
        the drawn shape: ``{"min": {...}, "max": {...}}`` with value, entity,
        ID and location (see :func:`results_display.extrema`)."""
        from . import results_display as rd

        doc = self._require(document)
        if not doc.view.color_by or rd.is_part(doc.view.color_by):
            raise ValueError(f"{doc.name!r} is not coloured by a field")
        points = None
        if doc.view.warp_field:
            points = rd.warped_points(
                doc.mesh, doc.view.warp_field, doc.view.warp_scale
            )
        return rd.extrema(
            doc.mesh,
            doc.view.color_by,
            doc.view.component,
            points,
            conversion=conversion,
        )

    def fit_range(self, mode: str = "auto", document: Optional[str] = None):
        """Set the colour range of a document's field: ``"auto"`` follows the
        data (every step); ``"data"`` locks it to the current values;
        ``"visible"`` to every visible document coloured by the same field;
        ``"all_steps"`` to every step of a series. Returns the range
        (``None`` for ``"auto"``)."""
        from . import results_display as rd

        doc = self._require(document)
        view = doc.view
        if mode == "auto":
            self.set_view(doc.name, range=None)
            return None
        if not view.color_by or rd.is_part(view.color_by):
            raise ValueError(f"{doc.name!r} is not coloured by a field")
        if mode == "data":
            ranges = [rd.field_range(doc.mesh, view.color_by, view.component)]
        elif mode == "visible":
            ranges = [
                rd.field_range(d.mesh, view.color_by, view.component)
                for d in self.documents.values()
                if (d is doc or d.view.visible) and view.color_by in d.field_names()
            ]
        elif mode == "all_steps":
            if doc.series is None:
                raise RuntimeError(f"{doc.name!r} is not a series")
            ranges = []
            for i in range(len(doc.series)):
                _, mesh = doc.series[i]
                ranges.append(rd.field_range(mesh, view.color_by, view.component))
        else:
            raise ValueError("mode must be auto, data, visible or all_steps")
        lo = min(r[0] for r in ranges)
        hi = max(r[1] for r in ranges)
        if not lo < hi:
            pad = abs(lo) * 1e-6 or 1e-12
            lo, hi = lo - pad, hi + pad
        self.set_view(doc.name, range=(lo, hi))
        return (lo, hi)

    def color_by(
        self, field_name: Optional[str], document: Optional[str] = None
    ) -> None:
        self.set_view(document, color_by=field_name)

    # -- CAD selection and meshing -------------------------------------------
    def select(
        self,
        faces=(),
        edges=(),
        mode: str = "replace",
        document: Optional[str] = None,
    ) -> None:
        """Select B-rep faces and edges (indices into ``info["brep"]``, as
        picked). ``mode`` is ``"replace"``, ``"add"`` or ``"remove"``."""
        if mode not in ("replace", "add", "remove"):
            raise ValueError("mode must be 'replace', 'add' or 'remove'")
        doc = self._require(document)
        sel = doc.selection
        if mode == "replace":
            sel["faces"], sel["edges"] = set(), set()
        for key, ids in (("faces", faces), ("edges", edges)):
            ids = {int(i) for i in ids}
            if mode == "remove":
                sel[key] -= ids
            else:
                sel[key] |= ids
        self._emit("selection", doc.name)

    def clear_selection(self, document: Optional[str] = None) -> None:
        self.select(mode="replace", document=document)

    def open_cad(self, path, name=None):
        """Open an editable STEP, BREP or desktop model."""
        from . import solid

        mesh = self._run(solid.read, path)
        return self.add(mesh, name or Path(path).stem, source=str(path))

    def cad_feature(
        self, tool, *, mode=None, index=None, document=None, name="Part", **params
    ):
        """Create a solid or append/replace a feature on the active solid."""
        from . import solid

        doc = self.document(document)
        part = solid.model(doc.mesh) if doc else None
        if mode is None and index is not None and part:
            mode = part.features[index]["mode"]
        if mode is None:
            mode = (
                ("Union" if part else "New")
                if tool in solid.PROFILES or tool == "Combine"
                else "Edit"
            )
        if index is None and mode == "New" and tool in solid.PROFILES:
            part = None
        elif not part:
            raise ValueError("Create or import a CAD model first")
        features = list(part.features) if part else []
        if index is not None and features[index]["tool"] == tool:
            params = {**features[index]["parameters"], **params}
        feature = dict(tool=tool, mode=mode, parameters=solid.parameters(tool, params))
        if tool in solid.PATTERNS:
            if index is None or features[index]["tool"] != tool:
                raise ValueError("Recover a hole pattern first (recover_hole_pattern)")
            feature["pattern"] = features[index]["pattern"]
        operand = None
        if tool == "Combine":
            source = params.get("source")
            if index is not None and source == features[index]["parameters"].get(
                "source"
            ):
                feature["operand"] = features[index]["operand"]
            else:
                if not source or source == doc.name:
                    raise ValueError("Select another CAD model")
                operand = self._require(source)
                other = solid.model(operand.mesh)
                if not other:
                    raise ValueError("The operand must be a CAD solid")
                feature["operand"] = solid.snapshot(other.shape)
        if index is None:
            features.append(feature)
        else:
            features[index] = feature
        mesh = self._run(
            solid.build,
            features,
            part.base if part else "",
            lambda: self._cancel.is_cancelled,
            part.marker if part and index is not None else None,
        )
        if not part:
            return self.add(mesh, name)
        if operand is not None:
            operand.view.visible = False
        self._replace(doc, mesh, label=tool, operation="cad_feature", params=feature)
        return doc

    def recognise_holes(self, tolerance=0.0, document=None) -> dict:
        """The drilled holes and patterns of a document, as the report of
        :func:`meshioplusplus.recognize_holes`; a mesh not yet fitted is
        segmented and fitted first. The document does not change."""
        from . import hole_patterns

        doc = self._require(document)
        _, report = self._run(hole_patterns.recognise, doc.mesh, tolerance)
        self.last_result = report
        return report

    def recover_hole_pattern(
        self, pattern=None, *, model=None, tolerance=0.0, document=None, name=None
    ):
        """Turn a drilled plate into a new CAD document whose hole pattern can
        be edited.

        The document's holes are recognised (:func:`meshioplusplus.recognize_holes`;
        a mesh not yet fitted is segmented and fitted first), ``fit_cad`` makes
        the solid, or the document's own CAD solid is taken, and one ``HoleGrid``
        or ``HoleCircle`` feature re-drills the chosen pattern: edit it with
        :meth:`cad_feature`. ``pattern`` is an index into the report's patterns,
        needed when there are several; ``model`` (``"grid"`` or ``"circle"``) is
        needed when both explain the holes. The pattern's faces are selected in
        the new document; the source document does not change.
        """
        from . import hole_patterns, solid

        doc = self._require(document)
        skin, report = self._run(hole_patterns.recognise, doc.mesh, tolerance)
        tool, params, data = hole_patterns.choose(report, pattern, model)
        solid.kernel()
        part = solid.model(doc.mesh)
        if part:
            base = solid.snapshot(part.shape)
        else:
            with tempfile.TemporaryDirectory() as folder:
                path = str(Path(folder) / "fitted.step")
                self._run(mio.fit_cad, skin, path)
                base = solid.model(self._run(solid.read, path)).base
        feature = dict(
            tool=tool,
            mode="Edit",
            parameters=solid.parameters(tool, params),
            pattern=data,
        )
        mesh = self._run(
            solid.build, [feature], base, lambda: self._cancel.is_cancelled
        )
        made = self.add(mesh, name or doc.name + "-pattern")
        faces = hole_patterns.pattern_faces(solid.model(mesh).shape, feature)
        self.select(faces=faces, document=made.name)
        return made

    def cad_history(self, index, action, document=None):
        """Suppress, restore, remove or move one feature and rebuild the solid."""
        from . import solid

        doc = self._require(document)
        part = solid.model(doc.mesh)
        if part is None:
            raise ValueError("Choose an editable CAD model")
        features = list(part.features)
        if action == "delete":
            features.pop(index)
        elif action == "toggle":
            feature = features[index]
            features[index] = dict(
                feature, suppressed=not feature.get("suppressed", False)
            )
        elif action in ("up", "down"):
            new = index + (-1 if action == "up" else 1)
            if not 0 <= new < len(features):
                raise ValueError("Cannot move beyond the feature list")
            features.insert(new, features.pop(index))
        else:
            raise ValueError("Unknown feature action")
        mesh = self._run(
            solid.build,
            features,
            part.base,
            lambda: self._cancel.is_cancelled,
            part.marker,
        )
        self._replace(doc, mesh, label=action + " feature")
        return doc

    def _cad_part(self, document=None):
        from . import solid

        doc = self._require(document)
        part = solid.model(doc.mesh)
        if part is None:
            raise ValueError("Choose an editable CAD model")
        return doc, part

    def cad_rollback(self, count: Optional[int] = None, document=None):
        """Build only the first ``count`` features (all of them for ``None``)."""
        from . import solid

        doc, part = self._cad_part(document)
        if count is not None and not 1 <= count <= len(part.features):
            raise ValueError("keep at least the first feature")
        mesh = self._run(
            solid.build,
            part.features,
            part.base,
            lambda: self._cancel.is_cancelled,
            count,
        )
        self._replace(doc, mesh, label="history marker")
        return doc

    def cad_graph(self, document=None) -> list:
        """Each feature with its parents, children and faces."""
        from . import solid

        return solid.graph(self._cad_part(document)[1])

    def cad_highlight(self, index: int, document=None) -> list:
        """Select the faces the feature's surfaces make up."""
        doc, _ = self._cad_part(document)
        faces = self.cad_graph(doc.name)[index]["faces"]
        self.select(faces=faces, document=doc.name)
        return faces

    def cad_dependents(self, index: int, document=None) -> list:
        """What deleting a feature would take with it."""
        from . import solid

        part = self._cad_part(document)[1]
        return [
            dict(index=i, tool=part.features[i]["tool"])
            for i in solid.dependents(part, index)
        ]

    def cad_delete(self, index: int, cascade: bool = False, document=None):
        """Delete a feature; dependents go too only when ``cascade`` is set."""
        from . import solid

        doc, part = self._cad_part(document)
        deps = solid.dependents(part, index)
        if deps and not cascade:
            listed = ", ".join(f"{i + 1} {part.features[i]['tool']}" for i in deps)
            raise ValueError(f"feature {index + 1} supports {listed}")
        drop = {index, *deps}
        features = [f for i, f in enumerate(part.features) if i not in drop]
        for f in features:
            if f["tool"] == "PathPattern":
                old = int(f["parameters"]["source"])
                f["parameters"] = dict(
                    f["parameters"], source=old - sum(d < old for d in drop)
                )
        mesh = self._run(
            solid.build, features, part.base, lambda: self._cancel.is_cancelled
        )
        self._replace(doc, mesh, label="delete feature")
        return doc

    def cad_reorder_preview(self, index: int, new_index: int, document=None) -> dict:
        from . import solid

        ok, why = solid.can_move(self._cad_part(document)[1], index, new_index)
        return dict(ok=ok, reason=why)

    def cad_move(self, index: int, new_index: int, document=None):
        """Move a feature, refusing an order that reads a later one."""
        from . import solid

        doc, part = self._cad_part(document)
        ok, why = solid.can_move(part, index, new_index)
        if not ok:
            raise ValueError(why)
        features = list(part.features)
        features.insert(new_index, features.pop(index))
        mesh = self._run(
            solid.build,
            features,
            part.base,
            lambda: self._cancel.is_cancelled,
            part.marker,
        )
        self._replace(doc, mesh, label="move feature")
        return doc

    def cad_reference_candidates(self, index: int, document=None) -> list:
        """Replacement faces or edges for a feature's references, nearest the
        place each one was last found."""
        from . import solid

        part = self._cad_part(document)[1]
        anchors = part.anchors[index] if index < len(part.anchors) else {}
        if not anchors:
            return []
        upto = solid.build(part.features[:index], part.base)._solid_model.shape
        return [
            dict(kind=kind, lost=k, candidates=solid.candidates(upto, anchor, kind)[:5])
            for (kind, k), anchor in anchors.items()
        ]

    def cad_inventory(self, target: float, keep=None, document=None) -> list:
        """Small holes, short edges, slivers, channels, walls and blends
        relative to the target size (:func:`~.simplification.inventory`)."""
        from . import simplification

        return simplification.inventory(self._cad_part(document)[1].shape, target, keep)

    def cad_metrics(self, document=None) -> dict:
        from . import simplification

        return simplification.metrics(self._cad_part(document)[1].shape)

    def cad_simplify_preview(self, faces, document=None) -> dict:
        """What removing the faces would change, without changing anything."""
        from . import simplification

        shape = self._cad_part(document)[1].shape
        after = simplification.remove_faces(shape, list(faces))
        return simplification.compare(
            simplification.metrics(shape), simplification.metrics(after)
        )

    def cad_simplify(
        self,
        faces,
        *,
        keep=None,
        max_volume_change: float = 0.05,
        max_area_change: float = 0.25,
        exception: str = "",
        document=None,
    ) -> dict:
        """Remove approved faces as one undoable, suppressible feature.

        Kept faces are refused; a change past the tolerances is refused unless
        ``exception`` says why it is accepted. The recipe stores the keep rules,
        tolerances and exception.
        """
        doc, part = self._cad_part(document)
        faces = sorted({int(f) for f in faces})
        kept = {int(f): kind for kind, ids in (keep or {}).items() for f in ids}
        refused = [f"{f} ({kept[f]})" for f in faces if f in kept]
        if refused:
            raise ValueError(f"protected faces: {', '.join(refused)}")
        report = self.cad_simplify_preview(faces, doc.name)
        over = (
            abs(report["volume"]) > max_volume_change
            or abs(report["area"]) > max_area_change
        )
        if over and not exception:
            raise ValueError(
                f"volume {report['volume']:+.3%} or area {report['area']:+.3%} "
                "is past the tolerance; give an exception to accept it"
            )
        recipe = json.dumps(
            dict(
                keep={k: sorted(map(int, v)) for k, v in (keep or {}).items()},
                max_volume_change=max_volume_change,
                max_area_change=max_area_change,
                exception=exception,
            ),
            sort_keys=True,
        )
        self.cad_feature(
            "Defeature",
            document=doc.name,
            faces=",".join(map(str, faces)),
            recipe=recipe,
        )
        return report

    def cad_midsurface(
        self, max_thickness: float, tolerance: float = 0.05, document=None
    ):
        """A new document with the midsurfaces of the thin walls."""
        from . import simplification

        doc, part = self._cad_part(document)
        mesh = self._run(
            simplification.midsurface, part.shape, max_thickness, tolerance
        )
        return self.add(mesh, self._unique(doc.name + "-midsurface"))

    def cad_extrude_preview(self, document=None, **params) -> dict:
        """Which way and how far an Extrude would go, without applying it."""
        from . import solid

        return solid.extrude_preview(self._cad_part(document)[1].shape, params)

    def cad_surface(self, document=None):
        """Detach the triangulated boundary for mesh operations."""
        doc = self._require(document)
        if not hasattr(doc.mesh, "_solid_model"):
            raise ValueError("Choose an editable CAD model")
        mesh = mio.Mesh(
            doc.mesh.points.copy(),
            [(b.type, b.data.copy()) for b in doc.mesh.cells],
            cell_data={"cad:face": [doc.mesh.cell_data["cad:face"][0].copy()]},
        )
        return self._take(doc, mesh, doc.name + "-surface")

    def mesh_surface(
        self,
        target_size: float,
        face_size: Optional[float] = None,
        edge_size: Optional[float] = None,
        document: Optional[str] = None,
        as_new: Optional[str] = "surface",
        **kwargs,
    ):
        """Triangulate a CAD document with :func:`meshioplusplus.mesh_cad_surface`;
        ``face_size``/``edge_size`` apply to the selected faces and edges."""
        doc = self._require(document)
        if face_size is not None:
            kwargs["face_sizes"] = {
                f: face_size for f in sorted(doc.selection["faces"])
            }
        if edge_size is not None:
            kwargs["edge_sizes"] = {
                e: edge_size for e in sorted(doc.selection["edges"])
            }
        result = self._run(mio.mesh_cad_surface, doc.mesh, target_size, **kwargs)
        return self._take(doc, result, as_new)

    def mesh_volume(
        self, document: Optional[str] = None, as_new: Optional[str] = "volume", **kwargs
    ):
        """Fill a closed surface with tetrahedra (:func:`meshioplusplus.tetrahedralize`)."""
        doc = self._require(document)
        return self._take(
            doc, self._run(mio.tetrahedralize, doc.mesh, **kwargs), as_new
        )

    def boundary_layer(
        self,
        first_height: float,
        faces=None,
        document: Optional[str] = None,
        as_new: Optional[str] = "layers",
        **kwargs,
    ):
        """Grow layers (:func:`meshioplusplus.boundary_layer`) from the given
        B-rep faces, the selected ones, or the whole surface when none is."""
        from .cad import faces_submesh

        doc = self._require(document)
        faces = sorted(doc.selection["faces"]) if faces is None else list(faces)
        surface = faces_submesh(doc.mesh, faces) if faces else doc.mesh
        result = self._run(mio.boundary_layer, surface, first_height, **kwargs)
        return self._take(doc, result, as_new)

    # -- transient data and probes ---------------------------------------------
    def open_series(self, source, name: Optional[str] = None, **kwargs) -> Document:
        """Open a transient dataset (a glob, a file list or a multi-step file)
        as one document stepping through :class:`meshioplusplus.TimeSeries`."""
        series = mio.TimeSeries(source, **kwargs)
        if len(series) == 0:
            raise ValueError(f"no step found in {source!r}")
        _, mesh = series[0]
        if name is None:
            first = source if isinstance(source, str) else list(source)[0]
            name = Path(str(first)).stem.replace("*", "").strip("_-.") or "series"
        doc = Document(self._unique(name), mesh, str(source))
        _default_edges(doc)
        doc.saved = mesh
        doc.series = series
        self.documents[doc.name] = doc
        self.active = doc.name
        self._emit("added", doc.name)
        return doc

    def set_step(self, step: int, document: Optional[str] = None) -> None:
        """Show another step of a series document (not undoable: it is a view)."""
        doc = self._require(document)
        if doc.series is None:
            raise RuntimeError(f"{doc.name!r} is not a series")
        n = len(doc.series)
        if not -n <= step < n:
            raise IndexError(f"step {step} outside 0..{n - 1}")
        was_saved = not doc.modified
        _, doc.mesh = doc.series[step]
        if was_saved:
            doc.saved = doc.mesh  # another step on disk is not an edit
        doc.step = step % n
        self._emit("changed", doc.name)

    def probe(
        self,
        start,
        end,
        n: int = 200,
        field: Optional[str] = None,
        document: Optional[str] = None,
    ):
        """Add a line probe to a document; returns ``(arc_length, values)``
        for its current mesh (see :func:`~.probe.probe_line`)."""
        from .probe import ProbeSpec, probe_line

        doc = self._require(document)
        spec = ProbeSpec(
            tuple(map(float, start)), tuple(map(float, end)), int(n), field
        )
        result = probe_line(
            doc.mesh, spec.start, spec.end, spec.n, None if field is None else [field]
        )
        doc.probes.append(spec)
        self._emit("probe", doc.name)
        return result

    def probe_nodes(
        self,
        start_id: int,
        end_id: int,
        n: int = 200,
        field: Optional[str] = None,
        document: Optional[str] = None,
    ):
        """Snap a fixed line to two displayed node IDs on the current mesh."""
        from . import results_display as rd

        doc = self._require(document)
        start, end = [
            rd.entity_location(doc.mesh, "node", rd.index_of_id(doc.mesh, "node", node))
            for node in (start_id, end_id)
        ]
        if np.array_equal(start, end):
            raise ValueError("Choose two nodes at different locations")
        return self.probe(start, end, n, field, doc.name)

    def update_probe(
        self,
        index: int,
        *,
        reverse: bool = False,
        n: Optional[int] = None,
        document: Optional[str] = None,
    ):
        """Reverse a live profile or change its interval count."""
        doc = self._require(document)
        spec = doc.probes[index]
        if n is not None:
            if int(n) < 1:
                raise ValueError("n must be at least 1")
            spec.n = int(n)
        if reverse:
            spec.start, spec.end = spec.end, spec.start
        self._emit("probe", doc.name)

    def remove_probe(self, index: int, document: Optional[str] = None):
        """Remove one live line without disturbing pins and histories."""
        doc = self._require(document)
        del doc.probes[index]
        self._emit("probe", doc.name)

    def pin_profiles(self, document: Optional[str] = None) -> None:
        """Keep a fixed copy of all active line profiles without retaining the mesh."""
        from .probe import sample_curves

        doc = self._require(document)
        if not doc.probes:
            raise ValueError("Add a line probe before pinning a frame")
        label = (
            f"Step {doc.step + 1} · t={doc.time:g}"
            if doc.time is not None
            else "Static"
        )
        curves = []
        for number, spec in enumerate(doc.probes, 1):
            for name, arc, values in sample_curves(doc.mesh, spec, number):
                curves.append(
                    dict(
                        label=name,
                        x=arc.tolist(),
                        y=[float(y) if np.isfinite(y) else None for y in values],
                    )
                )
        doc.pinned_profiles.append(dict(label=label, step=doc.step, curves=curves))
        self.profiles_modified = True
        self._emit("probe", doc.name)

    def unpin_profiles(self, index: int, document: Optional[str] = None) -> None:
        """Remove one fixed profile group, preserving live probes and histories."""
        doc = self._require(document)
        del doc.pinned_profiles[index]
        self.profiles_modified = True
        self._emit("probe", doc.name)

    def clear_probes(self, document: Optional[str] = None) -> None:
        doc = self._require(document)
        if doc.pinned_profiles or any(c.get("observed") for c in doc.histories):
            self.profiles_modified = True
            doc.pinned_profiles.clear()
        doc.probes.clear()
        doc.histories.clear()
        self._emit("probe", doc.name)

    def envelope(
        self,
        field,
        *,
        component=None,
        documents=None,
        document=None,
        show="maximum",
        limit=None,
        transfer=None,
        restart=None,
    ):
        """Reduce a series or an ordered list of open cases into a new document."""
        from . import results_display as rd
        from .envelope import EXTREMES, reduce_frames, restart_order

        if documents is not None:
            documents = list(documents)
            if document is None and documents:
                document = documents[0]
        reference = self._require(document)
        if show not in EXTREMES or not field.startswith(("point:", "cell:")):
            raise ValueError("Choose a numeric field and an envelope extreme")
        series = documents is None
        if series:
            if reference.series is None:
                raise ValueError("Open a time series or select two cases")
            total = len(reference.series)
            cases = [reference]
        else:
            cases = [self._require(name) for name in documents]
            total = len(cases)
            if len(set(documents)) != total:
                raise ValueError("Select distinct cases")
        if transfer and transfer != (
            "barycentric" if field.startswith("point:") else "conservative"
        ):
            raise ValueError(
                "Use barycentric transfer for nodes or conservative transfer for cells"
            )
        if restart is not None:
            order = restart_order(cases, restart)
            total = len(order)
        if total < 2:
            raise ValueError("An envelope needs at least two sources")

        def frames():
            for i in range(total):
                if self._cancel.is_cancelled:
                    raise mio.CancelledError("Envelope cancelled")
                if restart is not None:
                    time, case, step = order[i]
                    actual, mesh = case.series[step]
                    if float(actual) != time:
                        raise ValueError("The source time changed")
                    yield dict(
                        name=case.name, id=case.doc_id, time=time, step=step
                    ), mesh
                    continue
                case = reference if series else cases[i]
                source = {"name": case.name, "id": case.doc_id}
                if series:
                    time, mesh = case.series[i]
                    source.update(step=i, time=float(time))
                else:
                    mesh = case.mesh
                    if case.series is not None:
                        source.update(step=case.step, time=float(case.time))
                yield source, mesh

        values, sources = self._run(
            reduce_frames,
            reference.mesh,
            frames(),
            field,
            component,
            limit,
            series or restart is not None,
            lambda i, name: self._on_progress(
                i / total, f"Envelope {i}/{total} · {name}"
            ),
            lambda: self._cancel.is_cancelled,
            transfer,
        )
        mesh = _bare_copy(reference.mesh, rd)
        assoc, bare = field.split(":", 1)
        prefix = bare + ("_" + component if component else "") + "_"
        for key, array in values.items():
            _put(mesh, assoc, prefix + key, array)
        result = self.add(mesh, f"{reference.name}-envelope")
        result.envelope_info = dict(
            field=field,
            component=component,
            prefix=prefix,
            sources=sources,
            limit=limit,
            transfer=transfer,
            restart=restart,
        )
        for case in cases:
            case.view.visible = False
        self.set_view(color_by=f"{assoc}:{prefix}{show}", show_edges=False)
        return result

    def governing_source(
        self, entity_id, extreme="maximum", document=None, *, open_source=False
    ):
        """Look up a governing case and optionally focus the original result."""
        from . import results_display as rd
        from .envelope import EXTREMES, recorded_values, source_mesh

        doc = self._require(document)
        info = doc.envelope_info
        if not info or extreme not in EXTREMES:
            raise ValueError("Select an envelope and an extreme")
        field = info["field"]
        entity = "node" if field.startswith("point:") else "cell"
        idx = rd.index_of_id(doc.mesh, entity, entity_id)
        key = field.split(":", 1)[0] + ":" + info["prefix"] + extreme
        number = int(rd.field_values(doc.mesh, key + "_source")[1][idx])
        if not 1 <= number <= len(info["sources"]):
            raise ValueError("No governing source for this entity")
        source = info["sources"][number - 1]
        value = float(rd.field_values(doc.mesh, key)[1][idx])
        if open_source:
            case, mesh = source_mesh(self, source)
            current = recorded_values(
                doc.mesh, mesh, field, info["component"], source.get("transfer")
            )[idx]
            if current != value:
                raise ValueError("The source value changed. Rebuild the envelope.")
            if "step" in source:
                self.set_step(source["step"], document=case.name)
            self.activate(case.name)
            self.show_layers(isolate=True)
            self.set_view(
                color_by=field, component=info["component"], field_filter=None
            )
            if not source.get("transfer"):
                self.find(entity, entity_id)
        return dict(source, number=number, value=value)

    def envelope_trace(self, entity_id, document=None):
        """Re-read one reference entity on the saved clock, preserving unmapped gaps."""
        from . import results_display as rd
        from .envelope import recorded_values, source_mesh

        doc = self._require(document)
        info = doc.envelope_info
        if not info or not all("time" in src for src in info["sources"]):
            raise ValueError("Select an envelope with timed sources")
        field = info["field"]
        entity = "node" if field.startswith("point:") else "cell"
        idx = rd.index_of_id(doc.mesh, entity, entity_id)
        trace = dict(
            document=doc.name,
            field=field,
            component=info["component"],
            entity=entity,
            id=entity_id,
            label=f"{doc.name} · {entity} {entity_id} · {rd.display_array_name(field, info['component'])}",
            times=[],
            values=[],
            segments=[],
        )

        def collect():
            sources = info["sources"]
            for i, source in enumerate(sources):
                if self._cancel.is_cancelled:
                    raise mio.CancelledError("Trace cancelled")
                self._on_progress(i / len(sources), source["name"])
                _, mesh = source_mesh(self, source)
                value = recorded_values(
                    doc.mesh, mesh, field, info["component"], source.get("transfer")
                )[idx]
                trace["values"].append(float(value))
                trace["times"].append(source["time"])
                trace["segments"].append(source["name"])

        self._run(collect)
        doc.histories[:] = [
            c for c in doc.histories if c.get("label") != trace["label"]
        ]
        doc.histories.append(trace)
        self.profiles_modified = True
        self._emit("probe", doc.name)
        return trace

    def time_history(
        self,
        entity: str,
        entity_id: int,
        field: str,
        component: Optional[str] = None,
        document: Optional[str] = None,
    ) -> dict:
        """The value of ``field`` (its ``component``) at node or cell
        ``entity_id`` over every step of a series document: reads each step,
        with progress and :meth:`cancel`. Adds the curve to the plot dock and
        returns ``{"label", "times", "values", ...}``."""
        return self.time_histories(entity, [entity_id], field, component, document)[0]

    def time_histories(
        self,
        entity: str,
        entity_ids,
        field: str,
        component: Optional[str] = None,
        document: Optional[str] = None,
        *,
        statistics=(),
        group: str = "",
    ) -> list[dict]:
        """Read the series once for individual IDs or fixed-group statistics.

        Pass a sequence of min, mean, max or sum to aggregate the chosen
        scalar column. With statistics, None selects all current IDs.
        """
        from . import results_display as rd

        doc = self._require(document)
        if doc.series is None:
            raise RuntimeError(f"{doc.name!r} is not a series")
        if entity not in ("node", "cell"):
            raise ValueError("entity must be 'node' or 'cell'")
        want = "point" if entity == "node" else "cell"
        if not field.startswith(want + ":"):
            raise ValueError(f"a {entity} history needs a {want}:<name> field")
        n = len(doc.series)
        statistics = tuple(dict.fromkeys(statistics))
        if set(statistics) - {"min", "mean", "max", "sum"}:
            raise ValueError("Choose min, mean, max or sum")
        if entity_ids is None:
            if not statistics:
                raise ValueError("Select IDs for individual histories")
            ids = rd.entity_ids(doc.mesh, entity)
            if rd.id_source(doc.mesh, entity) is not None:
                ids = ids[np.sort(np.unique(ids, return_index=True)[1])]
        else:
            ids = list(dict.fromkeys(map(int, entity_ids)))
        if not len(ids):
            raise ValueError("Select at least one node or cell")
        title = rd.display_array_name(field, component)
        curves = []
        if statistics:
            selection = group or f"{len(ids)} {entity}s"
            for operation in statistics:
                curves.append(
                    dict(
                        document=doc.name,
                        entity=entity,
                        field=field,
                        component=component,
                        label=f"{selection} · {operation}: {title}",
                        statistic=operation,
                        size=len(ids),
                        counts=[],
                        source_ids=[],
                        times=[],
                        values=[],
                    )
                )
        else:
            for item in ids:
                curves.append(
                    dict(
                        document=doc.name,
                        entity=entity,
                        id=item,
                        field=field,
                        component=component,
                        label=f"{entity} {item}: {title}",
                        times=[],
                        values=[],
                    )
                )
        ids = np.asarray(ids, dtype=np.int64)
        self._cancel.reset()
        try:
            for i in range(n):
                if self._cancel.is_cancelled:
                    raise mio.CancelledError("time history cancelled")
                self._on_progress(i / n, "time history")
                time, mesh = doc.series[i]
                indices = rd.indices_of_ids(mesh, entity, ids)
                _, vals = rd.field_values(mesh, field, component)
                samples = vals[indices]
                if statistics:
                    summary = rd.sample_summary(samples, ids) or {}
                    count = int(np.isfinite(samples).sum())
                    for curve in curves:
                        op = curve["statistic"]
                        curve["counts"].append(count)
                        curve["source_ids"].append(summary.get(op + "_id"))
                        curve["times"].append(float(time))
                        curve["values"].append(summary.get(op, float("nan")))
                else:
                    for curve, value in zip(curves, samples):
                        curve["times"].append(float(time))
                        curve["values"].append(float(value))
                if self._cancel.is_cancelled:
                    raise mio.CancelledError("time history cancelled")
        finally:
            self.progress = (1.0, "")
            self._emit("progress", None)
        doc.histories.extend(curves)
        self._emit("probe", doc.name)
        return curves

    def import_history(
        self, path, time_column, value_columns, document=None, **options
    ):
        """Overlay measured data from a delimited file on the active document."""
        from .observations import import_curves

        doc = self._require(document)
        curves = import_curves(path, time_column, value_columns, **options)
        doc.histories.extend(curves)
        self.profiles_modified = True
        self._emit("probe", doc.name)
        return curves

    def history_events(
        self,
        limit,
        indices=None,
        document: Optional[str] = None,
        rule: str = "any",
        window=None,
        within=None,
        path=None,
    ) -> dict:
        """Find limit episodes in the document's plotted histories.

        ``limit`` is an :class:`events.Limit` or its dict. ``indices`` picks
        histories (default: all simulated ones, never measured curves). Returns
        ``{"episodes", "gaps", "occurrences", "rows"}``; ``path`` also writes
        the occurrence table as CSV."""
        from . import events

        doc = self._require(document)
        if isinstance(limit, dict):
            limit = events.Limit.from_dict(limit)
        chosen = (
            [i for i, c in enumerate(doc.histories) if not c.get("observed")]
            if indices is None
            else list(indices)
        )
        if not chosen:
            raise ValueError("Plot at least one history first")
        episodes, gaps, sources = {}, {}, {}
        for i in chosen:
            curve = doc.histories[i]
            name = curve.get("label", f"history {i}")
            label = name
            suffix = 2
            while name in sources:
                name = f"{label} ({suffix})"
                suffix += 1
            sources[name] = i
            eps, g = events.detect_episodes(
                curve["times"], curve["values"], limit, name
            )
            episodes[name] = eps
            if g:
                gaps[name] = g
        occurrences = events.combine(episodes, rule, window, within)
        rows = events.occurrence_table(occurrences, limit, gaps)
        if path is not None:
            events.write_occurrences(path, occurrences, limit, gaps)
        return dict(
            episodes=episodes,
            gaps=gaps,
            occurrences=occurrences,
            rows=rows,
            sources=sources,
        )

    def remove_history(self, index: int, document: Optional[str] = None) -> None:
        """Remove one history, leaving line probes and pinned profiles intact."""
        doc = self._require(document)
        if doc.histories[index].get("observed"):
            self.profiles_modified = True
        del doc.histories[index]
        self._emit("probe", doc.name)

    def export_plot_csv(self, path: str, document: Optional[str] = None) -> int:
        """Write the plot dock's curves of a document (line probes on its
        current mesh, pinned profiles and time histories) as CSV rows ``plot,label,x,y``; returns
        the number of rows."""
        import csv

        from .probe import sample_curves

        doc = self._require(document)
        rows = []
        for number, spec in enumerate(doc.probes, 1):
            for label, arc, values in sample_curves(doc.mesh, spec, number):
                rows.extend(
                    ("probe", label, float(x), float(y)) for x, y in zip(arc, values)
                )
        for group in doc.pinned_profiles:
            for curve in group["curves"]:
                label = f"{group['label']} · {curve['label']}"
                rows.extend(
                    ("pinned", label, x, y) for x, y in zip(curve["x"], curve["y"])
                )
        for curve in doc.histories:
            for x, y in zip(curve["times"], curve["values"]):
                rows.append(
                    (
                        "observed" if curve.get("observed") else "history",
                        curve["label"],
                        x,
                        y,
                    )
                )
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(("plot", "label", "x", "y"))
            writer.writerows(rows)
        return len(rows)

    def results_table(
        self,
        field: Optional[str] = None,
        component: Optional[str] = None,
        group: str = "region",
        path: Optional[str] = None,
        document: Optional[str] = None,
    ) -> list:
        """Statistics of a field per part: one row per region, block, cell
        type or material (``group``) and one for the whole model, each with
        count, min and max (with node or cell ID), mean and sum. Defaults to
        the coloured field and component; ``path`` also writes the rows as
        CSV."""
        from . import results_display as rd

        doc = self._require(document)
        if field is None:
            field = doc.view.color_by
            component = doc.view.component if component is None else component
        if not field or rd.is_part(field):
            raise ValueError("name a field (or colour by one) to tabulate")
        if group not in rd.PART_MODES:
            raise ValueError(f"group must be one of {rd.PART_MODES}")
        codes, names = rd.part_values(doc.mesh, group, self._sections())
        rows = rd.group_stats(doc.mesh, field, component, codes, names)
        if path is not None:
            rd.write_rows_csv(path, rows)
        return rows

    def compare(
        self,
        a: str,
        b: str,
        field: str,
        component: Optional[str] = None,
        mode: str = "difference",
        step_a: Optional[int] = None,
        step_b: Optional[int] = None,
        name: Optional[str] = None,
    ) -> dict:
        """Compare ``field`` of document ``a`` against reference ``b``, or
        two steps of one series (``step_a``/``step_b``), as a new document
        on ``b``'s mesh: ``<field>_diff`` (A − B) and ``<field>_rel`` (|A −
        B| / |B|), coloured by the first (``mode="difference"``, diverging
        symmetric range for a scalar) or the second (``"relative"``). Aligns
        by ID when the meshes match, else interpolates A onto B (a node
        field). Returns max |A − B| with its ID and location, the RMS, the
        largest relative difference and the new document's name."""
        from . import results_display as rd
        from .reports import compare_results

        if mode not in ("difference", "relative"):
            raise ValueError("mode must be 'difference' or 'relative'")
        if rd.is_part(field) or ":" not in field:
            raise ValueError("compare a point:<name> or cell:<name> field")
        mesh_a, label_a = self._compare_mesh(a, step_a)
        mesh_b, label_b = self._compare_mesh(b, step_b)
        assoc, bare = field.split(":", 1)
        from .field_units import log_conversion, specification

        source = specification(self._require(a), field, mesh_a)
        target = specification(self._require(b), field, mesh_b)
        result = compare_results(
            mesh_b, mesh_a, field, component=component, source=source, target=target
        )
        log_conversion(self, field, source, target)
        if component is not None:
            bare = f"{bare}_{component}"
        out = _bare_copy(mesh_b, rd)
        diff = np.asarray(result.signed_diff, dtype=float)
        _put(out, assoc, f"{bare}_diff", diff)
        _put(out, assoc, f"{bare}_rel", np.asarray(result.relative_diff, float))
        title = f"{label_a} - {label_b}"
        doc = self.add(
            out, name or (title if mode == "difference" else f"{title} (relative)")
        )
        unit = target["unit"]
        if target["quantity"] == "temperature":
            unit = "delta_" + unit
        if unit:
            doc.field_units[f"{assoc}:{bare}_diff"] = {
                "unit": unit,
                "basis": target["basis"],
            }
        doc.field_units[f"{assoc}:{bare}_rel"] = {"unit": "1"}
        entity = "node" if assoc == "point" else "cell"
        mag = np.abs(diff) if diff.ndim == 1 else np.linalg.norm(diff, axis=1)
        finite = np.isfinite(mag)
        index = int(np.nanargmax(np.where(finite, mag, np.nan))) if finite.any() else 0
        view = doc.view
        if mode == "difference":
            view.color_by = f"{assoc}:{bare}_diff"
            if diff.ndim == 1 and np.isfinite(result.max_abs_diff):
                bound = result.max_abs_diff or 1.0
                view.range = (-bound, bound)
                view.cmap = "coolwarm"
        else:
            view.color_by = f"{assoc}:{bare}_rel"
        _revalidate_view(doc)
        self._emit("view", doc.name)
        summary = {
            "document": doc.name,
            "a": label_a,
            "b": label_b,
            "document_a": self._require(a).name,
            "document_b": self._require(b).name,
            "field": field,
            "component": component,
            "alignment": result.alignment,
            "max_abs_diff": result.max_abs_diff,
            "rms_diff": result.rms_diff,
            "max_rel_diff": result.max_rel_diff,
            "coverage": result.coverage_fraction,
            "entity": entity,
            "max_id": int(rd.entity_ids(out, entity)[index]),
            "max_location": tuple(
                float(v) for v in rd.entity_location(out, entity, index)
            ),
        }
        self.last_result = summary
        self._emit("result", doc.name)
        return summary

    def _compare_mesh(self, name: str, step: Optional[int]):
        doc = self._require(name)
        if step is None:
            return doc.mesh, doc.name
        if doc.series is None:
            raise RuntimeError(f"{doc.name!r} is not a series")
        _, mesh = doc.series[step]
        return mesh, f"{doc.name}@{step % len(doc.series)}"

    # -- pipeline export ----------------------------------------------------------
    def export_pipeline(self, path: str, input_path=None, output_path=None) -> dict:
        """Write the log as a settings pipeline (``meshioplusplus.run_pipeline``);
        raises ``ValueError`` naming the first line a pipeline cannot replay."""
        from .operations import write_pipeline

        return write_pipeline(path, self.log, input_path, output_path)

    # -- macros -----------------------------------------------------------------
    def run_macro(self, path_or_name: str) -> None:
        """Run a macro file (or a name from :func:`find_macros`) in the namespace."""
        path = Path(path_or_name)
        if not path.is_file():
            macros = find_macros()
            if path_or_name not in macros:
                raise FileNotFoundError(
                    f"no macro file or named macro {path_or_name!r}"
                )
            path = macros[path_or_name]
        if path.suffix.lower() == ".json":
            self.last_result = _run_pipeline_file(path)
            self._emit("result", self.active)
        else:
            self.execute(path.read_text(encoding="utf-8"), record=False)

    def cli(self, argv: list) -> int:
        """Run a ``meshioplusplus`` CLI verb (``session.cli(["info", "a.vtu"])``);
        returns its exit status. Works on files, not on open documents."""
        from meshioplusplus._cli._main import main

        try:
            status = main([str(a) for a in argv])
        except SystemExit as exc:
            status = (
                exc.code
                if isinstance(exc.code, int)
                else (0 if exc.code is None else 1)
            )
        return int(status or 0)

    def save_macro(self, path: str) -> None:
        """Write the command log as a macro that replays this session."""
        if Path(path).suffix.lower() == ".json":
            self.export_pipeline(path)
            return
        body = "\n".join(self.log)
        Path(path).write_text(
            _MACRO_HEADER + "\n" + body + ("\n" if body else ""), encoding="utf-8"
        )

    # -- 18.1.1 portable projects & recovery ----------------------------------
    def save_project(self, path: str, **kwargs) -> dict:
        """Save the current study as a versioned project directory or ``.zip``."""
        from .project import save_project

        manifest = save_project(self, path, **kwargs)
        if not kwargs.get("autosave"):
            self.profiles_modified = False
            self.scenes_modified = False
            for doc in self.documents.values():
                doc.saved = doc.mesh
        return manifest

    def autosave_project(self, path: str, **kwargs) -> dict:
        """Write an atomic recovery autosave beside the project manifest."""
        from .project import save_project

        return save_project(self, path, autosave=True, **kwargs)

    def open_project(self, path: str, **kwargs):
        """Load a study without executing embedded scripts; returns inspection."""
        from .project import load_project, record_recent_project

        inspection = load_project(self, path, **kwargs)
        for doc in self.documents.values():
            doc.saved = doc.mesh
        self.profiles_modified = False
        self.scenes_modified = False
        record_recent_project(path, title=inspection.title)
        return inspection

    def distribute_load(
        self,
        region: str,
        resultant,
        profile: str = "uniform",
        name: str = "distributed_load",
        document: Optional[str] = None,
    ) -> dict:
        """Spread a resultant force over the line cells of a region as nodal
        loads in the point field ``name`` (one undoable edit; 3 values per
        point, zero off the region).

        The profile is ``uniform``, ``linear`` or ``parabolic`` along the
        line (see :func:`load_functions.distribute_resultant`). Returns the
        ``nodes`` loaded, the recovered ``total`` and the ``error`` against
        the resultant. Raises ``ValueError`` if the region has no line cells."""
        import copy

        from .layers import _region_cell_indices
        from .load_functions import distribute_over_faces, distribute_resultant

        doc = self._require(document)
        mesh = doc.mesh
        wanted = {int(c) for c in _region_cell_indices(mesh, region)}
        segments, faces, offset = [], [], 0
        for block in mesh.cells:
            for k, row in enumerate(np.asarray(block.data)):
                if offset + k not in wanted:
                    continue
                if block.type == "line":
                    segments.append([int(row[0]), int(row[1])])
                elif block.type in ("triangle", "quad"):
                    faces.append([int(i) for i in row])
            offset += len(block.data)
        if segments:
            nodes, loads, total = distribute_resultant(
                mesh.points, segments, resultant, profile
            )
        elif faces:
            nodes, loads, total = distribute_over_faces(
                mesh.points, faces, resultant, profile
            )
        else:
            raise ValueError(f"region {region!r} has no line or surface cells")
        field = np.zeros((len(mesh.points), 3))
        field[nodes] = loads
        out = copy.deepcopy(mesh)
        out.point_data[name] = field
        self._replace(doc, out, label="distribute load")
        error = float(np.linalg.norm(total - np.asarray(resultant, float)))
        return dict(nodes=len(nodes), total=total.tolist(), error=error)

    def reverse_shell_patch(
        self, seed_cell: int, preview: bool = False, document: Optional[str] = None
    ) -> dict:
        """Reverse the normals of the connected patch of triangles and
        quadrilaterals around ``seed_cell`` (a global, block-major cell
        number) by flipping their winding, as one undoable edit.

        With ``preview=True`` nothing changes and the cells that would flip
        are returned. Returns ``cells`` (global numbers) and ``count``.
        Raises ``ValueError`` if the seed is not a surface cell."""
        import copy

        from .beam_sections import reverse_patch

        doc = self._require(document)
        mesh = doc.mesh
        faces, where, offset = [], [], 0
        for bi, block in enumerate(mesh.cells):
            if block.type in ("triangle", "quad"):
                for k, row in enumerate(np.asarray(block.data)):
                    faces.append([int(i) for i in row])
                    where.append((bi, k, offset + k))
            offset += len(block.data)
        glob = {g: n for n, (_, _, g) in enumerate(where)}
        if int(seed_cell) not in glob:
            raise ValueError(f"cell {seed_cell} is not a triangle or quadrilateral")
        patch = reverse_patch(faces, glob[int(seed_cell)])
        cells = [where[n][2] for n in patch]
        if preview:
            return dict(cells=cells, count=len(cells))
        out = copy.deepcopy(mesh)
        for n in patch:
            bi, k, _ = where[n]
            row = np.asarray(out.cells[bi].data)[k]
            out.cells[bi].data[k] = row[::-1]
        self._replace(doc, out, label="reverse shell normals")
        return dict(cells=cells, count=len(cells))

    def load_solver_samples(
        self,
        path: str,
        quantity: str = "stresses",
        time: Optional[float] = None,
        element_ids=None,
        document: Optional[str] = None,
    ) -> dict:
        """Store a table of integration-point results from a CalculiX ``.dat``
        file, or from a plain ``.csv`` / ``.tsv`` / ``.txt`` table of
        ``element, point, components`` rows (any solver; see
        :func:`solver_samples.parse_sample_table`), as the cell field ``<quantity>@<time>`` of shape (cells, samples,
        components) in one undoable edit, so :meth:`integration_samples` can
        list it. ``time`` picks a table (the last one by default);
        ``element_ids`` gives the solver's element number per cell (default
        ``cell + 1``). Raises ``ValueError`` for a file with no such table or
        one that does not fit the mesh."""
        import copy
        from pathlib import Path

        from .solver_samples import (
            parse_calculix_dat,
            parse_sample_table,
            to_cell_field,
        )

        doc = self._require(document)
        text = Path(path).read_text(errors="replace")
        if Path(path).suffix.lower() in (".csv", ".tsv", ".txt"):
            parsed = parse_sample_table(text, quantity)
        else:
            parsed = parse_calculix_dat(text)
        tables = [t for t in parsed if t["name"] == quantity.lower()]
        if not tables:
            raise ValueError(f"the file has no {quantity!r} table")
        if time is None:
            table = tables[-1]
        else:
            near = [t for t in tables if abs(t["time"] - float(time)) < 1e-9]
            if not near:
                have = ", ".join(f"{t['time']:g}" for t in tables)
                raise ValueError(f"no {quantity} at time {time:g} (have {have})")
            table = near[0]
        sizes = [len(b.data) for b in doc.mesh.cells]
        full = to_cell_field(table, sum(sizes), element_ids)
        out = copy.deepcopy(doc.mesh)
        name = f"{quantity}@{table['time']:g}"
        out.cell_data[name] = list(np.split(full, np.cumsum(sizes)[:-1]))
        self._replace(doc, out, label="read solver integration-point results")
        return dict(
            field=name,
            time=table["time"],
            columns=list(table["columns"]),
            samples=int(full.shape[1]),
            cells=int(np.isfinite(full[:, 0, 0]).sum()),
        )

    def integration_samples(
        self, field: str, cell: int, document: Optional[str] = None
    ) -> dict:
        """The raw integration-point samples stored in cell data ``field`` for
        one cell (global, block-major number) with their recovered mean and
        spread; see :func:`stress_recovery.sample_report`. Raises ``KeyError``
        for a missing field and ``ValueError`` when the data has no sample
        axis."""
        from .stress_recovery import sample_report

        doc = self._require(document)
        if field not in doc.mesh.cell_data:
            raise KeyError(f"no cell field {field!r}")
        blocks = doc.mesh.cell_data[field]
        try:
            full = np.concatenate([np.asarray(b, float) for b in blocks])
        except ValueError:
            raise ValueError("the blocks differ in their number of samples") from None
        rep = sample_report(full, int(cell))
        rep["field"], rep["cell"] = field, int(cell)
        return rep

    # -- 21.4.2 named branches of checkpoints -----------------------------------
    def _branches(self):
        from .project_revisions import Revisions

        if getattr(self, "_revisions", None) is None:
            self._revisions = Revisions(self._branch_state())
            self._branch_meshes = {}
            self._branch_setups = {}
            self._store_branch_meshes()
            self._store_branch_setup(self._revisions.heads["main"])
        return self._revisions

    def _store_branch_setup(self, rid: str) -> None:
        """Keep the saved views and the case setup as they were at ``rid``,
        so one can be copied across branches later."""
        import copy

        self._branch_setups[rid] = dict(
            views=copy.deepcopy(self.view_presets),
            problem=copy.deepcopy(self.problem),
        )

    @staticmethod
    def _branch_digest(mesh) -> str:
        """Identity of a mesh for checkpoints: geometry plus every field and
        set, so two versions that differ only in data stay distinct."""
        import hashlib

        from .workflow import mesh_digest

        h = hashlib.sha256(mesh_digest(mesh).encode())
        for label, group in (
            ("p", mesh.point_data),
            ("c", mesh.cell_data),
            ("f", mesh.field_data),
            ("ps", mesh.point_sets),
            ("cs", mesh.cell_sets),
        ):
            for key in sorted(group or {}):
                h.update(f"{label}:{key}".encode())
                value = group[key]
                parts = value if isinstance(value, (list, tuple)) else [value]
                for part in parts:
                    h.update(np.ascontiguousarray(np.asarray(part)).tobytes())
        return h.hexdigest()[:16]

    def _branch_state(self) -> dict:
        return {
            n: self._branch_digest(d.mesh) for n, d in sorted(self.documents.items())
        }

    def _store_branch_meshes(self) -> None:
        # Meshes are replaced, never edited in place, so a checkpoint shares
        # them with the live documents instead of copying.
        for d in self.documents.values():
            self._branch_meshes.setdefault(self._branch_digest(d.mesh), d.mesh)

    def commit_checkpoint(self) -> str:
        """Record the documents as they are on the current branch."""
        rev = self._branches()
        self._store_branch_meshes()
        rid = rev.commit(self._branch_state())
        self._store_branch_setup(rid)
        return rid

    def fork_branch(self, name: str) -> str:
        """Start a branch from the current head; edits made afterwards can
        be checkpointed on it while the other branch is kept as it was."""
        return self._branches().branch(name.strip())

    def switch_branch(self, name: str) -> dict:
        """Bring the documents to the head of branch ``name`` as undoable
        edits. Documents the branch has but this session lacks are reported
        in ``missing``, never recreated. The saved views and the case setup
        are replaced by the branch's last checkpoint (that part is not
        covered by undo)."""
        rev = self._branches()
        self._store_branch_meshes()
        state = rev.switch(name)
        changed, missing = [], []
        for doc_name, digest in state.items():
            doc = self.documents.get(doc_name)
            mesh = self._branch_meshes.get(digest)
            if doc is None or mesh is None:
                missing.append(doc_name)
            elif self._branch_state().get(doc_name) != digest:
                self._replace(doc, mesh, label=f"switch to branch {name}")
                changed.append(doc_name)
        import copy

        setup = self._branch_setups.get(rev.heads[name])
        if setup is not None:  # the saved views and case setup follow the branch
            self.view_presets = copy.deepcopy(setup["views"])
            self.problem = copy.deepcopy(setup["problem"])
        return dict(branch=name, changed=changed, missing=missing)

    def _branch_mesh(self, branch: str, document: str):
        rev = self._branches()
        if branch not in rev.heads:
            raise KeyError(branch)
        digest = rev.nodes[rev.heads[branch]]["state"].get(document)
        mesh = self._branch_meshes.get(digest)
        if mesh is None:
            raise ValueError(f"branch {branch!r} has no document {document!r}")
        return mesh

    def compare_branches(self, a: str, b: str, document: Optional[str] = None) -> dict:
        """Compare one document at the heads of two branches by geometry,
        fields, sets, boundary assignments and solver run inputs; see
        :func:`project_revisions.compare_meshes` and
        :func:`project_revisions.compare_problems`."""
        from .project_revisions import compare_meshes, compare_problems

        name = document or self.active
        self._store_branch_meshes()
        diff = compare_meshes(self._branch_mesh(a, name), self._branch_mesh(b, name))
        rev = self._branches()
        setup_a = self._branch_setups.get(rev.heads[a]) or {}
        setup_b = self._branch_setups.get(rev.heads[b]) or {}
        diff.update(compare_problems(setup_a.get("problem"), setup_b.get("problem")))
        return diff

    def copy_field_from_branch(
        self,
        branch: str,
        field: str,
        document: Optional[str] = None,
        preview: bool = False,
    ) -> dict:
        """Copy a point or cell field from another branch's version of the
        document into the current one (one undoable edit), under the same
        name. The dependency preview names what the copy needs and refuses a
        field whose length does not fit this version's points or cells.
        Returns ``kind``, ``length`` and ``overwrites``."""
        import copy

        doc = self._require(document)
        src = self._branch_mesh(branch, doc.name)
        n_cells = sum(len(c.data) for c in doc.mesh.cells)
        if field in src.point_data:
            kind, values = "point", np.asarray(src.point_data[field])
            fits = len(values) == len(doc.mesh.points)
            existing = field in doc.mesh.point_data
        elif field in src.cell_data:
            kind = "cell"
            values = [np.asarray(v) for v in src.cell_data[field]]
            fits = [len(v) for v in values] == [len(c.data) for c in doc.mesh.cells]
            existing = field in doc.mesh.cell_data
        else:
            raise KeyError(f"branch {branch!r} has no field {field!r}")
        length = len(doc.mesh.points) if kind == "point" else n_cells
        info = dict(kind=kind, length=length, overwrites=bool(existing))
        if not fits:
            raise ValueError(
                f"{field!r} does not fit this version of {doc.name!r}: the mesh "
                "changed shape between the branches"
            )
        if preview:
            return info
        out = copy.deepcopy(doc.mesh)
        if kind == "point":
            out.point_data[field] = values.copy()
        else:
            out.cell_data[field] = [v.copy() for v in values]
        self._replace(doc, out, label=f"copy {field} from {branch}")
        return info

    def branches_to_dict(self):
        """The branch tree as plain data for a project manifest: heads, the
        parent and document digests of every checkpoint, and the views and
        case setup each kept. Meshes are not included, so a branch restored
        from it lists its documents as missing until they match again.
        ``None`` when no branch was ever made."""
        import copy

        rev = getattr(self, "_revisions", None)
        if rev is None or len(rev.nodes) <= 1 and len(rev.heads) <= 1:
            return None
        return dict(
            current=rev.current,
            heads=dict(rev.heads),
            order=list(rev.heads),  # JSON may sort the keys; the first is "main"
            nodes={
                rid: dict(
                    parent=n["parent"], branch=n["branch"], state=dict(n["state"])
                )
                for rid, n in rev.nodes.items()
            },
            setups={
                rid: dict(
                    views=copy.deepcopy(su["views"]),
                    problem=None if su["problem"] is None else su["problem"].to_dict(),
                )
                for rid, su in self._branch_setups.items()
            },
        )

    def restore_branches(self, data, meshes=None) -> None:
        """Rebuild the branch tree stored by :meth:`branches_to_dict`. The
        documents open now are matched to the checkpoints by digest, as are
        any ``meshes`` (``{digest: mesh}``, read back from the project's
        branch assets); a checkpoint with neither stays missing."""
        import copy

        from .problem import ProblemDefinition
        from .project_revisions import Revisions, fingerprint

        self._revisions = None
        if not data:
            return
        rev = Revisions(self._branch_state())
        rev.nodes = {
            rid: dict(
                parent=n["parent"],
                state=dict(n["state"]),
                branch=n["branch"],
                fp=fingerprint(n["state"]),
            )
            for rid, n in data["nodes"].items()
        }
        rev.heads = {b: data["heads"][b] for b in data.get("order", data["heads"])}
        rev.current = data["current"]
        self._revisions = rev
        self._branch_meshes = dict(meshes or {})
        self._store_branch_meshes()
        self._branch_setups = {
            rid: dict(
                views=copy.deepcopy(su["views"]),
                problem=(
                    None
                    if su["problem"] is None
                    else ProblemDefinition.from_dict(su["problem"])
                ),
            )
            for rid, su in data["setups"].items()
        }

    def _branch_setup(self, branch: str) -> dict:
        rev = self._branches()
        if branch not in rev.heads:
            raise KeyError(branch)
        return self._branch_setups[rev.heads[branch]]

    def copy_view_from_branch(
        self, branch: str, name: str, preview: bool = False
    ) -> dict:
        """Copy a saved view from another branch's last checkpoint into this
        one under the same name. Returns ``overwrites``; nothing changes with
        ``preview``. Raises ``KeyError`` for an unknown branch or view."""
        import copy

        views = self._branch_setup(branch)["views"]
        if name not in views:
            raise KeyError(f"branch {branch!r} has no view {name!r}")
        info = dict(overwrites=name in self.view_presets)
        if not preview:
            self.view_presets[name] = copy.deepcopy(views[name])
        return info

    def copy_material_from_branch(
        self, branch: str, name: str, preview: bool = False, assignments: bool = False
    ) -> dict:
        """Copy a case material from another branch's last checkpoint.

        The preview names what the copy does not bring: the ``used_by`` regions
        that used it there (assignments stay as they are here) and
        ``unused_here`` when nothing in this case's sections names it. Returns
        ``overwrites``, ``used_by`` and ``unused_here``; raises ``ValueError``
        when this study has no case setup and ``KeyError`` for an unknown
        branch or material.

        With ``assignments`` the sections that used the material there are
        copied too, each to a region of the same name in an open document and
        with a fresh property id; ``assigned`` lists the regions that gain a
        section, ``skipped`` those with no such region here and ``kept`` those
        that already have a section (left alone)."""
        import copy

        if self.problem is None:
            raise ValueError("this study has no case setup to copy a material into")
        src = self._branch_setup(branch)["problem"]
        if src is None or name not in src.materials:
            raise KeyError(f"branch {branch!r} has no material {name!r}")
        info = dict(
            overwrites=name in self.problem.materials,
            used_by=sorted(sec.region for sec in src.sections if sec.material == name),
            unused_here=not any(sec.material == name for sec in self.problem.sections),
        )
        todo = []
        if assignments:
            here = {r for doc in self.documents for r in self.region_names(doc)}
            have = {sec.region for sec in self.problem.sections}
            info.update(assigned=[], skipped=[], kept=[])
            for sec in src.sections:
                if sec.material != name:
                    continue
                if sec.region not in here:
                    info["skipped"].append(sec.region)
                elif sec.region in have:
                    info["kept"].append(sec.region)
                else:
                    info["assigned"].append(sec.region)
                    todo.append(sec)
        if not preview:
            self.problem.materials[name] = copy.deepcopy(src.materials[name])
            next_id = max([s.property_id for s in self.problem.sections] + [0]) + 1
            for sec in todo:
                new = copy.deepcopy(sec)
                new.property_id = next_id
                next_id += 1
                self.problem.sections.append(new)
            self.problem.stale = True
        return info

    def branch_report(self) -> list:
        """One row per branch: ``(branch, head, ancestry, base against the
        first branch, commits since that base)``."""
        rev = self._branches()
        names = list(rev.heads)
        rows = []
        for n in names:
            base, only, _ = rev.divergence(n, names[0])
            rows.append((n, rev.heads[n], rev.history(n), base, only))
        return rows

    def compare_recovery(self, path: str) -> dict:
        """What an autosave would change against the last complete save of
        the project at ``path`` (no mesh is loaded); see
        :func:`project_revisions.compare_recovery`."""
        from .project_revisions import compare_recovery

        return compare_recovery(path)

    def inspect_project(self, path: str):
        """Read-only inspection of a project manifest and its asset checksums."""
        from .project import inspect_project

        return inspect_project(path)

    # -- 18.1.2 model tree, display groups & visibility presets ---------------
    def model_tree(self, search: str = ""):
        """Return the hierarchical model tree for all open documents."""
        from .layers import build_model_tree

        return build_model_tree(self, search=search)

    def add_display_group(
        self,
        name: str,
        *,
        document: Optional[str] = None,
        regions=(),
        blocks=(),
        cell_ids=(),
        color=None,
        opacity=None,
        show_edges=None,
        locked: bool = False,
    ):
        """Create or update an overlapping display group without modifying solver data."""
        from .layers import DisplayGroup

        doc = self._require(document)
        grp = DisplayGroup(
            name=name,
            document=doc.name,
            regions=list(regions),
            blocks=[int(b) for b in blocks],
            cell_ids=[int(c) for c in cell_ids],
            color=tuple(float(v) for v in color) if color is not None else None,
            opacity=float(opacity) if opacity is not None else None,
            show_edges=bool(show_edges) if show_edges is not None else None,
            locked=bool(locked),
        )
        self.display_groups[name] = grp
        self._emit("view", doc.name)
        return grp

    def set_group_visibility(self, name: str, visible: bool) -> None:
        if name not in self.display_groups:
            raise KeyError(f"no display group {name!r}")
        grp = self.display_groups[name]
        grp.visible = bool(visible)
        self._emit("view", grp.document)

    def solo_group(self, name: str) -> None:
        """Show only display group ``name`` on its document without touching regions."""
        if name not in self.display_groups:
            raise KeyError(f"no display group {name!r}")
        target = self.display_groups[name]
        for grp in self.display_groups.values():
            if grp.document == target.document:
                grp.visible = grp is target
        self._emit("view", target.document)

    def save_view_preset(self, name: str) -> dict:
        """Save current document and display-group visibility/style as a named preset."""
        preset = {
            "documents": {
                dname: {
                    "visible": d.view.visible,
                    "opacity": d.view.opacity,
                    "representation": d.view.representation,
                    "show_edges": d.view.show_edges,
                    "color": list(d.view.color) if d.view.color is not None else None,
                }
                for dname, d in self.documents.items()
            },
            "groups": {
                gname: grp.visible for gname, grp in self.display_groups.items()
            },
        }
        self.view_presets[name] = preset
        return preset

    def save_scene(self, name: str, camera=None, *, clip=None, replace=False) -> None:
        """Bookmark all document views and times, optionally with a VTK camera state."""
        from .scenes import snapshot

        self._require(None)
        if not name.strip() or (name in self.view_presets and not replace):
            raise ValueError("Choose a non-empty, unused scene name")
        self.view_presets[name] = snapshot(self, camera, clip)
        if self.layer_stack.layers:
            self.view_presets[name]["layers"] = self.layer_stack.to_dict()
            self.view_presets[name]["legends"] = self.layer_stack.legends()
            self.view_presets[name]["source_revisions"] = {
                x.document: x.source_revision for x in self.layer_stack.layers
            }
        self.scenes_modified = True
        self._emit("presets", name)

    def rename_scene(self, name: str, new_name: str) -> None:
        """Rename a saved scene without overwriting another preset."""
        if not new_name.strip() or new_name in self.view_presets:
            raise ValueError("Choose a non-empty, unused scene name")
        self.view_presets[new_name] = self.view_presets.pop(name)
        self.scenes_modified = True
        self._emit("presets", new_name)

    def delete_scene(self, name: str) -> None:
        """Forget a preset without changing the displayed documents."""
        del self.view_presets[name]
        self.scenes_modified = True
        self._emit("presets", None)

    def _restore_scene(self, name, preset):
        from .scenes import prepare

        staged = prepare(self, preset)
        changed = []
        for doc, candidate in staged:
            if candidate.step != doc.step:
                doc.mesh = doc.saved = candidate.mesh
                doc.step = candidate.step
                changed.append(doc.name)
            doc.view = candidate.view
        if "layers" in preset:
            self._set_layer_stack(preset["layers"])
            self._emit("layers", None)
        self.active = preset["active"]
        for document in changed:
            self._emit("changed", document)
        self._emit("active", self.active)
        self._emit("scene", name)

    def apply_view_preset(self, name: str) -> None:
        """Restore a named visibility preset or complete scene."""
        if name not in self.view_presets:
            raise KeyError(f"no view preset {name!r}")
        preset = self.view_presets[name]
        if "camera" in preset:
            return self._restore_scene(name, preset)
        for dname, state in preset.get("documents", {}).items():
            if dname in self.documents:
                view = self.documents[dname].view
                view.visible = bool(state.get("visible", True))
                view.opacity = float(state.get("opacity", 1.0))
                view.representation = str(state.get("representation", "surface"))
                view.show_edges = bool(state.get("show_edges", False))
                if state.get("color") is not None:
                    view.color = tuple(float(v) for v in state["color"])
        for gname, vis in preset.get("groups", {}).items():
            if gname in self.display_groups:
                self.display_groups[gname].visible = bool(vis)
        self._emit("view", self.active)

    def preview_visible_subset(self, document: Optional[str] = None) -> dict:
        from .layers import preview_visible_subset

        return preview_visible_subset(self, document)

    def promote_group_to_region(
        self, group_name: str, region_name: Optional[str] = None
    ) -> dict:
        from .layers import promote_group_to_region

        return promote_group_to_region(self, group_name, region_name)

    def export_visible_subset(
        self, path: str, document: Optional[str] = None, **write_kwargs
    ) -> dict:
        from .layers import export_visible_subset

        return export_visible_subset(self, path, document, **write_kwargs)

    # -- 18.1.3 reusable selection sets ---------------------------------------
    def define_selection(
        self,
        name: str,
        *,
        target: str = "element",
        mode: str = "fixed",
        ids=(),
        source_ids=(),
        query: Optional[dict] = None,
        document: Optional[str] = None,
    ):
        """Store a named fixed-ID or parametric-query :class:`SelectionSet`."""
        from .selections import SelectionSet

        doc = self._require(document)
        sel = SelectionSet(
            name=name,
            target=target,
            mode=mode,
            ids=set(ids),
            source_ids=set(source_ids),
            query=dict(query or {}),
            document=doc.name,
        )
        self.selection_sets[name] = sel
        self._emit("selection", doc.name)
        return sel

    def evaluate_selection(self, name: str, document: Optional[str] = None):
        from .selections import evaluate_selection

        if name not in self.selection_sets:
            raise KeyError(f"no selection set {name!r}")
        sel = self.selection_sets[name]
        doc = self._require(document or sel.document)
        return evaluate_selection(doc.mesh, sel)

    def combine_selections(
        self,
        name: str,
        sel_a: str,
        sel_b: Optional[str] = None,
        op: str = "union",
        *,
        document: Optional[str] = None,
    ):
        from .selections import combine_selections

        doc = self._require(document or self.selection_sets[sel_a].document)
        ids_a = self.evaluate_selection(sel_a, doc.name)
        ids_b = self.evaluate_selection(sel_b, doc.name) if sel_b is not None else ()
        target = self.selection_sets[sel_a].target
        univ = (
            len(doc.mesh.points)
            if target == "node"
            else sum(len(b) for b in doc.mesh.cells)
        )
        combined = combine_selections(
            name,
            ids_a,
            ids_b,
            op=op,
            universe_size=univ,
            target=target,
            document=doc.name,
        )
        self.selection_sets[name] = combined
        self._emit("selection", doc.name)
        return combined

    def delete_selection(self, name: str) -> None:
        """Forget selection set ``name`` (the mesh is untouched)."""
        if name not in self.selection_sets:
            raise KeyError(f"no selection set {name!r}")
        document = self.selection_sets.pop(name).document
        self._emit("selection", document)

    # -- assembly placement and interference (roadmap 21.9) --------------------
    def place_document(
        self,
        name: Optional[str] = None,
        translation=(0.0, 0.0, 0.0),
        rotation=None,
    ) -> dict:
        """Move a document rigidly (``rotation`` is ``(axis, degrees)`` about
        the origin, applied before the translation). Connectivity and data are
        untouched; the edit is undoable."""
        from . import interference

        doc = self._require(name)
        R = None if rotation is None else interference.rotation(*rotation)
        points = interference.place(doc.mesh.points, R, translation)
        mesh = mio.Mesh(
            points,
            list(doc.mesh.cells),
            point_data=doc.mesh.point_data,
            cell_data=doc.mesh.cell_data,
            field_data=doc.mesh.field_data,
        )
        self._replace(doc, mesh, label="place", operation="place_document")
        lo, hi = interference.aabb(points)
        return dict(document=doc.name, min=lo.tolist(), max=hi.tolist())

    def interference(self, tolerance: float = 0.0, documents=None) -> list[dict]:
        """Pairs of visible documents whose bounding boxes overlap by more than
        ``tolerance``, with the penetration depth (the smallest overlap along
        an axis). Bounding boxes only, so a pair may be reported that does not
        actually touch."""
        from . import interference

        names = sorted(documents or self.documents)
        parts = {n: self.documents[n].mesh.points for n in names}
        return [
            dict(first=a, second=b, penetration=float(d))
            for a, b, d in interference.pairs(parts, tolerance)
        ]

    # -- shared topology between documents (roadmap 21.10) ----------------------
    def shared_interfaces(self, documents=None, tolerance: float = 1e-9) -> dict:
        """Conformal faces shared by several surface documents.

        Nodes closer than ``tolerance`` are merged across documents, then every
        2-D cell is a face keyed by its merged nodes. ``interfaces`` maps each
        document pair to the faces they have in common, ``leaks`` groups the edges used by one face only (one entry per
        hole in the combined shell), ``shared_cells`` lists
        each document's cells (block-major indices) on a shared face, ``outer`` counts each
        document's faces used by no other face anywhere, and ``merged_nodes``
        is how many nodes were identified."""
        from . import shared_topology as st

        names = sorted(documents or self.documents)
        parts = {n: np.asarray(self.documents[n].mesh.points, float) for n in names}
        points, maps = st.merge_nodes(parts, tolerance)
        faces, cell_ids = {}, {}
        for n in names:
            rows, ids, offset = [], [], 0
            for block in self.documents[n].mesh.cells:
                if block.dim == 2:
                    rows.extend(
                        tuple(int(i) for i in r) for r in np.asarray(block.data)
                    )
                    ids.extend(range(offset, offset + len(block.data)))
                offset += len(block.data)
            faces[n], cell_ids[n] = rows, ids
        shared = st.shared_faces(faces, maps)
        pairs = {}
        for owners in shared.values():
            key = tuple(sorted(set(owners)))
            pairs[key] = pairs.get(key, 0) + 1
        outer = set(st.outer_faces(faces, maps))
        counts = {
            n: sum(1 for f in faces[n] if st.face_key(maps[n][list(f)]) in outer)
            for n in names
        }
        total = sum(len(v) for v in parts.values())
        shared_cells = {
            n: [
                c
                for f, c in zip(faces[n], cell_ids[n])
                if st.face_key(maps[n][list(f)]) in shared
            ]
            for n in names
        }
        leaks = st.leak_groups(st.open_edges(faces, maps))
        pts3 = np.zeros((len(points), 3))
        pts3[:, : np.asarray(points).shape[1]] = points
        leak_edges = [e for g in leaks for e in g["edges"]]
        return dict(
            leak_points=pts3,
            leak_edges=leak_edges,
            leaks=[dict(edges=len(g["edges"]), nodes=g["nodes"]) for g in leaks],
            interfaces={k: v for k, v in sorted(pairs.items())},
            shared_cells=shared_cells,
            outer=counts,
            merged_nodes=total - len(points),
        )

    # -- mesh surgery: hole filling with a repair log (roadmap 21.15) -----------
    def _surface_rows(self, doc):
        rows = []
        for block in doc.mesh.cells:
            if block.dim == 2:
                rows.extend(np.asarray(r).tolist() for r in block.data)
        return rows

    def boundary_loops(self, document: Optional[str] = None) -> list[list[int]]:
        """Closed free-edge loops of the surface cells (node index lists)."""
        from .repair_history import boundary_loops

        return boundary_loops(self._surface_rows(self._require(document)))

    def fill_holes(self, loops=None, document: Optional[str] = None) -> dict:
        """Cap the chosen free-edge loops (default all) with triangle fans in a
        new last block, so existing cell numbers, and therefore selection sets,
        keep their meaning. The edit is undoable and recorded in the repair
        log; the report lists any set that changed."""
        from .repair_history import RepairLog, fill_hole, preserved

        doc = self._require(document)
        found = self.boundary_loops(doc.name)
        chosen = list(range(len(found))) if loops is None else [int(i) for i in loops]
        if not found:
            raise ValueError("The surface has no open boundary loop")
        if any(i < 0 or i >= len(found) for i in chosen):
            raise ValueError("loop index out of range")
        before = {
            n: set(map(int, self.evaluate_selection(n, doc.name)))
            for n, sel in self.selection_sets.items()
            if sel.document == doc.name
        }
        tris = []
        for i in chosen:
            tris.extend(fill_hole(found[i][::-1]))  # opposite to the neighbours
        cells = list(doc.mesh.cells) + [mio.CellBlock("triangle", np.array(tris))]
        mesh = mio.Mesh(
            doc.mesh.points,
            cells,
            point_data=doc.mesh.point_data,
            field_data=doc.mesh.field_data,
        )
        self._replace(doc, mesh, label="fill holes", operation="fill_holes")
        after = {n: set(map(int, self.evaluate_selection(n, doc.name))) for n in before}
        log = self.__dict__.setdefault("repair_logs", {}).setdefault(
            doc.name, RepairLog()
        )
        log.record("fill_holes", loops=chosen, added=len(tris))
        return dict(
            filled=len(chosen),
            added_cells=len(tris),
            remaining=len(self.boundary_loops(doc.name)),
            changed_sets=preserved(before, after),
        )

    def repair_log(self, document: Optional[str] = None) -> list[dict]:
        doc = self._require(document)
        log = self.__dict__.get("repair_logs", {}).get(doc.name)
        return list(log.steps) if log else []

    # -- working selection: grow, shrink, invert, undo (roadmap 21.3) ----------
    def _working_history(self, doc):
        from .selection_ops import SelectionHistory

        store = self.__dict__.setdefault("_working", {})
        return store.setdefault(doc.name, SelectionHistory())

    def working_selection(self, document: Optional[str] = None) -> list[int]:
        """The working set of global cell indices (sorted); separate from mesh
        and selection-set undo."""
        return sorted(self._working_history(self._require(document)).current)

    def select_cells(self, cells, document: Optional[str] = None) -> list[int]:
        doc = self._require(document)
        n = sum(len(b) for b in doc.mesh.cells)
        cells = [int(c) for c in cells]
        if any(c < 0 or c >= n for c in cells):
            raise ValueError("cell index out of range")
        self._working_history(doc).set(cells)
        self._emit("selection", doc.name)
        return self.working_selection(doc.name)

    def _stop_cells(self, doc, stop_sets):
        stop = set()
        for name in stop_sets:
            stop |= set(map(int, self.selection_cells(name, doc.name)))
        return stop

    def grow_selection(
        self,
        rings: int = 1,
        max_angle: Optional[float] = None,
        stop_sets=(),
        document: Optional[str] = None,
        *,
        stop_at_material: bool = False,
        stop_at_non_manifold: bool = False,
    ) -> list[int]:
        """Grow the working set by ``rings`` of node-sharing cells, or across
        neighbours whose surface normals differ by at most ``max_angle``
        degrees. Named seams are never added. Optionally require matching
        materials and/or traversal across a facet with exactly two owners."""
        from . import selection_ops as ops
        from .selections import (
            _cell_adjacency,
            _manifold_adjacency,
            _material_values,
            _surface_normals,
        )

        doc = self._require(document)
        hist = self._working_history(doc)
        if not hist.current:
            raise ValueError("Select cells first")
        materials = None
        if stop_at_material:
            sections = self._sections()
            if sections:
                from .results_display import part_values

                materials, _ = part_values(doc.mesh, "material", sections)
            else:
                materials = _material_values(doc.mesh)
            if materials is None:
                raise ValueError(
                    "Assign materials or add a material_id cell field first"
                )
        adj = (
            _manifold_adjacency(doc.mesh)
            if stop_at_non_manifold
            else _cell_adjacency(doc.mesh)
        )
        stop = self._stop_cells(doc, stop_sets)
        for i in range(sum(len(b) for b in doc.mesh.cells)):
            if i not in adj:
                adj[i] = set()
            neighbours = adj[i]
            if stop:
                neighbours.difference_update(stop)
            if materials is not None:
                adj[i] = {j for j in neighbours if materials[i] == materials[j]}
        if max_angle is None:
            new = ops.grow(hist.current, adj, rings=rings)
        else:
            new = ops.grow_by_angle(
                hist.current, adj, _surface_normals(doc.mesh), max_angle
            )
        hist.set(new)
        self._emit("selection", doc.name)
        return self.working_selection(doc.name)

    def shrink_selection(self, document: Optional[str] = None) -> list[int]:
        """Remove one ring of cells that touch the outside of the set."""
        from . import selection_ops as ops
        from .selections import _cell_adjacency

        doc = self._require(document)
        hist = self._working_history(doc)
        adj = _cell_adjacency(doc.mesh)
        adj = {i: adj.get(i, set()) for i in hist.current}
        hist.set(ops.shrink(hist.current, adj))
        self._emit("selection", doc.name)
        return self.working_selection(doc.name)

    def invert_selection(self, document: Optional[str] = None) -> list[int]:
        doc = self._require(document)
        n = sum(len(b) for b in doc.mesh.cells)
        self._working_history(doc).invert(range(n))
        self._emit("selection", doc.name)
        return self.working_selection(doc.name)

    def undo_selection(self, document: Optional[str] = None) -> list[int]:
        doc = self._require(document)
        self._working_history(doc).undo()
        self._emit("selection", doc.name)
        return self.working_selection(doc.name)

    def redo_selection(self, document: Optional[str] = None) -> list[int]:
        doc = self._require(document)
        self._working_history(doc).redo()
        self._emit("selection", doc.name)
        return self.working_selection(doc.name)

    def promote_selection(self, name: str, document: Optional[str] = None):
        """Save the working set as a named fixed element selection."""
        cells = self.working_selection(document)
        if not cells:
            raise ValueError("The working selection is empty")
        return self.define_selection(
            name, target="element", ids=cells, document=document
        )

    def selection_cells(self, name: str, document: Optional[str] = None):
        """Global cell ids of a selection set: its elements, or for a node set
        the cells that use any of its nodes."""
        ids = self.evaluate_selection(name, document)
        sel = self.selection_sets[name]
        if sel.target != "node":
            return ids
        mesh = self._require(document or sel.document).mesh
        wanted = np.zeros(len(mesh.points), dtype=bool)
        wanted[ids] = True
        hits, offset = [], 0
        for block in mesh.cells:
            try:
                data = np.asarray(block.data, dtype=np.int64)
                rows = np.flatnonzero(wanted[data].reshape(len(data), -1).any(axis=1))
            except ValueError:  # ragged polygons and polyhedra
                rows = np.array(
                    [
                        i
                        for i, row in enumerate(block.data)
                        if wanted[
                            np.concatenate([np.ravel(f) for f in row]).astype(np.int64)
                        ].any()
                    ],
                    dtype=np.int64,
                )
            hits.append(rows + offset)
            offset += len(block)
        return np.concatenate(hits) if hits else np.zeros(0, dtype=np.int64)

    def promote_selection_to_region(
        self,
        name: str,
        region_name: Optional[str] = None,
        document: Optional[str] = None,
    ) -> dict:
        """Make an element selection set a model region (and ``cell_set``) of
        its document, undoably, so sections and conditions can use it."""
        from .layers import promote_cells_to_region

        sel = self.selection_sets.get(name)
        if sel is None:
            raise KeyError(f"no selection set {name!r}")
        if sel.target == "node":
            raise ValueError(f"{name!r} selects nodes; a region needs elements")
        doc = self._require(document or sel.document)
        cells = self.evaluate_selection(name, doc.name)
        return promote_cells_to_region(self, doc.name, cells, region_name or name)

    # -- 18.1.4 preview, checkpoints, branching & transactions ----------------
    def checkpoint(self, name: str, document: Optional[str] = None):
        """Name the current revision of ``document`` so it can be branched or diffed."""
        doc = self._require(document)
        return doc.history.checkpoint(name)

    def branch_from(self, rev_or_checkpoint: str, document: Optional[str] = None):
        """Switch ``document`` to a prior revision or checkpoint, preserving prior branches."""
        doc = self._require(document)
        mesh = doc.history.checkout(rev_or_checkpoint)
        doc.undo.append(doc.mesh)
        doc.redo.clear()
        doc.mesh = mesh
        self._emit("changed", doc.name)
        return doc.history.current

    def history_entries(self, document: Optional[str] = None) -> list[dict]:
        return self._require(document).history.entries()

    def diff_revisions(self, rev_a: str, rev_b: str, document: Optional[str] = None):
        return self._require(document).history.diff(rev_a, rev_b)

    def preview_operation(
        self,
        operation: str,
        /,
        *args,
        document: Optional[str] = None,
        **kwargs,
    ):
        """Run ``operation`` on a disposable copy without altering the document."""
        from .history import PreviewResult, _mesh_bytes, diff_meshes

        doc = self._require(document)
        func = getattr(mio, operation, None)
        if func is None or not callable(func):
            raise AttributeError(f"meshioplusplus has no operation {operation!r}")
        result = self._run(func, doc.mesh, *args, **kwargs)
        mesh = result[0] if isinstance(result, tuple) else result
        if not isinstance(mesh, mio.Mesh):
            raise TypeError(f"{operation!r} did not return a Mesh to preview")
        diff = diff_meshes(doc.mesh, mesh)
        warnings = []
        if diff.removed_regions:
            warnings.append(f"regions removed: {diff.removed_regions}")
        if diff.removed_fields:
            warnings.append(f"fields removed: {diff.removed_fields}")
        preview = PreviewResult(
            document=doc.name,
            operation=operation,
            params=dict(kwargs),
            mesh=mesh,
            diff=diff,
            estimated_bytes=_mesh_bytes(mesh),
            warnings=warnings,
        )
        self._preview = preview
        return preview

    def apply_preview(self) -> None:
        """Commit the active disposable preview to its document."""
        if self._preview is None:
            raise RuntimeError("no active preview to apply")
        prev = self._preview
        self._preview = None
        doc = self._require(prev.document)
        self._replace(
            doc,
            prev.mesh,
            label=prev.operation,
            operation=prev.operation,
            params=prev.params,
        )

    def cancel_preview(self) -> None:
        """Discard the active disposable preview without changing the document."""
        self._preview = None

    def begin_transaction(
        self, label: str = "transaction", document: Optional[str] = None
    ) -> None:
        """Group subsequent edits on ``document`` into a single undo/redo step."""
        doc = self._require(document)
        self._tx_stack.append(
            {"document": doc.name, "label": label, "before_mesh": doc.mesh}
        )

    def commit_transaction(self) -> None:
        if not self._tx_stack:
            raise RuntimeError("no open transaction")
        tx = self._tx_stack.pop()
        doc = self._require(tx["document"])
        if doc.mesh is not tx["before_mesh"]:
            doc.undo.append(tx["before_mesh"])
            del doc.undo[:-UNDO_DEPTH]
            doc.redo.clear()
            if doc.history is not None:
                doc.history.push(doc.mesh, label=tx["label"], operation="transaction")
            self._emit("changed", doc.name)

    def rollback_transaction(self) -> None:
        if not self._tx_stack:
            raise RuntimeError("no open transaction")
        tx = self._tx_stack.pop()
        doc = self._require(tx["document"])
        doc.mesh = tx["before_mesh"]
        self._emit("changed", doc.name)

    # -- 18.1.5 named cameras -------------------------------------------------
    def store_camera(self, name: str, state: dict) -> None:
        self.cameras[name] = dict(state)

    def recall_camera(self, name: str) -> dict:
        if name not in self.cameras:
            raise KeyError(f"no saved camera named {name!r}")
        return dict(self.cameras[name])

    # -- 18.2.4 measurements --------------------------------------------------
    def measure_nodes(
        self, kind, indices, *, label="", unit="m", tolerance_band=None, document=None
    ):
        """Pin a reference-geometry dimension to zero-based mesh point indices."""
        from .measurements import measure_angle, measure_distance, measure_radius

        doc = self._require(document)
        functions = {
            "distance": measure_distance,
            "angle": measure_angle,
            "radius": measure_radius,
        }
        count = 2 if kind == "distance" else 3
        if kind not in functions or len(indices) != count or len(set(indices)) != count:
            raise ValueError(f"Choose {count} distinct nodes for {kind}")
        if any(i < 0 or i >= len(doc.mesh.points) for i in indices):
            raise ValueError("Point index outside the active mesh")
        if tolerance_band is not None:
            lo, hi = tolerance_band
            if not np.isfinite([lo, hi]).all() or lo > hi:
                raise ValueError("Enter finite tolerance limits in ascending order")
        points = np.asarray(doc.mesh.points)[list(indices)]
        dim = functions[kind](
            *points,
            label=label or kind.title(),
            document=doc.name,
            tolerance_band=tolerance_band,
            **({} if kind == "angle" else {"unit": unit}),
        )
        dim.anchors.update(node_ids=list(indices), reference_points=points.tolist())
        self.add_dimension(dim)
        self._emit("dimensions", doc.name)
        return dim

    def clear_dimensions(self, document=None):
        """Clear dimensions belonging to a single document."""
        doc = self._require(document)
        self.dimensions[:] = [d for d in self.dimensions if d.document != doc.name]
        self._emit("dimensions", doc.name)

    def add_dimension(self, dim):
        self.dimensions.append(dim)
        return dim

    def validate_dimensions(self, document: Optional[str] = None):
        from .measurements import validate_dimensions

        doc = self._require(document)
        doc_dims = [d for d in self.dimensions if d.document in (None, doc.name)]
        return validate_dimensions(doc.mesh, doc_dims)

    # -- 18.3.4 quality review ------------------------------------------------
    def review_quality(
        self, profile="structural", document: Optional[str] = None, **kwargs
    ):
        from .quality import review_quality

        doc = self._require(document)
        return review_quality(doc.mesh, profile=profile, **kwargs)

    # -- load combinations (roadmap 21.20) ------------------------------------------
    def combine_point_loads(
        self,
        name: str,
        factors: dict,
        functions: Optional[dict] = None,
        t: float = 0.0,
        document: Optional[str] = None,
    ) -> dict:
        """Store ``sum(factor * f(t) * load)`` over point fields as ``name``.

        ``factors`` maps point-field names to factors and ``functions`` maps
        some of them to a ``TimeFunction`` evaluated at ``t``. One undoable edit."""
        import copy

        from .load_functions import Combination

        doc = self._require(document)
        if not name or name in factors:
            raise ValueError("the result needs a name that is not one of the loads")
        loads = {}
        for k in factors:
            if k not in doc.mesh.point_data:
                raise KeyError(f"no point field {k!r}")
            loads[k] = np.asarray(doc.mesh.point_data[k], float)
        shapes = {v.shape for v in loads.values()}
        if len(shapes) != 1:
            raise ValueError("loads differ in shape")
        total = np.asarray(Combination(name, factors).evaluate(loads, functions, t))
        out = copy.deepcopy(doc.mesh)
        out.point_data[name] = total
        self._replace(doc, out, label=f"combine loads into {name}")
        return dict(
            maximum=float(np.abs(total).max()) if total.size else 0.0,
            scales={
                k: float(functions[k](t)) if functions and k in functions else 1.0
                for k in factors
            },
        )

    # -- modal correlation (roadmap 21.30) -----------------------------------------
    def mode_correlation(
        self,
        document_a: str,
        fields_a,
        document_b: str,
        fields_b,
        threshold: float = 0.8,
        *,
        mass_field=None,
    ) -> dict:
        """Compare node-major modes, aligning B to A by original node IDs.

        Without IDs, both meshes must have identical ordered coordinates.
        A scalar mass in A applies to every component of its node. A vector
        mass supplies a separate diagonal weight per component.
        """
        from .envelope import aligned_nodes
        from .modal import mac, match_matrix, mode_matrix
        from .results_display import id_source

        left = self._require(document_a).mesh
        right = self._require(document_b).mesh
        order = aligned_nodes(left, right)
        fields_a, fields_b = list(fields_a), list(fields_b)
        a = mode_matrix(left, fields_a, slice(None))
        b = mode_matrix(right, fields_b, order)
        if not len(order) or len(a) != len(b):
            raise ValueError("mode sets need matching node and component counts")
        components = len(a) // len(order)
        weights = None
        if mass_field:
            mass = np.asarray(left.point_data[mass_field])
            if np.iscomplexobj(mass):
                raise ValueError("mass must be real")
            if mass.shape == (len(order),):
                weights = np.repeat(mass, components)
            elif mass.shape == (len(order), components):
                weights = mass.ravel()
            else:
                raise ValueError(
                    "mass must be scalar per node or match mode components"
                )
        matrix = mac(a, b, weights)
        return dict(
            mac=matrix,
            matches=match_matrix(matrix, threshold),
            fields_a=fields_a,
            fields_b=fields_b,
            alignment="node IDs" if id_source(left, "node") else "ordered coordinates",
            node_order_b=order.tolist(),
            components=components,
            mass_field=mass_field,
        )

    def add_operating_shape(self, document, frequency, response, snapshot):
        """Map a scalar harmonic snapshot and raw phasors onto the source nodes."""
        from . import results_display as rd

        source = self._require(document)
        if any(
            np.shape(v) != (len(source.mesh.points),) or not np.isfinite(v).all()
            for v in (response, snapshot)
        ):
            raise ValueError("expected one finite response per source node")
        mesh = _bare_copy(source.mesh, rd)
        mesh.point_data.update(
            snapshot=np.asarray(snapshot).copy(),
            magnitude=np.abs(response),
            real=np.real(response).copy(),
            imaginary=np.imag(response).copy(),
        )
        mesh.field_data["frequency_Hz"] = np.array([frequency])
        doc = self.add(mesh, f"{source.name} at {frequency:.8g} Hz")
        self.color_by("point:snapshot", document=doc.name)
        return doc

    # -- streamlines (roadmap 21.29) ------------------------------------------------
    def trace_streamlines(
        self,
        field: str,
        seeds,
        step: float,
        max_steps: int = 500,
        document: Optional[str] = None,
        name: str = "streamlines",
        *,
        scalar=None,
    ):
        """Integrate streamlines through a vector point field.

        The field at a point is the inverse-distance average of the four
        nearest nodes; integration stops on leaving the mesh bounding box, at
        stagnation or after ``max_steps``. Adds the lines as a new document
        and returns ``(document, reasons)``. The lines carry the point data
        ``speed`` and ``residence_time`` (distance over mean speed since the
        seed), ready to colour them. An optional scalar is sampled at the
        same points and stored under ``sample:<name>``."""
        import meshioplusplus as mio

        from .streamlines import flow_frame, rk4, sample_flow

        if not step > 0 or max_steps < 1:
            raise ValueError("step and max_steps must be positive")
        xyz, data = flow_frame(self._require(document).mesh, field, scalar)

        def velocity(x):
            return sample_flow(xyz, data, x)[:3]

        bounds = (xyz.min(axis=0), xyz.max(axis=0))
        points, cells, reasons, speeds, resid = [], [], [], [], []
        ids, samples = [], []
        for i, seed in enumerate(np.atleast_2d(np.asarray(seeds, float))):
            line, why = rk4(velocity, seed, step, max_steps, bounds)
            reasons.append(why)
            if len(line) < 2:
                continue
            base = len(points)
            ids.extend([i] * len(line))
            points.extend(line.tolist())
            cells.extend([base + j, base + j + 1] for j in range(len(line) - 1))
            values = np.array([sample_flow(xyz, data, x) for x in line])
            if scalar:
                samples.extend(values[:, 3])
            speed = np.linalg.norm(values[:, :3], axis=1)
            seg = np.linalg.norm(np.diff(line, axis=0), axis=1)
            mean = 0.5 * (speed[:-1] + speed[1:])
            # Residence time: time the flow takes to carry a particle along
            # the line from the seed (distance over the mean speed).
            clock = np.concatenate([[0.0], np.cumsum(seg / np.maximum(mean, 1e-300))])
            speeds.extend(speed.tolist())
            resid.extend(clock.tolist())
        if not cells:
            raise ValueError("no streamline could leave its seed")
        out_mesh = mio.Mesh(np.array(points), [("line", np.array(cells, int))])
        out_mesh.point_data["speed"] = np.array(speeds)
        out_mesh.point_data["residence_time"] = np.array(resid)
        out_mesh.point_data["seed_id"] = np.asarray(ids)
        if scalar:
            out_mesh.point_data[f"sample:{scalar}"] = np.asarray(samples)
        out = self.add(out_mesh, name)
        return out, reasons

    def _transient_flow(self, doc, field, scalar):
        """Return a sampler for a fixed mesh with time-dependent point fields."""
        from .streamlines import flow_frame, sample_flow

        if doc.series is None:
            raise RuntimeError(f"{doc.name!r} is not a series")
        times, fields, base = [], [], None
        for i in range(len(doc.series)):
            t, mesh = doc.series[i]
            xyz, values = flow_frame(mesh, field, scalar)
            if base is None:
                base = xyz
            elif not np.array_equal(xyz, base):
                raise ValueError("the steps must share the node positions")
            times.append(float(t))
            fields.append(values)
        times = np.asarray(times)
        if len(times) < 2 or not np.all(np.diff(times) > 0):
            raise ValueError("at least two increasing recorded times are needed")
        stack = np.stack(fields)

        def sample(x, t):
            return sample_flow(base, stack, x, times, t)

        return times, (base.min(axis=0), base.max(axis=0)), sample

    def add_vortex_fields(
        self,
        field: str,
        criteria=("vorticity_magnitude", "q_criterion", "lambda2"),
        method: str = "green-gauss",
        document: Optional[str] = None,
    ) -> dict:
        """Attach vortex indicators of a vector point field as point data.

        Each criterion becomes ``<field>:<criterion>`` (vorticity magnitude,
        Q and lambda2 by default) in one undoable edit. The velocity
        association and the derivative ``method`` (green-gauss or
        least-squares) are returned beside the number of cells the derivative
        skipped or had to fall back on, so a result near the boundary can be
        judged. Returns ``arrays``, ``method``, ``field``, ``skipped`` and
        ``fallback``; raises ``ValueError`` for a missing or non-vector
        field."""
        import copy

        import meshioplusplus as mio

        doc = self._require(document)
        mesh = doc.mesh
        if field not in mesh.point_data:
            raise KeyError(f"no point field {field!r}")
        vec = np.asarray(mesh.point_data[field])
        if vec.ndim != 2 or vec.shape[1] < 2:
            raise ValueError("a vector point field is needed")
        out = copy.deepcopy(mesh)
        arrays, skipped, fallback = [], 0, 0
        for name in criteria:
            out, report = mio.gradient(
                out,
                field,
                operator=name,
                method=method,
                location="point",
                overwrite=True,
                return_report=True,
            )
            arrays.append(f"{field}:{name.replace('-', '_')}")
            skipped = max(skipped, int(report.get("num_skipped", 0)))
            fallback = max(fallback, int(report.get("num_fallback", 0)))
        self._replace(doc, out, label="vortex fields")
        return dict(
            arrays=arrays,
            method=method,
            field=field,
            association="point (nodal velocity)",
            skipped=skipped,
            fallback=fallback,
        )

    def trace_streaklines(
        self,
        field: str,
        seeds,
        step: float,
        observe_time=None,
        releases: int = 20,
        max_steps: int = 500,
        document: Optional[str] = None,
        name: str = "streaklines",
        *,
        release_time=None,
        backward: bool = False,
        scalar=None,
    ):
        """Where the particles released from each seed are at ``observe_time``.

        ``releases`` particles leave every seed at evenly spaced times from the
        release time to ``observe_time`` (the recorded endpoints by default,
        reversed for backward integration). Sample the optional scalar at
        observation time. Joining the positions in release order
        gives the streakline, as dye injected at the seed would show. A
        particle that left the domain or the time range before the observation
        time is left out and counted. Adds the lines as a new document with
        point data ``release_time`` and returns ``(document, dropped)`` where
        ``dropped`` is the number of particles lost per seed."""
        import meshioplusplus as mio

        from .streamlines import pathline, release_window

        doc = self._require(document)
        if not step > 0 or max_steps < 1 or releases < 2:
            raise ValueError("step and max_steps must be positive, releases at least 2")
        times, bounds, sample = self._transient_flow(doc, field, scalar)
        start, end = release_window(times, release_time, observe_time, backward)

        def velocity(x, t):
            return sample(x, t)[:3]

        points, cells, stamps, dropped = [], [], [], []
        ids = []
        for i, seed in enumerate(np.atleast_2d(np.asarray(seeds, float))):
            first = len(points)
            for t0 in np.linspace(start, end, int(releases), endpoint=False):
                line, when, _ = pathline(
                    velocity,
                    seed,
                    t0,
                    -step if backward else step,
                    max_steps,
                    bounds,
                    t_end=end,
                )
                if abs(when[-1] - end) > 1e-9:
                    continue
                points.append(line[-1].tolist())
                stamps.append(float(t0))
                ids.append(i)
            dropped.append(releases - (len(points) - first))
            cells.extend([j, j + 1] for j in range(first, len(points) - 1))
        if not cells:
            raise ValueError("no streakline has two particles left")
        out_mesh = mio.Mesh(np.array(points), [("line", np.array(cells, int))])
        out_mesh.point_data["release_time"] = np.array(stamps)
        out_mesh.point_data["seed_id"] = np.asarray(ids)
        out_mesh.point_data["residence_time"] = np.abs(end - np.asarray(stamps))
        self._flow_samples(out_mesh, sample, [end] * len(points), scalar)
        return self.add(out_mesh, name), dropped

    @staticmethod
    def _flow_samples(mesh, sample, times, scalar):
        values = np.array([sample(x, t) for x, t in zip(mesh.points, times)])
        mesh.point_data["speed"] = np.linalg.norm(values[:, :3], axis=1)
        if scalar:
            mesh.point_data[f"sample:{scalar}"] = values[:, 3].copy()

    def trace_pathlines(
        self,
        field: str,
        seeds,
        step: float,
        release_time=None,
        max_steps: int = 500,
        backward: bool = False,
        document: Optional[str] = None,
        name: str = "pathlines",
        *,
        stop_time=None,
        scalar=None,
    ):
        """Trace particles through a transient vector point field.

        The document must be a series whose steps share the node positions;
        the velocity at a point is the inverse-distance average of its four
        nearest nodes, linearly interpolated between the recorded times. A
        particle is released at ``release_time`` (the first step, or the last
        one when ``backward``) and followed by ``step`` of time, stopping when
        the time range or the bounding box is left, or at ``stop_time``.
        Sample the optional scalar at each particle time. Returns a new
        document with point data ``time`` and the stop reasons per seed."""
        import meshioplusplus as mio

        from .streamlines import pathline, release_window

        doc = self._require(document)
        if not step > 0 or max_steps < 1:
            raise ValueError("step and max_steps must be positive")
        times, bounds, sample = self._transient_flow(doc, field, scalar)
        t0, end = release_window(times, release_time, stop_time, backward)

        def velocity(x, t):
            values = sample(x, t)
            return None if values is None else values[:3]

        ids = []
        points, cells, stamps, reasons = [], [], [], []
        for i, seed in enumerate(np.atleast_2d(np.asarray(seeds, float))):
            line, when, why = pathline(
                velocity,
                seed,
                t0,
                -step if backward else step,
                max_steps,
                bounds,
                t_end=end,
            )
            reasons.append(
                "left time range" if why == "end time" and stop_time is None else why
            )
            if len(line) < 2:
                continue
            first = len(points)
            ids.extend([i] * len(line))
            points.extend(line.tolist())
            stamps.extend(when.tolist())
            cells.extend([first + j, first + j + 1] for j in range(len(line) - 1))
        if not cells:
            raise ValueError("no pathline could leave its seed")
        out_mesh = mio.Mesh(np.array(points), [("line", np.array(cells, int))])
        out_mesh.point_data["time"] = np.array(stamps)
        out_mesh.point_data["seed_id"] = np.asarray(ids)
        out_mesh.point_data["residence_time"] = np.abs(np.asarray(stamps) - t0)
        self._flow_samples(out_mesh, sample, stamps, scalar)
        return self.add(out_mesh, name), reasons

    # -- probing along a path (roadmap 21.28) ------------------------------------
    def probe_path(
        self,
        path_points,
        field: str,
        samples: int = 50,
        document: Optional[str] = None,
        mode: str = "samples",
        keep_corners: bool = False,
        centre=None,
    ) -> dict:
        """Sample a scalar point field along a polyline.

        The value at a sample is the inverse-distance average of the four
        nearest nodes (the node value itself when a sample lands on one);
        ``distance`` is the gap to the nearest node, a measure of how far the
        sample is from the mesh data.

        ``mode`` picks how ``samples`` is read: ``"samples"`` (that many, evenly
        spread), ``"spacing"`` (one every ``samples`` length units) or
        ``"segment"`` (that many per segment) or ``"angle"`` (one every ``samples``
        degrees about ``centre``); ``keep_corners`` also samples
        every vertex exactly. ``corner`` flags the samples on a vertex."""
        from .paths import Path, sample_positions

        doc = self._require(document)
        mesh = doc.mesh
        if field not in mesh.point_data:
            raise KeyError(f"no point field {field!r}")
        values = np.asarray(mesh.point_data[field], float)
        if values.ndim != 1:
            raise ValueError("only scalar point fields can be probed")
        pts = np.asarray(mesh.points, float)
        pts3 = np.zeros((len(pts), 3))
        pts3[:, : pts.shape[1]] = pts
        path = Path(np.asarray(path_points, float))
        arc, corner = sample_positions(path, mode, samples, keep_corners, centre)
        xs = path.at(arc)
        samples = len(arc)
        out, gap = np.empty(samples), np.empty(samples)
        k = min(4, len(pts3))
        owners = np.full((samples, k), -1, dtype=int)
        weights = np.zeros((samples, k))
        reasons = []
        lo, hi = pts3.min(axis=0), pts3.max(axis=0)
        # A sample farther than a typical node spacing from every node is
        # supported by little data.
        spacing = float(np.linalg.norm(hi - lo)) / max(len(pts3), 1) ** (1 / 3)
        for i, x in enumerate(xs):
            d = np.linalg.norm(pts3 - x, axis=1)
            near = np.argpartition(d, k - 1)[:k]
            gap[i] = d[near].min()
            owners[i] = near
            if gap[i] < 1e-12:
                hit = int(np.argmin(d[near]))
                out[i] = values[near[hit]]
                weights[i, hit] = 1.0
                reasons.append("on node")
            else:
                w = 1.0 / d[near]
                weights[i] = w / w.sum()
                out[i] = float((weights[i] * values[near]).sum())
                reasons.append("interpolated")
            if np.any(x < lo - 1e-12) or np.any(x > hi + 1e-12):
                reasons[-1] = "outside the mesh bounds"
            elif gap[i] > spacing and reasons[-1] == "interpolated":
                reasons[-1] = "far from the data"
        from .field_units import specification

        return dict(
            units=specification(doc, "point:" + field),
            field="point:" + field,
            nodes=owners,
            weights=weights,
            reason=reasons,
            s=arc,
            points=np.asarray(xs, float),
            value=out,
            distance=gap,
            length=path.length,
            corner=corner,
        )

    def probe_gauges(
        self,
        path_points,
        field: str,
        offsets,
        normal=None,
        samples: int = 50,
        document: Optional[str] = None,
    ) -> dict:
        """An array of virtual gauges: the path repeated at each offset.

        Every offset moves the whole polyline along ``normal`` (default the
        left of its first segment seen from +z) and probes it like
        :meth:`probe_path`. Returns ``offsets`` and one probe result per offset
        under ``gauges``, in the order given."""
        from .paths import offset_points

        offs = [float(o) for o in offsets]
        if not offs:
            raise ValueError("give at least one offset")
        gauges = [
            self.probe_path(
                offset_points(path_points, o, normal), field, samples, document
            )
            for o in offs
        ]
        return dict(offsets=offs, gauges=gauges)

    def probe_path_vector(
        self,
        path_points,
        field: str,
        component: str = "tangent",
        normal=None,
        samples: int = 50,
        document: Optional[str] = None,
    ) -> dict:
        """A vector point field's tangential or normal component along a path.

        Sampled like :meth:`probe_path` (inverse distance over the four nearest
        nodes); the sign follows :func:`~.paths.project`: positive tangential
        where the vector points the way the path runs, positive normal along
        ``normal`` (default the left of travel seen from +z)."""
        from .paths import Path, project, tangents

        doc = self._require(document)
        mesh = doc.mesh
        if field not in mesh.point_data:
            raise KeyError(f"no point field {field!r}")
        vec = np.asarray(mesh.point_data[field], float)
        if vec.ndim != 2:
            raise ValueError("a vector point field is needed")
        v3 = np.zeros((len(vec), 3))
        v3[:, : vec.shape[1]] = vec
        from .field_units import convert, log_conversion, specification

        source = specification(doc, "point:" + field)
        world = dict(source, basis=np.eye(3).tolist())
        v3 = convert(v3, source, world)
        log_conversion(self, "point:" + field, source, world)
        pts = np.asarray(mesh.points, float)
        pts3 = np.zeros((len(pts), 3))
        pts3[:, : pts.shape[1]] = pts
        if samples < 2:
            raise ValueError("at least two samples")
        path = Path(np.asarray(path_points, float))
        xs = path.resample(samples)
        k = min(4, len(pts3))
        sampled = np.empty((samples, 3))
        for i, x in enumerate(xs):
            d = np.linalg.norm(pts3 - x, axis=1)
            near = np.argpartition(d, k - 1)[:k]
            if d[near].min() < 1e-12:
                sampled[i] = v3[near[np.argmin(d[near])]]
            else:
                w = 1.0 / d[near]
                sampled[i] = (w[:, None] * v3[near]).sum(axis=0) / w.sum()
        value = project(sampled, tangents(xs), component, normal)
        return dict(
            units=world,
            field="point:" + field,
            s=np.linspace(0.0, path.length, samples),
            points=np.asarray(xs, float),
            value=value,
            component=component,
            length=path.length,
        )

    def probe_over_time(
        self,
        point,
        field: str,
        mode: str = "spatial",
        displacement: Optional[str] = None,
        document: Optional[str] = None,
    ) -> dict:
        """Follow one probe through the steps of a series document.

        ``mode="spatial"`` reads the field at the fixed position ``point`` at
        every step. ``mode="material"`` locks on the node nearest to ``point``
        in the first step and reads that node on, so the probe moves with the
        material; ``mode="element"`` finds the triangle or tetrahedron holding
        ``point`` in the first step and keeps its barycentric coordinates, so
        the probe stays at the same place of the same element (``node`` then
        holds ``(element, barycentric)``); ``displacement`` (a vector point field) then gives its
        current position beside the reference one. Returns ``time``, ``value``,
        ``reference`` and ``current`` positions (one row per step) and the
        ``node`` for a material probe. Steps with a different node count are an
        error because the node would not mean the same thing."""
        doc = self._require(document)
        if doc.series is None:
            raise RuntimeError(f"{doc.name!r} is not a series")
        if mode not in ("spatial", "material", "element"):
            raise ValueError("mode is 'spatial', 'material' or 'element'")
        x = np.asarray(point, float)
        times, values, reference, current = [], [], [], []
        node = None
        first_pos = None
        for i in range(len(doc.series)):
            t, mesh = doc.series[i]
            if field not in mesh.point_data:
                raise KeyError(f"no point field {field!r} at step {i}")
            val = np.asarray(mesh.point_data[field], float)
            if val.ndim != 1:
                raise ValueError("only scalar point fields can be probed")
            pts = np.asarray(mesh.points, float)
            pts3 = np.zeros((len(pts), 3))
            pts3[:, : pts.shape[1]] = pts
            if mode == "element":
                from .paths import locate_in_simplices

                if node is None:
                    node = ()
                    tri = [
                        np.asarray(b.data)
                        for b in mesh.cells
                        if b.type in ("triangle", "tetra")
                    ]
                    if not tri or len({t.shape[1] for t in tri}) != 1:
                        raise ValueError("element probes need triangles or tetrahedra")
                    allcells = np.vstack(tri)
                    found = locate_in_simplices(pts3, allcells, x)
                    if found is None:
                        raise ValueError("the point is outside every element")
                    owner, bary = found
                    node = (owner, bary)
                    first = len(pts3)
                elif len(pts3) != first:
                    raise ValueError("the steps must share their nodes")
                owner, bary = node
                tri = np.vstack(
                    [
                        np.asarray(b.data)
                        for b in mesh.cells
                        if b.type in ("triangle", "tetra")
                    ]
                )
                corners = tri[owner]
                v = float(bary @ val[corners])
                at = bary @ pts3[corners]
                if i == 0:
                    first_pos = at
                ref = first_pos
                cur = at
                if displacement is not None:
                    disp = np.asarray(mesh.point_data[displacement], float)
                    d3 = np.zeros((len(disp), 3))
                    d3[:, : disp.shape[1]] = disp
                    cur = at + bary @ d3[corners]
            elif mode == "spatial":
                d = np.linalg.norm(pts3 - x, axis=1)
                k = min(4, len(pts3))
                near = np.argpartition(d, k - 1)[:k]
                if d[near].min() < 1e-12:
                    v = val[near[np.argmin(d[near])]]
                else:
                    w = 1.0 / d[near]
                    v = float((w * val[near]).sum() / w.sum())
                ref = cur = x
            else:
                if node is None:
                    node = int(np.argmin(np.linalg.norm(pts3 - x, axis=1)))
                    first = len(pts3)
                elif len(pts3) != first:
                    raise ValueError("the steps must share their nodes")
                v = val[node]
                ref = pts3[node]
                cur = ref
                if displacement is not None:
                    disp = np.asarray(mesh.point_data[displacement], float)
                    cur = ref + np.pad(disp[node], (0, 3 - disp.shape[1]))
            times.append(float(t))
            values.append(float(v))
            reference.append(np.asarray(ref, float).tolist())
            current.append(np.asarray(cur, float).tolist())
        return dict(
            time=np.array(times),
            value=np.array(values),
            reference=np.array(reference),
            current=np.array(current),
            node=node,
        )

    # -- recovered nodal fields (roadmap 21.27) ----------------------------------
    def recover_field(self, field: str, document: Optional[str] = None) -> dict:
        """Average a scalar cell field to the nodes.

        Stores ``<field>:nodal`` (average) and ``<field>:jump`` (spread of the
        contributing cells relative to the local scale) as point data in one
        undoable edit, and reports where averaging hides a large jump."""
        import copy

        from .stress_recovery import discontinuity_index, nodal_average_blocks

        doc = self._require(document)
        mesh = doc.mesh
        if field not in mesh.cell_data:
            raise KeyError(f"no cell field {field!r}")
        values = [np.asarray(v, float) for v in mesh.cell_data[field]]
        if any(v.ndim != 1 for v in values):
            raise ValueError("only scalar cell fields can be averaged")
        n = len(mesh.points)
        nodal, spread = nodal_average_blocks([b.data for b in mesh.cells], values, n)
        jump = np.full(n, np.nan)
        used = np.isfinite(nodal)
        if used.any():
            jump[used] = discontinuity_index(spread[used], nodal[used])
        out = copy.deepcopy(mesh)
        out.point_data[f"{field}:nodal"] = nodal
        out.point_data[f"{field}:jump"] = jump
        self._replace(doc, out, label="recover nodal field")
        flagged = np.flatnonzero(np.nan_to_num(jump) > 0.5)
        return dict(
            nodes=int(used.sum()),
            unused=int((~used).sum()),
            max_jump=float(np.nanmax(jump)) if used.any() else 0.0,
            flagged=flagged.tolist(),
        )

    # -- surface idealisation: seams and sewing (roadmap 21.8) ---------------------
    SEAM_LIMIT = 5000

    def find_seams(self, tolerance: float, document: Optional[str] = None) -> list:
        """Node pairs closer than ``tolerance`` yet not coincident."""
        from .idealisation import gaps

        pts = np.asarray(self._require(document).mesh.points, float)
        if len(pts) > self.SEAM_LIMIT:
            raise ValueError(
                f"seam search is limited to {self.SEAM_LIMIT} nodes ({len(pts)} here)"
            )
        return gaps(pts, tolerance)

    def sew_document(self, tolerance: float, document: Optional[str] = None) -> dict:
        """Merge nodes within ``tolerance``; drop cells that collapse.

        Point data follows the surviving nodes and cell data the surviving
        cells. The edit is undoable."""
        import copy

        from .idealisation import sew

        doc = self._require(document)
        mesh = doc.mesh
        pts = np.asarray(mesh.points, float)
        if len(pts) > self.SEAM_LIMIT:
            raise ValueError(
                f"sewing is limited to {self.SEAM_LIMIT} nodes ({len(pts)} here)"
            )
        rep = sew(pts, tolerance)
        keep = np.flatnonzero(rep == np.arange(len(pts)))
        new_index = np.full(len(pts), -1, int)
        new_index[keep] = np.arange(len(keep))
        merged = len(pts) - len(keep)
        out = copy.deepcopy(mesh)
        out.points = pts[keep]
        for name, arr in list(mesh.point_data.items()):
            out.point_data[name] = np.asarray(arr)[keep]
        dropped, blocks = 0, []
        for b, block in enumerate(mesh.cells):
            data = new_index[rep[np.asarray(block.data)]]
            ok = np.array([len(set(r)) == len(r) for r in data.tolist()], bool)
            dropped += int((~ok).sum())
            blocks.append((block.type, data[ok]))
            for name, arrays in mesh.cell_data.items():
                out.cell_data[name][b] = np.asarray(arrays[b])[ok]
        out.cells = [
            type(c)(t, d, getattr(c, "tags", None))
            for c, (t, d) in zip(out.cells, blocks)
        ]
        if merged:
            self._replace(doc, out, label="sew nodes")
        return dict(merged=merged, dropped_cells=dropped, nodes=len(keep))

    def extract_midsurface(
        self,
        top: str,
        bottom: str,
        name: str = "midsurface",
        nearest: bool = False,
        surface: bool = False,
    ) -> dict:
        """Midsurface of two matched faces (same node count and connectivity).

        Adds a document with the node-wise midpoints, the top face's cells and
        the local thickness as point data ``thickness``. With ``nearest`` the
        bottom face may differ in nodes and connectivity: each top node is
        paired with the closest bottom node (the thickness is then a distance
        to the other face's nodes, not to its surface). With ``surface`` the
        partner of each top node is the closest point on the bottom face's
        triangles (quads are split), so the thickness is the true distance to
        the other surface; it needs triangle or quad cells on the bottom."""
        import copy

        from .idealisation import midsurface

        a, b = self._require(top).mesh, self._require(bottom).mesh
        pa, pb = np.asarray(a.points, float), np.asarray(b.points, float)
        if surface:
            from .idealisation import closest_on_triangles

            if pa.shape[1] != 3 or pb.shape[1] != 3:
                raise ValueError("surface pairing needs 3-D points")
            tris = []
            for block in b.cells:
                data = np.asarray(block.data, dtype=np.int64)
                if block.type == "triangle":
                    tris.extend(pb[data])
                elif block.type == "quad":
                    tris.extend(pb[data[:, [0, 1, 2]]])
                    tris.extend(pb[data[:, [0, 2, 3]]])
            if not tris:
                raise ValueError("the bottom face needs triangle or quad cells")
            pb, _ = closest_on_triangles(pa, np.array(tris))
            nearest = True
        elif nearest:
            if pa.shape[1] != pb.shape[1] or not len(pb):
                raise ValueError("faces need points of the same dimension")
            pb = pb[
                np.concatenate(
                    [
                        np.argmin(
                            np.linalg.norm(pb[None] - pa[i : i + 256, None], axis=2),
                            axis=1,
                        )
                        for i in range(0, len(pa), 256)
                    ]
                )
            ]
        if pa.shape != pb.shape:
            raise ValueError(
                f"faces need matching points ({len(pa)} and {len(pb)} nodes)"
            )
        same = (
            nearest
            or len(a.cells) == len(b.cells)
            and all(
                x.type == y.type and np.array_equal(x.data, y.data)
                for x, y in zip(a.cells, b.cells)
            )
        )
        if not same:
            raise ValueError("faces need identical connectivity")
        mid, thickness = midsurface(pa, pb)
        out = copy.deepcopy(a)
        out.points = mid
        out.point_data = {"thickness": thickness}
        out.cell_data = {}
        doc = self.add(out, name)
        return dict(
            document=doc,
            minimum=float(thickness.min()),
            maximum=float(thickness.max()),
            mean=float(thickness.mean()),
        )

    # -- section drawings (roadmap 21.11) -----------------------------------------
    def section_view(self, origin, normal, document: Optional[str] = None):
        """Segments (``(n, 2, 2)``, in-plane coordinates) where a plane cuts the
        document's surface cells."""
        from .section_drawing import section_segments

        doc = self._require(document)
        rings = []
        for block in doc.mesh.cells:
            if block.dim == 2:
                rings.extend(np.asarray(block.data).tolist())
        return section_segments(doc.mesh.points, rings, origin, normal)

    # -- size fields (roadmap 21.12) ---------------------------------------------
    def evaluate_size_field(
        self,
        sources,
        background: float,
        document: Optional[str] = None,
        attach: bool = False,
    ) -> dict:
        """Evaluate a size field at the document's nodes.

        Returns the size range, the worst gradation across cell edges and a
        rough cell estimate from the bounding box. ``attach`` stores the sizes
        as point data ``size_field`` (undoable like any other edit)."""
        from . import size_field as sf

        doc = self._require(document)
        pts = np.asarray(doc.mesh.points, float)
        pts3 = np.zeros((len(pts), 3))
        pts3[:, : pts.shape[1]] = pts
        sizes = sf.evaluate(sources, pts3, background)
        edges = set()
        for block in doc.mesh.cells:
            data = np.asarray(block.data)
            if data.ndim != 2 or data.shape[1] < 2:
                continue
            for a, b in zip(data.T, np.roll(data, -1, axis=1).T):
                edges.update(
                    (min(i, j), max(i, j)) for i, j in zip(a.tolist(), b.tolist())
                )
        edges = np.array(sorted(edges), int).reshape(-1, 2)
        extent = pts3.max(axis=0) - pts3.min(axis=0)
        dim = 3 if extent[2] > 1e-12 * max(extent.max(), 1.0) else 2
        volume = float(np.prod(extent[:dim])) if len(pts) else 0.0
        report = dict(
            minimum=float(sizes.min()),
            maximum=float(sizes.max()),
            gradation=sf.gradation(sizes, edges) if len(edges) else 1.0,
            cells=sf.estimated_cells(sizes, volume, dim),
            sizes=sizes,
        )
        if attach:
            import copy

            mesh = copy.deepcopy(doc.mesh)
            mesh.point_data["size_field"] = sizes
            self._replace(doc, mesh, label="attach size field")
        return report

    def export_size_field(
        self,
        path,
        sources,
        background: float,
        document: Optional[str] = None,
    ) -> dict:
        """Write the document and its size field for an external mesher.

        The mesh goes to ``path`` (a ``.mesh`` or ``.meshb`` file) and the
        sizes at its nodes to the Medit solution file beside it (``.sol`` or
        ``.solb``), the pair MMG reads as a size map with ``-sol``. Only the
        size field is written, never the mesh's other point data; the open
        document is not changed. Returns ``{"mesh": path, "sol": path,
        "minimum", "maximum"}``."""
        import copy
        from pathlib import Path

        import meshioplusplus as mio

        path = Path(path)
        if path.suffix not in (".mesh", ".meshb"):
            raise ValueError("write a .mesh or .meshb file")
        rep = self.evaluate_size_field(sources, background, document)
        doc = self._require(document)
        mesh = copy.deepcopy(doc.mesh)
        mesh.point_data = {"size_field": np.asarray(rep["sizes"], float)}
        mesh.cell_data = {}
        mio.write(str(path), mesh, sol=True)
        sol = path.with_suffix(".sol" if path.suffix == ".mesh" else ".solb")
        return {
            "mesh": str(path),
            "sol": str(sol),
            "minimum": rep["minimum"],
            "maximum": rep["maximum"],
        }

    @staticmethod
    def _size_field_cells(mesh, sources, background):
        """Cells a triangle surface or tetrahedral volume would have at the
        size field: ``(want, have, solid)``. Every cell wants a share of
        ``measure / (reference measure * size**d)``, the reference being the
        equilateral triangle or regular tetrahedron of the field's size at its
        centroid."""
        from . import size_field as sf

        kinds = {b.type for b in mesh.cells}
        if kinds == {"triangle"}:
            solid = False
        elif kinds == {"tetra"}:
            solid = True
        else:
            raise ValueError(
                "only triangle surfaces or tetrahedral volumes follow a size field"
            )
        pts = np.asarray(mesh.points, float)
        pts3 = np.zeros((len(pts), 3))
        pts3[:, : pts.shape[1]] = pts
        want, have = 0.0, 0
        for block in mesh.cells:
            cell = pts3[np.asarray(block.data)]
            if solid:
                measure = (
                    np.abs(
                        np.einsum(
                            "ij,ij->i",
                            cell[:, 1] - cell[:, 0],
                            np.cross(cell[:, 2] - cell[:, 0], cell[:, 3] - cell[:, 0]),
                        )
                    )
                    / 6.0
                )
                ideal = np.sqrt(2) / 12
                power = 3
            else:
                measure = 0.5 * np.linalg.norm(
                    np.cross(cell[:, 1] - cell[:, 0], cell[:, 2] - cell[:, 0]), axis=1
                )
                ideal = np.sqrt(3) / 4
                power = 2
            size = sf.evaluate(sources, cell.mean(axis=1), background)
            want += float((measure / (ideal * size**power)).sum())
            have += len(block.data)
        return want, have, solid

    def coarsen_to_size_field(
        self, sources, background: float, document: Optional[str] = None
    ) -> dict:
        """Decimate a triangle surface or a tetrahedral volume towards the
        size field.

        Every cell wants a share of ``measure / (reference measure * size**d)``
        cells: the area of an equilateral triangle (``sqrt(3)/4 * s**2``) or the
        volume of a regular tetrahedron (``sqrt(2)/12 * s**3``) of the field's
        size at its centroid; their sum is the target for ``mio.decimate`` or
        ``mio.decimate_volume``. A mesh already coarser than the field is left
        alone. One undoable edit; returns the counts and the target."""
        import meshioplusplus as mio

        doc = self._require(document)
        mesh = doc.mesh
        want, have, solid = self._size_field_cells(mesh, sources, background)
        target = max(4, int(round(want)))
        if target >= have:
            return dict(before=have, after=have, target=target)
        if solid:
            out = mio.decimate_volume(mesh, target_cells=target)
        else:
            out = mio.decimate(mesh, target_faces=target)
        self._replace(doc, out, label="coarsen to size field")
        return dict(
            before=have, after=sum(len(b.data) for b in out.cells), target=target
        )

    def remesh_to_size_field(
        self, sources, background: float, document: Optional[str] = None
    ) -> dict:
        """Remesh a triangle surface or tetrahedral volume to the size field.

        The cells the field asks for (see :meth:`coarsen_to_size_field`) give
        a surface about half as many vertices for ``mio.remesh`` and, for a
        volume, the mean edge length of the field at the cell centroids for
        ``mio.remesh_volume``; unlike coarsening it can also make the mesh
        finer. One undoable edit; returns the counts and the target."""
        import meshioplusplus as mio

        doc = self._require(document)
        mesh = doc.mesh
        want, have, solid = self._size_field_cells(mesh, sources, background)
        target = max(4, int(round(want)))
        if solid:
            pts = np.asarray(mesh.points, float)
            volume = 0.0
            for block in mesh.cells:
                c = pts[np.asarray(block.data)]
                volume += float(
                    np.abs(
                        np.einsum(
                            "ij,ij->i",
                            c[:, 1] - c[:, 0],
                            np.cross(c[:, 2] - c[:, 0], c[:, 3] - c[:, 0]),
                        )
                    ).sum()
                    / 6.0
                )
            size = float(np.cbrt(volume / (max(want, 1e-12) * np.sqrt(2) / 12)))
            out = mio.remesh_volume(mesh, cell_size=size)
        else:
            out = mio.remesh(mesh, max(4, target // 2))
        self._replace(doc, out, label="remesh to size field")
        return dict(
            before=have, after=sum(len(b.data) for b in out.cells), target=target
        )

    def refine_to_size_field(
        self,
        sources,
        background: float,
        max_cycles: int = 3,
        max_cells: int = 2_000_000,
        document: Optional[str] = None,
    ) -> dict:
        """Refine the cells longer than the size field asks for.

        Each cycle compares a cell's mean edge length with the field at its
        centroid and refines the larger ones (``mio.refine(cells=...)``). It
        stops when no cell is too long, after ``max_cycles`` or before the mesh
        would pass ``max_cells``; the whole run is one undoable edit. Returns
        the per-cycle ``history`` of ``(cells refined, cells after)``."""
        import meshioplusplus as mio

        from . import size_field as sf

        doc = self._require(document)
        mesh = doc.mesh
        start = sum(len(b.data) for b in mesh.cells)
        history = []
        for _ in range(int(max_cycles)):
            flat, wanted = 0, []
            for block in mesh.cells:
                data = np.asarray(block.data)
                if data.ndim != 2 or data.shape[1] < 2:
                    flat += len(data)
                    continue
                pts = np.asarray(mesh.points, float)
                pts3 = np.zeros((len(pts), 3))
                pts3[:, : pts.shape[1]] = pts
                corners = pts3[data]
                length = np.linalg.norm(
                    corners - np.roll(corners, -1, axis=1), axis=2
                ).mean(axis=1)
                size = sf.evaluate(sources, corners.mean(axis=1), background)
                wanted.extend((flat + np.nonzero(length > size * 1.0001)[0]).tolist())
                flat += len(data)
            total = sum(len(b.data) for b in mesh.cells)
            if not wanted or total * 2 > max_cells:
                break
            mesh = mio.refine(mesh, cells=np.asarray(wanted, int))
            history.append((len(wanted), sum(len(b.data) for b in mesh.cells)))
        if history:
            self._replace(doc, mesh, label="refine to size field")
        return dict(
            before=start,
            after=sum(len(b.data) for b in mesh.cells),
            history=history,
        )

    def assign_fibre_directions(
        self,
        reference,
        angle_deg: float = 0.0,
        name: str = "fibre_direction",
        document: Optional[str] = None,
        axis=None,
        expressions=None,
        samples=None,
    ) -> dict:
        """Store a material direction on every surface cell (undoable).

        ``expressions`` (three, in the centroid coordinates x, y, z) give a
        spatially varying reference instead, and ``samples`` (rows of x y z dx
        dy dz) interpolate sampled directions.

        ``axis`` (point, direction) makes the field circle that axis instead
        of using the single ``reference`` vector.

        The reference vector is projected into each cell's plane and rotated
        by ``angle_deg``; the result is cell data ``name`` (one 3-vector per
        cell, zero on blocks without surface cells)."""
        import copy

        from .orientation import (
            circumferential_reference,
            expression_reference,
            fibre_directions,
            table_reference,
        )

        doc = self._require(document)
        out = copy.deepcopy(doc.mesh)
        pts = np.asarray(out.points, float)
        if pts.shape[1] != 3:
            raise ValueError("fibre directions need 3-D points")
        blocks, fallback, covered = [], 0, 0
        for block in out.cells:
            data = np.asarray(block.data)
            if block.dim == 2 and data.ndim == 2 and data.shape[1] >= 3:
                if samples is not None:
                    ref = table_reference(pts, data, samples)
                elif expressions is not None:
                    ref = expression_reference(pts, data, expressions)
                elif axis is None:
                    ref = reference
                else:
                    ref = circumferential_reference(pts, data, axis[0], axis[1])
                d, n_fallback = fibre_directions(pts, data, ref, angle_deg)
                fallback += n_fallback
                covered += len(d)
            else:
                d = np.zeros((len(data), 3))
            blocks.append(d)
        if not covered:
            raise ValueError("the document has no surface cells")
        out.cell_data[name] = blocks
        self._replace(doc, out, label="assign fibre directions")
        return dict(cells=covered, fallback=fallback)

    # -- fitted materials (roadmap 21.18) ---------------------------------------------
    def add_fitted_material(
        self,
        name: str,
        modulus: float,
        yield_stress: float,
        hardening: float = 0.0,
        poisson: Optional[float] = None,
        density: Optional[float] = None,
        temperature_tables: Optional[dict] = None,
    ):
        """Put a bilinear elastic-plastic material into the current problem.

        ``name`` replaces a material of the same name; the problem is marked
        for revalidation. Returns the material."""
        from .problem import Material

        problem = self._require_problem()
        if not name.strip():
            raise ValueError("the material needs a name")
        if modulus <= 0 or yield_stress <= 0 or hardening < 0:
            raise ValueError(
                "modulus and yield stress must be positive, hardening not negative"
            )
        props = {
            "YOUNG_MODULUS": float(modulus),
            "YIELD_STRESS": float(yield_stress),
            "ISOTROPIC_HARDENING_MODULUS": float(hardening),
        }
        if poisson is not None:
            props["POISSON_RATIO"] = float(poisson)
        if density is not None:
            props["DENSITY"] = float(density)
        mat = Material(
            name.strip(),
            provenance="fitted from curve",
            properties=props,
            temperature_tables={
                k: [tuple(p) for p in v] for k, v in (temperature_tables or {}).items()
            },
        )
        errors = mat.validate()
        if errors:
            raise ValueError("; ".join(errors))
        problem.materials[mat.name] = mat
        self.set_problem(problem)
        return mat

    # -- acceptance criteria (roadmap 21.16) ------------------------------------
    def acceptance_metrics(self, document: Optional[str] = None) -> dict:
        """Per-cell quality arrays of a document, keyed by metric name."""
        import meshioplusplus as mio

        doc = self._require(document)
        overlay = mio.attach_quality(doc.mesh)
        out = {}
        for key, blocks in overlay.cell_data.items():
            if key.startswith("quality:") and len(blocks) == len(overlay.cells):
                out[key.split(":", 1)[1]] = np.concatenate(
                    [np.asarray(b, float).reshape(-1) for b in blocks]
                )
        return out

    def check_acceptance(self, criteria, document: Optional[str] = None):
        """``(report, accepted)`` of ``criteria`` against the document."""
        from .acceptance import check

        return check(criteria, self.acceptance_metrics(document))

    def classify_seeds(self, seeds, documents=None, tolerance: float = 1e-9) -> dict:
        """Say whether each seed point lies inside the combined shell of the
        open surface documents.

        ``seeds`` is a list of 3-vectors. The shell must be watertight: when
        it has leaks the answer is returned with ``watertight`` false and the
        number of leaks, because a ray count means nothing across a hole."""
        from . import shared_topology as st

        names = sorted(documents or self.documents)
        parts = {n: np.asarray(self.documents[n].mesh.points, float) for n in names}
        points, maps = st.merge_nodes(parts, tolerance)
        faces = {}
        for n in names:
            rows = []
            for block in self.documents[n].mesh.cells:
                if block.dim == 2:
                    rows.extend(
                        tuple(int(i) for i in r) for r in np.asarray(block.data)
                    )
            faces[n] = rows
        leaks = st.leak_groups(st.open_edges(faces, maps))
        pts3 = np.zeros((len(points), 3))
        pts3[:, : np.asarray(points).shape[1]] = points
        # Faces shared by two parts are interior walls, not part of the shell.
        owner = st.shared_faces(faces, maps)
        tris = st.triangulate(
            [
                tuple(int(i) for i in maps[n][list(f)])
                for n in names
                for f in faces[n]
                if st.face_key(maps[n][list(f)]) not in owner
            ]
        )
        inside = [
            st.point_in_shell(pts3, tris, np.asarray(x, float)) if tris else False
            for x in seeds
        ]
        # The leak a seed most likely escapes through: the smallest opening
        # among those nearest to it (edge count breaks ties by size).
        suspect = []
        for x in seeds:
            best = None
            for k, g in enumerate(leaks):
                nodes = pts3[g["nodes"]]
                dist = float(np.linalg.norm(nodes - np.asarray(x, float), axis=1).min())
                key = (round(dist, 9), len(g["edges"]))
                if best is None or key < best[0]:
                    best = (key, k, nodes.mean(axis=0).tolist(), dist)
            suspect.append(
                None
                if best is None
                else dict(
                    leak=best[1],
                    centre=best[2],
                    distance=best[3],
                    path=st.leak_path(pts3, x, best[2]).tolist(),
                )
            )
        return dict(
            inside=inside, watertight=not leaks, leaks=len(leaks), suspect=suspect
        )

    def _leak_groups(self, documents=None, tolerance: float = 1e-9):
        """Merged node coordinates (3-D) and the hole groups of the shell."""
        from . import shared_topology as st

        names = sorted(documents or self.documents)
        parts = {n: np.asarray(self.documents[n].mesh.points, float) for n in names}
        points, maps = st.merge_nodes(parts, tolerance)
        faces = {
            n: [
                tuple(int(i) for i in r)
                for b in self.documents[n].mesh.cells
                if b.dim == 2
                for r in np.asarray(b.data)
            ]
            for n in names
        }
        groups = st.leak_groups(st.open_edges(faces, maps))
        pts3 = np.zeros((len(points), 3))
        pts3[:, : np.asarray(points).shape[1]] = points
        return pts3, groups

    def nearest_leak(self, point, documents=None, tolerance: float = 1e-9):
        """The hole of the shell closest to ``point``: ``(index, distance)``
        with the index in the report's order (the one ``cap_leaks`` takes), or
        ``None`` when the shell has no hole."""
        pts3, groups = self._leak_groups(documents, tolerance)
        if not groups:
            return None
        x = np.zeros(3)
        x[: len(np.ravel(point))] = np.ravel(point)[:3]
        best = None
        for k, g in enumerate(groups):
            d = float(np.linalg.norm(pts3[g["nodes"]] - x, axis=1).min())
            if best is None or d < best[1]:
                best = (k, d)
        return best

    def cap_leaks(self, leaks=None, documents=None, tolerance: float = 1e-9):
        """Cap the shell's holes with temporary fans in a new document.

        ``leaks`` picks holes by index in the report's order (all when
        ``None``). The caps live in their own document ``caps`` so closing it
        takes them away; with it the shell is watertight. Returns the number
        of caps and the name, or ``None`` when nothing leaks."""
        import meshioplusplus as mio

        from . import shared_topology as st

        pts3, groups = self._leak_groups(documents, tolerance)
        chosen = range(len(groups)) if leaks is None else leaks
        all_pts, all_tris = [], []
        for k in chosen:
            cp, ct = st.cap_triangles(pts3, groups[int(k)]["edges"])
            base = sum(len(a) for a in all_pts)
            all_pts.append(cp)
            all_tris.extend(tuple(base + i for i in t) for t in ct)
        if not all_tris:
            return None
        mesh = mio.Mesh(np.vstack(all_pts), [("triangle", np.array(all_tris, int))])
        doc = self.add(mesh, "caps")
        return dict(caps=len(list(chosen)), document=doc.name if doc else "caps")

    def preview_cavities(self, seeds, documents=None, tolerance: float = 1e-9) -> dict:
        """The cavity each seed would keep: the innermost closed shell that
        encloses it.

        Returns ``shells`` (shell count), ``kept`` (per seed the label of its
        innermost shell, ``None`` outside everything), ``enclosing`` (every
        shell around it), ``voids`` (shells inside another that no seed
        reaches: trapped) and ``edges``/``points`` to draw the kept shells."""
        from . import shared_topology as st

        names = sorted(documents or self.documents)
        parts = {n: np.asarray(self.documents[n].mesh.points, float) for n in names}
        points, maps = st.merge_nodes(parts, tolerance)
        rows = []
        for n in names:
            for block in self.documents[n].mesh.cells:
                if block.dim == 2:
                    rows.extend(
                        tuple(int(i) for i in maps[n][[int(j) for j in r]])
                        for r in np.asarray(block.data)
                    )
        pts3 = np.zeros((len(points), 3))
        pts3[:, : np.asarray(points).shape[1]] = points
        tris = np.asarray(st.triangulate(rows), int).reshape(-1, 3)
        if not len(tris):
            return dict(
                shells=0,
                kept=[None] * len(seeds),
                enclosing=[[]] * len(seeds),
                points=[],
                edges=[],
            )
        labels = st.shell_components(tris)
        found = st.cavity_shells(pts3, tris, seeds)
        kept = [f[-1][0] if f else None for f in found]
        nested = st.nested_shells(pts3, tris)
        reached = {e[0] for f in found for e in f}
        # A shell inside another that no seed reaches is a trapped void.
        voids = sorted({i for i, _ in nested if i not in reached})
        keep = sorted({k for k in kept if k is not None})
        edges = set()
        for k in keep:
            for a, b, c in tris[labels == k]:
                for u, v in ((a, b), (b, c), (c, a)):
                    edges.add((min(int(u), int(v)), max(int(u), int(v))))
        used = sorted({i for e in edges for i in e})
        index = {n: k for k, n in enumerate(used)}
        return dict(
            shells=int(labels.max()) + 1,
            nested=[list(e) for e in nested],
            voids=voids,
            kept=kept,
            enclosing=[[e[0] for e in f] for f in found],
            points=pts3[used].tolist(),
            edges=[[index[a], index[b]] for a, b in sorted(edges)],
        )

    def remesh_volume(
        self,
        cell_size: float,
        document: Optional[str] = None,
        method: str = "stuffing",
    ) -> dict:
        """Retetrahedralise the document's volume at ``cell_size`` (the mesh's
        boundary is kept as the domain) as one undoable edit; returns the cell
        counts and the shortest bounding-box side in cells, so a size that is
        too coarse for the part can be noticed. ``method`` is
        :func:`meshioplusplus.remesh_volume`'s: ``"stuffing"``
        (bounded dihedral angles) or ``"cut"``."""
        import meshioplusplus as mio

        if not cell_size > 0:
            raise ValueError("the cell size must be positive")
        doc = self._require(document)
        before = sum(len(b.data) for b in doc.mesh.cells)
        span = np.ptp(np.asarray(doc.mesh.points, float), axis=0)
        cells_across = float(span[span > 0].min() / cell_size) if span.any() else 0.0
        out = mio.remesh_volume(doc.mesh, cell_size=float(cell_size), method=method)
        self._replace(doc, out, label="remesh volume")
        return dict(
            before=before,
            after=sum(len(b.data) for b in out.cells),
            cells_across=cells_across,
        )

    def remesh_surface(
        self,
        num_clusters: int,
        document: Optional[str] = None,
        gradation: float = 0.0,
    ) -> dict:
        """Remesh the document's surface to about ``num_clusters`` vertices
        (ACVD clustering) as one undoable edit; returns the cell counts.
        ``gradation`` above zero grades the cluster size with curvature."""
        import meshioplusplus as mio

        doc = self._require(document)
        before = sum(len(b.data) for b in doc.mesh.cells)
        out = mio.remesh(doc.mesh, int(num_clusters), gradation=float(gradation))
        self._replace(doc, out, label="remesh surface")
        return dict(before=before, after=sum(len(b.data) for b in out.cells))

    def adapt_to_criteria(
        self, criteria, max_cycles: int = 3, document: Optional[str] = None
    ) -> dict:
        """Refine the cells that break ``criteria`` until the mesh is accepted,
        stops improving or ``max_cycles`` is reached (one undoable edit).

        Returns the per-cycle ``history`` and the final ``accepted`` flag."""
        import meshioplusplus as mio

        from .acceptance import adapt_loop

        doc = self._require(document)

        def measure(mesh):
            overlay = mio.attach_quality(mesh)
            return {
                key.split(":", 1)[1]: np.concatenate(
                    [np.asarray(b, float).reshape(-1) for b in blocks]
                )
                for key, blocks in overlay.cell_data.items()
                if key.startswith("quality:") and len(blocks) == len(overlay.cells)
            }

        mesh, history = adapt_loop(
            doc.mesh,
            criteria,
            measure,
            lambda m, cells: mio.refine(m, cells=cells),
            max_cycles=max_cycles,
        )
        if len(history) > 1:
            self._replace(doc, mesh, label="adapt to acceptance criteria")
        return dict(history=history, accepted=history[-1]["accepted"])

    # -- 18.4 problem & Kratos export -----------------------------------------
    def set_problem(self, problem) -> None:
        self.problem = problem
        if self.problem is not None:
            self.problem.stale = False
        self._emit("problem", self.active)

    def _require_problem(self):
        if self.problem is None:
            raise RuntimeError(
                "no problem definition: start one with session.new_problem(...)"
            )
        return self.problem

    def new_problem(
        self,
        problem_type: str = "linear_elasticity",
        *,
        name: str = "Study",
        length_unit: str = "m",
        force_unit: str = "N",
        time_unit: str = "s",
    ):
        """Start a problem definition (replacing any), with its default stages."""
        from .problem import ProblemDefinition

        problem = ProblemDefinition(
            name=name,
            problem_type=problem_type,
            length_unit=length_unit,
            force_unit=force_unit,
            time_unit=time_unit,
        )
        self.set_problem(problem)
        return problem

    def add_material(self, name: str, properties: Optional[dict] = None, **kwargs):
        """Add a case material: a copy of the library's ``name`` when
        ``properties`` is omitted, otherwise a user material with them."""
        from .problem import Material, MaterialLibrary

        problem = self._require_problem()
        if properties is None:
            material = problem.add_material_from_library(MaterialLibrary(), name)
        else:
            material = Material(
                name=name,
                provenance=kwargs.pop("provenance", "user"),
                properties={k: float(v) for k, v in properties.items()},
                **kwargs,
            )
            errors = material.validate()
            if errors:
                raise ValueError("; ".join(errors))
            problem.materials[name] = material
        self._emit("problem", self.active)
        return material

    def assign_section(
        self,
        region: str,
        material: str,
        *,
        section_type: str = "solid",
        thickness: Optional[float] = None,
        property_id: Optional[int] = None,
        priority: int = 0,
    ):
        """Assign ``material`` (a case material) to the cells of ``region``."""
        from .problem import SectionAssignment

        problem = self._require_problem()
        if not region:
            raise ValueError("a section needs a region")
        if material not in problem.materials:
            raise KeyError(f"no case material {material!r}: add it first")
        if section_type not in ("solid", "shell", "beam"):
            raise ValueError("section_type must be 'solid', 'shell' or 'beam'")
        if property_id is None:
            property_id = 1 + max((s.property_id for s in problem.sections), default=0)
        section = SectionAssignment(
            property_id=int(property_id),
            region=region,
            material=material,
            section_type=section_type,
            thickness=None if thickness is None else float(thickness),
            priority=int(priority),
        )
        problem.assign_section(section)
        self._emit("problem", self.active)
        return section

    def add_condition(
        self,
        name: str,
        kind: str,
        region: str,
        value,
        *,
        distribution: str = "traction",
        stage: Optional[str] = None,
        unit: str = "",
    ):
        """Add a boundary condition or load on ``region`` (replacing one of
        the same ``name``)."""
        from .problem import BUILTIN_PROBLEM_TYPES, BoundaryCondition

        problem = self._require_problem()
        if not name or not region:
            raise ValueError("a condition needs a name and a region")
        supported = BUILTIN_PROBLEM_TYPES[problem.problem_type].supported_conditions
        if kind not in supported:
            raise ValueError(
                f"{problem.problem_type} takes conditions {supported}, not {kind!r}"
            )
        if distribution not in ("traction", "total_force"):
            raise ValueError("distribution must be 'traction' or 'total_force'")
        bc = BoundaryCondition(
            name=name,
            kind=kind,
            region=region,
            value=list(value) if isinstance(value, tuple) else value,
            stage=stage,
            distribution=distribution,
            unit=unit,
        )
        problem.conditions = [c for c in problem.conditions if c.name != name]
        problem.add_condition(bc)
        self._emit("problem", self.active)
        return bc

    def remove_problem_item(self, kind: str, name) -> None:
        """Remove a ``"material"``, ``"section"`` (by property id) or
        ``"condition"`` from the problem definition."""
        problem = self._require_problem()
        if kind == "material":
            if name not in problem.materials:
                raise KeyError(f"no case material {name!r}")
            del problem.materials[name]
        elif kind == "section":
            before = len(problem.sections)
            problem.sections = [
                s for s in problem.sections if s.property_id != int(name)
            ]
            if len(problem.sections) == before:
                raise KeyError(f"no section with property id {name!r}")
        elif kind == "condition":
            before = len(problem.conditions)
            problem.conditions = [c for c in problem.conditions if c.name != name]
            if len(problem.conditions) == before:
                raise KeyError(f"no condition named {name!r}")
        else:
            raise ValueError("kind must be 'material', 'section' or 'condition'")
        self._emit("problem", self.active)

    def region_names(self, document: Optional[str] = None) -> list[str]:
        """Named regions, cell sets and point sets of a document: the names
        sections and conditions can refer to."""
        from .history import _region_names

        mesh = self._require(document).mesh
        names = _region_names(mesh)
        names.update((getattr(mesh, "point_sets", None) or {}).keys())
        return sorted(names)

    def export_case(
        self, solver: str, output_dir: str, document: Optional[str] = None, **kwargs
    ):
        """Validate and write a solver case for the problem and a document
        (``solver``: kratos, calculix, abaqus, openfoam, elmer, su2 or febio).
        Returns the :class:`~.solver_export.ExportReport`."""
        from .multi_solver_export import export_solver_case

        problem = self._require_problem()
        doc = self._require(document)
        report = export_solver_case(solver, doc.mesh, problem, output_dir, **kwargs)
        self.last_result = report
        return report

    def import_case(self, path: str, solver: Optional[str] = None, name=None):
        """Read a Kratos case (folder or ``ProjectParameters.json``) or a
        CalculiX/Abaqus ``.inp`` back: its mesh becomes a new document and its
        setup the problem definition. Returns the import's warnings."""
        from .solver_import import import_calculix_case, import_kratos_case

        if solver is None:
            solver = "calculix" if str(path).lower().endswith(".inp") else "kratos"
        importers = {
            "kratos": import_kratos_case,
            "calculix": import_calculix_case,
            "abaqus": import_calculix_case,
        }
        if solver not in importers:
            raise ValueError(
                f"cannot import {solver!r} cases; choose from {sorted(importers)}"
            )
        case = importers[solver](path)
        self.add(case.mesh, name or Path(str(path)).stem or solver, source=None)
        self.set_problem(case.problem)
        if case.warnings:
            self.last_result = list(case.warnings)
            self._emit("result", self.active)
        return list(case.warnings)

    def preflight(self, document: Optional[str] = None, **kwargs):
        from .solver_export import preflight_case

        if self.problem is None:
            raise RuntimeError("no problem definition attached to session")
        doc = self._require(document)
        issues = preflight_case(doc.mesh, self.problem, **kwargs)
        self.last_preflight = (doc.doc_id, doc.history.current_id, self.problem)
        self._emit("preflight", doc.name)
        return issues

    def export_kratos(self, output_dir: str, document: Optional[str] = None, **kwargs):
        from .solver_export import export_kratos_case

        if self.problem is None:
            raise RuntimeError("no problem definition attached to session")
        doc = self._require(document)
        return export_kratos_case(doc.mesh, self.problem, output_dir, **kwargs)

    # -- 18.6.3 & 18.6.6 calculator & comparison ------------------------------
    def calculate_field(
        self,
        expression: str,
        output_name: str,
        *,
        document: Optional[str] = None,
        attach: bool = True,
        units: Optional[dict] = None,
    ):
        from .calculator import attach_field, evaluate_formula

        doc = self._require(document)
        res = evaluate_formula(
            doc.mesh, expression, output_name=output_name, units=units
        )
        if attach:
            updated = attach_field(doc.mesh, output_name, res.values, res.association)
            self._replace(
                doc,
                updated,
                label=f"calculate:{output_name}",
                operation="calculate_field",
                params={"expression": expression, "output_name": output_name},
            )
        return res

    def reduce_field(
        self,
        field_name: str,
        *,
        region: Optional[str] = None,
        document: Optional[str] = None,
        origin=(0.0, 0.0, 0.0),
    ) -> dict:
        from .calculator import reduce_field

        doc = self._require(document)
        return reduce_field(doc.mesh, field_name, region=region, origin=origin)

    def compare_documents(
        self, baseline: str, candidate: str, field_name: str, **kwargs
    ):
        from .reports import compare_results

        base_doc = self._require(baseline)
        cand_doc = self._require(candidate)
        return compare_results(base_doc.mesh, cand_doc.mesh, field_name, **kwargs)
