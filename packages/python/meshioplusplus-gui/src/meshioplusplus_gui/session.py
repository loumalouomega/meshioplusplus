"""The GUI's model: documents, view state, the command log and macros.

Nothing here imports Qt or VTK. The window is a *shell* over this module: every
button press becomes a line of Python (``session.apply("remesh", ...)``) that
:meth:`Session.execute` runs in :attr:`Session.namespace`, the same namespace
the IPython console uses. A line that succeeds is appended to
:attr:`Session.log`, so a session can be saved as a macro and replayed without
a window (``meshioplusplus-gui --macro file.py --headless``).

A macro is a plain Python script run in that namespace, where ``session``,
``mio`` (the ``meshioplusplus`` module) and ``np`` are predefined and ``mesh``
is the active document's mesh. Commands a macro runs are not logged one by
one: the log records the ``session.run_macro(...)`` call that ran it.
Rebinding ``mesh`` (``mesh = mio.clean(mesh)``) replaces the active document's
mesh, undoably.
"""

from __future__ import annotations

import os
import threading
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Optional

import numpy as np

import meshioplusplus as mio

#: Header written at the top of a saved macro, so it also runs as a script.
_MACRO_HEADER = (
    "# meshio++ GUI macro. Run it with `%macro run <file>` in the GUI console,\n"
    "# `meshioplusplus-gui --macro <file> --headless`, or from Python with\n"
    "# `Session().run_macro(<file>)`.\n"
)

#: Undo depth per document; meshes can be large, so it is bounded.
UNDO_DEPTH = 8


@dataclass
class ViewState:
    """How a document is drawn. Changed only through :class:`Session` commands."""

    color_by: Optional[str] = None
    kind: str = "volume"  # "volume" or "surface"
    show_edges: bool = False
    cmap: str = "viridis"
    visible: bool = True
    range: Optional[tuple] = None  # fixed colour range (lo, hi); None fits the data
    representation: str = "surface"
    opacity: float = 1.0


@dataclass
class Document:
    """One mesh open in the session."""

    name: str
    mesh: Any
    source: Optional[str] = None
    view: ViewState = field(default_factory=ViewState)
    undo: list = field(default_factory=list)
    #: B-rep faces and edges picked on this document (CAD ids, not cells).
    selection: dict = field(default_factory=lambda: {"faces": set(), "edges": set()})
    #: A transient dataset (``meshioplusplus.TimeSeries``) and its current step.
    series: Any = None
    step: int = 0
    #: Line probes (:class:`~.probe.ProbeSpec`), re-evaluated on each step.
    probes: list = field(default_factory=list)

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
            for p in sorted(d.glob("*.py")):
                found.setdefault(p.stem, p)
    return found


def call_text(target: str, method: str, /, *args, **kwargs) -> str:
    """The Python text of ``target.method(*args, **kwargs)``, from ``repr``s."""
    parts = [repr(a) for a in args] + [f"{k}={v!r}" for k, v in kwargs.items()]
    return f"{target}.{method}({', '.join(parts)})"


class Session:
    """Documents plus the namespace their commands run in.

    Listeners registered with :meth:`subscribe` are called as
    ``listener(event, name)`` after each change, with ``event`` one of
    ``"added"``, ``"changed"``, ``"removed"``, ``"view"``, ``"active"``,
    ``"selection"``, ``"probe"``, ``"progress"`` (see :attr:`progress`) and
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
        self._depth = 0
        self._lock = threading.RLock()
        self._cancel = mio.CancelToken()
        #: The last ``(fraction, stage)`` a running operation reported;
        #: ``fraction < 0`` is indeterminate.
        self.progress = (-1.0, "")
        #: The last non-mesh result of :meth:`apply` (a report, a number).
        self.last_result = None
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

    # -- documents ----------------------------------------------------------
    def document(self, name: Optional[str] = None) -> Optional[Document]:
        name = self.active if name is None else name
        if name is None:
            return None
        try:
            return self.documents[name]
        except KeyError:
            raise KeyError(f"no document named {name!r}") from None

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
        self.documents[doc.name] = doc
        self.active = doc.name
        self._emit("added", doc.name)
        return doc

    def open(self, path: str, name: Optional[str] = None, **read_kwargs) -> Document:
        """Read ``path`` with :func:`meshioplusplus.read` into a new document."""
        mesh = mio.read(path, **read_kwargs)
        return self.add(mesh, name or Path(path).stem, source=str(path))

    def save(self, path: str, document: Optional[str] = None, **write_kwargs) -> None:
        """Write a document with :func:`meshioplusplus.write`."""
        mio.write(path, self._require(document).mesh, **write_kwargs)

    def close(self, document: Optional[str] = None) -> None:
        doc = self._require(document)
        del self.documents[doc.name]
        if self.active == doc.name:
            self.active = next(reversed(self.documents), None)
        self._emit("removed", doc.name)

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

    def _replace(self, doc: Document, mesh) -> None:
        doc.undo.append(doc.mesh)
        del doc.undo[:-UNDO_DEPTH]
        doc.mesh = mesh
        if doc.view.color_by and doc.view.color_by not in doc.field_names():
            doc.view.color_by = None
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
        return self._take(doc, result, as_new)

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
        try:
            with mio.progress_context(self._on_progress, self._cancel):
                return func(*args, **kwargs)
        finally:
            self.progress = (1.0, "")
            self._emit("progress", None)

    def _on_progress(self, fraction, stage):
        self.progress = (float(fraction), str(stage))
        self._emit("progress", None)
        return None

    def cancel(self) -> None:
        """Ask the running operation to stop (safe from any thread)."""
        self._cancel.cancel()

    def _take(self, doc: Document, result, as_new):
        if isinstance(result, tuple) and result and isinstance(result[0], mio.Mesh):
            mesh, rest = result[0], result[1:]  # (mesh, report) with return_report
            self._take(doc, mesh, as_new)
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
                self.set_mesh(result, doc.name)
        else:
            self.last_result = result
            self._emit("result", doc.name)
        return result

    def undo(self, document: Optional[str] = None) -> None:
        doc = self._require(document)
        if not doc.undo:
            raise RuntimeError(f"nothing to undo in {doc.name!r}")
        doc.mesh = doc.undo.pop()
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
        ``cmap``, ``visible``, ``range``, ``representation``, ``opacity``)."""
        doc = self._require(document)
        for key, value in changes.items():
            if not hasattr(doc.view, key):
                raise TypeError(f"unknown view setting {key!r}")
            if (
                key == "color_by"
                and value is not None
                and value not in doc.field_names()
            ):
                raise ValueError(
                    f"{doc.name!r} has no field {value!r} (have {doc.field_names()})"
                )
            if key == "representation" and value not in (
                "surface",
                "wireframe",
                "points",
            ):
                raise ValueError("representation must be surface, wireframe or points")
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
            setattr(doc.view, key, value)
        self._emit("view", doc.name)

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
        _, doc.mesh = doc.series[step]
        doc.step = step % n
        if doc.view.color_by and doc.view.color_by not in doc.field_names():
            doc.view.color_by = None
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

    def clear_probes(self, document: Optional[str] = None) -> None:
        doc = self._require(document)
        doc.probes.clear()
        self._emit("probe", doc.name)

    # -- pipeline export ----------------------------------------------------------
    def export_pipeline(self, path: str, input_path=None, output_path=None) -> dict:
        """Write the log as a settings pipeline (``meshioplusplus.run_pipeline``);
        raises ``ValueError`` naming the first line a pipeline cannot replay."""
        import json

        from .operations import pipeline_document

        doc = pipeline_document(self.log, input_path, output_path)
        Path(path).write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
        return doc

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
        body = "\n".join(self.log)
        Path(path).write_text(
            _MACRO_HEADER + "\n" + body + ("\n" if body else ""), encoding="utf-8"
        )
