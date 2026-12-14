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


@dataclass
class Document:
    """One mesh open in the session."""

    name: str
    mesh: Any
    source: Optional[str] = None
    view: ViewState = field(default_factory=ViewState)
    undo: list = field(default_factory=list)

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
    ``"added"``, ``"changed"``, ``"removed"``, ``"view"`` and ``"active"``.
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

    def save(self, path: str, name: Optional[str] = None, **write_kwargs) -> None:
        """Write a document with :func:`meshioplusplus.write`."""
        mio.write(path, self._require(name).mesh, **write_kwargs)

    def close(self, name: Optional[str] = None) -> None:
        doc = self._require(name)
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
    def set_mesh(self, mesh, name: Optional[str] = None) -> None:
        """Replace a document's mesh, keeping the old one for :meth:`undo`."""
        self._replace(self._require(name), mesh)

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
        result = func(doc.mesh, *args, **kwargs)
        if isinstance(result, mio.Mesh):
            if as_new:
                # The new document is drawn where its source is: hide the source.
                doc.view.visible = False
                self._emit("view", doc.name)
                self.add(result, as_new)
            else:
                self.set_mesh(result, doc.name)
        return result

    def undo(self, name: Optional[str] = None) -> None:
        doc = self._require(name)
        if not doc.undo:
            raise RuntimeError(f"nothing to undo in {doc.name!r}")
        doc.mesh = doc.undo.pop()
        self._emit("changed", doc.name)

    # -- view -----------------------------------------------------------------
    def set_view(self, name: Optional[str] = None, **changes) -> None:
        """Change how a document is drawn (``color_by``, ``kind``, ``show_edges``,
        ``cmap``, ``visible``)."""
        doc = self._require(name)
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
            if key == "kind" and value not in ("volume", "surface"):
                raise ValueError("kind must be 'volume' or 'surface'")
            setattr(doc.view, key, value)
        self._emit("view", doc.name)

    def color_by(self, field_name: Optional[str], name: Optional[str] = None) -> None:
        self.set_view(name, color_by=field_name)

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
