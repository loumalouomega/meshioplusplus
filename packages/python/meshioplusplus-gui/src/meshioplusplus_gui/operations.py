"""What the GUI knows about operations: forms and pipeline export. No Qt.

The source of truth is the public API itself. An *operation* is a function in
``meshioplusplus.__all__`` whose first parameter is ``mesh``; its form is
derived from ``inspect.signature`` (kinds from annotations or defaults) and
its docstring (``:param x:`` or numpy-style ``x :`` help, and the quoted
choices that help lists). A new operation therefore shows up in the GUI with
no GUI change, as it does in the MCP server and the CLI.

:func:`pipeline_document` turns a session log into a
:doc:`settings pipeline <pipeline>` document, using the step vocabulary of
``tools/pipeline_steps.json`` (a copy ships in this package as
``pipeline_steps.json``).
"""

from __future__ import annotations

import ast
import inspect
import json
import re
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from typing import Any, Optional

import meshioplusplus as mio

#: Mesh-first public functions that are not operations a form should offer:
#: viewers, renderers and in-memory hand-offs to other libraries.
_NOT_OPERATIONS = {
    "view",
    "screenshot",
    "render_image",
    "render_text",
    "snapshot",
    "tui",
    "write_parquet",
    "edge_index",
    "feature_matrix",
    "apply_operations",
}

#: Operations whose first parameter is named ``points`` and takes a mesh.
_POINT_OPERATIONS = {"convex_hull", "delaunay_2d", "delaunay_3d"}

#: Parameters never shown in a form.
_HIDDEN_PARAMS = {"return_report"}

_PARAM_SPHINX = re.compile(r"^\s*:param\s+(\w+):\s*(.*)$")
_PARAM_NUMPY = re.compile(r"^\s{0,8}(\w+)\s*:\s*(.*)$")
_FIELD = re.compile(r"^:(param|returns?|raises|rtype|type)\b")
_CHOICE = re.compile(r'``"([A-Za-z0-9_+\-.]+)"``')


@dataclass
class ParamSpec:
    """One form field.

    ``kind`` is ``"bool"``, ``"int"``, ``"float"``, ``"str"``, ``"choice"``,
    ``"suggest"`` (text, with ``choices`` offered as suggestions) or
    ``"literal"`` (any Python literal: tuples, lists, ``None``, dicts).
    """

    name: str
    kind: str
    default: Any = None
    required: bool = False
    choices: tuple = ()
    help: str = ""

    def parse(self, text: str):
        """Turn a form's text into a value of this parameter's kind."""
        text = text.strip()
        if self.kind in ("str", "choice", "suggest"):
            return text
        if text == "":
            if self.required:
                raise ValueError(f"{self.name} is required")
            return None
        value = ast.literal_eval(text)
        if self.kind == "int" and not isinstance(value, bool):
            return int(value)
        if self.kind == "float":
            return float(value)
        return value


@dataclass
class OpSpec:
    name: str
    params: list = field(default_factory=list)
    summary: str = ""
    doc: str = ""
    formable: bool = True  # False when a required parameter has no field
    has_report: bool = False  # the operation takes ``return_report``

    def param(self, name: str) -> ParamSpec:
        for p in self.params:
            if p.name == name:
                return p
        raise KeyError(name)

    def non_default(self, values: dict) -> dict:
        """Only the values that differ from the defaults, in parameter order,
        so a logged command stays as short as what the user changed."""
        out = {}
        for p in self.params:
            if p.name in values and (p.required or values[p.name] != p.default):
                out[p.name] = values[p.name]
        return out


def _param_help(doc: str) -> dict:
    """``{name: help}`` from a Sphinx (``:param x:``) or numpy (``x :``) docstring."""
    helps: dict[str, list[str]] = {}
    current = None
    in_numpy = False
    for line in (doc or "").splitlines():
        m = _PARAM_SPHINX.match(line)
        if m:
            current = m.group(1)
            helps[current] = [m.group(2)]
            continue
        stripped = line.strip()
        if stripped in ("Parameters", "Returns", "Raises", "Examples", "Notes"):
            in_numpy = stripped == "Parameters"
            current = None
            continue
        if set(stripped) == {"-"}:
            continue
        if in_numpy:
            m = _PARAM_NUMPY.match(line)
            if m and len(line) - len(line.lstrip()) <= 4:
                current = m.group(1)
                helps[current] = [m.group(2)]
                continue
        # A field ends the text; a wrapped line that opens with a role does not.
        if _FIELD.match(stripped) or (not stripped and not in_numpy):
            current = None
            continue
        if current is not None and stripped:
            helps[current].append(stripped)
    return {k: " ".join(v).strip() for k, v in helps.items()}


def _kind(param: inspect.Parameter, help_text: str):
    ann = param.annotation
    ann = ann if isinstance(ann, str) else getattr(ann, "__name__", str(ann))
    default = param.default
    if ann == inspect.Parameter.empty.__name__ or param.annotation is inspect._empty:
        ann = ""
    has_default = default is not inspect.Parameter.empty
    if "Mesh" in ann or (has_default and callable(default)):
        return None, ()
    choices = tuple(dict.fromkeys(_CHOICE.findall(help_text)))
    if isinstance(default, bool) or ann == "bool":
        return "bool", ()
    if isinstance(default, str) or ann == "str":
        if len(choices) >= 2 and (default in choices or not has_default):
            return "choice", choices
        return "str", ()
    if ann in ("int",) or (type(default) is int and not ann):
        return "int", ()
    if ann in ("float",) or (type(default) is float and not ann):
        return "float", ()
    return "literal", ()


def op_spec(name: str) -> OpSpec:
    """The form of ``meshioplusplus.<name>``."""
    func = getattr(mio, name)
    sig = inspect.signature(func)
    doc = inspect.getdoc(func) or ""
    helps = _param_help(doc)
    spec = OpSpec(name, summary=doc.split("\n\n", 1)[0].replace("\n", " "), doc=doc)
    spec.has_report = "return_report" in sig.parameters
    for i, (pname, param) in enumerate(sig.parameters.items()):
        if i == 0 or pname in _HIDDEN_PARAMS:
            continue
        if param.kind in (param.VAR_POSITIONAL, param.VAR_KEYWORD):
            continue
        required = param.default is inspect._empty
        kind, choices = _kind(param, helps.get(pname, ""))
        if kind is None:
            if required:
                spec.formable = False
            continue
        default = None if required else param.default
        spec.params.append(
            ParamSpec(pname, kind, default, required, choices, helps.get(pname, ""))
        )
    return spec


@lru_cache(maxsize=1)
def catalogue() -> dict:
    """Every operation a form can offer, by name (sorted), as :class:`OpSpec`."""
    specs = {}
    for name in sorted(mio.__all__):
        if name in _NOT_OPERATIONS or name.startswith("to_"):
            continue
        func = getattr(mio, name, None)
        if not callable(func) or isinstance(func, type):
            continue
        try:
            params = list(inspect.signature(func).parameters)
        except (TypeError, ValueError):
            continue
        if not params or (params[0] != "mesh" and name not in _POINT_OPERATIONS):
            continue
        spec = op_spec(name)
        if spec.formable:
            specs[name] = spec
    return specs


# -- pipeline export ----------------------------------------------------------
def _pascal(snake: str) -> str:
    return "".join(part[:1].upper() + part[1:] for part in snake.strip("_").split("_"))


@lru_cache(maxsize=1)
def pipeline_steps() -> dict:
    """``{Op: {Key: kind}}`` from the packaged copy of ``tools/pipeline_steps.json``."""
    text = (
        resources.files("meshioplusplus_gui")
        .joinpath("pipeline_steps.json")
        .read_text()
    )
    spec = json.loads(text)
    return {
        step["op"]: {k["name"]: k.get("kind") for k in step.get("keys", [])}
        for step in spec["steps"]
    }


#: Session commands that only change how things look; a pipeline skips them.
_VIEW_ONLY = {
    "set_view",
    "show_layers",
    "color_by",
    "activate",
    "select",
    "clear_selection",
    "probe",
    "store_camera",
    "recall_camera",
    "save_view_preset",
    "apply_view_preset",
    "set_group_visibility",
    "solo_group",
}


def _call_of(line: str):
    """``(method, args, kwargs)`` of a ``session.<method>(...)`` line, or None."""
    try:
        tree = ast.parse(line.strip(), mode="eval")
    except SyntaxError:
        return None
    call = tree.body
    if not (
        isinstance(call, ast.Call)
        and isinstance(call.func, ast.Attribute)
        and isinstance(call.func.value, ast.Name)
        and call.func.value.id == "session"
    ):
        return None
    try:
        args = [ast.literal_eval(a) for a in call.args]
        kwargs = {k.arg: ast.literal_eval(k.value) for k in call.keywords}
    except ValueError:
        return None
    return call.func.attr, args, kwargs


def _jsonable(value):
    if isinstance(value, tuple):
        return [_jsonable(v) for v in value]
    if isinstance(value, list):
        return [_jsonable(v) for v in value]
    return value


class MissingPipelineOutput(ValueError):
    """The log has an input but the mesh has not been saved yet."""


def write_pipeline(path, log, input_path=None, output_path=None):
    """Validate before replacing an existing CLI pipeline file."""
    from pathlib import Path

    from .project import atomic_write_text

    doc = pipeline_document(log, input_path, output_path)
    atomic_write_text(Path(path), json.dumps(doc, indent=2, allow_nan=False) + "\n")
    return doc


def pipeline_document(
    log: list, input_path: Optional[str] = None, output_path: Optional[str] = None
) -> dict:
    """A Version 1 pipeline document replaying ``log`` (a session log).

    The log must open one file and then apply pipeline steps to that one
    document: ``session.open(path)``, ``session.apply(op, key=value, ...)``,
    view commands (skipped) and an optional ``session.save(path)``. Anything
    else -- a console line, a second document, ``as_new``, an operation or a
    key the pipeline vocabulary does not have -- raises ``ValueError`` naming
    the line, rather than exporting a pipeline that does something else.
    """
    steps = pipeline_steps()
    operations = []
    opened = saved = None
    for line in log:
        parsed = _call_of(line)
        if parsed is None:
            raise ValueError(f"not a session command a pipeline can replay: {line}")
        method, args, kwargs = parsed
        if method in _VIEW_ONLY:
            continue
        if method == "open":
            if opened is not None:
                raise ValueError(f"a pipeline reads one input; second open: {line}")
            opened = args[0] if args else kwargs.get("path")
        elif method == "save":
            saved = args[0] if args else kwargs.get("path")
        elif method == "apply":
            if not args:
                raise ValueError(f"apply without an operation: {line}")
            if kwargs.get("as_new") or kwargs.get("document") or len(args) > 1:
                raise ValueError(f"a pipeline step works on the one mesh: {line}")
            # Delaunay2D and Delaunay3D keep their capital D.
            op = _pascal(args[0])
            op = next((s for s in steps if s.lower() == op.lower()), op)
            if op not in steps:
                raise ValueError(f"{args[0]!r} is not a pipeline step: {line}")
            step = {"Op": op}
            for key, value in kwargs.items():
                if key in _HIDDEN_PARAMS:  # a pipeline has its own report
                    continue
                pkey = _pascal(key)
                if pkey not in steps[op]:
                    raise ValueError(f"pipeline step {op} has no key {pkey}: {line}")
                step[pkey] = _jsonable(value)
            operations.append(step)
        else:
            raise ValueError(f"not a pipeline command: {line}")
    input_path = input_path or opened
    output_path = output_path or saved
    if input_path is not None and output_path is None:
        raise MissingPipelineOutput("a pipeline needs an input and an output path")
    if input_path is None:
        raise ValueError("a pipeline needs an input and an output path")
    return {
        "Version": 1,
        "Input": {"Path": str(input_path)},
        "Operations": operations,
        "Output": {"Path": str(output_path)},
    }


# -- session commands with forms (the CAD and Post menus) -------------------------
def _without(spec: OpSpec, *names) -> list:
    return [p for p in spec.params if p.name not in names]


def command_spec(method: str) -> OpSpec:
    """The form of a ``session.<method>`` command that wraps an operation: its
    own fields first, then the wrapped function's (so new options of
    ``mesh_cad_surface``, ``tetrahedralize`` or ``boundary_layer`` show up)."""
    if method == "mesh_surface":
        base = op_spec("mesh_cad_surface")
        own = [
            ParamSpec("target_size", "float", None, True, help="target edge length"),
            ParamSpec("face_size", "literal", None, help="size on the selected faces"),
            ParamSpec("edge_size", "literal", None, help="size on the selected edges"),
            ParamSpec("as_new", "str", "surface", help="name of the new document"),
        ]
        params = own + _without(base, "target_size", "face_sizes", "edge_sizes")
    elif method == "mesh_volume":
        base = op_spec("tetrahedralize")
        own = [ParamSpec("as_new", "str", "volume", help="name of the new document")]
        params = own + base.params
    elif method == "boundary_layer":
        base = op_spec("boundary_layer")
        own = [
            ParamSpec(
                "first_height", "float", None, True, help="first layer thickness"
            ),
            ParamSpec("as_new", "str", "layers", help="name of the new document"),
        ]
        params = own + _without(base, "first_height")
    elif method == "probe":
        base = OpSpec("probe", summary="Sample point data along a segment.")
        params = [
            ParamSpec("start", "literal", None, True, help="(x, y, z)"),
            ParamSpec("end", "literal", None, True, help="(x, y, z)"),
            ParamSpec("n", "int", 200, help="segments along the line"),
            ParamSpec(
                "field", "literal", None, help="a point_data name, or None for all"
            ),
        ]
    else:
        raise KeyError(method)
    return OpSpec(method, params, summary=base.summary, doc=base.doc)
