"""The tools' JSON schemas, read from :mod:`._server` without the ``mcp`` SDK.

``_server.py`` declares each tool as a typed function whose annotations the SDK
turns into the input schema and whose docstring is the description. Importing it
needs the SDK; this module parses its source instead, so a client that is not an
MCP host (``meshioplusplus chat``) offers the same tools without the ``[mcp]``
extra. ``tests/python/test_mcp.py`` compares the two when the SDK is installed.
"""

import ast
import functools
import inspect
import pathlib

from ._tools import TOOL_REGISTRY

_SCALARS = {
    "str": {"type": "string"},
    "bool": {"type": "boolean"},
    "int": {"type": "integer"},
    "float": {"type": "number"},
    "Any": {},
    "object": {},
    "None": {"type": "null"},
}


def _annotation_schema(node):
    """The JSON schema of an annotation written with ``typing`` or builtins."""
    if isinstance(node, ast.Constant) and node.value is None:
        return {"type": "null"}
    if isinstance(node, ast.Name):
        if node.id in _SCALARS:
            return dict(_SCALARS[node.id])
        if node.id in ("list", "List"):
            return {"type": "array", "items": {}}
        if node.id in ("dict", "Dict"):
            return {"type": "object", "additionalProperties": True}
    if isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name):
        args = node.slice.elts if isinstance(node.slice, ast.Tuple) else [node.slice]
        name = node.value.id
        if name in ("list", "List"):
            return {"type": "array", "items": _annotation_schema(args[0])}
        if name in ("dict", "Dict"):
            return {
                "type": "object",
                "additionalProperties": _annotation_schema(args[1]) or True,
            }
        if name in ("Optional", "Union"):
            options = []
            for arg in args:
                schema = _annotation_schema(arg)
                options.extend(schema.get("anyOf", [schema]))
            if name == "Optional":
                options.append({"type": "null"})
            return {"anyOf": options}
    raise TypeError(f"meshio++: mcp: no schema for annotation {ast.unparse(node)}")


def _input_schema(function):
    arguments = function.args
    positional = arguments.posonlyargs + arguments.args
    required = len(positional) - len(arguments.defaults)
    pairs = [(a, None) for a in positional[:required]]
    pairs += zip(positional[required:], arguments.defaults)
    pairs += zip(arguments.kwonlyargs, arguments.kw_defaults)
    properties = {}
    for argument, default in pairs:
        schema = _annotation_schema(argument.annotation)
        if default is not None:
            schema["default"] = ast.literal_eval(default)
        properties[argument.arg] = schema
    schema = {"type": "object", "properties": properties}
    names = [a.arg for a, default in pairs if default is None]
    if names:
        schema["required"] = names
    return schema


def _tool_name(function):
    """The name ``@server.tool(...)`` registers ``function`` under, or ``None``."""
    for decorator in function.decorator_list:
        if (
            isinstance(decorator, ast.Call)
            and isinstance(decorator.func, ast.Attribute)
            and decorator.func.attr == "tool"
        ):
            for keyword in decorator.keywords:
                if keyword.arg == "name":
                    return ast.literal_eval(keyword.value)
            return function.name
    return None


@functools.lru_cache(maxsize=1)
def _declarations():
    source = pathlib.Path(__file__).with_name("_server.py").read_text("utf-8")
    declared = {}
    for node in ast.walk(ast.parse(source)):
        name = _tool_name(node) if isinstance(node, ast.FunctionDef) else None
        if name is not None:
            declared[name] = {
                "name": name,
                "description": inspect.cleandoc(ast.get_docstring(node) or ""),
                "input_schema": _input_schema(node),
            }
    return declared


def tool_schemas():
    """``{"name", "description", "input_schema"}`` of every tool, in the order
    of :data:`TOOL_REGISTRY`."""
    declared = _declarations()
    return [declared[name] for name in TOOL_REGISTRY]
