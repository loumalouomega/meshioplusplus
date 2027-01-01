#!/usr/bin/env python3
"""Generate the native MCP server's tool table from the Python server's tools.

The Python server (``src/python/meshioplusplus/mcp/_server.py``) owns every
tool's name, description and input schema. The native one
(``meshioplusplus/mcp.hpp``) offers the tools a pipeline step can run, plus a
few written by hand, and must not say anything else about them. This script
reads the Python schemas (``mcp/_schemas.py``), the step spec
(``tools/pipeline_steps.json``) and ``tools/mcp_native_tools.json``, which says
how the two differ, and writes ``src/cpp/src/detail/mcp_tools_table.hpp``.

An argument with no step key must be listed in the tool's ``omit``, and a tool
with no step in ``exempt`` with the reason, so a new Python tool or argument
fails here (and in ``tests/python/test_mcp_native.py``) until someone decides.

Usage: ``python tools/gen_mcp_tools.py [--check]``
"""

import argparse
import ast
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
CONFIG = ROOT / "tools" / "mcp_native_tools.json"
SPEC = ROOT / "tools" / "pipeline_steps.json"
OUT = ROOT / "src" / "cpp" / "src" / "detail" / "mcp_tools_table.hpp"

IO_ARGS = {
    "input_path": "@input",
    "output_path": "@output",
    "input_format": "@input_format",
    "file_format": "@input_format",
    "output_format": "@output_format",
}
SPECIAL = set(IO_ARGS.values()) | {"@inputs", "@output_dir", "@name_template"}
CONFIG_KEYS = {"op", "set", "args", "omit", "required", "with_output", "defaults"}
CONFIG_KEYS |= {"native", "note", "schema"}


def snake(name):
    """``MeshCadSurface`` -> ``mesh_cad_surface``."""
    name = re.sub(r"(?<=[a-z0-9])(?=[A-Z])|(?<=[A-Z])(?=[A-Z][a-z])", "_", name)
    return name.lower()


def _steps():
    """``{op: {key: its spec}}`` over both versions' steps and extra keys."""
    spec = json.loads(SPEC.read_text(encoding="utf-8"))
    out = {
        st["op"]: {k["name"]: k for k in st["keys"]}
        for st in spec["steps"] + spec["v2_steps"]
    }
    for op, keys in (spec.get("v2_extra_keys") or {}).items():
        for key in keys:
            out[op].setdefault(key, {"name": key})
    return out


def _step_tool(name, schema, config, op, keys, problems):
    """The argument map and defaults of one step tool."""
    by_flat = {key.lower(): key for key in keys}
    args, defaults = {}, {}
    for arg, prop in schema["properties"].items():
        if arg in config.get("omit", ()):
            continue
        key = config.get("args", {}).get(arg) or IO_ARGS.get(arg)
        key = key or by_flat.get(arg.replace("_", ""))
        if key is None or (key not in SPECIAL and key not in keys):
            problems.append(f"{name}: no key of step {op} for argument '{arg}'")
            continue
        args[arg] = key
        default = prop.get("default")
        if key in SPECIAL or default in (None, "", []):
            continue
        if isinstance(default, int) and default > 2**53:
            continue  # no step takes one; it is the step's own default
        known = keys[key]
        # What the C++ engine does without the key, where that is not the default.
        native = known.get("cpp_default", known.get("default"))
        if "kind" not in known or native != default:
            defaults[key] = default
    return args, defaults


def native_tools():
    """Every native tool as a dict, in the Python server's order; raises
    ``ValueError`` listing whatever the config does not decide."""
    sys.path.insert(0, str(ROOT / "src" / "python"))
    from meshioplusplus.mcp._schemas import tool_schemas

    config = json.loads(CONFIG.read_text(encoding="utf-8"))
    exempt = {t for tools in config["exempt"].values() for t in tools}
    steps = _steps()
    by_name = {snake(op): op for op in steps}
    problems, out, seen = [], [], set()
    for tool in tool_schemas():
        name = tool["name"]
        seen.add(name)
        entry = config["tools"].get(name, {})
        problems += [
            f"{name}: unknown setting '{k}'" for k in entry if k not in CONFIG_KEYS
        ]
        native = entry.get("native", False)
        op = None if native else entry.get("op") or by_name.get(name)
        if name in exempt:
            if name in config["tools"]:
                problems.append(f"{name}: both exempt and configured")
            continue
        if op is None and not native:
            problems.append(f"{name}: no step, no entry and no exemption")
            continue
        schema = tool["input_schema"]
        omit = entry.get("omit", [])
        problems += [
            f"{name}: omits '{a}', which is not an optional argument"
            for a in omit
            if a not in schema["properties"] or a in schema.get("required", [])
        ]
        args, defaults = {}, {}
        if op is not None:
            if op not in steps:
                problems.append(f"{name}: unknown step '{op}'")
                continue
            args, defaults = _step_tool(name, schema, entry, op, steps[op], problems)
        required = [
            a
            for a in schema["properties"]
            if a in schema.get("required", []) or a in entry.get("required", [])
        ]
        out.append(
            {
                "name": name,
                # The first paragraph when the rest may speak of an omitted one.
                "description": (
                    re.sub(r"\s+", " ", tool["description"].split("\n\n")[0]).strip()
                    if omit
                    else tool["description"].strip()
                )
                + entry.get("note", ""),
                "schema": {
                    "type": "object",
                    "properties": {
                        a: entry.get("schema", {}).get(a, p)
                        for a, p in schema["properties"].items()
                        if a not in omit
                    },
                    "required": required,
                },
                "op": op or "",
                "args": args,
                "set": entry.get("set", {}),
                "defaults": {**defaults, **entry.get("defaults", {})},
                "with_output": entry.get("with_output", {}),
            }
        )
    names = set(config["tools"]) | exempt
    problems += [f"{n}: not a tool of the Python server" for n in sorted(names - seen)]
    if problems:
        raise ValueError("tools/mcp_native_tools.json:\n  " + "\n  ".join(problems))
    return out


def _instructions():
    """The Python server's ``instructions``, read from its source: importing it
    needs the SDK."""
    source = ROOT / "src" / "python" / "meshioplusplus" / "mcp" / "_server.py"
    for node in ast.parse(source.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.Assign) and node.targets[0].id == "_INSTRUCTIONS":
            return ast.literal_eval(node.value).strip()
    raise ValueError("mcp/_server.py: no _INSTRUCTIONS")


def _unsafe_formats():
    from meshioplusplus.mcp._tools import _CACHE_UNSAFE_FORMATS

    return sorted(_CACHE_UNSAFE_FORMATS)


def _literal(text, indent):
    """A C++ string literal, split after a space so no line passes 100
    columns."""
    pieces, cur, words = [], "", 0
    for byte in text.encode("utf-8"):
        char = chr(byte)
        if byte < 32 or byte > 126:
            char = "\\n" if char == "\n" else f"\\{byte:03o}"
        elif char in '\\"':
            char = "\\" + char
        if len(cur) + len(char) > 96 - indent:
            words = words or len(cur)
            pieces.append(cur[:words])
            cur, words = cur[words:], 0
        cur += char
        if char == " ":
            words = len(cur)
    pieces.append(cur)
    return ("\n" + " " * indent).join(f'"{p}"' for p in pieces)


def _json(value, indent):
    """A JSON value as raw C++ string literals of at most 100 columns."""
    text = json.dumps(value, separators=(",", ":"))
    size = 93 - indent
    # Broken after punctuation where there is any, so no word is cut in two.
    pieces = re.findall(rf".{{1,{size - 1}}}\W|.{{1,{size}}}", text)
    return ("\n" + " " * indent).join(f'R"({p})"' for p in pieces)


def render():
    out = [
        "// Generated by tools/gen_mcp_tools.py from the Python server's tools; do not edit.",
        "#pragma once",
        "",
        "/**",
        " * @file detail/mcp_tools_table.hpp",
        " * @brief The native MCP server's tools: each one's name, description, input",
        " * schema and the pipeline step that runs it.",
        " *",
        " * A **core-private** header, included by mcp_tools.cpp only. The names,",
        " * descriptions and schemas are the Python server's;",
        " * `tools/mcp_native_tools.json` says which arguments a step has no key for.",
        " */",
        "",
        "// System includes",
        "#include <vector>",
        "",
        "namespace meshioplusplus::detail {",
        "",
        "/// An argument and the step key it sets, or what it names: `@input`, `@inputs`,",
        "/// `@input_format`, `@output`, `@output_format`, `@output_dir`, `@name_template`.",
        "struct McpToolArg {",
        "    const char* mName;",
        "    const char* mKey;",
        "};",
        "",
        "struct McpToolRow {",
        "    const char* mName;",
        "    const char* mDescription;",
        "    /// The input schema, as JSON.",
        "    const char* mSchema;",
        "    /// The pipeline step; empty for a tool written by hand.",
        "    const char* mOp;",
        "    std::vector<McpToolArg> mArgs;",
        "    /// Step keys as a JSON object: always set, set when the call gives no value,",
        "    /// and set when it writes a mesh.",
        "    const char* mSet;",
        "    const char* mDefaults;",
        "    const char* mWithOutput;",
        "};",
        "",
        "inline const std::vector<McpToolRow>& mcp_tool_table() {",
        "    // clang-format off",
        "    static const std::vector<McpToolRow> table = {",
    ]
    for tool in native_tools():
        out.append(f'        {{"{tool["name"]}",')
        out.append("         " + _literal(tool["description"], 9) + ",")
        out.append("         " + _json(tool["schema"], 9) + ",")
        out.append(f'         "{tool["op"]}",')
        line = "         {"
        for i, (arg, key) in enumerate(tool["args"].items()):
            piece = f'{{"{arg}", "{key}"}}' + (
                ", " if i + 1 < len(tool["args"]) else ""
            )
            if len(line) + len(piece) > 99:
                out.append(line.rstrip())
                line = "          "
            line += piece
        out.append(line + "},")
        out.append("         " + _json(tool["set"], 9) + ",")
        out.append("         " + _json(tool["defaults"], 9) + ",")
        out.append("         " + _json(tool["with_output"], 9) + "},")
    out += [
        "    };",
        "    // clang-format on",
        "    return table;",
        "}",
        "",
        "/// What `initialize` tells the model, unless the host says something else.",
        "inline const char* mcp_default_instructions() {",
        "    return " + _literal(_instructions(), 11) + ";",
        "}",
        "",
        "/// Formats whose reader follows other files, which the entry file's identity does",
        "/// not cover: never cached.",
        "inline const std::vector<const char*>& mcp_cache_unsafe_formats() {",
        "    // clang-format off",
        "    static const std::vector<const char*> table = {",
    ]
    line = "       "
    for fmt in _unsafe_formats():
        piece = f' "{fmt}",'
        if len(line) + len(piece) > 100:
            out.append(line)
            line = "       "
        line += piece
    out += [
        line,
        "    };",
        "    // clang-format on",
        "    return table;",
        "}",
        "",
        "}  // namespace meshioplusplus::detail",
    ]
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--check", action="store_true", help="fail when stale")
    args = parser.parse_args()
    try:
        text = render()
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 1
    if args.check:
        if not OUT.exists() or OUT.read_text(encoding="utf-8") != text:
            print(f"stale: {OUT.relative_to(ROOT)}; run tools/gen_mcp_tools.py")
            return 1
        return 0
    OUT.write_text(text, encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
