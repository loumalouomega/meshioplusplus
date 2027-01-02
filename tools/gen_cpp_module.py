#!/usr/bin/env python3
"""Write the umbrella header and the C++20 module of the installed C++ API.

    python tools/gen_cpp_module.py            # rewrite both files
    python tools/gen_cpp_module.py --check    # exit 1 if either is out of date

* ``src/cpp/include/meshioplusplus/meshioplusplus_all.hpp`` includes every public header:
  all that are installed but ``detail/`` and the ones that need another library.
* ``src/cpp/modules/meshioplusplus.cppm`` includes the umbrella in its global module
  fragment and exports the public names with using-declarations, so ``import
  meshioplusplus;`` gives the declarations of the headers, unchanged.

The names come from the headers themselves: the compiler preprocesses the umbrella once
for each mesh backend (``--cxx``, default ``c++``), and this script collects what the
public headers declare at namespace scope outside ``detail``. Names that only some
backends have are exported under their macro.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
INCLUDE = ROOT / "src" / "cpp" / "include"
PUBLIC = INCLUDE / "meshioplusplus"
UMBRELLA = PUBLIC / "meshioplusplus_all.hpp"
MODULE = ROOT / "src" / "cpp" / "modules" / "meshioplusplus.cppm"
BACKENDS = ("MESHIO", "NATIVE", "KRATOS")

#: Public headers the umbrella leaves out, and why.
LEFT_OUT = {
    "backends/": "`mesh.hpp` includes the one that the build selects",
    "conduit_blueprint.hpp": "needs Conduit",
    UMBRELLA.name: "the umbrella itself",
}

_TOKEN = re.compile(
    r"""
    "(?:\\.|[^"\\])*" | '(?:\\.|[^'\\])*'      # literals
    | [A-Za-z_]\w*
    | \.?\d(?:[eEpP][+-]|[\w.'])*
    | :: | \[\[ | \]\] | -> | \S
    """,
    re.VERBOSE,
)
_OPEN = {"(": ")", "[": "]", "{": "}", "[[": "]]"}


def public_headers() -> list[str]:
    """The public headers, relative to the include directory."""
    found = (p.relative_to(PUBLIC).as_posix() for p in PUBLIC.rglob("*.hpp"))
    return sorted(
        f"meshioplusplus/{name}"
        for name in found
        if not name.startswith(("detail/", "backends/")) and name not in LEFT_OUT
    )


def preprocessed(cxx: str, backend: str, headers: list[str]) -> str:
    """The text of the public headers after the preprocessor, and nothing else's."""
    command = [
        cxx,
        "-std=c++20",
        "-E",
        f"-DMESHIOPLUSPLUS_MESH_BACKEND_{backend}",
        # No attribute to skip: the export macro is empty in a static library on
        # Windows, and this makes it so everywhere.
        "-D__attribute__(x)=",
        f"-I{INCLUDE}",
        "-x",
        "c++",
        "-",
    ]
    text = "".join(f'#include "{name}"\n' for name in headers)
    done = subprocess.run(command, input=text, capture_output=True, text=True)
    if done.returncode != 0:
        raise SystemExit(f"gen_cpp_module: {cxx} failed:\n{done.stderr[:2000]}")
    wanted = {(INCLUDE / name).resolve() for name in headers}
    wanted.update(p.resolve() for p in (PUBLIC / "backends").glob("*.hpp"))
    keep = False
    out = []
    for line in done.stdout.splitlines():
        marker = re.match(r'#\s*(?:line\s+)?\d+\s+"([^"]*)"', line)
        if marker:
            keep = pathlib.Path(marker.group(1)).resolve() in wanted
        elif keep and not line.lstrip().startswith("#"):
            out.append(line)
    return "\n".join(out)


def _skip(tokens: list[str], start: int) -> int:
    """The index after the bracket that closes the one at ``start``."""
    stack = [_OPEN[tokens[start]]]
    i = start + 1
    while stack:
        token = tokens[i]
        if token in _OPEN:
            stack.append(_OPEN[token])
        elif token == stack[-1]:
            stack.pop()
        elif token == "]]" and stack[-1] == "]":  # a[b[0]]
            stack.pop()
            stack.pop()
        i += 1
    return i


def _skip_angles(tokens: list[str], start: int) -> int:
    """The index after the ``>`` that closes the ``<`` at ``start``."""
    depth = 0
    i = start
    while True:
        token = tokens[i]
        if token in _OPEN:
            i = _skip(tokens, i)
            continue
        depth += (token == "<") - (token == ">")
        i += 1
        if depth == 0:
            return i


def _declared(tokens: list[str]) -> str | None:
    """The name that one declaration at namespace scope makes visible."""
    special = False
    external = tokens[:1] == ["extern"]
    while tokens and tokens[0] in ("template", "[[", "extern", "requires"):
        if tokens[0] == "template":
            if tokens[1] != "<":  # an explicit instantiation
                return None
            end = _skip_angles(tokens, 1)
            special = end == 3  # template <>
            tokens = tokens[end:]
        elif tokens[0] == "[[":
            tokens = tokens[_skip(tokens, 0) :]
        else:
            tokens = tokens[1:]
    if special or not tokens or tokens[0] in ("static_assert", "asm", ";"):
        return None
    if tokens[0] == "using":
        if tokens[1] == "namespace":
            return None
        return tokens[1] if "=" in tokens else tokens[-2]
    if tokens[0] == "concept":
        return tokens[1]
    if tokens[0] == "typedef":
        pointer = re.search(r"\( \* (\w+) \)", " ".join(tokens))  # void (*Hook)(int)
        return pointer.group(1) if pointer else tokens[-2]
    if tokens[0] in ("class", "struct", "union", "enum"):
        for i, token in enumerate(tokens[1:], 1):
            if token in ("class", "struct", "alignas"):
                continue
            if token in ("(", "[["):
                continue
            # `struct A;`, `struct A {`, `enum class A : int`, not `struct A f();`
            if re.match(r"[A-Za-z_]", token):
                if tokens[i + 1] in ("{", ";", ":", "final"):
                    return token
                break
    # A function or a variable. Its name is the last identifier before the first
    # parenthesis, brace or initialiser that is not inside template arguments.
    internal = ("static" in tokens or "constexpr" in tokens or "const" in tokens) and (
        "inline" not in tokens and not external
    )
    name = None
    i = 0
    while i < len(tokens):
        token = tokens[i]
        if token == "operator":
            return None if tokens[i + 1] in ('""',) else _operator(tokens, i)
        if token == "<" and name:
            i = _skip_angles(tokens, i)
            continue
        if token == "(":
            return name
        if token in ("=", "{", ";", "["):
            if internal:
                print(
                    f"gen_cpp_module: '{name}' has internal linkage: make it inline",
                    file=sys.stderr,
                )
                return None
            return name
        if re.match(r"[A-Za-z_]", token):
            name = token
        i += 1
    return name


def _operator(tokens: list[str], start: int) -> str:
    i = start + 1
    if tokens[i] == "(":
        return "operator()"
    spelled = ""
    while tokens[i] != "(":
        spelled += tokens[i]
        i += 1
    return "operator" + spelled


def names(text: str) -> set[str]:
    """Every qualified name that ``text`` declares outside ``detail``."""
    tokens = _TOKEN.findall(re.sub(r"\[\[nodiscard\]\]", "", text))
    out: set[str] = set()
    scopes: list[str] = []
    i = 0
    start = 0
    while i < len(tokens):
        token = tokens[i]
        if token == "}":
            scopes.pop()
            i += 1
            start = i
            continue
        if token == "[[" or token == "(" or token == "[":
            i = _skip(tokens, i)
            continue
        if token == "{":
            head = tokens[start:i]
            if "namespace" in head[:2] and "=" not in head:
                scopes.append(
                    "".join(t for t in head if t not in ("inline", "namespace"))
                )
                i += 1
                start = i
                continue
            if head[:1] == ["extern"] and len(head) == 2:
                scopes.append("")
                i += 1
                start = i
                continue
            i = _skip(tokens, i)
            # A function ends with its body; a class or an initialiser with `;`.
            if i < len(tokens) and tokens[i] == ";":
                i += 1
            elif tokens[i : i + 1] and tokens[i] in (",", ":"):
                continue
        elif token == ";":
            i += 1
        else:
            i += 1
            continue
        scope = [part for name in scopes if name for part in name.split("::")]
        declared = _declared(tokens[start:i])
        if declared and scope[:1] == ["meshioplusplus"] and "detail" not in scope:
            out.add("::".join([*scope, declared]))
        start = i
    return out


def umbrella(headers: list[str]) -> str:
    left = "\n".join(
        f" * - `{name}`: {why}"
        for name, why in sorted(LEFT_OUT.items())
        if name != UMBRELLA.name
    )
    # REUSE-IgnoreStart -- the licence line of the files written, not of this script
    return (
        "// SPDX-License-Identifier: MIT\n"
        # REUSE-IgnoreEnd
        "// Generated by tools/gen_cpp_module.py; do not edit.\n"
        "/**\n"
        " * @file meshioplusplus_all.hpp\n"
        " * @brief Every public header of the C++ API in one include.\n"
        " *\n"
        " * For a quick program; a project that minds its build time includes what it uses,\n"
        " * or imports the module (`import meshioplusplus;`). Not in it:\n"
        " *\n"
        f"{left}\n"
        " */\n"
        "#pragma once\n\n" + "".join(f'#include "{name}"\n' for name in headers)
    )


def module(by_backend: dict[str, set[str]]) -> str:
    common = set.intersection(*by_backend.values())
    parts = [
        # REUSE-IgnoreStart
        "// SPDX-License-Identifier: MIT\n"
        # REUSE-IgnoreEnd
        "// Generated by tools/gen_cpp_module.py; do not edit.\n"
        "//\n"
        "// `import meshioplusplus;`: the declarations of the headers, which stay what they\n"
        "// are, in the global module, so the library is the same one. Macros do not cross an\n"
        "// import; include version.hpp for those. See doc/cpp_api.md.\n"
        "module;\n\n"
        '#include "meshioplusplus/meshioplusplus_all.hpp"\n\n'
        "export module meshioplusplus;\n",
        _exports(common),
    ]
    rest = {name: backends - common for name, backends in by_backend.items()}
    for name, own in rest.items():
        if own:
            parts.append(
                f"#ifdef MESHIOPLUSPLUS_MESH_BACKEND_{name}\n"
                + _exports(own).strip("\n")
                + "\n#endif\n"
            )
    return "\n".join(parts)


def _exports(qualified: set[str]) -> str:
    spaces: dict[str, list[str]] = {}
    for name in qualified:
        space, _, last = name.rpartition("::")
        spaces.setdefault(space, []).append(last)
    return "\n".join(
        f"export namespace {space} {{\n"
        + "".join(f"using {space}::{name};\n" for name in sorted(found))
        + f"}}  // namespace {space}\n"
        for space, found in sorted(spaces.items())
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--cxx", default="c++")
    args = parser.parse_args(argv)

    headers = public_headers()
    wanted = {
        UMBRELLA: umbrella(headers),
        MODULE: module(
            {name: names(preprocessed(args.cxx, name, headers)) for name in BACKENDS}
        ),
    }
    stale = [
        path
        for path, text in wanted.items()
        if not path.exists() or path.read_text(encoding="utf-8") != text
    ]
    for path in stale:
        if args.check:
            print(f"{path.relative_to(ROOT)} is out of date", file=sys.stderr)
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text := wanted[path], encoding="utf-8")
            print(f"wrote {path.relative_to(ROOT)} ({len(text.splitlines())} lines)")
    if args.check and stale:
        print("run: python tools/gen_cpp_module.py", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
