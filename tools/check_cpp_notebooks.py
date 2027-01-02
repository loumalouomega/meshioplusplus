#!/usr/bin/env python3
"""Compile and run the code cells of the C++ notebooks (roadmap 3.11.4).

``example/cpp/*.ipynb`` run on xeus-cpp, a C++ interpreter that few machines (and no
wheel) have. This turns each notebook into one program and builds it with an ordinary
compiler against an installed C++ API, which catches a cell the API has moved away
from in seconds::

    build/configure.sh --install-cpp --cpp-backends MESHIO   # build and install it
    python tools/check_cpp_notebooks.py --prefix <prefix>
    python tools/check_cpp_notebooks.py --prefix <prefix> 03_mesh_operations 10_primitives

Without a library to link, only what needs no compiler is checked: that each notebook
has code cells which can be read, and that every header they include exists. ``--out``
keeps the programs::

    python tools/check_cpp_notebooks.py
    python tools/check_cpp_notebooks.py --out build/nb

The interpreter takes declarations and statements in one stream. A program does not, so
each cell is split at its top-level statements: a declaration stays where it is, at
namespace scope, and a run of statements becomes the initializer of a variable, which
C++ runs in the order of the file. ``xcpp::display`` is a stub that checks that the
image it is given is not empty. The single header is included for its declarations; its
implementation comes from the library.

Where xeus-cpp is installed (conda-forge, with ``nbclient``), ``--kernel`` runs the
notebooks as they are, the single header interpreted: some four minutes and 5 GB for
each. Only that finds code which a compiler takes and the interpreter does not::

    python tools/check_cpp_notebooks.py --kernel xcpp20 10_primitives
"""

from __future__ import annotations

import argparse
import json
import os
import pathlib
import re
import shlex
import subprocess
import sys
import tempfile

REPO = pathlib.Path(__file__).resolve().parents[1]
NOTEBOOKS = REPO / "example" / "cpp"
INCLUDE_DIRS = (REPO / "src" / "cpp" / "include", NOTEBOOKS)
_INCLUDE = re.compile(r'^\s*#\s*include\s+"([^"]+)"', re.M)

STUB = r"""#pragma once
#include <map>
#include <stdexcept>
#include <string>
namespace nl {
struct json : std::map<std::string, std::string> {
    static json object() { return {}; }
};
}  // namespace nl
namespace xcpp {
template <class T>
void display(const T& rValue) {
    const nl::json bundle = mime_bundle_repr(rValue);
    for (const auto& [mime, text] : bundle)
        if (!text.empty())
            return;
    throw std::runtime_error("xcpp::display was given an empty image");
}
}  // namespace xcpp
"""

_TOKEN = re.compile(
    r"""//[^\n]*|/\*.*?\*/"""  # comments
    r'''|R"(?P<delim>[^(\s]*)\(.*?\)(?P=delim)"'''  # raw strings
    r"""|"(?:\\.|[^"\\\n])*"|'(?:\\.|[^'\\\n])*'"""  # strings and characters
    r"""|(?m:^[ \t]*\#(?:\\\n|[^\n])*)"""  # preprocessor lines
    r"""|\w+|\s+|.""",
    re.S,
)
_BLOCK_STATEMENT = {"for", "while", "if", "switch", "do", "try"}
_DECLARATION = {
    "struct", "class", "enum", "union", "template", "using", "namespace", "typedef",
    "inline", "static", "constexpr", "const", "auto", "extern", "unsigned",
}  # fmt: skip
_NO_OBJECT = {"struct", "class", "enum", "union", "template", "namespace", "typedef"}
_EXPRESSION = {"return", "throw", "delete", "new", "co_return", "goto", "break"}


def statements(source):
    """The top-level statements of a cell, each with the space and comments before it."""
    out, text, code, depth = [], "", [], 0

    def flush():
        nonlocal text, code
        if text.strip():
            out.append((text, code))
        text, code = "", []

    tokens = [m.group() for m in _TOKEN.finditer(source)]
    for i, tok in enumerate(tokens):
        plain = not (tok.isspace() or tok.startswith(("//", "/*")))
        if tok.lstrip().startswith("#") and depth == 0:
            if code:
                raise ValueError(f"preprocessor line inside a statement: {tok.strip()}")
            text += tok
            code = [tok.strip()]
            flush()
            continue
        text += tok
        if not plain:
            continue
        code.append(tok)
        if tok in "([{":
            depth += 1
        elif tok in ")]}":
            depth -= 1
        if depth:
            continue
        if tok == ";":
            flush()
        elif tok == "}":
            after = next(
                (
                    t
                    for t in tokens[i + 1 :]
                    if not (t.isspace() or t.startswith(("//", "/*")))
                ),
                "",
            )
            first = code[0]
            if first in _BLOCK_STATEMENT:
                if not (
                    (first == "if" and after == "else")
                    or (first == "try" and after == "catch")
                    or (first == "do" and after == "while")
                ):
                    flush()
            elif first in ("{", "namespace") or _is_function(code):
                flush()
    if depth:
        raise ValueError("unbalanced brackets")
    flush()
    return out


def _is_function(code):
    """``type name(args) {``: the definition of a function, which ends at its brace."""
    joined = " ".join(code)
    head = joined.split("{", 1)[0]
    return bool(
        "=" not in head
        and re.search(r"[\w>&*] [\w]+ \(.*\) (const |noexcept )*$", head)
    )


def is_declaration(code):
    """Whether a statement declares something, so belongs at namespace scope."""
    first = code[0]
    if first.startswith("#") or first in _DECLARATION:
        return True
    if (
        first in _BLOCK_STATEMENT
        or first in _EXPRESSION
        or not re.match(r"[A-Za-z_]", first)
    ):
        return False
    # `Type<...>::Name* name`: a type, then a name.
    i, depth = 1, 0
    while i < len(code):
        tok = code[i]
        if tok == "<":
            depth += 1
        elif tok == ">" and depth:
            depth -= 1
        elif depth and tok in ";{":
            return False
        elif not depth and tok not in ":&*":
            if re.match(r"[A-Za-z_]", tok) and code[i - 1] != ":":
                return True
            if not re.match(r"[A-Za-z_]", tok):
                return False
        i += 1
    return False


def early_constants(source):
    """The constants a cell computes after something else, which xeus-cpp does first.

    clang-repl runs the initialiser of a namespace-scope ``const`` object before the
    statements above it in the same cell, so it reads their variables too early.
    Pointers and references to const are in order, and a literal needs none.
    """
    found, later = [], False
    for text, code in statements(source):
        if not code or code[0].startswith("#") or code[0] == "using":
            continue
        if not is_declaration(code):
            later = True
            continue
        if code[0] in _NO_OBJECT or _is_function(code):
            continue
        head, _, value = " ".join(code).partition(" = ")
        if (
            code[0] == "const"
            and later
            and "(" in value
            and not re.search("[*&]", head)
        ):
            found.append(text.strip().split(" = ")[0])
        later = True
    return found


def program(notebook):
    """The C++ program a notebook's code cells make."""
    cells = json.loads(notebook.read_text(encoding="utf-8"))["cells"]
    parts, runs = [], 0
    for number, cell in enumerate(cells):
        if cell["cell_type"] != "code":
            continue
        source = "".join(cell["source"])
        parts.append(f'#line 1 "{notebook.name}[{number}]"')
        pending = ""

        def run():
            nonlocal pending, runs
            if pending:
                name = f"nb_run_{runs}"
                parts.append(
                    f"static const int {name} = [] {{{pending}\nreturn 0; }}();"
                )
                runs += 1
                pending = ""

        try:
            pieces = statements(source)
        except ValueError as exc:
            raise SystemExit(f"{notebook.name}[{number}]: {exc}") from exc
        line = 1
        for text, code in pieces:
            if code and code[0].startswith("#") and "_IMPLEMENTATION" in code[0]:
                line += text.count("\n")
                continue
            if code and is_declaration(code):
                run()
                parts.append(f'#line {line} "{notebook.name}[{number}]"\n{text}')
            elif code:
                if not pending:
                    pending = f'\n#line {line} "{notebook.name}[{number}]"\n'
                pending += text
            line += text.count("\n")
        run()
    parts.append("int main() { return 0; }")
    return "\n".join(parts) + "\n"


def missing_includes(text):
    """The quoted headers a program includes that are not in the repository."""
    return [
        name
        for name in dict.fromkeys(_INCLUDE.findall(text))
        if not any((d / name).is_file() for d in INCLUDE_DIRS)
    ]


def workspace(root):
    """A folder laid out as the notebooks expect theirs, for what they write."""
    work = root / "example" / "cpp"
    work.mkdir(parents=True)
    for name in ("example.vtu", "mio_notebook.hpp"):
        (work / name).symlink_to(NOTEBOOKS / name)
    for name in ("src", "tests"):
        (root / name).symlink_to(REPO / name)
    return work


def run_on_kernel(path, kernel, work):
    """Execute a notebook on a Jupyter kernel; its first error, or ``None``."""
    import nbformat
    from nbclient import NotebookClient
    from nbclient.exceptions import CellExecutionError, DeadKernelError

    client = NotebookClient(
        nbformat.read(path, as_version=4),
        kernel_name=kernel,
        timeout=3600,
        resources={"metadata": {"path": str(work)}},
    )
    try:
        client.execute()
    except (CellExecutionError, DeadKernelError) as exc:
        return str(exc)
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("notebooks", nargs="*", help="names to check (default: all)")
    ap.add_argument("--prefix", help="where the C++ API is installed")
    ap.add_argument("--link", default="", help="linker arguments instead of --prefix")
    ap.add_argument("--cxx", default=os.environ.get("CXX", "c++"))
    ap.add_argument("--out", type=pathlib.Path, help="keep the programs here")
    ap.add_argument("--no-run", action="store_true", help="compile and link only")
    ap.add_argument("--kernel", help="run on this Jupyter kernel, such as xcpp20")
    args = ap.parse_args(argv)
    paths = sorted(NOTEBOOKS.glob("*.ipynb"))
    if args.notebooks:
        wanted = {
            pathlib.PurePath(name).name.removesuffix(".ipynb")
            for name in args.notebooks
        }
        paths = [p for p in paths if p.stem in wanted]
        if len(paths) != len(wanted):
            ap.error("no such notebook")
    link = shlex.split(args.link)
    if args.prefix:
        libdirs = [pathlib.Path(args.prefix) / n for n in ("lib", "lib64")]
        env = dict(os.environ)
        env["PKG_CONFIG_PATH"] = ":".join(str(d / "pkgconfig") for d in libdirs)
        libs = subprocess.run(
            ["pkg-config", "--libs", "--static", "meshioplusplus-cxx"],
            env=env,
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        link += [f"-Wl,-rpath,{d}" for d in libdirs if d.is_dir()] + shlex.split(libs)
    failed = []
    for path in paths:
        text = program(path)
        missing = missing_includes(text)
        early = [
            name
            for cell in json.loads(path.read_text(encoding="utf-8"))["cells"]
            if cell["cell_type"] == "code"
            for name in early_constants("".join(cell["source"]))
        ]
        if missing or early or "nb_run_" not in text:
            why = (
                f"no such header: {missing}"
                if missing
                else (
                    f"xeus-cpp computes these first, drop const: {early}"
                    if early
                    else "no code cells"
                )
            )
            print(f"FAIL {path.name}: {why}", file=sys.stderr)
            failed.append(path.name)
        if args.out:
            args.out.mkdir(parents=True, exist_ok=True)
            (args.out / f"{path.stem}.cpp").write_text(text, encoding="utf-8")
    if failed:
        return 1
    if args.kernel:
        for path in paths:
            with tempfile.TemporaryDirectory() as tmp:
                error = run_on_kernel(path, args.kernel, workspace(pathlib.Path(tmp)))
            print(f"{'FAIL' if error else 'ok  '} {path.name}", flush=True)
            if error:
                # The names a JIT error lists run to thousands of lines.
                print(error[:4000], file=sys.stderr)
                failed.append(path.name)
        return 1 if failed else 0
    if not link:
        print(f"C++ notebooks OK: {len(paths)} checked, none compiled")
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        (tmp / "xcpp").mkdir()
        (tmp / "xcpp" / "xdisplay.hpp").write_text(STUB)
        # Cells read the example mesh and ../../tests, and write to the current folder.
        work = workspace(tmp)
        for path in paths:
            source, binary = tmp / f"{path.stem}.cpp", tmp / path.stem
            source.write_text(program(path), encoding="utf-8")
            command = [
                args.cxx,
                "-std=c++20",
                "-O0",
                "-w",
                f"-I{tmp}",
                f"-I{NOTEBOOKS}",
            ]
            command += [str(source), "-o", str(binary), *link, "-pthread"]
            ok = subprocess.run(command).returncode == 0
            if ok and not args.no_run:
                ok = subprocess.run([str(binary)], cwd=work).returncode == 0
            print(f"{'ok  ' if ok else 'FAIL'} {path.name}", flush=True)
            if not ok:
                failed.append(path.name)
    if failed:
        print("failed: " + ", ".join(failed), file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
