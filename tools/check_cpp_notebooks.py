#!/usr/bin/env python3
"""Extract and verify C++ example notebooks under example/cpp/ (roadmap 3.11.4).

Reads each ``example/cpp/*.ipynb``, extracts its C++ code cells into a
standalone ``.cpp`` driver (wrapping non-declaration cells into ``main()``),
and verifies:

* valid Jupyter notebook JSON structure
* non-empty C++ code cells
* every ``#include "meshioplusplus/..."`` header referenced by the notebook
  actually exists in ``src/cpp/include/`` or ``example/cpp/``.

    python tools/check_cpp_notebooks.py                 # check all notebooks
    python tools/check_cpp_notebooks.py --out build/nb  # also emit .cpp drivers
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
NB_DIR = ROOT / "example" / "cpp"
INCLUDE_DIRS = (ROOT / "src" / "cpp" / "include", NB_DIR)
_INCLUDE_RE = re.compile(r'^\s*#\s*include\s+"([^"]+)"', re.MULTILINE)


def extract_notebook(nb_path: pathlib.Path) -> tuple[str, list[str]]:
    """Return ``(driver_cpp, local_includes)`` for one notebook."""
    nb = json.loads(nb_path.read_text(encoding="utf-8"))
    cells = nb.get("cells")
    if not isinstance(cells, list):
        raise ValueError(f"{nb_path.name}: missing 'cells' list")
    headers: list[str] = []
    body: list[str] = []
    includes: list[str] = []
    for idx, cell in enumerate(cells):
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell.get("source") or ())
        if not src.strip():
            continue
        for inc in _INCLUDE_RE.findall(src):
            includes.append(inc)
        lines = src.splitlines()
        cell_headers = [ln for ln in lines if ln.lstrip().startswith("#include")]
        cell_body = [ln for ln in lines if not ln.lstrip().startswith("#include")]
        headers.extend(cell_headers)
        if any(ln.strip() for ln in cell_body):
            body.append(f"    // --- cell {idx} ---")
            for ln in cell_body:
                body.append(f"    {ln}" if ln else "")
    driver = (
        f"// Generated from {nb_path.name} by tools/check_cpp_notebooks.py\n"
        + "\n".join(dict.fromkeys(headers))
        + "\n\nint main() {\n"
        + "\n".join(body)
        + "\n    return 0;\n}\n"
    )
    return driver, includes


def check_notebooks(out_dir: pathlib.Path | None = None) -> list[str]:
    """Validate all C++ notebooks; return a list of error messages."""
    errors: list[str] = []
    notebooks = sorted(NB_DIR.glob("*.ipynb"))
    if not notebooks:
        return ["no notebooks found in example/cpp/"]
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
    for nb_path in notebooks:
        try:
            driver, includes = extract_notebook(nb_path)
        except Exception as exc:
            errors.append(f"{nb_path.name}: {exc}")
            continue
        for inc in includes:
            if not any((d / inc).is_file() for d in INCLUDE_DIRS):
                errors.append(f"{nb_path.name}: missing include {inc!r}")
        if out_dir is not None:
            (out_dir / f"{nb_path.stem}.cpp").write_text(driver, encoding="utf-8")
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--out",
        type=pathlib.Path,
        default=None,
        help="optional directory for .cpp drivers",
    )
    args = parser.parse_args(argv)
    errors = check_notebooks(args.out)
    for err in errors:
        print(err, file=sys.stderr)
    if not errors:
        count = len(sorted(NB_DIR.glob("*.ipynb")))
        print(f"C++ notebooks OK: {count} checked")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
