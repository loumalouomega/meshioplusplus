"""Static guard against std::vector<bool> in parallel C++ files (roadmap 3.25.2).

``std::vector<bool>`` packs 8 elements per byte, so concurrent writes to
distinct indices inside ``parallel_for`` / ``parallel_for_bw`` are a C++ data
race. Files that invoke ``parallel_for`` or ``parallel_for_bw`` must use
``std::vector<std::uint8_t>`` instead (unless explicitly annotated with
``// allow-vector-bool: <reason>``).
"""

from __future__ import annotations

import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
CPP_ROOT = ROOT / "src" / "cpp"
_PAR_RE = re.compile(r"\bparallel_for(?:_bw)?\b")
_VEC_BOOL_RE = re.compile(r"\b(?:std::)?vector\s*<\s*bool\s*>")


def test_no_vector_bool_in_parallel_cpp_files():
    offenders: list[str] = []
    for path in sorted(CPP_ROOT.rglob("*")):
        if path.suffix not in (".cpp", ".hpp", ".h"):
            continue
        if "third_party" in path.parts:
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        if not _PAR_RE.search(text):
            continue
        for lineno, line in enumerate(text.splitlines(), 1):
            if _VEC_BOOL_RE.search(line) and "allow-vector-bool" not in line:
                rel = path.relative_to(ROOT)
                offenders.append(f"{rel}:{lineno}: {line.strip()}")
    assert not offenders, (
        "std::vector<bool> found in file(s) using parallel_for/parallel_for_bw; "
        "use std::vector<std::uint8_t> instead:\n" + "\n".join(offenders)
    )
