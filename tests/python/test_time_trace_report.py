"""``tools/time_trace_report.py``: the summary of Clang's ``-ftime-trace`` files."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))

import time_trace_report  # noqa: E402


def _trace(path, events):
    path.write_text(json.dumps({"traceEvents": events}))
    path.with_suffix(".o").write_bytes(b"")


def _event(name, seconds, detail=None, ph="X", **extra):
    out = {"name": name, "ph": ph, "dur": int(seconds * 1e6), **extra}
    return out if detail is None else {**out, "args": {"detail": detail}}


def test_family_drops_nested_arguments():
    family = time_trace_report.family
    assert (
        family("std::vector<std::pair<int, A<3>>>::resize") == "std::vector<>::resize"
    )
    assert family("plain") == "plain"


def test_adds_up_units_headers_and_templates(tmp_path, capsys):
    # A complete event, and the begin/end pair Clang 17 replaced it with.
    _trace(
        tmp_path / "a.cpp.json",
        [
            _event("ExecuteCompiler", 4),
            _event("Source", 1.5, "/usr/include/x.hpp"),
            _event("InstantiateClass", 1, "V<int>"),
        ],
    )
    _trace(
        tmp_path / "b.cpp.json",
        [
            _event("ExecuteCompiler", 2),
            {
                "name": "Source",
                "ph": "b",
                "id": 1,
                "ts": 0,
                "args": {"detail": "x.hpp"},
            },
            {"name": "Source", "ph": "e", "id": 1, "ts": 500000},
            _event("InstantiateFunction", 0.5, "V<char>"),
        ],
    )
    (tmp_path / "compile_commands.json").write_text("[]")
    assert time_trace_report.main([str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "2 units, 6 s of compiler time" in out
    assert "| `a.cpp` | 4.0 | 1 |" in out
    assert "| `x.hpp` | 2.0 | 2 |" in out
    assert "| `V<>` | 1.5 | 2 |" in out


def test_fails_without_a_trace(tmp_path, capsys):
    assert time_trace_report.main([str(tmp_path)]) == 1
    assert "no -ftime-trace files" in capsys.readouterr().err
