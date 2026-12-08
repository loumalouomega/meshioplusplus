"""Unit tests for the generalized Clang-Tidy runner tools/tidy_report.py (roadmap 3.5.1)."""

from __future__ import annotations

import importlib.util
import pathlib

REPO = pathlib.Path(__file__).resolve().parents[2]
_SPEC = importlib.util.spec_from_file_location(
    "tidy_report", REPO / "tools" / "tidy_report.py"
)
assert _SPEC and _SPEC.loader
tr = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(tr)


def test_parse_diagnostics_supports_arbitrary_check_families():
    src = REPO / "src" / "cpp" / "src" / "operations" / "smooth.cpp"
    out = (
        f"{src}:42:7: warning: narrowing conversion [bugprone-narrowing-conversions]\n"
        f"{src}:99:3: warning: unnecessary copy [performance-unnecessary-value-param]\n"
        f"/usr/include/vector:10:1: warning: system header [bugprone-foo]\n"
    )
    bugprone = tr.parse_diagnostics(
        out, REPO, enabled_checks={"bugprone-narrowing-conversions"}
    )
    assert len(bugprone) == 1
    assert bugprone[0]["check"] == "bugprone-narrowing-conversions"
    assert bugprone[0]["file"] == "src/cpp/src/operations/smooth.cpp"
    assert bugprone[0]["review"] == "implementation"

    both = tr.parse_diagnostics(
        out,
        REPO,
        enabled_checks={
            "bugprone-narrowing-conversions",
            "performance-unnecessary-value-param",
        },
    )
    assert len(both) == 2


def test_compare_baseline_ignores_line_numbers_and_flags_new_findings():
    base = [
        {
            "file": "src/cpp/src/a.cpp",
            "line": 10,
            "check": "bugprone-branch-clone",
            "message": "repeated branch",
        },
        {
            "file": "src/cpp/src/b.cpp",
            "line": 20,
            "check": "bugprone-use-after-move",
            "message": "used after move",
        },
    ]
    # First finding moved lines (still baselined); second resolved; third is new.
    cur = [
        {
            "file": "src/cpp/src/a.cpp",
            "line": 55,
            "check": "bugprone-branch-clone",
            "message": "repeated branch",
        },
        {
            "file": "src/cpp/src/c.cpp",
            "line": 12,
            "check": "bugprone-sizeof-expression",
            "message": "suspicious sizeof",
        },
    ]
    new_f, resolved = tr.compare_baseline(cur, base)
    assert [d["file"] for d in new_f] == ["src/cpp/src/c.cpp"]
    assert [d["file"] for d in resolved] == ["src/cpp/src/b.cpp"]


def test_check_options_come_from_clang_tidy_file():
    keys = {o["key"] for o in tr.check_options()}
    assert "readability-identifier-naming.ClassCase" in keys
    config = tr.tidy_config("-*,readability-identifier-naming")
    assert config["CheckOptions"] == tr.check_options()


def test_config_checks_is_one_line_and_leaves_include_cleaner_to_its_own_gate():
    checks = tr.config_checks()
    assert "\n" not in checks and " " not in checks
    assert checks.startswith("-*,bugprone-*")
    assert "-misc-include-cleaner" in checks


def test_committed_baselines_are_well_formed_and_sorted():
    import json

    files = sorted((REPO / "tools" / "tidy").glob("*.json"))
    assert {f.stem for f in files} >= {"bugprone", "cert", "performance", "readability"}
    for path in files:
        doc = json.loads(path.read_text(encoding="utf-8"))
        assert doc["schema_version"] == 1 and doc["family"] == path.stem
        rows = doc["diagnostics"]
        assert isinstance(rows, list), path  # an empty baseline (misc) is the goal
        keys = [(r["file"], r["line"]) for r in rows]
        assert keys == sorted(keys), f"{path.name} is not sorted"
        assert all(r["check"].startswith(path.stem + "-") for r in rows)
        assert not any("third_party" in r["file"] for r in rows)
