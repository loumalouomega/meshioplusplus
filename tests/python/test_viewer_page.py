"""tools/check_viewer_page.py: the committed viewer builds are made from the tree."""

import importlib.util
import json
import pathlib
import shutil

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
TOOL = ROOT / "tools" / "check_viewer_page.py"

pytestmark = pytest.mark.skipif(
    not (ROOT / "src" / "viewer" / "package-lock.json").exists(),
    reason="needs the repository's src/viewer",
)


@pytest.fixture(scope="module")
def tool():
    spec = importlib.util.spec_from_file_location("check_viewer_page", TOOL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def viewer(tool, tmp_path):
    """A copy of the viewer's sources, to change."""
    copy = tmp_path / "viewer"
    shutil.copytree(
        tool.VIEWER, copy, ignore=shutil.ignore_patterns("node_modules", "dist-*")
    )
    return copy


def test_the_committed_builds_are_current(tool, capsys):
    assert tool.main([]) == 0, capsys.readouterr().out


def test_a_changed_source_is_found(tool, viewer):
    # tokens.css is not a module of its own: style.css imports it.
    for name in ("src/main.ts", "src/tokens.css", "index.html"):
        path = viewer / name
        path.write_bytes(path.read_bytes() + b"\n")
    (viewer / "src" / "ui" / "menu.ts").unlink()
    assert sorted(tool.problems(tool.PAGE, viewer)) == [
        "index.html has changed",
        "src/main.ts has changed",
        "src/tokens.css has changed",
        "src/ui/menu.ts is gone",
    ]


def test_the_widget_is_held_to_its_sources(tool, viewer):
    path = viewer / "src" / "widget.ts"
    path.write_bytes(path.read_bytes() + b"\n")
    assert tool.problems(tool.WIDGET, viewer) == ["src/widget.ts has changed"]
    # The page has no part of the widget's code.
    assert tool.problems(tool.PAGE, viewer) == []


def test_windows_line_endings_are_no_change(tool, viewer):
    path = viewer / "src" / "main.ts"
    path.write_bytes(path.read_bytes().replace(b"\n", b"\r\n"))
    assert tool.problems(tool.PAGE, viewer) == []


def test_a_changed_package_is_found(tool, viewer):
    lock_path = viewer / "package-lock.json"
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    lock["packages"]["node_modules/@kitware/vtk.js"]["version"] = "99.0.0"
    lock_path.write_text(json.dumps(lock), encoding="utf-8")
    (found,) = tool.problems(tool.PAGE, viewer)
    assert found.startswith("@kitware/vtk.js is 99.0.0 in the lock file, not ")


def test_a_page_without_the_list_is_refused(tool, tmp_path, capsys):
    page = tmp_path / "viewer.html"
    page.write_text("<html></html>", encoding="utf-8")
    assert tool.main([str(page)]) == 1
    assert "does not say what it was built from" in capsys.readouterr().out
