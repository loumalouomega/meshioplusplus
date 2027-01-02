"""Shared pytest configuration.

Reference fixtures under ``meshes/`` and ``input/`` live in Git LFS. A checkout
that skipped the fetch (CI uses ``lfs: false``) hands a reader a three-line
pointer file, which then fails as a parse error of the format under test. The
check below turns that into one message that names the command to run.
"""

import os
import pathlib
import re
import sys

import pytest

_HERE = pathlib.Path(__file__).parent
# The GUI package is pure Python and tested from the source tree.
sys.path.append(
    str(_HERE.parents[1] / "packages" / "python" / "meshioplusplus-gui" / "src")
)
_FIXTURE_ROOTS = ("meshes", "input")
_POINTER_MAGIC = b"version https://git-lfs.github.com/spec/v1"


def _is_pointer(path):
    try:
        with open(path, "rb") as f:
            return f.read(len(_POINTER_MAGIC)) == _POINTER_MAGIC
    except OSError:
        return False


def _pointer_directories():
    """Map ``<root>/<dir>`` (relative to this folder) to its LFS pointer files."""
    found = {}
    for root in _FIXTURE_ROOTS:
        base = _HERE / root
        if not base.is_dir():
            continue
        for path in sorted(base.rglob("*")):
            if path.is_file() and _is_pointer(path):
                top = path.relative_to(base).parts[0]
                found.setdefault(f"{root}/{top}", []).append(path)
    return found


def _modules_text(session):
    texts = []
    for path in {pathlib.Path(str(item.fspath)) for item in session.items}:
        try:
            texts.append(path.read_text(encoding="utf-8", errors="replace"))
        except OSError:
            continue
    return texts


def pytest_collection_finish(session):
    """Stop with one message when a collected module reads an unfetched fixture."""
    if not session.items:
        return
    pointers = _pointer_directories()
    if not pointers:
        return
    texts = _modules_text(session)
    hit = {}
    for key, files in pointers.items():
        root, name = key.split("/", 1)
        # Only a path built from the fixture root and the directory counts: a bare
        # "vtu" is a format name in most test modules, and must not stop the run.
        pattern = re.compile(
            r"""["']%(r)s["']\s*[/,]\s*["']%(n)s["']|\b%(r)s/%(n)s\b"""
            % {"r": re.escape(root), "n": re.escape(name)}
        )
        if any(pattern.search(t) for t in texts):
            hit[key] = files
    if not hit:
        return
    includes = ",".join(f"tests/python/{key}" for key in sorted(hit))
    count = sum(len(v) for v in hit.values())
    pytest.exit(
        f"{count} test fixture(s) are Git LFS pointers, not files "
        f"(in {', '.join(sorted(hit))}). Fetch them with:\n"
        f"    git lfs pull --include={includes}",
        returncode=4,
    )


def pytest_collection_modifyitems(config, items):
    """The core-only matrix still runs the desktop's Qt-free calculations."""
    if config.pluginmanager.hasplugin("pytest-qt"):
        return
    needs_qt = pytest.mark.skip(reason="requires the optional pytest-qt plugin")
    for item in items:
        if (
            item.name.startswith("test_")
            and item.path.name.startswith("test_gui")
            and {"qtbot", "qapp"}.intersection(getattr(item, "fixturenames", ()))
        ):
            item.add_marker(needs_qt)


@pytest.hookimpl(wrapper=True)
def pytest_runtest_makereport(item, call):
    """With ``MESHIOPLUSPLUS_FAIL_ON_SKIP`` set, a test that skips itself fails: the
    ``crosscheck`` job installs every program its tests need."""
    report = yield
    if report.skipped and os.environ.get("MESHIOPLUSPLUS_FAIL_ON_SKIP") == "1":
        reason = report.longrepr[2] if isinstance(report.longrepr, tuple) else ""
        report.outcome = "failed"
        report.longrepr = f"skipped, which this job does not allow: {reason}"
    return report


@pytest.fixture(autouse=True)
def _no_leftover_provenance_notes():
    """Start each test with no provenance note of the one before it.

    A format's own ``write`` resets nothing (``meshioplusplus.write`` does), so
    a note raised by one test would lead the next file written this way.
    """
    from meshioplusplus import _provenance

    _provenance.begin_write()
    yield


@pytest.fixture(autouse=True)
def _strict_core_is_read_again():
    """``MESHIOPLUSPLUS_STRICT_CORE`` is read once and kept: a test that sets it for
    itself must not decide for those that run after it in the same process."""
    yield
    fallback = sys.modules.get("meshioplusplus._fallback")
    if fallback is not None:
        fallback.set_strict_core(None)
