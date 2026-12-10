"""The roadmap obeys the rules its "How this file works" section states (tools/check_roadmap.py)."""

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
TOOL = ROOT / "tools" / "check_roadmap.py"

pytestmark = pytest.mark.skipif(
    not (ROOT / "doc" / "roadmap.md").exists(), reason="needs the repository's doc/"
)


def _load():
    spec = importlib.util.spec_from_file_location("check_roadmap", TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _lint(tmp_path, text, capsys):
    path = tmp_path / "roadmap.md"
    path.write_text(text, encoding="utf-8")
    status = _load().main([str(path)])
    return status, capsys.readouterr().out


GOOD_ITEM = (
    "### 3.50 Something {#x}\n\nIntro. **S**\n\n- **State today.** It exists.\n"
    "- **Steps.**\n  - **3.50.1 One.** Do it.\n- **Done when.** A test passes.\n"
)


def test_the_roadmap_passes():
    done = subprocess.run([sys.executable, str(TOOL)], capture_output=True, text=True)
    assert done.returncode == 0, done.stdout


def test_a_complete_item_passes(tmp_path, capsys):
    status, out = _lint(tmp_path, "## 3. Quality\n\n" + GOOD_ITEM, capsys)
    assert status == 0, out


def test_duplicate_numbers_fail(tmp_path, capsys):
    status, out = _lint(tmp_path, "## 3. Q\n\n" + GOOD_ITEM + "\n" + GOOD_ITEM, capsys)
    assert status == 1 and "repeats" in out


def test_a_retired_number_cannot_come_back(tmp_path, capsys):
    status, out = _lint(
        tmp_path, "## 6. Back again\n\n" + GOOD_ITEM.replace("3.50", "6.1"), capsys
    )
    assert status == 1 and "retired" in out


def test_raw_math_fails(tmp_path, capsys):
    text = "## 3. Q\n\n" + GOOD_ITEM.replace("It exists.", r"It is $\mathbf{R}$.")
    status, out = _lint(tmp_path, text, capsys)
    assert status == 1 and "math" in out


def test_dollar_in_a_code_span_is_not_math(tmp_path, capsys):
    text = "## 3. Q\n\n" + GOOD_ITEM.replace(
        "It exists.", "It reads `$Nodes` and `$Elements`."
    )
    status, out = _lint(tmp_path, text, capsys)
    assert status == 0, out


def test_an_item_needs_an_effort_letter(tmp_path, capsys):
    status, out = _lint(
        tmp_path, "## 3. Q\n\n" + GOOD_ITEM.replace(" **S**", ""), capsys
    )
    assert status == 1 and "effort" in out


def test_an_item_needs_its_blocks(tmp_path, capsys):
    text = "## 3. Q\n\n" + GOOD_ITEM.replace("- **Done when.** A test passes.\n", "")
    status, out = _lint(tmp_path, text, capsys)
    assert status == 1 and "lacks done" in out


def test_a_wrapped_paragraph_fails(tmp_path, capsys):
    text = "## 3. Q\n\n" + GOOD_ITEM.replace(
        "Intro. **S**", "Intro that is\nwrapped by hand. **S**"
    )
    status, out = _lint(tmp_path, text, capsys)
    assert status == 1 and "one line per paragraph" in out
