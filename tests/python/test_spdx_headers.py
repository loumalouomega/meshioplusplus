"""tools/add_spdx_headers.py: every installed header names its licence."""

import importlib.util
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "tools" / "add_spdx_headers.py"

TAG = "SPDX-License-" "Identifier: MIT"  # split, or `reuse lint` reads it as a tag

pytestmark = pytest.mark.skipif(not SCRIPT.exists(), reason="needs the repository")


@pytest.fixture(scope="module")
def tool():
    spec = importlib.util.spec_from_file_location("add_spdx_headers", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_every_installed_header_has_the_line(tool, capsys):
    assert tool.main(["--check"]) == 0, capsys.readouterr().out


@pytest.mark.parametrize(
    "text, prefix",
    [
        ("// art\n//  License:         MIT License\n// x\n#pragma once\n", "//"),
        ("/*\n *  License:         MIT License\n */\n", " *"),
    ],
)
def test_the_line_goes_under_the_license(tool, tmp_path, text, prefix):
    path = tmp_path / "a.hpp"
    path.write_text(text, encoding="utf-8")
    assert tool.main(["--check", str(path)]) == 1
    assert path.read_text(encoding="utf-8") == text

    assert tool.main([str(path)]) == 0
    lines = path.read_text(encoding="utf-8").splitlines()
    assert lines[2] == f"{prefix}                   {TAG}"
    assert [line for i, line in enumerate(lines) if i != 2] == text.splitlines()

    once = path.read_bytes()
    assert tool.main([str(path)]) == 0
    assert path.read_bytes() == once


def test_a_header_without_a_banner_gets_one(tool, tmp_path):
    path = tmp_path / "b.hpp"
    path.write_text("#pragma once\nint f();\n", encoding="utf-8")
    assert tool.main([str(path)]) == 0
    text = path.read_text(encoding="utf-8")
    assert text.endswith("#pragma once\nint f();\n")
    assert text.count(TAG) == 1
    assert "Main authors:" in text
