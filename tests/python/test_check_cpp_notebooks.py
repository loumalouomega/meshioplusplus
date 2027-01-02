"""``tools/check_cpp_notebooks.py``: how a notebook's cells become one program."""

import importlib.util
import json
import pathlib
import re

import pytest

REPO = pathlib.Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def tool():
    spec = importlib.util.spec_from_file_location(
        "check_cpp_notebooks", REPO / "tools" / "check_cpp_notebooks.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize(
    "source, kinds",
    [
        ("int a = 1; a += 2;", "ds"),
        ("std::cout << a << '\\n';  // int b;", "s"),
        ("auto [x, y] = f(); g(x);", "ds"),
        ("std::vector<std::array<int, 3>> v = {{1, 2, 3}};", "d"),
        ("const Mesh& m = r.mMesh; m.NumPoints();", "ds"),
        ("mesh.AddPointData(name, x);", "s"),
        ("double f(int n) { return n; }\nf(3);", "ds"),
        ("template <class T> T id(T v) { return v; }\nint z = id(2);", "dd"),
        ("struct P { int x; };\nP p{1};", "dd"),
        ("{ int hidden = 1; use(hidden); }\nint shown;", "sd"),
        ("if (a) { b(); } else { c(); }\nd();", "ss"),
        ("for (int i = 0; i < 3; ++i) { g(i); }", "s"),
        ("auto f = [](int v) { return v; };\nf(1);", "ds"),
        ('const char* s = "a; {b"; puts(s);', "ds"),
        ('#include <map>\nstd::map<int, int> m;\nm["; // "] = 1;', "dds"),
        ("try { f(); } catch (const E& e) { g(); }", "s"),
        ("a < b;", "s"),
    ],
)
def test_statements(tool, source, kinds):
    pieces = tool.statements(source)
    assert "".join(text for text, _ in pieces) == source.rstrip()
    assert "".join("ds"[not tool.is_declaration(c)] for _, c in pieces if c) == kinds


def test_program_keeps_the_order_and_drops_the_implementation(tool, tmp_path):
    cells = [
        "#define X_IMPLEMENTATION\n#include <cstdio>\n",
        "int a = 1;\na = 2;\nint b = a;\n",
    ]
    path = tmp_path / "n.ipynb"
    path.write_text(
        json.dumps({"cells": [{"cell_type": "code", "source": [c]} for c in cells]})
    )
    text = tool.program(path)
    assert "IMPLEMENTATION" not in text and "#include <cstdio>" in text
    assert text.index("int a = 1;") < text.index("a = 2;") < text.index("int b = a;")
    assert '#line 2 "n.ipynb[1]"' in text


def test_every_notebook_is_understood(tool, tmp_path, capsys):
    notebooks = sorted((REPO / "example" / "cpp").glob("*.ipynb"))
    assert len(notebooks) >= 11
    assert tool.main(["--out", str(tmp_path)]) == 0
    assert "none compiled" in capsys.readouterr().out
    assert [p.stem for p in sorted(tmp_path.glob("*.cpp"))] == [
        p.stem for p in notebooks
    ]


def test_a_header_that_is_gone_is_named(tool):
    assert tool.missing_includes('#include "mio_notebook.hpp"\n') == []
    assert tool.missing_includes('#include "gone.hpp"\n') == ["gone.hpp"]


def test_every_notebook_runs_on_the_kernel_in_ci():
    workflow = (REPO / ".github" / "workflows" / "notebooks.yml").read_text()
    named = re.findall(r"^ +notebooks: (\d\d_.*)$", workflow, re.M)
    notebooks = (REPO / "example" / "cpp").glob("*.ipynb")
    assert sorted(" ".join(named).split()) == sorted(p.stem for p in notebooks)


def test_constants_the_kernel_computes_too_early(tool):
    early = tool.early_constants
    assert early("int a = 1;\na = 5;\nconst int k = f(a);\n") == ["const int k"]
    assert early("const int k = f(1);\n") == []
    assert early("int a = 1;\nconst int k = 3;\nconst int* p = g(a);\n") == []
    assert early("int a = 1;\n{ const int k = f(a); }\n") == []
