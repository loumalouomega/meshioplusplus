"""Tests for transitive private-header closure in tools/amalgamate (roadmap 3.32)."""

from __future__ import annotations

import importlib.util
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
AMALG_PY = ROOT / "tools" / "amalgamate" / "amalgamate.py"


def _load_amalgamate():
    spec = importlib.util.spec_from_file_location("amalgamate_mod", AMALG_PY)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_close_private_deps_diamond_and_cycle():
    mod = _load_amalgamate()
    src = pathlib.Path("a.cpp")
    h_left = pathlib.Path("left.hpp")
    h_right = pathlib.Path("right.hpp")
    h_leaf = pathlib.Path("leaf.hpp")
    h_emitted = pathlib.Path("public.hpp")

    deps = {
        src: [h_left, h_right, h_emitted],
        h_left: [h_leaf, h_right],
        h_right: [h_leaf, h_left],  # guarded cycle
        h_leaf: [],
        h_emitted: [],
    }
    ordered = mod.close_private_deps([src], lambda p: deps.get(p, []), {h_emitted})
    assert h_emitted not in ordered
    assert set(ordered) == {h_left, h_right, h_leaf}
    assert ordered.index(h_leaf) < ordered.index(h_left)
    assert ordered.index(h_leaf) < ordered.index(h_right)
    # Deterministic on repeat.
    assert ordered == mod.close_private_deps(
        [src], lambda p: deps.get(p, []), {h_emitted}
    )


def test_the_single_header_has_no_viewer():
    # The Polyscope provider belongs to the CLI and its plugin, and no macro guards it.
    header = ROOT / "src/single_include/meshioplusplus/meshioplusplus.hpp"
    with open(header, encoding="utf-8") as f:
        includes = [line for line in f if line.startswith("#include")]
    assert includes
    assert not [line for line in includes if "polyscope" in line]
