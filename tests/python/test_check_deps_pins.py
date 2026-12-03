"""Unit tests for tools/check_deps_pins.py."""

import importlib.util
import pathlib

REPO = pathlib.Path(__file__).resolve().parents[2]


def _load():
    spec = importlib.util.spec_from_file_location(
        "check_deps_pins", REPO / "tools" / "check_deps_pins.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_parse_pins_reads_all_tracked_keys():
    mod = _load()
    pins = mod.parse_pins()
    for key in mod.UPSTREAM_REPOS:
        assert key in pins and pins[key], f"missing pin for {key}"


def test_normalize_tag():
    mod = _load()
    assert mod.normalize_tag("v1.14.6") == "1.14.6"
    assert mod.normalize_tag("hdf5_1_14_6") == "1.14.6"
    assert mod.normalize_tag("release-3.5.5") == "3.5.5"
