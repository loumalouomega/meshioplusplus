"""Tests for OpenSCAD (`.scad`, `.csg`) CAD input format."""

import io
import json
import math
import os
import stat
import sys

import pytest

import meshioplusplus as mp
from meshioplusplus import _core

HAS_OCCT = bool(_core is not None and getattr(_core, "__has_occt__", False))


def test_format_registered():
    assert "openscad" in mp.extension_to_filetypes.get(".scad", [])
    assert "openscad" in mp.extension_to_filetypes.get(".csg", [])
    assert hasattr(mp, "openscad")


@pytest.mark.skipif(not HAS_OCCT, reason="OpenCASCADE backend not available")
def test_read_csg_boolean_and_downstream_cad(tmp_path):
    csg = tmp_path / "bracket.csg"
    csg.write_text(
        """
        group() {
            difference() {
                cube(size = [20, 10, 5], center = true);
                cylinder($fn = 32, h = 10, r1 = 2, r2 = 2, center = true);
            }
        }
        """,
        encoding="utf-8",
    )
    mesh = mp.read(csg)
    assert len(mesh.points) > 0
    assert "brep" in mesh.info
    assert len(mesh.info["brep"]["faces"]) > 0
    assert float(mesh.field_data["meshio:length_unit"].flat[0]) == pytest.approx(1e-3)

    # Mass properties close to analytic volume: 20*10*5 - pi*2^2*5
    expected_vol = 1000.0 - 20.0 * math.pi
    props = mp.mass_properties(mesh)
    assert props["total"]["measure"] == pytest.approx(expected_vol, abs=2.5)

    # Export B-rep to CAD JSON and remesh with mesh_cad_surface
    cad_json = tmp_path / "bracket.cad.json"
    mp.write(cad_json, mesh)
    assert cad_json.exists()

    surf, report = mp.mesh_cad_surface(mesh, target_size=2.0, return_report=True)
    assert len(surf.points) > 0
    assert report["num_failed"] == 0


@pytest.mark.skipif(not HAS_OCCT, reason="OpenCASCADE backend not available")
def test_read_csg_warnings_and_use_max_fn(tmp_path):
    csg = tmp_path / "hex.csg"
    csg.write_text(
        """
        group() {
            cylinder($fn = 6, h = 10, r1 = 4, r2 = 4, center = false);
            hull() { cube(size = 1); }
        }
        """,
        encoding="utf-8",
    )
    mesh = mp.openscad.read(csg, use_max_fn=16)
    # 6 planar sides + 2 caps = 8 faces
    assert len(mesh.info["brep"]["faces"]) == 8
    extra = json.loads(mesh.info["brep"]["extra"])
    assert any("hull" in w for w in extra.get("warnings", []))


@pytest.mark.skipif(not HAS_OCCT, reason="OpenCASCADE backend not available")
@pytest.mark.skipif(sys.platform == "win32", reason="POSIX shell stub test")
def test_scad_stub_error_and_timeout(tmp_path):
    scad = tmp_path / "part.scad"
    scad.write_text("cube(10);\n", encoding="utf-8")

    fail_stub = tmp_path / "fail.sh"
    fail_stub.write_text("#!/bin/sh\necho 'ERROR: bad syntax' >&2\nexit 1\n")
    fail_stub.chmod(fail_stub.stat().st_mode | stat.S_IXUSR)
    with pytest.raises(mp.ReadError, match="exited with code 1"):
        mp.openscad.read(scad, binary=str(fail_stub))

    slow_stub = tmp_path / "slow.sh"
    slow_stub.write_text("#!/bin/sh\nsleep 5\n")
    slow_stub.chmod(slow_stub.stat().st_mode | stat.S_IXUSR)
    with pytest.raises(mp.ReadError, match="timed out"):
        mp.openscad.read(scad, binary=str(slow_stub), timeout_ms=150)


@pytest.mark.skipif(not HAS_OCCT, reason="OpenCASCADE backend not available")
def test_live_openscad_script_with_defines_and_include(tmp_path):
    if not mp.openscad.available():
        pytest.skip("openscad executable not installed")

    (tmp_path / "dims.scad").write_text("hole_r = 2;\n", encoding="utf-8")
    scad = tmp_path / "part.scad"
    scad.write_text(
        """
        include <dims.scad>
        w = 10;
        difference() {
            cube([w, 10, 5], center = true);
            cylinder(h = 10, r = hole_r, $fn = 32, center = true);
        }
        """,
        encoding="utf-8",
    )
    mesh = mp.openscad.read(scad, deflection=0.05, defines={"w": 20})
    assert "brep" in mesh.info
    expected_vol = 1000.0 - 20.0 * math.pi
    props = mp.mass_properties(mesh)
    assert props["total"]["measure"] == pytest.approx(expected_vol, abs=2.5)
    assert os.path.exists(scad)


def test_scad_literals_for_define_values():
    from meshioplusplus.openscad import _format_scad_value as fmt

    assert fmt(True) == "true"
    assert fmt(False) == "false"
    assert fmt(3) == "3"
    assert fmt(2.5) == "2.5"
    assert fmt('a "b"') == '"a \\"b\\""'
    assert fmt([1, 2.5, True]) == "[1,2.5,true]"
    assert fmt((1, [2, 3])) == "[1,[2,3]]"
    for bad in (float("nan"), float("inf")):
        with pytest.raises(ValueError, match="non-finite"):
            fmt(bad)
    for bad in (None, {"a": 1}, object()):
        with pytest.raises(TypeError, match="unsupported -D value type"):
            fmt(bad)


def test_define_overrides_are_normalised():
    from meshioplusplus.openscad import _normalize_defines as norm

    assert norm(None) == []
    assert norm({}) == []
    assert norm({"w": 20, "label": "x"}) == [("w", "20"), ("label", '"x"')]
    assert norm([("a", 1), ("b", [1, 2])]) == [("a", "1"), ("b", "[1,2]")]
    for bad in ({"": 1}, {3: 1}, [(None, 1)]):
        with pytest.raises(ValueError, match="invalid -D variable name"):
            norm(bad)


def test_available_is_false_for_a_missing_binary(tmp_path):
    assert mp.openscad.available(str(tmp_path / "no-such-openscad")) is False
    assert isinstance(mp.openscad.available(), bool)


def test_read_needs_a_file_path():
    with pytest.raises(NotImplementedError, match="needs a file path"):
        mp.openscad.read(io.StringIO("cube(1);"))


@pytest.mark.skipif(HAS_OCCT, reason="only a build without OpenCASCADE refuses")
def test_read_without_opencascade_is_not_implemented(tmp_path):
    csg = tmp_path / "cube.csg"
    csg.write_text("cube(size = 1);\n", encoding="utf-8")
    with pytest.raises(NotImplementedError, match="OpenCASCADE"):
        mp.openscad.read(csg)
    with pytest.raises(NotImplementedError, match="OpenCASCADE"):
        mp.read(csg)


@pytest.mark.skipif(not HAS_OCCT, reason="OpenCASCADE backend not available")
@pytest.mark.skipif(sys.platform == "win32", reason="POSIX shell stub test")
def test_scad_stub_evaluation_passes_every_option(tmp_path, monkeypatch):
    scad = tmp_path / "part.scad"
    scad.write_text("cube(10);\n", encoding="utf-8")
    args_log = tmp_path / "args.txt"
    stub = tmp_path / "ok.sh"
    stub.write_text(
        "#!/bin/sh\n"
        f"echo \"$@\" > '{args_log}'\n"
        f"echo \"$OPENSCADPATH\" >> '{args_log}'\n"
        "echo 'WARNING: stub warning' >&2\n"
        'while [ $# -gt 0 ]; do\n  if [ "$1" = "-o" ]; then out="$2"; fi\n  shift\ndone\n'
        "printf 'cube(size = 2);\\n' > \"$out\"\n",
        encoding="utf-8",
    )
    stub.chmod(stub.stat().st_mode | stat.S_IXUSR)
    assert mp.openscad.available(str(stub))

    lib = tmp_path / "lib"
    mesh = mp.openscad.read(
        scad,
        deflection=0.05,
        binary=str(stub),
        backend="manifold",
        defines={"w": 20, "label": "x", "dims": [1, 2]},
        library_paths=[lib],
    )
    assert mp.mass_properties(mesh)["total"]["measure"] == pytest.approx(8.0, abs=0.01)
    extra = json.loads(mesh.info["brep"]["extra"])
    assert any("stub warning" in w for w in extra["warnings"])
    argv_line, path_line = args_log.read_text(encoding="utf-8").splitlines()[:2]
    assert "--backend=manifold" in argv_line
    assert "-D w=20" in argv_line
    assert '-D label="x"' in argv_line
    assert "-D dims=[1,2]" in argv_line
    assert path_line.startswith(str(lib))

    # The same stub found through the environment, through the registry.
    monkeypatch.setenv("OPENSCAD_BINARY", str(stub))
    assert mp.openscad.available()
    again = mp.read(scad)
    assert mp.mass_properties(again)["total"]["measure"] == pytest.approx(8.0, abs=0.01)

    with pytest.raises(mp.ReadError):
        mp.openscad.read(tmp_path / "absent.scad", binary=str(stub))
