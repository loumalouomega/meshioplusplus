import contextlib
import glob
import io
import json
import os
import subprocess
import sys

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus._cli import _info as _cli_info
from meshioplusplus._regions import Region

from . import helpers


def _interface_mesh():
    return meshioplusplus.Mesh(
        np.array(
            [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]],
            dtype=float,
        ),
        [
            (
                "tetra",
                np.array([[0, 1, 2, 3], [0, 2, 1, 4]], dtype=np.int64),
            )
        ],
        regions=[
            Region("upper", "cell", [0], dim=3),
            Region("lower", "cell", [1], dim=3),
            Region("slave", "point", [0]),
        ],
    )


def _cli_json(args):
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        code = meshioplusplus._cli.main(args)
    assert code == 0
    return json.loads(output.getvalue())


def test_interface_python_cli_commands(tmp_path):
    input_path = tmp_path / "parts.vtu"
    meshioplusplus.write(input_path, _interface_mesh())

    adjacent = _cli_json(
        [
            "region-adjacency",
            str(input_path),
            str(tmp_path / "adjacent.vtu"),
            "--regions",
            "upper,lower",
            "--json",
        ]
    )
    assert adjacent == {"facets": 1, "measure": 0.5}

    found = _cli_json(
        [
            "find-interface",
            str(input_path),
            str(tmp_path / "interface.vtu"),
            "--region-a",
            "upper",
            "--region-b",
            "lower",
            "--json",
        ]
    )
    assert found["num_pairs"] == 1
    assert found["side_a"] == [[0, 3]]

    contacts = _cli_json(
        [
            "contact-pairs",
            str(input_path),
            str(input_path),
            "--slave-region",
            "slave",
            "--master-region",
            "lower",
            "--tolerance",
            "10",
            "--json",
        ]
    )
    assert contacts["num_pairs"] == 1
    assert contacts["pairs"][0]["master_cell"] == 1

    split = _cli_json(
        [
            "split-interface",
            str(input_path),
            str(tmp_path / "split.vtu"),
            "--side-entries",
            "[[0,3]]",
            "--add-cohesive",
            "--json",
        ]
    )
    assert split == {"num_duplicated_points": 3, "num_cohesive_cells": 1}


def _native_cli():
    """The newest built native CLI, or ``$MESHIOPLUSPLUS_NATIVE_CLI``; else skip."""
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    configured = os.environ.get("MESHIOPLUSPLUS_NATIVE_CLI")
    candidates = (
        [configured]
        if configured
        else glob.glob(os.path.join(root, "build", "*", "meshioplusplus"))
    )
    candidates = [
        p for p in candidates if p and os.path.isfile(p) and os.access(p, os.X_OK)
    ]
    if not candidates:
        pytest.skip("native CLI is not built")
    return max(candidates, key=os.path.getmtime)


@pytest.mark.parametrize("verb", ["convert", "c", "data", "ascii"])
def test_native_verbs_answer_to_help(verb):
    out = subprocess.run(
        [_native_cli(), verb, "--help"], capture_output=True, text=True, check=True
    )
    assert out.stdout.startswith("usage: meshioplusplus ")


def test_native_interface_cli_commands_when_available(tmp_path):
    native = _native_cli()
    input_path = tmp_path / "parts.vtu"
    meshioplusplus.write(input_path, _interface_mesh())

    commands = [
        [
            native,
            "region-adjacency",
            str(input_path),
            str(tmp_path / "adjacent.vtu"),
            "--regions",
            "upper,lower",
            "--json",
        ],
        [
            native,
            "find-interface",
            str(input_path),
            str(tmp_path / "interface.vtu"),
            "--region-a",
            "upper",
            "--region-b",
            "lower",
            "--json",
        ],
        [
            native,
            "contact-pairs",
            str(input_path),
            str(input_path),
            "--slave-region",
            "slave",
            "--master-region",
            "lower",
            "--tolerance",
            "10",
            "--json",
        ],
        [
            native,
            "split-interface",
            str(input_path),
            str(tmp_path / "split.vtu"),
            "--side-entries",
            "[[0,3]]",
            "--add-cohesive",
            "--json",
        ],
    ]
    outputs = []
    for command in commands:
        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
        outputs.append(json.loads(result.stdout))
    assert outputs[0] == {"facets": 1, "measure": 0.5}
    assert outputs[1]["num_pairs"] == 1
    assert outputs[2]["pairs"][0]["master_cell"] == 1
    assert outputs[3] == {"num_duplicated_points": 3, "num_cohesive_cells": 1}


def is_same_mesh(mesh0, mesh1, atol):
    if not np.allclose(mesh0.points, mesh1.points, atol=atol, rtol=0.0):
        return False
    for cells0, cells1 in zip(mesh0.cells, mesh1.cells):
        if cells0.type != cells1.type or not np.allclose(cells0.data, cells1.data):
            return False
    return True


def test_info(tmp_path):
    infile = tmp_path / "out.msh"
    meshioplusplus.write(infile, helpers.tri_mesh, file_format="gmsh")
    meshioplusplus._cli.main(["info", str(infile), "--input-format", "gmsh"])


def test_convert(tmp_path):
    input_mesh = helpers.tri_mesh

    infile = tmp_path / "in.msh"
    meshioplusplus.write(infile, helpers.tri_mesh, file_format="gmsh")

    outfile = tmp_path / "out.msh"
    meshioplusplus._cli.main(
        [
            "convert",
            str(infile),
            str(outfile),
            "--input-format",
            "gmsh",
            "--output-format",
            "vtk",
            "--sets-to-int-data",
        ]
    )

    mesh = meshioplusplus.read(outfile, file_format="vtk")

    atol = 1.0e-15
    assert np.allclose(input_mesh.points, mesh.points, atol=atol, rtol=0.0)

    for cells0, cells1 in zip(input_mesh.cells, mesh.cells):
        assert cells0.type == cells1.type
        assert np.allclose(cells0.data, cells1.data)


def test_compress(tmp_path):
    input_mesh = helpers.tri_mesh

    infile = tmp_path / "in.vtu"
    meshioplusplus.write(infile, input_mesh)

    meshioplusplus._cli.main(["decompress", str(infile)])
    mesh = meshioplusplus.read(infile)
    assert is_same_mesh(input_mesh, mesh, atol=1.0e-15)

    meshioplusplus._cli.main(["compress", str(infile)])
    mesh = meshioplusplus.read(infile)
    assert is_same_mesh(input_mesh, mesh, atol=1.0e-15)


def test_ascii_binary(tmp_path):
    input_mesh = helpers.tri_mesh

    infile = tmp_path / "in.vtu"
    meshioplusplus.write(infile, input_mesh)

    meshioplusplus._cli.main(["ascii", str(infile)])
    mesh = meshioplusplus.read(infile)
    assert is_same_mesh(input_mesh, mesh, atol=1.0e-12)

    meshioplusplus._cli.main(["binary", str(infile)])
    mesh = meshioplusplus.read(infile)
    assert is_same_mesh(input_mesh, mesh, atol=1.0e-12)


def test_version():
    # `--version` is an argparse action that prints and exits 0.
    with pytest.raises(SystemExit) as exc:
        meshioplusplus._cli.main(["--version"])
    assert exc.value.code == 0


def test_no_command():
    # A required subcommand is missing -> argparse exits with code 2.
    with pytest.raises(SystemExit) as exc:
        meshioplusplus._cli.main([])
    assert exc.value.code == 2


def _subparsers(parser):
    import argparse

    (action,) = [
        a for a in parser._actions if isinstance(a, argparse._SubParsersAction)
    ]
    return action.choices


def test_lazy_subparsers_equal_the_full_parser():
    # Roadmap 5.12.1: `main` fills in only the verb it runs. Each verb's
    # parser built alone must be the one the full parser holds, and every
    # parser registers the same verbs and aliases, so `--help` and the
    # "invalid choice" error list them all.
    from meshioplusplus._cli import _main

    full = _subparsers(_main.build_parser())
    stubs = _subparsers(_main._make_parser(only=_main._NO_VERB))
    assert list(stubs) == list(full)
    assert set(_main._BY_NAME) | {"completion"} == set(full)
    for verb in _main._VERBS:
        alone = _subparsers(_main._make_parser(only=verb))
        for name in (verb.name, *verb.aliases):
            assert alone[name].format_help() == full[name].format_help(), name
            assert alone[name].get_default("func") is full[name].get_default(
                "func"
            ), name


def test_one_verb_imports_its_module_alone():
    # Roadmap 5.12.1: `--help` imports no verb module, and a verb imports its
    # own (and what it imports itself), not the other verbs'.
    code = (
        "import json, sys\n"
        "from meshioplusplus._cli import _main\n"
        "verbs = {f'meshioplusplus._cli.{v.module}' for v in _main._VERBS}\n"
        "loaded = {}\n"
        "for argv in (['--help'], ['info', '--help']):\n"
        "    try:\n"
        "        _main.main(argv)\n"
        "    except SystemExit:\n"
        "        pass\n"
        "    loaded[argv[0]] = sorted(verbs & set(sys.modules))\n"
        "print(json.dumps(loaded))\n"
    )
    out = subprocess.run(
        [sys.executable, "-c", code], check=True, capture_output=True, text=True
    )
    loaded = json.loads(out.stdout.strip().splitlines()[-1])
    assert loaded == {"--help": [], "info": ["meshioplusplus._cli._info"]}


def test_convert_format_inference(tmp_path):
    # No --input-format/--output-format: the formats are inferred from the
    # extensions, and the `c` alias is used.
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.vtk"
    meshioplusplus.write(infile, helpers.tri_mesh)

    meshioplusplus._cli.main(["c", str(infile), str(outfile)])

    mesh = meshioplusplus.read(outfile)
    assert is_same_mesh(helpers.tri_mesh, mesh, atol=1.0e-12)


def test_info_inference(tmp_path):
    # `info` with extension inference, via the `i` alias.
    infile = tmp_path / "mesh.vtu"
    meshioplusplus.write(infile, helpers.tri_mesh)
    meshioplusplus._cli.main(["i", str(infile)])


def test_decompress_standalone(tmp_path):
    # `decompress` on a compressed VTU produces a still-readable, larger file.
    infile = tmp_path / "in.vtu"
    meshioplusplus.write(infile, helpers.tri_mesh, compression="zlib")
    meshioplusplus._cli.main(["decompress", str(infile)])
    mesh = meshioplusplus.read(infile)
    assert is_same_mesh(helpers.tri_mesh, mesh, atol=1.0e-12)


def test_compress_max_flag(tmp_path):
    # The `--max` flag switches VTU to lzma; the result must round-trip.
    infile = tmp_path / "in.vtu"
    meshioplusplus.write(infile, helpers.tri_mesh, binary=True, compression=None)
    meshioplusplus._cli.main(["compress", str(infile), "--max"])
    mesh = meshioplusplus.read(infile)
    assert is_same_mesh(helpers.tri_mesh, mesh, atol=1.0e-12)


def test_convert_ascii_and_float_format(tmp_path):
    # Exercise the `-a`/`--ascii` and `-f`/`--float-format` flag plumbing.
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.vtk"
    meshioplusplus.write(infile, helpers.tri_mesh)
    meshioplusplus._cli.main(["convert", str(infile), str(outfile), "-a", "-f", ".8e"])
    mesh = meshioplusplus.read(outfile)
    assert is_same_mesh(helpers.tri_mesh, mesh, atol=1.0e-7)


@pytest.mark.parametrize("verb", ["ascii", "binary", "compress"])
def test_in_place_verbs_keep_a_gmsh_file_gmsh(verb, tmp_path):
    # `.msh` is Fluent's first and Gmsh's second: the file says which it is.
    path = tmp_path / "a.msh"
    mesh = meshioplusplus.Mesh(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        [("triangle", [[0, 1, 2]])],
        point_data={"u": [1.0, 2.0, 3.0]},
    )
    meshioplusplus.write(path, mesh, file_format="gmsh", binary=verb == "ascii")
    meshioplusplus._cli.main([verb, str(path)])
    assert path.read_bytes().startswith(b"$MeshFormat")
    out = meshioplusplus.read(path, file_format="gmsh")
    np.testing.assert_allclose(out.point_data["u"].ravel(), [1.0, 2.0, 3.0])


def test_convert_float_format_on_a_writer_without_one(tmp_path, capsys):
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.obj"
    meshioplusplus.write(infile, helpers.tri_mesh)
    meshioplusplus._cli.main(["convert", str(infile), str(outfile), "-f", ".4f"])
    assert meshioplusplus.read(outfile).points.shape[0] == 4
    assert "does not apply to 'obj'" in "".join(capsys.readouterr())


def test_convert_appended(tmp_path):
    infile = tmp_path / "in.vtk"
    outfile = tmp_path / "out.vtu"
    meshioplusplus.write(infile, helpers.tri_mesh)
    meshioplusplus._cli.main(["convert", str(infile), str(outfile), "--appended"])
    assert b'<AppendedData encoding="raw">' in outfile.read_bytes()
    mesh = meshioplusplus.read(outfile)
    assert is_same_mesh(helpers.tri_mesh, mesh, atol=1.0e-15)
    for bad in (
        ["convert", str(infile), str(tmp_path / "out.vtk"), "--appended"],
        ["convert", str(infile), str(outfile), "--appended", "--ascii"],
    ):
        with pytest.raises(ValueError, match="--appended"):
            meshioplusplus._cli.main(bad)


@pytest.mark.skipif(
    not getattr(meshioplusplus._core, "__has_zlib__", False),
    reason="compressed OpenFOAM cases need a core built with zlib",
)
def test_convert_compression_gzips_an_openfoam_case(tmp_path):
    infile = tmp_path / "in.vtu"
    meshioplusplus.write(infile, helpers.tet_mesh)
    case = tmp_path / "case" / "case.foam"
    meshioplusplus._cli.main(
        ["convert", str(infile), str(case), "--compression", "gzip"]
    )
    poly = case.parent / "constant" / "polyMesh"
    assert (poly / "points.gz").is_file() and not (poly / "points").exists()
    plain = tmp_path / "plain" / "case.foam"
    meshioplusplus._cli.main(["convert", str(infile), str(plain)])
    a, b = meshioplusplus.read(case), meshioplusplus.read(plain)
    np.testing.assert_array_equal(a.points, b.points)
    for bad, match in (
        (
            ["convert", str(infile), str(tmp_path / "o.vtu"), "--compression", "gzip"],
            "only openfoam",
        ),
        (
            ["convert", str(infile), str(tmp_path / "o.glb"), "--compression", "gzip"],
            "only openfoam",
        ),
        (
            ["convert", str(infile), str(case), "--compression", "meshopt"],
            "gltf",
        ),
        (
            ["convert", str(infile), str(case), "--compression", "gzip", "--appended"],
            "mutually exclusive",
        ),
    ):
        with pytest.raises(ValueError, match=match):
            meshioplusplus._cli.main(bad)


def test_convert_int_data_to_sets(tmp_path):
    # The `-d`/`--int-data-to-sets` path (converse of `--sets-to-int-data`).
    # Regression test: `convert -d` used to raise "dictionary changed size
    # during iteration" because *_data_to_sets(key) mutates the dict being
    # iterated (fixed by snapshotting the keys in _cli/_convert.py).
    mesh = helpers.tri_mesh.copy()
    # Both loops (point_data and cell_data) must survive the in-place mutation.
    mesh.point_data = {"fixed-loose": np.array([0, 0, 1, 1])}
    mesh.cell_data = {"grain0-grain1": [np.array([0, 1])]}

    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.vtu"
    meshioplusplus.write(infile, mesh)
    meshioplusplus._cli.main(["convert", str(infile), str(outfile), "-d"])
    # The command completes and the geometry survives.
    out = meshioplusplus.read(outfile)
    assert np.allclose(out.points, mesh.points)


def test_ascii_unsupported_format_returns_1(tmp_path):
    # `.off` is not in the ascii command's whitelist -> error + `return 1`.
    infile = tmp_path / "in.off"
    meshioplusplus.write(infile, helpers.tri_mesh)
    rc = meshioplusplus._cli.main(["ascii", str(infile)])
    assert rc == 1


@pytest.mark.parametrize("command", ["binary", "compress", "decompress"])
def test_unsupported_format_exits_1(command, tmp_path):
    # binary/compress/decompress use `exit(1)` (SystemExit), unlike ascii.
    infile = tmp_path / "in.off"
    meshioplusplus.write(infile, helpers.tri_mesh)
    with pytest.raises(SystemExit) as exc:
        meshioplusplus._cli.main([command, str(infile)])
    assert exc.value.code == 1


def test_info_inconsistent_points_warns(monkeypatch, capsys):
    # A mesh whose cells reference a nonexistent point triggers the
    # "Inconsistent mesh" warning branch of `info` (_info.py:28).
    bad = meshioplusplus.Mesh(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        [("triangle", np.array([[0, 1, 9]]))],
    )
    monkeypatch.setattr(_cli_info, "read", lambda *a, **k: bad)
    meshioplusplus._cli.main(["info", "ignored"])
    assert "Inconsistent" in capsys.readouterr().err


def test_info_unused_points_warns(monkeypatch, capsys):
    # A consistent mesh with an unused point triggers the second warning
    # branch of `info` (_info.py:37).
    mesh = meshioplusplus.Mesh(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [5.0, 5.0, 5.0]],
        [("triangle", np.array([[0, 1, 2]]))],
    )
    monkeypatch.setattr(_cli_info, "read", lambda *a, **k: mesh)
    meshioplusplus._cli.main(["info", "ignored"])
    assert "not part of any cell" in capsys.readouterr().err


# --- the nested `data` command group ---------------------------------------


def _data_cli_mesh():
    """A two-block mesh carrying point and cell data, for the data verbs."""
    m = meshioplusplus.Mesh(
        np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
            ]
        ),
        [
            ("triangle", np.array([[0, 1, 2], [0, 2, 3]])),
            ("quad", np.array([[1, 4, 5, 2]])),
        ],
    )
    m.point_data["T"] = np.array([0.0, 1.0, 11.0, 10.0, 2.0, 12.0])
    m.point_data["velocity"] = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
        ]
    )
    m.cell_data["mat"] = [np.array([1.0, 2.0]), np.array([3.0])]
    m.point_data["stress"] = np.tile([1.0, 2.0, 3.0, 0.5, 0.6, 0.7], (6, 1))
    return m


@pytest.fixture()
def data_infile(tmp_path):
    path = tmp_path / "in.vtu"
    meshioplusplus.write(path, _data_cli_mesh())
    return path


def test_data_info(data_infile, capsys):
    rc = meshioplusplus._cli.main(["data", "info", str(data_infile)])
    assert rc == 0
    out = capsys.readouterr().out
    assert "T" in out
    assert "velocity" in out
    assert "mat" in out


def test_data_info_json(data_infile, capsys):
    rc = meshioplusplus._cli.main(["data", "info", str(data_infile), "--json"])
    assert rc == 0
    arrays = json.loads(capsys.readouterr().out)
    names = {(a["location"], a["name"]) for a in arrays}
    assert ("point_data", "T") in names
    assert ("cell_data", "mat") in names


def test_data_calc(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "calc",
            str(data_infile),
            str(out),
            "--point",
            "speed = norm(velocity)",
        ]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    expected = np.linalg.norm(_data_cli_mesh().point_data["velocity"], axis=1)
    assert np.allclose(mesh.point_data["speed"], expected)


def test_data_to_cell(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "to-cell",
            str(data_infile),
            str(out),
            "--keys",
            "T",
            "--target-suffix",
            "_c",
        ]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert "T_c" in mesh.cell_data


def test_data_to_point_weighted(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        ["data", "to-point", str(data_infile), str(out), "--keys", "mat", "--weighted"]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    # Point 2 is shared by both triangles (area 1/2) and the quad (area 1).
    assert mesh.point_data["mat"][2] == pytest.approx(2.25)


def test_data_clamp(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "clamp",
            str(data_infile),
            str(out),
            "--point",
            "T",
            "--min",
            "0",
            "--max",
            "10",
        ]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert mesh.point_data["T"].max() == pytest.approx(10.0)


def test_data_normalize(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "normalize",
            str(data_infile),
            str(out),
            "--cell",
            "mat",
            "--to",
            "0,1",
        ]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    values = np.concatenate([np.asarray(b) for b in mesh.cell_data["mat"]])
    assert values.min() == pytest.approx(0.0)
    assert values.max() == pytest.approx(1.0)


def test_data_normalize_zero_mean(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        ["data", "normalize", str(data_infile), str(out), "--point", "T", "--zero-mean"]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert mesh.point_data["T"].mean() == pytest.approx(0.0, abs=1e-12)
    assert mesh.point_data["T"].std() == pytest.approx(1.0)


def test_data_invariants(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "invariants",
            str(data_infile),
            str(out),
            "--point",
            "stress",
            "--outputs",
            "mises,hydrostatic",
        ]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert "stress_mises" in mesh.point_data
    assert "stress_hydrostatic" in mesh.point_data
    assert "stress_principal" not in mesh.point_data
    xx, yy, zz, xy, yz, zx = 1.0, 2.0, 3.0, 0.5, 0.6, 0.7
    expect = np.sqrt(
        0.5
        * (
            (xx - yy) ** 2
            + (yy - zz) ** 2
            + (zz - xx) ** 2
            + 6.0 * (xy**2 + yz**2 + zx**2)
        )
    )
    assert mesh.point_data["stress_mises"][0] == pytest.approx(expect)


def test_data_invariants_no_overwrite_fails_on_collision(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "invariants",
            str(data_infile),
            str(out),
            "--point",
            "stress",
            "--outputs",
            "mises",
        ]
    )
    assert rc == 0
    with pytest.raises(ValueError):
        meshioplusplus._cli.main(
            [
                "data",
                "invariants",
                str(out),
                str(out),
                "--point",
                "stress",
                "--outputs",
                "mises",
                "--no-overwrite",
            ]
        )


def test_data_rename(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        ["data", "rename", str(data_infile), str(out), "--point", "T:temperature"]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert "temperature" in mesh.point_data
    assert "T" not in mesh.point_data


def test_data_rename_splits_on_the_last_colon(tmp_path):
    # Data names routinely contain colons, so `--point gmsh:physical:tag` must
    # rename `gmsh:physical` to `tag`.
    mesh = _data_cli_mesh()
    mesh.point_data["gmsh:physical"] = np.arange(6.0)
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.vtu"
    meshioplusplus.write(infile, mesh)
    rc = meshioplusplus._cli.main(
        ["data", "rename", str(infile), str(outfile), "--point", "gmsh:physical:tag"]
    )
    assert rc == 0
    back = meshioplusplus.read(outfile)
    assert "tag" in back.point_data
    assert "gmsh:physical" not in back.point_data


def test_data_drop(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        ["data", "drop", str(data_infile), str(out), "--point", "T,velocity"]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert "T" not in mesh.point_data
    assert "velocity" not in mesh.point_data
    assert "mat" in mesh.cell_data


def test_data_keep(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        ["data", "keep", str(data_infile), str(out), "--point", "T"]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert set(mesh.point_data) == {"T"}
    # A location the whitelist does not mention is untouched.
    assert "mat" in mesh.cell_data


def test_data_estimate_error(data_infile, tmp_path, capsys):
    out = tmp_path / "out.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "estimate-error",
            str(data_infile),
            str(out),
            "--array",
            "T",
            "--marking",
            "absolute",
            "--marking-value",
            "1e-9",
        ]
    )
    assert rc == 0
    mesh = meshioplusplus.read(out)
    assert "error:zz" in mesh.cell_data
    assert "error:marked" in mesh.cell_data
    out_text = capsys.readouterr().out
    assert "global error" in out_text
    assert "cells marked" in out_text


def test_data_estimate_error_rejects_cell_data(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    with pytest.raises(ValueError, match="cell_data_to_point_data"):
        meshioplusplus._cli.main(
            ["data", "estimate-error", str(data_infile), str(out), "--array", "mat"]
        )


def test_data_error_size(data_infile, tmp_path, capsys):
    indicated = tmp_path / "ind.vtu"
    assert (
        meshioplusplus._cli.main(
            ["data", "estimate-error", str(data_infile), str(indicated), "--array", "T"]
        )
        == 0
    )
    capsys.readouterr()
    out = tmp_path / "sized.vtu"
    rc = meshioplusplus._cli.main(
        [
            "data",
            "error-size",
            str(indicated),
            str(out),
            "--target-error",
            "1e-3",
            "--min-size",
            "0.01",
            "--json",
        ]
    )
    assert rc == 0
    report = json.loads(capsys.readouterr().out)
    assert set(report) == {
        "num_cells",
        "num_skipped",
        "num_clamped",
        "min_size",
        "max_size",
    }
    mesh = meshioplusplus.read(out)
    assert "size" in mesh.point_data
    rc = meshioplusplus._cli.main(
        [
            "data",
            "error-size",
            str(indicated),
            str(out),
            "--target-error",
            "1e-3",
            "--output",
            "h",
        ]
    )
    assert rc == 0
    assert "cells evaluated" in capsys.readouterr().out
    assert "h" in meshioplusplus.read(out).point_data


def test_data_error_size_refuses_a_missing_indicator(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    with pytest.raises(ValueError, match="error:zz"):
        meshioplusplus._cli.main(
            ["data", "error-size", str(data_infile), str(out), "--target-error", "1"]
        )


def test_data_without_a_verb_exits_2():
    with pytest.raises(SystemExit) as exc:
        meshioplusplus._cli.main(["data"])
    assert exc.value.code == 2


def test_data_unknown_verb_exits_2():
    with pytest.raises(SystemExit) as exc:
        meshioplusplus._cli.main(["data", "nonsense"])
    assert exc.value.code == 2


def test_data_geometry_is_never_modified(data_infile, tmp_path):
    out = tmp_path / "out.vtu"
    meshioplusplus._cli.main(
        [
            "data",
            "calc",
            str(data_infile),
            str(out),
            "--point",
            "speed = norm(velocity)",
        ]
    )
    before = meshioplusplus.read(data_infile)
    after = meshioplusplus.read(out)
    assert np.array_equal(before.points, after.points)
    for a, b in zip(before.cells, after.cells):
        assert a.type == b.type
        assert np.array_equal(np.asarray(a.data), np.asarray(b.data))


def test_view_browser_writes_a_page(tmp_path, monkeypatch):
    """The browser backend needs neither polyscope nor a display."""
    import webbrowser

    opened = []
    monkeypatch.setattr(webbrowser, "open", lambda url: opened.append(url) or True)

    infile = tmp_path / "in.vtu"
    meshioplusplus.write(infile, helpers.tri_mesh)
    assert meshioplusplus._cli.main(["view", str(infile), "--backend", "browser"]) == 0
    assert len(opened) == 1


def test_view_rejects_an_unknown_backend_at_parse_time(tmp_path):
    infile = tmp_path / "in.vtu"
    meshioplusplus.write(infile, helpers.tri_mesh)
    with pytest.raises(SystemExit) as exc:
        meshioplusplus._cli.main(["view", str(infile), "--backend", "opengl"])
    assert exc.value.code == 2


def test_screenshot_without_polyscope_falls_back_to_the_software_rasterizer(
    tmp_path, monkeypatch, capsys
):
    pytest.importorskip("meshioplusplus._core")
    from meshioplusplus import _viewer
    from meshioplusplus._cli import _view

    monkeypatch.setattr(_view, "has_viewer", lambda: False)
    monkeypatch.setattr(_viewer, "has_viewer", lambda: False)
    infile = tmp_path / "in.vtu"
    out = tmp_path / "o.png"
    meshioplusplus.write(infile, helpers.tri_mesh)
    assert (
        meshioplusplus._cli.main(
            ["screenshot", str(infile), str(out), "--size", "64", "48"]
        )
        == 0
    )
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    err = capsys.readouterr().err
    assert "pip install meshioplusplus[viewer]" in err
    assert "software rasterizer" in err


@pytest.mark.viewer
def test_screenshot_verb_writes_a_png(tmp_path):
    pytest.importorskip("polyscope")
    infile = tmp_path / "in.vtu"
    out = tmp_path / "out.png"
    meshioplusplus.write(infile, helpers.tet_mesh)
    try:
        rc = meshioplusplus._cli.main(
            ["screenshot", str(infile), str(out), "--size", "160", "120"]
        )
    except RuntimeError as e:  # pragma: no cover - depends on the GL runtime
        pytest.skip(str(e))
    assert rc == 0
    assert out.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


# --- convert --color-by ------------------------------------------------------


def _colored_mesh():
    return meshioplusplus.Mesh(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        [("tetra", [[0, 1, 2, 3]])],
        cell_data={"tag": [np.array([1.0])]},
        point_data={"T": np.array([0.0, 1.0, 2.0, 3.0])},
    )


@pytest.mark.parametrize("ext, cmap", [("svg", "viridis"), ("tikz", "turbo")])
def test_convert_color_by(tmp_path, ext, cmap):
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / f"out.{ext}"
    meshioplusplus.write(infile, _colored_mesh())
    meshioplusplus._cli.main(
        [
            "convert",
            str(infile),
            str(outfile),
            "--color-by",
            "T",
            "--cmap",
            cmap,
            "--colorbar",
        ]
    )
    text = outfile.read_text()
    assert text
    # The default flat fill is gone from the drawn faces: every one carries a
    # mapped colour instead.
    if ext == "svg":
        assert 'fill="#' in text
        assert "<rect " in text  # the colorbar
    else:
        assert "fill={rgb,255:red," in text
        assert "\\fill[" in text


def test_convert_color_by_requires_svg_or_tikz(tmp_path):
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.vtk"
    meshioplusplus.write(infile, _colored_mesh())
    with pytest.raises(ValueError, match="only supported for svg/tikz"):
        meshioplusplus._cli.main(
            ["convert", str(infile), str(outfile), "--color-by", "tag"]
        )


@pytest.mark.parametrize(
    "flags",
    [
        ["--cmap", "turbo"],
        ["--vmin", "0"],
        ["--vmax", "1"],
        ["--component", "0"],
        ["--nan-color", "red"],
        ["--colorbar"],
    ],
)
def test_convert_color_modifiers_require_color_by(tmp_path, flags):
    # A modifier without --color-by is a mistake, not a silent no-op.
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.svg"
    meshioplusplus.write(infile, _colored_mesh())
    with pytest.raises(ValueError, match="require"):
        meshioplusplus._cli.main(["convert", str(infile), str(outfile), *flags])


def test_convert_color_by_unknown_array(tmp_path):
    infile = tmp_path / "in.vtu"
    outfile = tmp_path / "out.svg"
    meshioplusplus.write(infile, _colored_mesh())
    with pytest.raises(ValueError, match="no point_data or cell_data array"):
        meshioplusplus._cli.main(
            ["convert", str(infile), str(outfile), "--color-by", "nope"]
        )


# --------------------------------------------------------------------------- #
# the `dataset` group (dataset manifests, doc/datasets.md)                    #
# --------------------------------------------------------------------------- #
def _dataset_cases(tmp_path, n=4):
    cases = tmp_path / "cases"
    cases.mkdir(exist_ok=True)
    for i in range(n):
        meshioplusplus.write(cases / f"case_{i}.vtu", helpers.tri_mesh)
    return cases


def test_dataset_group_end_to_end(tmp_path, monkeypatch, capsys):
    _dataset_cases(tmp_path)
    monkeypatch.chdir(tmp_path)
    manifest = "m.json"
    # add: a glob and an explicit two-path case
    assert (
        meshioplusplus._cli.main(
            [
                "dataset",
                "add",
                manifest,
                "cases/case_*.vtu",
                "--id",
                "sweep",
                "--tag",
                "raw",
                "--meta",
                "Re=100",
            ]
        )
        == 0
    )
    assert (
        meshioplusplus._cli.main(
            [
                "dataset",
                "add",
                manifest,
                "cases/case_0.vtu",
                "cases/case_1.vtu",
                "--id",
                "pair",
                "--group",
                "g/h",
            ]
        )
        == 0
    )
    doc = json.loads((tmp_path / manifest).read_text(encoding="utf-8"))
    assert [e["Id"] for e in doc["Entries"]] == ["sweep", "pair"]
    # sources are stored relative to the manifest's directory
    assert doc["Entries"][0]["Source"]["Pattern"] == "cases/case_*.vtu"
    assert doc["Entries"][0]["Metadata"] == {"Re": 100}
    # split --set, then tag / annotate
    assert (
        meshioplusplus._cli.main(
            ["dataset", "split", manifest, "--id", "sweep", "--set", "train"]
        )
        == 0
    )
    assert (
        meshioplusplus._cli.main(
            ["dataset", "tag", manifest, "--all", "--add", "v1", "--remove", "raw"]
        )
        == 0
    )
    assert (
        meshioplusplus._cli.main(
            [
                "dataset",
                "annotate",
                manifest,
                "--id",
                "pair",
                "--notes",
                "odd",
                "--meta",
                "Ma=0.3",
            ]
        )
        == 0
    )
    m = meshioplusplus.DatasetManifest.load(str(tmp_path / manifest))
    assert m["sweep"].split == "train" and m["sweep"].tags == ("v1",)
    assert m["pair"].notes == "odd" and m["pair"].metadata == {"Ma": 0.3}
    # list --json round-trips the document's entries, with resolved plans
    capsys.readouterr()
    assert (
        meshioplusplus._cli.main(["dataset", "list", manifest, "--resolve", "--json"])
        == 0
    )
    listing = json.loads(capsys.readouterr().out)
    assert [e["Id"] for e in listing] == ["sweep", "pair"]
    assert len(listing[0]["Resolved"]) == 4 and len(listing[1]["Resolved"]) == 2
    # filters reach the CLI
    capsys.readouterr()
    assert (
        meshioplusplus._cli.main(
            ["dataset", "list", manifest, "--split", "train", "--json"]
        )
        == 0
    )
    assert [e["Id"] for e in json.loads(capsys.readouterr().out)] == ["sweep"]


def test_dataset_split_assign_is_deterministic(tmp_path, monkeypatch):
    _dataset_cases(tmp_path, n=10)
    monkeypatch.chdir(tmp_path)
    for i in range(10):
        meshioplusplus._cli.main(
            ["dataset", "add", "m.json", f"cases/case_{i}.vtu", "--id", f"c{i}"]
        )
    assert (
        meshioplusplus._cli.main(
            [
                "dataset",
                "split",
                "m.json",
                "--assign",
                "train=0.8,test=0.2",
                "--seed",
                "3",
            ]
        )
        == 0
    )
    m1 = meshioplusplus.DatasetManifest.load("m.json")
    counts = m1.splits()
    assert counts == {"train": 8, "test": 2}
    meshioplusplus._cli.main(
        ["dataset", "split", "m.json", "--assign", "train=0.8,test=0.2", "--seed", "3"]
    )
    m2 = meshioplusplus.DatasetManifest.load("m.json")
    assert [e.split for e in m1] == [e.split for e in m2]


def test_dataset_add_empty_glob_fails_by_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(meshioplusplus.ReadError):
        meshioplusplus._cli.main(["dataset", "add", "m.json", "missing_*.vtu"])
    # nothing half-written
    assert not (tmp_path / "m.json").exists()


def test_dataset_hand_edit_survives_cli_edit(tmp_path, monkeypatch):
    _dataset_cases(tmp_path, n=1)
    monkeypatch.chdir(tmp_path)
    meshioplusplus._cli.main(["dataset", "add", "m.json", "cases/case_0.vtu"])
    doc = json.loads((tmp_path / "m.json").read_text(encoding="utf-8"))
    doc["Entries"][0]["Notes"] = "hand-written"
    (tmp_path / "m.json").write_text(json.dumps(doc, indent=2) + "\n")
    meshioplusplus._cli.main(
        ["dataset", "split", "m.json", "--id", "case_0", "--set", "train"]
    )
    m = meshioplusplus.DatasetManifest.load("m.json")
    assert m["case_0"].notes == "hand-written" and m["case_0"].split == "train"


def test_dataset_thumbnail_verb_draws_sets_and_clears(tmp_path, monkeypatch):
    pytest.importorskip("meshioplusplus._core")
    _dataset_cases(tmp_path, n=2)
    monkeypatch.chdir(tmp_path)
    main = meshioplusplus._cli.main
    assert (
        main(["dataset", "add", "m.json", "cases/case_0.vtu", "--render-thumbnail"])
        == 0
    )
    m = meshioplusplus.DatasetManifest.load("m.json")
    assert m["case_0"].thumbnail == "thumbnails/case_0.png"
    assert (tmp_path / "thumbnails" / "case_0.png").read_bytes()[:4] == b"\x89PNG"
    assert main(["dataset", "add", "m.json", "cases/case_1.vtu"]) == 0
    assert (
        main(
            [
                "dataset",
                "thumbnail",
                "m.json",
                "--all",
                "--width",
                "48",
                "--height",
                "32",
            ]
        )
        == 0
    )
    m = meshioplusplus.DatasetManifest.load("m.json")
    assert m["case_1"].thumbnail == "thumbnails/case_1.png"
    assert (
        main(
            [
                "dataset",
                "thumbnail",
                "m.json",
                "--id",
                "case_1",
                "--path",
                "pics/one.png",
            ]
        )
        == 0
    )
    assert (tmp_path / "pics" / "one.png").exists()
    assert (
        meshioplusplus.DatasetManifest.load("m.json")["case_1"].thumbnail
        == "pics/one.png"
    )
    assert (
        main(
            [
                "dataset",
                "thumbnail",
                "m.json",
                "--id",
                "case_0",
                "--set",
                "pics/one.png",
            ]
        )
        == 0
    )
    assert (
        meshioplusplus.DatasetManifest.load("m.json")["case_0"].thumbnail
        == "pics/one.png"
    )
    assert main(["dataset", "thumbnail", "m.json", "--all", "--clear"]) == 0
    assert all(
        e.thumbnail is None for e in meshioplusplus.DatasetManifest.load("m.json")
    )
    # Usage errors are named, and nothing is half-written.
    assert main(["dataset", "thumbnail", "m.json"]) == 2
    assert main(["dataset", "thumbnail", "m.json", "--all", "--path", "x.png"]) == 2
    assert (
        main(
            [
                "dataset",
                "thumbnail",
                "m.json",
                "--id",
                "case_0",
                "--set",
                "a.png",
                "--clear",
            ]
        )
        == 2
    )
    with pytest.raises(KeyError):
        main(["dataset", "thumbnail", "m.json", "--id", "nope"])


# --------------------------------------------------------------------------- #
# grid transfer                                                               #
# --------------------------------------------------------------------------- #
@pytest.fixture
def grid_source(tmp_path):
    """A tetrahedral mesh over an anisotropic box, carrying a linear field."""
    mesh = meshioplusplus.convert_cells(
        meshioplusplus.grid((3, 3, 3), spacing=(1 / 3, 2 / 3, 4 / 3)), mode="simplexify"
    )
    p = mesh.points
    mesh.point_data["u"] = 1.0 + 2.0 * p[:, 0] + 3.0 * p[:, 1] - 5.0 * p[:, 2]
    mesh.point_data["v"] = np.column_stack([p[:, 0], 2.0 * p[:, 1], -p[:, 2]])
    path = tmp_path / "src.vtu"
    meshioplusplus.write(path, mesh)
    return path


def test_cli_grid_round_trip(grid_source, tmp_path, capsys):
    """sample -> resample -> scatter, the whole chain through the CLI.

    A linear field must survive all three steps, and the multi-component array
    must come back with its shape.
    """
    gridfile = tmp_path / "g.vti"
    fine = tmp_path / "fine.vtu"
    upfile = tmp_path / "up.vti"
    outfile = tmp_path / "out.vtu"
    meshioplusplus.write(
        fine, meshioplusplus.grid((6, 6, 6), spacing=(1 / 6, 2 / 6, 4 / 6))
    )

    meshioplusplus._cli.main(
        ["grid-sample", str(grid_source), str(gridfile), "--resolution", "4,4,4"]
    )
    assert "coverage:" in capsys.readouterr().out

    meshioplusplus._cli.main(
        ["grid-resample", str(gridfile), str(upfile), "--factor", "2"]
    )
    assert "(2, 2, 2)" in capsys.readouterr().out

    meshioplusplus._cli.main(["grid-scatter", str(upfile), str(fine), str(outfile)])

    out = meshioplusplus.read(outfile)
    p = out.points
    assert out.point_data["u"] == pytest.approx(
        1.0 + 2.0 * p[:, 0] + 3.0 * p[:, 1] - 5.0 * p[:, 2], abs=1e-12
    )
    assert out.point_data["v"].shape == (len(p), 3)


def test_cli_grid_spectrum_json(tmp_path, capsys):
    mesh = meshioplusplus.grid((15, 15, 15), spacing=(1 / 16, 1 / 16, 1 / 16))
    mesh.point_data["u"] = np.cos(2 * np.pi * 3 * mesh.points[:, 0])
    path = tmp_path / "g.vti"
    meshioplusplus.write(path, mesh)

    meshioplusplus._cli.main(["grid-spectrum", str(path), "--field", "u", "--json"])
    report = json.loads(capsys.readouterr().out)
    assert report["units"] == "cycles per unit length"
    # Parseval, and the mode lands in the bin its wavenumber names
    assert report["total_power"] == pytest.approx(
        float((mesh.point_data["u"] ** 2).mean()), rel=1e-12
    )
    loud = int(np.argmax(report["power"]))
    assert report["wavenumber"][loud] == pytest.approx(3.0)


def test_cli_grid_resample_requires_exactly_one_target(grid_source, tmp_path):
    gridfile = tmp_path / "g.vti"
    meshioplusplus._cli.main(
        ["grid-sample", str(grid_source), str(gridfile), "--resolution", "2,2,2"]
    )
    with pytest.raises(ValueError, match="exactly one of --factor and --resolution"):
        meshioplusplus._cli.main(
            ["grid-resample", str(gridfile), str(tmp_path / "x.vti")]
        )


def test_cli_subsample_writes_a_point_cloud(tmp_path, capsys):
    mesh = meshioplusplus.extract_surface(
        meshioplusplus.convert_cells(meshioplusplus.grid((4, 4, 4)), mode="simplexify")
    )
    mesh.point_data["u"] = mesh.points[:, 0]
    src = tmp_path / "surf.vtu"
    meshioplusplus.write(src, mesh)
    out = tmp_path / "cloud.vtp"

    meshioplusplus._cli.main(
        ["subsample", str(src), str(out), "--count", "20", "--record-ids"]
    )
    assert "subsampled 98 points to 20" in capsys.readouterr().out
    got = meshioplusplus.read(out)
    assert len(got.points) == 20
    assert [cb.type for cb in got.cells] == ["vertex"]
    ids = got.point_data["budget:original_point_id"].astype(int)
    assert np.allclose(got.points, mesh.points[ids])
    assert np.allclose(got.point_data["u"], mesh.point_data["u"][ids])

    # --method grid, a random start and a box, all accepted
    meshioplusplus._cli.main(
        [
            "subsample",
            str(src),
            str(out),
            "--count",
            "5",
            "--method",
            "grid",
            "--start",
            "random",
            "--seed",
            "3",
            "--bounds=0,0,0,4,4,2",
            "-q",
        ]
    )
    got = meshioplusplus.read(out)
    assert len(got.points) == 5 and got.points[:, 2].max() <= 2.0
    with pytest.raises(ValueError, match="count is 1000 but only"):
        meshioplusplus._cli.main(["subsample", str(src), str(out), "--count", "1000"])


def _cad_sphere_skin(tmp_path, size="0.3"):
    model = os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "meshes",
        "cad_json",
        "sphere.cad.json",
    )
    skin = tmp_path / "skin.vtu"
    meshioplusplus.write(
        skin, meshioplusplus.mesh_cad_surface(meshioplusplus.read(model), float(size))
    )
    return skin


def test_boundary_layer_collapse_and_front_flags(tmp_path, capsys):
    """Roadmap 6.9.1: --collapse, --normal-smooth and --no-front-check reach
    the operation; the summary and the JSON carry the two new counters."""
    from meshioplusplus import _core

    if not hasattr(_core, "boundary_layer"):
        pytest.skip("core predates boundary_layer")
    skin = _cad_sphere_skin(tmp_path)
    out = tmp_path / "layers.vtu"
    args = ["boundary-layer", str(skin), str(out), "--first-height", "0.01"]
    rc = meshioplusplus._cli.main(
        args
        + ["--collapse", "layers", "--normal-smooth", "2", "--no-front-check", "--json"]
    )
    assert rc in (0, None)
    report = json.loads(capsys.readouterr().out)
    assert report["num_wedges"] > 0 and report["num_front_crossings"] == 0
    assert "num_fewer_layers" in report
    assert meshioplusplus._cli.main(args) in (0, None)
    text = capsys.readouterr().out
    assert "with fewer layers" in text and "front crossings" in text
    with pytest.raises(SystemExit):
        meshioplusplus._cli.main(args + ["--collapse", "rows"])


def test_tetrahedralize_cli(tmp_path, capsys):
    """Roadmap 6.7: the sphere's skin filled through the CLI verb."""
    from meshioplusplus import _core

    if not hasattr(_core, "tetrahedralize"):
        pytest.skip("core predates tetrahedralize")
    skin = _cad_sphere_skin(tmp_path)
    out = tmp_path / "tets.vtu"
    args = ["tetrahedralize", str(skin), str(out), "--max-size", "0.3"]
    assert meshioplusplus._cli.main(args + ["--backend", "octree", "--json"]) in (
        0,
        None,
    )
    fitted = json.loads(capsys.readouterr().out)
    assert fitted["backend"] == "octree" and not fitted["boundary_preserved"]
    assert fitted["num_tetrahedra"] > 0
    native = args + ["--backend", "native", "--strict-boundary", "--json"]
    assert meshioplusplus._cli.main(native) in (0, None)
    kept = json.loads(capsys.readouterr().out)
    assert kept["backend"] == "native" and kept["boundary_preserved"]
    assert kept["num_boundary_points_added"] == 0 and not kept["boundary_subdivided"]
    if not meshioplusplus.has_netgen():
        with pytest.raises(NotImplementedError, match="MESHIOPLUSPLUS_WITH_NETGEN"):
            meshioplusplus._cli.main(args + ["--backend", "netgen"])
        return
    assert meshioplusplus._cli.main(args + ["--json"]) in (0, None)
    report = json.loads(capsys.readouterr().out)
    assert report["boundary_preserved"] and report["num_regions"] == 1
    assert report["backend"] == "netgen" and report["num_tetrahedra"] > 0
    assert {c.type for c in meshioplusplus.read(out).cells} == {"tetra", "triangle"}
    assert meshioplusplus._cli.main(
        args + ["--grading", "0.5", "--optimize-steps", "1"]
    ) in (
        0,
        None,
    )
    assert "tetrahedra in 1 region(s)" in capsys.readouterr().out
    with pytest.raises(ValueError, match="grading"):
        meshioplusplus._cli.main(args + ["--grading", "2"])


def test_native_tetrahedralize_and_boundary_layer_when_available(tmp_path):
    """The native CLI's tetrahedralize verb and boundary-layer flags agree
    with the Python CLI's report."""
    native = _native_cli()
    skin = _cad_sphere_skin(tmp_path)
    help_text = subprocess.run(
        [native, "--help"], capture_output=True, text=True
    ).stdout
    if "tetrahedralize" not in help_text:
        pytest.skip("native CLI predates tetrahedralize")
    result = subprocess.run(
        [
            native,
            "boundary-layer",
            str(skin),
            str(tmp_path / "layers.vtu"),
            "--first-height",
            "0.01",
            "--collapse",
            "layers",
            "--normal-smooth",
            "2",
            "--no-front-check",
            "--json",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout)
    assert report["num_front_crossings"] == 0 and "num_fewer_layers" in report
    result = subprocess.run(
        [
            native,
            "tetrahedralize",
            str(skin),
            str(tmp_path / "t.vtu"),
            "--max-size",
            "0.3",
            "--json",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout)
    assert report["num_regions"] == 1 and report["num_tetrahedra"] > 0
    # The default backend is Netgen when the binary has it, else the octree route,
    # which fits the boundary and says so.
    assert report["backend"] in ("netgen", "octree")
    assert report["boundary_preserved"] == (report["backend"] == "netgen")
    if report["backend"] == "octree":
        assert any("MESHIOPLUSPLUS_WITH_NETGEN" in w for w in report["warnings"])
    if meshioplusplus.has_netgen() == (report["backend"] == "netgen"):
        _, py = meshioplusplus.tetrahedralize(
            meshioplusplus.read(skin), max_size=0.3, return_report=True
        )
        assert report["backend"] == py["backend"]
        assert report["num_tetrahedra"] == py["num_tetrahedra"]
