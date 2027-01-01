"""Tests for corpus packaging and the opt-in library campaign."""

import importlib.util
import os
import pathlib
import shutil
import subprocess
import zipfile

import pytest

REPO = pathlib.Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location(
    "package_seeds", REPO / "tools/fuzz/oss-fuzz/package_seeds.py"
)
seeds = importlib.util.module_from_spec(spec)
spec.loader.exec_module(seeds)


@pytest.fixture
def fuzz_shell():
    if os.name == "nt":
        pytest.skip("native fuzz scripts require a POSIX environment")
    shell = shutil.which("bash")
    if shell is None:
        pytest.skip("native fuzz scripts require Bash")
    return shell


def test_packages_only_matching_small_seed_files(tmp_path):
    source, output = tmp_path / "seeds", tmp_path / "out"
    (source / "vtk").mkdir(parents=True)
    output.mkdir()
    (source / "vtk/one").write_bytes(b"valid input")
    (source / "vtk/empty").touch()
    (source / "vtk/large").write_bytes(b"x" * 262145)
    (output / "meshioplusplus_fuzz_read_vtk").touch()
    (output / "meshioplusplus_fuzz_read_vtk.dict").touch()
    seeds.package(source, output)
    with zipfile.ZipFile(
        output / "meshioplusplus_fuzz_read_vtk_seed_corpus.zip"
    ) as archive:
        assert archive.namelist() == ["one"]
        assert archive.read("one") == b"valid input"


def test_lfs_pointer_is_not_packaged(tmp_path):
    source, output = tmp_path / "seeds", tmp_path / "out"
    (source / "vtk").mkdir(parents=True)
    output.mkdir()
    (source / "vtk/pointer").write_bytes(
        b"version https://git-lfs.github.com/spec/v1\n"
    )
    (output / "meshioplusplus_fuzz_read_vtk").touch()
    with pytest.raises(ValueError, match="LFS pointer"):
        seeds.package(source, output)


def test_packages_generated_and_regression_seeds(tmp_path):
    source, generated, output = [
        tmp_path / name for name in ("regressions", "generated", "out")
    ]
    for root in (source, generated):
        (root / "vtu").mkdir(parents=True)
    output.mkdir()
    (source / "vtu/regression").write_bytes(b"malformed input")
    (generated / "vtu/positive.vtu").write_bytes(b"valid input")
    (generated / "vtu/empty").touch()
    (generated / "vtu/subdirectory").mkdir()
    (output / "meshioplusplus_fuzz_read_vtu").touch()
    (output / "meshioplusplus_fuzz_read_vtu.dict").touch()
    (output / "meshioplusplus_fuzz_read_off").touch()
    seeds.package(source, output, generated=generated)
    with zipfile.ZipFile(
        output / "meshioplusplus_fuzz_read_vtu_seed_corpus.zip"
    ) as archive:
        assert archive.namelist() == ["regression", "positive.vtu"]
        assert archive.read("positive.vtu") == b"valid input"
    assert not (output / "meshioplusplus_fuzz_read_off_seed_corpus.zip").exists()


@pytest.mark.parametrize("list_fails", [False, True])
def test_oss_fuzz_build_publishes_registry_targets(tmp_path, list_fails, fuzz_shell):
    tools, work, output = [tmp_path / name for name in ("bin", "work", "out")]
    for directory in (tools, work, output):
        directory.mkdir()
    cmake = tools / "cmake"
    cmake.write_text("#!/bin/sh\nexit 0\n")
    cmake.chmod(0o755)
    build = work / "meshioplusplus-build"
    build.mkdir()
    scripts = {
        "meshioplusplus_fuzz_read": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_mesh_cad_surface": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_triangulate_polygon_2d": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_adapt_volume": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_roundtrip": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_pipeline_json": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_mcp": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_c_api": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_clean": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_repair": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_convert_cells": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_decimate": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_diagnose": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_extract_surface": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_split_non_manifold": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_fill_holes": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_fix_cell_orientation": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_stitch": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_remove_degenerate_faces": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_repair_ladder": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_wrap": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_op_tetrahedralize": "#!/bin/sh\nexit 0\n",
        "meshioplusplus_fuzz_replay": (
            "#!/bin/sh\nexit 1\n"
            if list_fails
            else "#!/bin/sh\nprintf 'vtu\\nno_dictionary\\nelmer\\ncgns\\n'\n"
        ),
        "meshioplusplus_fuzz_seeds": (
            '#!/bin/sh\nmkdir -p "$1/vtu"\nprintf positive > "$1/vtu/seed.vtu"\n'
        ),
    }
    for name, text in scripts.items():
        executable = build / name
        executable.write_text(text)
        executable.chmod(0o755)
    source = tmp_path / "src"
    fuzz = source / "meshioplusplus/tools/fuzz"
    (fuzz / "dicts").mkdir(parents=True)
    (fuzz / "dicts/vtu.dict").write_text('"VTKFile"\n')
    (fuzz / "not_fuzzed.txt").write_text("elmer\ncgns\n")
    (fuzz / "oss-fuzz").mkdir()
    op_reg = source / "meshioplusplus/tests/fuzz/regressions/op_mesh_cad_surface"
    op_reg.mkdir(parents=True)
    (op_reg / "case0").write_bytes(b"op-seed")
    shutil.copyfile(
        REPO / "tools/fuzz/oss-fuzz/package_seeds.py",
        fuzz / "oss-fuzz/package_seeds.py",
    )
    env = dict(
        os.environ,
        PATH=f"{tools}{os.pathsep}{os.environ['PATH']}",
        SRC=str(source),
        WORK=str(work),
        OUT=str(output),
        LIB_FUZZING_ENGINE="-fsanitize=fuzzer",
    )
    result = subprocess.run(
        [fuzz_shell, "-eu", str(REPO / "tools/fuzz/oss-fuzz/build.sh")],
        env=env,
        capture_output=True,
        text=True,
    )
    if list_fails:
        assert result.returncode != 0
        assert not list(output.iterdir())
    else:
        assert result.returncode == 0, result.stderr
        for fmt in ("vtu", "no_dictionary"):
            assert (output / f"meshioplusplus_fuzz_read_{fmt}").exists()
        for fmt in ("elmer", "cgns"):
            assert not (output / f"meshioplusplus_fuzz_read_{fmt}").exists()
        for op in ("mesh_cad_surface", "triangulate_polygon_2d", "adapt_volume"):
            assert (output / f"meshioplusplus_fuzz_{op}").exists()
        assert (output / "meshioplusplus_fuzz_read_vtu.dict").exists()
        assert not (output / "meshioplusplus_fuzz_read_no_dictionary.dict").exists()
        with zipfile.ZipFile(
            output / "meshioplusplus_fuzz_read_vtu_seed_corpus.zip"
        ) as archive:
            assert archive.read("seed.vtu") == b"positive"
        with zipfile.ZipFile(
            output / "meshioplusplus_fuzz_mesh_cad_surface_seed_corpus.zip"
        ) as archive:
            assert archive.read("case0") == b"op-seed"


@pytest.mark.parametrize("libraries", [False, True])
def test_campaign_library_opt_in(tmp_path, libraries, fuzz_shell):
    build, corpus, output = [tmp_path / name for name in ("build", "seeds", "out")]
    build.mkdir()
    corpus.mkdir()
    for name in ("meshioplusplus_fuzz_read", "meshioplusplus_fuzz_hdf5"):
        binary = build / name
        binary.write_text("#!/bin/sh\necho 'stat::number_of_executed_units: 1'\n")
        binary.chmod(0o755)
    env = dict(os.environ, FORMATS="vtk vtkhdf exodus vtx szplt xdmf elmer")
    if libraries:
        env.update(MIO_FUZZ_LIBRARY_READERS="1", FUZZ_BINARY="meshioplusplus_fuzz_hdf5")
    else:
        env["MIO_FUZZ_LIBRARY_READERS"] = "0"
        env["FUZZ_BINARY"] = "meshioplusplus_fuzz_read"
    subprocess.run(
        [
            fuzz_shell,
            str(REPO / "tools/fuzz/run_campaign.sh"),
            str(build),
            str(corpus),
            str(output),
            "1",
        ],
        env=env,
        check=True,
    )
    assert (output / "vtk/fuzz.log").exists()
    for fmt in ("vtkhdf", "exodus"):
        assert (output / fmt / "fuzz.log").exists() == libraries
    for fmt in ("vtx", "szplt", "xdmf"):
        assert (output / fmt / "fuzz.log").exists()
    assert not (output / "elmer").exists()


def test_bundle_pack_round_trip():
    import struct

    def pack(entries):
        out = bytearray(b"MIOB\x01") + struct.pack("<H", len(entries))
        for name, data in entries:
            name_b = name.encode()
            out += struct.pack("<H", len(name_b)) + name_b
            out += struct.pack("<I", len(data)) + data
        return bytes(out)

    blob = pack([("input.xdmf", b"<Xdmf/>"), ("data.h5", b"\x89HDF\r\n\x1a\n")])
    assert blob.startswith(b"MIOB\x01")
    assert blob[5:7] == struct.pack("<H", 2)


def test_seed_corpus_packs_xdmf_bundles(tmp_path):
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "seed_corpus", REPO / "tools/fuzz/seed_corpus.py"
    )
    seed_corpus = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(seed_corpus)
    out = tmp_path / "seeds"
    out.mkdir()
    assert seed_corpus._xdmf_bundle_seeds(out, 262144) >= 2
    assert list(out.glob("bundle-*.miob"))
    assert list(out.glob("bundle-regions-*.miob"))


def test_native_connectivity_shape_probe(tmp_path):
    executable = os.environ.get("MIO_FUZZ_REPLAY")
    if not executable:
        pytest.skip("set MIO_FUZZ_REPLAY to test the native sanitizer harness")
    h5py = pytest.importorskip("h5py")
    import numpy as np

    path = tmp_path / "short-connectivity"
    with h5py.File(path, "w") as file:
        group = file.create_group("VTKHDF")
        group.attrs["Type"] = np.bytes_("UnstructuredGrid")
        group.attrs["Version"] = np.array([2, 0], dtype="int64")
        group["Points"] = np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        )
        for name, values in {
            "NumberOfPoints": [4],
            "NumberOfCells": [1],
            "NumberOfConnectivityIds": [4],
            "Connectivity": [0, 1, 2],
            "Offsets": [0, 4],
            "Types": [10],
        }.items():
            group[name] = np.array(values, dtype="int64")
    subprocess.run([executable, "-format=vtkhdf", str(path)], check=True, timeout=20)


@pytest.mark.parametrize("failure", ["abort", "sanitizer", "segv"])
def test_native_mutator_isolation(tmp_path, failure):
    executable = os.environ.get("MIO_FUZZ_MUTATOR_PROBE")
    if not executable:
        pytest.skip("set MIO_FUZZ_MUTATOR_PROBE to test native mutator isolation")
    h5py = pytest.importorskip("h5py")
    corpus, artifacts = tmp_path / "corpus", tmp_path / "artifacts"
    corpus.mkdir()
    artifacts.mkdir()
    with h5py.File(corpus / "seed.h5", "w") as file:
        file["values"] = [1, 2, 3]
    result = subprocess.run(
        [
            executable,
            "-runs=100",
            "-seed=42",
            "-mutation_depth=1",
            f"-artifact_prefix={artifacts}/",
            str(corpus),
        ],
        env=dict(os.environ, MIO_MUTATOR_PROBE_FAILURE=failure),
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert result.returncode == 0, result.stderr
    assert "mutator probe: injected failure" in result.stderr
    if failure == "sanitizer":
        assert "AddressSanitizer: heap-use-after-free" in result.stderr
    assert not list(artifacts.iterdir()), result.stderr


FAKE_FUZZER = """#!/bin/sh
# Copies its corpus on -merge=1, and adds an input to it otherwise.
for arg; do
  case "$arg" in
    -merge=1) merge=1 ;;
    -*) ;;
    *) [ -z "$first" ] && first=$arg; last=$arg ;;
  esac
done
if [ -n "$merge" ]; then
  [ "$MIO_FUZZ_FORMAT" = stl ] && exit 1
  for f in "$last"/found-* "$last"/old; do [ -f "$f" ] && cp "$f" "$first/"; done
  exit 0
fi
echo new > "$last/found-$MIO_FUZZ_FORMAT"
echo 'stat::number_of_executed_units: 1'
"""


def test_campaign_keeps_the_corpus(tmp_path, fuzz_shell):
    build, seeds, corpus, kept = [
        tmp_path / name for name in ("build", "seeds", "corpus", "kept")
    ]
    build.mkdir()
    binary = build / "meshioplusplus_fuzz_read"
    binary.write_text(FAKE_FUZZER)
    binary.chmod(0o755)
    (seeds / "vtk").mkdir(parents=True)
    (seeds / "vtk" / "seed").write_text("seed")
    for fmt in ("vtk", "stl"):
        (corpus / fmt).mkdir(parents=True)
        (corpus / fmt / "old").write_text("old")
    script = str(REPO / "tools/fuzz/run_campaign.sh")
    subprocess.run(
        [fuzz_shell, script, str(build), str(seeds), str(tmp_path / "out"), "1"],
        env=dict(
            os.environ,
            FORMATS="vtk stl obj",
            CORPUS_DIR=str(corpus),
            KEEP_DIR=str(kept),
        ),
        check=True,
    )
    # The campaign saw the seeds and the old corpus; the merge dropped the seed.
    started = {p.name for p in (tmp_path / "out/vtk/corpus").iterdir()}
    assert started == {"seed", "old", "found-vtk"}
    assert {p.name for p in (kept / "vtk").iterdir()} == {"old", "found-vtk"}
    assert {p.name for p in (kept / "obj").iterdir()} == {"found-obj"}
    # A merge that fails keeps what the campaign started from.
    assert {p.name for p in (kept / "stl").iterdir()} == {"old"}


def test_fetch_corpus_takes_the_newest_run_that_has_it(tmp_path, fuzz_shell):
    tools = tmp_path / "bin"
    tools.mkdir()
    gh = tools / "gh"
    gh.write_text(
        "#!/bin/sh\n"
        'case "$2" in\n'
        "  list) echo 3; echo 2; echo 1 ;;\n"
        '  download) [ "$3" = 3 ] && exit 1; [ "$7" = b ] && exit 1\n'
        '    echo "$3" > "$9/$7" ;;\n'
        "esac\n"
    )
    gh.chmod(0o755)
    done = subprocess.run(
        [
            fuzz_shell,
            str(REPO / "tools/fuzz/fetch_corpus.sh"),
            str(tmp_path / "corpus"),
            "a",
            "b",
        ],
        env=dict(
            os.environ,
            PATH=f"{tools}{os.pathsep}{os.environ['PATH']}",
            GITHUB_REPOSITORY="o/r",
        ),
        capture_output=True,
        text=True,
        check=True,
    )
    assert (tmp_path / "corpus" / "a").read_text().strip() == "2"
    assert "a: from run 2" in done.stdout
    assert "b: no earlier corpus" in done.stdout
