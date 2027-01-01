"""tools/tet_corpus.py (roadmap 6.7.8): the sample drawn from the metadata,
the fetch's extraction and hash checks, one run end to end (with Netgen) and
the summary. No network: the dataset is a local archive and file:// URLs."""

import importlib.util
import io
import json
import pathlib
import subprocess
import sys
import tarfile
import time

import pytest

import meshioplusplus as mio

try:
    from meshioplusplus import _core
except ImportError:  # pragma: no cover - the numpy-only install
    _core = None

ROOT = pathlib.Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "tet_corpus", ROOT / "tools" / "tet_corpus.py"
)
corpus = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(corpus)

needs_netgen = pytest.mark.skipif(
    not mio.has_netgen(), reason="needs the Netgen backend"
)

GEOMETRY = (
    "file_id,num_boundary_edges,edge_manifold,vertex_manifold,oriented\n"
    "1,0,1,1,1\n"
    "2,0,1,1,1\n"
    "3,12,1,1,1\n"
    "4,0,0,1,1\n"
    "5,0,1,1,1\n"
)
SUMMARY = (
    "ID,Link\n"
    "1,https://example.org/a.stl\n"
    "2,https://example.org/b.STL\n"
    "3,https://example.org/c.stl\n"
    "4,https://example.org/d.stl\n"
    "5,https://example.org/e.obj\n"
)


def test_the_sample_is_the_closed_manifold_stl_models_drawn_by_the_seed():
    import csv

    geometry = list(csv.DictReader(io.StringIO(GEOMETRY)))
    summary = list(csv.DictReader(io.StringIO(SUMMARY)))
    assert corpus.eligible(geometry, summary) == [1, 2]
    ids = list(range(100))
    a = corpus.draw(ids, 6708, 10)
    assert a == corpus.draw(list(reversed(ids)), 6708, 10) == sorted(a)
    assert len(set(a)) == 10 and a != corpus.draw(ids, 1, 10)
    assert corpus.draw([3, 1], 0, 10) == [1, 3]


def _dataset(tmp_path):
    """A stand-in for the dataset: its metadata and an archive of two STL
    models (a closed sphere and an open half of it) plus one left out."""
    base = tmp_path / "hf"
    (base / "metadata").mkdir(parents=True)
    (base / "metadata" / "geometry_data.csv").write_text(GEOMETRY)
    (base / "metadata" / "input_summary.csv").write_text(SUMMARY)
    sphere = mio.icosa_sphere(subdivisions=2)
    src = tmp_path / "raw"
    src.mkdir()
    mio.write(src / "1.stl", sphere)
    tri = sphere.cells[0].data
    keep = sphere.points[tri].mean(axis=1)[:, 2] > 0.0
    mio.write(src / "2.stl", mio.Mesh(sphere.points, [("triangle", tri[keep])]))
    mio.write(src / "3.stl", sphere)
    with tarfile.open(base / "Thingi10K.tar.gz", "w:gz") as tar:
        for name in ("1.stl", "2.stl", "3.stl"):
            tar.add(src / name, arcname=f"Thingi10K/raw_meshes/{name}")
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "Version": 1,
                "models": {},
                "sample": {"count": 5, "seed": 6708},
                "source": {
                    "archive": "Thingi10K.tar.gz",
                    "base": base.as_uri(),
                    "geometry": "metadata/geometry_data.csv",
                    "members": "Thingi10K/raw_meshes",
                    "summary": "metadata/input_summary.csv",
                },
            }
        )
    )
    return manifest, base


def test_fetch_extracts_the_sample_and_records_then_checks_its_hashes(tmp_path):
    manifest, base = _dataset(tmp_path)
    dest, record = tmp_path / "d", tmp_path / "hashes.json"
    argv = ["fetch", "--manifest", str(manifest), "--dest", str(dest)]
    assert corpus.main(argv + ["--record", str(record)]) == 0
    assert sorted(p.name for p in dest.glob("*.stl")) == ["1.stl", "2.stl"]
    assert json.loads((dest / "sample.json").read_text())["ids"] == [1, 2]
    hashes = json.loads(record.read_text())
    assert hashes == {
        "1": corpus.sha256(dest / "1.stl"),
        "2": corpus.sha256(dest / "2.stl"),
    }
    # A recorded hash that no longer matches removes the model and fails.
    doc = json.loads(manifest.read_text())
    doc["models"] = {"1": "0" * 64, "2": hashes["2"]}
    manifest.write_text(json.dumps(doc))
    assert corpus.main(argv) == 1
    assert sorted(p.name for p in dest.glob("*.stl")) == ["2.stl"]
    # A local copy of the archive is read in place of the URL.
    other = tmp_path / "e"
    doc["models"] = hashes
    manifest.write_text(json.dumps(doc))
    archive = str(base / "Thingi10K.tar.gz")
    assert (
        corpus.main(
            [
                "fetch",
                "--manifest",
                str(manifest),
                "--dest",
                str(other),
                "--archive",
                archive,
            ]
        )
        == 0
    )
    assert (other / "1.stl").exists()


@needs_netgen
def test_one_sample_end_to_end(tmp_path, capsys):
    manifest, _ = _dataset(tmp_path)
    dest, out = tmp_path / "d", tmp_path / "run.json"
    assert corpus.main(["fetch", "--manifest", str(manifest), "--dest", str(dest)]) == 0
    assert corpus.main(["run", "--dest", str(dest), "--out", str(out)]) == 0
    run = json.loads(out.read_text())
    rows = {r["id"]: r for r in run["models"]}
    assert rows[1]["status"] == "ok", rows[1]
    assert rows[1]["boundary_preserved"] is True and rows[1]["num_tetrahedra"] > 0
    assert 0.0 < rows[1]["min_dihedral_deg"] < rows[1]["max_dihedral_deg"] < 180.0
    assert rows[1]["num_skin_points_added"] == 0 <= rows[1]["num_points_added"]
    assert 0 <= rows[1]["num_below_5_deg"] <= rows[1]["num_below_20_deg"]
    assert rows[2]["status"] == "refused" and "open" in rows[2]["error"]
    assert corpus.main(["summary", str(out)]) == 0
    text = capsys.readouterr().out
    assert "| meshed | 1 of 1 (100.0%) |" in text
    assert "| points added on the skin | 0 net, in 0 models |" in text
    assert "| accepted (closed, manifold, oriented as read) | 1 of 2 (50.0%) |" in text


@pytest.mark.skipif(_core is None, reason="needs the native core")
def test_a_model_that_crosses_itself_is_meshed_when_asked_to(tmp_path):
    ball = mio.icosa_sphere(1.0, 3)
    parts = [mio.Mesh(ball.points + [dx, 0.0, 0.0], ball.cells) for dx in (0.0, 1.5)]
    path = tmp_path / "1.stl"
    mio.write(path, mio.merge(parts), file_format="stl")
    row = corpus.measure_one(path, "native", 100_000)
    assert row["status"] != "ok" and "cross" in row["error"]
    row = corpus.measure_one(path, "native", 100_000, resolve=True)
    assert row["status"] == "ok" and row["surface_changed"], row
    assert row["num_forced_flat_tetrahedra"] <= row["num_flat_tetrahedra"]


def _crashing_run(tmp_path, monkeypatch, ids, crashing, known):
    """A run over `ids` in which the models in `crashing` segfault (the rest
    return a minimal ok row), against a known-failures file listing `known`."""
    dest = tmp_path / "d"
    dest.mkdir()
    (dest / "sample.json").write_text(json.dumps({"ids": ids}))
    for i in ids:
        (dest / f"{i}.stl").write_text("solid x\nendsolid x\n")

    class Done:
        def __init__(self, fid, crash):
            self.returncode = -11 if crash else 0
            row = {
                "id": fid,
                "status": "ok",
                "num_tetrahedra": 1,
                "boundary_preserved": True,
                "min_dihedral_deg": 10.0,
                "max_dihedral_deg": 100.0,
            }
            self.stdout = "" if crash else json.dumps(row)
            self.stderr = "Segmentation fault" if crash else ""

    def fake(cmd, _timeout):
        fid = int(pathlib.Path(cmd[3]).stem)
        return Done(fid, fid in crashing)

    monkeypatch.setattr(corpus, "_run", fake)
    list_ = tmp_path / "known.json"
    list_.write_text(
        json.dumps({"Version": 1, "models": {str(i): "crashed" for i in known}})
    )
    out = tmp_path / "run.json"
    code = corpus.main(
        ["run", "--dest", str(dest), "--out", str(out), "--known", str(list_)]
    )
    return code, json.loads(out.read_text())


def test_a_new_crash_fails_the_run_naming_the_model(tmp_path, monkeypatch, capsys):
    code, run = _crashing_run(tmp_path, monkeypatch, [7], {7}, known=[])
    assert code == 1
    assert "model 7 crashed or hung (NEW)" in capsys.readouterr().err
    assert run["models"][0]["status"] == "crashed" and run["new_failures"] == [7]


def test_a_known_crash_passes_and_a_fixed_one_is_reported(
    tmp_path, monkeypatch, capsys
):
    code, run = _crashing_run(tmp_path, monkeypatch, [7, 8], {7}, known=[7, 8])
    err = capsys.readouterr().err
    assert code == 0
    assert "model 7 crashed or hung (known)" in err
    assert "model 8 no longer crashes or hangs" in err
    assert (run["known_failures"], run["new_failures"], run["fixed"]) == ([7], [], [8])
    text = corpus.render(run)
    assert "Crashed or hung: 1 known, 0 new, 1 fixed (8: remove from" in text


def test_a_known_model_not_run_is_not_reported_fixed(tmp_path, monkeypatch):
    _, run = _crashing_run(tmp_path, monkeypatch, [7], set(), known=[7, 99])
    assert run["fixed"] == [7]  # 99 was not in this run's sample


@pytest.mark.parametrize("name", ["known_failures", "known_failures_native"])
def test_the_committed_known_failures_are_sample_ids(name):
    path = corpus.KNOWN.with_name(f"{name}.json")
    known = json.loads(path.read_text())
    assert known["Version"] == 1
    # The native backend neither crashes nor hangs on any (roadmap 23.15.1).
    assert bool(known["models"]) == (name == "known_failures")
    assert all(v in ("crashed", "timeout") for v in known["models"].values())
    assert corpus.load_known(path) == {int(k) for k in known["models"]}
    assert corpus.load_known("") == set()


@pytest.mark.skipif(sys.platform == "win32", reason="process groups")
def test_a_timeout_ends_the_programs_of_the_model(tmp_path):
    late = tmp_path / "late"
    child = f"import time, pathlib; time.sleep(3); pathlib.Path({str(late)!r}).touch()"
    code = f"import subprocess, sys; subprocess.run([sys.executable, '-c', {child!r}])"
    with pytest.raises(subprocess.TimeoutExpired):
        corpus._run([sys.executable, "-c", code], 1.0)
    time.sleep(3)
    assert not late.exists()


def test_the_summary_counts_refusals_by_cause():
    prefix = "meshio++: tetrahedralize: "
    errors = {
        1: prefix + "triangle 3 and triangle 9 cross",
        2: prefix + "the surface must be closed, manifold, consistently oriented",
        3: prefix + "the mesh would have more than 50 tetrahedra (max_cells)",
        4: prefix + "the surface's edges take more than 40 points to recover",
    }
    rows = [{"id": i, "status": "refused", "error": e} for i, e in errors.items()]
    rows.append({"id": 5, "status": "read_failed", "error": "triangle 1 cross"})
    assert corpus.refusals(rows) == {
        "a surface that crosses itself": [1],
        "a surface that is not closed, manifold and oriented": [2],
        "more tetrahedra than max_cells": [3],
        corpus.OWN_LIMIT: [4],
    }
    doc = {
        "settings": {"backend": "native"},
        "meshioplusplus": "0",
        "models": rows + [{**rows[0], "id": 10 + i} for i in range(10)],
    }
    text = corpus.render(doc)
    assert "a surface that crosses itself 11;" in text  # many: a number alone
    assert "the mesher's own limits 1 (4)" in text
