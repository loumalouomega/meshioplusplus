"""Out-of-order scrubbing, budgets, proxy picks, progressive reads and a
ten-fixture replay (roadmap 20.42, 20.43)."""

import numpy as np
import pytest

import meshioplusplus as mio

pytest.importorskip("meshioplusplus_gui")
from meshioplusplus_gui import large_models as lm  # noqa: E402
from meshioplusplus_gui import reliability as rel  # noqa: E402
from meshioplusplus_gui import workflow as wf  # noqa: E402
from meshioplusplus_gui.session import Session  # noqa: E402


def test_backwards_scrub_with_reads_out_of_order():
    frames = [mio.box(dims=(4, 4, 4), cell_type="tetra") for _ in range(6)]
    size = lm.estimate_bytes
    cache = lm.FrameCache(3 * frames[0].points.nbytes)
    scheduler = lm.FrameScheduler()
    tokens = [scheduler.request(step) for step in (5, 4, 3, 2)]
    for index in (1, 3, 0, 2):  # replies arrive out of order
        token = tokens[index]
        accepted = scheduler.complete(token, frames[token[1]])
        assert accepted == (token[1] == 2)
        cache.put(token[1], frames[token[1]], frames[token[1]].points.nbytes)
        assert cache.used <= cache.budget
    assert scheduler.active[0] == 2 and cache.evictions
    assert size is not None
    proxy = rel.build_decimated_proxy(frames[2], max_cells=20)
    full, original = proxy.resolve_pick(3)
    assert full == 3 * proxy.stride and original == full


def test_geometry_first_then_fields(tmp_path):
    mesh = mio.box(dims=(2, 2, 2), cell_type="tetra")
    mesh.point_data["u"] = np.arange(len(mesh.points), dtype=float)
    mesh.write(tmp_path / "m.vtu")
    s = Session()
    steps = s.open_progressively(str(tmp_path / "m.vtu"))
    doc = next(steps)
    assert not doc.mesh.point_data
    assert "u" in next(steps).mesh.point_data
    assert next(steps, None) is None


def test_record_once_replay_on_ten_fixtures(tmp_path):
    log = [
        "mesh = mio.clean(mesh)",
        "mesh = mio.refine(mesh)",
        "mio.write(r'%s/out_{name}.vtu', mesh)" % tmp_path,
    ]
    flow = wf.Workflow.from_log(log[:2])
    assert flow.validate() == []
    flow.steps[0].check = "has cells"
    flow.checks["has cells"] = lambda s, d: len(d.mesh.cells[0].data) > 0

    def load(session, fixture):
        if fixture == "bad":
            raise OSError("unreadable input")
        session.add(mio.box(dims=(1 + fixture % 3, 1, 1), cell_type="tetra"), "input")
        return "input"

    fixtures = list(range(9)) + ["bad"]
    cache = wf.StepCache()
    report = wf.run(flow, fixtures, Session, load, cache=cache)
    assert [report[f]["status"] for f in fixtures] == ["ok"] * 9 + ["failed"]
    assert "unreadable" in report["bad"]["error"]

    def export_flow(option):
        return wf.Workflow.from_log(
            log[:2]
            + [
                f"mio.write(r'{tmp_path}/out.vtu', session.document().mesh, binary={option})"
            ]
        )

    first = wf.run(export_flow(True), [0], Session, load, cache=cache)
    assert first[0]["cached"] == 2 and first[0]["ran"] == 1
    out = tmp_path / "out.vtu"
    binary = out.read_bytes()
    second = wf.run(export_flow(False), [0], Session, load, cache=cache)
    assert second[0]["cached"] == 2 and out.read_bytes() != binary
    out.unlink()
    wf.run(export_flow(False), [0], Session, load, cache=cache)
    assert out.exists()  # an export is never skipped by the cache


def test_recipe_checks_expected_outputs(tmp_path):

    path = tmp_path / "a.vtu"
    mio.box(dims=(1, 1, 1)).write(path)
    session = Session()
    session.add(mio.read(path), "input")
    digest = wf.result_digest(session.document().mesh)
    flow = wf.Workflow([], {})
    code, desktop = wf.recipe(flow, [path], expected={path: digest})
    exec(code, {})
    bad, _ = wf.recipe(flow, [path], expected={path: "0"})
    with pytest.raises(AssertionError):
        exec(bad, {})
    assert desktop == []
