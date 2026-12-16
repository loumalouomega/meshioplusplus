"""Sketch constraints, laminates, interference, recovery, graphs, curves."""

from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui")
cs = pytest.importorskip("meshioplusplus_gui.constraint_solver")
lam = pytest.importorskip("meshioplusplus_gui.laminate")
itf = pytest.importorskip("meshioplusplus_gui.interference")
sr = pytest.importorskip("meshioplusplus_gui.stress_recovery")
fg = pytest.importorskip("meshioplusplus_gui.field_graph")
mc = pytest.importorskip("meshioplusplus_gui.material_curves")
sl = pytest.importorskip("meshioplusplus_gui.solver_log")
st = pytest.importorskip("meshioplusplus_gui.streamlines")
rv = pytest.importorskip("meshioplusplus_gui.project_revisions")


def test_parameters():
    v = cs.resolve({"w": 10, "h": "w / 2", "area": "w * h"})
    assert v["area"] == 50.0
    with pytest.raises(ValueError):
        cs.resolve({"a": "b", "b": "a"})
    with pytest.raises(ValueError):
        cs.evaluate("__import__('os')", {})


def test_sketch_rectangle_changes_with_parameter():
    pts = [[0, 0], [9, 1], [9, 4], [1, 4]]
    s = cs.Sketch(pts)
    s.fix(0, (0, 0))
    s.horizontal(0, 1)
    s.vertical(1, 2)
    s.horizontal(2, 3)
    s.vertical(3, 0)
    s.distance(0, 1, 12.0)
    s.distance(1, 2, 5.0)
    info = s.solve()
    assert info["converged"] and info["dof"] == 0
    assert np.allclose(s.points, [[0, 0], [12, 0], [12, 5], [0, 5]], atol=1e-6)
    t = cs.Sketch(pts)
    t.fix(0, (0, 0))
    assert t.solve()["dof"] == 6
    c = cs.Sketch([[0, 0], [1, 0]])
    c.distance(0, 1, 2.0)
    c.distance(0, 1, 3.0)
    c.solve()
    assert c.conflicting()


STEEL_CFRP = dict(E1=140e9, E2=10e9, G12=5e9, nu12=0.3)


def test_laminate():
    quasi = lam.Layup(
        [(0, 1e-3), (45, 1e-3), (-45, 1e-3), (90, 1e-3)], STEEL_CFRP, symmetric=True
    )
    assert quasi.is_symmetric()
    abd = quasi.abd()
    assert abd[0, 0] == pytest.approx(abd[1, 1], rel=0.05)  # quasi-isotropic
    unsym = lam.Layup([(0, 1e-3), (90, 1e-3)], STEEL_CFRP)
    assert not unsym.is_symmetric()
    ply = lam.Layup([(0, 1e-3)], STEEL_CFRP).ply_stresses([1e-3, 0, 0])
    assert ply[0, 0] == pytest.approx(140e6, rel=0.01)
    assert lam.tsai_wu([1.6e9, 0, 0], 1500e6, 1200e6, 50e6, 200e6, 70e6) > 1
    assert lam.tsai_wu([100e6, 0, 0], 1500e6, 1200e6, 50e6, 200e6, 70e6) < 1
    with pytest.raises(ValueError):
        lam.Layup([], STEEL_CFRP)


def test_interference():
    cube = np.array([[0, 0, 0], [1, 1, 1.0]])
    parts = {"a": cube, "b": cube + [0.5, 0, 0], "c": cube + [5, 0, 0]}
    assert itf.pairs(parts) == [("a", "b", 0.5)]
    assert itf.clearance(itf.aabb(cube), itf.aabb(parts["c"])) == pytest.approx(4.0)
    moved = itf.place(cube, itf.rotation([0, 0, 1], 90), [1, 0, 0])
    assert np.allclose(moved[1], [0, 1, 1])
    assert list(itf.penetrating_points(parts["b"], itf.aabb(cube))) == [0]


def test_stress_recovery():
    conn = [[0, 1], [1, 2]]
    node, spread = sr.nodal_average(conn, [10.0, 30.0], 4)
    assert node[1] == 20 and spread[1] == 20 and np.isnan(node[3])
    a, b = sr.extrapolate_gauss_line(1.0, 1.0)
    assert (a, b) == (pytest.approx(1.0), pytest.approx(1.0))
    assert sr.von_mises([[100, 0, 0, 0, 0, 0]])[0] == pytest.approx(100)
    assert sr.principal([[0, 0, 0, 5, 0, 0]])[0].tolist() == pytest.approx([5, 0, -5])


def test_field_graph():
    g = fg.FieldGraph()
    g.define("sum", ["T", "P"])
    g.define("ratio", ["sum", "P"])
    for n in ("sum", "ratio"):
        g.computed(n)
    assert g.changed("T") == ["ratio", "sum"]
    assert g.order() == ["sum", "ratio"] and g.explain("ratio") == ["sum"]
    g.computed("sum")
    assert g.changed("Q") == []
    with pytest.raises(ValueError):
        g.define("sum", ["ratio"])


def test_material_curves():
    e = np.linspace(0, 0.02, 21)
    s = np.minimum(200e9 * e, 300e6 + 2e9 * (e - 0.0015))
    assert mc.validate(e, s) == []
    assert "strain must increase strictly" in mc.validate([0, 0, 1], [0, 1, 2])
    E, sy, H = mc.bilinear(e, s)
    assert E == pytest.approx(200e9, rel=1e-6) and 300e6 < sy < 320e6
    assert H == pytest.approx(2e9, rel=0.05)
    with pytest.raises(ValueError):
        mc.bilinear(e, 1e9 * e)


def test_solver_log():
    log = "ok\n*** WARNING: negative jacobian in element 12 near node 7\nERROR material 'steel' has no density\n"
    d = sl.parse(log)
    assert sl.summary(d) == {"error": 1, "warning": 1, "note": 0}
    assert d[0]["objects"] == {"element": ["12"], "node": ["7"]}
    cases = {
        "c1": {"element": {12}},
        "c2": {"element": {3}},
        "c3": {"material": {"steel"}},
    }
    assert sl.affected_cases(d, cases) == ["c1", "c3"]


def test_streamlines():
    def rot(x):
        return np.array([-x[1], x[0]])

    pts, why = st.rk4(rot, [1, 0], 0.01, 629)
    assert why == "max_steps" and np.allclose(np.linalg.norm(pts, axis=1), 1, atol=1e-6)
    assert st.length(pts) == pytest.approx(2 * np.pi, rel=1e-2)
    _, why = st.rk4(
        lambda x: np.array([1.0, 0]), [0, 0], 0.5, 100, bounds=([-1, -1], [2, 1])
    )
    assert why == "left domain"
    assert st.rk4(lambda x: np.zeros(2), [0, 0], 0.1)[1] == "stagnation"
    assert st.divergence_free_error(rot, [[1, 2]]) < 1e-6
    assert len(st.seeds_on_line([0, 0], [1, 0], 5)) == 5


def test_revisions():
    r = rv.Revisions({"a": 1, "b": 2})
    r.commit({"a": 1, "b": 3})
    r.branch("alt")
    r.commit({"a": 5, "c": 0})
    assert r.diff("main", "alt") == {"added": ["c"], "removed": ["b"], "changed": ["a"]}
    assert r.switch("main") == {"a": 1, "b": 3}
    assert len(r.history("alt")) == 3
    with pytest.raises(ValueError):
        r.branch("alt")
    assert rv.missing_dependencies({"files": ["x.step", "y.msh"]}, ["x.step"]) == [
        "y.msh"
    ]


def test_compare_recovery_lists_what_an_autosave_would_change(tmp_path):
    import json

    from meshioplusplus_gui.project import AUTOSAVE_SUFFIX
    from meshioplusplus_gui.session import Session

    path = tmp_path / "study.mioproj.json"
    path.write_text(
        json.dumps(
            dict(
                saved_at="2026-01-01T10:00:00Z",
                documents=[
                    dict(name="a", sha256="1"),
                    dict(name="b", sha256="2"),
                    dict(name="c", sha256="3"),
                ],
            )
        )
    )
    s = Session()
    none = s.compare_recovery(str(path))
    assert none["has_autosave"] is False and none["added"] == [] and not none["newer"]
    (tmp_path / ("study.mioproj" + AUTOSAVE_SUFFIX)).write_text(
        json.dumps(
            dict(
                saved_at="2026-01-01T11:30:00Z",
                documents=[
                    dict(name="a", sha256="1"),
                    dict(name="b", sha256="9"),
                    dict(name="d", sha256="4"),
                ],
            )
        )
    )
    res = s.compare_recovery(str(path))
    assert res["newer"] and res["autosave_at"] == "2026-01-01T11:30:00Z"
    assert res["added"] == ["d"] and res["removed"] == ["c"]
    assert res["changed"] == ["b"] and res["unchanged"] == ["a"]
    path.write_text("{")
    with pytest.raises(ValueError, match="not valid JSON"):
        s.compare_recovery(str(path))
    with pytest.raises(FileNotFoundError):
        s.compare_recovery(str(tmp_path / "missing.mioproj.json"))


def test_project_recovery_dock_describes_and_opens(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.ui.project_recovery_dock import (
        ProjectRecoveryDock,
        describe,
    )
    from PySide6.QtWidgets import QApplication

    QApplication.instance() or QApplication([])
    text = describe(
        dict(
            has_autosave=True,
            saved_at="a",
            autosave_at="b",
            newer=True,
            added=["x"],
            removed=[],
            changed=["y"],
            unchanged=["z"],
        )
    )
    assert "(newer)" in text and "Only in the autosave: x" in text
    assert "No autosave" in describe(dict(has_autosave=False, saved_at=None))

    calls = []

    class FakeSession:
        def compare_recovery(self, path):
            if not path:
                raise ValueError("no path")
            return dict(has_autosave=False, saved_at="t")

        def open_project(self, path, use_autosave=False, read_only=False):
            calls.append((path, use_autosave))
            return object()

    class FakeWindow:
        session = FakeSession()

        def _refresh_panel(self):
            calls.append("refresh")

    from PySide6.QtWidgets import QMainWindow

    host = QMainWindow()
    dock = ProjectRecoveryDock(host)
    dock.window = FakeWindow()
    assert dock.compare() is None and "Cannot compare" in dock.report.toPlainText()
    dock.path.setText("p.mioproj.json")
    assert dock.compare()["saved_at"] == "t"
    dock.open(True)
    assert calls == [("p.mioproj.json", True), "refresh"]


def test_start_page_flags_projects_with_a_newer_autosave(tmp_path, monkeypatch, qtbot):
    import json

    from meshioplusplus_gui import project_revisions as pr
    from meshioplusplus_gui.ui import start_page

    def project(name, saved, auto=None):
        man = tmp_path / f"{name}.mioproj.json"
        man.write_text(json.dumps(dict(saved_at=saved, documents=[])))
        if auto:
            (tmp_path / f"{name}.mioproj.autosave.json").write_text(
                json.dumps(dict(saved_at=auto, documents=[]))
            )
        return str(man)

    newer = project("a", "2026-01-01T00:00:00", "2026-01-02T00:00:00")
    older = project("b", "2026-01-02T00:00:00", "2026-01-01T00:00:00")
    plain = project("c", "2026-01-01T00:00:00")
    broken = str(tmp_path / "missing.mioproj.json")
    assert pr.pending_recoveries([newer, older, plain, broken]) == [
        (newer, "2026-01-02T00:00:00")
    ]
    monkeypatch.setattr(
        start_page,
        "recent_projects",
        lambda *a: [dict(path=p, title=Path(p).name) for p in (newer, plain)],
    )
    page = start_page.StartPageDialog()
    qtbot.addWidget(page)
    assert "a.mioproj.json" in page.recovery_note.text()
    assert "[newer autosave]" in page.recent_list.item(0).text()
    assert "[newer autosave]" not in page.recent_list.item(1).text()


def test_thumbnails_are_written_beside_manifests_and_shown_by_the_recovery_dock(
    tmp_path,
):
    import json
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui.ui.project_recovery_dock import ProjectRecoveryDock
    from PySide6.QtGui import QColor, QImage
    from PySide6.QtWidgets import QApplication, QMainWindow

    QApplication.instance() or QApplication([])
    man = tmp_path / "p.mioproj.json"
    assert pj.thumbnail_path(man).name == "p.mioproj.thumb.png"

    class Quiet:
        screenshot_provider = None

    assert pj.write_thumbnail(Quiet(), man) is False

    class Shot:
        screenshot_provider = object()

        def __init__(self, fail=False):
            self.fail = fail

        def screenshot(self, path, **kw):
            if self.fail:
                raise RuntimeError("not shown")
            img = QImage(40, 30, QImage.Format_RGB32)
            img.fill(QColor("red"))
            img.save(path)

    assert pj.write_thumbnail(Shot(True), man) is False
    assert pj.write_thumbnail(Shot(), man) is True
    man.write_text(json.dumps(dict(saved_at="a", documents=[])))
    host = QMainWindow()
    dock = ProjectRecoveryDock(host)
    dock.window = type(
        "W",
        (),
        {
            "session": type(
                "S",
                (),
                {
                    "compare_recovery": staticmethod(
                        lambda p: dict(has_autosave=False, saved_at="a")
                    )
                },
            )()
        },
    )()
    dock.path.setText(str(man))
    dock.compare()
    assert dock._show_thumbnails() == ["Last save"]
    assert dock.auto_thumb.pixmap().isNull()


def test_relink_proposals_are_exact_and_directory_substitution_is_previewed(tmp_path):
    import hashlib

    from meshioplusplus_gui import project_revisions as pr
    from meshioplusplus_gui.project import MissingFileIssue

    new = tmp_path / "moved"
    (new / "sub").mkdir(parents=True)
    good = new / "sub" / "bar.vtu"
    good.write_bytes(b"geometry v1")
    renamed = new / "other_name.dat"
    renamed.write_bytes(b"solver deck")
    same_name = new / "case.msh"
    same_name.write_bytes(b"CHANGED content")
    sha = lambda b: hashlib.sha256(b).hexdigest()  # noqa: E731
    old = tmp_path / "old"
    issues = [
        MissingFileIssue(
            "a",
            "bar",
            "mesh",
            str(old / "sub" / "bar.vtu"),
            "missing",
            sha(b"geometry v1"),
        ),
        MissingFileIssue(
            "b", "deck", "solver", str(old / "deck.dat"), "missing", sha(b"solver deck")
        ),
        MissingFileIssue(
            "c", "case", "mesh", str(old / "case.msh"), "missing", sha(b"original")
        ),
        MissingFileIssue("d", "gone", "mesh", str(old / "gone.vtk"), "missing", None),
    ]
    got = pr.propose_relinks(issues, [new])
    assert got["proposals"] == {
        "a": str(good),
        "b": str(renamed),
    }  # b found by checksum
    assert got["candidates"] == {"c": [str(same_name)]}  # same name, other content
    assert got["unmatched"] == ["d"]
    found, absent = pr.directory_substitution(issues, old, new)
    assert found == {"a": str(good), "c": str(same_name)}
    assert absent == ["b", "d"]
    assert pr.directory_substitution(issues, tmp_path / "elsewhere", new) == ({}, [])


def test_resolver_dialog_applies_only_exact_matches(tmp_path, qtbot):
    import hashlib

    from meshioplusplus_gui.project import MissingFileIssue
    from meshioplusplus_gui.ui.start_page import MissingFileResolverDialog

    (tmp_path / "bar.vtu").write_bytes(b"one")
    (tmp_path / "case.msh").write_bytes(b"changed")
    sha = lambda b: hashlib.sha256(b).hexdigest()  # noqa: E731
    issues = [
        MissingFileIssue("a", "bar", "mesh", "/old/bar.vtu", "missing", sha(b"one")),
        MissingFileIssue("c", "case", "mesh", "/old/case.msh", "missing", sha(b"orig")),
        MissingFileIssue("d", "lost", "mesh", "/old/lost.vtk", "missing", None),
    ]
    dlg = MissingFileResolverDialog(issues)
    qtbot.addWidget(dlg)
    dlg.propose(str(tmp_path))
    assert dlg.relinks == {"a": str(tmp_path / "bar.vtu")}
    text = dlg.note.text()
    assert (
        "1 exact match" in text
        and "not applied: case" in text
        and "not found: lost" in text
    )


def test_migration_preview_and_recovered_copy_name(tmp_path):
    import json

    from meshioplusplus_gui import project_revisions as pr
    from meshioplusplus_gui.project import SCHEMA_VERSION

    def write(name, **d):
        p = tmp_path / name
        p.write_text(json.dumps(d))
        return p

    old = write("old.mioproj.json", documents=[])
    prev = pr.preview_migration(old)
    assert (
        prev["status"] == "upgrade"
        and prev["version"] == 0
        and "project_id" in prev["added"]
    )
    assert json.loads(old.read_text()) == {"documents": []}  # the file is untouched
    new = write("new.mioproj.json", schema_version=SCHEMA_VERSION + 1)
    assert pr.preview_migration(new) == dict(
        version=SCHEMA_VERSION + 1,
        supported=SCHEMA_VERSION,
        added=[],
        readable=False,
        status="newer",
    )
    full = write(
        "full.mioproj.json",
        schema_version=SCHEMA_VERSION,
        companions=[],
        view_presets={},
        cameras={},
        embedded_scripts={},
        problem=None,
        runs=[],
    )
    assert pr.preview_migration(full)["status"] == "current"
    (tmp_path / "bad.mioproj.json").write_text("{")
    with pytest.raises(ValueError):
        pr.preview_migration(tmp_path / "bad.mioproj.json")
    first = pr.recovered_copy_path(new)
    assert first.name == "new.recovered.mioproj.json"
    first.write_text("{}")
    assert pr.recovered_copy_path(new).name == "new.recovered2.mioproj.json"


def test_recovery_dock_explains_migration(tmp_path):
    import json
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.ui.project_recovery_dock import ProjectRecoveryDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    QApplication.instance() or QApplication([])
    host = QMainWindow()
    dock = ProjectRecoveryDock(host)
    dock.window = type(
        "W",
        (),
        {
            "session": type(
                "S",
                (),
                {
                    "compare_recovery": staticmethod(
                        lambda p: dict(has_autosave=False, saved_at=None)
                    )
                },
            )()
        },
    )()
    man = tmp_path / "x.mioproj.json"
    man.write_text(json.dumps(dict(schema_version=99)))
    dock.path.setText(str(man))
    dock.compare()
    text = dock.report.toPlainText()
    assert "newer version" in text and "x.recovered.mioproj.json" in text
    calls = []
    dock.window.session.open_project = lambda path, **kw: calls.append(kw) or object()
    dock.window._refresh_panel = lambda: None
    dock.open(False, read_only=True)
    assert calls == [dict(use_autosave=False, read_only=True)]
    assert "read-only" in dock.report.toPlainText()
    man.write_text(json.dumps(dict(documents=[])))
    dock.compare()
    assert "upgrades schema 0" in dock.report.toPlainText()


def test_session_branches_fork_switch_and_report_divergence():
    import copy

    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    s = Session()
    s.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "part")
    base = s.documents["part"].mesh
    s.commit_checkpoint()  # main-2
    s.fork_branch("thick")

    def move(dx):
        m = copy.deepcopy(s.documents["part"].mesh)
        m.points = m.points + dx
        s._replace(s.documents["part"], m, label="move")

    move(1.0)
    s.commit_checkpoint()  # thick-1
    assert s.switch_branch("main") == dict(branch="main", changed=["part"], missing=[])
    assert np.allclose(s.documents["part"].mesh.points, base.points)
    rep = {r[0]: r for r in s.branch_report()}
    assert rep["thick"][3] == "main-2" and rep["thick"][4] == ["thick-1"]
    assert rep["main"][4] == []
    assert s.switch_branch("thick")["changed"] == ["part"]
    assert np.allclose(s.documents["part"].mesh.points, base.points + 1.0)
    s.undo()
    assert np.allclose(s.documents["part"].mesh.points, base.points)
    with pytest.raises(ValueError):
        s.fork_branch("main")
    with pytest.raises(KeyError):
        s.switch_branch("nope")
    del s.documents["part"]
    assert s.switch_branch("main")["missing"] == ["part"]


def test_recovery_dock_forks_switches_and_lists_branches():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.project_recovery_dock import ProjectRecoveryDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio

    QApplication.instance() or QApplication([])

    class Host(QMainWindow):
        session = Session()

        def _refresh_panel(self):
            pass

    host = Host()
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    host.session.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "part")
    dock = ProjectRecoveryDock(host)
    assert dock.checkpoint() == "main-2"
    dock.branch_name.setText("alt")
    assert dock.fork() == "alt"
    dock.fork()
    assert "Cannot fork" in dock.report.toPlainText()
    host.session.commit_checkpoint()
    dock.branch_name.setText("main")
    assert dock.switch()["branch"] == "main"
    rows = dock.show_branches()
    assert (
        len(rows) == 2 and "parted from main after main-2" in dock.report.toPlainText()
    )
    dock.branch_name.setText("zzz")
    assert dock.switch() is None and "no such branch" in dock.report.toPlainText()


def test_branch_comparison_and_copying_a_field_between_branches():
    import copy

    from meshioplusplus_gui import project_revisions as pr
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    s = Session()
    s.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "part")
    s.fork_branch("alt")
    m = copy.deepcopy(s.documents["part"].mesh)
    m.point_data["temp"] = np.array([1.0, 2.0, 3.0])
    m.cell_data["mat"] = [np.array([7])]
    m.points = m.points * 2
    s._replace(s.documents["part"], m, label="edit")
    s.commit_checkpoint()
    s.switch_branch("main")
    diff = s.compare_branches("main", "alt")
    assert diff["fields"]["point"]["added"] == ["temp"]
    assert diff["fields"]["cell"]["added"] == ["mat[0]"]
    assert (
        diff["geometry"]["same_points"] is False
        and diff["geometry"]["same_connectivity"]
    )
    assert diff["sets"]["cell_sets"] == dict(added=[], removed=[], changed=[])
    assert pr.compare_meshes(m, m)["geometry"]["same_points"]
    assert s.copy_field_from_branch("alt", "temp", preview=True) == dict(
        kind="point", length=3, overwrites=False
    )
    assert "temp" not in s.documents["part"].mesh.point_data
    assert s.copy_field_from_branch("alt", "mat")["kind"] == "cell"
    assert s.documents["part"].mesh.cell_data["mat"][0].tolist() == [7]
    s.copy_field_from_branch("alt", "temp")
    assert s.documents["part"].mesh.point_data["temp"].tolist() == [1.0, 2.0, 3.0]
    s.undo()
    assert "temp" not in s.documents["part"].mesh.point_data
    with pytest.raises(KeyError):
        s.copy_field_from_branch("alt", "nope")
    with pytest.raises(KeyError):
        s.compare_branches("main", "zzz")


def test_recovery_dock_compares_a_branch_and_copies_a_field():
    import copy
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.project_recovery_dock import ProjectRecoveryDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio

    QApplication.instance() or QApplication([])

    class Host(QMainWindow):
        session = Session()

        def _refresh_panel(self):
            pass

    host = Host()
    s = host.session
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]])
    s.add(mio.Mesh(pts, [("triangle", np.array([[0, 1, 2]]))]), "part")
    dock = ProjectRecoveryDock(host)
    dock.branch_name.setText("alt")
    dock.fork()
    m = copy.deepcopy(s.documents["part"].mesh)
    m.point_data["temp"] = np.array([1.0, 2.0, 3.0])
    s._replace(s.documents["part"], m, label="edit")
    s.commit_checkpoint()
    s.switch_branch("main")
    assert dock.compare_branch()["fields"]["point"]["added"] == ["temp"]
    assert "point: added temp" in dock.report.toPlainText()
    dock.field_name.setText("temp")
    assert dock.copy_field(True)["kind"] == "point"
    assert "Would copy temp" in dock.report.toPlainText()
    dock.copy_field(False)
    assert "temp" in s.documents["part"].mesh.point_data
    dock.field_name.setText("nope")
    assert dock.copy_field(True) is None and "Cannot copy" in dock.report.toPlainText()
    dock.branch_name.setText("zzz")
    assert dock.compare_branch() is None


def test_a_newer_project_opens_read_only_and_only_a_copy_can_be_saved(tmp_path):
    import json

    import pytest
    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui.session import Session

    root = tmp_path / "proj"
    root.mkdir()
    man = root / "project.mioproj.json"
    (root / "assets").mkdir()
    man.write_text(
        json.dumps(
            dict(
                schema_version=pj.SCHEMA_VERSION + 3,
                project_id="abc",
                title="From the future",
                documents=[],
                shiny_new_key={"x": 1},
            )
        )
    )
    s = Session()
    with pytest.raises(ValueError, match="newer"):
        s.open_project(str(root))
    s = Session()
    info = s.open_project(str(root), read_only=True)
    assert info.title == "From the future" and s.read_only_project == str(root)
    with pytest.raises(PermissionError, match="read-only"):
        s.save_project(str(root))
    before = man.read_text()
    assert man.read_text() == before
    copy = tmp_path / "recovered"
    s.save_project(str(copy))  # a different path is the explicit save-as
    saved = json.loads((copy / "project.mioproj.json").read_text())
    assert saved["schema_version"] == pj.SCHEMA_VERSION
    # a normal open clears the flag
    s.open_project(str(copy))
    assert s.read_only_project is None


def test_recovery_lists_the_commands_an_autosave_would_bring_back(tmp_path):
    import json

    from meshioplusplus_gui import project_revisions as pr
    from meshioplusplus_gui.ui.project_recovery_dock import describe

    man = tmp_path / "p.mioproj.json"
    auto = tmp_path / "p.mioproj.autosave.json"
    man.write_text(
        json.dumps(dict(saved_at="a", documents=[], operations=["x = 1", "y = 2"]))
    )
    auto.write_text(
        json.dumps(
            dict(
                saved_at="b", documents=[], operations=["x = 1", "y = 2", "z = 3\nmore"]
            )
        )
    )
    cmp = pr.compare_recovery(man)
    assert cmp["operations"] == dict(new=["z = 3\nmore"], diverged=False)
    text = describe(cmp)
    assert "would bring back: 1" in text and "z = 3" in text and "more" not in text
    auto.write_text(json.dumps(dict(saved_at="b", documents=[], operations=["q = 9"])))
    assert pr.compare_recovery(man)["operations"] == dict(new=["q = 9"], diverged=True)
    assert "differs from the save" in describe(pr.compare_recovery(man))
    auto.write_text(json.dumps(dict(saved_at="b", documents=[])))  # an older autosave
    assert pr.compare_recovery(man)["operations"]["new"] == []
    man.write_text(json.dumps(dict(saved_at="a", documents=[])))  # an older save
    assert pr.compare_recovery(man)["operations"]["new"] == []


def test_save_project_keeps_the_command_log_as_inert_text(tmp_path):
    import json

    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui.session import Session

    s = Session()
    s.record("a = 1")
    s.record("b = 2")
    man = pj.save_project(s, tmp_path / "proj", _record=False)
    assert man["operations"] == ["a = 1", "b = 2"]
    on_disk = json.loads((tmp_path / "proj" / "project.mioproj.json").read_text())
    assert on_disk["operations"] == ["a = 1", "b = 2"]
    s.log.extend(f"c{i} = 1" for i in range(pj.OPERATION_LIMIT + 10))
    assert (
        len(pj.save_project(s, tmp_path / "proj", _record=False)["operations"])
        == pj.OPERATION_LIMIT
    )


def test_an_interrupted_save_leaves_the_last_complete_revision_intact(
    tmp_path, monkeypatch
):
    import json
    import os

    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui import project_revisions as pr
    from meshioplusplus_gui.session import Session

    root = tmp_path / "proj"
    s = Session()
    s.record("first = 1")
    pj.save_project(s, root, title="good", _record=False)
    manifest = root / "project.mioproj.json"
    good = manifest.read_text()
    s.record("second = 2")
    real_replace = os.replace

    def cut(src, dst, *a, **k):
        if str(dst).endswith(".mioproj.json"):
            raise OSError("power lost")
        return real_replace(src, dst, *a, **k)

    monkeypatch.setattr(pj.os, "replace", cut)
    with pytest.raises(OSError, match="power lost"):
        pj.save_project(s, root, title="half written", _record=False)
    monkeypatch.undo()
    assert manifest.read_text() == good  # the last complete save is untouched
    assert not [p for p in root.iterdir() if p.name.endswith(".tmp")]
    assert json.loads(manifest.read_text())["title"] == "good"
    # an autosave taken after the interruption is a clean candidate to recover
    pj.save_project(s, root, autosave=True, _record=False)
    cmp = pr.compare_recovery(manifest)
    assert cmp["has_autosave"] and cmp["operations"] == dict(
        new=["second = 2"], diverged=False
    )
    fresh = Session()
    assert pj.load_project(fresh, root).title == "good"


def test_a_view_and_a_material_can_be_copied_from_another_branch():
    from meshioplusplus_gui.problem import (
        Material,
        ProblemDefinition,
        SectionAssignment,
    )
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    s = Session()
    s.add(
        mio.Mesh(
            np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        ),
        "part",
    )
    s.problem = ProblemDefinition()
    s.problem.materials["steel"] = Material("steel", properties={"E": 2e11})
    s.view_presets["front"] = {"camera": [0, 0, 1]}
    s.fork_branch("alt")
    s.problem.materials["alu"] = Material("alu", properties={"E": 7e10})
    s.problem.sections.append(SectionAssignment(1, "Skin", "alu"))
    s.view_presets["top"] = {"camera": [0, 1, 0]}
    s.commit_checkpoint()
    s.switch_branch("main")
    assert "top" not in s.view_presets and "alu" not in s.problem.materials
    assert s.copy_view_from_branch("alt", "top", preview=True) == dict(overwrites=False)
    assert "top" not in s.view_presets
    s.copy_view_from_branch("alt", "top")
    assert s.view_presets["top"] == {"camera": [0, 1, 0]}
    s.view_presets["top"]["camera"][0] = 9  # an independent copy
    assert s.copy_view_from_branch("alt", "top", preview=True) == dict(overwrites=True)
    assert s._branch_setup("alt")["views"]["top"] == {"camera": [0, 1, 0]}
    info = s.copy_material_from_branch("alt", "alu", preview=True)
    assert info == dict(overwrites=False, used_by=["Skin"], unused_here=True)
    assert "alu" not in s.problem.materials
    s.copy_material_from_branch("alt", "alu")
    assert s.problem.materials["alu"].properties["E"] == 7e10 and s.problem.stale
    with pytest.raises(KeyError):
        s.copy_material_from_branch("alt", "nope")
    with pytest.raises(KeyError):
        s.copy_view_from_branch("zzz", "top")
    with pytest.raises(KeyError):
        s.copy_view_from_branch("alt", "nope")
    s.problem = None
    with pytest.raises(ValueError):
        s.copy_material_from_branch("alt", "alu")


def test_recovery_dock_copies_a_view_and_a_material():
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.problem import (
        Material,
        ProblemDefinition,
        SectionAssignment,
    )
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.project_recovery_dock import ProjectRecoveryDock
    from PySide6.QtWidgets import QApplication, QMainWindow

    import meshioplusplus as mio

    QApplication.instance() or QApplication([])

    class Host(QMainWindow):
        session = Session()

        def _refresh_panel(self):
            pass

    host = Host()
    s = host.session
    s.add(
        mio.Mesh(
            np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        ),
        "p",
    )
    s.problem = ProblemDefinition()
    dock = ProjectRecoveryDock(host)
    dock.branch_name.setText("alt")
    dock.fork()
    s.view_presets["top"] = {"camera": [0, 1, 0]}
    s.problem.materials["alu"] = Material("alu", properties={"E": 7e10})
    s.problem.sections.append(SectionAssignment(1, "Skin", "alu"))
    s.commit_checkpoint()
    dock.branch_name.setText("main")
    dock.switch()
    dock.branch_name.setText("alt")
    dock.field_name.setText("top")
    assert dock.copy_setup("view") == dict(overwrites=False)
    assert "top" in s.view_presets
    dock.field_name.setText("alu")
    assert dock.copy_setup("material")["used_by"] == ["Skin"]
    assert "Skin are not copied" in dock.report.toPlainText()
    dock.copy_assignments.setChecked(True)
    assert dock.copy_setup("material")["skipped"] == ["Skin"]
    assert "no such region here: Skin" in dock.report.toPlainText()
    dock.copy_assignments.setChecked(False)
    dock.field_name.setText("nope")
    assert (
        dock.copy_setup("material") is None
        and "Cannot copy" in dock.report.toPlainText()
    )


def test_branches_survive_a_save_and_open_with_their_setups(tmp_path):
    import copy
    import json

    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui.problem import Material, ProblemDefinition
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    s = Session()
    assert s.branches_to_dict() is None  # nothing branched yet
    s.problem = ProblemDefinition()
    s.add(
        mio.Mesh(
            np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        ),
        "part",
    )
    s.fork_branch("alt")
    m = copy.deepcopy(s.documents["part"].mesh)
    m.points = m.points * 2
    s._replace(s.documents["part"], m, label="edit")
    s.problem.materials["alu"] = Material("alu", properties={"E": 7e10})
    s.view_presets["top"] = {"camera": [0, 1, 0]}
    s.commit_checkpoint()
    data = s.branches_to_dict()
    json.dumps(data)  # plain data only
    assert set(data["heads"]) == {"main", "alt"} and data["current"] == "alt"
    # the same session, rebuilt from the data, reports the same branches
    before = s.branch_report()
    s.restore_branches(json.loads(json.dumps(data)))
    assert s.branch_report() == before
    # the current branch's documents still match, so it can be switched back to
    assert s.switch_branch("alt")["missing"] == []
    assert "alu" in s.problem.materials and "top" in s.view_presets
    # the other branch's mesh is not stored in the project: it reports missing
    assert s.switch_branch("main")["missing"] == ["part"]
    assert "alu" not in s.problem.materials  # but its setup is restored
    # through the manifest of a project with no documents
    t = Session()
    t.problem = ProblemDefinition()
    t.fork_branch("b")
    t.commit_checkpoint()
    man = pj.save_project(t, tmp_path / "p", _record=False)
    assert set(man["branches"]["heads"]) == {"main", "b"}
    u = Session()
    pj.load_project(u, tmp_path / "p")
    assert [r[0] for r in u.branch_report()] == ["main", "b"]
    plain = Session()
    pj.save_project(plain, tmp_path / "q", _record=False)
    v = Session()
    pj.load_project(v, tmp_path / "q")
    assert getattr(v, "_revisions", None) is None


def test_other_branches_meshes_are_stored_with_the_project(tmp_path):
    import copy

    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    s = Session()
    s.add(
        mio.Mesh(
            np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        ),
        "part",
    )
    s.fork_branch("alt")
    m = copy.deepcopy(s.documents["part"].mesh)
    m.points = m.points * 2
    s._replace(s.documents["part"], m, label="edit")
    s.commit_checkpoint()
    root = tmp_path / "study"
    manifest = pj.save_project(s, root)
    assets = manifest["branch_assets"]
    assert len(assets) == 1  # the main branch's mesh; the open one is an asset already
    assert all((root / e["rel_path"]).is_file() for e in assets.values())
    t = Session()
    pj.load_project(t, root)
    out = t.switch_branch("main")
    assert out["missing"] == []
    assert np.allclose(t.documents["part"].mesh.points[1], [1, 0, 0])
    # a damaged asset is left out and reports missing instead of loading
    (root / next(iter(assets.values()))["rel_path"]).write_bytes(b"junk")
    u = Session()
    pj.load_project(u, root)
    assert u.switch_branch("main")["missing"] == ["part"]


def test_an_interrupted_save_with_branch_assets_keeps_the_last_save_openable(
    tmp_path, monkeypatch
):
    import copy
    import os

    from meshioplusplus_gui import project as pj
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    root = tmp_path / "proj"
    s = Session()
    s.add(
        mio.Mesh(
            np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0.0]]),
            [("triangle", np.array([[0, 1, 2]]))],
        ),
        "part",
    )
    s.fork_branch("alt")
    m = copy.deepcopy(s.documents["part"].mesh)
    m.points = m.points * 2
    s._replace(s.documents["part"], m, label="edit")
    s.commit_checkpoint()
    pj.save_project(s, root, title="good", _record=False)
    manifest = root / "project.mioproj.json"
    good = manifest.read_text()
    # a third version is made, then the save is cut at the final rename
    m3 = copy.deepcopy(s.documents["part"].mesh)
    m3.points = m3.points + 1
    s._replace(s.documents["part"], m3, label="more")
    s.commit_checkpoint()
    real_replace = os.replace

    def cut(src, dst, *a, **k):
        if str(dst).endswith(".mioproj.json"):
            raise OSError("power lost")
        return real_replace(src, dst, *a, **k)

    monkeypatch.setattr(pj.os, "replace", cut)
    with pytest.raises(OSError, match="power lost"):
        pj.save_project(s, root, title="half written", _record=False)
    monkeypatch.undo()
    assert manifest.read_text() == good
    t = Session()
    pj.load_project(t, root)
    assert t.switch_branch("main")["missing"] == []  # its asset is still intact
    assert np.allclose(t.documents["part"].mesh.points[1], [1, 0, 0])


def test_copying_a_material_can_bring_its_assignments_to_matching_regions():
    from meshioplusplus_gui.problem import (
        Material,
        ProblemDefinition,
        SectionAssignment,
    )
    from meshioplusplus_gui.session import Session

    import meshioplusplus as mio

    s = Session()
    mesh = mio.Mesh(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]]),
        [("triangle", np.array([[0, 1, 2], [1, 3, 2]]))],
    )
    mesh.cell_sets = {"Skin": [np.array([0])], "Web": [np.array([1])]}
    s.add(mesh, "part")
    s.problem = ProblemDefinition()
    s.problem.materials["steel"] = Material("steel", properties={"E": 2e11})
    s.problem.sections.append(SectionAssignment(1, "Web", "steel"))
    s.fork_branch("alt")
    s.problem.materials["alu"] = Material("alu", properties={"E": 7e10})
    for i, region in enumerate(["Skin", "Web", "Ghost"], start=2):
        s.problem.sections.append(SectionAssignment(i, region, "alu", priority=3))
    s.commit_checkpoint()
    s.switch_branch("main")
    n = len(s.problem.sections)
    info = s.copy_material_from_branch("alt", "alu", preview=True, assignments=True)
    assert info["assigned"] == ["Skin"] and info["kept"] == ["Web"]
    assert info["skipped"] == ["Ghost"] and len(s.problem.sections) == n
    s.copy_material_from_branch("alt", "alu", assignments=True)
    new = s.problem.sections[-1]
    assert (new.region, new.material, new.priority) == ("Skin", "alu", 3)
    assert new.property_id == 2 and len(s.problem.sections) == n + 1
    plain = s.copy_material_from_branch("alt", "alu", preview=True)
    assert "assigned" not in plain  # the default keeps the earlier behaviour
