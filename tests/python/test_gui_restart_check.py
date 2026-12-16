from meshioplusplus_gui import restart_check as rc


def test_restart_checks(tmp_path):
    ck = tmp_path / "step_10.chk"
    ck.write_bytes(b"data")
    parent = dict(
        label="r1", solver_version="1.0", model_checksum="abc", controls={"dt": 0.1}
    )
    same = dict(parent, controls={"dt": 0.05, "tol": 1e-6})
    ok = rc.check_restart(parent, same, [ck])
    assert ok["can_restart"] and ok["fork_label"] == "r1 (restart)"
    assert ok["changes"] == ["dt: 0.1 -> 0.05", "tol: None -> 1e-06"]
    bad = rc.check_restart(
        parent, dict(same, solver_version="2.0", model_checksum="x"), [ck]
    )
    assert len(bad["problems"]) == 2 and not bad["can_restart"]
    assert any(
        "missing" in p
        for p in rc.check_restart(parent, parent, [tmp_path / "n"])["problems"]
    )
    (tmp_path / "e.chk").write_bytes(b"")
    assert any(
        "empty" in p
        for p in rc.check_restart(parent, parent, [tmp_path / "e.chk"])["problems"]
    )
    assert "no checkpoint" in rc.check_restart(parent, parent)["problems"][0]


def test_file_checksum(tmp_path):
    f = tmp_path / "m"
    f.write_bytes(b"abc")
    assert rc.file_checksum(f).startswith("ba7816bf")


def test_restart_dock(qtbot, tmp_path):
    import json
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from meshioplusplus_gui.ui.restart_dock import RestartDock
    from PySide6.QtWidgets import QMainWindow

    win = QMainWindow()
    qtbot.addWidget(win)
    dock = RestartDock(win)
    assert dock.check() is None and "Cannot read setup" in dock.status.text()
    ck = tmp_path / "c.chk"
    ck.write_bytes(b"x")
    run = dict(label="r", solver_version="1", model_checksum="a", controls={"dt": 1})
    dock.parent.setPlainText(json.dumps(run))
    dock.current.setPlainText(json.dumps(dict(run, controls={"dt": 2})))
    dock.files.setPlainText(str(ck))
    assert dock.check()["can_restart"]
    assert "r (restart)" in dock.status.text() and "changed dt" in dock.status.text()
    dock.files.setPlainText("")
    assert not dock.check()["can_restart"]
