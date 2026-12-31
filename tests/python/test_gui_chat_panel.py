"""The assistant's panel: what it shows, asks, runs, keeps and lets go. The
engine below it is tested in ``test_gui_chat.py``."""

import json
import threading
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("meshioplusplus_gui", reason="needs meshioplusplus-gui")
pytest.importorskip("pytestqt", reason="needs pytest-qt")
pytest.importorskip("openai", reason="needs openai")

from meshioplusplus_gui.chat import keys  # noqa: E402
from meshioplusplus_gui.chat.mcp_servers import Server, ServerManager  # noqa: E402
from meshioplusplus_gui.chat.store import ChatStore  # noqa: E402

import meshioplusplus as mio  # noqa: E402

from . import helpers_chat as fake  # noqa: E402

SMOOTH = json.dumps({"line": "session.apply('smooth', iterations=2)"})
VIEW = json.dumps({"line": "session.set_view('bar', visible=True)"})


@pytest.fixture(autouse=True)
def _no_keychain(monkeypatch):
    monkeypatch.setattr(keys, "keychain", lambda: None)
    monkeypatch.setattr(keys, "_memory", {})
    for name in ("OPENAI_API_KEY", "ANTHROPIC_API_KEY", "ANTHROPIC_AUTH_TOKEN"):
        monkeypatch.delenv(name, raising=False)


@pytest.fixture
def make(qtbot, tmp_path):
    """``make(server, **kwargs)``: a dock on a small mesh."""
    from meshioplusplus_gui.session import Session
    from meshioplusplus_gui.ui.assistant_dock import AssistantDock

    docks = []

    def build(server=None, **kwargs):
        session = Session()
        mesh = mio.box(dims=(2, 2, 2), size=(1.0, 1.0, 1.0), cell_type="tetra")
        session.add(mesh, "bar")
        dock = AssistantDock(
            session,
            store=ChatStore(tmp_path / "chats"),
            servers=ServerManager(tmp_path / "servers.json"),
            folder=tmp_path / "assistant",
            **kwargs,
        )
        qtbot.addWidget(dock)
        docks.append(dock)
        if server is not None:
            dock.apply_settings(
                {
                    "url": server.url + "/v1",
                    "models": ["local"],
                    "choice": "openai:local",
                }
            )
        return dock

    yield build
    for dock in docks:
        dock.shutdown()


def _say(dock, text):
    dock.input.setPlainText(text)
    dock.send()


def _waiting(dock):
    return [c for c in dock._cards.values() if c.state == "waiting"]


def _asked(qtbot, dock):
    qtbot.waitUntil(lambda: bool(_waiting(dock)), timeout=10000)
    return _waiting(dock)[0]


def _ended(qtbot, dock):
    qtbot.waitUntil(lambda: not dock.running, timeout=10000)


def _shown(dock, kind):
    return [w for w in dock.transcript.widgets() if type(w).__name__ == kind]


def test_an_answer_streams_and_the_chat_is_saved_and_reopened(qtbot, make):
    with fake.FakeModels([fake.openai("**Hello** from <b>here</b>")]) as server:
        dock = make(server)
        _say(dock, "hi there")
        assert dock.running and not dock.stop_btn.isHidden()
        assert dock.input.toPlainText() == ""
        _ended(qtbot, dock)
        body = server.seen[0]["body"]
    assert "bar" in json.dumps(body["messages"])  # the session's summary
    assert dock.stop_btn.isHidden() and not dock.send_btn.isHidden()
    (answer,) = _shown(dock, "Answer")
    # Markdown is drawn, HTML is not.
    assert answer.toPlainText() == "Hello from <b>here</b>"
    assert _shown(dock, "UserBubble")[0].label.text() == "hi there"
    assert "this machine" in _shown(dock, "Note")[-1].text()
    assert dock.usage.text().endswith("tokens")

    first = dock.chat.id
    dock.new_chat()
    assert dock.chat.id != first and not _shown(dock, "Answer")
    dock.history_btn.click()
    assert dock.pages.currentWidget() is dock.history
    dock.history.list.setCurrentRow(0)
    dock.history.open_btn.click()
    assert dock.chat.id == first and dock.pages.currentIndex() == 0
    assert _shown(dock, "Answer")[0].text() == "**Hello** from <b>here</b>"


def test_nothing_changes_before_it_is_allowed(qtbot, make):
    answers = [
        fake.openai(calls=[("session_command", SMOOTH)]),
        fake.openai("I will not, then."),
        fake.openai(calls=[("session_command", SMOOTH)]),
        fake.openai(calls=[("session_command", SMOOTH)]),
        fake.openai(calls=[("session_command", VIEW)]),
        fake.openai("Done."),
    ]
    with fake.FakeModels(answers) as server:
        dock = make(server)
        _say(dock, "smooth it")
        card = _asked(qtbot, dock)
        assert dock.session.log == []
        assert "session.apply('smooth', iterations=2)" == card.arguments.text()
        card.deny.click()
        _ended(qtbot, dock)
        assert dock.session.log == [] and card.state == "failed"
        assert card.result.text() == "You denied this call."

        _say(dock, "do smooth it")
        _asked(qtbot, dock).always.click()
        # apply is not asked about again; set_view, another method, is.
        view = _asked(qtbot, dock)
        assert dock.session.log == ["session.apply('smooth', iterations=2)"] * 2
        assert "set_view" in view.arguments.text()
        view.allow.click()
        _ended(qtbot, dock)
    assert len(dock.session.log) == 3
    assert view.state == "ok" and "27 points" in view.result.text()


def test_commands_run_through_the_window_and_its_errors_come_back(qtbot, make):
    ran = []

    def run(line, background=False, done=None):
        ran.append((line, background))
        done(ValueError("no such cells"))

    answers = [fake.openai(calls=[("session_command", SMOOTH)]), fake.openai("Oh.")]
    with fake.FakeModels(answers) as server:
        dock = make(server, run=run)
        _say(dock, "smooth it")
        _asked(qtbot, dock).allow.click()
        _ended(qtbot, dock)
        sent = json.dumps(server.seen[1]["body"]["messages"])
    assert ran == [("session.apply('smooth', iterations=2)", True)]
    assert "no such cells" in sent
    assert dock.session.log == []


def test_a_picture_is_sent_only_when_allowed(qtbot, make):
    from PySide6.QtCore import QBuffer, QIODevice
    from PySide6.QtGui import QImage

    image = QImage(40, 30, QImage.Format_RGB32)
    image.fill(0x336699)
    buffer = QBuffer()
    buffer.open(QIODevice.WriteOnly)
    image.save(buffer, "PNG")
    taken = []

    def picture():
        taken.append(1)
        return bytes(buffer.data())

    call = fake.openai(calls=[("viewport_picture", "{}")])
    with fake.FakeModels([call, fake.openai("A box.")]) as server:
        dock = make(server, picture=picture)
        _say(dock, "look")
        card = _asked(qtbot, dock)
        assert not taken and "picture" in card.prompt.text()
        card.allow.click()
        _ended(qtbot, dock)
        assert "data:image/png;base64" in json.dumps(server.seen[1]["body"])
    assert taken == [1]


def test_stop_ends_the_answer_and_an_open_question(qtbot, make):
    held = threading.Event()
    call = fake.openai(calls=[("session_command", SMOOTH)])
    with fake.FakeModels([held, call]) as server:
        dock = make(server)
        _say(dock, "one")
        qtbot.waitUntil(lambda: bool(_shown(dock, "Answer")), timeout=10000)
        dock.stop_btn.click()
        _ended(qtbot, dock)
        assert _shown(dock, "Answer")[0].text().startswith("Half")
        _say(dock, "two")
        card = _asked(qtbot, dock)
        dock.stop_btn.click()
        _ended(qtbot, dock)
        held.set()
    assert card.state == "failed" and dock.session.log == []
    card.allow.click()  # too late: nothing listens
    assert dock.session.log == []


def test_a_command_stopped_on_its_way_does_not_run(make):
    from meshioplusplus_gui.chat.providers import Cancel
    from meshioplusplus_gui.ui.assistant_dock import _Request

    dock = make()
    tool = SimpleNamespace(prepare=None, name="session_command")
    request = _Request("run", {"args": json.loads(SMOOTH)}, tool, Cancel())
    request.cancel.set()
    dock._on_request(request)
    assert request.value is None and dock.session.log == []


def test_an_unreachable_model_is_an_error_note(qtbot, make):
    with fake.FakeModels([fake.error(401, "bad key")]) as server:
        dock = make(server)
        _say(dock, "hello")
        _ended(qtbot, dock)
    notes = [n for n in _shown(dock, "Note") if n.objectName() == "chatError"]
    assert len(notes) == 1 and "did not accept the API key" in notes[0].text()


def test_offline_rules_need_no_model(qtbot, make):
    dock = make()
    assert dock.choice == "rules"  # not signed in
    _say(dock, "smooth the mesh")
    _asked(qtbot, dock).allow.click()
    _ended(qtbot, dock)
    assert len(dock.session.log) == 1
    assert _shown(dock, "Answer")[-1].text().startswith("Ran 1 of 1")


def test_without_the_packages_only_the_rules_are_offered(make, monkeypatch):
    from meshioplusplus_gui.ui import assistant_dock

    monkeypatch.setattr(assistant_dock, "installed", lambda name: False)
    dock = make(choice="claude:claude-opus-5-5")
    assert dock.choice == "rules"
    item = dock.model_box.model().item(0)
    assert not item.isEnabled() and "pip install" in item.toolTip()


def test_files_are_attached_checked_and_scaled(make, tmp_path):
    from PySide6.QtGui import QImage

    dock = make(choice="claude:claude-opus-5-5")
    image = QImage(4000, 1000, QImage.Format_RGB32)
    image.fill(0)
    image.save(str(tmp_path / "wide.png"))
    (tmp_path / "notes.txt").write_text("hello")
    dock.attach_files([tmp_path / "wide.png", tmp_path / "notes.txt"])
    assert [p["name"] for p in dock.pending] == ["wide.png"]
    assert not dock.hint.isHidden()
    import base64

    small = QImage.fromData(base64.b64decode(dock.pending[0]["data"]))
    assert small.width() == 1568
    for _ in range(5):
        dock.attach_image(QImage(10, 10, QImage.Format_RGB32))
    assert len(dock.pending) == 4  # the limit of a message
    dock.choose("rules")
    dock.send()
    assert not dock.running and "attachments" in dock.hint.text()


def test_templates_are_offered_and_expanded(qtbot, make, tmp_path):
    folder = tmp_path / "assistant" / "prompts"
    folder.mkdir(parents=True)
    (folder / "review.md").write_text("Review the mesh thoroughly. $ARGUMENTS")
    with fake.FakeModels([fake.openai("ok")]) as server:
        dock = make(server)
        dock.input.setPlainText("/re")
        assert dock.templates.item(0).text() == "/review"
        dock._take_template()
        assert dock.input.toPlainText() == "/review "
        dock.send()
        _ended(qtbot, dock)
        sent = json.dumps(server.seen[0]["body"]["messages"])
    assert "Review the mesh thoroughly." in sent


def test_settings_survive_and_malformed_ones_do_not_hurt(make):
    dock = make()
    dock.apply_settings(
        {"url": "http://localhost:1/v1", "models": ["a", "b"], "choice": "openai:b"}
    )
    kept = dock.settings()
    other = make()
    other.apply_settings(json.loads(json.dumps(kept)))
    assert other.choice == "openai:b"
    for bad in (None, 3, [], {"choice": 5, "models": "x", "url": None}):
        other.apply_settings(bad)
    assert other.choice == "openai:b"


def test_preferences_save_the_endpoint_and_not_the_key(qtbot):
    from meshioplusplus_gui.ui.assistant_dock import openai_key
    from meshioplusplus_gui.ui.main_window import MainWindow
    from meshioplusplus_gui.ui.preferences import Preferences

    window = MainWindow()
    qtbot.addWidget(window)
    dialog = Preferences(window, "Assistant")
    dialog.endpoint.setText("http://localhost:11434/v1/")
    dialog.models.setText("llama, qwen")
    dialog.key.setText("very-secret")
    dialog.apply(window)
    dock = window.assistant_dock
    assert dock.choice == "openai:llama"
    assert openai_key("http://localhost:11434/v1") == "very-secret"
    assert openai_key("http://localhost:9999/v1") is None
    assert "very-secret" not in json.dumps(dock.settings())
    again = Preferences(window, "Assistant")
    assert again.endpoint.text() == "http://localhost:11434/v1"
    assert again.key.text() == ""  # saved, never shown


def test_a_command_from_the_chat_is_undoable_in_the_window(qtbot, tmp_path):
    from meshioplusplus_gui.ui.main_window import MainWindow

    window = MainWindow()
    qtbot.addWidget(window)
    mesh = mio.box(dims=(2, 2, 2), size=(1.0, 1.0, 1.0), cell_type="tetra")
    mesh.points[13] += 0.1
    window.session.add(mesh, "bar")
    before = np.array(window.session.document("bar").mesh.points)
    replies = []
    request = SimpleNamespace(
        tool=SimpleNamespace(prepare=None, name="session_command"),
        call={"args": json.loads(SMOOTH)},
        reply=replies.append,
    )
    window.assistant_dock._execute(request)
    qtbot.waitUntil(lambda: bool(replies), timeout=10000)
    assert replies[0]["ok"] and "27 points" in replies[0]["text"]
    assert not np.array_equal(before, window.session.document("bar").mesh.points)
    window.session.undo()
    assert np.array_equal(before, window.session.document("bar").mesh.points)

    # A failing line comes back as its error, with no dialog in the way.
    replies.clear()
    request.call = {"args": {"line": "session.apply('smooth', nonsense=1)"}}
    window.assistant_dock._execute(request)
    qtbot.waitUntil(lambda: bool(replies), timeout=10000)
    assert isinstance(replies[0], Exception)


def test_servers_are_listed_and_the_dialog_checks_them(qtbot, make):
    from meshioplusplus_gui.ui.chat_pages import ServerDialog

    dock = make()
    dock.servers.servers["off"] = Server("off", command="tool", enabled=False)
    dock.extensions_btn.click()
    dock.extensions.show_servers()
    assert dock.extensions.cards.count() == 1
    assert dock.dots.isHidden()

    dialog = ServerDialog()
    qtbot.addWidget(dialog)
    dialog.accept()
    assert dialog.result() == 0 and not dialog.problem.isHidden()
    dialog.name.setText("mine")
    dialog.command.setText("uvx")
    dialog.arguments.setPlainText("a server\n--flag")
    dialog.env.setPlainText("TOKEN=a=b")
    server, env, token = dialog.value()
    assert server.args == ["a server", "--flag"]
    assert env == {"TOKEN": "a=b"} and token is None
    dialog.env.setPlainText("TOKEN")
    with pytest.raises(ValueError, match="NAME=value"):
        dialog.value()


def test_history_renames_and_deletes(make, monkeypatch):
    from PySide6.QtWidgets import QInputDialog, QMessageBox

    dock = make()
    dock.chat.add_user("a question", "", [])
    dock.history_btn.click()
    assert dock.history.list.count() == 1
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **k: ("Better", True))
    dock.history.rename_btn.click()
    assert dock.chat.title == "Better" and dock.store.list()[0]["title"] == "Better"
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.Yes)
    dock.history.delete_btn.click()
    assert dock.store.list() == [] and dock.chat.entries == []


def test_links_and_pictures_never_load_by_themselves(qtbot, monkeypatch):
    from meshioplusplus_gui.ui.chat_widgets import Answer
    from PySide6.QtCore import QUrl
    from PySide6.QtGui import QDesktopServices

    opened = []
    monkeypatch.setattr(QDesktopServices, "openUrl", opened.append)
    answer = Answer("![x](file:///etc/passwd) [a](https://example.com)")
    qtbot.addWidget(answer)
    assert answer.loadResource(2, QUrl("file:///etc/passwd")) is None
    answer.anchorClicked.emit(QUrl("file:///etc/passwd"))
    assert opened == []
    answer.anchorClicked.emit(QUrl("https://example.com"))
    assert len(opened) == 1


def test_closing_ends_a_running_answer(qtbot, make):
    held = threading.Event()
    with fake.FakeModels([held]) as server:
        dock = make(server)
        _say(dock, "one")
        thread = dock._thread
        dock.shutdown()
        held.set()
        assert not thread.is_alive()


# -- Meshy ----------------------------------------------------------------------------
def test_every_mood_is_a_valid_picture_of_its_own(qtbot):
    from meshioplusplus_gui.meshy import MOODS, draw
    from PySide6.QtSvg import QSvgRenderer

    still = {mood: draw(mood) for mood in MOODS}
    assert len(set(still.values())) == len(MOODS)
    for mood in MOODS:
        for t in (None, 0.0, 0.3, 4.5, 6.7, 1000.0):
            assert QSvgRenderer(draw(mood, t).encode()).isValid(), (mood, t)


def test_meshy_moves_only_when_seen_and_wanted(qtbot):
    from meshioplusplus_gui.ui.chat_widgets import Meshy

    meshy = Meshy()
    qtbot.addWidget(meshy)
    meshy.set_mood("writing")
    assert not meshy.moving()
    meshy.show()
    assert meshy.moving()
    meshy.set_reduce_motion(True)
    assert not meshy.moving()
    meshy.set_mood("asking")
    assert not meshy.moving() and meshy.mood == "asking"
    meshy.set_reduce_motion(False)
    assert meshy.moving()
    meshy.hide()
    assert not meshy.moving()
    meshy._rest.setInterval(10)
    meshy.set_mood("done")
    qtbot.waitUntil(lambda: meshy.mood == "idle", timeout=2000)


def test_meshy_follows_the_answer(qtbot, make):
    answers = [
        fake.openai(calls=[("session_command", SMOOTH)]),
        fake.openai("Smoothed."),
        fake.error(401, "bad key"),
    ]
    with fake.FakeModels(answers) as server:
        dock = make(server)
        moods = [dock.meshy.mood]
        change = dock.meshy.set_mood

        def record(mood):
            if mood != moods[-1]:
                moods.append(mood)
            change(mood)

        dock.meshy.set_mood = record
        _say(dock, "smooth it")
        _asked(qtbot, dock).allow.click()
        _ended(qtbot, dock)
        assert moods == [
            "idle",
            "thinking",
            "asking",
            "working",
            "thinking",
            "writing",
            "done",
        ]
        _say(dock, "again")
        _ended(qtbot, dock)
        assert dock.meshy.mood == "error"
    dock.new_chat()
    assert dock.meshy.mood == "idle"


def test_meshy_can_be_turned_off(make):
    dock = make()
    assert not dock.meshy.isHidden()
    dock.apply_settings({"meshy": False})
    assert dock.meshy.isHidden() and dock.settings()["meshy"] is False
    dock.apply_settings({"meshy": "yes"})  # malformed: kept as it was
    assert dock.meshy.isHidden()
