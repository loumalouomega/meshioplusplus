"""Package-manager manifests of the desktop GUI (roadmap 20.46.2)."""

import hashlib
import importlib.util
from pathlib import Path

TOOL = Path(__file__).parents[2] / "tools" / "gen_gui_manifests.py"


def _tool():
    spec = importlib.util.spec_from_file_location("gen_gui_manifests", TOOL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_manifests_name_the_assets_and_hashes(tmp_path):
    exe = tmp_path / "meshioplusplus-gui-1.2.3-windows-x86_64.exe"
    exe.write_bytes(b"MZ")
    assert (
        _tool().main(
            ["--version", "1.2.3", "--assets", str(tmp_path), "--out", str(tmp_path)]
        )
        == 0
    )
    text = (tmp_path / "loumalouomega.meshioplusplus-gui.yaml").read_text()
    assert hashlib.sha256(b"MZ").hexdigest().upper() in text and exe.name in text
    assert not (tmp_path / "meshioplusplus-gui.rb").exists()
    (tmp_path / "meshioplusplus-gui-1.2.3-macos-arm64.dmg").write_bytes(b"d")
    _tool().main(
        ["--version", "1.2.3", "--assets", str(tmp_path), "--out", str(tmp_path)]
    )
    assert 'version "1.2.3"' in (tmp_path / "meshioplusplus-gui.rb").read_text()
