"""Guard keeping doc/warnings.md and tools/warnings_baseline.txt current (roadmap 3.29.3)."""

from __future__ import annotations

import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
GEN_TOOL = ROOT / "tools" / "gen_warning_table.py"


def test_warnings_contract_is_up_to_date():
    proc = subprocess.run(
        [sys.executable, str(GEN_TOOL), "--check"],
        capture_output=True,
        text=True,
        cwd=str(ROOT),
    )
    assert proc.returncode == 0, proc.stderr
