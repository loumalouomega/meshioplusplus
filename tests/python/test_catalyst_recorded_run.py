"""A recorded Catalyst 2 run: ParaView's implementation and ``blueprint_series.py``
consume the same Blueprints (``contrib/catalyst/record_run.py``).

Needs ``MESHIOPLUSPLUS_PVPYTHON``: the ``pvpython`` of a ParaView build with Catalyst
(the Kitware 6.0.1 binary was used).
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

PVPYTHON = os.environ.get("MESHIOPLUSPLUS_PVPYTHON")
ROOT = Path(__file__).resolve().parents[2]

pytestmark = pytest.mark.skipif(
    not PVPYTHON, reason="MESHIOPLUSPLUS_PVPYTHON is not set"
)


def test_paraview_catalyst_and_the_route_agree(tmp_path):
    pv = Path(PVPYTHON).resolve().parent.parent
    site = sorted((pv / "lib").glob("python3*/site-packages"))[0]
    env = dict(os.environ)
    env["PYTHONPATH"] = str(site)
    env["CATALYST_IMPL"] = str(pv / "lib" / "catalyst")
    launcher = tmp_path / "launch.py"
    launcher.write_text(
        "import runpy, site, sys\n"
        f"for p in {[p for p in sys.path if p and Path(p).is_dir()]!r}:\n"
        "    site.addsitedir(p)\n"  # the test's own meshio++ (and its editable hook), after ParaView's numpy
        "sys.argv = ['record_run.py', sys.argv[1]]\n"
        f"runpy.run_path({str(ROOT / 'contrib' / 'catalyst' / 'record_run.py')!r}, "
        "run_name='__main__')\n"
    )
    done = subprocess.run(
        [PVPYTHON, str(launcher), str(tmp_path / "run")],
        env=env,
        capture_output=True,
        text=True,
        timeout=600,
    )
    assert done.returncode == 0, done.stdout + done.stderr
    assert done.stdout.count("agrees") == 3
