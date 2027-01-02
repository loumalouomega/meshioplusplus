"""The bound of the ``kahip`` extra and the one CI installs must agree (roadmap 3.22).

``kahip`` wheels from 3.27 on need AVX-512 (all but 3.28) and die with an
illegal instruction on import elsewhere, which Python cannot catch.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _bounds(path):
    text = (ROOT / path).read_text(encoding="utf-8")
    return re.findall(r'^(?:kahip = \["|)kahip([<>=!~][^"\n]*)', text, re.M)


def test_kahip_bounds_agree():
    extra = _bounds("pyproject.toml")
    ci = _bounds("requirements/kahip.in")
    assert len(extra) == 1
    assert ci
    assert set(ci) == set(extra)
