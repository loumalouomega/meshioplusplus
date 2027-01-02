"""Shared ELF libstdc++ linkage guard for Linux wheels (roadmap 3.34.3, #306).

Wheel 21.3.0 accidentally linked libstdc++ statically, exporting
``STB_GNU_UNIQUE`` locale facet IDs (``_ZNSt*2idE`` / ``_ZGVNSt*2idE``) that
collided with system ``libstdc++.so.6`` loaded by NumPy and crashed when
re-reading XDMF files. Both the base wheel and every Linux add-on wheel smoke
test call these helpers.
"""

import os
import platform
import re
import shutil
import subprocess
import sys
from importlib import metadata

_FACET_RE = re.compile(r"_Z(?:GV)?NSt.*2idE$")


def check_no_static_libstdcxx(elf_path: str) -> str:
    """Verify a Linux ELF shared object dynamically links ``libstdc++.so.6``
    and does not export static libstdc++ locale facet IDs.

    Returns the ``nm -D --defined-only`` stdout so callers can inspect other
    exported symbols without running ``nm`` twice (empty string when skipped).
    """
    if not sys.platform.startswith("linux") or not shutil.which("nm"):
        return ""
    exported = subprocess.run(
        ["nm", "-D", "--defined-only", elf_path],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    leaked_facets = sorted(
        {
            line.split()[-1]
            for line in exported.splitlines()
            if line.split() and _FACET_RE.match(line.split()[-1])
        }
    )
    assert not leaked_facets, (
        f"{os.path.basename(elf_path)} exports libstdc++ locale facet IDs "
        f"(static libstdc++ leak, #306): {leaked_facets[:10]}"
    )
    if shutil.which("readelf"):
        dynamic = subprocess.run(
            ["readelf", "-d", elf_path],
            capture_output=True,
            text=True,
            check=True,
        ).stdout
        # A musllinux wheel brings its own copy (auditwheel names it
        # libstdc++-<hash>.so.6...): the tag promises no libstdc++.
        name = "libstdc++" if platform.libc_ver()[0] != "glibc" else "libstdc++.so.6"
        assert (
            f"[{name}" in dynamic
        ), f"{os.path.basename(elf_path)} must dynamically link {name} (#306)"
    return exported


def check_dist_elfs(dist_name: str) -> None:
    """Run :func:`check_no_static_libstdcxx` on every ELF ``.so`` file shipped
    by the installed distribution ``dist_name``."""
    if not sys.platform.startswith("linux") or not shutil.which("nm"):
        return
    files = metadata.files(dist_name) or []
    checked = 0
    for entry in files:
        name = entry.name
        if not (name.endswith(".so") or ".so." in name):
            continue
        path = str(entry.locate())
        if not os.path.isfile(path):
            continue
        check_no_static_libstdcxx(path)
        checked += 1
    assert checked > 0, f"no ELF shared libraries found in {dist_name}"
