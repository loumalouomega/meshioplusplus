"""Host-OS (ubuntu-24.04) wheel smoke test for issue #306 (roadmap 3.34.3).

Runs outside the manylinux container against the built wheel installed with
``[all]``: writes an inline-XML XDMF, an HDF5-backed XDMF, and a native HDF5
mesh (``.hmf``), then reads each back in a fresh Python process with
``MESHIOPLUSPLUS_STRICT_CORE=1``:
  1. alone (after ``import numpy``),
  2. after ``import h5py``,
  3. after ``import vtk`` (when ``vtk`` is installed).
"""

import os
import subprocess
import sys
import tempfile

import numpy as np

import meshioplusplus as mp


def _run_read(path: str, preload: str) -> None:
    env = os.environ.copy()
    env["MESHIOPLUSPLUS_STRICT_CORE"] = "1"
    code = (
        f"{preload}; import numpy, meshioplusplus as mp; "
        f"m = mp.read({path!r}); "
        "assert m.points.shape == (3, 3) and len(m.cells) == 1, (m.points.shape, len(m.cells))"
    )
    subprocess.run([sys.executable, "-c", code], env=env, check=True)


def main() -> None:
    tmp = tempfile.mkdtemp()
    tri = mp.Mesh(
        np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
        [("triangle", np.array([[0, 1, 2]]))],
    )

    inline_xdmf = os.path.join(tmp, "inline.xdmf")
    with open(inline_xdmf, "w", encoding="utf-8") as fh:
        fh.write(
            '<Xdmf Version="3.0"><Domain><Grid Name="Grid">'
            '<Geometry GeometryType="XYZ">'
            '<DataItem DataType="Float" Dimensions="3 3" Format="XML">'
            "0 0 0 1 0 0 0 1 0</DataItem></Geometry>"
            '<Topology TopologyType="Triangle" NumberOfElements="1">'
            '<DataItem DataType="Int" Dimensions="1 3" Format="XML">'
            "0 1 2</DataItem></Topology>"
            "</Grid></Domain></Xdmf>\n"
        )

    hdf_xdmf = os.path.join(tmp, "hdf.xdmf")
    mp.write(hdf_xdmf, tri, data_format="HDF")

    hmf_path = os.path.join(tmp, "tri.hmf")
    mp.write(hmf_path, tri)

    preloads = [("alone", "pass")]
    try:
        import h5py  # noqa: F401
    except ImportError:
        pass
    else:
        preloads.append(("h5py", "import h5py"))
    try:
        import vtk  # noqa: F401
    except ImportError:
        pass
    else:
        preloads.append(("vtk", "import vtk"))

    for label, path in [
        ("inline_xdmf", inline_xdmf),
        ("hdf_xdmf", hdf_xdmf),
        ("hmf", hmf_path),
    ]:
        for pl_name, pl_code in preloads:
            _run_read(path, pl_code)
            print(f"OK: {label} ({pl_name})")

    print("ubuntu wheel smoke OK:", mp.__version__)


if __name__ == "__main__":
    main()
