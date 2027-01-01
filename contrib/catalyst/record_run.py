# MIT License -- part of meshio++ (https://github.com/loumalouomega/meshioplusplus).
"""Record a run of ParaView Catalyst 2 and ``blueprint_series.py`` on the same Blueprints.

Run it with the ``pvpython`` of a ParaView build that has Catalyst (the Kitware 6.0.1
binary was used), with that build's ``lib/python3.x/site-packages`` on ``PYTHONPATH`` and
``meshioplusplus`` importable::

    PYTHONPATH=<paraview>/lib/python3.12/site-packages:<meshioplusplus> \\
        pvpython contrib/catalyst/record_run.py OUTPUT_DIR

A stand-in simulation builds one Mesh Blueprint per step (a triangle mesh with a point
field and a vector, a cell field) as the Catalyst API gives it, and calls
``catalyst.execute`` with it: the ParaView implementation (``libcatalyst-paraview``) runs
a pipeline script that writes what ParaView holds after the Blueprint conversion
(``paraview_<step>.npz``). The same node goes to ``catalyst_execute`` of
``blueprint_series.py``, which writes ``series_{step}.vtu`` through
``meshioplusplus.from_conduit``. The two are then compared: points, connectivity, cell
types and every array must agree, step by step. Exit status 0 when they do.
"""

import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = 3

PV_SCRIPT = """
import os

import numpy as np
from paraview import catalyst, servermanager
from paraview.simple import *
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkDataArray

options = catalyst.Options()
OUT = {out!r}
grid = PVTrivialProducer(registrationName="grid")


def plain(array):
    # Catalyst's x, y and z arrays stay three buffers, which vtk_to_numpy cannot view
    copy = vtkDataArray.CreateDataArray(array.GetDataType())
    copy.DeepCopy(array)
    return np.array(vtk_to_numpy(copy))


def catalyst_execute(info):
    data = servermanager.Fetch(MergeBlocks(Input=grid))
    arrays = {{
        "points": plain(data.GetPoints().GetData()),
        "connectivity": plain(data.GetCells().GetConnectivityArray()),
        "types": plain(data.GetCellTypes()),
        "time": np.array([info.time]),
    }}
    for kind, d in (("point", data.GetPointData()), ("cell", data.GetCellData())):
        for i in range(d.GetNumberOfArrays()):
            a = d.GetArray(i)
            arrays[kind + "/" + a.GetName()] = plain(a)
    np.savez(os.path.join(OUT, "paraview_%06d.npz" % info.timestep), **arrays)
"""


def blueprint(conduit, step):
    """The node a simulation passes ``catalyst_execute`` at ``step``."""
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0]], dtype=np.float64
    ) * (1.0 + 0.1 * step)
    node = conduit.Node()
    node["catalyst/state/timestep"] = step
    node["catalyst/state/time"] = 0.1 * step
    node["catalyst/channels/grid/type"] = "mesh"
    data = node["catalyst/channels/grid/data"]
    data["coordsets/coords/type"] = "explicit"
    for axis, name in enumerate("xyz"):
        data["coordsets/coords/values/" + name] = pts[:, axis].copy()
    data["topologies/mesh/type"] = "unstructured"
    data["topologies/mesh/coordset"] = "coords"
    data["topologies/mesh/elements/shape"] = "tri"
    data["topologies/mesh/elements/connectivity"] = np.array(
        [0, 1, 2, 0, 2, 3, 1, 4, 2], dtype=np.int64
    )
    data["fields/u/association"] = "vertex"
    data["fields/u/topology"] = "mesh"
    data["fields/u/values"] = np.arange(5, dtype=np.float64) + step
    data["fields/v/association"] = "vertex"
    data["fields/v/topology"] = "mesh"
    for axis, name in enumerate("xyz"):
        data["fields/v/values/" + name] = pts[:, axis] * (axis + 1.0)
    data["fields/c/association"] = "element"
    data["fields/c/topology"] = "mesh"
    data["fields/c/values"] = np.array([1.0, 2.0, 3.0]) * (step + 1)
    return node


def main(out):
    import catalyst
    import catalyst_conduit as conduit

    # the Conduit the host ships is `catalyst_conduit`; meshio++ asks for `conduit`
    sys.modules.setdefault("conduit", conduit)
    sys.modules.setdefault("conduit.blueprint", conduit.blueprint)
    sys.path.insert(0, HERE)
    import blueprint_series as mio_catalyst

    import meshioplusplus

    os.makedirs(out, exist_ok=True)
    script = os.path.join(out, "pv_script.py")
    with open(script, "w") as handle:
        handle.write(PV_SCRIPT.format(out=os.path.abspath(out)))
    here = os.path.dirname(os.path.abspath(sys.executable))
    implementations = os.environ.get(
        "CATALYST_IMPL", os.path.join(os.path.dirname(here), "lib", "catalyst")
    )
    init = conduit.Node()
    init["catalyst/scripts/script/filename"] = script
    init["catalyst_load/implementation"] = "paraview"
    init["catalyst_load/search_paths/paraview"] = implementations
    init["catalyst/meshioplusplus/output"] = os.path.join(out, "series_{step}.vtu")
    catalyst.initialize(init)
    mio_catalyst.catalyst_initialize(init)
    for step in range(STEPS):
        node = blueprint(conduit, step)
        catalyst.execute(node)
        mio_catalyst.catalyst_execute(node)
    catalyst.finalize(conduit.Node())
    mio_catalyst.catalyst_finalize(conduit.Node())

    for step in range(STEPS):
        pv = np.load(os.path.join(out, "paraview_%06d.npz" % step))
        mio = meshioplusplus.read(os.path.join(out, "series_%06d.vtu" % step))
        cells = np.concatenate([c.data.ravel() for c in mio.cells])
        assert np.allclose(mio.points, pv["points"]), "points differ at step %d" % step
        assert np.array_equal(cells, pv["connectivity"]), (
            "cells differ at step %d" % step
        )
        assert [c.type for c in mio.cells] == ["triangle"] and set(pv["types"]) == {5}
        for name in ("u", "v"):
            assert np.allclose(mio.point_data[name], pv["point/" + name]), name
        assert np.allclose(mio.cell_data["c"][0], pv["cell/c"]), "cell data differs"
        assert np.isclose(float(mio.field_data["meshio:time"][0]), pv["time"][0])
        print(
            "step",
            step,
            "agrees: %d points, %d cells" % (len(mio.points), len(cells) // 3),
        )
    return 0


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp()
    sys.exit(main(target))
