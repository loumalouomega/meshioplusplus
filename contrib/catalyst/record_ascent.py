# MIT License -- part of meshio++ (https://github.com/loumalouomega/meshioplusplus).
"""Record an Ascent run of the Python extract in ``blueprint_series.py``.

Run it with a Python that has Ascent's Python module (``ascent``, Ascent 0.9 or later,
built with ``ENABLE_PYTHON``) and Conduit's, and ``meshioplusplus``, importable::

    python contrib/catalyst/record_ascent.py OUTPUT_DIR

A stand-in simulation publishes a Mesh Blueprint (triangles, a point and a cell field)
at three cycles and runs an ``add_extracts`` action of type ``python`` whose script
calls ``blueprint_series.ascent_extract()``; Ascent runs it afresh each cycle, so a file
per cycle lands as ``ascent_<cycle>.vtu``. The files are then read back and compared with
what was published. Exit status 0 when they agree.
"""

import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CYCLES = 3
EXTRACT = """
import sys
sys.path.insert(0, {here!r})
import blueprint_series
blueprint_series.ascent_extract()
"""


def domain(conduit, cycle):
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0]], dtype=np.float64
    ) * (1.0 + 0.1 * cycle)
    d = conduit.Node()
    d["state/cycle"] = cycle
    d["state/time"] = 0.1 * cycle
    d["coordsets/coords/type"] = "explicit"
    for axis, name in enumerate("xyz"):
        d["coordsets/coords/values/" + name] = pts[:, axis].copy()
    d["topologies/mesh/type"] = "unstructured"
    d["topologies/mesh/coordset"] = "coords"
    d["topologies/mesh/elements/shape"] = "tri"
    d["topologies/mesh/elements/connectivity"] = np.array(
        [0, 1, 2, 0, 2, 3, 1, 4, 2], dtype=np.int32
    )
    d["fields/u/association"] = "vertex"
    d["fields/u/topology"] = "mesh"
    d["fields/u/values"] = np.arange(5, dtype=np.float64) + cycle
    d["fields/c/association"] = "element"
    d["fields/c/topology"] = "mesh"
    d["fields/c/values"] = np.array([1.0, 2.0, 3.0]) * (cycle + 1)
    return d, pts


def main(out):
    import ascent
    import conduit
    import conduit.blueprint

    import meshioplusplus

    os.makedirs(out, exist_ok=True)
    script = os.path.join(out, "extract.py")
    with open(script, "w") as handle:
        handle.write(EXTRACT.format(here=HERE))
    os.environ["MIO_CATALYST_OUTPUT"] = os.path.join(out, "ascent_{step}.vtu")
    runner = ascent.Ascent()
    options = conduit.Node()
    options["runtime/type"] = "ascent"
    runner.open(options)
    published = []
    for cycle in range(CYCLES):
        d, pts = domain(conduit, cycle)
        assert conduit.blueprint.mesh.verify(d, conduit.Node())
        runner.publish(d)
        actions = conduit.Node()
        action = actions.append()
        action["action"] = "add_extracts"
        action["extracts/e1/type"] = "python"
        action["extracts/e1/params/file"] = script
        runner.execute(actions)
        published.append(pts)
    runner.close()
    for cycle in range(CYCLES):
        mesh = meshioplusplus.read(os.path.join(out, "ascent_%06d.vtu" % cycle))
        assert np.allclose(mesh.points, published[cycle]), cycle
        assert np.array_equal(mesh.cells[0].data.ravel(), [0, 1, 2, 0, 2, 3, 1, 4, 2])
        assert np.allclose(mesh.point_data["u"], np.arange(5) + cycle)
        assert np.allclose(
            mesh.cell_data["c"][0], np.array([1.0, 2.0, 3.0]) * (cycle + 1)
        )
        assert np.isclose(float(mesh.field_data["meshio:time"][0]), 0.1 * cycle)
        print("cycle", cycle, "agrees: %d points" % len(mesh.points))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp()))
