"""Tests for upstream meshio bridge payload helpers (roadmap 4.24.2)."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np

import meshioplusplus as mio
from meshioplusplus._interop import (
    _from_meshio_payload,
    _to_meshio_payload,
    from_meshio,
)


def test_meshio_bridge_round_trip_payload():
    pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    cells = [("triangle", np.array([[0, 1, 2]], dtype=np.int64))]
    m = mio.Mesh(
        pts,
        cells,
        point_data={"T": np.array([10.0, 20.0, 30.0])},
        cell_data={"mat": [np.array([7], dtype=np.int64)]},
        point_sets={"corner": np.array([0], dtype=np.int64)},
        cell_sets={"tri": [np.array([0], dtype=np.int64)]},
        field_data={"tag": np.array([1, 2])},
    )

    payload = _to_meshio_payload(m, copy=True)
    assert np.allclose(payload["points"], pts)
    assert payload["cells"][0][0] == "triangle"
    assert np.array_equal(payload["point_data"]["T"], [10.0, 20.0, 30.0])
    assert np.array_equal(payload["cell_data"]["mat"][0], [7])

    # Mutating copied payload must not mutate source mesh.
    payload["points"][0, 0] = 999.0
    assert m.points[0, 0] == 0.0

    # Round-trip back from a duck-typed upstream meshio.Mesh object.
    fake = SimpleNamespace(
        points=pts,
        cells=[SimpleNamespace(type="triangle", data=cells[0][1])],
        point_data=payload["point_data"],
        cell_data=payload["cell_data"],
        point_sets=payload["point_sets"],
        cell_sets=payload["cell_sets"],
        field_data=payload["field_data"],
    )
    back = from_meshio(fake, copy=True)
    assert np.allclose(back.points, pts)
    assert back.cells[0].type == "triangle"
    assert np.array_equal(back.cell_data["mat"][0], [7])
    assert np.array_equal(back.point_sets["corner"], [0])
    assert np.array_equal(back.field_data["tag"], [1, 2])
    assert np.array_equal(_from_meshio_payload(fake).points, pts)
