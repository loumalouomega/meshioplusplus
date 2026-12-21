"""Tests for shared GUI data-conversion helpers (roadmap 3.33)."""

from __future__ import annotations

import numpy as np
import pytest
from meshioplusplus_gui.calculator import _as_3x3_tensors, expand_voigt_tensors
from meshioplusplus_gui.import_review import apply_unit_import
from meshioplusplus_gui.quality import clone_mesh

import meshioplusplus as mio


def test_clone_mesh_and_unit_import_preserve_metadata_and_own_buffers():
    pts = np.array([[0.0, 0.0, 0.0], [1000.0, 0.0, 0.0], [0.0, 1000.0, 0.0]])
    fd = np.array([42.0])
    m = mio.Mesh(
        pts,
        [("triangle", np.array([[0, 1, 2]], dtype=np.int64))],
        point_data={"T": np.array([1.0, 2.0, 3.0])},
        cell_data={"p": [np.array([5.0])]},
        cell_sets={"part": [np.array([0])]},
        field_data={"meta": fd},
        regions=[mio.Region("top", "cell", np.array([0], dtype=np.int64))],
    )

    c = clone_mesh(m)
    c.field_data["meta"][0] = 999.0
    c.point_data["T"][0] = -1.0
    assert m.field_data["meta"][0] == 42.0
    assert m.point_data["T"][0] == 1.0
    assert "top" in [r.name for r in c.regions]

    imp = apply_unit_import(m, source_unit="mm", target_unit="m", mode="convert")
    assert np.allclose(imp.points[1], [1.0, 0.0, 0.0])
    assert imp.field_data["meshio:length_unit"][0] == "m"
    assert "top" in [r.name for r in imp.regions]
    imp.field_data["meta"][0] = -7.0
    assert m.field_data["meta"][0] == 42.0


def test_expand_voigt_tensors_shear_axes_and_plane_stress_policy():
    voigt = np.array([[10.0, 20.0, 30.0, 1.0, 2.0, 3.0]])
    expected = np.array([[[10.0, 1.0, 3.0], [1.0, 20.0, 2.0], [3.0, 2.0, 30.0]]])
    assert np.allclose(_as_3x3_tensors(voigt), expected)
    assert np.allclose(expand_voigt_tensors(voigt, allow_plane_stress=False), expected)
    assert np.allclose(expand_voigt_tensors(expected.reshape(1, 9)), expected)
    assert np.allclose(expand_voigt_tensors(expected), expected)

    ps = np.array([[5.0, 6.0, 7.0]])
    ps_mat = expand_voigt_tensors(ps, allow_plane_stress=True)
    assert ps_mat[0, 0, 1] == 7.0 and ps_mat[0, 1, 0] == 7.0
    with pytest.raises(ValueError):
        expand_voigt_tensors(ps, allow_plane_stress=False)
