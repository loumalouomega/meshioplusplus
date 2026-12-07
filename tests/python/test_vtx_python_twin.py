"""Direct in-process unit tests for the pure-Python VTX twin (``_vtx.py``).

In CI builds where ``_core`` is compiled with ADIOS2, ``meshioplusplus.read``
routes ``.bp`` files through C++, masking ``_vtx.py`` from ``pytest-cov``
(roadmap 3.11.5). These tests exercise ``_vtx.py`` directly using an in-memory
stand-in for ``adios2.Stream`` / ``adios2.FileReader`` so every branch is
covered regardless of whether native ADIOS2 or the ``adios2`` wheel is present.
"""

import numpy as np
import pytest

from meshioplusplus import _ghosts
from meshioplusplus._exceptions import ReadError
from meshioplusplus.vtx import _vtx

_BASIC_XML = """\
<VTKFile type="UnstructuredGrid" version="0.2">
  <UnstructuredGrid>
    <Piece>
      <Points>
        <DataArray Name="geometry" NumberOfComponents="3">geometry</DataArray>
      </Points>
      <Cells>
        <DataArray Name="connectivity">connectivity</DataArray>
        <DataArray Name="types">types</DataArray>
      </Cells>
      <PointData>
        <DataArray Name="TIME">step</DataArray>
        <DataArray Name="u">u</DataArray>
        <DataArray Name="vtkGhostType">vtkGhostType</DataArray>
        <DataArray Name="vtkOriginalPointIds">vtkOriginalPointIds</DataArray>
        <DataArray Name="">ignored_unnamed</DataArray>
      </PointData>
      <CellData>
        <DataArray Name="rho">rho</DataArray>
      </CellData>
    </Piece>
  </UnstructuredGrid>
</VTKFile>
"""


class _FakeVar:
    def __init__(self, name, shape, data_by_step):
        self.name = name
        self._shape = list(shape)
        self._data_by_step = data_by_step
        self._step = 0
        self._block = 0

    def shape(self):
        return list(self._shape)

    def set_step_selection(self, sel):
        self._step = int(sel[0])

    def set_block_selection(self, idx):
        self._block = int(idx)


class _FakeStream:
    def __init__(self, attrs, steps_data):
        self._attrs = attrs
        self._steps_data = steps_data
        self._idx = -1

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def steps(self):
        for i in range(len(self._steps_data)):
            self._idx = i
            yield i

    def available_attributes(self):
        return dict(self._attrs)

    def read_attribute_string(self, name):
        return self._attrs[name]

    def available_variables(self):
        return {k: {} for k in self._steps_data[self._idx]}

    def read(self, name):
        return self._steps_data[self._idx][name]


class _FakeFileReader:
    def __init__(self, vars_info, vars_blocks, global_values=None):
        self._vars_info = vars_info
        self._vars_blocks = vars_blocks
        self._global_values = global_values or {}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def inquire_variable(self, name):
        if name not in self._vars_info:
            return None
        shape = [] if name in self._global_values else [1]
        return _FakeVar(name, shape, self._vars_blocks.get(name, []))

    def all_blocks_info(self, name):
        return self._vars_info[name]

    def read(self, var):
        if var.name in self._global_values:
            return self._global_values[var.name][var._step]
        return self._vars_blocks[var.name][var._step][var._block]


class _FakeAdios2:
    def __init__(self, attrs, steps_data, vars_info, vars_blocks, global_values=None):
        self._attrs = attrs
        self._steps_data = steps_data
        self._vars_info = vars_info
        self._vars_blocks = vars_blocks
        self._global_values = global_values or {}

    def Stream(self, _path, _mode):
        return _FakeStream(self._attrs, self._steps_data)

    def FileReader(self, _path):
        return _FakeFileReader(self._vars_info, self._vars_blocks, self._global_values)


def test_parse_schema_valid_and_errors():
    schema = _vtx._parse_schema(_BASIC_XML)
    assert schema["geometry"] == "geometry"
    assert schema["connectivity"] == "connectivity"
    assert schema["types"] == "types"
    assert schema["time"] == "step"
    assert ("u", "u", False) in schema["arrays"]
    assert ("rho", "rho", True) in schema["arrays"]

    with pytest.raises(ReadError, match="not valid XML"):
        _vtx._parse_schema("<VTKFile><broken>")
    with pytest.raises(ReadError, match="UnstructuredGrid"):
        _vtx._parse_schema('<VTKFile type="ImageData"/>')
    with pytest.raises(ReadError, match="no Piece"):
        _vtx._parse_schema(
            '<VTKFile type="UnstructuredGrid"><UnstructuredGrid/></VTKFile>'
        )


def test_attribute_string_and_step_helpers():
    class _R:
        def __init__(self, val):
            self.val = val

        def read_attribute_string(self, _name):
            return self.val

    assert _vtx._attribute_string(_R("abc"), "x") == "abc"
    assert _vtx._attribute_string(_R(["a", "b"]), "x") == "ab"

    present = [{"a", "b"}, {"b"}, {"a", "b"}]
    assert _vtx._relative(present, "a", 0) == 0
    assert _vtx._relative(present, "a", 2) == 1
    assert _vtx._last_with(present, "a", 1) == 0
    assert _vtx._last_with(present, "z", 2) is None


def test_concat_matching_and_weld_ghosts():
    b0 = np.array([[1.0], [2.0]])
    b1 = np.array([[3.0], [4.0], [5.0]])
    stray = np.array([[99.0]])
    out = _vtx._concat_matching([b0, stray, b1], [2, 3], "u")
    np.testing.assert_array_equal(out, [1.0, 2.0, 3.0, 4.0, 5.0])
    assert _vtx._concat_matching([b0], [2, 3], "u") is None
    assert (
        _vtx._concat_matching([np.zeros((2, 2)), np.zeros((3, 3))], [2, 3], "v") is None
    )

    pts = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]])
    conn = np.array([0, 1, 2, 0, 3, 2], dtype=np.int64)
    # Without vtkOriginalPointIds, _weld_ghosts warns and leaves inputs unchanged.
    p_same, c_same, pd_same = _vtx._weld_ghosts(pts, conn, {"u": np.arange(4.0)})
    np.testing.assert_array_equal(p_same, pts)
    np.testing.assert_array_equal(c_same, conn)
    assert "u" in pd_same

    # With ghost arrays and sort_by_id=True.
    pd = {
        "u": np.array([10.0, 20.0, 30.0, 99.0]),
        _ghosts.VTK_ORIGINAL_POINT_IDS: np.array([2, 0, 1, 0], dtype=np.int64),
        _ghosts.VTK_GHOST_TYPE: np.array([0, 0, 0, 1], dtype=np.uint8),
    }
    wp, wc, wpd = _vtx._weld_ghosts(pts, conn, pd, sort_by_id=True)
    assert len(wp) == 3
    assert _ghosts.VTK_GHOST_TYPE not in wpd
    assert _ghosts.VTK_ORIGINAL_POINT_IDS not in wpd
    np.testing.assert_array_equal(wpd["u"], [20.0, 30.0, 10.0])
    assert wc.max() == 2


def _make_fake_two_step_adios2(shared=False, stray_ghost_step0=True):
    attrs = {"vtk.xml": _BASIC_XML}
    if shared:
        attrs[_vtx._SHARED_ATTRIBUTE] = "1"

    # Two ranks: rank 0 has 3 pts (1 tri), rank 1 has 3 pts (1 tri, 1 ghost point).
    g0 = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    g1 = np.array([[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    c0 = np.array([[3, 0, 1, 2]], dtype=np.int64)
    c1 = np.array([[3, 0, 1, 2]], dtype=np.int64)
    u0_s0 = np.array([1.0, 2.0, 3.0])
    u1_s0 = np.array([2.0, 4.0, 3.0])
    u0_s1 = np.array([10.0, 20.0, 30.0])
    u1_s1 = np.array([20.0, 40.0, 30.0])
    rho0 = np.array([5.0])
    rho1 = np.array([6.0])
    orig0 = np.array([0, 1, 2], dtype=np.int64)
    orig1 = np.array([1, 3, 2], dtype=np.int64)
    gh0 = np.array([0, 0, 0], dtype=np.uint8)
    gh1 = np.array([1, 0, 1], dtype=np.uint8)

    steps_data = [
        {
            "geometry": g0,
            "connectivity": c0,
            "types": np.array([69]),
            "step": np.array([0.25]),
            "u": u0_s0,
            "rho": rho0,
            "vtkGhostType": gh0,
            "vtkOriginalPointIds": orig0,
        },
        {
            "step": np.array([0.75]),
            "u": u0_s1,
            "rho": rho0,
            "vtkGhostType": gh0,
            "vtkOriginalPointIds": orig0,
        },
    ]

    gh_step0_info = [
        {"Count": "3"},
        {"Count": "3"},
    ]
    gh_step0_blocks = [gh0, gh1]
    if stray_ghost_step0:
        # Simulate DOLFINx 0.11 stray one-value block in step 0 so step 1 is picked.
        gh_step0_info.append({"Count": "1"})
        gh_step0_blocks.append(np.array([0], dtype=np.uint8))

    vars_info = {
        "geometry": [[{"Count": "3, 3"}, {"Count": "3, 3"}]],
        "connectivity": [[{"Count": "1, 4"}, {"Count": "1, 4"}]],
        "types": [[{"Count": "", "IsValue": "True", "Value": "69"}]],
        "u": [
            [{"Count": "3"}, {"Count": "3"}],
            [{"Count": "3"}, {"Count": "3"}],
        ],
        "rho": [
            [{"Count": "1"}, {"Count": "1"}],
            [{"Count": "1"}, {"Count": "1"}],
        ],
        "vtkGhostType": [
            gh_step0_info,
            [{"Count": "3"}, {"Count": "3"}],
        ],
        "vtkOriginalPointIds": [
            [{"Count": "3"}, {"Count": "3"}],
            [{"Count": "3"}, {"Count": "3"}],
        ],
    }
    vars_blocks = {
        "geometry": [[g0, g1]],
        "connectivity": [[c0, c1]],
        "types": [[np.array([69])]],
        "u": [[u0_s0, u1_s0], [u0_s1, u1_s1]],
        "rho": [[rho0, rho1], [rho0, rho1]],
        "vtkGhostType": [gh_step0_blocks, [gh0, gh1]],
        "vtkOriginalPointIds": [[orig0, orig1], [orig0, orig1]],
    }
    global_values = {"types": [np.array([69])]}
    return _FakeAdios2(attrs, steps_data, vars_info, vars_blocks, global_values)


def test_read_and_time_values_in_process(monkeypatch):
    fake = _make_fake_two_step_adios2(shared=False, stray_ghost_step0=True)
    monkeypatch.setattr(_vtx, "_adios2", lambda: fake)

    assert _vtx.time_values("dummy.bp") == [0.25, 0.75]

    m0 = _vtx.read("dummy.bp", time_step=0, ghosts="keep")
    assert len(m0.points) == 6
    assert m0.cells[0].type == "triangle"
    assert m0.field_data[_vtx.TIME_KEY][0] == 0.25
    np.testing.assert_array_equal(m0.point_data["u"], [1.0, 2.0, 3.0, 2.0, 4.0, 3.0])
    np.testing.assert_array_equal(m0.cell_data["rho"][0], [5.0, 6.0])

    # Negative index + reuse mesh from step 0 + ghost welding.
    m1 = _vtx.read("dummy.bp", time_step=-1, ghosts="drop", arrays=["u"])
    assert len(m1.points) == 4
    assert m1.field_data[_vtx.TIME_KEY][0] == 0.75
    assert "u" in m1.point_data
    assert "rho" not in m1.cell_data
    assert _ghosts.VTK_GHOST_TYPE not in m1.point_data

    # points_only skips point/cell data.
    mp = _vtx.read("dummy.bp", points_only=True)
    assert not mp.point_data
    assert not mp.cell_data

    # Invalid ghosts / out-of-range step.
    with pytest.raises(ValueError, match="ghosts"):
        _vtx.read("dummy.bp", ghosts="invalid")
    with pytest.raises(ReadError, match="time step"):
        _vtx.read("dummy.bp", time_step=5)


def test_read_error_branches_in_process(monkeypatch):
    # Missing vtk.xml attribute
    monkeypatch.setattr(_vtx, "_adios2", lambda: _FakeAdios2({}, [{}], {}, {}))
    with pytest.raises(ReadError, match="no vtk.xml"):
        _vtx.read("missing_xml.bp")

    # Empty stream (no steps)
    monkeypatch.setattr(
        _vtx, "_adios2", lambda: _FakeAdios2({"vtk.xml": _BASIC_XML}, [], {}, {})
    )
    with pytest.raises(ReadError, match="holds no step"):
        _vtx.read("empty.bp")

    # Missing geometry variable
    monkeypatch.setattr(
        _vtx,
        "_adios2",
        lambda: _FakeAdios2(
            {"vtk.xml": _BASIC_XML}, [{"step": np.array([0.0])}], {}, {}
        ),
    )
    with pytest.raises(ReadError, match="holds the mesh"):
        _vtx.read("no_geom.bp")
