"""UGRID NetCDF (roadmap 2.4.3.2): files built here with netCDF4, read in both
engines, and cross-checked with xugrid."""

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _fallback
from meshioplusplus.ugrid_nc import _ugrid_nc

netCDF4 = pytest.importorskip("netCDF4")


@pytest.fixture(params=["core", "python"])
def reader(request, monkeypatch):
    if request.param == "core":
        if not getattr(mio._core, "__has_netcdf__", False):
            pytest.skip("this build has no netCDF")
        monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
        monkeypatch.setattr(_fallback, "_strict", True)
        return mio.ugrid_nc.read
    return _ugrid_nc.read


def _mixed_file(path, transposed=False, start=1):
    """Two triangles and a quad (fill-padded), two edges, two time steps."""
    x = np.array([0.0, 1.0, 2.0, 0.0, 1.0, 2.0])
    y = np.array([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
    faces = np.array([[0, 1, 4, 3], [1, 2, 5, -9], [1, 5, 4, -9]])
    with netCDF4.Dataset(path, "w") as nc:
        nc.createDimension("nNodes", 6)
        nc.createDimension("nFaces", 3)
        nc.createDimension("nMax", 4)
        nc.createDimension("nEdges", 2)
        nc.createDimension("two", 2)
        nc.createDimension("time", 2)
        topo = nc.createVariable("Mesh2", "i4")
        topo.cf_role = "mesh_topology"
        topo.topology_dimension = 2
        topo.node_coordinates = "Mesh2_node_x Mesh2_node_y"
        topo.face_node_connectivity = "Mesh2_face_nodes"
        topo.face_dimension = "nFaces"
        topo.edge_node_connectivity = "Mesh2_edge_nodes"
        nc.createVariable("Mesh2_node_x", "f8", ("nNodes",))[:] = x
        nc.createVariable("Mesh2_node_y", "f8", ("nNodes",))[:] = y
        dims = ("nMax", "nFaces") if transposed else ("nFaces", "nMax")
        fv = nc.createVariable("Mesh2_face_nodes", "i4", dims, fill_value=-9)
        fv.cf_role = "face_node_connectivity"
        fv.start_index = start
        shifted = np.where(faces >= 0, faces + start, -9)
        fv[:] = shifted.T if transposed else shifted
        ev = nc.createVariable("Mesh2_edge_nodes", "i4", ("nEdges", "two"))
        ev.cf_role = "edge_node_connectivity"
        ev.start_index = start
        ev[:] = np.array([[0, 3], [2, 5]]) + start
        nc.createVariable("time", "f8", ("time",))[:] = [10.0, 20.0]
        h = nc.createVariable("waterlevel", "f8", ("time", "nNodes"))
        h.mesh = "Mesh2"
        h.location = "node"
        h[:] = np.vstack([np.arange(6.0), np.arange(6.0) + 100])
        u = nc.createVariable("velocity", "f8", ("time", "nFaces"))
        u.mesh = "Mesh2"
        u.location = "face"
        u[:] = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        q = nc.createVariable("discharge", "f8", ("nEdges",))
        q.mesh = "Mesh2"
        q.location = "edge"
        q[:] = [7.0, 8.0]


@pytest.mark.parametrize("transposed", [False, True])
@pytest.mark.parametrize("start", [0, 1])
def test_mixed_faces_edges_and_steps(tmp_path, reader, transposed, start):
    path = tmp_path / "m.nc"
    _mixed_file(path, transposed, start)
    mesh = reader(path)
    assert [c.type for c in mesh.cells] == ["triangle", "quad", "line"]
    assert np.asarray(mesh.cells[0].data).tolist() == [[1, 2, 5], [1, 5, 4]]
    assert np.asarray(mesh.cells[1].data).tolist() == [[0, 1, 4, 3]]
    assert np.asarray(mesh.cells[2].data).tolist() == [[0, 3], [2, 5]]
    assert np.allclose(mesh.point_data["waterlevel"], np.arange(6.0))
    vel = mesh.cell_data["velocity"]
    assert np.allclose(vel[0], [2.0, 3.0]) and np.allclose(vel[1], [1.0])
    assert np.isnan(vel[2]).all()
    dis = mesh.cell_data["discharge"]
    assert np.isnan(dis[0]).all() and np.allclose(dis[2], [7.0, 8.0])
    assert np.allclose(mesh.field_data["meshio:time"], [10.0])
    last = reader(path, time_step=-1)
    assert np.allclose(last.point_data["waterlevel"], np.arange(6.0) + 100)
    assert np.allclose(last.field_data["meshio:time"], [20.0])
    with pytest.raises(mio.ReadError, match="out of range"):
        reader(path, time_step=5)


@pytest.mark.parametrize("transposed", [False, True])
def test_the_meshs_own_variables_are_not_data(tmp_path, reader, transposed):
    """Delft3D-FM and MDAL put `mesh` and `location` on the coordinates and tables too."""
    path = tmp_path / "m.nc"
    _mixed_file(path, transposed)
    plain = reader(path, time_step=1)
    with netCDF4.Dataset(path, "a") as nc:
        nc["Mesh2"].face_coordinates = "Mesh2_face_x"
        nc.createVariable("Mesh2_face_x", "f8", ("nFaces",))[:] = [0.5, 1.5, 1.5]
        for name, location in [
            ("Mesh2_node_x", "node"),
            ("Mesh2_node_y", "node"),
            ("Mesh2_face_nodes", "face"),
            ("Mesh2_face_x", "face"),
            ("Mesh2_edge_nodes", "edge"),
        ]:
            nc[name].mesh = "Mesh2"
            nc[name].location = location
    mesh = reader(path, time_step=1)
    assert set(mesh.point_data) == set(plain.point_data) == {"waterlevel"}
    assert set(mesh.cell_data) == set(plain.cell_data)
    assert mesh.field_data["meshio:time"].tolist() == [20.0]
    np.testing.assert_array_equal(
        mesh.point_data["waterlevel"], plain.point_data["waterlevel"]
    )


def test_edge_data_of_a_face_topology_carries_side_of(tmp_path, reader):
    # roadmap 8.4: edge (0, 3) is the quad's edge 3, (2, 5) edge 1 of the
    # triangle (1, 2, 5); global cells number the triangles first.
    path = tmp_path / "m.nc"
    _mixed_file(path)
    side_of = [np.asarray(b).tolist() for b in reader(path).cell_data["meshio:side_of"]]
    assert side_of == [[[-1, -1], [-1, -1]], [[-1, -1]], [[2, 3], [0, 1]]]


def test_face_data_of_a_volume_topology_carries_side_of(tmp_path, reader):
    pts = np.array(
        [[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1, 2)], dtype=float
    )
    hexes = [[0, 1, 4, 3, 6, 7, 10, 9], [1, 2, 5, 4, 7, 8, 11, 10]]
    quads = [[0, 1, 4, 3], [1, 2, 5, 4], [6, 7, 10, 9]]
    mesh = mio.Mesh(
        pts,
        [("hexahedron", hexes), ("quad", quads)],
        cell_data={"flux": [np.array([1.0, 2.0]), np.array([5.0, 6.0, 7.0])]},
    )
    path = tmp_path / "v.nc"
    _ugrid_nc.write(path, mesh)
    out = reader(path)
    side_of = [np.asarray(b).tolist() for b in out.cell_data["meshio:side_of"]]
    # Bottom faces are facet 4 (z = 0) of each hexahedron, the top face facet 5.
    assert side_of == [[[-1, -1], [-1, -1]], [[0, 4], [1, 4], [0, 5]]]
    assert np.allclose(out.cell_data["flux"][1], [5.0, 6.0, 7.0])


def test_face_data_alone_carries_no_side_of(tmp_path, reader):
    path = tmp_path / "s.nc"
    mesh = mio.Mesh(
        np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]]),
        [("triangle", [[0, 1, 2]])],
        cell_data={"h": [np.array([1.0])]},
    )
    _ugrid_nc.write(path, mesh)
    assert "meshio:side_of" not in reader(path).cell_data


def test_time_values(tmp_path):
    path = tmp_path / "m.nc"
    _mixed_file(path)
    assert mio.ugrid_nc.time_values(path) == [10.0, 20.0]
    assert _ugrid_nc.time_values(path) == [10.0, 20.0]


def _two_meshes(path):
    """The layout of a Delft3D-FM 1-D/2-D model: a network, then a flood plain."""
    with netCDF4.Dataset(path, "w") as nc:
        for name, size in (("n1", 3), ("e1", 2), ("n2", 4), ("f2", 1), ("m", 4)):
            nc.createDimension(name, size)
        nc.createDimension("two", 2)
        nc.createDimension("time", 2)
        nc.createVariable("time", "f8", ("time",))[:] = [0.0, 60.0]

        def var(name, kind, dims, values, fill=None, **atts):
            v = nc.createVariable(name, kind, dims, fill_value=fill)
            v.set_auto_mask(False)
            v[...] = values
            v.setncatts(atts)

        for name, dim, role in (("net", 1, "edge"), ("plain", 2, "face")):
            var(
                name,
                "i4",
                (),
                0,
                cf_role="mesh_topology",
                topology_dimension=np.int32(dim),
                node_coordinates=f"{name}_x {name}_y",
                **{f"{role}_node_connectivity": f"{name}_cells"},
            )
        var("net_x", "f8", ("n1",), [0, 1, 2])
        var("net_y", "f8", ("n1",), [0, 0, 0])
        var("plain_x", "f8", ("n2",), [0, 1, 1, 0], bounds="plain_x_bnd")
        corners = {"mesh": "plain", "location": "node"}
        var("plain_x_bnd", "f8", ("n2", "two"), np.zeros((4, 2)), **corners)
        var("plain_y", "f8", ("n2",), [5, 5, 6, 6])
        var("net_cells", "i4", ("e1", "two"), [[1, 2], [2, 3]], start_index=np.int32(1))
        var("plain_cells", "i4", ("f2", "m"), [[1, 2, 3, 4]], start_index=np.int32(1))
        level = [[1, -999, 3], [4, 5, 6]]
        var("s1", "f4", ("time", "n1"), level, -999.0, mesh="net", location="node")
        depth = [[7, 8, -1, 10], [11, 12, 13, 14]]
        # MDAL names no mesh in its results.
        var("depth", "f8", ("time", "n2"), depth, location="node", missing_value=-1.0)
        var("kind", "i4", ("f2",), [-999], -999, mesh="plain", location="face")


def test_a_file_with_two_meshes(tmp_path, reader):
    path = tmp_path / "dfm_map.nc"
    _two_meshes(path)
    mesh = reader(path)
    assert [(c.type, c.data.tolist()) for c in mesh.cells] == [("quad", [[0, 1, 2, 3]])]
    assert list(mesh.point_data) == ["depth"]
    np.testing.assert_array_equal(mesh.point_data["depth"], [7, 8, np.nan, 10])
    assert mesh.cell_data["kind"][0].tolist() == [-999]  # integers have no NaN
    later = reader(path, time_step=-1, piece=1)
    assert later.point_data["depth"].tolist() == [11, 12, 13, 14]
    for piece in (0, -2):
        net = reader(path, piece=piece)
        assert [(c.type, c.data.tolist()) for c in net.cells] == [
            ("line", [[0, 1], [1, 2]])
        ]
        assert net.point_data["s1"].dtype == np.float32
        np.testing.assert_array_equal(net.point_data["s1"], [1, np.nan, 3])
    with pytest.raises(mio.ReadError, match="2 pieces"):
        reader(path, piece=2)
    assert mio.read(path, piece=0).cells[0].type == "line"


def test_an_exodus_file_is_named(tmp_path, reader):
    path = tmp_path / "e.nc"
    with netCDF4.Dataset(path, "w") as nc:
        nc.createDimension("num_nodes", 3)
        nc.createDimension("num_dim", 3)
    with pytest.raises(mio.ReadError, match="exodus"):
        reader(path)


@pytest.mark.parametrize("writer", ["core", "python"])
def test_round_trip(tmp_path, writer):
    mesh = mio.Mesh(
        np.array(
            [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0.5, 0]], dtype=float
        ),
        [
            ("triangle", np.array([[1, 4, 2]])),
            ("quad", np.array([[0, 1, 2, 3]])),
            ("line", np.array([[0, 3]])),
        ],
        point_data={"h": np.arange(5.0), "v": np.ones((5, 2))},
        cell_data={"c": [np.array([1.0]), np.array([2.0]), np.array([3.0])]},
    )
    path = tmp_path / "w.nc"
    (mio.ugrid_nc.write if writer == "core" else _ugrid_nc.write)(path, mesh)
    for read in (mio.ugrid_nc.read, _ugrid_nc.read):
        back = read(path)
        assert [c.type for c in back.cells] == ["triangle", "quad", "line"]
        assert np.allclose(back.points, mesh.points)
        assert np.allclose(back.point_data["h"], mesh.point_data["h"])
        assert np.allclose(back.point_data["v"], mesh.point_data["v"])
        assert [np.asarray(a).tolist() for a in back.cell_data["c"]] == [
            [1.0],
            [2.0],
            [3.0],
        ]


def test_volume_topology_round_trip(tmp_path):
    """3-D volume topologies (tetra, pyramid, wedge, hexahedron) round-trip in both engines."""
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ],
        dtype=float,
    )
    mesh = mio.Mesh(
        pts,
        [
            ("tetra", np.array([[0, 1, 2, 4]], dtype=np.int64)),
            ("hexahedron", np.array([[0, 1, 2, 3, 4, 5, 6, 7]], dtype=np.int64)),
        ],
        point_data={"u": np.arange(8, dtype=float)},
        cell_data={"mat": [np.array([1.0]), np.array([2.0])]},
    )
    mio.set_mesh_crs(mesh, "EPSG:4326")
    for wname, write in (("core", mio.ugrid_nc.write), ("py", _ugrid_nc.write)):
        path = tmp_path / f"vol_{wname}.nc"
        write(path, mesh)
        for read in (mio.ugrid_nc.read, _ugrid_nc.read):
            back = read(path)
            assert [c.type for c in back.cells] == ["tetra", "hexahedron"]
            np.testing.assert_allclose(back.points, pts)
            np.testing.assert_array_equal(back.cells[0].data, [[0, 1, 2, 4]])
            np.testing.assert_array_equal(
                back.cells[1].data, [[0, 1, 2, 3, 4, 5, 6, 7]]
            )
            np.testing.assert_allclose(back.point_data["u"], np.arange(8, dtype=float))
            np.testing.assert_allclose(back.cell_data["mat"][0], [1.0])
            np.testing.assert_allclose(back.cell_data["mat"][1], [2.0])
            assert mio.mesh_crs(back) == "EPSG:4326"


def test_ugrid_nc_series_writer_and_sequence(tmp_path):
    """UGRID NetCDF SeriesWriter and write_sequence/read_sequence work in both engines."""
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    cells = [("quad", np.array([[0, 1, 2, 3]], dtype=np.int64))]
    steps = []
    for k, t in enumerate([0.0, 0.5, 1.5]):
        m = mio.Mesh(
            pts,
            cells,
            point_data={"h": np.full(4, float(k + 1))},
            cell_data={"c": [np.array([float(10 * k)])]},
        )
        mio.set_mesh_crs(m, "EPSG:3857")
        steps.append((t, m))

    for tag, writer_cls in (
        ("core", mio.ugrid_nc.SeriesWriter),
        ("py", _ugrid_nc.SeriesWriter),
    ):
        path = tmp_path / f"series_{tag}.nc"
        with writer_cls(path) as w:
            for t, m in steps:
                w.write_step(t, m)
        assert mio.ugrid_nc.time_values(path) == pytest.approx([0.0, 0.5, 1.5])
        assert _ugrid_nc.time_values(path) == pytest.approx([0.0, 0.5, 1.5])
        for read in (mio.ugrid_nc.read, _ugrid_nc.read):
            s2 = read(path, time_step=2)
            assert s2.field_data["meshio:time"][0] == pytest.approx(1.5)
            np.testing.assert_allclose(s2.point_data["h"], np.full(4, 3.0))
            np.testing.assert_allclose(s2.cell_data["c"][0], [20.0])
            assert mio.mesh_crs(s2) == "EPSG:3857"

    seq_path = tmp_path / "seq.nc"
    mio.write_sequence(seq_path, steps, file_format="ugrid_nc")
    back = list(mio.read_sequence(seq_path, file_format="ugrid_nc"))
    assert [t for t, _ in back] == pytest.approx([0.0, 0.5, 1.5])
    np.testing.assert_allclose(back[1][1].point_data["h"], np.full(4, 2.0))


def test_unsupported_cell_type_is_refused(tmp_path):
    mesh = mio.Mesh(np.zeros((1, 3)), [("vertex", np.array([[0]]))])
    for write in (mio.ugrid_nc.write, _ugrid_nc.write):
        with pytest.raises(mio.WriteError, match="vertex"):
            write(tmp_path / "v.nc", mesh)


def test_xugrid_reads_what_we_write_and_the_reverse(tmp_path):
    xu = pytest.importorskip("xugrid")
    mesh = mio.Mesh(
        np.array([[0, 0], [1, 0], [1, 1], [0, 1], [2, 0.5]], dtype=float),
        [("triangle", np.array([[1, 4, 2]])), ("quad", np.array([[0, 1, 2, 3]]))],
        cell_data={"c": [np.array([1.0]), np.array([2.0])]},
    )
    ours = tmp_path / "ours.nc"
    mio.write(ours, mesh)
    ds = xu.open_dataset(ours)
    grid = ds.ugrid.grid
    assert grid.n_node == 5 and grid.n_face == 2
    assert np.allclose(np.sort(ds["c"].values), [1.0, 2.0])
    theirs = tmp_path / "theirs.nc"
    ds.ugrid.to_netcdf(theirs)
    for read in (mio.ugrid_nc.read, _ugrid_nc.read):
        back = read(theirs)
        assert len(back.points) == 5
        # xugrid also writes the faces' edges, which read back as a line block.
        assert [c.type for c in back.cells][:2] == ["triangle", "quad"]


def test_a_coordinate_longer_than_the_node_dimension_is_refused(tmp_path, reader):
    """fuzz finding: the variable was read whole into a buffer sized by the node
    dimension, past its end (tests/fuzz/regressions/ugrid_nc)."""
    path = str(tmp_path / "long.nc")
    with netCDF4.Dataset(path, "w") as nc:
        nc.createDimension("nNodes", 3)
        nc.createDimension("nLong", 8)
        topo = nc.createVariable("Mesh2", "i4")
        topo.cf_role = "mesh_topology"
        topo.topology_dimension = 1
        topo.node_coordinates = "x y"
        nc.createVariable("x", "f8", ("nNodes",))[:] = [0.0, 1.0, 2.0]
        nc.createVariable("y", "f8", ("nLong",))[:] = np.arange(8.0)
    with pytest.raises(mio.ReadError, match="holds 8 values"):
        reader(path)


def test_a_time_variable_longer_than_its_dimension_is_refused(tmp_path, monkeypatch):
    """The core reads the variable named after the time dimension whole: a longer one
    must be refused, not read past the step buffer."""
    if not getattr(mio._core, "__has_netcdf__", False):
        pytest.skip("this build has no netCDF")
    monkeypatch.setattr(_fallback, "_strict", True)
    path = str(tmp_path / "time.nc")
    with netCDF4.Dataset(path, "w") as nc:
        nc.createDimension("nNodes", 2)
        nc.createDimension("time", 2)
        nc.createDimension("longer", 5)
        topo = nc.createVariable("Mesh2", "i4")
        topo.cf_role = "mesh_topology"
        topo.topology_dimension = 1
        topo.node_coordinates = "x y"
        nc.createVariable("x", "f8", ("nNodes",))[:] = [0.0, 1.0]
        nc.createVariable("y", "f8", ("nNodes",))[:] = [0.0, 1.0]
        nc.createVariable("time", "f8", ("longer",))[:] = np.arange(5.0)
        h = nc.createVariable("h", "f8", ("time", "nNodes"))
        h.mesh = "Mesh2"
        h.location = "node"
        h[:] = np.zeros((2, 2))
    with pytest.raises(mio.ReadError, match="holds 5 values"):
        mio.ugrid_nc.read(path)


def test_a_variable_on_a_netcdf_invented_dimension_is_refused(reader):
    """fuzz finding: a face-connectivity variable whose DIMENSION_LIST names datasets that
    are no dimension scales. netCDF-C invents ``phony_dim_<n>`` dimensions for it and leaves
    its dimension pointers NULL, so reading it dereferenced NULL inside the library
    (tests/fuzz/regressions/ugrid_nc/dimension-list-names-no-scale)."""
    import pathlib

    path = (
        pathlib.Path(__file__).resolve().parents[1]
        / "fuzz"
        / "regressions"
        / "ugrid_nc"
        / "dimension-list-names-no-scale"
    )
    with pytest.raises(mio.ReadError, match="phony_dim_"):
        reader(str(path))
