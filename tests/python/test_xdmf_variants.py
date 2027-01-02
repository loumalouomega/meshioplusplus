"""XDMF as other programs write it, through both engines: structured grids, geometry by
components, collections, HyperSlabs, polylines and polyhedra. The expected values are
those VTK's readers give."""

import random

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _core
from meshioplusplus.xdmf import main as xdmf_main


def _core_read(path, time_step=0):
    return _core.xdmf_read(str(path), time_step=time_step)


def _python_read(path, time_step=0):
    return xdmf_main.read(str(path), time_step)


ENGINES = pytest.mark.parametrize(
    "read", [_core_read, _python_read], ids=["core", "python"]
)

TRIANGLE = (
    '<Topology TopologyType="Triangle"><DataItem Dimensions="1 3" NumberType="Int">'
    "0 1 2</DataItem></Topology>"
)
XY = (
    '<Geometry GeometryType="XY"><DataItem Dimensions="3 2">1 2 3 4 5 6</DataItem>'
    "</Geometry>"
)


def _item(values, dims=None, **attributes):
    dims = dims or str(len(values.split()))
    extra = "".join(f' {k}="{v}"' for k, v in attributes.items())
    return f'<DataItem Dimensions="{dims}"{extra}>{values}</DataItem>'


def _grid(body, name="g"):
    return f'<Grid Name="{name}" GridType="Uniform">{body}</Grid>'


def _attribute(name, center, values, dims=None):
    return (
        f'<Attribute Name="{name}" Center="{center}">{_item(values, dims)}</Attribute>'
    )


@pytest.fixture
def write(tmp_path):
    def _write(*grids, head='<Xdmf Version="2.0">'):
        path = tmp_path / "x.xmf"
        path.write_text(head + "<Domain>" + "".join(grids) + "</Domain></Xdmf>")
        return path

    return _write


@ENGINES
def test_uniform_grids_are_given_slowest_axis_first(write, read):
    body = (
        '<Topology TopologyType="3DCoRectMesh" Dimensions="2 3 4"/>'
        '<Geometry GeometryType="ORIGIN_DXDYDZ">'
        f"{_item('30 20 10')}{_item('3 2 1')}</Geometry>"
        + _attribute("c", "Cell", "0 1 2 3 4 5", "1 2 3")
    )
    mesh = read(write(_grid(body)))
    assert mesh.points.shape == (24, 3)
    np.testing.assert_allclose(mesh.points[1], [11, 20, 30])
    np.testing.assert_allclose(mesh.points[-1], [13, 24, 33])
    assert [(b.type, len(b.data)) for b in mesh.cells] == [("hexahedron", 6)]
    np.testing.assert_array_equal(mesh.cell_data["c"][0], np.arange(6))
    assert mesh.field_data["meshio:structured:0"].tolist() == [4, 3, 2]


@ENGINES
@pytest.mark.parametrize("curvilinear", [False, True])
def test_planar_grids_are_quads(write, read, curvilinear):
    if curvilinear:
        kind = "2DSMesh"
        geometry = (
            f'<Geometry GeometryType="XY">{_item("0 0 1 0 3 0 0 5 1 5 3 5", "2 3 2")}'
            "</Geometry>"
        )
    else:
        kind = "2DRectMesh"
        geometry = (
            f'<Geometry GeometryType="VXVY">{_item("0 1 3")}{_item("0 5")}</Geometry>'
        )
    mesh = read(
        write(_grid(f'<Topology TopologyType="{kind}" Dimensions="2 3"/>' + geometry))
    )
    np.testing.assert_allclose(
        mesh.points[:, :2], [[0, 0], [1, 0], [3, 0], [0, 5], [1, 5], [3, 5]]
    )
    assert mesh.cells[0].type == "quad"
    np.testing.assert_array_equal(mesh.cells[0].data, [[0, 1, 4, 3], [1, 2, 5, 4]])


@ENGINES
@pytest.mark.parametrize(
    "items", [_item("1 3 5") + _item("2 4 6"), _item("1 3 5 2 4 6")]
)
def test_points_given_by_component(write, read, items):
    mesh = read(
        write(_grid(TRIANGLE + f'<Geometry GeometryType="X_Y">{items}</Geometry>'))
    )
    np.testing.assert_allclose(mesh.points[:, :2], [[1, 2], [3, 4], [5, 6]])


@ENGINES
def test_base_offset_and_order(write, read):
    topology = (
        '<Topology TopologyType="Triangle" BaseOffset="1" Order="0 2 1">'
        + _item("1 2 3", "1 3", NumberType="Int")
        + "</Topology>"
    )
    mesh = read(write(_grid(topology + XY)))
    np.testing.assert_array_equal(mesh.cells[0].data, [[0, 2, 1]])


@ENGINES
def test_polylines_are_taken_apart_with_their_data(write, read):
    topology = (
        f'<Topology TopologyType="Polyline" NodesPerElement="3">{_item("0 1 2")}'
        "</Topology>"
    )
    mesh = read(write(_grid(topology + XY + _attribute("c", "Cell", "7"))))
    assert mesh.cells[0].type == "line"
    np.testing.assert_array_equal(mesh.cells[0].data, [[0, 1], [1, 2]])
    assert mesh.cells[0].data.dtype == np.int64
    np.testing.assert_array_equal(mesh.cell_data["c"][0], [7, 7])


@ENGINES
def test_mixed_polygons_and_polyhedra(write, read):
    # A triangle, a polygon and a tetrahedron given by its faces.
    values = "4 0 1 2  3 4 0 1 2 3  16 4 3 0 1 2 3 0 1 3 3 1 2 3 3 0 2 3"
    topology = (
        '<Topology TopologyType="Mixed" NumberOfElements="3">'
        + _item(values, NumberType="Int")
        + "</Topology>"
    )
    geometry = (
        f'<Geometry GeometryType="XYZ">{_item("0 0 0 1 0 0 0 1 0 0 0 1", "4 3")}'
        "</Geometry>"
    )
    mesh = read(write(_grid(topology + geometry + _attribute("c", "Cell", "5 6 7"))))
    assert [b.type for b in mesh.cells] == ["triangle", "polygon", "polyhedron4"]
    assert [[float(v) for v in d] for d in mesh.cell_data["c"]] == [[5], [6], [7]]
    faces = mesh.cells[2].data[0]
    assert [list(map(int, f)) for f in faces] == [
        [0, 1, 2],
        [0, 1, 3],
        [1, 2, 3],
        [0, 2, 3],
    ]


@ENGINES
def test_hyperslabs(write, read):
    source = _item(" ".join(map(str, range(12))), "4 3")
    slab = (
        '<DataItem ItemType="HyperSlab" Dimensions="3">'
        + _item("0 1 1 1 3 1", "3 2", NumberType="Int")
        + source
        + "</DataItem>"
    )
    attribute = f'<Attribute Name="a" Center="Node">{slab}</Attribute>'
    mesh = read(write(_grid(TRIANGLE + XY + attribute)))
    np.testing.assert_array_equal(mesh.point_data["a"], [1, 4, 7])


@ENGINES
def test_several_grids_are_one_mesh_with_a_region_each(write, read):
    grid = TRIANGLE + XY
    collection = (
        '<Grid Name="all" GridType="Collection" CollectionType="Spatial">'
        + _grid(grid + _attribute("c", "Cell", "1"), "left")
        + _grid(grid + _attribute("c", "Cell", "2"), "right")
        + "</Grid>"
    )
    for document in (
        write(collection),
        write(
            _grid(grid + _attribute("c", "Cell", "1"), "left"),
            _grid(grid + _attribute("c", "Cell", "2"), "right"),
        ),
    ):
        mesh = read(document)
        assert len(mesh.points) == 6
        np.testing.assert_array_equal(mesh.cell_data["c"][0], [1, 2])
        assert {r.name: r.entries.tolist() for r in mesh.regions} == {
            "left": [0],
            "right": [1],
        }


@ENGINES
def test_steps_with_their_own_mesh(write, read):
    steps = "".join(
        _grid(
            TRIANGLE
            + f'<Geometry GeometryType="XY">{_item(f"{k} 0 1 0 0 1", "3 2")}</Geometry>'
            + f'<Time Value="{k}"/>'
        )
        for k in range(3)
    )
    path = write(
        f'<Grid GridType="Collection" CollectionType="Temporal">{steps}</Grid>'
    )
    assert [read(path, k).points[0, 0] for k in (0, 1, 2, -1)] == [0, 1, 2, 2]
    with pytest.raises(mio.ReadError, match="out of range"):
        read(path, 3)


@ENGINES
def test_grid_attributes_are_field_data(write, read):
    mesh = read(write(_grid(TRIANGLE + XY + _attribute("density", "Grid", "2.5"))))
    assert float(np.ravel(mesh.field_data["density"])[0]) == 2.5


@ENGINES
@pytest.mark.parametrize("data_format", ["XML", "Binary", "HDF"])
@pytest.mark.parametrize("writer", ["core", "python"])
def test_field_data_of_any_shape_is_written(tmp_path, read, writer, data_format):
    if data_format == "HDF":
        pytest.importorskip("h5py")
    fields = {
        "left": np.array([3, 2]),
        "meshio:structured:0": np.array([2, 2, 1]),
        "scalar": np.array(1.5),
        "table": np.arange(6.0).reshape(3, 2),
    }
    mesh = mio.Mesh(
        np.zeros((4, 3)), [("quad", [[0, 1, 2, 3]])], field_data=dict(fields)
    )
    path = tmp_path / "a.xdmf"
    if writer == "core":
        if data_format == "HDF" and not _core.__has_hdf5__:
            pytest.skip("a core without HDF5")
        _core.xdmf_write(str(path), mesh, data_format, -1)
    else:
        xdmf_main.write(path, mesh, data_format=data_format)
    back = read(path).field_data
    assert sorted(back) == sorted(fields)
    for name, value in fields.items():
        np.testing.assert_array_equal(back[name], np.atleast_1d(value), err_msg=name)


@ENGINES
@pytest.mark.parametrize(
    "body",
    [
        # Fewer values than declared, an unknown number type, a wrong count, a
        # selection outside its source, and an order that is no permutation.
        TRIANGLE + f'<Geometry GeometryType="XY">{_item("1 2 3", "3 2")}</Geometry>',
        TRIANGLE
        + f'<Geometry GeometryType="XY">{_item("1 2 3 4 5 6", "3 2", NumberType="Complex")}'
        "</Geometry>",
        TRIANGLE + XY + _attribute("b", "Node", "1 2"),
        TRIANGLE
        + XY
        + '<Attribute Name="a"><DataItem ItemType="HyperSlab" Dimensions="3">'
        + _item("2 1 3", NumberType="Int")
        + _item("1 2 3")
        + "</DataItem></Attribute>",
        TRIANGLE.replace('"Triangle"', '"Triangle" Order="0 0 1"') + XY,
        '<Topology TopologyType="3DSMesh" Dimensions="2 2"/>' + XY,
        _attribute("a", "Grid", "1"),
        '<Topology TopologyType="3DCoRectMesh" Dimensions="9999 9999 9999"/>'
        '<Geometry GeometryType="ORIGIN_DXDYDZ">'
        + _item("0 0 0")
        + _item("1 1 1")
        + "</Geometry>",
    ],
)
def test_malformed_documents_are_read_errors(write, read, body):
    with pytest.raises(mio.ReadError):
        read(write(_grid(body)))


def test_damaged_files_read_or_fail_alike(write):
    """Both engines read a damaged file, or both refuse it with a ReadError."""
    body = (
        '<Topology TopologyType="Mixed" NumberOfElements="2">'
        + _item("4 0 1 2 2 2 0 1", NumberType="Int")
        + "</Topology>"
        + XY
        + _attribute("c", "Cell", "1 2")
    )
    text = write(_grid(body)).read_text()
    rng = random.Random(7)
    for _ in range(400):
        chars = list(text)
        for _ in range(rng.randint(1, 3)):
            chars[rng.randrange(len(chars))] = rng.choice('0123456789 -."<>/aX')
        path = write()
        path.write_text("".join(chars))
        for read in (_core_read, _python_read):
            try:
                read(path)
            except mio.ReadError:
                pass
