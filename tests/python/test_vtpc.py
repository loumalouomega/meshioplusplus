"""VTK XML PartitionedDataSetCollection (.vtpc, roadmap 2.4.10.2)."""

import base64
import functools

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import Mesh, Region, _core, _fallback
from meshioplusplus._exceptions import ReadError
from meshioplusplus.vtpc import _vtpc


@pytest.fixture(params=["core", "python"])
def engine(request, monkeypatch):
    if request.param == "core":
        monkeypatch.setattr(_fallback, "_strict", True)
        write = mio.vtpc.write
        if not _core.__has_zlib__:
            write = functools.partial(write, compression=None)
        return mio.vtpc.read, write
    return _vtpc.read, _vtpc.write


def _mesh():
    mesh = mio.box((4, 1, 1))
    mesh = Mesh(
        np.vstack([mesh.points, mesh.points[[0]] + 9]),
        [
            ("hexahedron", mesh.cells[0].data),
            ("quad", np.asarray(mesh.cells[0].data)[:, :4]),
        ],
    )
    mesh.point_data["x"] = mesh.points[:, 0].copy()
    mesh.cell_data["id"] = [np.arange(4), np.arange(4, 8)]
    mesh.field_data["run"] = np.array([3])
    mesh.regions = [
        Region("Model/solid", "cell", [0, 1, 2, 3], dim=3, tag=10),
        Region("Model/solid/left half", "cell", [0, 1]),
        Region("Model/skin", "cell", [4, 5, 6, 7], dim=2, tag=11),
        Region("probe <&>", "cell", [1, 5]),
        Region("none", "cell", np.empty(0, dtype=np.int64)),
        Region("ends", "point", [0, 4]),
        Region("inlet", "side", [[0, 0], [3, 1]], dim=2, tag=5),
    ]
    mesh.field_data["meshio:tree"] = ["Model/spare", "Later"]
    return mesh


def _by_id(mesh):
    """Each cell region as the ids of its cells, which survive a renumbering."""
    ids = np.concatenate(mesh.cell_data["id"])
    out = {}
    for r in mesh.regions:
        entries = np.asarray(r.entries)
        if r.kind == "side":
            out[r.name] = sorted((ids[c], f) for c, f in entries)
        elif r.kind == "cell":
            out[r.name] = sorted(ids[entries])
        else:
            out[r.name] = sorted(set(map(tuple, mesh.points[entries])))
    return out


def test_every_region_comes_back_and_no_cell_twice(tmp_path, engine):
    read, write = engine
    mesh, path = _mesh(), tmp_path / "a.vtpc"
    write(path, mesh)
    back = read(path)
    assert sorted(np.concatenate(back.cell_data["id"])) == list(range(8))
    assert _by_id(back) == _by_id(mesh)
    assert {(r.name, r.kind, r.dim, r.tag) for r in back.regions} == {
        (r.name, r.kind, r.dim, r.tag) for r in mesh.regions
    }
    assert list(back.field_data["meshio:tree"]) == ["Later", "Model/spare"]
    np.testing.assert_array_equal(back.field_data["run"], [3])
    np.testing.assert_allclose(back.point_data["x"], back.points[:, 0])
    # {solid, left}, {solid, left, probe}, {solid}, {skin}, {skin, probe}
    assert len(list((tmp_path / "a").glob("*.vtu"))) == 5
    again = tmp_path / "b.vtpc"
    write(again, back)
    assert _by_id(read(again)) == _by_id(mesh)


def test_both_engines_write_the_same_index(tmp_path):
    mesh = _mesh()
    mio.vtpc.write(tmp_path / "a.vtpc", mesh, compression=None)
    core = (tmp_path / "a.vtpc").read_text()
    _vtpc.write(tmp_path / "a.vtpc", mesh, compression=None)
    assert (tmp_path / "a.vtpc").read_text() == core


def test_partitions(tmp_path, engine):
    read, write = engine
    mesh = _mesh()
    mesh.cell_data["partition:part"] = [np.array([0, 0, 7, 7]), np.array([0, 7, 0, 7])]
    path = tmp_path / "a.vtpc"
    write(path, mesh)
    back = read(path)
    ids = np.concatenate(back.cell_data["id"])
    part = np.concatenate(back.cell_data["partition:part"])
    assert dict(zip(ids, part)) == dict(enumerate([0, 0, 7, 7, 0, 7, 0, 7]))
    assert _by_id(back) == _by_id(mesh)


def test_a_mesh_without_regions_is_one_file_as_it_was(tmp_path, engine):
    read, write = engine
    mesh = _mesh()
    mesh.regions = []
    del mesh.field_data["meshio:tree"]
    write(tmp_path / "a.vtpc", mesh)
    assert "DataAssembly" not in (tmp_path / "a.vtpc").read_text()
    back = read(tmp_path / "a.vtpc")
    np.testing.assert_array_equal(back.points, mesh.points)  # the loose one too
    assert [c.type for c in back.cells] == ["hexahedron", "quad"]
    assert back.regions == []
    write(tmp_path / "p.vtpc", Mesh(np.eye(3), []))
    assert len(read(tmp_path / "p.vtpc").points) == 3


# --------------------------------------------------------------------------- #
# what VTK writes, transcribed from a file of its 9.7 writer                  #
# --------------------------------------------------------------------------- #
_TREE = """<?xml version="1.0"?>
<Model type="vtkDataAssembly" version="1.0" id="0">
  <Element_Blocks id="1" label="Element Blocks">
    <steel id="2" label="steel (1)" cid="7">
      <dataset id="0" />
    </steel>
    <group id="3">
      <dataset id="0" />
      <dataset id="2" />
    </group>
  </Element_Blocks>
  <skin id="4">
    <dataset id="1" />
  </skin>
  <nothing id="5" />
</Model>
"""


def _vtk_file(tmp_path, assembly=_TREE):
    (tmp_path / "pdc").mkdir(exist_ok=True)

    def lattice(x, ext):
        mesh = mio.grid((1, 1, 1), origin=(x, 0, 0))
        mesh.cell_data["c"] = [np.array([float(x)])]
        name = f"pdc/pdc_{x}{ext}"
        mio.write(tmp_path / name, mesh)
        return name

    ball = mio.icosa_sphere(1.0, 0)
    ball.cell_data["c"] = [np.full(20, -1.0)]
    mio.write(tmp_path / "pdc/ball.vtp", ball)
    encoded = base64.b64encode(assembly.encode()).decode()
    text = f"""<?xml version="1.0"?>
<VTKFile type="vtkPartitionedDataSetCollection" version="1.0" byte_order="LittleEndian">
  <vtkPartitionedDataSetCollection>
    <Partitions index="0" name="steel">
      <DataSet index="0" file="{lattice(0, ".vtu")}"/>
      <DataSet index="1" file="{lattice(1, ".vtr")}"/>
    </Partitions>
    <Partitions index="1" name="ball skin">
      <DataSet index="0" file="pdc/ball.vtp"/>
    </Partitions>
    <Partitions index="2" name="group">
      <DataSet index="0" file="{lattice(2, ".vti")}"/>
    </Partitions>
    <Partitions index="3" name="empty"/>
    <DataAssembly encoding="base64">
      {encoded}
    </DataAssembly>
  </vtkPartitionedDataSetCollection>
</VTKFile>
"""
    path = tmp_path / "pdc.vtpc"
    path.write_text(text if assembly else text.replace("DataAssembly", "Gone"))
    return path


def test_a_file_laid_out_as_vtk_does(tmp_path, engine):
    read, _ = engine
    mesh = read(_vtk_file(tmp_path))
    c = np.concatenate(mesh.cell_data["c"])
    assert {r.name: sorted(set(c[r.entries])) for r in mesh.regions} == {
        "Element Blocks/steel (1)": [0, 1],
        "Element Blocks/group": [0, 1, 2],
        "skin": [-1],
        "ball skin": [-1],  # no node over it says so
        "empty": [],
    }
    assert list(mesh.field_data["meshio:tree"]) == ["nothing"]
    part = np.concatenate(mesh.cell_data["partition:part"])
    assert dict(zip(c, part)) == {0: 0, 1: 1, -1: 0, 2: 0}


def test_names_alone_without_an_assembly(tmp_path, engine):
    read, _ = engine
    mesh = read(_vtk_file(tmp_path, ""))
    assert {r.name for r in mesh.regions} == {"steel", "ball skin", "group", "empty"}


@pytest.mark.parametrize("piece, value", [(0, 0), (2, -1), (3, 2), (-1, 2)])
def test_one_piece(tmp_path, piece, value):
    path = _vtk_file(tmp_path)
    for mesh in (mio.read(path, piece=piece), _vtpc.read(path, piece=piece)):
        assert set(np.concatenate(mesh.cell_data["c"])) == {value}


def test_metadata_agrees_with_the_read(tmp_path):
    path = tmp_path / "a.vtpc"
    mio.write(path, _mesh())
    meta, mesh = mio.read_metadata(path), mio.read(path)
    assert meta["format"] == "vtpc"
    assert {(r["name"], r["kind"], r["num_entries"]) for r in meta["regions"]} == {
        (r.name, r.kind, len(r.entries)) for r in mesh.regions
    }
    assert meta["num_points"] == len(mesh.points)


@pytest.mark.parametrize(
    "old, new, match",
    [
        ("vtkPartitionedDataSetCollection", "vtkPartitionedDataSet", "Expected type"),
        ("pdc/ball.vtp", "pdc/lost.vtp", "does not exist"),
        ("pdc/ball.vtp", "pdc.vtpc", "unsupported piece"),  # itself
        ('encoding="base64">\n', 'encoding="base64">AAAA', "DataAssembly"),
    ],
)
def test_malformed(tmp_path, engine, old, new, match):
    path = _vtk_file(tmp_path)
    path.write_text(path.read_text().replace(old, new))
    with pytest.raises(ReadError, match=match):
        engine[0](path)


def test_a_deep_assembly_is_refused(tmp_path, engine):
    tree = "<a>" * 5000 + "</a>" * 5000
    with pytest.raises(ReadError, match="nested deeper"):
        engine[0](_vtk_file(tmp_path, tree))


def test_an_unknown_dataset_is_a_warning(tmp_path, engine, capfd):
    mesh = engine[0](_vtk_file(tmp_path, '<A><b><dataset id="9"/></b></A>'))
    assert "meshio++: vtpc: assembly node 'b' lists dataset 9" in capfd.readouterr().err
    assert {r.name for r in mesh.regions} == {"steel", "ball skin", "group", "empty"}


# --------------------------------------------------------------------------- #
# gated: VTK reads what we write, and we read what it writes                  #
# --------------------------------------------------------------------------- #
def test_vtk_reads_it(tmp_path, engine):
    pytest.importorskip("vtk")
    from vtkmodules.vtkCommonDataModel import vtkCompositeDataSet
    from vtkmodules.vtkIOXML import (
        vtkXMLPartitionedDataSetCollectionReader,
        vtkXMLPartitionedDataSetReader,
    )

    mesh = _mesh()
    mesh.cell_data["partition:part"] = [np.array([0, 0, 1, 1]), np.array([0, 1, 0, 1])]
    path = tmp_path / "a.vtpc"
    engine[1](path, mesh)
    reader = vtkXMLPartitionedDataSetCollectionReader()
    reader.SetFileName(str(path))
    reader.Update()
    assert reader.GetErrorCode() == 0
    out = reader.GetOutput()

    def ids(dataset):
        found = []
        for p in range(out.GetNumberOfPartitions(dataset)):
            array = out.GetPartition(dataset, p).GetCellData().GetArray("id")
            found += [int(array.GetValue(k)) for k in range(array.GetNumberOfTuples())]
        return found

    assert sorted(sum(map(ids, range(out.GetNumberOfPartitionedDataSets())), [])) == [
        *range(8)
    ]
    tree = out.GetDataAssembly()
    expected = _by_id(mesh)
    for name in ("Model/solid", "Model/solid/left half", "Model/skin", "probe <&>"):
        nodes = [_vtpc._node_name(s) for s in name.split("/")]
        node = tree.GetFirstNodeByPath("/Regions/" + "/".join(nodes))
        assert tree.GetAttributeOrDefault(node, "label", "") == name.split("/")[-1]
        datasets = tree.GetDataSetIndices(node, False)
        assert sorted(sum(map(ids, datasets), [])) == expected[name]
    assert tree.GetFirstNodeByPath("/Regions/Model/spare") > 0
    names = {
        out.GetMetaData(i).Get(vtkCompositeDataSet.NAME())
        for i in range(out.GetNumberOfPartitionedDataSets())
    }
    assert names == {"left half", "probe <&>", "solid", "skin"}

    (mio.vtpd if engine[0] is mio.vtpc.read else mio.vtpd._vtpd).write(
        tmp_path / "a.vtpd", mesh
    )
    reader = vtkXMLPartitionedDataSetReader()
    reader.SetFileName(str(tmp_path / "a.vtpd"))
    reader.Update()
    assert reader.GetErrorCode() == 0
    assert reader.GetOutput().GetNumberOfCells() == 8


def test_we_read_what_vtk_writes(tmp_path, engine):
    pytest.importorskip("vtk")
    from vtkmodules.vtkIOParallelXML import vtkXMLPartitionedDataSetCollectionWriter
    from vtkmodules.vtkIOXML import vtkXMLPartitionedDataSetCollectionReader

    mesh = _mesh()
    _vtpc.write(tmp_path / "a.vtpc", mesh)
    reader = vtkXMLPartitionedDataSetCollectionReader()
    reader.SetFileName(str(tmp_path / "a.vtpc"))
    writer = vtkXMLPartitionedDataSetCollectionWriter()
    writer.SetInputConnection(reader.GetOutputPort())
    writer.SetFileName(str(tmp_path / "vtk.vtpc"))
    assert writer.Write() == 1
    back = engine[0](tmp_path / "vtk.vtpc")
    assert _by_id(back) == _by_id(mesh)
