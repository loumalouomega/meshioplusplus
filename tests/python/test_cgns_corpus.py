"""CGNS files written by other programs (tests/python/meshes/cgns_vtk): structured
zones with boundary conditions on faces, MIXED sections, NGON_n with ParentElements
and the ADF container; and the parts of the format those files do not hold, hand-built.
"""

import collections
import pathlib
import warnings

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core
from meshioplusplus._exceptions import ReadError
from meshioplusplus._facets import facet_nodes
from meshioplusplus.cgns import _cgns

h5py = pytest.importorskip("h5py")

_HAS_HDF5 = getattr(_core, "__has_hdf5__", False)
_HAS_CGNSLIB = getattr(_core, "__has_cgnslib__", False)
FIXTURES = pathlib.Path(__file__).parent / "meshes" / "cgns_vtk"

needs_core = pytest.mark.skipif(not _HAS_HDF5, reason="needs the HDF5-enabled core")
ENGINES = [
    pytest.param(_cgns.read, id="python"),
    pytest.param(
        lambda path, **kwargs: _core.cgns_read(str(path), **kwargs),
        id="core",
        marks=needs_core,
    ),
]
WRITERS = [
    pytest.param(_cgns.write, id="python"),
    pytest.param(
        lambda path, mesh: _core.cgns_write(str(path), mesh, -1),
        id="core",
        marks=needs_core,
    ),
]


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


def _regions(mesh):
    return {
        (r.name, r.kind): np.sort(np.asarray(r.entries), axis=0) for r in mesh.regions
    }


def _bc_type(mesh, name):
    return bytes(np.asarray(mesh.field_data[f"cgns:bc_type:{name}"])).decode()


def _facet_points(mesh, name):
    """The points of each facet of a side region."""
    region = next(r for r in mesh.regions if r.name == name and r.kind == "side")
    return [np.array(facet_nodes(mesh, c, f)[1]) for c, f in np.asarray(region.entries)]


# --- the fixtures ---------------------------------------------------------


@pytest.mark.parametrize("read", ENGINES)
def test_boundary_conditions_of_a_structured_zone(read):
    mesh = read(FIXTURES / "bc_struct.cgns")
    assert len(mesh.points) == 125
    assert [(b.type, len(b.data)) for b in mesh.cells] == [("hexahedron", 64)]
    sizes = {key: len(entries) for key, entries in _regions(mesh).items()}
    assert sizes == {
        ("side_mixed", "side"): 16,
        ("partial_side", "side"): 2,
        ("volumic_bc", "point"): 16,
        ("CUBE", "cell"): 64,
    }
    # A side region's facets lie in one plane, the one its PointRange holds.
    for name, count in (("side_mixed", 25), ("partial_side", 6)):
        points = np.unique(np.concatenate(_facet_points(mesh, name)))
        assert len(points) == count
        spans = np.ptp(mesh.points[points], axis=0)
        assert np.isclose(spans, 0).sum() == 1


@pytest.mark.parametrize("read", ENGINES)
def test_boundary_condition_sets_of_a_structured_zone(read):
    mesh = read(FIXTURES / "BCDirichletStructured.cgns")
    regions = _regions(mesh)
    assert {key: len(e) for key, e in regions.items()} == {
        ("BC1", "side"): 16,
        ("BC2", "side"): 16,
    }
    assert len(np.unique(np.concatenate(_facet_points(mesh, "BC1")))) == 25


@pytest.mark.parametrize("read", ENGINES)
def test_boundary_conditions_on_the_elements_of_a_surface(read):
    mesh = read(FIXTURES / "BCNeumannUnstructured.cgns")
    regions = _regions(mesh)
    assert {key: len(e) for key, e in regions.items()} == {
        ("Bottom", "cell"): 1,
        ("ThreeSides", "cell"): 3,
    }
    assert _bc_type(mesh, "Bottom") == "BCNeumann"


@pytest.mark.parametrize("read", ENGINES)
def test_mixed_sections_become_a_block_per_type(read):
    path = FIXTURES / "Example_mixed_hdf5.cgns"
    surface, volume = read(path), read(path, piece=1)
    assert sum(len(b.data) for b in surface.cells) == 24
    assert {b.type for b in surface.cells} == {"quad"}
    assert [(b.type, len(b.data)) for b in volume.cells] == [("hexahedron", 7)]
    assert "Pressure" in surface.cell_data
    # The cells are right side out: the fixture's volumes are all positive.
    report = meshioplusplus.compute_stats(volume)
    assert report["signed_volume"] == pytest.approx(report["unsigned_volume"])
    assert report["signed_volume"] > 0


@pytest.mark.parametrize("read", ENGINES)
def test_a_base_is_a_piece(read):
    path = FIXTURES / "Example_mixed_hdf5.cgns"
    first, last = read(path, piece=0), read(path, piece=-1)
    assert first.cells[0].type == "quad"
    assert last.cells[0].type == "hexahedron"
    with pytest.raises(ReadError, match="out of range"):
        read(path, piece=2)


def test_the_generic_reader_takes_the_piece():
    mesh = meshioplusplus.read(FIXTURES / "Example_mixed_hdf5.cgns", piece=1)
    assert mesh.cells[0].type == "hexahedron"


@needs_core
def test_an_adf_file_reads_as_its_hdf5_conversion():
    path = FIXTURES / "Example_mixed.cgns"
    if not _HAS_CGNSLIB:
        with pytest.raises(ReadError, match="ADF.*MESHIOPLUSPLUS_WITH_CGNSLIB"):
            meshioplusplus.cgns.read(path)
        return
    for piece in (0, 1):
        got = meshioplusplus.cgns.read(path, piece=piece)
        want = meshioplusplus.cgns.read(
            FIXTURES / "Example_mixed_hdf5.cgns", piece=piece
        )
        np.testing.assert_array_equal(got.points, want.points)
        assert [b.type for b in got.cells] == [b.type for b in want.cells]
        for a, b in zip(got.cells, want.cells):
            np.testing.assert_array_equal(a.data, b.data)
        assert set(got.cell_data) == set(want.cell_data)


@needs_core
def test_cells_come_from_the_parents_of_the_faces():
    path = FIXTURES / "Example_ngon_pe.cgns"
    mesh = meshioplusplus.cgns.read(path)
    counts = collections.Counter()
    for block in mesh.cells:
        counts[block.type] += len(block.data)
    assert counts == {"polyhedron8": 5, "polyhedron10": 2}
    # Watertight, outward cells: their volumes add up to the domain's.
    twin = meshioplusplus.cgns.read(FIXTURES / "Example_mixed_hdf5.cgns", piece=1)
    np.testing.assert_allclose(
        meshioplusplus.compute_stats(mesh)["signed_volume"],
        meshioplusplus.compute_stats(twin)["signed_volume"],
        rtol=1e-6,
    )


def test_counts_agree_with_the_reader_of_vtk():
    reader_module = pytest.importorskip("vtkmodules.vtkIOCGNSReader")
    reader = reader_module.vtkCGNSReader()
    reader.SetFileName(str(FIXTURES / "bc_struct.cgns"))
    reader.UpdateInformation()
    reader.EnableAllBases()
    reader.LoadBndPatchOn()
    reader.Update()
    zone = reader.GetOutput().GetBlock(0).GetBlock(0)
    inside, patches = zone.GetBlock(0), zone.GetBlock(1)
    vtk_cells = sorted(
        patches.GetBlock(i).GetNumberOfCells()
        for i in range(patches.GetNumberOfBlocks())
        if patches.GetBlock(i).GetCellType(0) == 9
    )
    mesh = meshioplusplus.cgns.read(FIXTURES / "bc_struct.cgns")
    assert inside.GetNumberOfCells() == len(mesh.cells[0].data)
    ours = sorted(len(r.entries) for r in mesh.regions if r.kind == "side")
    assert ours == vtk_cells


# --- hand-built files -----------------------------------------------------


def _node(parent, name, label, kind, data=None):
    node = _cgns._create_group(parent, name)
    _cgns._write_node_attrs(node, name, label, kind)
    if data is not None:
        node.create_dataset(" data", data=data)
    return node


def _lattice(path, shape=(4, 3, 2)):
    """A structured zone of `shape` points, coordinates the lattice's own indices."""
    ni, nj, nk = shape
    with h5py.File(path, "w") as f:
        base = _node(f, "Base", "CGNSBase_t", "I4", np.array([3, 3], dtype="<i4"))
        size = np.array([[ni, nj, nk], [ni - 1, nj - 1, nk - 1], [0, 0, 0]], "<i4")
        zone = _node(base, "Zone", "Zone_t", "I4", size)
        _cgns._c1_node(zone, "ZoneType", "ZoneType_t", "Structured")
        grid = _node(zone, "GridCoordinates", "GridCoordinates_t", "MT")
        k, j, i = np.meshgrid(range(nk), range(nj), range(ni), indexing="ij")
        for name, values in (("X", i), ("Y", j), ("Z", k)):
            _node(grid, f"Coordinate{name}", "DataArray_t", "R8", values * 1.0)


def _add_bc(path, name, lo, hi, location=None, zone="Base/Zone"):
    with h5py.File(path, "r+") as f:
        zone = f[zone]
        bcs = (
            zone["ZoneBC"]
            if "ZoneBC" in zone
            else _node(zone, "ZoneBC", "ZoneBC_t", "MT")
        )
        bc = _cgns._c1_node(bcs, name, "BC_t", "BCWall")
        # SIDS: the first corner, then the second, one row each.
        _node(bc, "PointRange", "IndexRange_t", "I4", np.array([lo, hi], dtype="<i4"))
        if location:
            _cgns._c1_node(bc, "GridLocation", "GridLocation_t", location)


@pytest.mark.parametrize("read", ENGINES)
@pytest.mark.parametrize(
    "lo, hi, location, axis, at, count",
    [
        ((1, 1, 1), (1, 3, 2), None, 0, 0, 2),
        ((4, 1, 1), (4, 3, 2), "Vertex", 0, 3, 2),
        ((4, 3, 2), (4, 1, 1), None, 0, 3, 2),  # from the far corner back
        ((1, 3, 1), (4, 3, 2), None, 1, 2, 3),
        ((1, 1, 2), (4, 3, 2), None, 2, 1, 6),
        ((4, 1, 1), (4, 2, 1), "IFaceCenter", 0, 3, 2),
        ((1, 3, 1), (3, 3, 1), "JFaceCenter", 1, 2, 3),
        ((1, 1, 1), (3, 2, 1), "KFaceCenter", 2, 0, 6),
        ((2, 1, 1), (3, 3, 1), None, 2, 0, 2),  # part of a face
    ],
)
def test_a_point_range_on_a_side_is_its_facets(
    tmp_path, read, lo, hi, location, axis, at, count
):
    path = tmp_path / "s.cgns"
    _lattice(path)
    _add_bc(path, "wall", lo, hi, location)
    mesh = read(path)
    assert [(r.name, r.kind) for r in mesh.regions] == [("wall", "side")]
    facets = _facet_points(mesh, "wall")
    assert len(facets) == count
    for facet in facets:
        assert np.all(mesh.points[facet][:, axis] == at)
    assert _bc_type(mesh, "wall") == "BCWall"


@pytest.mark.parametrize("read", ENGINES)
def test_a_point_range_of_a_volume_or_a_line_stays_points(tmp_path, read):
    path = tmp_path / "s.cgns"
    _lattice(path, (4, 3, 3))
    _add_bc(path, "volume", (1, 1, 1), (2, 2, 2))
    _add_bc(path, "line", (1, 1, 1), (4, 1, 1))
    _add_bc(path, "cells", (1, 1, 1), (3, 1, 2), "CellCenter")
    regions = _regions(read(path))
    assert regions[("volume", "point")].tolist() == [0, 1, 4, 5, 12, 13, 16, 17]
    assert regions[("line", "point")].tolist() == [0, 1, 2, 3]
    assert regions[("cells", "cell")].tolist() == [0, 1, 2, 6, 7, 8]


@pytest.mark.parametrize("read", ENGINES)
def test_a_range_past_the_zone_is_refused(tmp_path, read):
    # 8e27 entries: counted, never visited.
    path = tmp_path / "s.cgns"
    _lattice(path)
    top = 2_000_000_000
    _add_bc(path, "huge", (1, 1, 1), (top, top, top))
    with pytest.raises(ReadError, match="does not have"):
        read(path)


@pytest.mark.parametrize("read", ENGINES)
def test_coordinates_of_another_name_and_their_rind(tmp_path, read):
    path = tmp_path / "s.cgns"
    _lattice(path, (3, 3, 2))
    with h5py.File(path, "r+") as f:
        zone = f["Base/Zone"]
        zone.move("GridCoordinates", "Grid#1")
        grid = zone["Grid#1"]
        del grid.attrs["name"]
        _cgns._write_attr_str(grid, "name", "Grid#1", 33)
        _node(grid, "Rind", "Rind_t", "I4", np.array([1, 0, 0, 1, 0, 0], "<i4"))
        for name in ("X", "Y", "Z"):
            values = grid[f"Coordinate{name}"][" data"][...]
            padded = np.full((2, 4, 4), -9.0)
            padded[:, :3, 1:] = values
            del grid[f"Coordinate{name}"][" data"]
            grid[f"Coordinate{name}"].create_dataset(" data", data=padded)
    mesh = read(path)
    assert len(mesh.points) == 18
    assert mesh.points.min() == 0
    assert mesh.points[1].tolist() == [1.0, 0.0, 0.0]


@pytest.mark.parametrize("read", ENGINES)
def test_a_mixed_section_keeps_its_element_numbers(tmp_path, read):
    # A tetrahedron, a pyramid and a tetrahedron in one MIXED section, with a value each
    # and a boundary condition over the elements 2 and 3.
    path = tmp_path / "m.cgns"
    points = np.array(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]], float
    )
    meshioplusplus.cgns.write(
        path, meshioplusplus.Mesh(points, [("tetra", [[0, 1, 3, 4]])])
    )
    with h5py.File(path, "r+") as f:
        zone = f["Base/Zone1"]
        zone[" data"][...] = np.array([[6], [3], [0]])
        section = next(
            zone[n]
            for n in zone
            if _cgns._read_attr_str(zone[n], "label") == "Elements_t"
        )
        section[" data"][...] = [20, 0]  # MIXED
        section["ElementRange"][" data"][...] = [1, 3]
        del section["ElementConnectivity"][" data"]
        section["ElementConnectivity"].create_dataset(
            " data",
            data=np.array([10, 1, 2, 4, 5, 12, 1, 2, 3, 4, 5, 10, 1, 4, 2, 6], "<i8"),
        )
        _node(
            section,
            "ElementStartOffset",
            "DataArray_t",
            "I8",
            np.array([0, 5, 11, 16], "<i8"),
        )
        solution = _node(zone, "Solution", "FlowSolution_t", "MT")
        _cgns._c1_node(solution, "GridLocation", "GridLocation_t", "CellCenter")
        _node(solution, "p", "DataArray_t", "R8", np.array([1.0, 2.0, 3.0]))
        bcs = _node(zone, "ZoneBC", "ZoneBC_t", "MT")
        bc = _cgns._c1_node(bcs, "some", "BC_t", "BCGeneral")
        _node(bc, "ElementRange", "IndexRange_t", "I4", np.array([[2, 3]], "<i4"))
    mesh = read(path)
    assert [(b.type, len(b.data)) for b in mesh.cells] == [("tetra", 2), ("pyramid", 1)]
    assert [v.tolist() for v in mesh.cell_data["p"]] == [[1.0, 3.0], [2.0]]
    assert mesh.cells[0].data.tolist() == [[0, 1, 3, 4], [0, 3, 1, 5]]
    assert _regions(mesh)[("some", "cell")].tolist() == [1, 2]


# --- writing --------------------------------------------------------------


def _with_sides(mesh, name, entries, bc_type="BCWall"):
    mesh.regions.append(
        meshioplusplus.Region(name, "side", np.asarray(entries, dtype=np.int64))
    )
    mesh.field_data[f"cgns:bc_type:{name}"] = np.frombuffer(
        bc_type.encode(), dtype=np.uint8
    )
    return mesh


@pytest.mark.parametrize("write", WRITERS)
@pytest.mark.parametrize("read", ENGINES)
def test_a_side_boundary_condition_is_written_as_the_points_of_its_facets(
    tmp_path, write, read
):
    path = tmp_path / "s.cgns"
    _lattice(path)
    _add_bc(path, "wall", (1, 1, 1), (1, 3, 2))
    mesh = _cgns.read(path)
    out = tmp_path / "out.cgns"
    write(out, mesh)
    back = read(out)
    wanted = np.flatnonzero(mesh.points[:, 0] == 0).tolist()
    assert _regions(back)[("wall", "point")].tolist() == wanted
    assert _bc_type(back, "wall") == "BCWall"


@needs_core
def test_a_side_boundary_condition_of_polyhedra_is_kept(tmp_path):
    points = np.array(
        [[x, y, z] for z in (0, 1) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))], float
    )
    faces = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [2, 3, 7, 6],
        [1, 2, 6, 5],
        [0, 4, 7, 3],
    ]
    mesh = _with_sides(
        meshioplusplus.Mesh(points, [("polyhedron8", [faces])]),
        "wall",
        [[0, 1], [0, 4]],
    )
    path = tmp_path / "p.cgns"
    meshioplusplus.cgns.write(path, mesh)
    back = meshioplusplus.cgns.read(path)
    got = {
        tuple(sorted(np.asarray(back.cells[0].data[c][f]).tolist()))
        for c, f in _regions(back)[("wall", "side")]
    }
    assert got == {(4, 5, 6, 7), (1, 2, 5, 6)}


@pytest.mark.parametrize("write", WRITERS)
@pytest.mark.parametrize("read", ENGINES)
def test_data_of_facets_and_edges_round_trips(tmp_path, write, read):
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    mesh = meshioplusplus.Mesh(
        points,
        [
            ("tetra", [[0, 1, 2, 3]]),
            ("triangle", [[0, 2, 1], [0, 1, 3]]),
            ("line", [[0, 1]]),
        ],
        cell_data={"q": [[5.0], [6.0, 7.0], [8.0]]},
    )
    path = tmp_path / "f.cgns"
    write(path, mesh)
    back = read(path)
    by_type = {b.type: v for b, v in zip(back.cells, back.cell_data["q"])}
    assert by_type["tetra"].tolist() == [5.0]
    assert by_type["triangle"].tolist() == [6.0, 7.0]
    assert by_type["line"].tolist() == [8.0]
    # cgnslib opens no file with a FlowSolution_t of faces: they are subregions.
    with h5py.File(path, "r") as f:
        zone = f["Base/Zone1"]
        labels = {n: _cgns._read_attr_str(zone[n], "label") for n in zone}
        assert labels["FaceData"] == labels["EdgeData"] == "ZoneSubRegion_t"


@needs_core
def test_faces_with_their_lengths_inline(tmp_path):
    # CGNS before 4.0 has no ElementStartOffset: each row starts with its length.
    points = np.array(
        [[x, y, z] for z in (0, 1) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))], float
    )
    faces = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [2, 3, 7, 6],
        [1, 2, 6, 5],
        [0, 4, 7, 3],
    ]
    path = tmp_path / "old.cgns"
    meshioplusplus.cgns.write(
        path, meshioplusplus.Mesh(points, [("polyhedron8", [faces])])
    )
    want = meshioplusplus.cgns.read(path)
    with h5py.File(path, "r+") as f:
        f["CGNSLibraryVersion/ data"][...] = 3.1
        zone = f["Base/Zone1"]
        rewritten = 0
        for name in zone:
            if "ElementStartOffset" not in zone[name]:
                continue
            section = zone[name]
            offsets = section["ElementStartOffset/ data"][...]
            flat = section["ElementConnectivity/ data"][...]
            rows = [flat[a:b] for a, b in zip(offsets, offsets[1:])]
            del section["ElementStartOffset"]
            del section["ElementConnectivity/ data"]
            section["ElementConnectivity"].create_dataset(
                " data", data=np.concatenate([[len(r), *r] for r in rows])
            )
            rewritten += 1
        assert rewritten == 2
    got = meshioplusplus.cgns.read(path)
    assert [[list(f) for f in c] for c in got.cells[0].data] == [
        [list(f) for f in c] for c in want.cells[0].data
    ]


@pytest.mark.parametrize("read", ENGINES)
def test_a_welded_interface(tmp_path, read):
    """The zones of a file stay apart; ``clean(weld=True)`` merges the points they
    share."""
    path = tmp_path / "two.cgns"
    _lattice(path, (3, 3, 2))
    with h5py.File(path, "r+") as f:
        base = f["Base"]
        base.copy("Zone", "Zone2")
        zone = base["Zone2"]
        del zone.attrs["name"]
        _cgns._write_attr_str(zone, "name", "Zone2", 33)
        zone["GridCoordinates/CoordinateX/ data"][...] += 2.0
    mesh = read(path)
    assert len(mesh.points) == 36
    welded = meshioplusplus.clean(mesh, weld=True)
    assert len(welded.points) == 30
    assert sum(len(b.data) for b in welded.cells) == 8
    assert len(meshioplusplus.extract_surface(welded).cells[0].data) == 28
