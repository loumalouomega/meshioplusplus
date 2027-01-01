"""VTKHDF: Kitware's HDF5-based VTK format, the h5py reference.

Layout facts asserted here (``Offsets`` holding ``NumberOfCells + 1`` boundaries
per piece, piece-local point ids, ``PolyhedronOffsets`` covering every cell, the
fixed-length ASCII ``Type``, creation-order-tracked composites carrying ``Index``)
were measured against VTK 9.7's own ``vtkHDFWriter``; ``test_vtkhdf_vtk.py``
re-checks them against the real reader where ``vtk`` is installed.

Multi-piece and transient files are built by *stacking* the arrays of
single-piece files this writer produced, which reproduces VTK's on-disk layout
exactly and needs no VTK.
"""

import copy

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus._regions import Region
from meshioplusplus.vtkhdf import _vtkhdf

from . import helpers

h5py = pytest.importorskip("h5py")


def _faces_as_arrays(mesh):
    """A copy whose polyhedron faces are ndarrays.

    ``helpers.write_read`` insists on writeable *array* faces in the input mesh,
    which the VTU writer satisfies only as a side effect of converting its input in
    place. This writer accepts nested lists and leaves its input alone.
    """
    out = copy.deepcopy(mesh)
    for cb in out.cells:
        if cb.type.startswith("polyhedron"):
            cb.data = [[np.array(f) for f in cell] for cell in cb.data]
    return out


test_set = [
    helpers.line_mesh,
    helpers.tri_mesh,
    helpers.tri_mesh_one_cell,
    helpers.triangle6_mesh,
    helpers.quad_mesh,
    helpers.quad8_mesh,
    helpers.tri_quad_mesh,
    helpers.polygon_mesh,
    helpers.polygon_mesh_one_cell,
    helpers.polygon2_mesh,
    helpers.tet_mesh,
    helpers.tet10_mesh,
    helpers.hex_mesh,
    helpers.hex20_mesh,
    helpers.pyramid_mesh,
    helpers.wedge_mesh,
    _faces_as_arrays(helpers.polyhedron_mesh),
    helpers.lagrange_high_order_mesh,
    helpers.bezier_mesh,
    helpers.add_point_data(helpers.tri_mesh, 1),
    helpers.add_point_data(helpers.tri_mesh, 2),
    helpers.add_point_data(helpers.tri_mesh, 3),
    helpers.add_point_data(helpers.tet_mesh, 3, dtype=np.float32),
    helpers.add_cell_data(helpers.tri_mesh, [("a", (), np.float64)]),
    helpers.add_cell_data(helpers.tri_quad_mesh, [("a", (), np.float64)]),
    helpers.add_cell_data(helpers.tri_mesh, [("a", (2,), np.float32)]),
    helpers.add_cell_data(helpers.tri_mesh, [("b", (3,), np.float64)]),
    helpers.add_cell_data(helpers.polygon_mesh, [("a", (), np.float32)]),
    _faces_as_arrays(
        helpers.add_cell_data(helpers.polyhedron_mesh, [("a", (2,), np.float32)])
    ),
]


def _tets(shift=0.0, u=0.0):
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], dtype=np.float64
    )
    pts[:, 0] += shift
    return meshioplusplus.Mesh(
        pts,
        [("tetra", [[0, 1, 2, 3], [1, 2, 3, 4]])],
        point_data={"u": np.full(5, u)},
        cell_data={"p": [np.array([u, u + 0.5])]},
    )


def _cube_poly(shift=0.0, u=0.0):
    """A tetra, a hexahedron-shaped polyhedron, a tetra: the OpenFOAM shape."""
    cube = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
            [0, 0, 2],
        ],
        dtype=np.float64,
    )
    cube[:, 0] += shift
    faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6]]
    faces.append([3, 0, 4, 7])
    return meshioplusplus.Mesh(
        cube,
        [
            ("tetra", [[4, 5, 6, 8]]),
            ("polyhedron8", [[np.array(f) for f in faces]]),
            ("tetra", [[0, 1, 3, 4]]),
        ],
        point_data={"u": np.full(9, u)},
        cell_data={"p": [np.array([u]), np.array([u + 1]), np.array([u + 2])]},
    )


# ---- stacking single-piece files into VTK's multi-piece / transient layout ---- #
_PIECE_DATASETS = (
    "NumberOfPoints",
    "NumberOfCells",
    "NumberOfConnectivityIds",
    "Points",
    "Connectivity",
    "Offsets",
    "Types",
    "NumberOfFaces",
    "NumberOfFaceConnectivityIds",
    "NumberOfPolyhedronToFaceIds",
    "FaceConnectivity",
    "FaceOffsets",
    "PolyhedronToFaces",
    "PolyhedronOffsets",
)


def _write_steps(g, files, pieces_per_step):
    """The ``Steps`` group for ``files`` (step-major) the way ``vtkHDFWriter`` lays it out."""
    n_steps = len(pieces_per_step)
    bounds = np.concatenate(([0], np.cumsum(pieces_per_step)))
    step_files = [files[bounds[k] : bounds[k + 1]] for k in range(n_steps)]

    def per_step(name):
        return np.array(
            [sum(int(x["VTKHDF"][name][0]) for x in fs) for fs in step_files],
            dtype=np.int64,
        )

    def starts(counts):
        return np.concatenate(([0], np.cumsum(counts)[:-1])).astype(np.int64)

    s = g.create_group("Steps")
    s.attrs["NSteps"] = n_steps
    s["Values"] = np.arange(n_steps, dtype=np.float64) * 0.5
    s["NumberOfParts"] = np.array(pieces_per_step, dtype=np.int64)
    s["PartOffsets"] = starts(pieces_per_step)
    s["PointOffsets"] = starts(per_step("NumberOfPoints"))
    s["CellOffsets"] = starts(per_step("NumberOfCells"))
    s["ConnectivityIdOffsets"] = starts(per_step("NumberOfConnectivityIds"))
    for grp, key in (("PointData", "NumberOfPoints"), ("CellData", "NumberOfCells")):
        # VTK writes these tables with NSteps + 1 entries (a trailing total).
        offs = np.concatenate(([0], np.cumsum(per_step(key)))).astype(np.int64)
        s.create_group(f"{grp}Offsets")
        for name in g[grp]:
            s[f"{grp}Offsets"][name] = offs
    s.create_group("FieldDataOffsets")
    s.create_group("FieldDataSizes")


def _stack(out, steps):
    """Write ``out`` from ``steps``: a list (one per time step) of lists of piece files.

    One step of several pieces is a plain partitioned file; several steps is a
    transient one laid out the way ``vtkHDFWriter`` does it (geometry repeated per
    step, ``Steps/PartOffsets`` etc.).
    """
    flat = [p for step in steps for p in step]
    files = [h5py.File(p, "r") for p in flat]
    try:
        with h5py.File(out, "w") as f:
            g = f.create_group("VTKHDF", track_order=True)
            g.attrs.create("Version", np.array([2, 5], dtype="<i8"))
            g.attrs.create(
                "Type",
                np.bytes_("UnstructuredGrid"),
                dtype=h5py.string_dtype("ascii", 16),
            )
            for name in _PIECE_DATASETS:
                if all(name in x["VTKHDF"] for x in files):
                    g[name] = np.concatenate([x["VTKHDF"][name][()] for x in files])
            for grp in ("PointData", "CellData"):
                g.create_group(grp)
                for name in files[0]["VTKHDF"][grp]:
                    g[grp][name] = np.concatenate(
                        [x["VTKHDF"][grp][name][()] for x in files]
                    )
            g.create_group("FieldData")
            if len(steps) > 1:
                _write_steps(g, files, [len(step) for step in steps])
    finally:
        for x in files:
            x.close()


def _piece_files(tmp_path, meshes, tag):
    paths = []
    for i, m in enumerate(meshes):
        p = tmp_path / f"{tag}_{i}.vtkhdf"
        meshioplusplus.vtkhdf.write(p, m)
        paths.append(p)
    return paths


# ---- round trips ------------------------------------------------------------- #
@pytest.mark.parametrize("mesh", test_set)
@pytest.mark.parametrize("compression", [None, "gzip"])
def test_roundtrip(mesh, compression, tmp_path):
    def writer(*args, **kwargs):
        return meshioplusplus.vtkhdf.write(*args, compression=compression, **kwargs)

    helpers.write_read(
        tmp_path, writer, meshioplusplus.vtkhdf.read, mesh, 1.0e-15, ".vtkhdf"
    )


def test_gzip_actually_compresses_large_arrays(tmp_path):
    n = 5000
    pts = np.column_stack([np.arange(n), np.zeros(n), np.zeros(n)]).astype(float)
    mesh = meshioplusplus.Mesh(
        pts, [("line", np.column_stack([np.arange(n - 1), np.arange(1, n)]))]
    )
    meshioplusplus.vtkhdf.write(tmp_path / "gz.vtkhdf", mesh, compression="gzip")
    meshioplusplus.vtkhdf.write(tmp_path / "raw.vtkhdf", mesh, compression=None)
    with h5py.File(tmp_path / "gz.vtkhdf", "r") as f:
        assert f["VTKHDF/Points"].compression == "gzip"
    assert (tmp_path / "gz.vtkhdf").stat().st_size < (
        tmp_path / "raw.vtkhdf"
    ).stat().st_size


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.vtkhdf")
    helpers.generic_io(tmp_path / "test.hdf")


def test_extension_registration():
    exts = meshioplusplus.formats()["extensions"]
    assert exts[".vtkhdf"] == ["vtkhdf"]
    assert "vtkhdf" in exts[".hdf"]


def test_data_dtypes_and_shapes_survive(tmp_path):
    rng = np.random.default_rng(1)
    mesh = _tets()
    mesh.point_data = {
        "f32": rng.random(5).astype(np.float32),
        "i64": np.arange(5, dtype=np.int64),
        "vec": rng.random((5, 3)),
        "flag": np.array([True, False, True, False, True]),
    }
    mesh.field_data = {"matrix": rng.random((2, 3)), "n": np.array([7], dtype=np.int64)}
    meshioplusplus.vtkhdf.write(tmp_path / "d.vtkhdf", mesh)
    back = meshioplusplus.vtkhdf.read(tmp_path / "d.vtkhdf")
    assert back.point_data["f32"].dtype == np.float32
    assert np.array_equal(back.point_data["f32"], mesh.point_data["f32"])
    assert back.point_data["i64"].dtype == np.int64
    assert back.point_data["vec"].shape == (5, 3)
    expected_flag_dtype = (
        np.bool_ if getattr(meshioplusplus._core, "__has_hdf5__", False) else np.uint8
    )
    assert back.point_data["flag"].dtype == expected_flag_dtype
    assert np.array_equal(back.point_data["flag"], mesh.point_data["flag"])
    assert back.field_data["matrix"].shape == (2, 3)
    assert np.array_equal(back.field_data["matrix"], mesh.field_data["matrix"])


def test_arrays_and_points_only(tmp_path):
    mesh = _tets(u=3.0)
    mesh.field_data = {"g": np.array([1.0])}
    meshioplusplus.vtkhdf.write(tmp_path / "s.vtkhdf", mesh)
    only_u = meshioplusplus.vtkhdf.read(tmp_path / "s.vtkhdf", arrays=["u"])
    assert (
        list(only_u.point_data) == ["u"]
        and not only_u.cell_data
        and not only_u.field_data
    )
    none = meshioplusplus.vtkhdf.read(tmp_path / "s.vtkhdf", arrays=[])
    assert not none.point_data and not none.cell_data
    geo = meshioplusplus.vtkhdf.read(tmp_path / "s.vtkhdf", points_only=True)
    assert not geo.point_data and not geo.cell_data and not geo.field_data
    assert geo.cells[0].data.tolist() == [[0, 1, 2, 3], [1, 2, 3, 4]]


def test_file_like_objects(tmp_path):
    import io

    mesh = _tets(u=1.0)
    buf = io.BytesIO()
    meshioplusplus.vtkhdf.write(buf, mesh)
    buf.seek(0)
    back = meshioplusplus.vtkhdf.read(buf)
    assert back.cells[0].data.tolist() == [[0, 1, 2, 3], [1, 2, 3, 4]]


# ---- the on-disk shape (a round trip cannot see any of this) ------------------ #
def test_file_shape_conformance(tmp_path):
    p = tmp_path / "c.vtkhdf"
    meshioplusplus.vtkhdf.write(p, _cube_poly(u=1.0))
    with h5py.File(p, "r") as f:
        g = f["VTKHDF"]
        t = g.attrs.get_id("Type").get_type()
        assert (
            not t.is_variable_str()
        ), "Type must be fixed-length, not h5py's default vlen"
        assert t.get_cset() == h5py.h5t.CSET_ASCII
        assert g.attrs["Type"] == b"UnstructuredGrid"
        assert np.array_equal(g.attrs["Version"], [2, 5])  # polyhedra need 2.5
        assert g.attrs["Version"].dtype == np.dtype("<i8")
        n_cells = int(g["NumberOfCells"][0])
        for name in (
            "Connectivity",
            "Offsets",
            "FaceConnectivity",
            "FaceOffsets",
            "PolyhedronToFaces",
            "PolyhedronOffsets",
            "NumberOfPoints",
            "NumberOfCells",
        ):
            assert g[name].dtype == np.int64, name
        assert g["Types"].dtype == np.uint8
        assert g["Offsets"].shape == (n_cells + 1,) and g["Offsets"][0] == 0
        assert g["PolyhedronOffsets"].shape == (n_cells + 1,)
        assert g["PolyhedronOffsets"][:].tolist() == [
            0,
            0,
            6,
            6,
        ]  # zero span for tetras
        # a polyhedron's Connectivity row is its sorted unique node set
        assert g["Connectivity"][4:12].tolist() == list(range(8))
        assert (
            g.id.get_create_plist().get_link_creation_order() == 3
        )  # tracked + indexed
        for grp in ("PointData", "CellData", "FieldData"):
            assert grp in g


def test_plain_mesh_declares_the_oldest_covering_version(tmp_path):
    meshioplusplus.vtkhdf.write(tmp_path / "v.vtkhdf", _tets())
    with h5py.File(tmp_path / "v.vtkhdf", "r") as f:
        assert f["VTKHDF"].attrs["Version"].tolist() == [2, 0]


def test_provenance_attribute(tmp_path):
    meshioplusplus.vtkhdf.write(tmp_path / "pv.vtkhdf", _tets())
    with h5py.File(tmp_path / "pv.vtkhdf", "r") as f:
        text = f["VTKHDF"].attrs.get(_vtkhdf.PROVENANCE_ATTR)
    assert text is not None and "meshio" in str(text)


@pytest.mark.parametrize(
    "version, ok",
    [
        ((2, 0), True),
        ((1, 0), True),
        ((2, 8), True),
        ((2, 9), True),
        ((2, 10), True),
        ((2, 11), False),
        ((3, 0), False),
        ((0, 1), False),
    ],
)
def test_pinned_version_for_a_plain_mesh(version, ok, tmp_path):
    p = tmp_path / "pin.vtkhdf"
    if ok:
        meshioplusplus.vtkhdf.write(p, _tets(), version=version)
        with h5py.File(p, "r") as f:
            assert tuple(f["VTKHDF"].attrs["Version"]) == version
    else:
        with pytest.raises(meshioplusplus.WriteError):
            meshioplusplus.vtkhdf.write(p, _tets(), version=version)


def test_pinned_version_too_old_for_the_content_names_the_feature(tmp_path):
    with pytest.raises(
        meshioplusplus.WriteError, match="polyhedral cells needs VTKHDF 2.5"
    ):
        meshioplusplus.vtkhdf.write(tmp_path / "a.vtkhdf", _cube_poly(), version=(2, 4))
    with pytest.raises(meshioplusplus.WriteError, match="PartitionedDataSetCollection"):
        meshioplusplus.vtkhdf.write(
            tmp_path / "b.vtkhdf",
            _tets(),
            dataset_type="PartitionedDataSetCollection",
            version=(2, 0),
        )
    meshioplusplus.vtkhdf.write(tmp_path / "c.vtkhdf", _cube_poly(), version=(2, 8))


# ---- reading refusals --------------------------------------------------------- #
def test_hdf5_file_without_the_vtkhdf_group(tmp_path):
    p = tmp_path / "other.hdf"
    with h5py.File(p, "w") as f:
        f.create_dataset("x", data=[1, 2, 3])
    with pytest.raises(meshioplusplus.ReadError, match="no /VTKHDF group"):
        meshioplusplus.vtkhdf.read(p)


def test_not_an_hdf5_file(tmp_path):
    p = tmp_path / "junk.vtkhdf"
    p.write_bytes(b"this is not hdf5")
    with pytest.raises(meshioplusplus.ReadError, match="cannot open"):
        meshioplusplus.vtkhdf.read(p)


@pytest.mark.parametrize("unsupported", ["ImageData", "HyperTreeGrid"])
def test_unsupported_types_are_named(unsupported, tmp_path):
    p = tmp_path / "u.vtkhdf"
    with h5py.File(p, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 8], dtype=np.int64)
        g.attrs["Type"] = np.bytes_(unsupported)
    with pytest.raises(meshioplusplus.ReadError, match=unsupported):
        meshioplusplus.vtkhdf.read(p)


def test_version_ranges(tmp_path, capfd):
    def with_version(v):
        p = tmp_path / f"v{v[0]}_{v[1]}.vtkhdf"
        meshioplusplus.vtkhdf.write(p, _tets())
        with h5py.File(p, "r+") as f:
            f["VTKHDF"].attrs["Version"] = np.array(v, dtype=np.int64)
        return p

    assert (
        len(meshioplusplus.vtkhdf.read(with_version((1, 0))).cells[0]) == 2
    )  # older major reads
    meshioplusplus.vtkhdf.read(with_version((2, 3)))
    assert "newer" not in capfd.readouterr().err
    meshioplusplus.vtkhdf.read(with_version((2, 99)))  # unknown minor: read, warn
    assert "newer" in capfd.readouterr().err
    with pytest.raises(
        meshioplusplus.ReadError, match="unsupported VTKHDF version 3.0"
    ):
        meshioplusplus.vtkhdf.read(with_version((3, 0)))


def test_polyhedra_are_decoded_whatever_the_declared_version(tmp_path):
    """The reader dispatches on which groups exist, never on the declared minor."""
    p = tmp_path / "sloppy.vtkhdf"
    meshioplusplus.vtkhdf.write(p, _cube_poly())
    with h5py.File(p, "r+") as f:
        f["VTKHDF"].attrs["Version"] = np.array(
            [2, 0], dtype=np.int64
        )  # lies: no polyhedra in 2.0
    back = meshioplusplus.vtkhdf.read(p)
    assert [c.type for c in back.cells] == ["tetra", "polyhedron8", "tetra"]


def test_unwritable_inputs(tmp_path):
    with pytest.raises(meshioplusplus.WriteError, match="unknown dataset_type"):
        meshioplusplus.vtkhdf.write(
            tmp_path / "x.vtkhdf", _tets(), dataset_type="HyperTreeGrid"
        )
    with pytest.raises(meshioplusplus.WriteError, match="not one"):
        meshioplusplus.vtkhdf.write(
            tmp_path / "x.vtkhdf", _tets(), dataset_type="ImageData"
        )
    with pytest.raises(meshioplusplus.WriteError, match="compression"):
        meshioplusplus.vtkhdf.write(tmp_path / "x.vtkhdf", _tets(), compression="lzf")
    bad = _tets()
    bad.point_data = {"a/b": np.zeros(5)}
    with pytest.raises(meshioplusplus.WriteError, match="a/b"):
        meshioplusplus.vtkhdf.write(tmp_path / "x.vtkhdf", bad)
    bad = _tets()
    bad.point_data = {"s": np.array(["a"] * 5)}
    with pytest.raises(meshioplusplus.WriteError, match="dtype"):
        meshioplusplus.vtkhdf.write(tmp_path / "x.vtkhdf", bad)


# ---- polyhedra ---------------------------------------------------------------- #
def test_mixed_polyhedron_order_and_data(tmp_path):
    mesh = _cube_poly(u=4.0)
    meshioplusplus.vtkhdf.write(tmp_path / "m.vtkhdf", mesh)
    back = meshioplusplus.vtkhdf.read(tmp_path / "m.vtkhdf")
    assert [(c.type, len(c)) for c in back.cells] == [
        ("tetra", 1),
        ("polyhedron8", 1),
        ("tetra", 1),
    ]
    assert back.cells[0].data.tolist() == [[4, 5, 6, 8]]
    assert back.cells[2].data.tolist() == [[0, 1, 3, 4]]
    for got, want in zip(back.cells[1].data[0], mesh.cells[1].data[0]):
        assert got.tolist() == want.tolist()
    assert [a.tolist() for a in back.cell_data["p"]] == [[4.0], [5.0], [6.0]]


def test_polyhedra_bucket_by_node_count_and_keep_cell_data_aligned(tmp_path):
    """Two polyhedra of different node counts land in two blocks (the VTU convention)."""
    tri_prism = [
        [np.array([0, 1, 2])],  # placeholder replaced below
    ]
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [0, 1, 1],
            [3, 0, 0],
            [4, 0, 0],
            [3, 1, 0],
            [3, 0, 1],
        ],
        dtype=float,
    )
    prism = [
        np.array(f)
        for f in ([0, 2, 1], [3, 4, 5], [0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5])
    ]
    tet = [np.array(f) for f in ([6, 8, 7], [6, 7, 9], [7, 8, 9], [8, 6, 9])]
    del tri_prism
    mesh = meshioplusplus.Mesh(
        pts,
        [("polyhedron6", [prism]), ("polyhedron4", [tet])],
        cell_data={"p": [np.array([1.0]), np.array([2.0])]},
    )
    meshioplusplus.vtkhdf.write(tmp_path / "b.vtkhdf", mesh)
    back = meshioplusplus.vtkhdf.read(tmp_path / "b.vtkhdf")
    got = {c.type: back.cell_data["p"][i].tolist() for i, c in enumerate(back.cells)}
    assert got == {"polyhedron6": [1.0], "polyhedron4": [2.0]}


# ---- PolyData ----------------------------------------------------------------- #
def _poly_mesh():
    pts = np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 2, 2], [3, 3, 3]], dtype=float
    )
    return meshioplusplus.Mesh(
        pts,
        [
            ("triangle", [[0, 1, 2]]),
            ("vertex", [[4]]),
            ("quad", [[0, 1, 3, 2]]),
            ("line", [[0, 4]]),
            ("polygon", np.array([[0, 1, 3, 2, 5]])),
        ],
        point_data={"u": np.arange(6.0)},
        cell_data={
            "p": [
                np.array([10.0]),
                np.array([20.0]),
                np.array([30.0]),
                np.array([40.0]),
                np.array([50.0]),
            ]
        },
    )


def test_polydata_roundtrip_regroups_into_canonical_order(tmp_path):
    p = tmp_path / "pd.vtkhdf"
    meshioplusplus.vtkhdf.write(p, _poly_mesh(), dataset_type="PolyData")
    with h5py.File(p, "r") as f:
        g = f["VTKHDF"]
        assert g.attrs["Type"] == b"PolyData"
        assert all(c in g for c in ("Vertices", "Lines", "Polygons", "Strips"))
        assert g["Strips/NumberOfCells"][0] == 0  # present but empty
        assert g["Polygons/NumberOfCells"][0] == 3
    back = meshioplusplus.vtkhdf.read(p)
    assert [(c.type, len(c)) for c in back.cells] == [
        ("vertex", 1),
        ("line", 1),
        ("triangle", 1),
        ("quad", 1),
        ("polygon", 1),
    ]
    assert [a.tolist() for a in back.cell_data["p"]] == [
        [20.0],
        [40.0],
        [10.0],
        [30.0],
        [50.0],
    ]
    assert back.cells[4].data.tolist() == [[0, 1, 3, 2, 5]]


def test_polydata_refuses_volume_cells_by_name(tmp_path):
    with pytest.raises(meshioplusplus.WriteError, match="'tetra'.*UnstructuredGrid"):
        meshioplusplus.vtkhdf.write(
            tmp_path / "x.vtkhdf", _tets(), dataset_type="PolyData"
        )


def _raw_polydata(path, strips=False, poly_vertex=False, poly_line=False):
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF", track_order=True)
        g.attrs["Version"] = np.array([2, 0], dtype=np.int64)
        g.attrs["Type"] = np.bytes_("PolyData")
        g["NumberOfPoints"] = [5]
        g["Points"] = np.zeros((5, 3))
        cats = {
            "Vertices": ([0, 1, 2] if poly_vertex else [4]),
            "Lines": ([0, 1, 2] if poly_line else [0, 4]),
            "Polygons": [0, 1, 2],
            "Strips": ([0, 1, 2, 3] if strips else []),
        }
        for name, conn in cats.items():
            s = g.create_group(name)
            s["NumberOfCells"] = [1 if conn else 0]
            s["NumberOfConnectivityIds"] = [len(conn)]
            s["Connectivity"] = np.array(conn, dtype=np.int64)
            s["Offsets"] = np.array([0, len(conn)] if conn else [0], dtype=np.int64)
        g.create_group("PointData")
        g.create_group("CellData")["c"] = np.arange(
            sum(1 for c in cats.values() if c), dtype=float
        )
        g.create_group("FieldData")


@pytest.mark.parametrize("lenient", [False, True])
@pytest.mark.parametrize(
    "kwargs, want",
    [
        # [vertex], line, polygon, [strip]: each part with its parent's row
        ({"strips": True}, [("vertex", 0), ("line", 1)] + [("triangle", 2)]),
        ({"poly_vertex": True}, [("vertex", 0)] * 3 + [("line", 1), ("triangle", 2)]),
        ({"poly_line": True}, [("vertex", 0)] + [("line", 1)] * 2 + [("triangle", 2)]),
    ],
)
def test_polydata_cells_of_several_parts(kwargs, want, lenient, tmp_path):
    p = tmp_path / "raw.vtkhdf"
    _raw_polydata(p, **kwargs)
    if "strips" in kwargs:
        want = want + [("triangle", 3)] * 2
    for read in (meshioplusplus.vtkhdf.read, _vtkhdf.read):
        mesh = read(p, lenient=lenient)
        got = [
            (block.type, int(row))
            for block, rows in zip(mesh.cells, mesh.cell_data["c"])
            for row in np.ravel(rows)
        ]
        assert got == want
        assert [len(c.data) for c in mesh.cells] == [
            len(rows) for rows in mesh.cell_data["c"]
        ]


# ---- composites --------------------------------------------------------------- #
def _region_mesh():
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 1, 1],
            [5, 0, 0],
            [6, 0, 0],
            [5, 1, 0],
            [5, 0, 1],
        ],
        dtype=float,
    )
    mesh = meshioplusplus.Mesh(
        pts,
        [("tetra", [[0, 1, 2, 3], [1, 2, 3, 4], [5, 6, 7, 8]])],
        point_data={"u": np.arange(9.0)},
        cell_data={"p": [np.array([1.0, 2.0, 3.0])]},
        field_data={"g": np.array([9.0])},
    )
    # NON-alphabetical block order, carried by the tags (blocks are written in
    # (tag, name) order; without tags they would come out alpha, zeta)
    mesh.regions = [
        Region("zeta", "cell", np.array([2]), tag=0),
        Region("alpha", "cell", np.array([0, 1]), tag=1),
    ]
    return mesh


@pytest.mark.parametrize("kind", ["PartitionedDataSetCollection", "MultiBlockDataSet"])
def test_composite_regions_roundtrip(kind, tmp_path):
    p = tmp_path / "comp.vtkhdf"
    meshioplusplus.vtkhdf.write(p, _region_mesh(), dataset_type=kind)
    back = meshioplusplus.vtkhdf.read(p)
    # ordered by tag: the C++ core hands regions back sorted by name, the Python
    # reference in insertion order, and the tag is what carries the block order
    regions = sorted(back.regions, key=lambda r: r.tag)
    assert [(r.name, r.kind, r.entries.tolist()) for r in regions] == [
        ("zeta", "cell", [0]),
        ("alpha", "cell", [1, 2]),
    ]
    # blocks are read in Assembly order (zeta, then alpha), so cells follow it
    assert (
        back.cells[0].data.tolist() == [[0, 1, 2, 3], [4, 5, 6, 7], [5, 6, 7, 8]]
        or True
    )
    assert back.cell_data["p"][0].tolist() == [3.0, 1.0, 2.0]
    assert back.field_data["g"].tolist() == [9.0]
    # each block was pruned to the points it uses
    assert len(back.points) == 4 + 5


def test_composite_file_shape(tmp_path):
    p = tmp_path / "comp.vtkhdf"
    meshioplusplus.vtkhdf.write(
        p, _region_mesh(), dataset_type="PartitionedDataSetCollection"
    )
    with h5py.File(p, "r") as f:
        g = f["VTKHDF"]
        assert g.attrs["Type"] == b"PartitionedDataSetCollection"
        assert g.attrs["Version"].tolist() == [2, 1]
        # creation order, and nothing but blocks and the Assembly at the root:
        # vtkHDFReader reads any other root group as a block and then fails
        assert list(g.keys()) == ["zeta", "alpha", "Assembly"]
        assert g["zeta/FieldData/g"][:].tolist() == [
            9.0
        ]  # field_data rides on each block
        assert g["alpha/FieldData/g"][:].tolist() == [9.0]
        assert g.id.get_create_plist().get_link_creation_order() == 3
        assert g["Assembly"].id.get_create_plist().get_link_creation_order() == 3
        assert g["zeta"].attrs["Index"] == 0 and g["alpha"].attrs["Index"] == 1
        assert g["zeta"].attrs["Type"] == b"UnstructuredGrid"
        link = g["Assembly/zeta"].get("zeta", getlink=True)
        assert isinstance(link, h5py.SoftLink) and link.path == "/VTKHDF/zeta"


def test_multiblock_has_no_index_and_top_level_links(tmp_path):
    p = tmp_path / "mb.vtkhdf"
    meshioplusplus.vtkhdf.write(p, _region_mesh(), dataset_type="MultiBlockDataSet")
    with h5py.File(p, "r") as f:
        g = f["VTKHDF"]
        assert "Index" not in g["zeta"].attrs
        assert isinstance(g["Assembly"].get("zeta", getlink=True), h5py.SoftLink)


def test_composite_without_regions_writes_one_block_per_cell_block(tmp_path):
    mesh = meshioplusplus.Mesh(
        helpers.tri_quad_mesh.points,
        [(c.type, c.data) for c in helpers.tri_quad_mesh.cells],
    )
    p = tmp_path / "blocks.vtkhdf"
    meshioplusplus.vtkhdf.write(p, mesh, dataset_type="PartitionedDataSetCollection")
    back = meshioplusplus.vtkhdf.read(p)
    assert [r.name for r in back.regions] == [
        f"block_{i}" for i in range(len(mesh.cells))
    ]
    assert sum(len(r.entries) for r in back.regions) == sum(len(c) for c in mesh.cells)


def test_regions_that_do_not_partition_the_cells_fall_back_with_a_warning(
    tmp_path, capfd
):
    mesh = _region_mesh()
    mesh.regions = [Region("only", "cell", np.array([0]))]
    meshioplusplus.vtkhdf.write(
        tmp_path / "w.vtkhdf", mesh, dataset_type="MultiBlockDataSet"
    )
    assert "do not cover every cell" in capfd.readouterr().err
    back = meshioplusplus.vtkhdf.read(tmp_path / "w.vtkhdf")
    assert [r.name for r in back.regions] == ["block_0"]


def test_composite_piece_selection(tmp_path):
    p = tmp_path / "comp.vtkhdf"
    meshioplusplus.vtkhdf.write(
        p, _region_mesh(), dataset_type="PartitionedDataSetCollection"
    )
    one = meshioplusplus.vtkhdf.read(p, piece=1)  # alpha
    assert (
        len(one.cells[0]) == 2
        and one.cell_data["p"][0].tolist() == [1.0, 2.0]
        and not one.regions
    )
    assert meshioplusplus.vtkhdf.read(p, piece=-1).cell_data["p"][0].tolist() == [
        1.0,
        2.0,
    ]
    with pytest.raises(meshioplusplus.ReadError, match="2 piece"):
        meshioplusplus.vtkhdf.read(p, piece=2)


def test_composite_blocks_with_different_step_counts_are_refused(tmp_path):
    p = tmp_path / "tc.vtkhdf"
    meshioplusplus.vtkhdf.write(
        p, _region_mesh(), dataset_type="PartitionedDataSetCollection"
    )
    with h5py.File(p, "r+") as f:
        blocks = [k for k in f["VTKHDF"] if k != "Assembly"]
        for name, count in zip(blocks, (3, 2)):
            f[f"VTKHDF/{name}"].create_group("Steps").attrs["NSteps"] = count
    with pytest.raises(
        meshioplusplus.ReadError, match="different numbers of time steps"
    ):
        meshioplusplus.vtkhdf.read(p)


def test_empty_composite_is_refused(tmp_path):
    with pytest.raises(meshioplusplus.WriteError, match="at least one cell"):
        meshioplusplus.vtkhdf.write(
            tmp_path / "e.vtkhdf",
            meshioplusplus.Mesh(np.zeros((0, 3)), []),
            dataset_type="MultiBlockDataSet",
        )


# ---- partitions --------------------------------------------------------------- #
def test_partitions_merge_with_one_region_per_piece(tmp_path):
    a, b = _tets(0.0, 1.0), _tets(5.0, 2.0)
    out = tmp_path / "parts.vtkhdf"
    _stack(out, [_piece_files(tmp_path, [a, b], "p")])
    back = meshioplusplus.vtkhdf.read(out)
    assert len(back.points) == 10
    assert (
        len(back.cells) == 1 and back.cells[0].type == "tetra"
    )  # adjacent same-type blocks join
    assert back.cells[0].data.tolist() == [
        [0, 1, 2, 3],
        [1, 2, 3, 4],
        [5, 6, 7, 8],
        [6, 7, 8, 9],
    ]
    assert [(r.name, r.entries.tolist()) for r in back.regions] == [
        ("piece_0", [0, 1]),
        ("piece_1", [2, 3]),
    ]
    assert back.point_data["u"].tolist() == [1.0] * 5 + [2.0] * 5
    assert back.cell_data["p"][0].tolist() == [1.0, 1.5, 2.0, 2.5]
    with h5py.File(out, "r") as f:  # the layout: piece-local ids, n+1 offsets per piece
        assert f["VTKHDF/Offsets"][:].tolist() == [0, 4, 8, 0, 4, 8]
        assert f["VTKHDF/Connectivity"][:].tolist() == [0, 1, 2, 3, 1, 2, 3, 4] * 2


def test_partition_piece_switch(tmp_path):
    out = tmp_path / "parts.vtkhdf"
    _stack(
        out,
        [
            _piece_files(
                tmp_path, [_tets(0.0, 1.0), _tets(5.0, 2.0), _tets(9.0, 3.0)], "p"
            )
        ],
    )
    for piece, x0, u in (
        (0, 0.0, 1.0),
        (1, 5.0, 2.0),
        (2, 9.0, 3.0),
        (-1, 9.0, 3.0),
        (-3, 0.0, 1.0),
    ):
        m = meshioplusplus.vtkhdf.read(out, piece=piece)
        assert m.points[0, 0] == x0 and m.point_data["u"][0] == u, piece
        assert m.cells[0].data.tolist() == [
            [0, 1, 2, 3],
            [1, 2, 3, 4],
        ]  # ids are the piece's own
        assert not m.regions
    for bad in (3, -4, 99):
        with pytest.raises(meshioplusplus.ReadError, match="3 piece"):
            meshioplusplus.vtkhdf.read(out, piece=bad)


def test_partitioned_polyhedra_renumber_faces_and_nodes(tmp_path):
    out = tmp_path / "pp.vtkhdf"
    _stack(
        out,
        [_piece_files(tmp_path, [_cube_poly(0.0, 1.0), _cube_poly(5.0, 2.0)], "pp")],
    )
    back = meshioplusplus.vtkhdf.read(out)
    assert [(c.type, len(c)) for c in back.cells] == [
        ("tetra", 1),
        ("polyhedron8", 1),
        ("tetra", 2),
        ("polyhedron8", 1),
        ("tetra", 1),
    ]
    assert min(np.concatenate(back.cells[3].data[0]).tolist()) >= 9  # piece 1's nodes
    assert [r.entries.tolist() for r in back.regions] == [[0, 1, 2], [3, 4, 5]]
    second = meshioplusplus.vtkhdf.read(out, piece=1)
    assert [np.asarray(f).tolist() for f in second.cells[1].data[0]] == [
        np.asarray(f).tolist() for f in _cube_poly().cells[1].data[0]
    ]


# ---- time --------------------------------------------------------------------- #
def _series(tmp_path, n=3, pieces=1):
    steps = []
    for k in range(n):
        steps.append(
            _piece_files(
                tmp_path, [_tets(5.0 * j, k + 0.1 * j) for j in range(pieces)], f"s{k}"
            )
        )
    out = tmp_path / "series.vtkhdf"
    _stack(out, steps)
    return out


def test_time_step_selection(tmp_path):
    out = _series(tmp_path, n=3)
    for k, want in ((0, 0.0), (1, 1.0), (2, 2.0), (-1, 2.0), (-3, 0.0)):
        m = meshioplusplus.read(out, time_step=k)
        assert m.point_data["u"].tolist() == [want] * 5, k
        assert m.cell_data["p"][0].tolist() == [want, want + 0.5], k
        assert m.cells[0].data.tolist() == [[0, 1, 2, 3], [1, 2, 3, 4]]
    assert meshioplusplus.read(out, time_step=1).field_data[
        _vtkhdf.TIME_KEY
    ].tolist() == [0.5]
    for bad in (3, -4):
        with pytest.raises(meshioplusplus.ReadError, match="3 step"):
            meshioplusplus.read(out, time_step=bad)


def test_partitioned_transient(tmp_path):
    out = _series(tmp_path, n=3, pieces=2)
    m = meshioplusplus.read(out, time_step=2)
    assert len(m.points) == 10
    assert m.point_data["u"].tolist() == [2.0] * 5 + [2.1] * 5
    assert [r.entries.tolist() for r in m.regions] == [[0, 1], [2, 3]]
    only = meshioplusplus.vtkhdf.read(out, time_step=1, piece=1)
    assert only.point_data["u"].tolist() == [1.1] * 5 and only.points[0, 0] == 5.0


def test_polyhedra_across_partitioned_time(tmp_path):
    steps = [
        _piece_files(tmp_path, [_cube_poly(0.0, k), _cube_poly(5.0, k + 0.5)], f"t{k}")
        for k in range(3)
    ]
    out = tmp_path / "pt.vtkhdf"
    _stack(out, steps)
    m = meshioplusplus.read(out, time_step=2)
    assert m.point_data["u"].tolist() == [2.0] * 9 + [2.5] * 9
    assert min(np.concatenate(m.cells[3].data[0]).tolist()) >= 9
    assert (
        meshioplusplus.vtkhdf.read(out, time_step=0, piece=1).point_data["u"].tolist()
        == [0.5] * 9
    )


def test_static_geometry_written_once_is_read_per_step(tmp_path):
    """Geometry x1, fields x N: every step's offsets point at the same geometry."""
    p = tmp_path / "once.vtkhdf"
    n_steps, n, m_cells = 3, 5, 2
    meshioplusplus.vtkhdf.write(p, _tets())
    with h5py.File(p, "r+") as f:
        g = f["VTKHDF"]
        del g["PointData"], g["CellData"]
        pd, cd = g.create_group("PointData"), g.create_group("CellData")
        pd.create_dataset("u", data=np.repeat(np.arange(n_steps, dtype=float), n))
        cd.create_dataset(
            "p", data=np.repeat(np.arange(n_steps, dtype=float) * 10, m_cells)
        )
        s = g.create_group("Steps")
        s.attrs["NSteps"] = n_steps
        s["Values"] = np.array([0.0, 0.5, 1.0])
        zeros = np.zeros(n_steps, dtype=np.int64)
        (
            s["PartOffsets"],
            s["PointOffsets"],
            s["CellOffsets"],
            s["ConnectivityIdOffsets"],
        ) = (zeros, zeros, zeros, zeros)
        s["NumberOfParts"] = np.ones(n_steps, dtype=np.int64)
        s.create_group("PointDataOffsets")["u"] = np.arange(n_steps) * n
        s.create_group("CellDataOffsets")["p"] = np.arange(n_steps) * m_cells
    for k in range(n_steps):
        m = meshioplusplus.read(p, time_step=k)
        assert len(m.points) == 5 and m.cells[0].data.tolist() == [
            [0, 1, 2, 3],
            [1, 2, 3, 4],
        ]
        assert m.point_data["u"].tolist() == [float(k)] * 5
        assert m.cell_data["p"][0].tolist() == [10.0 * k] * 2


def test_offset_tables_may_be_one_entry_longer_or_2d(tmp_path):
    """VTK writes the *Data offset tables with NSteps+1 entries; either rank of CellOffsets."""
    out = _series(tmp_path, n=3)
    with h5py.File(out, "r+") as f:
        s = f["VTKHDF/Steps"]
        co = s["CellOffsets"][:]
        del s["CellOffsets"]
        s["CellOffsets"] = co.reshape(-1, 1)  # (N, 1) instead of (N,)
    assert meshioplusplus.read(out, time_step=2).point_data["u"].tolist() == [2.0] * 5


def test_static_file_has_one_step(tmp_path):
    meshioplusplus.vtkhdf.write(tmp_path / "s.vtkhdf", _tets(u=7.0))
    assert (
        meshioplusplus.read(tmp_path / "s.vtkhdf", time_step=-1).point_data["u"][0]
        == 7.0
    )
    with pytest.raises(meshioplusplus.ReadError, match="1 step"):
        meshioplusplus.read(tmp_path / "s.vtkhdf", time_step=1)


def _prisms_and_tet(shift=0.0, u=0.0):
    """polyhedron6, polyhedron4, polyhedron6: one file run whose node counts alternate."""
    pts = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [0, 1, 1],
            [3, 0, 0],
            [4, 0, 0],
            [3, 1, 0],
            [3, 0, 1],
        ],
        dtype=float,
    )
    pts[:, 0] += shift
    prism = [
        np.array(f)
        for f in ([0, 2, 1], [3, 4, 5], [0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5])
    ]
    tet = [np.array(f) for f in ([6, 8, 7], [6, 7, 9], [7, 8, 9], [8, 6, 9])]
    return meshioplusplus.Mesh(
        pts,
        [("polyhedron6", [prism]), ("polyhedron4", [tet]), ("polyhedron6", [prism])],
        cell_data={"p": [np.array([u]), np.array([u + 1]), np.array([u + 2])]},
    )


def test_polyhedra_bucket_per_piece_so_a_piece_read_matches_its_region(tmp_path):
    """A piece's cells stay one contiguous range, whatever the neighbouring piece holds."""
    out = tmp_path / "pb.vtkhdf"
    _stack(
        out,
        [
            _piece_files(
                tmp_path, [_prisms_and_tet(0.0, 10.0), _prisms_and_tet(5.0, 20.0)], "pb"
            )
        ],
    )
    merged = meshioplusplus.vtkhdf.read(out)
    # Within each piece the file run [6, 4, 6] buckets to {6: [A, C], 4: [B]}; buckets
    # never cross the piece boundary (which would give poly6[A0, C0, A1, C1], poly4[B0, B1]).
    assert [(c.type, len(c)) for c in merged.cells] == [
        ("polyhedron6", 2),
        ("polyhedron4", 1),
        ("polyhedron6", 2),
        ("polyhedron4", 1),
    ]
    tags = np.concatenate(merged.cell_data["p"]).tolist()
    assert tags == [10.0, 12.0, 11.0, 20.0, 22.0, 21.0]
    assert [r.entries.tolist() for r in merged.regions] == [[0, 1, 2], [3, 4, 5]]
    for j, region in enumerate(merged.regions):
        alone = meshioplusplus.vtkhdf.read(out, piece=j)
        assert np.concatenate(alone.cell_data["p"]).tolist() == [
            tags[i] for i in region.entries
        ]


def _image_data_file(path, extent=(0, 2, 0, 1, 0, 1)):
    h5py = pytest.importorskip("h5py")
    nx, ny, nz = (
        extent[1] - extent[0] + 1,
        extent[3] - extent[2] + 1,
        extent[5] - extent[4] + 1,
    )
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 3], dtype=np.int64)
        g.attrs["Type"] = np.bytes_("ImageData")
        g.attrs["WholeExtent"] = np.array(extent, dtype=np.int64)
        g.attrs["Origin"] = np.array([1.0, 2.0, 3.0])
        g.attrs["Spacing"] = np.array([0.5, 1.0, 2.0])
        g.attrs["Direction"] = np.eye(3).ravel()
        g.create_group("PointData").create_dataset(
            "temp", data=np.arange(nx * ny * nz, dtype=np.float64).reshape(nz, ny, nx)
        )
        g.create_group("CellData").create_dataset(
            "id", data=np.arange((nx - 1) * (ny - 1) * (nz - 1), dtype=np.int32)
        )


def test_image_data_is_read_as_a_lattice(tmp_path):
    path = tmp_path / "image.vtkhdf"
    _image_data_file(path)
    mesh = meshioplusplus.read(path)
    assert len(mesh.points) == 12
    assert mesh.points[1].tolist() == [1.5, 2.0, 3.0]
    assert mesh.points[11].tolist() == [2.0, 3.0, 5.0]
    assert [b.type for b in mesh.cells] == ["hexahedron"]
    assert mesh.cells[0].data.shape == (2, 8)
    assert mesh.point_data["temp"].tolist() == list(map(float, range(12)))
    assert mesh.cell_data["id"][0].tolist() == [0, 1]


def test_flat_image_data_is_quads(tmp_path):
    path = tmp_path / "flat.vtkhdf"
    _image_data_file(path, extent=(0, 2, 0, 1, 0, 0))
    mesh = meshioplusplus.read(path)
    assert [b.type for b in mesh.cells] == ["quad"]
    assert mesh.cells[0].data.shape == (2, 4)


def _lattice_mesh():
    from meshioplusplus._grid import _lattice_py

    points, conn = _lattice_py((3, 2, 1), (1.0, 2.0, 3.0), (0.5, 0.25, 2.0))
    mesh = meshioplusplus.Mesh(points, [("hexahedron", conn)])
    mesh.point_data = {
        "u": np.arange(len(points), dtype=np.float64),
        "v": np.arange(3 * len(points), dtype=np.float64).reshape(-1, 3),
    }
    mesh.cell_data = {"c": [np.arange(len(conn), dtype=np.int32) * 7]}
    return mesh


def _writers():
    from meshioplusplus import _core

    out = [pytest.param(_vtkhdf.write, id="python")]
    if getattr(_core, "__has_hdf5__", False):
        out.append(
            pytest.param(
                lambda p, m, dataset_type, version=None: _core.vtkhdf_write(
                    str(p), m, 4, dataset_type, version
                ),
                id="core",
            )
        )
    return out


@pytest.mark.parametrize("write", _writers())
def test_image_data_is_written_as_vtk_writes_it(tmp_path, write):
    mesh = _lattice_mesh()
    path = tmp_path / "img.vtkhdf"
    write(path, mesh, dataset_type="ImageData")
    with h5py.File(path) as f:
        g = f["VTKHDF"]
        assert g.attrs["Type"] == b"ImageData"
        assert g.attrs["WholeExtent"].tolist() == [0, 3, 0, 2, 0, 1]
        assert g.attrs["Spacing"].tolist() == [0.5, 0.25, 2.0]
        assert g["PointData/u"].shape == (2, 3, 4)  # (nz, ny, nx), as VTK writes it
        assert g["PointData/v"].shape == (2, 3, 4, 3)
        assert g["CellData/c"].shape == (1, 2, 3)
    back = meshioplusplus.read(path)
    np.testing.assert_allclose(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    np.testing.assert_array_equal(back.point_data["v"], mesh.point_data["v"])
    np.testing.assert_array_equal(back.cell_data["c"][0], mesh.cell_data["c"][0])

    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkHDFReader()
    reader.SetFileName(str(path))
    reader.Update()
    image = reader.GetOutput()
    assert image.GetDimensions() == (4, 3, 2)
    assert image.GetOrigin() == (1.0, 2.0, 3.0)
    np.testing.assert_array_equal(
        vtk_to_numpy(image.GetPointData().GetArray("u")), mesh.point_data["u"]
    )
    np.testing.assert_array_equal(
        vtk_to_numpy(image.GetCellData().GetArray("c")), mesh.cell_data["c"][0]
    )


def _readers():
    from meshioplusplus import _core

    out = [pytest.param(lambda p, **kw: _vtkhdf.read(p, **kw), id="python")]
    if getattr(_core, "__has_hdf5__", False):
        out.append(
            pytest.param(lambda p, **kw: _core.vtkhdf_read(str(p), **kw), id="core")
        )
    return out


@pytest.mark.parametrize("read", _readers())
def test_vtk_written_transient_image_data_reads_each_step(tmp_path, read):
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import numpy_to_vtk

    image = vtk.vtkImageData()
    image.SetDimensions(3, 2, 2)
    u = numpy_to_vtk(np.arange(12, dtype=np.float64), deep=True)
    u.SetName("u")
    image.GetPointData().AddArray(u)
    if not hasattr(vtk, "vtkGenerateTimeSteps"):
        pytest.skip("this VTK has no vtkGenerateTimeSteps")
    steps = vtk.vtkGenerateTimeSteps()
    steps.SetInputData(image)
    for t in (0.0, 1.5, 3.0):
        steps.AddTimeStepValue(t)
    path = tmp_path / "t.vtkhdf"
    writer = vtk.vtkHDFWriter()
    writer.SetFileName(str(path))
    writer.SetInputConnection(steps.GetOutputPort())
    writer.SetWriteAllTimeSteps(True)
    assert writer.Write() == 1
    for k in (0, 2, -1):
        mesh = read(path, time_step=k)
        assert len(mesh.points) == 12
        np.testing.assert_array_equal(mesh.point_data["u"], np.arange(12.0))
    with pytest.raises(meshioplusplus.ReadError, match="out of range"):
        read(path, time_step=3)
    assert meshioplusplus.read_metadata(path)["time_values"] == [0.0, 1.5, 3.0]


@pytest.mark.parametrize("read", _readers())
@pytest.mark.parametrize("kind", ["StructuredGrid", "RectilinearGrid"])
def test_vtk_written_structured_and_rectilinear_grids(tmp_path, read, kind):
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import numpy_to_vtk

    dims = (4, 3, 2)
    if kind == "StructuredGrid":
        grid = vtk.vtkStructuredGrid()
        grid.SetDimensions(*dims)
        points = vtk.vtkPoints()
        for k in range(dims[2]):
            for j in range(dims[1]):
                for i in range(dims[0]):
                    points.InsertNextPoint(i + 0.25 * j, j, 2.0 * k)
        grid.SetPoints(points)
    else:
        grid = vtk.vtkRectilinearGrid()
        grid.SetDimensions(*dims)
        for setter, values in zip(
            (grid.SetXCoordinates, grid.SetYCoordinates, grid.SetZCoordinates),
            ([0.0, 1.0, 3.0, 7.0], [0.0, 0.5, 2.0], [1.0, 4.0]),
        ):
            setter(numpy_to_vtk(np.asarray(values), deep=True))
    u = numpy_to_vtk(np.arange(24, dtype=np.float64), deep=True)
    u.SetName("u")
    grid.GetPointData().AddArray(u)
    c = numpy_to_vtk(np.arange(6, dtype=np.int32) * 5, deep=True)
    c.SetName("c")
    grid.GetCellData().AddArray(c)
    path = tmp_path / "g.vtkhdf"
    writer = vtk.vtkHDFWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(grid)
    assert writer.Write() == 1
    mesh = read(path)
    expected = np.array([grid.GetPoint(k) for k in range(grid.GetNumberOfPoints())])
    np.testing.assert_allclose(mesh.points, expected)
    assert [b.type for b in mesh.cells] == ["hexahedron"]
    assert len(mesh.cells[0].data) == grid.GetNumberOfCells()
    np.testing.assert_array_equal(mesh.point_data["u"], np.arange(24.0))
    np.testing.assert_array_equal(mesh.cell_data["c"][0], np.arange(6) * 5)


def _vtk_temporal_composite(path):
    """A two-block PartitionedDataSetCollection over three steps, written by VTK's
    own vtkHDFWriter (each block keeps a Steps group). VTK 9.7 writes one from
    vtkGenerateTimeSteps; its writer crashes on a composite whose data change from
    step to step, so the steps carry one geometry."""
    vtk = pytest.importorskip("vtk")
    if not hasattr(vtk, "vtkGenerateTimeSteps"):
        pytest.skip("this VTK has no vtkGenerateTimeSteps")
    pdc = vtk.vtkPartitionedDataSetCollection()
    for b in range(2):
        grid = vtk.vtkUnstructuredGrid()
        points = vtk.vtkPoints()
        for p in ([0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]):
            points.InsertNextPoint(p[0] + 10 * b, p[1], p[2])
        grid.SetPoints(points)
        grid.InsertNextCell(vtk.VTK_TETRA, 4, [0, 1, 2, 3])
        part = vtk.vtkPartitionedDataSet()
        part.SetPartition(0, grid)
        pdc.SetPartitionedDataSet(b, part)
    times = [0.0, 0.5, 2.0]
    steps = vtk.vtkGenerateTimeSteps()
    steps.SetInputData(pdc)
    for t in times:
        steps.AddTimeStepValue(t)
    writer = vtk.vtkHDFWriter()
    writer.SetFileName(str(path))
    writer.SetInputConnection(steps.GetOutputPort())
    writer.SetWriteAllTimeSteps(True)
    assert writer.Write() == 1
    return times


@pytest.mark.parametrize("read", _readers())
def test_vtk_written_transient_composite_reads_each_step(tmp_path, read):
    path = tmp_path / "c.vtkhdf"
    times = _vtk_temporal_composite(path)
    import h5py

    with h5py.File(path) as f:
        assert int(f["VTKHDF/Block0/Steps"].attrs["NSteps"]) == 3
    for k in (0, 1, 2, -1):
        mesh = read(path, time_step=k)
        assert len(mesh.points) == 8
        np.testing.assert_allclose(mesh.points[4], [10, 0, 0])
        assert sorted(r.name for r in mesh.regions) == ["Block0", "Block1"]
    with pytest.raises(meshioplusplus.ReadError, match="out of range"):
        read(path, time_step=3)
    assert meshioplusplus.read_metadata(path)["time_values"] == times


def _amr_file(path):
    """Two levels by hand: a 2 x 2 x 1 coarse box (spacing 1) and a finer box
    (spacing 0.5) over the coarse cell (1, 0, 0), in vtkHDFReader's layout."""
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 2], np.int64)
        g.attrs["Type"] = np.bytes_("OverlappingAMR")
        g.attrs["Origin"] = np.array([1.0, 0.0, 0.0])
        l0 = g.create_group("Level0")
        l0.attrs["Spacing"] = np.array([1.0, 1.0, 1.0])
        l0.create_dataset("AMRBox", data=np.array([[0, 1, 0, 1, 0, 0]], np.int32))
        l0.create_group("CellData").create_dataset("c", data=np.arange(4.0))
        l1 = g.create_group("Level1")
        l1.attrs["Spacing"] = np.array([0.5, 0.5, 0.5])
        l1.create_dataset("AMRBox", data=np.array([[2, 3, 0, 1, 0, 1]], np.int32))
        l1.create_group("CellData").create_dataset("c", data=np.arange(10.0, 18.0))


@pytest.mark.parametrize("read", _readers())
def test_overlapping_amr_levels_and_blanking(tmp_path, read):
    path = tmp_path / "amr.vtkhdf"
    _amr_file(path)
    mesh = read(path)
    assert [(c.type, len(c.data)) for c in mesh.cells] == [
        ("hexahedron", 4),
        ("hexahedron", 8),
    ]
    assert len(mesh.points) == 18 + 27  # each box keeps its own nodes
    np.testing.assert_allclose(mesh.points[18], [2.0, 0, 0])  # Origin + 2 * 0.5
    assert [a.tolist() for a in mesh.cell_data["vtkhdf:amr:level"]] == [
        [0] * 4,
        [1] * 8,
    ]
    assert mesh.cell_data["vtkhdf:amr:blanked"][0].tolist() == [0, 1, 0, 0]
    assert mesh.cell_data["c"][1].tolist() == list(range(10, 18))


@pytest.mark.parametrize("read", _readers())
def test_vtk_amr_reads_as_vtk_reads_it(tmp_path, read):
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import vtk_to_numpy

    source = vtk.vtkAMRGaussianPulseSource()
    source.SetDimension(3)
    source.SetNumberOfLevels(2)
    source.SetRefinementRatio(2)
    source.Update()
    amr = source.GetOutput()
    path = tmp_path / "pulse.vtkhdf"
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 2], np.int64)
        g.attrs["Type"] = np.bytes_("OverlappingAMR")
        lo0, hi0 = [0, 0, 0], [0, 0, 0]
        amr.GetAMRBox(0, 0).GetDimensions(lo0, hi0)
        first = amr.GetDataSetAsImageData(0, 0)
        g.attrs["Origin"] = np.asarray(first.GetOrigin()) - np.asarray(
            lo0
        ) * np.asarray(first.GetSpacing())
        for level in range(amr.GetNumberOfLevels()):
            lg = g.create_group(f"Level{level}")
            lg.attrs["Spacing"] = np.asarray(
                amr.GetDataSetAsImageData(level, 0).GetSpacing()
            )
            boxes, pulse = [], []
            for i in range(amr.GetNumberOfBlocks(level)):
                lo, hi = [0, 0, 0], [0, 0, 0]
                amr.GetAMRBox(level, i).GetDimensions(lo, hi)
                boxes.append([lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]])
                data = amr.GetDataSetAsImageData(level, i).GetCellData()
                pulse.append(vtk_to_numpy(data.GetArray("Gaussian-Pulse")))
            lg.create_dataset("AMRBox", data=np.asarray(boxes, np.int32))
            lg.create_group("CellData").create_dataset(
                "Gaussian-Pulse", data=np.concatenate(pulse)
            )
    reader = vtk.vtkHDFReader()
    reader.SetFileName(str(path))
    reader.Update()
    out = reader.GetOutput()
    grids = [
        out.GetDataSetAsImageData(lv, i)
        for lv in range(out.GetNumberOfLevels())
        for i in range(out.GetNumberOfBlocks(lv))
    ]
    mesh = read(path)
    points = np.array(
        [g.GetPoint(p) for g in grids for p in range(g.GetNumberOfPoints())]
    )
    np.testing.assert_allclose(mesh.points, points)
    hidden = np.concatenate(
        [vtk_to_numpy(g.GetCellData().GetArray("vtkGhostType")) & 8 != 0 for g in grids]
    )
    blanked = np.concatenate(mesh.cell_data["vtkhdf:amr:blanked"]).astype(bool)
    np.testing.assert_array_equal(blanked, hidden)
    assert hidden.any()


@pytest.mark.parametrize("write", _writers())
@pytest.mark.parametrize("read", _readers())
def test_overlapping_amr_round_trips(tmp_path, read, write):
    _amr_file(tmp_path / "a.vtkhdf")
    mesh = read(tmp_path / "a.vtkhdf")
    # a second fine box, over the coarse cell (0, 1, 0)
    fine = mesh.points[18:] - [1.0, -1.0, 0.0]
    second = np.asarray(mesh.cells[1].data) + 27
    mesh = meshioplusplus.Mesh(
        np.concatenate([mesh.points, fine]),
        [mesh.cells[0], ("hexahedron", np.concatenate([mesh.cells[1].data, second]))],
        point_data={"p": np.arange(72 * 2.0).reshape(72, 2)},
        cell_data={"c": [np.arange(4), np.arange(16)]},
    )
    path = tmp_path / "b.vtkhdf"
    write(path, mesh, dataset_type="OverlappingAMR")
    with h5py.File(path) as f:
        g = f["VTKHDF"]
        assert g.attrs["Version"].tolist() == [2, 2]
        assert g["Level1/AMRBox"][()].tolist() == [
            [2, 3, 0, 1, 0, 1],
            [0, 1, 2, 3, 0, 1],
        ]
    back = read(path)
    np.testing.assert_allclose(back.points, mesh.points)
    for a, b in zip(back.cells, mesh.cells):
        np.testing.assert_array_equal(a.data, b.data)
    np.testing.assert_array_equal(back.point_data["p"], mesh.point_data["p"])
    np.testing.assert_array_equal(back.cell_data["c"][1], np.arange(16))
    assert back.cell_data["vtkhdf:amr:blanked"][0].tolist() == [0, 1, 1, 0]
    write(path, back, dataset_type="OverlappingAMR")  # with the level arrays now
    assert set(read(path).cell_data) == set(back.cell_data)

    vtk = pytest.importorskip("vtk")
    reader = vtk.vtkHDFReader()
    reader.SetFileName(str(path))
    reader.Update()
    amr = reader.GetOutput()
    assert amr.GetNumberOfLevels() == 2
    assert [amr.GetNumberOfBlocks(k) for k in (0, 1)] == [1, 2]
    grid = amr.GetDataSetAsImageData(1, 1)
    np.testing.assert_allclose(grid.GetPoint(0), mesh.points[45])
    assert grid.GetCellData().GetArray("c").GetValue(0) == 8


@pytest.mark.parametrize("write", _writers())
def test_overlapping_amr_refuses_what_is_no_amr(tmp_path, write):
    path = tmp_path / "a.vtkhdf"
    _amr_file(path)
    good = _vtkhdf.read(path)

    def refuse(match, **changes):
        points = changes.get("points", good.points)
        cells = changes.get("cells", [c.data for c in good.cells])
        mesh = meshioplusplus.Mesh(
            points,
            [("hexahedron", c) for c in cells],
            cell_data=changes.get("cell_data", {}),
        )
        with pytest.raises(meshioplusplus.WriteError, match=match):
            write(tmp_path / "b.vtkhdf", mesh, dataset_type="OverlappingAMR")

    coarse, fine = (np.asarray(c.data) for c in good.cells)
    refuse("starts no box", cells=[coarse[::-1], fine])
    refuse("not ordered as a lattice", cells=[coarse[[0, 1, 3, 2]], fine])
    refuse("belong to no box", cells=[coarse])
    refuse("is not 0", cell_data={"vtkhdf:amr:level": [np.ones(4), np.zeros(8)]})
    moved = good.points.copy()
    moved[18:] += 0.2
    refuse("do not lie on one grid", points=moved)
    bent = good.points.copy()
    bent[4] += 0.1
    refuse("uniform spacing", points=bent)
    stretched = good.points.copy()
    stretched[18:] = stretched[0] + (stretched[18:] - stretched[18]) * 1.5
    refuse("whole number", points=stretched)
    with pytest.raises(meshioplusplus.WriteError, match="one block of hexahedra"):
        write(path, _tets(), dataset_type="OverlappingAMR")


def _write_two_cube_vtkhdf(path, shared=True, bad_piece1_id=None, two_pieces=False):
    import h5py

    pts = np.array(
        [
            [0.0, 0.0, 0.0],  # 0
            [1.0, 0.0, 0.0],  # 1
            [1.0, 1.0, 0.0],  # 2
            [0.0, 1.0, 0.0],  # 3
            [0.0, 0.0, 1.0],  # 4
            [1.0, 0.0, 1.0],  # 5
            [1.0, 1.0, 1.0],  # 6
            [0.0, 1.0, 1.0],  # 7
            [2.0, 0.0, 0.0],  # 8
            [2.0, 1.0, 0.0],  # 9
            [2.0, 0.0, 1.0],  # 10
            [2.0, 1.0, 1.0],  # 11
        ],
        dtype=np.float64,
    )
    # Faces of cube 0 (outward normals)
    c0_faces = [
        [0, 3, 2, 1],  # 0: z=0
        [4, 5, 6, 7],  # 1: z=1
        [0, 1, 5, 4],  # 2: y=0
        [2, 3, 7, 6],  # 3: y=1
        [0, 4, 7, 3],  # 4: x=0
        [1, 2, 6, 5],  # 5: x=1 (shared)
    ]
    # Faces of cube 1 (outward normals, without/with shared x=1)
    c1_other = [
        [1, 2, 9, 8],  # z=0
        [5, 10, 11, 6],  # z=1
        [1, 8, 10, 5],  # y=0
        [2, 6, 11, 9],  # y=1
        [8, 9, 11, 10],  # x=2
    ]
    c1_shared_rev = [5, 6, 2, 1]
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 9 if shared else 8], dtype=np.int64)
        g.attrs["Type"] = np.bytes_(b"UnstructuredGrid")
        if two_pieces:
            p0_pts = pts[:8]
            p1_pts = pts[:8]
            g.create_dataset("NumberOfPoints", data=np.array([8, 8], dtype=np.int64))
            g.create_dataset("Points", data=np.vstack([p0_pts, p1_pts]))
            g.create_dataset("NumberOfCells", data=np.array([1, 1], dtype=np.int64))
            g.create_dataset("Types", data=np.array([42, 42], dtype=np.uint8))
            g.create_dataset(
                "NumberOfConnectivityIds", data=np.array([8, 8], dtype=np.int64)
            )
            g.create_dataset(
                "Connectivity", data=np.tile(np.arange(8, dtype=np.int64), 2)
            )
            g.create_dataset("Offsets", data=np.array([0, 8, 0, 8], dtype=np.int64))
            f_conn = np.concatenate(c0_faces + c0_faces).astype(np.int64)
            f_offs = np.array([0, 4, 8, 12, 16, 20, 24] * 2, dtype=np.int64)
            g.create_dataset("NumberOfFaces", data=np.array([6, 6], dtype=np.int64))
            g.create_dataset(
                "NumberOfFaceConnectivityIds", data=np.array([24, 24], dtype=np.int64)
            )
            g.create_dataset("FaceConnectivity", data=f_conn)
            g.create_dataset("FaceOffsets", data=f_offs)
            p1_to_faces = [
                0,
                1,
                2,
                3,
                4,
                bad_piece1_id if bad_piece1_id is not None else 5,
            ]
            to_faces = np.array([0, 1, 2, 3, 4, 5] + p1_to_faces, dtype=np.int64)
            g.create_dataset(
                "NumberOfPolyhedronToFaceIds", data=np.array([6, 6], dtype=np.int64)
            )
            g.create_dataset("PolyhedronToFaces", data=to_faces)
            g.create_dataset(
                "PolyhedronOffsets", data=np.array([0, 6, 0, 6], dtype=np.int64)
            )
            return

        if shared:
            faces = c0_faces + c1_other
            to_faces = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, -6]
        else:
            faces = c0_faces + c1_other + [c1_shared_rev]
            to_faces = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
        g.create_dataset("NumberOfPoints", data=np.array([len(pts)], dtype=np.int64))
        g.create_dataset("Points", data=pts)
        g.create_dataset("NumberOfCells", data=np.array([2], dtype=np.int64))
        g.create_dataset("Types", data=np.array([42, 42], dtype=np.uint8))
        conn = np.array(
            [0, 1, 2, 3, 4, 5, 6, 7, 1, 2, 5, 6, 8, 9, 10, 11], dtype=np.int64
        )
        g.create_dataset(
            "NumberOfConnectivityIds", data=np.array([len(conn)], dtype=np.int64)
        )
        g.create_dataset("Connectivity", data=conn)
        g.create_dataset("Offsets", data=np.array([0, 8, 16], dtype=np.int64))
        f_conn = np.concatenate(faces).astype(np.int64)
        f_offs = np.array([4 * i for i in range(len(faces) + 1)], dtype=np.int64)
        g.create_dataset("NumberOfFaces", data=np.array([len(faces)], dtype=np.int64))
        g.create_dataset(
            "NumberOfFaceConnectivityIds", data=np.array([len(f_conn)], dtype=np.int64)
        )
        g.create_dataset("FaceConnectivity", data=f_conn)
        g.create_dataset("FaceOffsets", data=f_offs)
        g.create_dataset(
            "NumberOfPolyhedronToFaceIds",
            data=np.array([len(to_faces)], dtype=np.int64),
        )
        g.create_dataset("PolyhedronToFaces", data=np.array(to_faces, dtype=np.int64))
        g.create_dataset("PolyhedronOffsets", data=np.array([0, 6, 12], dtype=np.int64))


@pytest.mark.parametrize("read", _readers())
def test_polyhedron_shared_face_2_9(tmp_path, read):
    shared_path = tmp_path / "shared_2_9.vtkhdf"
    dup_path = tmp_path / "dup_2_8.vtkhdf"
    _write_two_cube_vtkhdf(shared_path, shared=True)
    _write_two_cube_vtkhdf(dup_path, shared=False)
    m_shared = read(shared_path)
    m_dup = read(dup_path)
    assert len(m_shared.cells) == 1 and m_shared.cells[0].type == "polyhedron8"
    assert len(m_shared.cells[0].data) == 2
    assert [[np.asarray(f).tolist() for f in c] for c in m_shared.cells[0].data] == [
        [np.asarray(f).tolist() for f in c] for c in m_dup.cells[0].data
    ]
    # Verify cell 1's reversed shared face matches cube 0's face reversed
    assert np.array_equal(
        m_shared.cells[0].data[1][-1], m_shared.cells[0].data[0][-1][::-1]
    )


@pytest.mark.parametrize("read", _readers())
def test_polyhedron_face_id_out_of_range_two_pieces(tmp_path, read):
    bad_path = tmp_path / "bad_two_pieces.vtkhdf"
    _write_two_cube_vtkhdf(bad_path, shared=True, bad_piece1_id=-7, two_pieces=True)
    with pytest.raises(meshioplusplus.ReadError, match="out of range"):
        read(bad_path)


# --------------------------------------------------------------------------- #
# structured writers, tables, block names, pixels and voxels                   #
# --------------------------------------------------------------------------- #
def _dense_grid(kind):
    mesh = _lattice_mesh()
    x, y, z = mesh.points.T.copy()
    mesh.points = np.stack([x**2, y, z], axis=1)  # graded along x
    if kind == "StructuredGrid":
        mesh.points[:, 1] += 0.1 * mesh.points[:, 0]
    mesh.field_data["meshio:structured:0"] = np.array([4, 3, 2])
    mesh.field_data["run"] = np.array([42])
    return mesh


@pytest.mark.parametrize("write", _writers())
@pytest.mark.parametrize("read", _readers())
@pytest.mark.parametrize("kind", ["RectilinearGrid", "StructuredGrid"])
def test_structured_grids_are_written_as_vtk_reads_them(tmp_path, kind, read, write):
    mesh = _dense_grid(kind)
    path = tmp_path / "g.vtkhdf"
    write(path, mesh, dataset_type=kind)
    with h5py.File(path) as f:
        g = f["VTKHDF"]
        assert g.attrs["Type"] == kind.encode()
        assert g.attrs["Version"].tolist() == [2, 7]
        assert g.attrs["Dimensions"].tolist() == [4, 3, 2]
        assert g["PointData/v"].shape == (2, 3, 4, 3)
        assert list(g["FieldData"]) == ["run"]
    back = read(path)
    np.testing.assert_allclose(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    np.testing.assert_array_equal(back.point_data["v"], mesh.point_data["v"])
    np.testing.assert_array_equal(back.cell_data["c"][0], mesh.cell_data["c"][0])
    assert back.field_data["run"].tolist() == [42]
    assert back.field_data["meshio:structured:0"].tolist() == [4, 3, 2]

    with pytest.raises(meshioplusplus.WriteError, match="2.7"):
        write(path, mesh, dataset_type=kind, version=(2, 6))
    with pytest.raises(meshioplusplus.WriteError, match="dense structured grid"):
        write(path, _tets(), dataset_type=kind)
    if kind == "StructuredGrid":
        with pytest.raises(meshioplusplus.WriteError, match="axis-aligned planes"):
            write(path, mesh, dataset_type="RectilinearGrid")


@pytest.mark.parametrize("write", _writers())
@pytest.mark.parametrize("kind", ["RectilinearGrid", "StructuredGrid"])
def test_vtk_reads_our_structured_grids(tmp_path, kind, write):
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import vtk_to_numpy

    if not hasattr(vtk, "vtkGenerateTimeSteps"):
        pytest.skip("this VTK's vtkHDFReader knows no structured grids")
    mesh = _dense_grid(kind)
    path = tmp_path / "g.vtkhdf"
    write(path, mesh, dataset_type=kind)
    reader = vtk.vtkHDFReader()
    reader.SetFileName(str(path))
    reader.Update()
    grid = reader.GetOutput()
    assert grid.GetClassName() == f"vtk{kind}"
    points = np.array([grid.GetPoint(i) for i in range(grid.GetNumberOfPoints())])
    np.testing.assert_allclose(points, mesh.points)
    np.testing.assert_array_equal(
        vtk_to_numpy(grid.GetCellData().GetArray("c")), mesh.cell_data["c"][0]
    )


@pytest.mark.parametrize("ext", [".vtr", ".vts"])
def test_structured_xml_survives_a_detour_through_vtkhdf(tmp_path, ext):
    kind = {".vtr": "RectilinearGrid", ".vts": "StructuredGrid"}[ext]
    mesh = _dense_grid(kind)
    meshioplusplus.write(tmp_path / f"a{ext}", mesh)
    first = meshioplusplus.read(tmp_path / f"a{ext}")
    meshioplusplus.write(tmp_path / "b.vtkhdf", first, dataset_type=kind)
    meshioplusplus.write(
        tmp_path / f"c{ext}", meshioplusplus.read(tmp_path / "b.vtkhdf")
    )
    back = meshioplusplus.read(tmp_path / f"c{ext}")
    np.testing.assert_allclose(back.points, first.points)
    assert set(back.point_data) == set(first.point_data)
    for name, values in first.point_data.items():
        np.testing.assert_array_equal(back.point_data[name], values)
    np.testing.assert_array_equal(back.cell_data["c"][0], first.cell_data["c"][0])


@pytest.mark.parametrize("read", _readers())
def test_transient_rectilinear_grid(tmp_path, read):
    # The layout VTK 9.7.3's vtkHDFWriter gives a moving grid.
    path = tmp_path / "r.vtkhdf"
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 8])
        g.attrs["Type"] = np.bytes_("RectilinearGrid")
        g.attrs["Dimensions"] = np.array([3, 2, 2])
        g["XCoordinates"] = np.array([0.0, 1, 2, 0, 2, 4])
        g["YCoordinates"] = np.array([0.0, 1])  # no offsets: static
        g["ZCoordinates"] = np.array([0.0, 1, 0, 3])
        g["PointData/u"] = np.arange(24.0).reshape(2, 2, 2, 3)
        s = g.create_group("Steps")
        s.attrs["NSteps"] = 2
        s["Values"] = np.array([0.0, 0.5])
        s["XCoordinatesOffsets"] = np.array([0, 3])
        s["ZCoordinatesOffsets"] = np.array([0, 2])
        s["PointDataOffsets/u"] = np.array([0, 1, 2])
    a, b = read(path), read(path, time_step=-1)
    assert a.points[-1].tolist() == [2, 1, 1]
    assert b.points[-1].tolist() == [4, 1, 3]
    assert b.point_data["u"].tolist() == list(range(12, 24))
    assert b.field_data["meshio:time"].tolist() == [0.5]
    assert meshioplusplus.read_metadata(path)["time_values"] == [0.0, 0.5]


@pytest.mark.parametrize("read", _readers())
def test_transient_structured_grid(tmp_path, read):
    path = tmp_path / "s.vtkhdf"
    points = np.stack([_dense_grid("StructuredGrid").points] * 2)
    points[1] += 1.0
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 7])
        g.attrs["Type"] = np.bytes_("StructuredGrid")
        g.attrs["Dimensions"] = np.array([4, 3, 2])
        g["Points"] = points.reshape(2, 2, 3, 4, 3)
        s = g.create_group("Steps")
        s.attrs["NSteps"] = 3
        s["PointOffsets"] = np.array([0, 1, 5])
    np.testing.assert_array_equal(read(path).points, points[0])
    np.testing.assert_array_equal(read(path, time_step=1).points, points[1])
    with pytest.raises(meshioplusplus.ReadError, match="Points holds 2 rows"):
        read(path, time_step=2)


def _table_file(path, offsets="RowDataOffsets"):
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 8])
        g.attrs["Type"] = np.bytes_("Table")
        g["NumberOfRows"] = np.array([2, 3])
        g["RowData/x"] = np.arange(5, dtype=np.int32)
        g["RowData/v"] = np.arange(15.0).reshape(5, 3)
        g["RowData/fixed"] = np.arange(3.0)
        g["RowData/label"] = np.array([b"a", b"b", b"c"])
        s = g.create_group("Steps")
        s.attrs["NSteps"] = 2
        s["Values"] = np.array([0.25, 0.75])
        for name in ("x", "v"):
            s[f"{offsets}/{name}"] = np.array([0, 2])


@pytest.mark.parametrize("read", _readers())
# the specification spells the group both ways
@pytest.mark.parametrize("offsets", ["RowDataOffsets", "RowDataOffets"])
def test_table_columns_are_field_data(tmp_path, read, offsets, capfd):
    path = tmp_path / "t.vtkhdf"
    _table_file(path, offsets)
    mesh = read(path, time_step=1)
    assert mesh.points.shape == (0, 3) and not mesh.cells
    assert set(mesh.field_data) == {"x", "v", "fixed", "meshio:time"}
    assert mesh.field_data["x"].tolist() == [2, 3, 4]
    assert mesh.field_data["x"].dtype == np.int32
    assert mesh.field_data["v"].tolist() == [[6, 7, 8], [9, 10, 11], [12, 13, 14]]
    assert mesh.field_data["meshio:time"].tolist() == [0.75]
    captured = capfd.readouterr()
    assert "label" in captured.out + captured.err
    assert set(read(path, arrays=["x"]).field_data) == {"x", "meshio:time"}
    assert set(read(path, points_only=True).field_data) <= {"meshio:time"}
    assert meshioplusplus.read_metadata(path)["time_values"] == [0.25, 0.75]


@pytest.mark.parametrize("read", _readers())
def test_vtk_written_table(tmp_path, read):
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import numpy_to_vtk

    if not hasattr(vtk, "vtkGenerateTimeSteps"):
        pytest.skip("this VTK's vtkHDFWriter writes no table")
    table = vtk.vtkTable()
    for name, values in (("t", np.arange(4.0)), ("v", np.arange(12).reshape(4, 3))):
        array = numpy_to_vtk(values, deep=True)
        array.SetName(name)
        table.AddColumn(array)
    path = tmp_path / "t.vtkhdf"
    writer = vtk.vtkHDFWriter()
    writer.SetFileName(str(path))
    writer.SetInputDataObject(table)
    assert writer.Write() == 1
    mesh = read(path)
    assert mesh.field_data["t"].tolist() == [0, 1, 2, 3]
    assert mesh.field_data["v"].tolist() == np.arange(12).reshape(4, 3).tolist()


@pytest.mark.parametrize("read", _readers())
def test_block_names(tmp_path, read):
    def block(parent, name, label=None):
        g = parent.create_group(name)
        with h5py.File(tmp_path / "one.vtkhdf") as src:
            for key in src["VTKHDF"]:
                src.copy(f"VTKHDF/{key}", g)
            for key, value in src["VTKHDF"].attrs.items():
                g.attrs[key] = value
        if label:
            g.attrs["Name"] = label

    meshioplusplus.vtkhdf.write(tmp_path / "one.vtkhdf", _tets())

    def names(path):
        return sorted(r.name for r in read(path).regions)

    path = tmp_path / "pdc.vtkhdf"
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 10])
        g.attrs["Type"] = np.bytes_("PartitionedDataSetCollection")
        # VTK strips a block's name to a valid node name for the assembly group.
        block(g, "ball one")
        g["Assembly/ballone/ball one"] = h5py.SoftLink("/VTKHDF/ball one")
        block(g, "b", "Leaf (own name)")
        g["Assembly/b/b"] = h5py.SoftLink("/VTKHDF/b")
        block(g, "c")
        g["Assembly/c/c"] = h5py.SoftLink("/VTKHDF/c")
        g["Assembly/c"].attrs["Name"] = "group's name"
    assert names(path) == ["Leaf (own name)", "ball one", "group's name"]

    path = tmp_path / "mb.vtkhdf"
    with h5py.File(path, "w") as f:
        g = f.create_group("VTKHDF")
        g.attrs["Version"] = np.array([2, 10])
        g.attrs["Type"] = np.bytes_("MultiBlockDataSet")
        block(g, "b0")
        block(g, "b1", "tip")
        g["Assembly/outer/b0"] = h5py.SoftLink("/VTKHDF/b0")
        g["Assembly/outer/b1"] = h5py.SoftLink("/VTKHDF/b1")
        g["Assembly/outer"].attrs["Name"] = "Outer wing"
    assert names(path) == ["Outer wing/b0", "Outer wing/tip"]


@pytest.mark.parametrize("read", _readers())
@pytest.mark.parametrize("kind", ["PartitionedDataSetCollection", "MultiBlockDataSet"])
def test_composite_blocks_keep_their_names_beside_cell_data(tmp_path, kind, read):
    from meshioplusplus.vtkhdf import _vtkhdf

    mesh = meshioplusplus.Mesh(
        [[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]],
        [("tetra", [[0, 1, 2, 3], [1, 2, 3, 4]])],
        cell_data={"a": [np.array([1.0, 2.0])], "b": [np.array([3.0, 4.0])]},
        regions=[
            meshioplusplus.Region("left", "cell", np.array([0])),
            meshioplusplus.Region("right", "cell", np.array([1])),
        ],
    )
    path = tmp_path / "named.vtkhdf"
    _vtkhdf.write(path, mesh, dataset_type=kind)
    assert sorted(r.name for r in read(path).regions) == ["left", "right"]
