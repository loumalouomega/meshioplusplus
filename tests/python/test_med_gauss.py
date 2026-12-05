"""MED Gauss localisations and element-nodal fields (roadmap 8.3).

The fixtures were written by MEDCoupling 9.15 (tests/python/meshes/med/README.md):
an independent MED writer, so a value read here sits where MEDCoupling put it.
"""

import pathlib

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus._ip_rules import fit_reference_affine, reference_corners
from meshioplusplus.med import _med

h5py = pytest.importorskip("h5py")

MESHES = pathlib.Path(__file__).resolve().parent / "meshes" / "med"
GAUSS = MESHES / "gauss_medcoupling.med"
ELNO = MESHES / "elno_medcoupling.med"

G = 1.0 / np.sqrt(3.0)
LO, HI = 0.5 * (1.0 - G), 0.5 * (1.0 + G)
TA, TB = 0.1381966011250105, 0.5854101966249685


def _core_has_hdf5():
    return bool(getattr(mio._core, "__has_hdf5__", False))


def _lfs(path):
    if path.stat().st_size < 1024 and path.read_bytes().startswith(b"version https"):
        pytest.skip(f"{path.name} is a Git LFS pointer")
    return path


def _shape(cell_type, xi):
    u, v, w = (list(xi) + [0.0, 0.0])[:3]
    if cell_type == "tetra":
        return np.array([1 - u - v - w, u, v, w])
    return np.array(
        [
            (1 - u) * (1 - v) * (1 - w),
            u * (1 - v) * (1 - w),
            u * v * (1 - w),
            (1 - u) * v * (1 - w),
            (1 - u) * (1 - v) * w,
            u * (1 - v) * w,
            u * v * w,
            (1 - u) * v * w,
        ]
    )


def _physical(mesh, name, cell_type):
    block = next(c for c in mesh.cells if c.type == cell_type)
    xs = np.asarray(mesh.field_data[f"meshio:ip_coords:{name}:{cell_type}"])
    return np.array([_shape(cell_type, x) @ mesh.points[block.data[0]] for x in xs])


# MEDCoupling's own physical Gauss positions for the fixture
# (MEDCouplingFieldDouble.getLocalizationOfDiscr), in MED's point order.
HEX_PHYS = np.array(
    [
        [LO, LO, LO],
        [LO, HI, LO],
        [HI, LO, LO],
        [HI, HI, LO],
        [LO, LO, HI],
        [LO, HI, HI],
        [HI, LO, HI],
        [HI, HI, HI],
    ]
)
TET_PHYS = np.array(
    [
        [2 + TA, TB, TA],
        [2 + TA, TA, TB],
        [2 + TA, TA, TA],
        [2 + TB, TA, TA],
    ]
)


def _engines():
    out = [pytest.param(_med.read, id="python")]
    if _core_has_hdf5():
        out.insert(0, pytest.param(lambda p: mio.read(p, file_format="med"), id="core"))
    return out


@pytest.mark.parametrize("read", _engines())
def test_localisation_lands_where_medcoupling_put_it(read):
    mesh = read(_lfs(GAUSS))
    np.testing.assert_allclose(_physical(mesh, "stress", "hexahedron"), HEX_PHYS)
    np.testing.assert_allclose(_physical(mesh, "stress", "tetra"), TET_PHYS)
    # Weights in meshio++'s [0, 1] frame sum to its reference measure.
    w_hex = np.asarray(mesh.field_data["meshio:ip_weights:stress:hexahedron"])
    w_tet = np.asarray(mesh.field_data["meshio:ip_weights:stress:tetra"])
    np.testing.assert_allclose(w_hex, np.full(8, 0.125))
    np.testing.assert_allclose(w_tet, np.full(4, 1.0 / 24.0))


def test_core_pads_the_smaller_block_to_the_field_layout():
    if not _core_has_hdf5():
        pytest.skip("C++ core built without HDF5")
    mesh = mio.read(_lfs(GAUSS), file_format="med")
    layout = np.asarray(mesh.field_data["meshio:ip:stress"]).ravel()
    assert layout.tolist()[:2] == [8, 2]
    hexa, tet = (np.asarray(a) for a in mesh.cell_data["stress"])
    assert hexa.shape == (1, 16) and tet.shape == (1, 16)
    assert np.all(np.isnan(tet[0, 8:])) and np.all(np.isfinite(tet[0, :8]))


@pytest.mark.parametrize("read", _engines())
def test_element_nodal_values_follow_meshio_node_order(read):
    mesh = read(_lfs(ELNO))
    for block, values in zip(mesh.cells, mesh.cell_data["T"]):
        values = np.asarray(values).reshape(len(block.data), -1)
        npc = block.data.shape[1]
        expect = mesh.points[block.data] @ np.array([1.0, 10.0, 100.0])
        np.testing.assert_allclose(values[:, :npc], expect)


def _mixed_mesh():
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
            [2, 0, 0],
            [3, 0, 0],
            [2, 1, 0],
            [2, 0, 1],
        ],
        dtype=float,
    )
    cells = [
        ("hexahedron", np.array([[0, 1, 2, 3, 4, 5, 6, 7]])),
        ("tetra", np.array([[8, 9, 10, 11]])),
    ]
    mesh = mio.Mesh(pts, cells)
    mesh.point_data["S"] = np.column_stack([pts[:, 0], 10 * pts[:, 1] + pts[:, 2]])
    return mesh


def test_written_gauss_field_names_its_localisations(tmp_path):
    if not _core_has_hdf5():
        pytest.skip("C++ core built without HDF5")
    mesh = _mixed_mesh()
    ip = mio.points_to_ip(mesh, rule_id=2, drop_source=True)
    out = tmp_path / "gauss.med"
    mio.write(out, ip, file_format="med")
    with h5py.File(out, "r") as f:
        ts = f["CHA/S"][next(iter(f["CHA/S"]))]
        nga = {k: int(ts[k]["MED_NO_PROFILE_INTERNAL"].attrs["NGA"]) for k in ts}
        assert nga == {"MAI.HE8": 8, "MAI.TE4": 4}
        for k in ts:
            loc = ts[k].attrs["GAU"].decode().strip()
            assert loc and loc in f["GAUSS"]
        # COO is MED's own reference element (MEDCoupling's default).
        coo = f["GAUSS"][ts["MAI.HE8"].attrs["GAU"].decode().strip()]["COO"][()]
        np.testing.assert_allclose(
            coo.reshape(3, 8).T.ravel(), _med._MED_REFERENCE["hexahedron"]
        )
    back = mio.read(out, file_format="med")
    for a, b in zip(ip.cell_data["S"], back.cell_data["S"]):
        np.testing.assert_array_equal(np.asarray(a), np.asarray(b))
    # Each block extrapolates with its own rule: a linear field comes back.
    rec = mio.ip_to_points(back)
    np.testing.assert_allclose(rec.point_data["S"], mesh.point_data["S"], atol=1e-12)


def test_python_writer_matches_the_core(tmp_path):
    if not _core_has_hdf5():
        pytest.skip("C++ core built without HDF5")
    core = mio.read(_lfs(GAUSS), file_format="med")
    out = tmp_path / "py.med"
    _med.write(out, core)
    back = mio.read(out, file_format="med")
    for a, b in zip(core.cell_data["stress"], back.cell_data["stress"]):
        np.testing.assert_array_equal(np.asarray(a), np.asarray(b))
    for key, value in core.field_data.items():
        if key.startswith("meshio:ip_"):
            np.testing.assert_allclose(back.field_data[key], value)


def test_element_nodal_write_is_an_elno_support(tmp_path):
    if not _core_has_hdf5():
        pytest.skip("C++ core built without HDF5")
    mesh = _mixed_mesh()
    mesh.point_data["T"] = mesh.points @ np.array([1.0, 10.0, 100.0])
    ip = mio.points_to_ip(mesh, arrays=["T"], rule_id=0, drop_source=True)
    for writer in ("core", "python"):
        out = tmp_path / f"elno_{writer}.med"
        if writer == "core":
            mio.write(out, ip, file_format="med")
        else:
            _med.write(out, ip)
        with h5py.File(out, "r") as f:
            ts = f["CHA/T"][next(iter(f["CHA/T"]))]
            assert sorted(ts) == ["NOE.HE8", "NOE.TE4"]
            # MED's node order: the hexahedron's MED node 0 is meshio++'s node 4.
            co = ts["NOE.HE8"]["MED_NO_PROFILE_INTERNAL"]["CO"][()]
            assert co[0] == pytest.approx(100.0)
        back = mio.read(out, file_format="med")
        for a, b in zip(ip.cell_data["T"], back.cell_data["T"]):
            np.testing.assert_array_equal(np.asarray(a), np.asarray(b))


def test_python_reader_groups_points_by_entity(tmp_path):
    """Two cells of four nodes: MED keeps one entity's points together."""
    if not _core_has_hdf5():
        pytest.skip("C++ core built without HDF5")
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], float)
    mesh = mio.Mesh(pts, [("tetra", np.array([[0, 1, 2, 3], [1, 2, 3, 4]]))])
    mesh.point_data["T"] = pts @ np.array([1.0, 10.0, 100.0])
    ip = mio.points_to_ip(mesh, rule_id=0, drop_source=True)
    out = tmp_path / "two.med"
    mio.write(out, ip, file_format="med")
    py = _med.read(out)
    np.testing.assert_array_equal(
        np.asarray(py.cell_data["T"][0])[..., 0], np.asarray(ip.cell_data["T"][0])
    )


@pytest.mark.parametrize("cell_type", sorted(_med._MED_REFERENCE))
def test_med_reference_elements_are_affine_images(cell_type):
    corners = reference_corners(cell_type)
    assert corners is not None
    fit = fit_reference_affine(
        _med._med_corners(cell_type, _med._MED_REFERENCE[cell_type]), corners
    )
    assert fit is not None
    _, _, det = fit
    assert det > 0.0


_EDGES = {
    "line3": [(0, 1)],
    "triangle6": [(0, 1), (1, 2), (2, 0)],
    "quad8": [(0, 1), (1, 2), (2, 3), (3, 0)],
    "quad9": [(0, 1), (1, 2), (2, 3), (3, 0)],
    "tetra10": [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
    "hexahedron20": [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6)]
    + [(6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7)],
}
_EDGES["hexahedron27"] = _EDGES["hexahedron20"]
_FACES = {
    "quad9": [(0, 1, 2, 3)],
    "hexahedron27": [(0, 3, 7, 4), (1, 2, 6, 5), (0, 1, 5, 4), (3, 2, 6, 7)]
    + [(0, 1, 2, 3), (4, 5, 6, 7), tuple(range(8))],
}


def _one_cell(cell_type):
    """One straight-sided, sheared cell of ``cell_type`` and a linear field."""
    corners = reference_corners(cell_type)
    nodes = [corners]
    if cell_type in _EDGES:
        nodes.append([(corners[a] + corners[b]) / 2 for a, b in _EDGES[cell_type]])
    if cell_type in _FACES:
        nodes.append([corners[list(f)].mean(axis=0) for f in _FACES[cell_type]])
    ref = np.vstack(nodes)
    dim = ref.shape[1]
    shear = np.array([[2.0, 0.3, 0.1], [0.2, 3.0, 0.4], [0.1, 0.2, 4.0]])[:dim, :dim]
    pts = ref @ shear.T + np.arange(1.0, dim + 1.0)
    mesh = mio.Mesh(pts, [(cell_type, np.arange(len(pts))[None])])
    mesh.point_data["S"] = pts @ np.array([1.0, 10.0, 100.0])[:dim]
    return mesh


@pytest.mark.parametrize("writer", ["core", "python"])
@pytest.mark.parametrize(
    "cell_type",
    ["line", "line3", "triangle", "triangle6", "quad", "quad8", "quad9", "tetra"]
    + ["tetra10", "wedge", "pyramid", "hexahedron", "hexahedron20", "hexahedron27"],
)
def test_written_localisation_matches_the_connectivity(tmp_path, cell_type, writer):
    """A localisation's COO is the reference element in MED's node order: its
    affine image through the written connectivity is the cell itself, and the
    Gauss points come back where they were (MEDCoupling 9.15's defaults for
    triangle6, hexahedron20 and hexahedron27 fail the first check)."""
    if not _core_has_hdf5():
        pytest.skip("C++ core built without HDF5")
    if cell_type in ("wedge", "pyramid"):
        pts = reference_corners(cell_type) @ np.diag([2.0, 3.0, 4.0]) + 1.0
        mesh = mio.Mesh(pts, [(cell_type, np.arange(len(pts))[None])])
        mesh.point_data["S"] = pts @ np.array([1.0, 10.0, 100.0])
    else:
        mesh = _one_cell(cell_type)
    ip = mio.points_to_ip(mesh, rule_id=2, drop_source=True)
    out = tmp_path / f"{cell_type}.med"
    mio.write(out, ip, file_format="med")
    if writer == "python":
        # The Python writer takes the rule from meshio:ip_coords, which every
        # reader attaches (points_to_ip names only its order).
        ip = mio.read(out, file_format="med")
        _med.write(out, ip)
    with h5py.File(out, "r") as f:
        ts = f["CHA/S"][next(iter(f["CHA/S"]))]
        (supp,) = list(ts)
        loc = f["GAUSS"][ts[supp].attrs["GAU"].decode().strip()]
        dim = int(loc.attrs["DIM"])
        coo = loc["COO"][()].reshape(dim, -1).T
    # The written connectivity, in MED's node order, against COO.
    cells = _med._med_cells_for_write(cell_type, np.arange(len(mesh.points))[None])
    phys = mesh.points[np.asarray(cells)[0], :dim]
    assert fit_reference_affine(coo, phys) is not None
    back = mio.read(out, file_format="med")
    for key in (f"meshio:ip_coords:S:{cell_type}", f"meshio:ip_weights:S:{cell_type}"):
        assert key in back.field_data
    np.testing.assert_allclose(
        np.asarray(back.cell_data["S"][0]), np.asarray(ip.cell_data["S"][0])
    )
    # Extrapolating the read field is the same as extrapolating the written one.
    np.testing.assert_allclose(
        mio.ip_to_points(back).point_data["S"],
        mio.ip_to_points(ip).point_data["S"],
        atol=1e-9 * (1 + np.abs(mesh.point_data["S"]).max()),
    )
