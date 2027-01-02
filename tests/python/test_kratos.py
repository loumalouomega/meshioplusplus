"""The Kratos bridge (roadmap 4.16.2): the payload anywhere, the rest where Kratos is."""

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import Mesh, Region, _kratos, _node_order
from meshioplusplus._common import num_nodes_per_cell
from meshioplusplus._interop import InteropError


def _cube(n=2, cell_type="tetra"):
    mesh = meshioplusplus.box((n, n, n), cell_type=cell_type)
    points = np.asarray(mesh.points)
    skin = meshioplusplus.extract_surface(mesh)
    top = [
        row
        for row in np.asarray(skin.cells[0].data).tolist()
        if (np.asarray(skin.points)[row][:, 2] == 1).all()
    ]
    index = {tuple(p): i for i, p in enumerate(points.tolist())}
    top = [[index[tuple(skin.points[i].tolist())] for i in row] for row in top]
    count = len(mesh.cells[0].data)
    from meshioplusplus._facets import FacetIndex

    facets = FacetIndex(mesh)
    sides = [facets._map[tuple(sorted(row))].first for row in top]
    return Mesh(
        points,
        [(cell_type, mesh.cells[0].data)],
        point_data={"TEMPERATURE": points[:, 0] * 2 + 1, "mine": points[:, 0]},
        cell_data={"DENSITY": [np.arange(float(count)) + 0.5]},
        regions=[
            Region("Parts/left", "cell", np.arange(count // 2 + 1)),
            Region("Parts/right", "cell", np.arange(count // 2, count)),
            Region("top", "side", sides),
            Region("corner", "point", [0, 1]),
        ],
    )


def test_payload():
    mesh = _cube()
    payload = _kratos._to_kratos_payload(mesh)
    assert payload.dim == 3
    assert [e.name for e in payload.elements] == ["Element3D4N"]
    assert [c.name for c in payload.conditions] == ["SurfaceCondition3D3N"]
    assert len(payload.conditions[0].ids) == 8
    np.testing.assert_array_equal(
        payload.elements[0].nodes, np.asarray(mesh.cells[0].data) + 1
    )
    assert list(payload.parts) == ["Parts/left", "Parts/right", "top", "corner"]
    nodes, elements, conditions = payload.parts["top"]
    assert len(elements) == 0 and len(conditions) == 8
    assert (payload.points[nodes - 1, 2] == 1).all() and len(nodes) == 9
    np.testing.assert_array_equal(payload.parts["corner"][0], [1, 2])


def test_payload_planar_and_names():
    mesh = meshioplusplus.rectangle((2, 1), cell_type="triangle")
    mesh.regions = [Region("edge", "side", [[0, 0]]), Region("a.b", "cell", [0])]
    payload = _kratos._to_kratos_payload(mesh, {"triangle": "Laplacian2D3N"})
    assert payload.dim == 2
    assert payload.elements[0].name == "Laplacian2D3N"
    assert payload.conditions[0].name == "LineCondition2D2N"
    assert list(payload.parts) == ["edge", "a_b"] and payload.notes
    payload = _kratos._to_kratos_payload(mesh, dim=3)
    assert payload.elements[0].name == "SurfaceElement3D3N"
    with pytest.raises(InteropError, match="dim"):
        _kratos._to_kratos_payload(meshioplusplus.box(), dim=2)
    with pytest.raises(InteropError, match="wedge18"):
        _kratos._to_kratos_payload(Mesh(np.zeros((18, 3)), [("wedge18", [range(18)])]))


def test_payload_shares_a_facet_the_mesh_has():
    """A side region's facet that is a cell already is that condition, once."""
    mesh = _cube(1)
    side = next(r for r in mesh.regions if r.kind == "side")
    cell, facet = np.asarray(side.entries)[0]
    from meshioplusplus._facets import facet_nodes

    row = facet_nodes(mesh, int(cell), int(facet))[1]
    both = Mesh(
        mesh.points,
        [*mesh.cells, ("triangle", [row[1:] + row[:1]])],
        regions=mesh.regions,
    )
    payload = _kratos._to_kratos_payload(both)
    assert sum(len(c.ids) for c in payload.conditions) == len(side.entries)
    assert len(payload.parts["top"][2]) == len(side.entries)


def test_payload_keeps_ids_and_properties():
    mesh = _cube(1)
    count = len(mesh.cells[0].data)
    mesh.point_data["mdpa:id"] = np.arange(8) * 10 + 5
    mesh.cell_data["mdpa:id"] = [np.arange(count) + 100]
    mesh.cell_data["gmsh:physical"] = [np.arange(count) % 2 + 1]
    payload = _kratos._to_kratos_payload(mesh)
    np.testing.assert_array_equal(payload.node_ids, np.arange(8) * 10 + 5)
    np.testing.assert_array_equal(payload.elements[0].ids, np.arange(count) + 100)
    np.testing.assert_array_equal(
        payload.elements[0].properties, np.arange(count) % 2 + 1
    )
    assert payload.elements[0].nodes.min() == 5


def test_missing():
    if meshioplusplus.has_kratos():
        pytest.skip("Kratos is installed")
    with pytest.raises(ImportError, match="pip install KratosMultiphysics"):
        meshioplusplus.to_kratos_model_part(_cube(1), None)
    with pytest.raises(ImportError, match="pip install KratosMultiphysics"):
        meshioplusplus.from_kratos_model_part(None)


# --------------------------------------------------------------------------- #
# with Kratos                                                                  #
# --------------------------------------------------------------------------- #
@pytest.fixture
def KM():
    module = pytest.importorskip("KratosMultiphysics")
    module.Logger.GetDefaultOutput().SetSeverity(module.Logger.Severity.WARNING)
    return module


@pytest.fixture
def model(KM):
    return KM.Model()


def test_round_trip(KM, model):
    mesh = _cube()
    part = meshioplusplus.to_kratos_model_part(mesh, model.CreateModelPart("Main"))
    assert part.ProcessInfo[KM.DOMAIN_SIZE] == 3
    assert part.NumberOfElements() == len(mesh.cells[0].data)
    assert sum(e.GetGeometry().Volume() for e in part.Elements) == pytest.approx(1)
    parts = part.GetSubModelPart("Parts")
    assert set(parts.GetSubModelPartNames()) == {"left", "right"}
    top = part.GetSubModelPart("top")
    assert sum(c.GetGeometry().Area() for c in top.Conditions) == pytest.approx(1)
    assert all(c.GetGeometry().UnitNormal()[2] > 0.99 for c in top.Conditions)

    back = meshioplusplus.from_kratos_model_part(part)
    np.testing.assert_array_equal(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    assert [c.type for c in back.cells] == ["tetra", "triangle"]
    assert set(back.point_data) == {"TEMPERATURE"}
    np.testing.assert_array_equal(
        back.point_data["TEMPERATURE"], mesh.point_data["TEMPERATURE"]
    )
    assert set(back.cell_data) == {"DENSITY"}
    np.testing.assert_array_equal(
        back.cell_data["DENSITY"][0], mesh.cell_data["DENSITY"][0]
    )
    assert np.isnan(back.cell_data["DENSITY"][1]).all()
    regions = {(r.name, r.kind): r.entries for r in back.regions}
    assert set(regions) == {
        ("Parts", "cell"),
        ("Parts/left", "cell"),
        ("Parts/right", "cell"),
        ("top", "cell"),
        ("corner", "point"),
    }
    for region in mesh.regions[:2]:
        np.testing.assert_array_equal(regions[region.name, "cell"], region.entries)

    part = meshioplusplus.from_kratos_model_part(parts.GetSubModelPart("right"))
    assert "mdpa:id" in part.cell_data
    volume = meshioplusplus.mass_properties(part)["total"]["measure"]
    assert volume == pytest.approx(0.5)


KRATOS_TYPES = sorted(_kratos._CELL_DIM)


@pytest.mark.parametrize("cell_type", KRATOS_TYPES)
@pytest.mark.parametrize("dim", [2, 3])
def test_every_type(KM, model, cell_type, dim):
    if _kratos._CELL_DIM[cell_type] > dim:
        pytest.skip("not a planar cell")
    n = num_nodes_per_cell[cell_type]
    points = np.random.default_rng(1).random((n, 3))
    points[:, 2] *= dim == 3
    mesh = Mesh(points, [(cell_type, [np.arange(n)])])
    part = meshioplusplus.to_kratos_model_part(
        mesh, model.CreateModelPart("Main"), dim=dim
    )
    geometry = next(iter(part.Elements)).GetGeometry()
    order = _node_order.from_meshio("mdpa", cell_type, np.arange(n)[None])[0]
    assert [node.Id - 1 for node in geometry] == order.tolist()
    back = meshioplusplus.from_kratos_model_part(part)
    assert [c.type for c in back.cells] == [cell_type]
    np.testing.assert_array_equal(back.cells[0].data, [np.arange(n)])


def test_mixed_types(KM, model):
    mesh = Mesh(
        [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1.0]],
        [
            ("triangle", [[0, 1, 4], [0, 4, 3]]),
            ("quad", [[1, 2, 5, 4]]),
            ("line", [[0, 1]]),
            ("vertex", [[3]]),
        ],
    )
    part = meshioplusplus.to_kratos_model_part(mesh, model.CreateModelPart("Main"))
    back = meshioplusplus.from_kratos_model_part(part)
    assert [c.type for c in back.cells] == [c.type for c in mesh.cells]
    for ours, theirs in zip(mesh.cells, back.cells):
        np.testing.assert_array_equal(ours.data, theirs.data)


def test_data_kinds(KM, model):
    mesh = _cube(1)
    n, count = len(mesh.points), len(mesh.cells[0].data)
    u = np.arange(3.0 * n).reshape(n, 3)
    u[3] = np.nan
    mesh.point_data = {
        "DISPLACEMENT": u,
        "DISPLACEMENT_fixed_status": np.arange(n) % 2,
        "PARTITION_INDEX": np.arange(n),
        "VELOCITY": u[:, :2],
        "PRESSURE": u,
        "INTERNAL_FORCES_VECTOR": u,
    }
    mesh.cell_data = {
        "PARTITION_INDEX": [np.arange(count)],
        "VELOCITY": [np.arange(3.0 * count).reshape(count, 3)],
        "INTERNAL_FORCES_VECTOR": [np.arange(4.0 * count).reshape(count, 4)],
        "LOCAL_AXES_MATRIX": [np.arange(9.0 * count).reshape(count, 3, 3)],
    }
    part = meshioplusplus.to_kratos_model_part(mesh, model.CreateModelPart("Main"))
    assert part.GetNode(2).IsFixed(KM.DISPLACEMENT_Y)
    assert not part.GetNode(1).IsFixed(KM.DISPLACEMENT_Y)
    back = meshioplusplus.from_kratos_model_part(part)
    np.testing.assert_array_equal(
        back.point_data["DISPLACEMENT"], np.nan_to_num(u, nan=0.0)
    )
    np.testing.assert_array_equal(
        back.point_data["DISPLACEMENT_fixed_status"], np.arange(n) % 2
    )
    np.testing.assert_array_equal(back.point_data["PARTITION_INDEX"], np.arange(n))
    assert set(back.point_data) == {
        "DISPLACEMENT",
        "DISPLACEMENT_fixed_status",
        "PARTITION_INDEX",
        "VELOCITY",
    }
    for name, (values,) in mesh.cell_data.items():
        np.testing.assert_array_equal(back.cell_data[name][0], values)
    only = meshioplusplus.from_kratos_model_part(part, ["PARTITION_INDEX"])
    assert set(only.point_data) == set(only.cell_data) == {"PARTITION_INDEX"}
    with pytest.raises(InteropError, match="NOT_ONE"):
        meshioplusplus.from_kratos_model_part(part, ["NOT_ONE"])


def test_refuses_a_part_with_nodes(KM, model):
    part = model.CreateModelPart("Main")
    part.CreateNewNode(1, 0, 0, 0)
    with pytest.raises(InteropError, match="without nodes"):
        meshioplusplus.to_kratos_model_part(_cube(1), part)


@pytest.mark.parametrize("cell_type", ["tetra", "hexahedron"])
def test_mdpa_file(KM, model, tmp_path, cell_type):
    """Kratos reads the file we write, and we read the one it writes."""
    mesh = _cube(2, cell_type)
    mesh.point_data = {
        "TEMPERATURE": mesh.points[:, 0] + 0.25,
        "VELOCITY": mesh.points * [1, 2, 3],
    }
    mesh.cell_data["VELOCITY"] = [
        np.arange(3.0 * len(mesh.cells[0].data)).reshape(-1, 3)
    ]
    mesh.cell_data["GREEN_LAGRANGE_STRAIN_TENSOR"] = [
        np.arange(9.0 * len(mesh.cells[0].data)).reshape(-1, 9)
    ]
    mesh.regions = [r for r in mesh.regions if r.kind != "side"]
    meshioplusplus.write(tmp_path / "ours.mdpa", mesh)
    part = model.CreateModelPart("Main")
    part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
    part.AddNodalSolutionStepVariable(KM.VELOCITY)
    flags = KM.IO.READ | KM.IO.SKIP_TIMER
    KM.ModelPartIO(str(tmp_path / "ours"), flags).ReadModelPart(part)
    theirs = meshioplusplus.from_kratos_model_part(part)
    np.testing.assert_array_equal(theirs.points, mesh.points)
    np.testing.assert_array_equal(theirs.cells[0].data, mesh.cells[0].data)
    for name, values in mesh.point_data.items():
        np.testing.assert_array_equal(theirs.point_data[name], values)
    for name, (values,) in mesh.cell_data.items():
        found = theirs.cell_data[name][0]
        np.testing.assert_array_equal(found.reshape(values.shape), values)

    flags = KM.IO.WRITE | KM.IO.SKIP_TIMER
    KM.ModelPartIO(str(tmp_path / "theirs"), flags).WriteModelPart(part)
    for read in (meshioplusplus.mdpa.read, meshioplusplus._core.mdpa_read):
        back = read(str(tmp_path / "theirs.mdpa"))
        np.testing.assert_array_equal(back.points, mesh.points)
        np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
        np.testing.assert_array_equal(
            back.point_data["TEMPERATURE"], mesh.point_data["TEMPERATURE"]
        )
    assert {r.name for r in back.regions} >= {r.name for r in mesh.regions}


def test_poisson(KM, model):
    """-div(k grad T) = Q between fixed faces, solved by Kratos' Laplacian elements."""
    CD = pytest.importorskip("KratosMultiphysics.ConvectionDiffusionApplication")
    assert CD
    mesh = _cube(4)
    x, y, z = np.asarray(mesh.points).T
    exact = 1 + 2 * x - 3 * y + 0.5 * z
    boundary = ((mesh.points == 0) | (mesh.points == 1)).any(axis=1)
    mesh.point_data = {
        "TEMPERATURE": np.where(boundary, exact, 0.0),
        "TEMPERATURE_fixed_status": boundary.astype(int),
        "CONDUCTIVITY": np.full(len(mesh.points), 2.0),
        "HEAT_FLUX": np.zeros(len(mesh.points)),
    }
    mesh.cell_data = {}
    part = model.CreateModelPart("Main")
    settings = KM.ConvectionDiffusionSettings()
    settings.SetUnknownVariable(KM.TEMPERATURE)
    settings.SetDiffusionVariable(KM.CONDUCTIVITY)
    settings.SetVolumeSourceVariable(KM.HEAT_FLUX)
    part.ProcessInfo[KM.CONVECTION_DIFFUSION_SETTINGS] = settings
    meshioplusplus.to_kratos_model_part(
        mesh, part, elements={"tetra": "LaplacianElement3D4N"}
    )
    KM.VariableUtils().AddDof(KM.TEMPERATURE, part)
    solver = KM.ResidualBasedLinearStrategy(
        part,
        KM.ResidualBasedIncrementalUpdateStaticScheme(),
        KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()),
        False,
        False,
        False,
        False,
    )
    solver.Solve()
    assert not boundary.all()
    back = meshioplusplus.from_kratos_model_part(part, ["TEMPERATURE"])
    np.testing.assert_allclose(back.point_data["TEMPERATURE"], exact, atol=1e-10)
