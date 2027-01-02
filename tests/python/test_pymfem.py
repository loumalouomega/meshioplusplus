"""The PyMFEM bridge (roadmap 4.16.2): the payload anywhere, the rest where it is."""

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import Mesh, Region, _pymfem
from meshioplusplus._interop import InteropError


def _cube(n=2, cell_type="tetra"):
    mesh = meshioplusplus.box((n, n, n), cell_type=cell_type)
    points = np.asarray(mesh.points)
    count = len(mesh.cells[0].data)
    return Mesh(
        points,
        mesh.cells,
        point_data={"T/x": points[:, 0] * 2 + 1, "u": points * [1, 2, 3]},
        cell_data={"rho": [np.arange(float(count))]},
        regions=[
            Region("left", "cell", np.arange(count // 2 + 1)),
            Region("right", "cell", np.arange(count // 2, count)),
            Region("first", "side", [[0, 0], [0, 1]]),
        ],
    )


def test_payload():
    mesh = _cube(1)
    mesh.point_data["T_x"] = np.zeros(8)
    mesh.point_data["text"] = np.array(["a"] * 8)
    mesh.point_data["mdpa:id"] = np.arange(8)
    count = len(mesh.cells[0].data)
    mesh.cell_data["mfem:attribute"] = [np.ones(count, dtype=int)]
    out, names, notes = _pymfem._to_mfem_payload(mesh)
    assert names == {"T/x": "T_x", "u": "u", "rho": "rho"}
    assert set(out.point_data) == {"T/x", "u"} and len(notes) == 2
    assert set(out.cell_data) == {"rho", "mfem:attribute"}
    assert "text" in mesh.point_data
    out, names, _ = _pymfem._to_mfem_payload(mesh, data=False)
    assert not names and set(out.cell_data) == {"mfem:attribute"}


def test_missing():
    if meshioplusplus.has_mfem():
        pytest.skip("PyMFEM is installed")
    with pytest.raises(ImportError, match="pip install mfem"):
        meshioplusplus.to_mfem(_cube(1))
    with pytest.raises(ImportError, match="pip install mfem"):
        meshioplusplus.from_mfem(None)


@pytest.fixture
def ser():
    return pytest.importorskip("mfem.ser")


@pytest.mark.parametrize("cell_type", ["tetra", "hexahedron", "wedge"])
def test_round_trip(ser, cell_type):
    mesh = _cube(2, cell_type)
    count = len(mesh.cells[0].data)
    result = meshioplusplus.to_mfem(mesh)
    assert result.mesh.GetNE() == count and result.mesh.GetNBE() == 2
    volume = sum(result.mesh.GetElementVolume(i) for i in range(count))
    assert volume == pytest.approx(1)
    assert {name: d for name, (d, _) in result.names.items()} == {
        "left": 3,
        "right": 3,
        "first": 2,
    }
    for name, region in (("left", mesh.regions[0]), ("right", mesh.regions[1])):
        attributes = result.names[name][1]
        members = [i for i in range(count) if result.mesh.GetAttribute(i) in attributes]
        assert members == np.asarray(region.entries).tolist()
    assert result.functions["u"].FESpace().GetVDim() == 3
    back = meshioplusplus.from_mfem(result)
    np.testing.assert_array_equal(back.points, mesh.points)
    np.testing.assert_array_equal(back.cells[0].data, mesh.cells[0].data)
    for name, values in mesh.point_data.items():
        np.testing.assert_array_equal(back.point_data[name], values)
    np.testing.assert_array_equal(back.cell_data["rho"][0], mesh.cell_data["rho"][0])
    regions = {r.name: r for r in back.regions}
    for region in mesh.regions[:2]:
        np.testing.assert_array_equal(regions[region.name].entries, region.entries)
    assert len(regions["first"].entries) == 2


@pytest.mark.parametrize("cell_type", ["triangle", "tetra", "hexahedron"])
@pytest.mark.parametrize("order", [2, 3])
def test_curved(ser, cell_type, order):
    """A field on a curved mesh is the same polynomial in both."""
    mesh = (
        meshioplusplus.rectangle((2, 2), cell_type=cell_type)
        if cell_type == "triangle"
        else meshioplusplus.box((2, 2, 2), cell_type=cell_type)
    )
    mesh = meshioplusplus.convert_cells(mesh, "elevate", order=order, full=True)
    points = np.array(mesh.points, dtype=float)
    points[:, 0] += 0.1 * points[:, 1] ** 2
    mesh = Mesh(points, mesh.cells, point_data={"f": points[:, 0] - 2 * points[:, 1]})
    result = meshioplusplus.to_mfem(mesh)
    assert result.mesh.GetNodes() is not None
    f = result.functions["f"]
    rule = ser.IntRules.Get(result.mesh.GetElementBaseGeometry(0), 4)
    for e in range(result.mesh.GetNE()):
        transformation = result.mesh.GetElementTransformation(e)
        for q in range(rule.GetNPoints()):
            at = rule.IntPoint(q)
            transformation.SetIntPoint(at)
            x = transformation.Transform(at)
            assert f.GetValue(e, at) == pytest.approx(x[0] - 2 * x[1], abs=1e-12)
    back = meshioplusplus.from_mfem(result)
    assert back.cells[0].data.shape == mesh.cells[0].data.shape
    np.testing.assert_allclose(
        back.point_data["f"], back.points[:, 0] - 2 * back.points[:, 1], atol=1e-12
    )


def test_a_function_of_another_mesh(ser):
    a, b = meshioplusplus.to_mfem(_cube(1)), meshioplusplus.to_mfem(_cube(2))
    with pytest.raises(InteropError, match="another mesh"):
        meshioplusplus.from_mfem(a.mesh, b.functions)


def test_poisson(ser):
    """-Laplace(T) = 0 with a linear exact solution, solved by MFEM."""
    mesh = _cube(3)
    mesh.point_data, mesh.regions = {}, []
    target = meshioplusplus.to_mfem(mesh).mesh
    assert target.GetNBE() == 6 * 3 * 3 * 2 and target.bdr_attributes.ToList() == [1]
    space = ser.FiniteElementSpace(target, ser.H1_FECollection(1, 3))

    class Exact(ser.PyCoefficient):
        def EvalValue(self, x):
            return 1 + 2 * x[0] - 3 * x[1] + 0.5 * x[2]

    T = ser.GridFunction(space)
    T.Assign(0.0)
    essential = ser.intArray([1])
    T.ProjectBdrCoefficient(Exact(), essential)
    dofs = ser.intArray()
    space.GetEssentialTrueDofs(essential, dofs)
    assert 0 < dofs.Size() < space.GetTrueVSize()
    a = ser.BilinearForm(space)
    a.AddDomainIntegrator(ser.DiffusionIntegrator())
    a.Assemble()
    b = ser.LinearForm(space)
    b.Assign(0.0)
    A, X, B = ser.OperatorPtr(), ser.Vector(), ser.Vector()
    a.FormLinearSystem(dofs, T, b, A, X, B)
    matrix = ser.OperatorHandle2SparseMatrix(A)
    ser.PCG(matrix, ser.GSSmoother(matrix), B, X, 0, 200, 1e-28, 0.0)
    a.RecoverFEMSolution(X, b, T)
    back = meshioplusplus.from_mfem(target, {"T": T})
    x, y, z = back.points.T
    np.testing.assert_allclose(
        back.point_data["T"], 1 + 2 * x - 3 * y + 0.5 * z, atol=1e-10
    )
