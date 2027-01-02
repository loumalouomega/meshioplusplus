"""Every pipeline step, run by both engines.

`test_pipeline_spec.py` compares the two engines' *source*: the keys they read
and the defaults they name. This file runs them: each step of
`tools/pipeline_steps.json` has a chain here, which the Python engine and the
C++ engine apply to the same file, and the reports, warnings and written meshes
must agree. Leave optional keys out where a step has a usable default, so that
the defaults themselves are run. A new step needs a chain
(`test_every_step_has_a_chain`).
"""

import json
import pathlib

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus import _core

ROOT = pathlib.Path(__file__).resolve().parents[2]
SPEC = ROOT / "tools" / "pipeline_steps.json"
MESHES = pathlib.Path(__file__).parent / "meshes"
CUBE_CAD = MESHES / "cad_json" / "unit_cube.cad.json"
PIPE = MESHES / "mfem" / "nurbs" / "pipe-nurbs.mesh"

pytestmark = pytest.mark.skipif(
    not hasattr(_core, "run_pipeline_json") or not getattr(_core, "__has_zlib__", True),
    reason="needs the C++ pipeline engine",
)


def S(op, **keys):
    return {"Op": op, **keys}


def box(name, x0, x1, axis=0, **keys):
    """Select the cells of the slab ``x0 <= x[axis] <= x1``."""
    lo, hi = [-9.0] * 3, [9.0] * 3
    lo[axis], hi[axis] = x0, x1
    return S("Select", Name=name, Bbox=lo + hi, **keys)


HALVES = [box("lo", -1, 0.34), box("hi", 0.33, 2)]
QUADRATIC = S("ConvertCells", Mode="elevate", Order=2)
SKETCH = [
    S("Slice", Point=[0, 0, 0.1], Normal=[0, 0, 1], Chain=True),
    S("FitCurves", Tolerance=0.05),
]
MEASURE = json.dumps(
    {
        "elements": [
            {"name": "T", "fit": "plane", "region": "top"},
            {"name": "B", "fit": "plane", "region": "bottom"},
            {"name": "S", "fit": "plane", "region": "side"},
        ],
        "dimensions": [
            {
                "type": "distance",
                "between": ["T", "B"],
                "nominal": 1,
                "tolerance": 0.01,
            }
        ],
        "tolerances": [{"type": "flatness", "feature": "T", "limit": 0.01}],
    }
)

# name -> (the input mesh of `inputs`, or None; the steps). `@/` is the folder
# of the inputs, `{engine}` the engine's name.
CHAINS = {
    "Quality": ("block", S("Quality")),
    "Clean": ("block", S("Clean", Weld=True)),
    "Smooth": ("ball", S("Smooth", Iterations=3)),
    "Refine": ("block", S("Refine")),
    "Refine-marked": (
        "block",
        S("ToCell"),
        S("Refine", Array="t", Compare=">", Value=1.2, RecordHierarchy=True),
    ),
    "Decimate": ("ball", S("Decimate")),
    "DecimateVolume": ("block", S("DecimateVolume")),
    "Partition": ("block", S("Partition", Nparts=3, Method="sfc")),
    "Slice": ("block", S("Slice", Point=[0.4, 0.4, 0.4], Normal=[1, 0, 0])),
    "Section": ("block", S("Section", Point=[0.4, 0.4, 0.4], Normal=[1, 0, 0])),
    "Silhouette": ("ball", S("Silhouette", Normal=[0, 0, 1], Clearance=0.1)),
    "FitCurves": ("ball", *SKETCH),
    "Sections": ("ball", S("Sections", Direction=[0, 0, 1], Offsets=[-0.4, 0.1, 0.5])),
    "Gradient": ("block", S("Gradient", Array="t")),
    "Hessian": ("block", S("Hessian", Array="t")),
    "Curvature": ("ball", S("Curvature", RecordPrincipal=True, RecordArea=True)),
    "Normals": ("cube", S("Normals")),
    "Normals-split": ("cube", S("Normals", SplitAngle=30.0, CellNormals=True)),
    "FeatureEdges": ("cube", S("FeatureEdges")),
    "Segment": ("cube", S("Segment")),
    "Segment-fit": ("cube", S("Segment", Method="primitive")),
    "Select": (
        "cube",
        box("top", 0.99, 1.01, axis=2),
        S("Select", Name="near", Kind="point", Center=[0, 0, 0], Radius=0.6),
        S("Select", Name="half", Point=[0.5, 0.5, 0.5], Normal=[1, 0, 0], Mode="any"),
        S(
            "Select",
            Name="good",
            Quality="scaled_jacobian",
            QualityCompare=">",
            QualityValue=0.1,
        ),
        S("Select", Name="part", Component=0),
        S("Select", Name="face", Seed=[0.5, 0.5, 1.0], FeatureAngle=20.0),
        S("Select", Name="where", Kind="point", Where="t", Compare=">", Value=0.5),
    ),
    "FitPrimitives": ("cube", S("Segment"), S("FitPrimitives")),
    "ConstrainPrimitives": (
        "cube",
        S("Segment"),
        S("FitPrimitives"),
        S("ConstrainPrimitives", Force="1:2:perpendicular", Forbid="3:4:parallel"),
    ),
    "FitCad": (
        "cube",
        S("Segment"),
        S("FitCad", Path="@/fit.{engine}.step", Backend="native"),
    ),
    "RefinePatches": ("cube", S("Segment"), S("RefinePatches")),
    "EditRegions": (
        "cube",
        box("a", 0.99, 1.01, axis=2),
        box("b", -0.1, 0.01, axis=2),
        S("EditRegions", Edit="union", Inputs=["a", "b"], Output="ends", Dim=2, Tag=7),
    ),
    "RegionAdjacency": ("hexes", *HALVES, S("RegionAdjacency")),
    "FindInterface": ("hexes", *HALVES, S("FindInterface", RegionA="lo", RegionB="hi")),
    "SplitInterface": (
        "hexes",
        S("SplitInterface", Region="cut", AddCohesive=True),
    ),
    "QualityGate": ("block", S("QualityGate", Require=["scaled_jacobian >= 0.1"])),
    "CheckConformity": ("block", S("CheckConformity", AttachFlags=True)),
    "Diagnose": ("cube", S("Diagnose")),
    "CheckTetrahedra": ("block", S("CheckTetrahedra")),
    "FindIntersections": ("ball", S("FindIntersections")),
    "FindIntersections-other": (
        "ball",
        S("FindIntersections", Other="@/cube.vtu", AttachFlags=True, Require=False),
    ),
    "Thickness": ("ball", S("Thickness")),
    "Thickness-other": ("ball", S("Thickness", Other="@/larger.vtu", MaxDistance=1.0)),
    "RemoveIslands": ("cube", S("RemoveIslands", MinArea=0.1)),
    "FlipNormals": ("cube", S("FlipNormals")),
    "Clip": ("ball", S("Clip", Origin=[0, 0, 0.1], Normal=[0, 0, 1], Cap=True)),
    "ProfileSolid": ("ball", *SKETCH, S("ProfileSolid", Features="extrude:1")),
    "FaceSupport": (
        "solid",
        S("FaceSupport", Scan="@/cube.vtu", Tolerance=0.1),
    ),
    "RecognizeHoles": ("cube", S("Segment"), S("FitPrimitives"), S("RecognizeHoles")),
    "FitCadIterate": ("cube", S("FitCadIterate", MaxRounds=1, Backend="native")),
    "OffsetSurface": ("ball", S("OffsetSurface", Distance=0.1)),
    "Thicken": ("ball", S("Thicken", Thickness=0.1)),
    "Hollow": ("ball", S("Hollow", Wall=0.1)),
    "Measure": (
        "cube",
        box("top", 0.99, 1.01, axis=2),
        box("bottom", -0.1, 0.01, axis=2),
        box("side", -1, 0.01),
        S("Measure", Spec=MEASURE),
        S("AlignDatums", Primary="B", Secondary="S"),
    ),
    "Deviation": (
        "ball",
        S("Deviation", Reference="@/larger.vtu", Tolerance=0.05),
        S("DeviationRegions", Tolerance=0.01),
        S("Exaggerate", Scale=3.0),
        S("Colorize", Field="deviation:distance"),
    ),
    "BakeTexture": (
        "ball",
        S("Parameterize"),
        S("BakeTexture", Array="t", Width=64, Height=64),
    ),
    "Snapshot": ("ball", S("Snapshot", Path="@/s.{engine}.png", Width=60, Height=50)),
    "Repair": ("open", S("Repair")),
    "SplitNonManifold": ("ball", S("SplitNonManifold")),
    "FillHoles": ("open", S("FillHoles")),
    "FixCellOrientation": ("block", S("FixCellOrientation")),
    "Stitch": ("cube", S("Stitch")),
    "RemoveDegenerateFaces": ("cube", S("RemoveDegenerateFaces")),
    "ResolveSelfIntersections": ("ball", S("ResolveSelfIntersections")),
    "Wrap": ("ball", S("Wrap", CellSize=0.1, Relative=True)),
    "RepairLadder": ("open", S("RepairLadder")),
    "SobolevDeform": ("plate", S("SobolevDeform", Array="d", LengthScale=0.2)),
    "ConvexHull": ("cloud", S("ConvexHull")),
    "Delaunay2D": ("flat", S("Delaunay2D")),
    "Delaunay3D": ("cloud", S("Delaunay3D")),
    "EstimateNormals": ("cloud", S("EstimateNormals")),
    "FilterPoints": ("cloud", S("FilterPoints", StatisticalK=6, VoxelSize=0.1)),
    "ReconstructSurface": ("scan", S("ReconstructSurface", CellSize=0.15)),
    "LaplacianEigenmodes": ("ball", S("LaplacianEigenmodes", NumModes=4)),
    "Untangle": ("block", S("Untangle")),
    "PrepareMetric": ("block", S("PrepareMetric", Arrays=["m"], TargetVertices=300)),
    "ErrorMetric": ("block", S("ErrorMetric", Array="t", TargetVertices=300)),
    "UntangleCurved": (
        "block",
        QUADRATIC,
        S("CheckCurvedJacobian"),
        S("UntangleCurved"),
    ),
    "SweepPath": (
        "plate",
        S("SweepPath", RailPoints=[0, 0, 0, 0, 0, 1, 0, 1, 2], AllowFolded=True),
    ),
    "SweepHex": (
        None,
        S("Generate", Shape="box", Dims=[3, 3, 3], CellType="hexahedron"),
        S("ExtractSurface"),
        box("source", -0.01, 0.01, axis=2),
        box("target", 0.99, 1.01, axis=2),
        S("SweepHex"),
    ),
    "CleanQuads": (
        None,
        S("Generate", Shape="rectangle", Dims=[5, 5]),
        S("CleanQuads"),
    ),
    "PillowHex": ("hexes", S("PillowHex")),
    "VortexCriteria": ("block", S("VortexCriteria", Velocity="u")),
    "VectorFieldTopology": ("plate", S("VectorFieldTopology", Array="u")),
    "HelmholtzHodge": ("block", S("HelmholtzHodge", Array="u")),
    "Morph": ("block", S("Morph", Array="d")),
    "DeformArap": (
        "plate",
        box("clamp", -1, 0.01, Kind="point"),
        S(
            "DeformArap",
            HandlePoints=[48],
            HandlePositions=[1, 1, 0.3],
            FixedRegion="clamp",
        ),
    ),
    "DeformCage": (
        "ball",
        S("DeformCage", Cage="@/cage.vtu", CageDeformed="@/cage_moved.vtu"),
    ),
    "RegisterRigid": (
        "ball",
        S("Transform", Translate=[0.05, 0, 0]),
        S("RegisterRigid", Target="@/ball.vtu"),
    ),
    "RegisterLandmarks": (
        "cube",
        S(
            "RegisterLandmarks",
            SourcePoints=[0, 0, 0, 1, 0, 0, 0, 1, 0],
            TargetPoints=[1, 0, 0, 1, 1, 0, 0, 0, 0],
        ),
    ),
    "AutoAlign": (
        "cube",
        S("Transform", RotateAxis=[1, 2, 3], RotateDegrees=20),
        S("AutoAlign"),
    ),
    "ConvertCoordinates": ("ball", S("ConvertCoordinates", System="cylindrical")),
    "GeodesicDistance": ("ball", S("GeodesicDistance", Sources=[0])),
    "EstimateError": (
        "block",
        S("EstimateError", Array="t"),
        S("ErrorSize", TargetError=0.01),
    ),
    "Adapt": ("block", S("Adapt", Hsiz=0.3)),
    "DiscretizeLevelset": (
        "block",
        S("DataCalc", Expr="ls=t-0.7"),
        S("DiscretizeLevelset", LevelSet="ls", Hmax=0.3),
    ),
    "MeshDomain": ("cube", S("MeshDomain", Hsiz=0.4)),
    "Move": (
        "hexes",
        S("ConvertCells", Mode="simplexify"),
        box("lo", -1, 0.34),
        S("Move", Displacement="d", Moving=["lo"], Hmax=0.4),
    ),
    "Remesh": ("ball", S("Remesh", NumClusters=100)),
    "RemeshVolume": ("ball", S("RemeshVolume", CellSize=0.3)),
    "OptimizeVolume": ("block", S("OptimizeVolume")),
    "AdaptVolume": ("block", S("AdaptVolume", Hmin=0.1, Hmax=0.4, MaxIterations=2)),
    "AdaptSurface": ("ball", S("AdaptSurface", Hausd=0.01, MaxIterations=2)),
    "Isosurface": ("block", S("Isosurface", Array="t", Isovalue=0.7)),
    "Isosurface-many": ("block", S("Isosurface", Array="t", Isovalues=[0.4, 0.7])),
    "Voxelize": ("ball", S("Voxelize", CellSize=0.3)),
    "OctreeMesh": ("ball", S("OctreeMesh", MinSize=0.25, MaxSize=0.5)),
    "Octree": ("ball", S("Octree", MaxLevel=3)),
    "ComputeSdf": ("ball", S("ComputeSdf", CellSize=0.3)),
    "SubdivideSurface": ("ball", S("SubdivideSurface")),
    "ConvertUnits": ("block", S("ConvertUnits", Strict=False)),
    "Subdivide": ("hexes", S("Subdivide")),
    "Tessellate": ("block", QUADRATIC, S("Tessellate")),
    "Agglomerate": ("block", S("Agglomerate")),
    "TetToPoly": ("block", S("TetToPoly"), S("PolyToTet")),
    "Crop": ("block", S("Crop", Bbox=[0, 0, 0, 0.6, 1, 1])),
    "ExtractSkin": ("block", S("ExtractSkin")),
    "Reorder": ("block", S("Reorder")),
    "DataDrop": ("block", S("DataDrop", Point=["u"])),
    "DataRename": ("block", S("DataRename", Point=["t:T"])),
    "DataKeep": ("block", S("DataKeep", Point=["t"])),
    "SetsToData": (
        "cube",
        box("a", 0.99, 1.01, axis=2),
        S("SetsToData", Name="tags"),
        S("DataToSets", Key="tags"),
    ),
    "DataCondition": ("block", S("DataCondition", Names=["t"])),
    "DataCondition-nan": (
        "block",
        S("DataCondition", Names=["t"], Mode="standardize", Scope="magnitude"),
    ),
    "TensorInvariants": ("block", S("TensorInvariants", Names=["s"])),
    "ToCell": ("block", S("ToCell"), S("ToPoint")),
    "IgaSample": (
        str(CUBE_CAD),
        S("IgaSample", Subdivisions=2),
        S("IgaRefine", Subdivisions=[2]),
        S("MeshCadSurface", TargetSize=0.4),
        S("ProjectToCad", Model=str(CUBE_CAD)),
    ),
    "IgaSample-nurbs": (
        str(PIPE),
        S("IgaSample", Subdivisions=2),
        S("IgaRefine", Subdivisions=2, Elevate=1),
    ),
    "MeshCadSurface-background": (
        str(CUBE_CAD),
        S("MeshCadSurface", TargetSize=0.5, Background="@/sizes.vtu"),
    ),
    "Transform-units": ("cube", S("Transform", ScaleUnits=0.001)),
    "BoundaryLayer": ("cube", S("BoundaryLayer", FirstHeight=0.02)),
    "Extrude": ("plate", S("Extrude")),
    "Revolve": (
        "plate",
        S("Revolve", Axis=[0, 1, 0], AxisPoint=[-1, 0, 0], NumLayers=4, Angle=90.0),
    ),
    "Mirror": ("block", S("Mirror", Point=[0, 0, 0], Normal=[1, 0, 0])),
    "Mirror-auto": ("ball", S("Mirror", Plane="auto")),
    "Tetrahedralize": ("ball", S("Tetrahedralize", Backend="octree")),
    "RemeshQuads": ("plate", S("RemeshQuads", TargetFaces=30)),
    "CutLevelSet": ("block", S("CutLevelSet", Planes=[0.4, 0.4, 0.4, 1, 0, 0])),
    "Streamlines": ("block", S("Streamlines", Array="u", Seeds=8)),
    "Merge": ("block", S("Merge", Inputs=["@/hexes.vtu"])),
    "Merge-fill": ("block", S("Merge", Inputs=["@/hexes.vtu"], DataPolicy="fill")),
    "Interpolate": ("hexes", S("Interpolate", Inputs=["@/block.vtu"], Arrays=["u"])),
    "UndoGreen": ("refined", S("UndoGreen", Inputs=["@/block.vtu"])),
    "MeshBoolean": ("ball", S("MeshBoolean", Inputs=["@/cube.vtu"])),
    "Split": ("block", S("Split")),
}

# Steps whose kernel may be missing: both engines must then say so alike.
OPTIONAL_KERNEL = {
    "Adapt",
    "CutLevelSet",
    "DiscretizeLevelset",
    "MeshBoolean",
    "MeshDomain",
    "Move",
    "ProfileSolid",
    "RemeshQuads",
}


def input_meshes():
    """Small meshes with every kind of field the steps read."""

    def symmetric(p):
        return np.column_stack([1 + p, 0.1 * p])

    ball = meshioplusplus.icosa_sphere(1.0, 3)
    p = ball.points
    ball.point_data["t"] = p[:, 0]
    larger = meshioplusplus.icosa_sphere(1.02, 3)
    block = meshioplusplus.box((4, 4, 4), cell_type="tetra")
    p = block.points
    block.point_data["u"] = np.column_stack(
        [0.5 - p[:, 1], p[:, 0] - 0.5, 0.2 * p[:, 2]]
    )
    block.point_data["t"] = p[:, 0] ** 2 + p[:, 1]
    block.point_data["s"] = symmetric(p)
    block.point_data["m"] = np.tile([20.0, 0, 30.0, 0, 0, 40.0], (len(p), 1))
    block.point_data["d"] = 0.05 * p * p[:, 2:3]
    hexes = meshioplusplus.box((3, 3, 3), cell_type="hexahedron")
    hexes.point_data["d"] = 0.02 * hexes.points
    # The facets between the first layer of cells along x and the rest.
    facet = next(r for r in hexes.regions if r.name == "xmax").entries[0, 1]
    x0 = hexes.points[hexes.cells[0].data][:, :, 0].mean(axis=1)
    cut = [[cell, facet] for cell in np.flatnonzero(x0 < 1 / 3)]
    hexes.regions.append(meshioplusplus.Region("cut", "side", cut))
    cube = meshioplusplus.extract_surface(block)
    cube.point_data = {"t": cube.points[:, 2]}
    # A re-mesh of a fitted solid, its faces the six sides.
    solid = meshioplusplus.segment(cube)
    solid.cell_data["fit_cad:face"] = solid.cell_data.pop("segment:patch")
    plate = meshioplusplus.rectangle((6, 6), cell_type="triangle")
    p = plate.points
    zero = np.zeros(len(p))
    plate.point_data["u"] = np.column_stack([0.45 - p[:, 1], p[:, 0] - 0.55, zero])
    plate.point_data["d"] = np.column_stack([zero, zero, 0.1 * np.sin(3 * p[:, 0])])
    sizes = meshioplusplus.box((2, 2, 2), cell_type="tetra")
    sizes.point_data["size"] = 0.2 + 0.3 * sizes.points[:, 0]
    x = np.random.default_rng(3).random((60, 3))

    def cloud(points, **data):
        cells = [("vertex", np.arange(len(points))[:, None])]
        return meshioplusplus.Mesh(points, cells, point_data=data)

    cage = meshioplusplus.extract_surface(
        meshioplusplus.box((1, 1, 1), cell_type="tetra")
    )
    cages = [
        meshioplusplus.Mesh((cage.points - 0.5) * size, cage.cells)
        for size in (2.6, 3.2)
    ]
    return {
        "ball": ball,
        "larger": larger,
        "open": meshioplusplus.crop(ball, plane=((0, 0, 0.8), (0, 0, -1))),
        "block": block,
        "refined": meshioplusplus.refine(
            block, cells=[0, 5], record_hierarchy=True, record_levels=True
        ),
        "hexes": hexes,
        "cube": cube,
        "solid": solid,
        "plate": plate,
        "cloud": cloud(x),
        "flat": cloud(x * [1, 1, 0]),
        "scan": cloud(ball.points, normals=ball.points.copy()),
        "sizes": sizes,
        "cage": cages[0],
        "cage_moved": cages[1],
    }


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    folder = tmp_path_factory.mktemp("inputs")
    for name, mesh in input_meshes().items():
        meshioplusplus.write(folder / f"{name}.vtu", mesh, compression=None)
    return folder


def run(engine, name, folder):
    """The report and the written meshes, or the exception raised."""
    source, *steps = CHAINS[name]
    text = json.dumps(steps).replace("@/", folder.as_posix() + "/")
    out = folder / f"{name}.{engine}"
    out.mkdir(exist_ok=True)
    settings = {
        "Version": 2,
        "Operations": json.loads(text.replace("{engine}", engine)),
        "Output": {"Path": str(out / ("{key}.vtu" if name == "Split" else "o.vtu"))},
    }
    if source:
        # A file of the repository, or a mesh of `input_meshes`.
        known = pathlib.Path(source).is_absolute()
        path = source if known else str(folder / f"{source}.vtu")
        settings["Input"] = {"Path": path}
    try:
        if engine == "python":
            report = meshioplusplus.run_pipeline(settings)
        else:
            report = _core.run_pipeline_json(json.dumps(settings))
    except NotImplementedError as exc:
        return exc, {}
    return report, {p.name: meshioplusplus.read(p) for p in sorted(out.glob("*.vtu"))}


def same_number(a, b):
    return a == b or (a is None or a != a) and (b is None or b != b)


@pytest.mark.parametrize("name", CHAINS)
def test_both_engines_agree_on(name, inputs):
    python, python_out = run("python", name, inputs)
    cpp, cpp_out = run("cpp", name, inputs)
    if isinstance(python, Exception) or isinstance(cpp, Exception):
        assert str(python) == str(cpp)
        assert name in OPTIONAL_KERNEL, python
        pytest.skip(str(python))
    assert python["warnings"] == cpp["warnings"]
    assert len(python["steps"]) == len(cpp["steps"]) == len(CHAINS[name]) - 1
    for a, b in zip(python["steps"], cpp["steps"]):
        assert a.keys() == b.keys(), a["op"]
        different = {k: (a[k], b[k]) for k in a if not same_number(a[k], b[k])}
        assert not different, a["op"]
    assert python_out and python_out.keys() == cpp_out.keys()
    for piece in python_out:
        assert meshioplusplus.meshes_equal(python_out[piece], cpp_out[piece])


@pytest.mark.skipif(not SPEC.exists(), reason="needs a source checkout")
def test_every_step_has_a_chain():
    spec = json.loads(SPEC.read_text(encoding="utf-8"))
    known = {s["op"] for s in spec["steps"] + spec["v2_steps"]}
    run_here = {step["Op"] for _, *steps in CHAINS.values() for step in steps}
    assert run_here == known
