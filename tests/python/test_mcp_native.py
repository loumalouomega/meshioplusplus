"""The native MCP server (``meshioplusplus/mcp.hpp``) against the Python one.

Both are given the same calls on the same files: what the native server reports
must be what the Python server reports, and the meshes they write must be equal.
"""

import importlib.util
import json
import pathlib

import numpy as np
import pytest

import meshioplusplus
from meshioplusplus.mcp import _schemas, _tools

_core = pytest.importorskip("meshioplusplus._core")
if not hasattr(_core, "McpServer"):  # pragma: no cover
    pytest.skip("the core has no MCP server", allow_module_level=True)

ROOT = pathlib.Path(__file__).resolve().parents[2]
CONFIG = json.loads((ROOT / "tools" / "mcp_native_tools.json").read_text("utf-8"))
_spec = importlib.util.spec_from_file_location(
    "gen_mcp_tools", ROOT / "tools" / "gen_mcp_tools.py"
)
gen_mcp_tools = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gen_mcp_tools)
NATIVE = {tool["name"]: tool for tool in gen_mcp_tools.native_tools()}

# The arguments each tool is called with, several sets of them in a list; a tool
# left out is called with its input and output alone. `input_path` is the sphere
# unless named. An `output_path` is added to every tool that takes one.
TET, HEX, FLAT = "tet.vtu", "hex.vtu", "flat.vtu"
SPEC = {
    "elements": [
        {"name": "A", "fit": "plane", "region": "zmin"},
        {"name": "B", "fit": "plane", "region": "xmin"},
    ],
    "dimensions": [{"name": "d", "type": "angle", "between": ["A", "B"]}],
}
CALLS = {
    "formats": {},
    "diff": [
        {"path_a": "surf.vtu", "path_b": "moved.vtu"},
        {"path_a": "surf.vtu", "path_b": "surf.vtu"},
        {"path_a": "surf.vtu", "path_b": TET, "unordered": True},
    ],
    "hausdorff": [
        {"path_a": "surf.vtu", "path_b": "moved.vtu"},
        {"path_a": "surf.vtu", "path_b": "moved.vtu", "max_distance": 1.0},
    ],
    "convert": [
        {"output_path": "@.stl", "mode": "ascii"},
        {"output_path": "@.vtu", "mode": "binary", "compression": "zlib"},
        {"input_path": TET, "output_path": "@.vtk", "arrays": ["f"]},
        {"input_path": TET, "output_path": "@.ply", "points_only": True},
    ],
    "quality": [{}, {"input_path": TET, "output_path": None}],
    "pipeline": [
        {"settings_path": "settings.json"},
        {"settings_path": "settings.json", "input_path": "moved.vtu"},
    ],
    "deform_cage": {"cage_path": "cage.vtu", "cage_deformed_path": "cage2.vtu"},
    "sections": {"offsets": [0.0, 0.2], "direction": [0.0, 0.0, 1.0]},
    "slice": [{}, {"input_path": TET, "origin": [0.5, 0.4, 0.3], "normal": [1, 1, 0]}],
    "clip": {"origin": [0.0, 0.1, 0.0], "normal": [1, 0, 0]},
    "profile_solid": {"features": "extrude:1"},
    "face_support": {"solid_path": "fitted.vtu", "scan_path": "box.vtu"},
    "offset_surface": {"distance": 0.05},
    "thicken": {"thickness": 0.05},
    "hollow": {"wall": 0.1},
    "measure": [
        {"input_path": "sides.vtu", "spec": json.dumps(SPEC)},
        {"input_path": "sides.vtu", "spec": "spec.json", "output_path": None},
    ],
    "align_datums": {
        "input_path": "measured.vtu",
        "primary": "A",
        "secondary": "B",
    },
    "isosurface": {"input_path": TET, "array": "f", "isovalues": [0.5, 0.9]},
    "gradient": [
        {"input_path": TET, "array": "f"},
        {"input_path": TET, "array": "v", "operator": "divergence"},
    ],
    "hessian": {"input_path": TET, "array": "f"},
    "select": [
        {"input_path": TET, "name": "low", "bbox": [0, 0.5, 0, 0.5, 0, 0.5]},
        {"name": "high", "where_array": "c", "where_compare": ">", "where_value": 99.5},
    ],
    "find_interface": {
        "input_path": "pair.vtu",
        "region_a": "lower",
        "region_b": "upper",
    },
    "refine_patches": {"input_path": "segmented.vtu"},
    "deviation": {"reference_path": "moved.vtu"},
    "deviation_regions": {"input_path": "deviation.vtu", "tolerance": 0.01},
    "bake_texture": {"input_path": "uv.vtu", "array": "f", "width": 16, "height": 16},
    "colorize": {"field": "f"},
    "sobolev_deform": {"array": "v", "length_scale": 0.5},
    "prepare_metric": {"input_path": TET, "arrays": ["m"], "target_vertices": 100},
    "error_metric": {"input_path": TET, "array": "f", "target_vertices": 100},
    "vortex_criteria": {"input_path": TET, "velocity": "v"},
    "vector_field_topology": {"input_path": FLAT, "array": "w"},
    "helmholtz_hodge": {"input_path": FLAT, "array": "w"},
    "morph": {"input_path": TET, "array": "v"},
    "register_rigid": {"source_path": "surf.vtu", "target_path": "moved.vtu"},
    "register_landmarks": {
        "source_points": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
        "target_points": [[1, 0, 0], [1, 1, 0], [0, 0, 0], [1, 0, 1]],
    },
    "streamlines": {"input_path": TET, "array": "v", "seeds": 20},
    "estimate_error": {"input_path": TET, "array": "f"},
    "error_size": {"input_path": "error.vtu", "target_error": 0.1},
    "mesh_cad_surface": {"input_path": "box.stp", "target_size": 0.5},
    "boundary_layer": {"first_height": 0.01, "num_layers": 2},
    "project_to_cad": {"model_path": "box.stp"},
    "mesh_boolean": {"input_path_a": "surf.vtu", "input_path_b": "box.vtu"},
    "undo_green": {"fine_path": "fine.vtu", "coarse_path": FLAT},
    "discretize_levelset": {"input_path": TET, "level_set": "f"},
    "move": {"input_path": TET, "displacement": "v", "moving": ["xmin"]},
    "remesh": {"num_clusters": 80},
    "merge": [
        {"input_paths": ["surf.vtu", "moved.vtu"]},
        {"input_paths": [TET, TET, HEX], "weld": True, "source_tag": True},
    ],
    "partition": [
        {"input_path": TET, "nparts": 3, "method": "sfc"},
        {"input_path": HEX, "nparts": 2, "method": "sfc", "ghost_layers": 1},
    ],
    "split": [{"input_path": "mixed.vtu", "by": "type"}, {"input_path": "mixed.vtu"}],
    "interpolate": {"source_path": TET, "target_path": HEX, "on_conflict": "suffix"},
    "data_calc": {"expression": "g = f * 2"},
    "decimate": [{"ratio": 0.5}, {"target_faces": 100}],
    "decimate_volume": {"input_path": TET, "ratio": 0.7},
    "transform": [
        {"translate": [1, 2, 3]},
        {"rotate_axis": [0, 0, 1], "rotate_degrees": 30.0, "rotate_vector_data": True},
    ],
    "tetrahedralize": {},
    "platonic": {"name": "dodecahedron"},
}
# Besides the sphere, what a tool without an entry above is called with.
OTHERS = (TET, HEX, FLAT)
# What the report of one server has and the other's does not say otherwise.
MMG = {"adapt", "mesh_domain", "discretize_levelset", "move"}
NEEDS_LIBRARY = {"profile_solid", "project_to_cad", "mesh_cad_surface", "mesh_boolean"}


@pytest.fixture(scope="module")
def root(tmp_path_factory):
    """A directory of small meshes, both servers' root."""
    out = tmp_path_factory.mktemp("mcp")
    m = meshioplusplus

    def dress(mesh):
        p = mesh.points
        mesh.point_data["f"] = p[:, 0] ** 2 + p[:, 1]
        mesh.point_data["v"] = 0.1 * np.c_[p[:, 1], -p[:, 0], p[:, 2] * p[:, 0]]
        mesh.point_data["w"] = np.c_[p[:, 0] - 0.4, p[:, 1] - 0.6, 0 * p[:, 0]]
        mesh.cell_data["c"] = [np.arange(len(b), dtype=float) for b in mesh.cells]
        return mesh

    meshes = {
        "surf": dress(m.icosa_sphere(subdivisions=2)),
        "tet": dress(m.box(dims=(4, 4, 4), cell_type="tetra")),
        "hex": dress(m.box(dims=(3, 3, 3))),
        "flat": dress(m.rectangle(dims=(5, 5), cell_type="triangle")),
        "box": m.box_surface((3, 3, 3), cell_type="triangle"),
        "cage": m.box_surface((2, 2, 2), (4.0,) * 3, (-2.0,) * 3),
    }
    meshes["moved"] = m.transform(meshes["surf"], translate=(0.01, 0.0, 0.02))
    meshes["mixed"] = m.merge([meshes["hex"], meshes["tet"]])
    lower, upper = m.box((2, 2, 2)), m.box((3, 3, 2), origin=(0.0, 0.0, 1.0))
    for name, part in (("lower", lower), ("upper", upper)):
        part.regions = [m.Region(name, "cell", np.arange(len(part.cells[0])))]
    meshes["pair"] = m.merge([lower, upper])
    meshes["cage"] = m.convert_cells(meshes["cage"], mode="simplexify")
    meshes["cage2"] = m.transform(meshes["cage"], scale=(1.1, 1.0, 0.9))
    sides = m.box_surface((2, 2, 2))
    which = np.argmax(
        np.abs(np.ptp(sides.points[sides.cells[0].data], axis=1)) < 1e-9, 1
    )
    low = sides.points[sides.cells[0].data].max(axis=1)[range(len(which)), which] < 0.5
    sides.regions = [
        m.Region(f"{axis}min", "cell", np.flatnonzero((which == i) & low))
        for i, axis in enumerate("xyz")
    ]
    meshes["sides"] = sides
    meshes["measured"] = m.measure(sides, SPEC)[0]
    meshes["segmented"] = m.segment(meshes["box"])
    meshes["fitted"] = m.fit_cad(meshes["segmented"], backend="native")
    meshes["tet"].point_data["m"] = np.tile([9.0, 0, 9.0, 0, 0, 9.0], (125, 1))
    meshes["fine"] = m.refine(
        meshes["flat"], cells=[0, 1], record_levels=True, record_hierarchy=True
    )
    for name, mesh in meshes.items():
        m.write(out / f"{name}.vtu", mesh)
    _tools.set_root(str(out))
    for call in (
        ("tool_deviation", "surf.vtu", "deviation.vtu", "moved.vtu"),
        ("tool_estimate_error", "tet.vtu", "error.vtu", "f"),
        ("tool_parameterize", "flat.vtu", "uv.vtu"),
    ):
        fn = getattr(_tools, call[0])
        names = list(NATIVE[call[0][5:]]["schema"]["properties"])
        paths = dict(input_path=call[1], output_path=call[2])
        if len(call) > 3:
            paths["reference_path" if "reference_path" in names else "array"] = call[3]
        fn(**paths)
    (out / "box.stp").write_text("ISO-10303-21;\n")
    (out / "spec.json").write_text(json.dumps(SPEC))
    (out / "settings.json").write_text(
        json.dumps(
            {
                "Version": 1,
                "Input": {"Path": "surf.vtu"},
                "Operations": [{"Op": "Smooth"}, {"Op": "Clean"}],
                "Output": {"Path": "chain.vtu"},
            }
        )
    )
    yield out
    _tools.set_root(None)


def _call(server, name, arguments):
    message = {"name": name, "arguments": arguments}
    reply = json.loads(
        server.handle(
            json.dumps(
                {"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": message}
            )
        )
    )
    result = reply["result"]
    text = result["content"][0]["text"]
    if result["isError"]:
        return None, text
    assert json.loads(text) == result["structuredContent"]
    return result["structuredContent"], ""


def _python(name, arguments):
    try:
        return getattr(_tools, f"tool_{name}")(**arguments), ""
    except Exception as exc:
        return None, f"{type(exc).__name__}: {exc}"


def _cases():
    for name, tool in NATIVE.items():
        known = tool["schema"]["properties"]
        calls = CALLS.get(name)
        if calls is None:
            others = OTHERS if "input_path" in known else ()
            calls = [{}] + [{"input_path": path} for path in others]
        for i, call in enumerate([calls] if isinstance(calls, dict) else calls):
            call = dict(call)
            if "input_path" in known and name != "pipeline":
                call.setdefault("input_path", "surf.vtu")
            if "output_path" in known and name != "pipeline":
                call.setdefault("output_path", "@.vtu")
            yield pytest.param(name, call, id=f"{name}-{i}")


def _same(ours, theirs, where):
    """Assert that two JSON values are equal, numbers to the last few digits."""
    if isinstance(ours, dict) and isinstance(theirs, dict):
        for key in ours.keys() & theirs.keys():
            _same(ours[key], theirs[key], f"{where}.{key}")
    elif isinstance(ours, list) and isinstance(theirs, list):
        assert len(ours) == len(theirs), where
        for i, (a, b) in enumerate(zip(ours, theirs)):
            _same(a, b, f"{where}[{i}]")
    elif isinstance(ours, bool) or isinstance(theirs, bool):
        assert ours is theirs, where
    elif isinstance(ours, (int, float)) and isinstance(theirs, (int, float)):
        assert ours == pytest.approx(theirs, rel=1e-9, abs=1e-12), where
    else:
        assert ours == theirs, where


def _outputs(report):
    """The meshes a report says it wrote, by what distinguishes them."""
    pieces = report.get("pieces") or dict(enumerate(report.get("parts") or []))
    return {**pieces, "": report.get("output_path")}


@pytest.mark.parametrize("name, call", _cases())
def test_reports_and_meshes_are_the_python_servers(root, name, call):
    server = _core.McpServer(root=str(root))
    calls = []
    for who in ("native", "python"):
        args = {
            k: v.replace("@", f"{who}_{name}") if k == "output_path" and v else v
            for k, v in call.items()
        }
        if name in ("split", "partition"):
            token = "{key}" if name == "split" else "{part}"
            args["name_template"] = who + "_{stem}_" + token + ".vtu"
        calls.append(args)
    ours, our_error = _call(server, name, calls[0])
    theirs, their_error = _python(name, calls[1])
    if theirs is None or theirs.get("mmg_available") is False:
        assert ours is None, f"only Python refuses: {their_error or theirs}"
        if name not in CALLS or name in MMG:
            return
        # A tool given arguments of its own must run, unless a library is missing.
        if name in NEEDS_LIBRARY:
            pytest.skip(their_error)
        pytest.fail(f"both refuse: {our_error} / {their_error}")
    assert ours is not None, our_error
    # A path differs by who wrote it; a warning is checked where both have one.
    written, expected = _outputs(ours), _outputs(theirs)
    for report in (ours, theirs):
        for key in ("output_path", "output_paths", "pieces", "parts"):
            report.pop(key, None)
        if not report.get("warnings"):
            report.pop("warnings", None)
        else:  # some of Python's start with the tool's name
            report["warnings"] = [
                w.removeprefix(f"{name}: ") for w in report["warnings"]
            ]
    if name == "formats":  # Python has readers and extensions of its own
        renamed = {"ansysinp", "dolfin"}  # the core's own names
        assert set(ours["readable"]) - renamed <= set(theirs["readable"])
        assert set(ours["writable"]) - renamed <= set(theirs["writable"])
        return
    _same(ours, theirs, name)
    assert written.keys() == expected.keys()
    for key, path in written.items():
        if path is None:
            continue
        a, b = (meshioplusplus.read(p) for p in (path, expected[key]))
        report = meshioplusplus.diff(a, b)
        assert report["verdict"] != "different", (key, report["messages"])


def test_the_generated_table_is_current():
    path = ROOT / "src" / "cpp" / "src" / "detail" / "mcp_tools_table.hpp"
    assert path.read_text("utf-8") == gen_mcp_tools.render()


def test_every_python_tool_is_native_or_exempt():
    names = {tool["name"] for tool in _schemas.tool_schemas()}
    exempt = [tool for tools in CONFIG["exempt"].values() for tool in tools]
    assert len(exempt) == len(set(exempt))
    assert set(exempt).isdisjoint(NATIVE)
    assert set(exempt) | set(NATIVE) == names
    assert _core.McpServer().tool_names() == list(NATIVE)


def test_arguments_are_a_subset_of_the_python_servers():
    theirs = {t["name"]: t["input_schema"] for t in _schemas.tool_schemas()}
    for name, tool in NATIVE.items():
        ours, full = tool["schema"], theirs[name]
        for arg, schema in ours["properties"].items():
            known = full["properties"][arg]
            assert schema == known or schema in known.get("anyOf", ()), (name, arg)
        assert set(full.get("required", [])) <= set(ours["required"]), name


PATH_ARGS = sorted(
    (name, arg)
    for name, tool in NATIVE.items()
    for arg in tool["schema"]["properties"]
    if arg.startswith("path_")
    or arg.endswith(("_path", "_paths", "_path_a", "_path_b", "_dir"))
)


@pytest.mark.parametrize("name, arg", PATH_ARGS)
def test_every_path_argument_is_held_to_the_root(root, name, arg):
    """Each path argument, pointed out of the root in turn, is refused."""
    server = _core.McpServer(root=str(root))
    call = CALLS.get(name, {})
    call = dict(call[0] if isinstance(call, list) else call)
    schema = NATIVE[name]["schema"]
    for required in schema["required"]:
        default = {"output_path": "x.vtu", "input_path": "surf.vtu"}
        call.setdefault(required, default.get(required))
    outside = str(root.parent / "outside.vtu")
    meshioplusplus.write(outside, meshioplusplus.icosa_sphere())
    many = '"array"' in json.dumps(schema["properties"][arg])
    call[arg] = ["surf.vtu", outside] if many else outside
    report, error = _call(server, name, call)
    assert report is None and "outside the configured root" in error, (report, error)


def test_measure_holds_the_model_its_spec_names(root):
    server = _core.McpServer(root=str(root))
    for pmi in ("../model.stp", {"reference": "../model.stp"}):
        for path in (None, "pmi.json"):
            spec = json.dumps({**SPEC, "pmi": pmi})
            if path:
                (root / path).write_text(spec)
            call = {"input_path": "sides.vtu", "spec": path or spec}
            report, error = _call(server, "measure", call)
            assert report is None and "outside the configured root" in error
    report, error = _call(server, "measure", {"input_path": "sides.vtu", "spec": " "})
    assert report is None and "root" not in error


def test_pipeline_step_paths_are_held_to_the_root(root):
    server = _core.McpServer(root=str(root))
    (root / "out.json").write_text(
        json.dumps(
            {
                "Version": 1,
                "Input": {"Path": "surf.vtu"},
                "Operations": [{"Op": "Deviation", "Reference": "../other.vtu"}],
                "Output": {"Path": "chain.vtu"},
            }
        )
    )
    report, error = _call(server, "pipeline", {"settings_path": "out.json"})
    assert report is None and "outside the configured root" in error


def test_host_tools_call_back_into_python(root):
    server = _core.McpServer(root=str(root), tools=["info"])
    schema = {"type": "object", "properties": {"n": {"type": "integer"}}}
    server.add_tool(
        "double", "Twice n.", json.dumps(schema), lambda a: f'{json.loads(a)["n"] * 2}'
    )
    assert server.tool_names() == ["info", "double"]
    assert _call(server, "info", {"input_path": "surf.vtu"})[0]["num_points"] == 162
    reply = json.loads(
        server.handle(
            '{"jsonrpc":"2.0","id":1,"method":"tools/call",'
            '"params":{"name":"double","arguments":{"n":21}}}'
        )
    )
    assert reply["result"]["content"][0]["text"] == "42"
