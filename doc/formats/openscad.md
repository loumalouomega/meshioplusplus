# OpenSCAD (`.scad`, `.csg`)

OpenSCAD scripts (`.scad`) and evaluated OpenSCAD CSG trees (`.csg`), read as CAD B-reps through OpenCASCADE (the `meshioplusplus-occt` add-on wheel, `pip install "meshioplusplus[occt]"`, and the release binaries). Read-only.

| | |
|---|---|
| **Format name** | `openscad` |
| **Extensions** | `.scad`, `.csg` |
| **Read / Write** | ✓ (with OpenCASCADE; `.scad` also needs `openscad`) / — |
| **Extra dependencies** | OpenCASCADE 7.6 or later (LGPL-2.1 with the OCCT exception; the `meshioplusplus-occt` wheel and release binaries) plus a user-installed `openscad` executable for `.scad` scripts (GPL-2.0+, invoked as a separate process, never linked) |

```python
import meshioplusplus as mp

mesh = mp.read("part.scad")                                     # evaluates via openscad -> .csg -> OCCT
mesh = mp.read("part.csg")                                      # direct .csg -> OCCT (no openscad binary needed)
mesh = mp.openscad.read(
    "part.scad",
    deflection=0.05,
    use_max_fn=16,
    defines={"width": 40, "hole_r": 3.5},
    backend="manifold",
    library_paths=["/path/to/BOSL2"],
)
mp.write("part.cad.json", mesh)                                 # NURBS B-rep as Kratos CAD JSON
surf, report = mp.mesh_cad_surface(mesh, target_size=1.0, return_report=True)
```

## Two-stage architecture

Following FreeCAD and [CAD-Preview](https://github.com/loumalouomega/CAD-Preview), reading works in two stages:

1. **Evaluation (`.scad` only)**: `meshio++` runs `openscad -o <tmp>/model.csg <abs_source>` with the working directory set to the source file's directory so relative `use`, `include` and `import` statements resolve naturally. Evaluation is bounded by `timeout_ms` (default 120 000 ms) so runaway scripts cannot hang a process. The executable is resolved from the `binary` option, then `OPENSCAD_BINARY`, then `MESHIOPLUSPLUS_OPENSCAD`, then `openscad` on `PATH`. Pass `backend="cgal"` or `"manifold"` (or set `OPENSCAD_BACKEND`) to forward `--backend=<engine>`, `defines={...}` to forward `-D name=value`, and `library_paths=[...]` to prepend directories to `OPENSCADPATH` for the child process only. `.csg` inputs skip this stage entirely.
2. **B-rep construction (`.csg` → OpenCASCADE)**: `meshio++`'s pure C++ `.csg` parser builds an AST from the evaluated CSG tree and constructs an OpenCASCADE `TopoDS_Shape`, which then flows through the exact same pipeline as [STEP](/formats/step#reading) and [IGES](/formats/iges): optional `heal`/`sew_tolerance`, conversion to NURBS (`mesh.info["brep"]` / C++ `BrepInfo`), and `BRepMesh` triangulation into one `triangle` block with `cad:*` cell data in millimetres (`field_data["meshio:length_unit"] = 0.001`).

## Supported CSG constructs

- **Primitives**: `cube`, `sphere`, `cylinder` (both straight and tapered cones; a straight cylinder whose resolved fragment count from `$fn`/`$fa`/`$fs` is at most `use_max_fn`, default 16, builds a faceted N-gon prism, while higher fragment counts build an analytic cylinder), and closed `polyhedron` (`points` + `faces`/`triangles`/`polygons`, sewn and oriented to positive volume).
- **2D extrusions**: `linear_extrude` (without `twist` or non-identity `scale`) and `rotate_extrude` over a single `polygon` (without `paths` holes), `square`, or `circle` profile.
- **Booleans**: `union`, `difference`, and `intersection`.
- **Transforms**: `multmatrix` (affine), `translate`, `rotate` (axis-angle and Euler XYZ), `scale`, and `mirror`. Rigid transforms use `BRepBuilderAPI_Transform` to preserve analytic surfaces; non-uniform scales, shears, and mirrors use `BRepBuilderAPI_GTransform`.
- **Containers and modifiers**: `group`, `color`, `render`, `%`/`#` (transparent), `!` (transparent with warning), `*` (subtree skipped with warning).
- **Graceful skips**: constructs without a direct B-rep equivalent (`hull`, `minkowski`, `text`, `import`, `surface`, `offset`, `projection`, `resize`, standalone 2D shapes, or unknown nodes) skip their subtree and record a warning in `json.loads(mesh.info["brep"]["extra"])["warnings"]` alongside any severity-capped `openscad` stderr diagnostics.

Writing OpenSCAD is not planned: [STEP](/formats/step) is the CAD exchange format meshio++ writes (see [conformance](../conformance.md#openscad)). In WebAssembly, the [full artifact](/wasm#lean-and-full-builds) links OpenCASCADE and reads `.csg` files directly; `.scad` evaluation throws `Unsupported` because browsers cannot spawn an external `openscad` process.
