# A sheet of hexahedra under a skin — `pillow_hex`

A hexahedron with two or three faces on one smooth surface has a corner that the surface flattens, and no motion of its points opens it. Castellated and voxel meshes are full of them. `pillow_hex` changes what lies there: the hexahedra shrink away from their skin, the points on it are doubled, and one new hexahedron per face fills the gap. Every hexahedron behind the skin then has a single face on it (S. A. Mitchell and T. J. Tautges, 4th International Meshing Roundtable, 1995; J. F. Shepherd and C. R. Johnson, *Eng. Comput.* 24, 2008).

```python
import meshioplusplus as mp

mended, report = mp.pillow_hex(hexes, region="wall", return_report=True)
print(report["num_multi_face_before"], "->", report["num_multi_face_after"])
print(report["min_scaled_jacobian_before"], "->", report["min_scaled_jacobian_after"])
```

## What is pillowed

- `region=""`: the whole skin of the hexahedra.
- A **cell region**: the skin of its hexahedra. Where the set borders other cells, the sheet runs between the two.
- A **side region**: only the faces it names. The sheet then ends on the neighbouring faces of the boundary.

A body with a curved wall and flat ends that meet at sharp edges wants its wall named: under the whole skin, the hexahedra along the sharp edges still have two faces on the boundary, one on the wall and one on the end.

Every skin point moves in by `thickness` of the shortest edge there, along the direction that sees all its faces best. Then `iterations` rounds move the points within `rings` edges of the sheet, each to raise the worst corner around it: inner points anywhere, those on flat parts of the boundary in their plane. Points on a curved boundary, between materials (unless `hold_interfaces` is off), in a point region, or used by a cell that is not a hexahedron stay where they are.

A skin that meets itself along an edge has no sheet. A cell region is grown by the hexahedra around the edge (`num_added`), and a whole mesh or a side region is refused.

![A quarter of a cylinder before and after a sheet of hexahedra is put under its wall](/images/curved_pillow_hex_cylinder.png)

## Options

| option | default | |
| --- | --- | --- |
| `region` | `""` | a cell or side region to pillow; empty for the whole skin |
| `thickness` | `0.3` | the sheet's thickness over the shortest edge at a point; in (0, 0.5) |
| `iterations` | `3` | rounds of optimisation; 0 leaves the points where they were put |
| `rings` | `4` | edges from the sheet the optimisation reaches |
| `hold_interfaces` | `True` | keep the points between cells of different cell regions or blocks |
| `record_layer` | `False` | attach `pillow:layer` cell data |

`octree_mesh`'s castellated output marks the cells the skin cuts with a cell region that is not a material, so it wants `hold_interfaces=False`.

## Output

The old cells keep their numbers and blocks and the skin points theirs. The new hexahedra come after, one block for each block they lie on, with the data and cell regions of the hexahedron each lies on. Entries of side regions on the skin move to the new hexahedra.

| field | |
| --- | --- |
| `num_pillows` | hexahedra inserted |
| `num_new_points` | points doubled |
| `num_added` | hexahedra added to the region so its skin does not meet itself |
| `num_multi_face_before` | hexahedra with two or more of the pillowed faces, before |
| `num_multi_face_after` | and after |
| `min_scaled_jacobian_before` | the least corner scaled Jacobian, before |
| `min_scaled_jacobian_after` | and after |
| `warnings` | what the call has to say, as text |

## Checks

On `octree_mesh`'s castellated inside of a cylinder, its outer points drawn onto the wall, every hexahedron with two or more faces on the wall is gone, and the least scaled Jacobian goes from under 0.02 to above 0.45. The outer points stay where they were, the ends stay flat and the cells conform (`tests/cpp/test_pillow_hex.cpp`).

The notebook [`107_curved_swept_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/107_curved_swept_meshes.ipynb) draws it.

## Bindings

| surface | entry |
| --- | --- |
| Python | `meshioplusplus.pillow_hex(mesh, *, region="", thickness=0.3, iterations=3, rings=4, hold_interfaces=True, record_layer=False, return_report=False)`; no numpy twin |
| C++ | `pillow_hex(const Mesh&, const PillowHexOptions&)` → `PillowHexResult` (`operations/pillow_hex.hpp`) |
| C | `mio_pillow_hex(mesh, opts, report)` with `mio_pillow_hex_opts` (72 bytes) and `mio_pillow_hex_report` (96 bytes); `mio_<op>_opts_init` sets the defaults and `mio_<op>_warnings` reads the warnings |
| Fortran | `mesh%pillow_hex(region, thickness, iterations, rings, hold_interfaces, record_layer, report, stat, errmsg)` |
| Julia | `pillow_hex(mesh; region, thickness, iterations, rings, hold_interfaces, record_layer)` |
| R | `mio_pillow_hex(mesh, region, thickness, iterations, rings, hold_interfaces, record_layer)` |
| Octave / MATLAB | `mio.pillow_hex(mesh, 'option', value, ...)` |
| Rust | `ops::pillow_hex(&mesh, &ops::PillowHexOptions { .. })` |
| WASM | `pillowHex(mesh, {region, thickness, iterations, rings, holdInterfaces, recordLayer})` |
| CLI | `pillow-hex INFILE OUTFILE [--region NAME] [--thickness X] [--iterations N] [--rings N] [--no-hold-interfaces] [--record-layer] [--json]`, both CLIs |
| MCP | `pillow_hex(input_path, output_path, region, thickness, iterations, rings, hold_interfaces, record_layer)` |
| Pipeline | `PillowHex` with `Region`, `Thickness`, `Iterations`, `Rings`, `HoldInterfaces`, `RecordLayer` |

## Limitations

- Linear hexahedra; other cells in the mesh are kept and hold what they touch.
- One sheet per call. Call it again for a second.
- The skin's own points do not move, so a wall whose quads are poor keeps them.
