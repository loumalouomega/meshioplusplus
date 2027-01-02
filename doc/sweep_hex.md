# Hexahedra between two caps — `sweep_hex`

`sweep_hex` fills a solid that can be swept: a *source* cap, a *target* cap and between them a *wall* of quads in layers ([design](./sweep_hex_plan.md)). Brackets with holes, channels, bosses and blade passages are of this kind. The source's quads become columns of `hexahedron` cells and its triangles columns of `wedge` cells. [`extrude`](./extrude.md) and [`sweep_path`](./sweep_path.md) move a profile where they are told; here the skin says how many layers there are and where they lie, and both caps may be curved, tilted or scaled.

```python
import meshioplusplus as mp

skin = mp.read("bracket_skin.inp")  # cell regions "source" and "target"; the rest is the wall
solid, report = mp.sweep_hex(skin, return_report=True)
print(report["num_layers"], report["min_scaled_jacobian"])
```

## How it works

1. **Wall.** From every loop of the source's rim, outer and holes, the quads are walked layer by layer. Every loop must reach the target's rim after the same number of layers. A face that is not a quad, or a point where the layers do not meet, is refused by name.
2. **Caps.** The target's cells are matched to the source's from the rim inwards. Where they do not match, where `target` is empty, or with `copy_target`, the source's cells are copied onto the target surface.
3. **Inner points.** A point inside the caps is a mean-value-coordinate average of its neighbours (M. S. Floater, *Comput. Aided Geom. Design* 20, 2003), so its place in a layer follows from that layer's rims by a linear solve. What the averages miss on a curved cap is added, turned and scaled with the rim. The placements from the source and from the target are blended by the arc length travelled, and each is exact at its own cap.
4. **Cells.** One cell per source cell and layer. If one comes out with a corner that is not positive, [`untangle`](./untangle.md) moves the inner points.

The scheme is the Cooper one (T. D. Blacker, 5th International Meshing Roundtable, 1996; M. L. Staten, S. A. Canann and S. J. Owen, *Eng. Comput.* 15, 1999).

![A channel with two holes filled with hexahedra from its skin, nine of twelve layers shown](/images/curved_sweep_hex_channel.png)

## Options

| option | default | |
| --- | --- | --- |
| `source` | `"source"` | the cell region of the source cap |
| `target` | `"target"` | the cell region of the target cap; empty when the target is open |
| `wall` | `""` | the cell region of the wall; empty takes every other surface cell |
| `copy_target` | `False` | put the source's cells on the target even where its own match |
| `untangle` | `True` | move the inner points when a cell comes out with a corner that is not positive |
| `record_layers` | `False` | attach `sweep_hex:layer` cell data |
| `max_cells` | `20000000` | refuse more cells than this; 0 or less has no limit |

## Output

The skin's points keep their numbers when the target matched; a copied target's unused points are removed. Every cell region of the skin becomes a side region of the same name on the solid's faces. One other than the source that holds source cells also becomes a cell region of the solids swept from them, so a material painted on the source sweeps through. Cell data comes from the source cell, and floating-point point data is blended between the caps.

| field | |
| --- | --- |
| `num_layers` | layers of the wall |
| `num_loops` | loops of the source's rim |
| `num_hexahedra` | hexahedra |
| `num_wedges` | wedges |
| `num_new_points` | points added |
| `num_inverted_placed` | cells with a corner that is not positive, as placed |
| `num_inverted` | such cells at the end |
| `min_scaled_jacobian` | the least corner scaled Jacobian |
| `target_copied` | the source's cells were copied onto the target |
| `warnings` | what the call has to say, as text |

## Checks

A C-shaped channel with a round hole in each flange, its axis bent, turned by 40 degrees, tapered to 0.7 and its far cap tilted and domed, is filled in 12 layers of hexahedra and wedges with no cell inverted as placed, a least scaled Jacobian above 0.4, conforming cells and the skin's points untouched, whether the target is matched, copied or open (`tests/cpp/test_sweep_hex.cpp`).

The notebook [`107_curved_swept_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/107_curved_swept_meshes.ipynb) draws it.

## Bindings

| surface | entry |
| --- | --- |
| Python | `meshioplusplus.sweep_hex(mesh, *, source="source", target="target", wall="", copy_target=False, untangle=True, record_layers=False, max_cells=20000000, return_report=False)`; no numpy twin |
| C++ | `sweep_hex(const Mesh&, const SweepHexOptions&)` → `SweepHexResult` (`operations/sweep_hex.hpp`) |
| C | `mio_sweep_hex(mesh, opts, report)` with `mio_sweep_hex_opts` (80 bytes) and `mio_sweep_hex_report` (112 bytes); `mio_<op>_opts_init` sets the defaults and `mio_<op>_warnings` reads the warnings |
| Fortran | `mesh%sweep_hex(source, target, wall, copy_target, untangle, record_layers, max_cells, report, stat, errmsg)` |
| Julia | `sweep_hex(mesh; source, target, wall, copy_target, untangle, record_layers, max_cells)` |
| R | `mio_sweep_hex(mesh, source, target, wall, copy_target, untangle, record_layers, max_cells)` |
| Octave / MATLAB | `mio.sweep_hex(mesh, 'option', value, ...)` |
| Rust | `ops::sweep_hex(&mesh, &ops::SweepHexOptions { .. })` |
| WASM | `sweepHex(mesh, {source, target, wall, copyTarget, untangle, recordLayers, maxCells})` |
| CLI | `sweep-hex INFILE OUTFILE [--source NAME] [--target NAME] [--wall NAME] [--copy-target] [--no-untangle] [--record-layers] [--max-cells N] [--json]`, both CLIs |
| MCP | `sweep_hex(input_path, output_path, source, target, wall, copy_target, untangle, record_layers, max_cells)` |
| Pipeline | `SweepHex` with `Source`, `Target`, `Wall`, `CopyTarget`, `Untangle`, `RecordLayers`, `MaxCells` |

## Limitations

- One source and one target. A solid whose cross-section splits along the way is swept in parts.
- The wall must already be quads in layers; `sweep_hex` does not remesh it. General all-hex meshing of any CAD solid stays a [non-goal](./roadmap.md#non-goals-and-decisions-taken).
- Linear cells.
