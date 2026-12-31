# Animation with manim

`to_manim(mesh)` turns a mesh into a [ManimCommunity](https://www.manim.community/) `VGroup` with one polygon per face, for videos and pictures that explain something: a mesh with its cells outlined, a field on it, a part moving away.

```python
import manim
import meshioplusplus as mio

class Box(manim.ThreeDScene):
    def construct(self):
        self.set_camera_orientation(phi=70 * manim.DEGREES, theta=20 * manim.DEGREES)
        mesh = mio.box((4, 4, 4))
        mesh.point_data["x"] = mesh.points[:, 0]
        self.play(manim.Create(mio.to_manim(mesh, color_by="x")))
```

`example/manim/` holds a library of animations built on it and [twelve short episodes](#episodes). To look at a mesh rather than explain one, use the [viewer](./viewer.md) or [`render_image`](./tui.md): they are faster and take meshes of any size.

## Installation

```bash
pip install "meshioplusplus[manim]"
```

The extra is not part of `[all]`. ManimCommunity 0.19 to 0.22 are supported. It needs FFmpeg for videos, and on Linux the headers of Cairo and Pango, because ManimPango has no Linux wheel: `sudo apt-get install ffmpeg libcairo2-dev libpango1.0-dev pkg-config`. LaTeX is needed only by scenes that use `Tex`. No GPU and no display are needed: the Cairo renderer draws on the CPU. `has_manim()` tells whether the installation works.

## What a mesh becomes

- A **volume mesh** shows its skin. To see inside, [crop](./crop.md), [slice](./slice.md) or [contour](./isosurface.md) it first, or pass `shrink=0.7` to draw every cell apart from its neighbours.
- A **face keeps its shape**: a quadrilateral or a polygon is one polygon, not triangles, and its stroke is the cell's own edge.
- A **curved cell** of order 2 or more keeps curved edges, each drawn with `edge_samples` pieces (8). Solids above order 2 are drawn by their corners, with a warning.
- **Line cells** become polylines, and a mesh with neither faces nor lines becomes dots.
- The mesh is centred and scaled so that its longest side takes `fit_height` units of the scene (6; the frame is 8 high). Pass `fit=other.meshio_payload.fit` to draw a second mesh on the scale of the first.

| Option | Effect |
| --- | --- |
| `color_by`, `cmap`, `vmin`, `vmax`, `symmetric`, `steps`, `component` | colour by a point or cell array, as [`colorize`](./colorize.md) does; the range is the whole array's, not only the visible part's |
| `color`, `opacity` | the colour without `color_by`, and the opacity |
| `edges` | `"cell"` (every cell's outline), `"feature"` (creases sharper than `feature_angle` and open edges), `"triangle"` or `"none"` |
| `shrink`, `triangulate` | draw the cells apart; split the faces into triangles |
| `max_faces` | the most faces accepted, 5,000; `None` for no limit |

There is no `from_manim`: a mobject is a picture of a mesh, without its cells.

## The payload

The group carries the arrays it was built from as `group.meshio_payload`. Its first submobjects are the faces, in the payload's order, so a scene finds the faces of a cell and changes them:

```python
group = mio.to_manim(mesh, color="#7fafe2")
payload = group.meshio_payload
for index in np.flatnonzero(payload.face_cell == 12):   # the faces of cell 12
    group[index].set_fill(manim.YELLOW)
```

| Field | Shape | Content |
| --- | --- | --- |
| `vertices` | `(V, 3)` float64 | corners and edge samples, in scene units |
| `face_start`, `face_nodes` | `(F + 1,)`, ragged | the outline of each face; `face(i)` gives its points |
| `face_rgba` | `(F, 4)` | one colour per face: its cell's, or the mean of its corners' |
| `face_cell`, `face_block` | `(F,)` | the global index and the block of the input cell |
| `line_start`, `line_nodes`, `line_rgba`, `line_cell`, `line_face` | | line cells and feature edges |
| `point_nodes`, `point_rgba` | | the dots of a point cloud |
| `scalar_range`, `scalar_name`, `cmap`, `steps` | | what a colour bar needs |
| `fit` | `center`, `scale` | `fit.apply(points)` places labels, `fit.undo` goes back |
| `ops`, `notes` | | the operations composed, and what was approximated |

`payload.gather(values)` carries an array given per input point to the vertices, sampled ones included, which is what moving a mesh by a displacement needs. The payload imports no third-party library, and its tests run where manim is not installed, like [the others](./interop.md#architecture-the-pure-payload-layer).

## The scene library

`example/manim/meshio_scenes/` is example code, not part of the package's API: copy it or import it from a scene.

| Name | What it does |
| --- | --- |
| `highlight_cells`, `fade_cells`, `Recolor` | fade some cells, or all, to a colour or an opacity |
| `cell_submobject`, `cell_center`, `set_field`, `field_rgba` | copies of a cell's faces, its middle, and the colours of another array on the same faces |
| `GrowCells(group, order)` | the cells appear one after the other, by index or by any number per cell |
| `Explode(group, labels, factor)` | the parts, blocks or regions move apart |
| `FieldPlayback(group, series, field)` | plays an array of a [`TimeSeries`](./sequences.md) with one range for all steps |
| `WarpByVector(group, displacement, factor)` | moves the points, once or along a function such as a sine |
| `OperationWipe(before, after, direction)` | a plane crosses the mesh and leaves the result of an operation behind it |
| `RefineMorph(fine, start)` | a refined mesh grows out of the coarse one |
| `ColorBar`, `Histogram`, `NodeLabels`, `CellCallout`, `CodeCaption` | labels |
| `raster_mesh`, `raster_turntable` | a mesh of any size as pictures, drawn by [`render_image`](./tui.md) |
| `Shot` | a scene that takes its caption, code line and length from a storyboard |

There is no morph between two unrelated meshes: a transform would match faces by their index and show something that does not happen. An operation is shown by a wipe, or by a morph where the new cells know the cell they came from.

## Episodes

![The last frame of one shot of each episode](/manim/episodes.png)

| | Episode | Goes with |
| --- | --- | --- |
| 1 | What is a mesh? | [mesh data model](./mesh_data_model.md) |
| 2 | Cell types and node ordering | [cell types](./cell_types.md), [node ordering](./node_ordering.md) |
| 3 | One mesh, many files | [formats](./formats.md), [conformance](./conformance.md) |
| 4 | Curved cells | [cell conversion](./convert_cells.md), [tessellation](./tessellation.md) |
| 5 | Regions and sets | [regions](./regions.md) |
| 6 | Refine, smooth, decimate | [refine](./refine.md), [smooth](./smooth.md), [decimate](./decimate.md) |
| 7 | What makes a good cell | [mesh quality](./mesh_quality.md) |
| 8 | Cutting and contouring | [crop](./crop.md), [slice](./slice.md), [isosurface](./isosurface.md) |
| 9 | Partitioning | [partition](./partition.md), [ghost layers](./ghosts.md) |
| 10 | From CAD to a volume mesh | [CAD surfaces](./mesh_cad.md), [boundary layers](./boundary_layer.md), [tetrahedralize](./tetrahedralize.md) |
| 11 | Results over time | [sequences](./sequences.md), [eigenmodes](./eigenmodes.md) |
| 12 | The same call in nine languages | the binding pages |

Each lasts about a minute, has no sound, and says in English captions what it shows; a WebVTT file beside each video holds the same text. From the first release after 23.1.1 on, [a release](https://github.com/loumalouomega/meshioplusplus/releases) carries them as `meshioplusplus-videos-<version>.zip` (1080p). To render them:

```bash
cd example/manim
python render_all.py 01             # one, at 480p
python render_all.py --quality h    # all, at 1080p
```

[`example/manim/README.md`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/manim/README.md) describes the storyboards and how to add an episode.

## Speed and limits

Seconds per frame at 854 × 480 (ManimCommunity 0.22.1, one core of a 2.1 GHz Xeon, `python example/manim/bench_frames.py`):

| Faces | Building the group | Drawing it | Drawing it with new colours | `raster_mesh` | As many line cells |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 98 | 0.02 | 0.03 | 0.03 | 0.05 | 0.02 |
| 968 | 0.13 | 0.26 | 0.32 | 0.05 | 0.17 |
| 5,000 | 0.63 | 1.27 | 1.38 | 0.05 | 0.84 |
| 10,082 | 1.27 | 2.56 | 2.72 | 0.05 | 1.66 |

Transparency and the kind of edges change these by less than 3%, beyond the 100 faces where the feature edges are a third of the picture. A second of video at 30 frames is 30 of them, so a shot of 1,000 faces that lasts 10 seconds takes about a minute and a half.

- **Size.** Every face is a Python object and a path that is sorted and drawn on every frame, so a few thousand faces are the practical limit, and `to_manim` refuses more than 5,000 unless told otherwise. Reduce the mesh with [`decimate`](./decimate.md), or draw it with `raster_mesh`, whose time hardly depends on the number of faces.
- **One colour per face.** A field given on points is averaged over the corners. Shading is flat too: a sphere looks faceted.
- **Shading changes colours.** In a `ThreeDScene` manim lightens and darkens a face by its direction to its light. Where a colour must match a colour bar exactly, as on a flat mesh, turn it off: `scene.camera.should_apply_shading = False`.
- **Depth.** Whole faces are sorted by the depth of their middle, so faces that cross each other, or a long face beside short ones, can be drawn in the wrong order.
- **No clip plane and no picking.** Cut the mesh before drawing it.

## Decisions

Taken in December 2026, from the measurements above:

1. **ManimCommunity, its Cairo renderer, and nothing else.** It is what `pip install manim` installs and it needs no GPU, so CI can check it. ManimGL and ManimCommunity's OpenGL renderer would allow larger meshes and smooth shading; both need an OpenGL context, and `raster_mesh` already covers large meshes, so neither is planned.
2. **The bridge is in the package, the animations are not.** `to_manim` and its payload are mesh code. The animations follow manim's releases and are documentation, so they stay in `example/`.
3. **A separate extra**, `[manim]`, outside `[all]` and `[interop]`.
4. **Videos are not committed.** A release tag renders them and attaches the archive. The videos and storyboards are CC BY 4.0, the code MIT.
5. **Captions, no voice.** The text comes from the storyboards, so a translation is another set of those files.
6. **Every number on screen is computed** from the mesh while the scene is rendered.
