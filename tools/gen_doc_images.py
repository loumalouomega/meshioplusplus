#!/usr/bin/env python3
"""Regenerate the committed doc/README figures from the bundled sample meshes.

One command, two kinds of output:

* **Vector** (``doc/public/images/*.svg``) -- the SVG writer's data-driven
  colouring. These are the canonical figures for anything that is really a
  picture *of a mesh coloured by a field*: they are dependency-free, they scale,
  and they are produced by exactly the code path they document.
* **Terminal screens** (``doc/public/images/tui_*.svg``) -- the interactive
  viewer (``meshioplusplus tui``) driven by a recorded input stream on a screen
  of a stated size, then drawn by ``tools/ansi_screen.py``'s terminal emulator.
  What the figure shows is exactly what the loop writes, so it is reproducible
  and needs no terminal, display or font for the picture itself (block and
  Braille glyphs are drawn as shapes). Needs the compiled core.
* **Raster** (``doc/public/viewer/*.png``) -- ``screenshot()``, i.e. the
  Polyscope ``[viewer]`` extra, for the shaded 3D views a flat vector
  projection cannot convey.
* **Notebook figures** (``doc/public/images/{repair,generators,math}_*.png``) -- the
  figures of the executed repair and mesh generator notebooks, cropped and made
  small. Execute the notebooks
  first; this only copies what they hold. Needs Pillow.

This *complements* the PyVista notebook convention rather than replacing it:
``example/*.ipynb`` still owns the executable, re-run-with-outputs
demonstrations. What lives here is the small set of static figures the docs and
README embed, so they can be rebuilt reproducibly instead of by hand.

Usage::

    python tools/gen_doc_images.py            # everything available
    python tools/gen_doc_images.py --list     # just say what would be written

The raster half is skipped with a warning when polyscope is not installed
(``pip install meshioplusplus[viewer]``); the vector half needs nothing beyond
meshio++ itself.
"""

from __future__ import annotations

import argparse
import base64
import io
import json
import pathlib
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "src"))

import meshioplusplus  # noqa: E402

SAMPLE = REPO / "example" / "data" / "example.msh"
IMAGES = REPO / "doc" / "public" / "images"
VIEWER = REPO / "doc" / "public" / "viewer"

# Rendered small: these are figures, not full-resolution plots, and a smaller
# viewBox keeps the committed SVGs a sane size.
IMAGE_WIDTH = 800.0

# The bundled bracket has ~298k cells, whose skin is ~58k facets -- a 4.5 MB SVG
# that is also illegible at figure size, since every element is sub-pixel. The
# figures therefore use a corner of it: real bracket geometry, ~1.1k facets, and
# individual elements you can actually see. (Decimating the whole skin instead
# was tried when `decimate` landed: feature pinning floors the collapse at
# ~6.6k facets even at feature_angle=60 -- the bracket is mostly creases and
# fillets at this resolution -- which is still a ~700 kB SVG, so the crop
# stays.)
CROP_FRACTION = 0.40


def _display(path: pathlib.Path) -> str:
    """Repo-relative when it can be (the tests redirect output elsewhere)."""
    try:
        return str(path.relative_to(REPO))
    except ValueError:
        return str(path)


def _bracket():
    """A legible corner of the bundled Gmsh bracket, the repo's demo mesh."""
    full = meshioplusplus.read(SAMPLE)
    # Drop the sets before cropping: crop's set remapping raises on this file
    # (an unrelated pre-existing bug), and a figure has no use for them anyway.
    bare = meshioplusplus.Mesh(full.points, full.cells)
    lo = bare.points.min(axis=0)
    hi = bare.points.max(axis=0)
    cropped = meshioplusplus.crop(bare, bbox=[*lo, *(lo + (hi - lo) * CROP_FRACTION)])
    # crop keeps the input's block structure 1:1, so blocks fully outside the
    # box survive as empty ones. Drop them: they contribute nothing to a figure,
    # and _viewer.py raises on the zero-length cell_data array that attaching a
    # per-cell quantity to an empty block produces (an unrelated pre-existing
    # bug, hit here only because this is the rare mesh with empty blocks).
    return meshioplusplus.Mesh(
        cropped.points,
        [b for b in cropped.cells if len(b.data) > 0],
    )


def vector_figures(dry_run: bool) -> list[pathlib.Path]:
    """The colour-by-a-field SVGs."""
    written = []

    def emit(name, mesh, **kwargs):
        path = IMAGES / name
        written.append(path)
        if dry_run:
            return
        meshioplusplus.svg.write(
            path, mesh, image_width=IMAGE_WIDTH, colorbar=True, **kwargs
        )
        print(f"  wrote {_display(path)}")

    mesh = _bracket()

    # 1. Element quality. attach_quality writes one cell_data array per metric,
    #    and the projected skin picks up each facet's owning cell's value.
    quality = meshioplusplus.attach_quality(mesh)
    emit(
        "color_by_quality.svg",
        quality,
        color_by="quality:scaled_jacobian",
        cmap="viridis",
    )

    # 2. Domain decomposition. partition_labels attaches the "partition:part"
    #    contract array, which is exactly a per-cell integer to colour by.
    labels = meshioplusplus.partition_labels(mesh, 6)
    tagged = meshioplusplus.Mesh(
        mesh.points,
        mesh.cells,
        cell_data={"partition:part": [np.asarray(b) for b in labels]},
    )
    emit("color_by_partition.svg", tagged, color_by="partition:part", cmap="turbo")

    # 3. Per-point error against a perturbed copy -- the kind of field a
    #    regression diff produces. coolwarm because the quantity is signed.
    rng = np.random.default_rng(0)
    moved = meshioplusplus.Mesh(
        mesh.points + rng.normal(scale=0.002, size=mesh.points.shape),
        mesh.cells,
    )
    error = np.linalg.norm(moved.points - mesh.points, axis=1)
    with_error = meshioplusplus.Mesh(
        mesh.points, mesh.cells, point_data={"error": error}
    )
    emit("color_by_diff_error.svg", with_error, color_by="error", cmap="coolwarm")

    return written


# Terminal-screen figures: (file, columns, rows, input stream, tui options, tui
# keyword arguments). The streams are SGR mouse reports (``CSI < b ; x ; y M``)
# and keys: a drag from one cell to another turns the camera by 360 degrees per
# screen width, a press and a release in one cell is a click.
def _drag(x0, y0, x1, y1):
    return (f"\x1b[<0;{x0};{y0}M\x1b[<32;{x1};{y1}M\x1b[<0;{x1};{y1}m").encode()


def _click(x, y):
    return f"\x1b[<0;{x};{y}M\x1b[<0;{x};{y}m".encode()


TERMINAL_FIGURES = [
    (
        "tui_loop.svg",
        100,
        34,
        _drag(40, 14, 47, 12),
        dict(color_by="height", cmap="viridis", colorbar=True, shading="smooth"),
        {},
    ),
    (
        "tui_help.svg",
        100,
        34,
        b"?",
        dict(color_by="height", cmap="magma", shading="smooth"),
        {},
    ),
    (
        "tui_braille.svg",
        100,
        34,
        _drag(40, 14, 44, 12) + b"+",
        dict(encoding="braille", edges="feature", shading="smooth"),
        {},
    ),
    (
        "tui_probe.svg",
        100,
        34,
        _click(36, 24) + b"i" + _click(56, 9) + b"i",
        dict(color_by="height", cmap="viridis", shading="smooth"),
        {},
    ),
    (
        "tui_command.svg",
        100,
        34,
        b":cmap magma\r:isolines 6\r:vectors",
        dict(color_by="height", cmap="viridis", shading="smooth"),
        {},
    ),
    (
        "tui_cutaway.svg",
        100,
        34,
        _drag(40, 14, 43, 13) + b"x,,",
        dict(color_by="height", cmap="viridis", shading="smooth", view="-x"),
        {},
    ),
    (
        "tui_compare.svg",
        101,
        34,
        _drag(30, 14, 36, 12),
        dict(color_by="u", cmap="coolwarm", shading="smooth"),
        {"compare": "step4"},
    ),
    (
        "tui_series.svg",
        100,
        34,
        b"]]",
        dict(color_by="u", cmap="coolwarm", shading="smooth"),
        {"series": True},
    ),
    (
        "tui_streamlines.svg",
        100,
        34,
        _drag(40, 14, 44, 12),
        dict(
            color_by="height",
            cmap="grey",
            shading="smooth",
            encoding="sextant",
            streamlines="flow",
            stream_seeds=36,
            stream_length=0.2,
        ),
        {"flow": True},
    ),
    (
        "tui_synthwave.svg",
        100,
        34,
        _drag(40, 14, 43, 12),
        dict(
            theme="synthwave",
            grid_floor=True,
            color_by="height",
            shading="smooth",
            edges="feature",
            bloom=True,
            encoding="sextant",
        ),
        {},
    ),
]


def _bunny():
    """The Stanford bunny of ``example/``, with its height as a point field."""
    mesh = meshioplusplus.read(REPO / "example" / "data" / "Bunny.stl")
    return meshioplusplus.Mesh(
        mesh.points, mesh.cells, point_data={"height": mesh.points[:, 2].copy()}
    )


def _bunny_flow():
    """The bunny with a spiral flow about its vertical axis, as a vector field."""
    mesh = _bunny()
    x, y = mesh.points[:, 0], mesh.points[:, 1]
    cx, cy = 0.5 * (x.min() + x.max()), 0.5 * (y.min() + y.max())
    flow = np.stack([-(y - cy), x - cx, 0.4 * np.hypot(x - cx, y - cy)], axis=1)
    return meshioplusplus.Mesh(
        mesh.points, mesh.cells, point_data={**mesh.point_data, "flow": flow}
    )


def _bunny_series(folder: pathlib.Path, steps: int = 4) -> list:
    """A short time series: a travelling wave over the bunny's height."""
    mesh = meshioplusplus.read(REPO / "example" / "data" / "Bunny.stl")
    z = mesh.points[:, 2] / 100.0
    paths = []
    for k in range(steps):
        u = np.sin(6.0 * z + 1.2 * k) * (1.0 + 0.3 * k)
        path = folder / f"bunny_{k + 1}.vtu"
        # Uncompressed, as in tests/python/test_tui.py: the native viewer reads
        # this series itself, and a build without zlib cannot inflate VTU.
        meshioplusplus.write(
            path,
            meshioplusplus.Mesh(mesh.points, mesh.cells, point_data={"u": u}),
            compression=None,
        )
        paths.append(str(path))
    return paths


def terminal_figures(dry_run: bool) -> list[pathlib.Path]:
    """The interactive viewer's screens."""
    paths = [IMAGES / entry[0] for entry in TERMINAL_FIGURES]
    if dry_run:
        return paths
    try:
        from meshioplusplus import _core  # noqa: F401
    except ImportError:
        print(
            "  skipping the terminal figures: the compiled core is not available",
            file=sys.stderr,
        )
        return []
    import tempfile

    sys.path.insert(0, str(REPO / "tools"))
    import ansi_screen

    mesh = _bunny()
    with tempfile.TemporaryDirectory() as tmp:
        series = _bunny_series(pathlib.Path(tmp))
        for name, cols, rows, script, options, extra in TERMINAL_FIGURES:
            kwargs = {}
            if extra.get("series"):
                kwargs["series"] = series
                target = None
                title = "bunny_*.vtu"
            elif extra.get("flow"):
                target = _bunny_flow()
                title = "bunny.stl"
            elif extra.get("compare"):
                kwargs["compare"] = series[3]
                target = series[0]
                title = None
            else:
                target = mesh
                title = "bunny.stl"
            result = meshioplusplus.tui(
                target,
                replay=script,
                cols=cols,
                rows=rows,
                color_depth="truecolor",
                title=title,
                **kwargs,
                **options,
            )
            screen = ansi_screen.replay(result["output"], cols, rows)
            path = IMAGES / name
            path.write_text(
                screen.to_svg(title=f"meshioplusplus tui, {cols}x{rows} terminal"),
                encoding="utf-8",
            )
            print(f"  wrote {_display(path)}")
    return paths


def raster_figures(dry_run: bool) -> list[pathlib.Path]:
    """The shaded Polyscope screenshots."""
    path = VIEWER / "desktop-viewer.png"
    if dry_run:
        return [path]
    try:
        import polyscope  # noqa: F401
    except ImportError:
        print(
            "  skipping the raster figures: polyscope is not installed "
            "(pip install meshioplusplus[viewer])",
            file=sys.stderr,
        )
        return []
    quality = meshioplusplus.attach_quality(_bracket())
    meshioplusplus.screenshot(
        quality, path, color_by="quality:scaled_jacobian", size=(1600, 1200)
    )
    print(f"  wrote {_display(path)}")
    return [path]


# The figures of each notebook in order; None for one the docs do not show.
NOTEBOOK_FIGURES = {
    "72_tetrahedralize_backends.ipynb": (
        "tetrahedralize_backends_counts.png",
        "tetrahedralize_backends_quality.png",
        "tetrahedralize_backends_cutaway.png",
        None,  # the plate whose skin is split
        "tetrahedralize_backends_hard.png",
        "tetrahedralize_backends_hard_angles.png",
    ),
    "101_diagnose.ipynb": ("repair_diagnose.png", "repair_diagnose_inside.png"),
    "102_repair_operations.ipynb": (
        "repair_fill_holes.png",
        "repair_stitch.png",
        "repair_ladder.png",
        "repair_intersections.png",
        "repair_wrap_local_sharp.png",
        "repair_wrap_close_gaps.png",
    ),
    "103_delaunay_and_dual_surfaces.ipynb": (
        "generators_delaunay_3d.png",
        "generators_delaunay_2d.png",
        "generators_isosurface_dual.png",
        "generators_adapt_surface.png",
        "generators_remesh_volume.png",
    ),
    "104_meshing_strategies.ipynb": (
        "generators_strategies.png",
        "generators_strategies_cells.png",
        "generators_strategies_jacobian.png",
        "generators_strategies_dihedral.png",
        "generators_strategies_seconds.png",
        "generators_hard_shapes.png",
        "generators_hard_distance.png",
        None,  # the least angles of the harder shapes
        None,  # the Voronoi cells
    ),
    "106_math_on_meshes.ipynb": (
        "math_vortex.png",
        "math_topology.png",
        "math_pod.png",
        "math_spr_convergence.png",
        "math_metric_ellipses.png",
        "math_mortar.png",
        "math_hodge_exact.png",
        "math_hodge_harmonic.png",
    ),
    "107_curved_swept_meshes.ipynb": (
        "curved_sweep_trefoil.png",
        "curved_loft_duct.png",
        "curved_sweep_hex_channel.png",
        "curved_clean_quads_doublets.png",
        "curved_pillow_hex_cylinder.png",
        "curved_untangle_curved_bar.png",
    ),
    "108_reconstruct_deform_uv.ipynb": (
        "recon_methods.png",
        "recon_density.png",
        "deform_bar.png",
        "deform_cage.png",
        "deform_uv_head.png",
        "deform_uv_atlases.png",
    ),
    "109_3d_tiles.ipynb": ("tile_levels.png", "tile_chosen.png", None),
    "110_corner_point_grids.ipynb": (
        "corner_point_dome.png",
        "corner_point_section.png",
    ),
}


def notebook_figures(dry_run: bool) -> list[pathlib.Path]:
    """The figures of the executed notebooks, without their white margins."""
    names = [name for group in NOTEBOOK_FIGURES.values() for name in group if name]
    if dry_run:
        return [IMAGES / name for name in names]
    try:
        from PIL import Image, ImageChops
    except ImportError:
        print("  skipping the notebook figures: no Pillow", file=sys.stderr)
        return []
    paths = []
    for notebook, group in NOTEBOOK_FIGURES.items():
        cells = json.loads((REPO / "example" / "python" / notebook).read_text("utf-8"))
        images = [
            output["data"]["image/png"]
            for cell in cells["cells"]
            for output in cell.get("outputs", [])
            if "image/png" in output.get("data", {})
        ]
        if len(images) != len(group):
            raise SystemExit(f"{notebook}: {len(images)} figures, not {len(group)}")
        for name, data in zip(group, images):
            if name is None:
                continue
            image = Image.open(io.BytesIO(base64.b64decode(data))).convert("RGB")
            blank = Image.new("RGB", image.size, "white")
            left, top, right, bottom = ImageChops.difference(image, blank).getbbox()
            image = image.crop((left - 20, top - 20, right + 20, bottom + 20))
            image.thumbnail((1400, 2800), Image.Resampling.LANCZOS)
            image.quantize(128).save(IMAGES / name, optimize=True)
            print(f"  wrote {_display(IMAGES / name)}")
            paths.append(IMAGES / name)
    return paths


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--list",
        action="store_true",
        help="print the files that would be written and exit",
    )
    parser.add_argument(
        "--vector-only",
        action="store_true",
        help="skip the polyscope raster figures",
    )
    parser.add_argument(
        "--notebooks-only",
        action="store_true",
        help="write only the figures taken from the executed notebooks",
    )
    args = parser.parse_args()

    if not SAMPLE.exists():
        print(f"missing sample mesh {SAMPLE}", file=sys.stderr)
        return 1

    if not args.list:
        IMAGES.mkdir(parents=True, exist_ok=True)
        VIEWER.mkdir(parents=True, exist_ok=True)
        print("regenerating doc figures from", SAMPLE.relative_to(REPO))

    if args.notebooks_only:
        written = notebook_figures(args.list)
        if args.list:
            for path in written:
                print(_display(path))
        return 0

    written = vector_figures(args.list)
    written += terminal_figures(args.list)
    if not args.vector_only:
        written += raster_figures(args.list)
        written += notebook_figures(args.list)

    if args.list:
        for path in written:
            print(_display(path))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
