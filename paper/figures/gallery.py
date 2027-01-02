"""Four meshes, made and drawn by meshio++ alone (needs the compiled package)."""

import numpy as np
from style import WIDTH, plt, save

import meshioplusplus as mio

SIZE = 700
LOOK = {"supersample": 4, "background": (255, 255, 255, 255), "azimuth": 35}


def dented_ball(cells):
    """A ball of tetrahedra, its surface pushed in and out by a smooth function."""
    ball = mio.convert_cells(mio.ball(n=cells), "simplexify")
    points = np.array(ball.points)
    bumps = 1.0 + 0.18 * np.prod(np.sin(3.0 * points + 0.4), axis=1)
    ball.points = points * bumps[:, None]
    return ball


volume, solid = dented_ball(8), dented_ball(20)
x, y, z = np.asarray(solid.points).T
solid.point_data["field"] = np.sin(4 * x) * np.cos(3 * y) + z

fine = mio.extract_surface(dented_ball(24))
curved = mio.compute_curvature(fine)
name = next(n for n in curved.point_data if "mean" in n)
half = mio.crop(volume, plane=((1e-6, 0, 0), (-1, 0, 0)))
coarse = mio.decimate(fine, ratio=0.06)

panels = [
    (
        "a volume, cut open",
        half,
        {"edges": "all", "fill_color": (134, 182, 239)},
    ),
    (
        "mean curvature",
        curved,
        {"color_by": name, "clip": (2, 98), "shading": "smooth", "cmap": "viridis"},
    ),
    (
        "a field on a cut",
        solid,
        {"cutaway": "-x:0.5", "color_by": "field", "shading": "flat"},
    ),
    (
        "decimated to six per cent",
        coarse,
        {"edges": "all", "fill_color": (134, 182, 239)},
    ),
]
figure, axes = plt.subplots(1, 4, figsize=(WIDTH, 1.85))
for axis, (title, mesh, options) in zip(axes, panels):
    axis.imshow(mio.render_image(mesh, SIZE, SIZE, **LOOK, **options))
    axis.set_title(title, fontsize=7.5, loc="center")
    axis.set_axis_off()
figure.tight_layout(pad=0.3)
figure.set_dpi(300)
save(figure, "gallery")
