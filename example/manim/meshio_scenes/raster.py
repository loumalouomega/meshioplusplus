"""A mesh of any size as pictures, drawn by ``meshioplusplus.render_image``.

A path per face stops being practical at a few thousand faces. The core's own
renderer takes a million; what is lost is depth between the mesh and 3-D mobjects,
and moving one face.
"""

import manim as m
import numpy as np

import meshioplusplus as mio


def _pixels(mesh, pixels, options):
    return np.array(mio.render_image(mesh, width=pixels, height=pixels, **options))


def raster_mesh(mesh, height=6.0, pixels=1080, **options):
    """One picture of a mesh, with a transparent background."""
    return m.ImageMobject(_pixels(mesh, pixels, options)).set(height=height)


def raster_turntable(scene, mesh, seconds=6.0, turn=360.0, height=6.0, **options):
    """Turn a large mesh in front of a still camera, one picture per frame."""
    pixels = options.pop("pixels", m.config.pixel_height)
    azimuth = float(options.pop("azimuth", 30.0))
    picture = raster_mesh(mesh, height, pixels, azimuth=azimuth, **options)
    progress = m.ValueTracker(0.0)

    def redraw(image):
        angle = azimuth + turn * progress.get_value()
        image.pixel_array = _pixels(mesh, pixels, dict(options, azimuth=angle))

    scene.fixed(picture)
    picture.add_updater(redraw)
    scene.play(progress.animate.set_value(1.0), rate_func=m.linear, run_time=seconds)
    picture.clear_updaters()
    return picture
