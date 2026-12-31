"""Helpers for videos about meshes, on ManimCommunity and ``meshioplusplus.to_manim``.

Documentation of the library, not part of its API: ``example/manim/README.md``.
"""

from . import fixtures
from .animations import (
    Explode,
    FieldPlayback,
    GrowCells,
    OperationWipe,
    Recolor,
    RefineMorph,
    WarpByVector,
    fade_cells,
    highlight_cells,
)
from .annotations import CellCallout, CodeCaption, ColorBar, Histogram, NodeLabels
from .common import EndCard, Shot, TitleCard
from .mesh import (
    cell_center,
    cell_submobject,
    faces_of,
    field_rgba,
    get_rgba,
    set_field,
)
from .raster import raster_mesh, raster_turntable

__all__ = [
    "CellCallout",
    "CodeCaption",
    "ColorBar",
    "EndCard",
    "Explode",
    "FieldPlayback",
    "GrowCells",
    "Histogram",
    "NodeLabels",
    "OperationWipe",
    "Recolor",
    "RefineMorph",
    "Shot",
    "TitleCard",
    "WarpByVector",
    "cell_center",
    "cell_submobject",
    "fade_cells",
    "fixtures",
    "faces_of",
    "field_rgba",
    "get_rgba",
    "highlight_cells",
    "raster_mesh",
    "raster_turntable",
    "set_field",
]
