from typing import Union

from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from ._gltf import write as _py_write
from ._gltf import write_buffer as _py_write_buffer
from ._gltf_read import read as _py_read


def write(
    filename,
    mesh,
    split_angle: float = 30.0,
    normal_weight: str = "angle",
    normals: bool = True,
    fields: bool = True,
    color_by: Union[str, None] = None,
    component: Union[int, None] = None,
    cmap: str = "viridis",
    vmin: Union[float, None] = None,
    vmax: Union[float, None] = None,
    nan_color: str = "#808080",
    unlit: bool = True,
    up_axis: str = "auto",
    recenter: bool = True,
    scale: float = 1.0,
    by_region: bool = True,
    container: str = "auto",
    texture=None,
    compression: Union[str, None] = None,
):
    """Write a glTF 2.0 file (C++ core for real file paths, Python fallback).

    ``.glb`` writes the binary container; ``.gltf`` writes JSON with a
    ``<name>.bin`` beside it (``container`` overrides the suffix). The surface
    of the mesh is exported: the skin of volume cells, 2-D cells, ``line``
    cells as ``LINES`` and ``vertex`` cells or a cell-less mesh as ``POINTS``,
    one named node per cell region.

    glTF normals are per vertex, so points are duplicated where the surface
    creases by more than ``split_angle`` degrees (``[0, 180]``); ``normal_weight``
    is ``"angle"`` or ``"area"``, and ``normals=False`` writes none.

    Every one-to-four component ``point_data`` array is exported raw as
    ``_NAME`` (``fields=False`` skips them), except ``gltf:morph:<k>``, the
    ``POSITION`` displacements of morph target ``k``, written as ``targets``
    with ``field_data["gltf:morph:weights"]`` as the default weights and
    ``field_data["gltf:morph:times"]`` with ``["gltf:morph:animation"]`` as a
    ``LINEAR`` weights animation. ``color_by`` names a ``point_data``
    or ``cell_data`` array to bake into ``COLOR_0`` through ``cmap``
    (``viridis``, ``coolwarm``, ``turbo``, ``magma``, ``inferno``,
    ``plasma``, ``grey`` or ``synthwave``, or a reversed ``_r`` variant) over ``vmin``..``vmax`` (default:
    the finite range of what is exported), the material then being
    ``KHR_materials_unlit`` unless ``unlit=False``; non-finite values take
    ``nan_color``. Multi-component arrays reduce to ``component`` or to their
    magnitude.

    The output is Y-up, right-handed, ``float32``. ``up_axis`` names the source
    axis that points up (``"auto"`` is ``y`` for a flat mesh and ``z``
    otherwise); the rotation, ``scale`` (source unit to metres) and the
    bounding-box centre that ``recenter`` subtracts all live on the root node,
    not in the coordinates. ``by_region=False`` writes one node.

    ``texture`` (a ``.png`` path, PNG bytes or an ``(h, w, 3|4)`` uint8 image) is
    embedded as the material's ``baseColorTexture`` over ``uv``'s ``TEXCOORD_0``;
    a mesh read from a textured file carries it as ``field_data["texture:png"]``,
    which is written back the same way.

    ``compression="meshopt"`` stores the vertex and index data as the lossless
    ``EXT_meshopt_compression`` (a triangle's corners may rotate, keeping its
    winding), which a reader without the extension refuses. It needs a core
    built with meshoptimizer or the ``meshoptimizer`` package.
    """
    if texture is not None:
        mesh = _with_texture(mesh, texture)
    kwargs = dict(
        up_axis=up_axis,
        normal_weight=normal_weight,
        normals=normals,
        fields=fields,
        recenter=recenter,
        by_region=by_region,
        unlit=unlit,
        split_angle=split_angle,
        scale=scale,
        color_by=color_by,
        component=component,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        nan_color=nan_color,
        compression=compression,
    )
    if is_buffer(filename, "w"):
        if container not in ("auto", "glb", "binary"):
            raise ValueError(
                "meshio++: gltf: only the binary (glb) container can be written to a buffer"
            )
        return _py_write_buffer(filename, mesh, **kwargs)
    try:
        # By keyword: the names match the py::arg list in the _core bindings.
        _core.gltf_write(
            str(filename),
            mesh,
            container=container,
            up_axis=up_axis,
            normal_weight=normal_weight,
            normals=normals,
            fields=fields,
            recenter=recenter,
            by_region=by_region,
            unlit=unlit,
            split_angle=float(split_angle),
            scale=float(scale),
            color_by=color_by or "",
            component=component,
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            nan_color=nan_color,
            compression=compression or "none",
        )
        return None
    except Exception as exc:
        if not core_declined(exc, "gltf", "write", filename):
            raise
    return _py_write(filename, mesh, container=container, **kwargs)


def _with_texture(mesh, texture):
    """A shallow copy of ``mesh`` carrying ``texture`` as ``field_data["texture:png"]``."""
    import copy

    import numpy as np

    from .._png import texture_bytes

    out = copy.copy(mesh)
    out.field_data = dict(mesh.field_data)
    out.field_data["texture:png"] = np.frombuffer(
        texture_bytes(texture), np.uint8
    ).copy()
    return out


def read(filename, points_only=False, arrays=None, weld=False, time_step=0):
    """Read a glTF 2.0 file (``.glb``, or ``.gltf`` with external or ``data:`` buffers).

    A general reader (C++ core for real file paths, Python twin otherwise):
    ``POINTS`` become ``vertex``, ``LINES``/``LINE_STRIP``/``LINE_LOOP`` ``line``
    and ``TRIANGLES``/``TRIANGLE_STRIP``/``TRIANGLE_FAN`` ``triangle`` cells;
    every accessor layout (component type, ``normalized``, ``byteStride``,
    sparse, ``KHR_mesh_quantization``) is read; node transforms are applied
    into world space, and the root node meshio++'s writer emits (up axis, scale,
    recentring) is undone. A node name becomes a cell region, ``_NAME``
    attributes become ``point_data``, ``COLOR_0`` becomes ``gltf:color``,
    ``TEXCOORD_0`` becomes ``uv`` (``v`` flipped back to a bottom-left origin).
    ``weld=True`` merges vertices with identical positions (the writer splits
    one per smooth fan). The first image's bytes become
    ``field_data["texture:png"]`` (``texture:jpeg`` for a JPEG), undecoded. Draco
    and meshopt compression are decoded by a core built with
    ``MESHIOPLUSPLUS_WITH_DRACO`` / ``MESHIOPLUSPLUS_WITH_MESHOPT`` or, in the
    Python twin, with the ``DracoPy`` / ``meshoptimizer`` packages, and refused
    by name otherwise. Morph targets become
    ``point_data["gltf:morph:<k>"]`` (``POSITION`` displacements) with
    ``field_data["gltf:morph:weights"]``, and a weights animation
    ``field_data["gltf:morph:times"]`` and ``["gltf:morph:animation"]``, the
    names the writer takes; ``time_step`` selects a keyframe of that animation
    and applies its weights to the positions; skins, other animations and
    further images are skipped with a warning.
    """
    if not is_buffer(filename, "r"):
        try:
            return _core.gltf_read(
                str(filename), points_only, arrays, bool(weld), int(time_step)
            )
        except Exception as exc:
            if not core_declined(exc, "gltf", "read", filename):
                raise
    return _py_read(
        filename,
        points_only=points_only,
        arrays=arrays,
        weld=weld,
        time_step=time_step,
    )


class SeriesWriter:
    """Write a time series of deforming point positions as a single glTF 2.0 file
    whose morph targets and LINEAR weights animation step through them."""

    def __init__(
        self,
        filename,
        container="auto",
        up_axis="auto",
        recenter=True,
        scale=1.0,
        by_region=True,
        split_angle=30.0,
        normal_weight="angle",
        normals=True,
        fields=True,
        compression=None,
    ):
        self._filename = str(filename)
        try:
            self._impl = _core.GltfSeriesWriter(
                self._filename,
                container=container,
                up_axis=up_axis,
                recenter=bool(recenter),
                scale=float(scale),
                by_region=bool(by_region),
                split_angle=float(split_angle),
                normal_weight=normal_weight,
                normals=bool(normals),
                fields=bool(fields),
                compression=compression or "none",
            )
        except Exception as exc:
            if not core_declined(exc, "gltf", "write", filename):
                raise
            from ._gltf import SeriesWriter as _PySeriesWriter

            self._impl = _PySeriesWriter(
                self._filename,
                container=container,
                up_axis=up_axis,
                recenter=recenter,
                scale=scale,
                by_region=by_region,
                split_angle=split_angle,
                normal_weight=normal_weight,
                normals=normals,
                fields=fields,
                compression=compression,
            )

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        if exc_type is None:
            self.finalize()
        return False

    @property
    def num_steps(self):
        return self._impl.num_steps

    def write(self, time, mesh):
        self._impl.write(float(time), mesh)

    def finalize(self):
        self._impl.finalize()


register_format("gltf", [".gltf", ".glb"], read, {"gltf": write})

__all__ = ["SeriesWriter", "read", "write"]
