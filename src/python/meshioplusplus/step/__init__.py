"""STEP (ISO 10303-21, AP214): read through the optional OpenCASCADE backend,
written as a faceted B-rep solid without it.

Reading needs a CAD kernel: a core built with ``-DMESHIOPLUSPLUS_WITH_OCCT=ON``
(OpenCASCADE, LGPL-2.1 with the OCCT exception, bring your own). Without it,
:func:`read` raises ``NotImplementedError`` naming the flag; there is no
Python twin of a kernel.
"""

from .. import _core
from .._fallback import core_declined
from .._files import is_buffer
from .._helpers import register_format
from ._step import write as _py_write

_NEEDS_OCCT = (
    "reading needs the OpenCASCADE backend: the PyPI wheels get it from the "
    "meshioplusplus-occt package (pip install meshioplusplus[occt]); a source build "
    "needs -DMESHIOPLUSPLUS_WITH_OCCT=ON (OpenCASCADE 7.6 or later, "
    "build/build-occt.sh builds one)"
)


def _read_cad(
    fmt, filename, deflection, angular_deflection, heal=False, sew_tolerance=0.0
):
    if is_buffer(filename, "r"):
        raise NotImplementedError(f"meshio++: {fmt}: reading needs a file path")
    from .._plugins import load_plugins

    load_plugins()
    reader = getattr(_core, f"{fmt}_read", None) if _core is not None else None
    if reader is None or not getattr(_core, "__has_occt__", False):
        raise NotImplementedError(f"meshio++: {fmt}: {_NEEDS_OCCT}")
    return reader(
        str(filename),
        float(deflection),
        float(angular_deflection),
        bool(heal),
        float(sew_tolerance),
    )


def read(
    filename, deflection=0.0, angular_deflection=0.5, heal=False, sew_tolerance=0.0
):
    """Read a STEP file as its triangulation, through OpenCASCADE.

    The shape is triangulated by ``BRepMesh`` at ``deflection`` (a length; at
    most 0 takes 1e-3 of the bounding-box diagonal) and ``angular_deflection``
    (radians) into one ``triangle`` block with the ``cad:*`` cell data; the
    shape's faces, trimming loops and edges, as NURBS, are in
    ``mesh.info["brep"]``, which :func:`meshioplusplus.cad_json.write` writes as
    Kratos CAD JSON.

    ``heal=True`` repairs the shape before it is extracted: ``ShapeFix_Shape``,
    then sewing (``BRepBuilderAPI_Sewing``) at ``sew_tolerance``, a length; at
    most 0 takes 1e-5 of the bounding-box diagonal, raised to the shape's own
    largest tolerance but never past 1e-3 of the diagonal. A positive ``sew_tolerance`` sews even without
    ``heal``. What healing did is the ``heal`` member of
    ``json.loads(mesh.info["brep"]["extra"])``: ``healed``, ``fixed``,
    ``sew_tolerance``, ``free_edges_before``, ``free_edges_after``,
    ``multiple_edges`` and ``degenerated``.

    :raises NotImplementedError: in a build without OpenCASCADE.
    """
    return _read_cad(
        "step", filename, deflection, angular_deflection, heal, sew_tolerance
    )


def _read_healed(filename, file_format=None, heal=False, sew_tolerance=0.0):
    """Read a STEP or IGES file with the healing options (the CLIs and MCP)."""
    from pathlib import Path

    from .._helpers import _filetypes_from_path

    fmt = file_format
    if fmt is None:
        candidates = _filetypes_from_path(Path(filename))
        fmt = candidates[0] if candidates else None
    if fmt not in ("step", "iges", "openscad"):
        raise ValueError(
            "meshio++: heal and sew_tolerance apply to STEP, IGES and OpenSCAD inputs, "
            f"not {fmt!r}"
        )
    if fmt == "openscad":
        from .. import openscad

        return openscad.read(filename, heal=heal, sew_tolerance=sew_tolerance)
    return _read_cad(fmt, filename, 0.0, 0.5, heal, sew_tolerance)


_FACES = ("auto", "planar", "fitted", "facet")


def write(filename, mesh, faces="auto", tolerance=0.0):
    """Write a closed surface (or a volume mesh's skin) as a STEP solid.

    :param faces: how facets become faces. ``"planar"`` merges edge-connected
        coplanar facets into one planar face (holes as inner bounds);
        ``"fitted"`` writes the patches :func:`meshioplusplus.segment` and
        :func:`meshioplusplus.fit_primitives` annotated as plane, sphere,
        cylinder, cone and torus faces, the rest as with ``"planar"``;
        ``"auto"`` (the default) is ``"fitted"`` when the mesh carries those
        patches, else ``"planar"``; ``"facet"`` writes one face per facet.
    :param tolerance: ``"fitted"`` only: how far, as a length, a patch's
        points may lie from its surface; at most 0 is automatic.

    The C++ core writes every mode for real file paths. The byte-identical
    Python twin writes ``"facet"`` only: ``"auto"`` falls back to it with a
    warning, and ``"planar"`` or ``"fitted"`` raise ``NotImplementedError``.
    """
    faces = str(faces)
    if faces not in _FACES:
        raise ValueError(
            "meshio++: step: faces must be 'auto', 'planar', 'fitted' or 'facet'"
        )
    if not is_buffer(filename, "w"):
        try:
            _core.step_write(str(filename), mesh, faces, float(tolerance))
            return
        except Exception as exc:
            if not core_declined(exc, "step", "write", filename):
                raise
    if faces in ("planar", "fitted"):
        raise NotImplementedError(
            f"meshio++: step: faces='{faces}' needs the C++ core "
            "(meshioplusplus._core); its Python twin writes faces='facet' only"
        )
    if faces == "auto":
        from .._common import warn

        warn(
            "step: one face per facet: merging faces needs the C++ core, "
            "so the Python twin writes faces='facet'"
        )
    return _py_write(filename, mesh)


register_format("step", [".step", ".stp"], read, {"step": write})

__all__ = ["read", "write"]
