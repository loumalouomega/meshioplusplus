from pathlib import Path

from .. import _core
from .._fallback import core_declined
from .._helpers import register_format
from ._openfoam import read as _py_read

# The writer lives only in the compiled core. That is deliberate rather than an
# omission: a pure-Python twin would have to re-implement the per-cell winding
# repair, which is a discrete branch on the sign of an enclosed volume, and two
# implementations of such a branch can land on opposite sides for a
# near-degenerate cell and then diverge macroscopically -- the same reasoning
# that keeps `smooth`'s inversion guard out of its numpy fallback. It is also
# dead code in practice: `openfoam_write` needs no optional dependency, so it is
# present in every wheel and in every source build that has Python bindings at
# all, including the Windows CI leg that runs the format fallbacks.
_HAS_WRITE = hasattr(_core, "openfoam_write")


def read(filename, region="", points_only=False, arrays=None, time_step=0, cloud=None):
    """Read an OpenFOAM polyMesh case (C++ core, Python fallback).

    ``region`` selects one region of a multi-region case (v11.4.0, roadmap §1
    tier B2): ``<case>/constant/<region>/polyMesh``. ``time_step``/``arrays``
    (same tier) select a time directory (``<case>/<time>/``) and which of its
    fields to attach as ``point_data``/``cell_data`` -- also reachable through
    ``meshioplusplus.read(path, time_step=..., arrays=...)``, since this
    shim's signature is what lets the generic dispatcher forward them. The
    Python fallback reader has none of this -- no multi-region concept, no
    field reading at all -- so a ``region``/non-default ``time_step``
    request, or a case the compiled core recognised as multi-region, re-raises
    rather than silently falling back to a worse or plain-wrong result.

    ``cloud`` reads one Lagrangian cloud (``<case>/<time>/lagrangian/<cloud>/``)
    instead of the mesh: its particles as ``vertex`` cells, with the cloud's
    per-particle fields as ``point_data``. The Cartesian ``positions`` are used where
    there are any; barycentric ones are placed in the case's mesh.
    ``time_step`` selects among the time directories that hold the cloud. A particle
    is not a node of the case's mesh, so this is a separate mesh. Core only.
    """
    if cloud:
        return _core.openfoam_read_cloud(
            str(filename), cloud, points_only, arrays, time_step
        )
    try:
        return _core.openfoam_read(
            str(filename), region, points_only, arrays, time_step
        )
    except Exception as exc:
        if region or time_step or "multi-region" in str(exc):
            raise
        if not core_declined(exc, "openfoam", "read", filename):
            raise
    return _py_read(filename)


def write(
    filename,
    mesh,
    binary=False,
    label_bits=32,
    scalar_bits=64,
    region="",
    decomposed=False,
    region_family="",
    compression=None,
):
    """Write an OpenFOAM polyMesh case.

    ``filename`` may be a ``.foam`` marker file, a directory named ``polyMesh``,
    or any other directory taken as the case root; ``<case>/constant/polyMesh/``
    is created as needed. This is the only meshio++ writer that produces a
    directory rather than a file.

    Patch names and types are taken from ``mesh.cell_tags`` and
    ``mesh.openfoam_patch_types`` when present (both are set by :func:`read`).
    In a mesh converted from another format each named region of boundary cells
    or sides is a patch of type ``patch``, and the faces in none of them join
    ``defaultFaces``, which is what ``blockMesh`` itself produces.

    ``binary`` (v15.5.0, roadmap §1.1) writes ``points``/``owner``/``neighbour``/
    zone label lists as raw little-endian bytes and ``faces`` the same
    length-prefixed-per-face way the reader already understood; ASCII (the
    default) is unchanged. ``label_bits``/``scalar_bits`` (32 or 64) set the
    integer/floating-point width and are only meaningful with ``binary=True`` --
    reachable from Python and C++ only, not from the flat bindings or either
    CLI's ``--binary``/``--ascii`` (which always use the 32/64 default). A
    binary request on a big-endian host raises by name.

    ``region`` writes one region of a multi-region case: ``<case>/constant/<region>/
    polyMesh`` and the fields under ``<time>/<region>/``; call it once per region.
    ``constant/regionProperties`` is made only when asked: ``region_family="fluid"``
    lists ``region`` under that family in it (an existing file is read, the region
    added to the family, and the file written again), see
    :func:`write_region_properties`. meshio++ cannot know the family names a solver
    expects, so it never invents them; without ``region_family`` the reader still
    finds the regions under ``constant/``.

    ``decomposed=True`` writes a decomposed case instead (``decomposePar``'s layout):
    ``processorN/constant/polyMesh`` for every processor in
    ``cell_data["partition:part"]`` (``meshioplusplus.partition_labels``), with
    ``processor`` patches between neighbours, the ``*ProcAddressing`` lists and each
    processor's share of the fields; reading the case back reassembles the mesh.
    Write it into a fresh directory.

    ``compression="gzip"`` writes every case file gzipped (``points.gz``,
    ``faces.gz``, the field files, ...), as OpenFOAM's ``writeCompression on``
    does, and removes a plain file of the same name; the reader takes either
    form. It needs a core built with zlib. ``None`` (the default) writes plain
    files and removes a ``.gz`` one of the same name.

    Note there is deliberately no Python fallback: a swallowed write error would
    mean a different implementation silently produced a different case.
    """
    if not _HAS_WRITE:
        raise RuntimeError(
            "meshio++: the OpenFOAM writer requires the compiled core "
            "(meshioplusplus._core.openfoam_write), which this installation "
            "does not provide"
        )
    compress = _compress_flag(compression)
    properties = None
    if region_family:
        if not region or decomposed:
            raise ValueError("region_family needs region= (and not decomposed=True)")
        properties = _region_properties_with(filename, region_family, region)
    _core.openfoam_write(
        str(filename),
        mesh,
        getattr(mesh, "cell_tags", None) or {},
        getattr(mesh, "openfoam_patch_types", None) or {},
        binary,
        label_bits,
        scalar_bits,
        region,
        decomposed,
        compress,
    )
    if properties is not None:
        write_region_properties(filename, properties)


def _compress_flag(compression):
    """``compression=`` as the core's flag: ``None`` writes plain files,
    ``"gzip"`` gzipped ones (``writeCompression on``)."""
    if compression is None:
        return False
    if compression == "gzip":
        return True
    raise ValueError(
        f"OpenFOAM: compression must be None or 'gzip', not {compression!r}"
    )


def _region_properties_with(filename, family, region):
    """The case's ``regionProperties`` families with ``region`` added to ``family``."""
    root = Path(filename)
    root = root.parent if root.suffix == ".foam" else root
    families = {}
    props = root / "constant" / "regionProperties"
    if props.exists() or props.with_name(props.name + ".gz").exists():
        families = read_region_properties(filename)
    for other, names in families.items():
        if region in names and other != family:
            raise ValueError(
                f"region {region!r} is already listed under {other!r} in "
                "regionProperties"
            )
    names = families.setdefault(family, [])
    if region not in names:
        names.append(region)
    return families


def write_region_properties(filename, regions):
    """Write ``constant/regionProperties`` of a multi-region case.

    ``regions`` maps a solver family to its region names, in order, e.g.
    ``{"fluid": ["water", "air"], "solid": ["heater"]}``, written as the
    ``regions ( fluid (water air) solid (heater) );`` list that
    ``chtMultiRegionFoam``-style solvers read. The family names are the solver's
    own and are written verbatim; meshio++ does not guess them. The file is
    replaced, not merged. ``filename`` is the case (a ``.foam`` file or a case
    directory). Compiled core only, like :func:`write`.
    """
    if not hasattr(_core, "openfoam_write_region_properties"):
        raise RuntimeError(
            "meshio++: writing regionProperties requires the compiled core "
            "(meshioplusplus._core.openfoam_write_region_properties), which this "
            "installation does not provide"
        )
    _core.openfoam_write_region_properties(
        str(filename), {k: list(v) for k, v in dict(regions).items()}
    )


def read_region_properties(filename):
    """Read ``constant/regionProperties`` of a multi-region case as
    ``{family: [region, ...]}``, in file order. Raises when the file is missing or
    has no ``regions ( family (names) ... )`` list. Compiled core only."""
    if not hasattr(_core, "openfoam_read_region_properties"):
        raise RuntimeError(
            "meshio++: reading regionProperties requires the compiled core "
            "(meshioplusplus._core.openfoam_read_region_properties), which this "
            "installation does not provide"
        )
    return _core.openfoam_read_region_properties(str(filename))


class SeriesWriter:
    """Write a transient case: ``constant/polyMesh`` once and a time directory of
    fields (``point_data``/``cell_data``) per step, named by the time (``0.5``,
    ``1e-05``). ``write_sequence(path, steps, file_format="openfoam")`` uses it.
    Compiled core only, like :func:`write`.

    >>> with meshioplusplus.openfoam.SeriesWriter("run/case.foam") as w:
    ...     for time, mesh in steps:
    ...         w.write(time, mesh)
    """

    def __init__(
        self,
        filename,
        binary=False,
        label_bits=32,
        scalar_bits=64,
        region="",
        mesh=None,
        compression=None,
    ):
        if not hasattr(_core, "OpenFoamSeriesWriter"):
            raise RuntimeError(
                "meshio++: the OpenFOAM writer requires the compiled core "
                "(meshioplusplus._core.OpenFoamSeriesWriter), which this installation "
                "does not provide"
            )
        compress = _compress_flag(compression)
        self._args = (str(filename), binary, label_bits, scalar_bits, region, compress)
        self._core = None

    def write(self, time, mesh):
        if self._core is None:
            path, binary, label_bits, scalar_bits, region, compress = self._args
            self._core = _core.OpenFoamSeriesWriter(
                path,
                getattr(mesh, "cell_tags", None) or {},
                getattr(mesh, "openfoam_patch_types", None) or {},
                binary,
                label_bits,
                scalar_bits,
                region,
                compress,
            )
        self._core.write(float(time), mesh)

    def close(self):
        if self._core is not None:
            self._core.finalize()
            self._core = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False


# Advertise the writer only when it can actually run, so `meshioplusplus.write`
# does not offer a format that always raises.
register_format("openfoam", [".foam"], read, {"openfoam": write} if _HAS_WRITE else {})

__all__ = [
    "read",
    "write",
    "SeriesWriter",
    "read_region_properties",
    "write_region_properties",
]
