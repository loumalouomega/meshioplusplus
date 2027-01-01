import inspect
import pathlib

import numpy as np

from .._colormap import NAMES as CMAP_NAMES
from .._common import warn
from .._exceptions import ReadError
from .._helpers import _filetypes_from_path, _get_writer, read, write
from ._common import add_io_args
from ._json import emit_json

# Colouring reaches the writer as keyword arguments, and only the SVG and TikZ
# writers accept them -- every other writer would raise on the unexpected kwarg,
# so the flags are validated against the resolved output format up front.
_COLOR_FORMATS = ("svg", "tikz", "gltf")

# The format a suffix names, where it is not the suffix itself.
_SUFFIX_FORMAT = {"glb": "gltf"}


def add_args(parser):
    add_io_args(parser, output_format=True)
    parser.add_argument(
        "--ascii",
        "-a",
        action="store_true",
        help="write in ASCII format variant (where applicable, default: binary)",
    )
    parser.add_argument(
        "--appended",
        action="store_true",
        help="write a .vtu's arrays as raw binary in one <AppendedData> section "
        "(no base64)",
    )
    parser.add_argument(
        "--share-faces",
        action="store_true",
        help="store a polyhedron face shared by two cells once (.vtu and .vtkhdf); "
        "smaller, but older VTK readers do not know the layout",
    )
    parser.add_argument("outfile", type=str, help="mesh file to be written to")
    parser.add_argument(
        "--compression",
        choices=["gzip", "meshopt"],
        default=None,
        help=(
            "gzip: every file of an OpenFOAM case (points.gz, faces.gz, ...), as "
            "writeCompression on does; meshopt: the vertex and index data of a "
            "glTF file; refused for any other output format"
        ),
    )
    parser.add_argument(
        "--float-format",
        "-f",
        type=str,
        help="float format used in output ASCII files (default: .16e)",
    )
    parser.add_argument(
        "--sets-to-int-data",
        "-s",
        action="store_true",
        help="if possible, convert sets to integer data (useful if the output type does not support sets)",
    )
    parser.add_argument(
        "--int-data-to-sets",
        "-d",
        action="store_true",
        help="if possible, convert integer data to sets (useful if the output type does not support integer data)",
    )
    parser.add_argument(
        "--points-only",
        action="store_true",
        help=(
            "read geometry only, dropping every data array. Readers with a "
            "native selective path skip the arrays outright rather than "
            "reading and discarding them."
        ),
    )
    parser.add_argument(
        "--arrays",
        type=str,
        default=None,
        help=(
            "comma-separated data-array names to keep; everything else is "
            "skipped. Pass an empty string to keep none. Names absent from the "
            "file are ignored."
        ),
    )
    parser.add_argument("--mesh-name", help="Select one named MED mesh.")
    parser.add_argument(
        "--cloud",
        help="Read an OpenFOAM Lagrangian particle cloud (lagrangian/<name>).",
    )
    parser.add_argument(
        "--time-step",
        type=int,
        default=0,
        metavar="N",
        help=(
            "which step of a multi-step file to read: 0 (default) is the "
            "first, negative counts from the end (-1 = last). Out of range is "
            "an error naming the available count. Honoured by formats "
            "carrying a time series (currently exodus); a negative value "
            "needs the --time-step=-1 form."
        ),
    )
    parser.add_argument(
        "--piece",
        type=int,
        default=None,
        metavar="N",
        help=(
            "keep only this piece of a partitioned file (CGNS bases, VTKHDF partitions or "
            "composite blocks): 0 is the first, negative counts from the end "
            "(-1 = last). By default every piece is merged into one mesh with "
            "one cell region per piece. Out of range is an error naming the "
            "piece count; a format with no pieces refuses rather than merging. "
            "A negative value needs the --piece=-1 form."
        ),
    )
    parser.add_argument(
        "--drop-ghosts",
        action="store_true",
        help=(
            "remove the ghost cells (halo) of a partitioned file: every cell "
            "with a vtkGhostType bit set, and the points only they used, so "
            "a partition written with --ghost-layers reads back as the "
            "original mesh. Honoured by .pvtu, .pvtp and .pvd; every other "
            "reader ignores it. By default ghost cells are kept."
        ),
    )
    parser.add_argument(
        "--heal",
        action="store_true",
        help=(
            "STEP and IGES: heal the shape before it is read (ShapeFix_Shape, "
            "then sewing at --sew-tolerance)"
        ),
    )
    parser.add_argument(
        "--sew-tolerance",
        type=float,
        default=0.0,
        metavar="T",
        help=(
            "STEP and IGES: the sewing tolerance, as a length; 0 (default) is "
            "1e-5 of the bounding-box diagonal when healing, and a positive "
            "value sews even without --heal"
        ),
    )
    parser.add_argument(
        "--cad-geometry",
        choices=["auto", "brep", "tessellated"],
        default="auto",
        help=(
            "STEP: read the B-rep, which needs OpenCASCADE, or the triangles an "
            "AP242 file stores; auto (default) takes the B-rep when the file "
            "holds one and OpenCASCADE is there"
        ),
    )
    seq = parser.add_argument_group(
        "transient sequences (multi-file datasets)",
        "Treat a set of files, or the steps inside one file, as one ordered "
        "dataset. See doc/sequences.md.",
    )
    seq.add_argument(
        "--input",
        action="append",
        default=None,
        metavar="FILE",
        help=(
            "an EXTRA input file, appended after the positional infile; repeat "
            "for each. Use this when your shell has already expanded a glob: "
            "`convert a.vtu --input b.vtu --input c.vtu out.xdmf`. Quoting the "
            "pattern instead (`convert 'out_*.vtu' out.xdmf`) lets the CLI "
            "expand it itself and is usually what you want."
        ),
    )
    seq.add_argument(
        "--times",
        type=str,
        default=None,
        metavar="T1,T2,...",
        help="comma-separated time value per step; the count must match.",
    )
    seq.add_argument(
        "--time-from",
        type=str,
        choices=("auto", "file", "filename", "index"),
        default="auto",
        help=(
            "where each step's time comes from: auto (the documented "
            "precedence), file, filename (its last digit run) or index."
        ),
    )
    seq.add_argument(
        "--sequence",
        action="store_true",
        help="force sequence handling even when nothing in the paths suggests it.",
    )
    seq.add_argument(
        "--no-sequence",
        action="store_true",
        help=(
            "force single-file handling -- the escape hatch for a filename that "
            "genuinely contains '*' or '{step}', which is legal on POSIX."
        ),
    )
    color = parser.add_argument_group(
        "data-driven colouring (svg/tikz/gltf output only)",
        "Colour the drawn faces by a data array instead of a flat fill. For glTF "
        "the array is baked into COLOR_0 and the material becomes unlit.",
    )
    color.add_argument(
        "--color-by",
        type=str,
        default=None,
        metavar="NAME",
        help=(
            "point_data or cell_data array to colour by. Point data uses the "
            "mean of a face's corner values (per vertex in glTF); cell data its "
            "owning cell's value."
        ),
    )
    color.add_argument(
        "--component",
        type=int,
        default=None,
        metavar="I",
        help="component of a multi-component array (default: its magnitude)",
    )
    color.add_argument(
        "--cmap",
        type=str,
        default="viridis",
        choices=CMAP_NAMES,
        help="colormap to map the value through (default: viridis)",
    )
    color.add_argument(
        "--vmin",
        type=float,
        default=None,
        metavar="V",
        help="low end of the colour range (default: the drawn faces' minimum)",
    )
    color.add_argument(
        "--vmax",
        type=float,
        default=None,
        metavar="V",
        help="high end of the colour range (default: the drawn faces' maximum)",
    )
    color.add_argument(
        "--nan-color",
        type=str,
        default=None,
        metavar="C",
        help="colour for faces whose value is NaN or infinite",
    )
    color.add_argument(
        "--colorbar",
        action="store_true",
        help="append a gradient bar with min/max labels (svg/tikz only)",
    )
    gltf = parser.add_argument_group("glTF output options (.glb/.gltf only)")
    gltf.add_argument(
        "--split-angle",
        type=float,
        default=None,
        metavar="DEG",
        help=(
            "duplicate vertices where the surface creases by more than DEG "
            "degrees, 0-180 (default: 30)"
        ),
    )
    gltf.add_argument(
        "--up-axis",
        type=str,
        choices=["auto", "x", "y", "z"],
        default=None,
        help="the source axis that points up (default: auto -- y for a flat mesh, else z)",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="print a JSON summary of what was written",
    )


def _output_format(args):
    fmt = args.output_format or pathlib.Path(args.outfile).suffix.lstrip(".").lower()
    return _SUFFIX_FORMAT.get(fmt, fmt)


def _color_kwargs(args):
    """Validate the colouring flags and turn them into writer kwargs.

    Returns an empty dict when no colouring was requested. The modifier flags
    are meaningless without ``--color-by``, and the whole group is meaningless
    for any writer but SVG/TikZ/glTF, so both are errors rather than silent
    no-ops. The glTF-only flags are likewise refused for any other format.
    """
    fmt = _output_format(args)
    gltf_flags = {
        "--split-angle": args.split_angle is not None,
        "--up-axis": args.up_axis is not None,
    }
    gltf_kwargs = {}
    used_gltf = [flag for flag, given in gltf_flags.items() if given]
    if used_gltf and fmt != "gltf":
        raise ValueError(
            f"{', '.join(used_gltf)} only apply(ies) to glTF output, not '{fmt}'"
        )
    if args.split_angle is not None:
        gltf_kwargs["split_angle"] = args.split_angle
    if args.up_axis is not None:
        gltf_kwargs["up_axis"] = args.up_axis

    modifiers = {
        "--component": args.component is not None,
        "--cmap": args.cmap != "viridis",
        "--vmin": args.vmin is not None,
        "--vmax": args.vmax is not None,
        "--nan-color": args.nan_color is not None,
        "--colorbar": args.colorbar,
    }
    if args.color_by is None:
        used = [flag for flag, given in modifiers.items() if given]
        if used:
            raise ValueError(f"{', '.join(used)} require(s) --color-by")
        return gltf_kwargs

    if fmt not in _COLOR_FORMATS:
        raise ValueError(
            f"--color-by is only supported for {'/'.join(_COLOR_FORMATS)} output, "
            f"not '{fmt}'"
        )
    if args.ascii or args.appended:
        flag = "--ascii" if args.ascii else "--appended"
        raise ValueError(f"{flag} has no meaning for {fmt} output")
    if args.colorbar and fmt == "gltf":
        raise ValueError("--colorbar has no meaning for gltf output (svg/tikz only)")

    kwargs = {
        "color_by": args.color_by,
        "component": args.component,
        "cmap": args.cmap,
        "vmin": args.vmin,
        "vmax": args.vmax,
    }
    if fmt != "gltf":
        kwargs["colorbar"] = args.colorbar
    # Leave nan_color unset so each writer keeps its own format-native default.
    if args.nan_color is not None:
        kwargs["nan_color"] = args.nan_color
    kwargs.update(gltf_kwargs)
    return kwargs


def _encoding_kwargs(args, outfile=None):
    """``--ascii``/``--appended`` -> writer kwargs. ``--appended`` is VTU's raw
    ``<AppendedData>`` encoding, as the MCP ``mode="raw_appended"`` spells it;
    ``outfile`` (a single file, not a sequence pattern) lets it be checked
    before the read."""
    if args.ascii and args.appended:
        raise ValueError("--ascii and --appended are mutually exclusive")
    compression = getattr(args, "compression", None)
    if compression is not None:
        fmt = args.output_format or (
            (_filetypes_from_path(pathlib.Path(outfile)) or [None])[0]
            if outfile is not None
            else None
        )
        if compression == "meshopt":
            if _SUFFIX_FORMAT.get(fmt, fmt) != "gltf":
                raise ValueError(
                    f"--compression: format '{fmt}' has no meshopt variant "
                    "(only gltf does)"
                )
            if args.ascii or args.appended:
                raise ValueError(
                    "--compression and --ascii/--appended are mutually exclusive"
                )
            return {"compression": compression}
        if fmt != "openfoam":
            raise ValueError(
                f"--compression: format '{fmt}' has no gzipped variant here "
                "(only openfoam does)"
            )
        if args.appended:
            raise ValueError("--compression and --appended are mutually exclusive")
        out = {"compression": compression}
        if args.ascii:
            out["binary"] = False
        return out
    if args.ascii:
        return {"binary": False}
    if not args.appended:
        return {}
    if outfile is not None:
        fmt = (
            args.output_format
            or (_filetypes_from_path(pathlib.Path(outfile)) or [None])[0]
        )
        if fmt != "vtu":
            raise ValueError(
                f"--appended: format '{fmt}' has no raw appended encoding "
                "(only vtu does)"
            )
    return {"binary": True, "appended": True}


def _check_share_faces(args):
    """Refuse ``--share-faces`` where it means nothing, before the read."""
    if args.compression is not None:
        raise ValueError("--share-faces and --compression are mutually exclusive")
    fmt = (
        args.output_format
        or (_filetypes_from_path(pathlib.Path(args.outfile)) or [None])[0]
    )
    if fmt not in ("vtu", "vtkhdf"):
        raise ValueError(
            f"--share-faces: format '{fmt}' cannot share polyhedron faces "
            "(vtu and vtkhdf can)"
        )


def _wants_sequence(args):
    """Whether this invocation describes a transient sequence.

    Inferred from the paths -- extra ``--input``s, a glob in the input, or a
    ``{step}``/``{index}`` token in the output -- with ``--sequence`` and
    ``--no-sequence`` as explicit overrides. ``--no-sequence`` exists because a
    filename may legitimately contain ``*`` on POSIX.
    """
    from .._sequence import pattern_has_token

    if args.no_sequence and args.sequence:
        raise ValueError("--sequence and --no-sequence are mutually exclusive")
    if args.no_sequence:
        return False
    if args.sequence:
        return True
    if args.input:
        return True
    if "*" in args.infile or "?" in args.infile:
        return True
    if pattern_has_token(args.outfile):
        return True
    # A multi-step input aimed at a single-step output must not quietly become
    # step 0 -- route it here so the sequence driver refuses by name, pointing
    # at '{step}' and at --time-step. An explicit --time-step IS a deliberate
    # single-step selection, so it opts out. The check is skipped entirely for
    # the formats that cannot carry time (see _sequence._TIME_CAPABLE_READERS),
    # which is what keeps it free for almost every convert.
    from .._sequence import num_steps

    if (
        not args.time_step
        and not getattr(args, "mesh_name", None)
        and not getattr(args, "cloud", None)
    ):
        return num_steps(args.infile, args.input_format) > 1
    return False


def _convert_sequence(args, arrays, write_kwargs):
    """The transient half of `convert`: fan-in, fan-out or N->N."""
    from .._sequence import (
        pattern_has_token,
        read_sequence,
        sequence_entries,
        write_sequence,
    )

    # A pre-expanded argv (`--input a --input b`) and a quoted pattern
    # ('out_*.vtu') must reach exactly the same code, so both become the same
    # `source` here.
    source = [args.infile, *args.input] if args.input else args.infile
    times = None
    if args.times is not None:
        times = [float(t) for t in args.times.split(",") if t]

    entries = sequence_entries(
        source,
        file_format=args.input_format,
        times=times,
        time_from=args.time_from,
    )
    steps = read_sequence(
        source,
        file_format=args.input_format,
        times=times,
        time_from=args.time_from,
        points_only=args.points_only,
        arrays=arrays,
        ghosts="drop" if args.drop_ghosts else "keep",
    )
    written = write_sequence(
        args.outfile, steps, file_format=args.output_format, **write_kwargs
    )
    what = "fan-out" if pattern_has_token(args.outfile) else "fan-in"
    if not pattern_has_token(args.outfile) and len(written) == len(entries):
        what = "sequence"
    if getattr(args, "json", False):
        emit_json(
            {
                "mode": what,
                "num_steps": len(entries),
                "num_files": len(written),
            }
        )
    else:
        print(f"{what}: {len(entries)} step(s) -> {len(written)} file(s)")
    return 0


def _float_kwargs(args):
    """``--float-format`` as a writer's keyword, or a note where it has none."""
    if args.float_format is None:
        return {}
    try:
        fmt = args.output_format or _filetypes_from_path(pathlib.Path(args.outfile))[0]
    except ReadError:
        return {}  # the write reports the extension
    writer = _get_writer(fmt)
    if writer is not None:
        names = inspect.signature(writer).parameters
        if "float_fmt" not in names and not any(
            p.kind is inspect.Parameter.VAR_KEYWORD for p in names.values()
        ):
            warn(f"--float-format does not apply to '{fmt}' and is ignored.")
            return {}
    return {"float_fmt": args.float_format}


def convert(args):
    if args.points_only and args.arrays is not None:
        raise ValueError("--points-only and --arrays are mutually exclusive")

    # Validate before reading: a bad flag combination should fail immediately,
    # not after loading a large mesh.
    color_kwargs = _color_kwargs(args)

    arrays = None
    if args.arrays is not None:
        arrays = [name for name in args.arrays.split(",") if name]

    if _wants_sequence(args):
        if getattr(args, "mesh_name", None) is not None:
            raise ValueError("--mesh-name cannot be combined with sequences")
        if args.sets_to_int_data or args.int_data_to_sets:
            raise ValueError(
                "-s/-d are not available for a sequence; convert one step at a "
                "time, or use the `pipeline` verb's Operations chain"
            )
        if args.compression is not None:
            raise ValueError("--compression is not available for a sequence")
        if args.share_faces:
            raise ValueError("--share-faces is not available for a sequence")
        write_kwargs = dict(color_kwargs)
        if args.float_format is not None:
            write_kwargs["float_fmt"] = args.float_format
        write_kwargs.update(_encoding_kwargs(args))
        return _convert_sequence(args, arrays, write_kwargs)

    if args.share_faces:
        _check_share_faces(args)
    float_kwargs = _float_kwargs(args)

    # read mesh data
    if getattr(args, "cloud", None) is not None:
        from .. import openfoam

        if args.input_format not in (None, "openfoam"):
            raise ValueError("--cloud is only supported for OpenFOAM inputs")
        mesh = openfoam.read(
            args.infile,
            points_only=args.points_only,
            arrays=arrays,
            time_step=args.time_step,
            cloud=args.cloud,
        )
    elif getattr(args, "mesh_name", None) is not None:
        from .. import med

        if args.input_format not in (None, "med"):
            raise ValueError("--mesh-name is only supported for MED inputs")
        if args.points_only or arrays is not None or args.piece is not None:
            raise ValueError(
                "--mesh-name cannot be combined with selective arrays or pieces"
            )
        mesh = med.read(args.infile, time_step=args.time_step, mesh_name=args.mesh_name)
    elif (
        getattr(args, "heal", False)
        or getattr(args, "sew_tolerance", 0.0) > 0.0
        or getattr(args, "cad_geometry", "auto") != "auto"
    ):
        from ..step import _read_healed

        mesh = _read_healed(
            args.infile,
            args.input_format,
            args.heal,
            args.sew_tolerance,
            args.cad_geometry,
        )
    else:
        mesh = read(
            args.infile,
            file_format=args.input_format,
            points_only=args.points_only,
            arrays=arrays,
            time_step=args.time_step,
            piece=args.piece,
            ghosts="drop" if args.drop_ghosts else "keep",
        )

    # Some converters (like VTK) require `points` to be contiguous.
    mesh.points = np.ascontiguousarray(mesh.points)

    if (args.points_only or arrays is not None) and (
        args.sets_to_int_data or args.int_data_to_sets
    ):
        raise ValueError(
            "--points-only/--arrays cannot be combined with -s/-d: the set "
            "conversions operate on the very data arrays that were skipped"
        )

    if args.sets_to_int_data:
        mesh.point_sets_to_data()
        mesh.cell_sets_to_data()

    if args.int_data_to_sets:
        # Snapshot the keys: *_data_to_sets(key) deletes that key from the dict,
        # so iterating the live view raises "dictionary changed size".
        for key in list(mesh.point_data):
            mesh.point_data_to_sets(key)
        for key in list(mesh.cell_data):
            mesh.cell_data_to_sets(key)

    # write it out
    kwargs = {"file_format": args.output_format, **float_kwargs}
    kwargs.update(_encoding_kwargs(args, args.outfile))
    if args.share_faces:
        kwargs["share_faces"] = True
    kwargs.update(color_kwargs)

    write(args.outfile, mesh, **kwargs)
    if args.json:
        emit_json(
            {
                "input": args.infile,
                "output": args.outfile,
                "num_points": len(mesh.points),
                "num_cells": sum(len(cb.data) for cb in mesh.cells),
                "cell_blocks": [
                    {"type": cb.type, "num_cells": len(cb.data)} for cb in mesh.cells
                ],
                "point_data_names": sorted(mesh.point_data),
                "cell_data_names": sorted(mesh.cell_data),
                "field_data_names": sorted(mesh.field_data),
                "num_regions": len(getattr(mesh, "regions", None) or []),
            }
        )
