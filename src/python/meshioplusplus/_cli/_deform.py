"""The ``deform-arap`` and ``deform-cage`` verbs (``doc/deform_arap.md``,
``doc/deform_cage.md``)."""

from .._deform_arap import deform_arap
from .._deform_cage import COORDINATES, deform_cage
from .._helpers import _reader_names, _writer_names, read, write
from ._common import split_csv
from ._hull import _io_args
from ._json import emit_json


def add_arap_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--handle-array",
        type=str,
        default="",
        help="point data of displacements; a point whose row holds a NaN is free",
    )
    parser.add_argument(
        "--handles",
        type=str,
        default="",
        metavar="ID,X,Y,Z[;...]",
        help="points to move and where to",
    )
    parser.add_argument(
        "--fixed-region", type=str, default="", help="a region whose points stay"
    )
    parser.add_argument(
        "--fixed-points",
        type=str,
        default="",
        metavar="ID[,ID...]",
        help="points that stay",
    )
    parser.add_argument("--max-iterations", type=int, default=25)
    parser.add_argument(
        "--tolerance",
        type=float,
        default=1e-5,
        help="stop when no point moves by more than this times the diagonal",
    )
    parser.add_argument(
        "--spokes-only",
        action="store_true",
        help="triangles: the 2007 paper's energy instead of spokes and rims",
    )


def _handles(text):
    points, positions = [], []
    for item in text.split(";"):
        if not item.strip():
            continue
        parts = item.split(",")
        try:
            row = [float(x) for x in parts[1:]]
            points.append(int(parts[0]))
        except ValueError:
            row = []
        if len(row) == 2:
            row.append(0.0)
        if len(row) != 3:
            raise SystemExit("deform-arap: --handles expects ID,x,y,z;ID,x,y,z")
        positions.append(row)
    return points, positions


def deform_arap_cmd(args):
    points, positions = _handles(args.handles)
    try:
        fixed = [int(x) for x in split_csv(args.fixed_points)]
    except ValueError:
        raise SystemExit(
            "deform-arap: --fixed-points expects comma-separated integers"
        ) from None
    out, report = deform_arap(
        read(args.infile, file_format=args.input_format),
        points,
        positions or None,
        handle_array=args.handle_array,
        fixed_region=args.fixed_region,
        fixed_points=fixed,
        max_iterations=args.max_iterations,
        tolerance=args.tolerance,
        spokes_and_rims=not args.spokes_only,
        return_report=True,
    )
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"output": args.outfile, **report})
        return
    text = (
        f"deformed: {report['num_handles']} handle(s), {report['num_fixed']} held, "
        f"{report['num_free']} free point(s); largest displacement "
        f"{report['max_displacement']:.6g} in {report['iterations']} step(s)"
    )
    if not report["converged"]:
        text += ", not converged"
    if report["num_inverted"]:
        text += f"; {report['num_inverted']} inverted cell(s)"
    print(text)


def add_cage_args(parser):
    parser.add_argument("infile", type=str, help="mesh to deform")
    parser.add_argument("cage", type=str, help="closed triangle surface about it")
    parser.add_argument("cage_deformed", type=str, help="the cage, moved")
    parser.add_argument("outfile", type=str, help="deformed mesh to be written to")
    parser.add_argument(
        "--input-format", "-i", type=str, choices=_reader_names(), default=None
    )
    parser.add_argument(
        "--output-format", "-o", type=str, choices=_writer_names(), default=None
    )
    parser.add_argument(
        "--coordinates",
        choices=COORDINATES,
        default="mean_value",
        help="mean_value (default) or green (inside the cage only, turns shapes)",
    )
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def deform_cage_cmd(args):
    out, report = deform_cage(
        read(args.infile, file_format=args.input_format),
        read(args.cage),
        read(args.cage_deformed),
        coordinates=args.coordinates,
        return_report=True,
    )
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"output": args.outfile, **report})
        return
    text = (
        f"{report['num_nodes_moved']} point(s) moved, the farthest by "
        f"{report['max_displacement']:.6g}"
    )
    if report["num_outside"]:
        text += f"; {report['num_outside']} outside the cage"
    if report["num_inverted"]:
        text += f"; {report['num_inverted']} inverted cell(s)"
    print(text)
