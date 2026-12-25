"""The ``hull``, ``delaunay`` and ``delaunay-3d`` verbs: the convex hull of a
mesh's points, their Delaunay triangulation in the ``x, y`` plane and their
Delaunay tetrahedra (``doc/hull.md``)."""

from .._helpers import read, write
from .._hull import convex_hull, delaunay_2d, delaunay_3d
from ._common import add_io_args
from ._json import emit_json


def _io_args(parser):
    add_io_args(
        parser, "output mesh", in_help="mesh or point-cloud file", output_format=False
    )
    parser.add_argument("--output-format", "-o", type=str, default=None)
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def add_hull_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--dimension",
        choices=("0", "2", "3"),
        default="0",
        help="2 (the x, y footprint), 3, or 0 to decide from the points",
    )


def add_delaunay_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--max-size",
        type=float,
        default=0.0,
        help="refine until no edge is longer than this (0: do not)",
    )
    parser.add_argument(
        "--min-angle",
        type=float,
        default=0.0,
        help="refine until no angle is under this many degrees (0: do not)",
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=0.0,
        help="keep only triangles of circumradius at most this (0: all)",
    )
    parser.add_argument(
        "--constraints",
        action="store_true",
        help="recover the mesh's line cells as edges",
    )
    parser.add_argument(
        "--max-points",
        type=int,
        default=1000000,
        help="the most points the refinement may add",
    )


def add_delaunay_3d_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--alpha",
        type=float,
        default=0.0,
        help="keep only tetrahedra of circumradius at most this (0: all)",
    )


def hull_cmd(args):
    mesh = read(args.infile, file_format=args.input_format)
    out, report = convex_hull(mesh, dimension=int(args.dimension), return_report=True)
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"output": args.outfile, **report})
        return
    kind = "triangles" if report["dimension"] == 3 else "edges"
    print(
        f"{report['dimension']}-D hull: {report['num_vertices']} vertices, "
        f"{report['num_facets']} {kind}"
    )


def delaunay_cmd(args):
    mesh = read(args.infile, file_format=args.input_format)
    out, report = delaunay_2d(
        mesh,
        max_size=args.max_size,
        min_angle=args.min_angle,
        alpha=args.alpha,
        constraints=args.constraints,
        max_points=args.max_points,
        return_report=True,
    )
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"output": args.outfile, **report})
        return
    text = f"Delaunay triangulation: {report['num_triangles']} triangles"
    if report["num_duplicates"]:
        text += f", {report['num_duplicates']} duplicate point(s) left out"
    if report["num_added"]:
        text += f", {report['num_added']} point(s) added"
    print(text)
    for w in report["warnings"]:
        print(f"warning: {w}")


def delaunay_3d_cmd(args):
    mesh = read(args.infile, file_format=args.input_format)
    out, report = delaunay_3d(mesh, alpha=args.alpha, return_report=True)
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"output": args.outfile, **report})
        return
    text = f"Delaunay tetrahedra: {report['num_tetrahedra']}"
    if report["num_duplicates"]:
        text += f", {report['num_duplicates']} duplicate point(s) left out"
    print(f"{text}; volume {report['volume']:.6g}")
    for w in report["warnings"]:
        print(f"warning: {w}")
