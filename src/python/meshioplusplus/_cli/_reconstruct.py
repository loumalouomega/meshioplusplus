"""The ``reconstruct`` verb: a triangle surface through an oriented point cloud
(``doc/reconstruct_surface.md``)."""

from .._helpers import read, write
from .._reconstruct_surface import METHODS, reconstruct_surface
from ._common import split_csv
from ._hull import _io_args
from ._json import emit_json


def add_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--normals", default="normals", help="the normals' point data name"
    )
    parser.add_argument(
        "--k", type=int, default=8, help="tangent planes blended per lattice node"
    )
    parser.add_argument(
        "--cell-size", type=float, default=0.0, help="lattice cell size (0: automatic)"
    )
    parser.add_argument(
        "--resolution",
        type=int,
        default=0,
        help="cells along the longest axis, with --cell-size 0",
    )
    parser.add_argument(
        "--max-distance", type=float, default=0.0, help="trim distance (0: automatic)"
    )
    parser.add_argument(
        "--no-estimate",
        action="store_true",
        help="fail instead of estimating missing normals",
    )
    parser.add_argument(
        "--normals-k", type=int, default=16, help="neighbours per estimated normal"
    )
    parser.add_argument(
        "--max-cells",
        type=int,
        default=20_000_000,
        help="the most cells of the band, or leaves of the octree",
    )
    parser.add_argument(
        "--method",
        choices=METHODS,
        default="tangent_plane",
        help="tangent_plane (default), screened_poisson (closed) or ball_pivoting "
        "(keeps the samples)",
    )
    parser.add_argument(
        "--depth",
        type=int,
        default=8,
        help="screened_poisson: the octree's finest level, 4 to 20 (default 8)",
    )
    parser.add_argument(
        "--point-weight",
        type=float,
        default=4.0,
        help="screened_poisson: the samples' own weight (default 4, 0: unscreened)",
    )
    parser.add_argument(
        "--samples-per-node",
        type=float,
        default=1.5,
        help="screened_poisson: samples a leaf holds before it splits (default 1.5)",
    )
    parser.add_argument(
        "--radii",
        type=str,
        default="",
        metavar="R[,R...]",
        help="ball_pivoting: the balls' radii (default 1.5, 3 and 6 spacings)",
    )


def reconstruct_cmd(args):
    mesh = read(args.infile, file_format=args.input_format)
    out, report = reconstruct_surface(
        mesh,
        normals=args.normals,
        k=args.k,
        cell_size=args.cell_size,
        resolution=args.resolution,
        max_distance=args.max_distance,
        estimate_normals=not args.no_estimate,
        normals_k=args.normals_k,
        max_cells=args.max_cells,
        method=args.method,
        depth=args.depth,
        point_weight=args.point_weight,
        samples_per_node=args.samples_per_node,
        radii=[float(r) for r in split_csv(args.radii)],
        return_report=True,
    )
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"output": args.outfile, **report})
        return
    text = (
        f"{report['num_triangles']} triangles in {report['num_components']} piece(s) "
        f"through {report['num_samples']} samples"
    )
    if report["estimated_normals"]:
        text += " (normals estimated)"
    if report["num_unused"]:
        text += f", {report['num_unused']} of them unused"
    print(text)
