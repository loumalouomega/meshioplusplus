"""The ``adapt-surface`` verb: size-field surface remeshing
(``doc/adapt_surface.md``)."""

from .._adapt_surface import adapt_surface
from .._helpers import read, write
from ._common import split_csv
from ._hull import _io_args
from ._json import emit_json


def add_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--hmin", type=float, default=0.0, help="smallest edge (<= 0: automatic)"
    )
    parser.add_argument(
        "--hmax", type=float, default=0.0, help="largest edge (<= 0: automatic)"
    )
    parser.add_argument(
        "--hgrad", type=float, default=1.3, help="gradation (default: 1.3)"
    )
    parser.add_argument(
        "--hausd",
        type=float,
        default=0.0,
        help="how far the surface may lie from the input (<= 0: 1e-3 of the diagonal)",
    )
    parser.add_argument(
        "--hausd-relative",
        action="store_true",
        help="read --hausd as a fraction of the bounding-box diagonal",
    )
    parser.add_argument("--size-array", type=str, default=None)
    parser.add_argument(
        "--sizing",
        choices=("geometry", "input"),
        default="geometry",
        help="geometry: size by curvature; input: keep the input's resolution",
    )
    parser.add_argument(
        "--min-angle",
        type=float,
        default=30.0,
        help="work on triangles below this angle, degrees (default: 30)",
    )
    parser.add_argument("--feature-angle", type=float, default=30.0)
    parser.add_argument("--corner-angle", type=float, default=30.0)
    parser.add_argument("--max-normal-deviation", type=float, default=30.0)
    parser.add_argument(
        "--preserve-boundary",
        action="store_true",
        help="leave the open border's edges bit for bit",
    )
    parser.add_argument("--no-preserve-features", action="store_true")
    parser.add_argument("--max-iterations", type=int, default=10)
    parser.add_argument(
        "--material-arrays",
        type=str,
        default="",
        help="comma-separated cell_data names whose interfaces are kept",
    )
    parser.add_argument(
        "--avoid-intersections",
        action="store_true",
        help="refuse edits whose triangles would meet others",
    )
    for name in ("collapse", "split", "swap", "smooth"):
        parser.add_argument(f"--no-{name}", action="store_true")


def adapt_surface_cmd(args):
    mesh = read(args.infile, file_format=args.input_format)
    out, report = adapt_surface(
        mesh,
        hmin=args.hmin,
        hmax=args.hmax,
        hgrad=args.hgrad,
        hausd=args.hausd,
        hausd_relative=args.hausd_relative,
        size_array=args.size_array,
        sizing=args.sizing,
        min_angle=args.min_angle,
        feature_angle=args.feature_angle,
        corner_angle=args.corner_angle,
        max_normal_deviation=args.max_normal_deviation,
        preserve_boundary=args.preserve_boundary,
        preserve_features=not args.no_preserve_features,
        max_iterations=args.max_iterations,
        material_arrays=split_csv(args.material_arrays) or None,
        collapse=not args.no_collapse,
        split=not args.no_split,
        swap=not args.no_swap,
        smooth=not args.no_smooth,
        return_report=True,
        avoid_intersections=args.avoid_intersections,
    )
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        # Timings differ from run to run; the JSON holds what is reproducible.
        emit_json(
            {
                "output": args.outfile,
                **{k: v for k, v in report.items() if k != "timings"},
            }
        )
        return
    print(
        f"triangles {report['num_triangles_before']} -> "
        f"{report['num_triangles_after']}, points {report['num_points_before']} -> "
        f"{report['num_points_after']}"
    )
    print(
        f"collapsed {report['num_collapsed']}, split {report['num_split']}, "
        f"swapped {report['num_swapped']}, smoothed {report['num_smoothed']} "
        f"in {report['iterations']} iteration(s)"
    )
    print(
        f"least angle {report['min_angle_before']:.2f} -> "
        f"{report['min_angle_after']:.2f} degrees; surface within "
        f"{report['max_deviation']:.4g} (hausd {report['hausd']:.4g})"
    )
    for w in report["warnings"]:
        print(f"warning: {w}")
