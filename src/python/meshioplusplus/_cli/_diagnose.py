import sys

from .._diagnose import _run
from .._helpers import _reader_names, read


def add_args(parser):
    parser.add_argument("infile", type=str, help="mesh file to be examined")
    parser.add_argument(
        "--input-format",
        "-i",
        type=str,
        choices=_reader_names(),
        help="input file format",
        default=None,
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=1e-9,
        help="the length below which two things coincide, as a fraction of the "
        "bounding-box diagonal (default: 1e-9)",
    )
    parser.add_argument(
        "--absolute",
        action="store_true",
        help="--tolerance is a length, not a fraction of the diagonal",
    )
    parser.add_argument(
        "--no-intersections",
        action="store_true",
        help="skip the self-intersection check, the most expensive one",
    )
    parser.add_argument(
        "--no-quality", action="store_true", help="leave out the quality summary"
    )
    parser.add_argument(
        "--needle-ratio",
        type=float,
        default=0.01,
        help="a triangle whose shortest edge is below this fraction of its longest "
        "is a needle (default: 0.01)",
    )
    parser.add_argument(
        "--cap-angle",
        type=float,
        default=177.0,
        help="a triangle with an angle above this, in degrees, is a cap "
        "(default: 177)",
    )
    parser.add_argument(
        "--max-listed",
        type=int,
        default=100,
        help="list at most this many offenders of a kind (default: 100)",
    )
    parser.add_argument(
        "--fail-on",
        type=str,
        default="",
        metavar="KEY[,KEY...]",
        help="exit 1 only when one of these counts is not zero, e.g. "
        "num_boundary_edges (default: when the verdict is not clean)",
    )
    parser.add_argument("--json", action="store_true", help="emit the result as JSON")


def diagnose_cmd(args):
    # 0 clean, 1 not, 2 could not examine -- the `check` verb's convention.
    try:
        res = _run(
            read(args.infile, file_format=args.input_format),
            tolerance=args.tolerance,
            relative=not args.absolute,
            check_intersections=not args.no_intersections,
            quality=not args.no_quality,
            needle_ratio=args.needle_ratio,
            cap_angle=args.cap_angle,
            max_listed=args.max_listed,
            fail_on=[key.strip() for key in args.fail_on.split(",") if key.strip()],
        )
    except Exception as exc:  # noqa: BLE001 -- reported, exit status 2
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        # The core's own text, so both command lines print the same bytes.
        print(res["json"])
    else:
        print(res["summary"], end="")
    return 1 if res["failed"] else 0
