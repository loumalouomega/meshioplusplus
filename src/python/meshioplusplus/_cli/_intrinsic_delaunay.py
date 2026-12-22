"""The ``intrinsic-delaunay`` verb: the cotangent Laplacian and lumped mass over
a surface's intrinsic Delaunay triangulation, in an ``.npz`` file
(``doc/intrinsic_delaunay.md``)."""

from .._helpers import read
from .._intrinsic_delaunay import intrinsic_delaunay, save_npz
from ._common import add_io_args
from ._json import emit_json


def add_args(parser):
    add_io_args(
        parser,
        "the .npz file written (laplacian_* and mass_* indptr, indices, values and "
        "shape; triangles; edge_lengths)",
        in_help="triangle surface mesh",
        output_format=False,
    )
    parser.add_argument(
        "--max-flips", type=int, default=0, help="the flip cap (0: automatic)"
    )
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def intrinsic_delaunay_cmd(args):
    mesh = read(args.infile, file_format=args.input_format)
    laplacian, mass, report = intrinsic_delaunay(
        mesh, max_flips=args.max_flips, sparse=False, return_report=True
    )
    save_npz(args.outfile, laplacian, mass, report)
    info = {"output": args.outfile, **report}
    if args.json:
        emit_json(info)
        return
    print(
        f"{report['num_flips']} flip(s): {report['num_negative_before']} of "
        f"{report['num_interior_edges']} interior edges had a negative weight, "
        f"{report['num_negative_after']} have one now; wrote {args.outfile}"
    )
