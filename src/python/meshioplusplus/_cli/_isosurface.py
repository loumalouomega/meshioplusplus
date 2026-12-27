from .._helpers import read, write
from .._isosurface import isosurface
from ._common import add_io_args
from ._json import emit_json


def add_args(parser):
    add_io_args(parser, "contour mesh to be written to")
    parser.add_argument(
        "--array",
        type=str,
        required=True,
        help="name of the point_data array to contour "
        "(cell_data has no level set -- convert it with 'data to-point' first)",
    )
    parser.add_argument(
        "--values",
        type=str,
        required=True,
        help="isovalues 'v1,v2,...' (negatives need --values=-1,0)",
    )
    parser.add_argument(
        "--component",
        type=int,
        default=None,
        help="component of a multi-component array; the row magnitude by default",
    )
    parser.add_argument(
        "--record-parent-ids",
        action="store_true",
        help="attach the originating input cell id as iso:parent_cell cell_data",
    )
    parser.add_argument(
        "--method",
        type=str,
        default="tetra",
        choices=["tetra", "dual"],
        help="tetra (default) cuts each cell on its own; dual places a vertex per "
        "cell, for better-shaped faces and sharp creases (volume meshes only)",
    )
    parser.add_argument(
        "--gradient",
        type=str,
        default=None,
        help="--method dual only: 3-component point_data array holding the field's "
        "gradient (default: fitted)",
    )
    parser.add_argument("--json", action="store_true", help="emit a summary as JSON")


def isosurface_cmd(args):
    mesh = read(args.infile, file_format=args.input_format)

    values = [float(x) for x in args.values.split(",")]
    if not values:
        raise ValueError("isosurface: --values expects at least one isovalue")

    out, report = isosurface(
        mesh,
        args.array,
        values,
        component=args.component,
        record_parent_ids=args.record_parent_ids,
        method=args.method,
        gradient=args.gradient,
        return_report=True,
    )

    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"cells_out": sum(len(c) for c in out.cells), **report})
    return 0
