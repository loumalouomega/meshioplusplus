"""The ``tile`` verb: a surface as an OGC 3D Tiles tileset (``doc/tile.md``)."""

from .._helpers import read
from .._tile import tile
from ._json import emit_json


def add_args(parser):
    parser.add_argument("infile", type=str, help="mesh to tile (a volume's skin)")
    parser.add_argument("outdir", type=str, help="directory to create the tileset in")
    parser.add_argument("--input-format", "-i", type=str, default=None)
    parser.add_argument(
        "--max-triangles",
        type=int,
        default=65536,
        help="no tile holds more triangles, where it can be helped (default: %(default)s)",
    )
    parser.add_argument(
        "--max-depth",
        type=int,
        default=20,
        help="the octree is not split beyond this level (default: %(default)s)",
    )
    parser.add_argument(
        "--feature-angle",
        type=float,
        default=30.0,
        help="degrees above which an edge is a crease (default: %(default)s)",
    )
    parser.add_argument(
        "--scale",
        type=float,
        default=1.0,
        help="source unit to metres (default: %(default)s)",
    )
    parser.add_argument(
        "--up-axis",
        type=str,
        choices=["z", "y", "x"],
        default="z",
        help="the source axis that points up (default: %(default)s)",
    )
    parser.add_argument(
        "--array",
        action="append",
        default=[],
        metavar="NAME",
        help="point or cell data to export (repeatable; default: all)",
    )
    parser.add_argument(
        "--no-fields",
        action="store_true",
        help="leave out the data and the regions",
    )
    parser.add_argument(
        "--no-normals", action="store_true", help="leave out the vertex normals"
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="replace an earlier tileset in the directory",
    )
    parser.add_argument(
        "--compression",
        choices=["none", "meshopt"],
        default="none",
        help="how the vertex and index data is stored (default: %(default)s)",
    )
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def tile_cmd(args):
    r = tile(
        read(args.infile, file_format=args.input_format),
        args.outdir,
        max_triangles=args.max_triangles,
        max_depth=args.max_depth,
        feature_angle=args.feature_angle,
        scale=args.scale,
        up_axis=args.up_axis,
        fields=not args.no_fields,
        normals=not args.no_normals,
        arrays=args.array,
        overwrite=args.overwrite,
        compression=args.compression,
    )
    if args.json:
        emit_json(r)
        return
    print(
        f"{r['num_triangles']} triangle(s) in {r['num_tiles']} tile(s) on "
        f"{r['num_levels']} level(s), {r['num_bytes']} bytes; the root holds "
        f"{r['num_root_triangles']} within {r['root_error']:.6g}"
    )
    for w in r["warnings"]:
        print(f"warning: {w}")
