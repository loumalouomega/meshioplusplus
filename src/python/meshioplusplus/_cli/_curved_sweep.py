"""The verbs of curved, swept and hex-dominant meshes:
``check-curved-jacobian``, ``untangle-curved``, ``sweep-path``, ``loft``,
``sweep-hex``, ``clean-quads`` and ``pillow-hex`` (``doc/untangle_curved.md``,
``doc/sweep_path.md``, ``doc/sweep_hex.md``, ``doc/clean_quads.md`` and
``doc/pillow_hex.md``)."""

from .._helpers import read, write
from ._common import add_io_args
from ._json import emit_json
from ._sweep_common import add_report_args, vec3


def _finish(args, out, report, summary):
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json(report)
        return
    if args.quiet:
        return
    print(summary.format(**report))
    for w in report["warnings"]:
        print(f"warning: {w}")


def add_check_curved_jacobian_args(parser):
    add_io_args(parser, "mesh to be written to")
    parser.add_argument(
        "--no-attach",
        dest="attach",
        action="store_false",
        help="do not attach the four curved:* cell data",
    )
    parser.add_argument(
        "--tighten",
        dest="tighten",
        action="store_true",
        help="close the gap between the two bounds of valid cells to a hundredth, instead of stopping at the proof",
    )
    parser.add_argument(
        "--max-parts",
        type=int,
        default=4096,
        help="parts a cell may be split into before it is left undecided (default 4096)",
    )
    add_report_args(parser)


def check_curved_jacobian_cmd(args):
    from .. import check_curved_jacobian

    mesh = read(args.infile, file_format=args.input_format)
    out, report = check_curved_jacobian(
        mesh,
        attach=args.attach,
        tighten=args.tighten,
        max_parts=args.max_parts,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        "{num_valid} of {num_checked} cells valid everywhere, {num_invalid} folded, {num_undecided} undecided; least scaled Jacobian {min_scaled:.4g}",
    )


def add_untangle_curved_args(parser):
    add_io_args(parser, "mesh to be written to")
    parser.add_argument(
        "--no-fix-boundary",
        dest="fix_boundary",
        action="store_false",
        help="do not keep the points on the mesh's boundary",
    )
    parser.add_argument(
        "--frozen",
        default=None,
        metavar="NAME",
        help="one-component point data; the points where it is not zero stay",
    )
    parser.add_argument(
        "--no-move-corners",
        dest="move_corners",
        action="store_false",
        help="do not move inner corners too, once the other nodes have settled",
    )
    parser.add_argument(
        "--target",
        type=float,
        default=0.1,
        help="the least Bernstein coefficient to reach, as a part of the straight cell's determinant; in [0, 1) (default 0.1)",
    )
    parser.add_argument(
        "--max-iterations",
        type=int,
        default=100,
        help="sweeps at most for each of the two rounds (default 100)",
    )
    parser.add_argument(
        "--rings",
        type=int,
        default=1,
        help="rings of cells around one short of the target whose nodes move (default 1)",
    )
    add_report_args(parser)


def untangle_curved_cmd(args):
    from .. import untangle_curved

    mesh = read(args.infile, file_format=args.input_format)
    frozen = None
    if args.frozen is not None:
        if args.frozen not in mesh.point_data:
            raise ValueError(f"untangle-curved: no point data {args.frozen!r}")
        frozen = mesh.point_data[args.frozen] != 0
    out, report = untangle_curved(
        mesh,
        fix_boundary=args.fix_boundary,
        frozen=frozen,
        move_corners=args.move_corners,
        target=args.target,
        max_iterations=args.max_iterations,
        rings=args.rings,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        "{num_invalid_before} cells not proved valid before, {num_invalid_after} after; {num_moved} points moved in {iterations} sweeps",
    )


def add_sweep_path_args(parser):
    add_io_args(parser, "mesh to be written to")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--rail", help="a mesh file with one chain of line cells")
    group.add_argument("--points", help="the rail's points 'x,y,z;x,y,z;...'")
    parser.add_argument(
        "--smooth-rail",
        dest="smooth_rail",
        action="store_true",
        help="run the cubic spline through the rail's points instead of the polyline",
    )
    parser.add_argument(
        "--subdivisions",
        type=int,
        default=0,
        help="levels added inside every rail segment (default 0)",
    )
    parser.add_argument(
        "--scale-start",
        type=float,
        default=1.0,
        help="the profile's scale at the rail's start (default 1.0)",
    )
    parser.add_argument(
        "--scale-end",
        type=float,
        default=1.0,
        help="the profile's scale at the rail's end (default 1.0)",
    )
    parser.add_argument(
        "--twist",
        type=float,
        default=0.0,
        help="the profile's turn about the rail from start to end, in degrees (default 0.0)",
    )
    parser.add_argument(
        "--closed",
        dest="closed",
        action="store_true",
        help="join the rail's end to its start",
    )
    parser.add_argument(
        "--no-cap-ends",
        dest="cap_ends",
        action="store_false",
        help="do not close the ends of a swept closed loop of lines with triangles",
    )
    parser.add_argument(
        "--up",
        default="0,0,0",
        help="the direction the profile's x axis starts out nearest to; zero picks an axis, as x,y,z",
    )
    parser.add_argument(
        "--in-place",
        dest="in_place",
        action="store_true",
        help="the profile already stands at the rail's first point",
    )
    parser.add_argument(
        "--allow-folded",
        dest="allow_folded",
        action="store_true",
        help="return folded cells, counted, instead of refusing them",
    )
    parser.add_argument(
        "--record-layers",
        dest="record_layers",
        action="store_true",
        help="attach sweep_path:layer cell data",
    )
    parser.add_argument(
        "--max-cells",
        type=int,
        default=20000000,
        help="refuse more profile cells times layers; 0 or less has no limit (default 20000000)",
    )
    add_report_args(parser)


def sweep_path_cmd(args):
    from .. import sweep_path

    mesh = read(args.infile, file_format=args.input_format)
    if args.rail is not None:
        rail = read(args.rail)
    else:
        rail = [vec3(p, "sweep-path", "points") for p in args.points.split(";")]
    out, report = sweep_path(
        mesh,
        rail,
        smooth_rail=args.smooth_rail,
        subdivisions=args.subdivisions,
        scale_start=args.scale_start,
        scale_end=args.scale_end,
        twist=args.twist,
        closed=args.closed,
        cap_ends=args.cap_ends,
        up=vec3(args.up, "sweep-path", "up"),
        in_place=args.in_place,
        allow_folded=args.allow_folded,
        record_layers=args.record_layers,
        max_cells=args.max_cells,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        "{num_cells} cells in {num_layers} layers along {length:.6g}; least scaled Jacobian {min_scaled_jacobian:.3f}",
    )


def add_loft_args(parser):
    parser.add_argument("infiles", nargs="+", help="the sections, in order")
    parser.add_argument("outfile", help="the mesh to write")
    parser.add_argument("--input-format", "-i", default=None, help="of the sections")
    parser.add_argument("--output-format", "-o", default=None, help="of the output")
    parser.add_argument(
        "--subdivisions-per-span",
        type=int,
        default=4,
        help="layers between two consecutive sections (default 4)",
    )
    parser.add_argument(
        "--interpolation",
        type=str,
        default="catmull-rom",
        choices=["linear", "catmull-rom", "bspline"],
        help='the curve through each node\'s places: "linear", "catmull-rom" or "bspline" (default catmull-rom)',
    )
    parser.add_argument(
        "--closed",
        dest="closed",
        action="store_true",
        help="join the last section to the first",
    )
    parser.add_argument(
        "--no-cap-ends",
        dest="cap_ends",
        action="store_false",
        help="do not close the ends of a swept closed loop of lines with triangles",
    )
    parser.add_argument(
        "--allow-folded",
        dest="allow_folded",
        action="store_true",
        help="return folded cells, counted, instead of refusing them",
    )
    parser.add_argument(
        "--record-layers",
        dest="record_layers",
        action="store_true",
        help="attach loft:layer cell data",
    )
    parser.add_argument(
        "--max-cells",
        type=int,
        default=20000000,
        help="refuse more section cells times layers; 0 or less has no limit (default 20000000)",
    )
    add_report_args(parser)


def loft_cmd(args):
    from .. import loft

    sections = [read(f, file_format=args.input_format) for f in args.infiles]
    out, report = loft(
        sections,
        subdivisions_per_span=args.subdivisions_per_span,
        interpolation=args.interpolation,
        closed=args.closed,
        cap_ends=args.cap_ends,
        allow_folded=args.allow_folded,
        record_layers=args.record_layers,
        max_cells=args.max_cells,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        "{num_cells} cells in {num_layers} layers; least scaled Jacobian {min_scaled_jacobian:.3f}",
    )


def add_sweep_hex_args(parser):
    add_io_args(parser, "mesh to be written to")
    parser.add_argument(
        "--source",
        type=str,
        default="source",
        help="the cell region of the source cap (default source)",
    )
    parser.add_argument(
        "--target",
        type=str,
        default="target",
        help="the cell region of the target cap; empty when the target is open (default target)",
    )
    parser.add_argument(
        "--wall",
        type=str,
        default="",
        help="the cell region of the wall; empty takes every other surface cell",
    )
    parser.add_argument(
        "--copy-target",
        dest="copy_target",
        action="store_true",
        help="put the source's cells on the target even where its own match",
    )
    parser.add_argument(
        "--no-untangle",
        dest="untangle",
        action="store_false",
        help="do not move the inner points when a cell comes out with a corner that is not positive",
    )
    parser.add_argument(
        "--record-layers",
        dest="record_layers",
        action="store_true",
        help="attach sweep_hex:layer cell data",
    )
    parser.add_argument(
        "--max-cells",
        type=int,
        default=20000000,
        help="refuse more cells than this; 0 or less has no limit (default 20000000)",
    )
    add_report_args(parser)


def sweep_hex_cmd(args):
    from .. import sweep_hex

    mesh = read(args.infile, file_format=args.input_format)
    out, report = sweep_hex(
        mesh,
        source=args.source,
        target=args.target,
        wall=args.wall,
        copy_target=args.copy_target,
        untangle=args.untangle,
        record_layers=args.record_layers,
        max_cells=args.max_cells,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        "{num_hexahedra} hexahedra and {num_wedges} wedges in {num_layers} layers; least scaled Jacobian {min_scaled_jacobian:.3f}",
    )


def add_clean_quads_args(parser):
    add_io_args(parser, "mesh to be written to")
    parser.add_argument(
        "--no-doublets",
        dest="doublets",
        action="store_false",
        help="do not merge pairs of quads that share two edges",
    )
    parser.add_argument(
        "--no-flat-corners",
        dest="flat_corners",
        action="store_false",
        help="do not fold away quads with a flat boundary corner",
    )
    parser.add_argument(
        "--no-valence",
        dest="valence",
        action="store_false",
        help="do not collapse, open and swap to lower the valence defect",
    )
    parser.add_argument(
        "--feature-angle",
        type=float,
        default=30.0,
        help="the dihedral angle, in degrees, above which an edge is a crease (default 30.0)",
    )
    parser.add_argument(
        "--flat-corner-angle",
        type=float,
        default=165.0,
        help="a boundary corner of at least this many degrees is flat (default 165.0)",
    )
    parser.add_argument(
        "--min-quality",
        type=float,
        default=0.2,
        help="the least corner scaled Jacobian a move may leave, or the worst there before; in [0, 1) (default 0.2)",
    )
    parser.add_argument(
        "--max-iterations", type=int, default=20, help="passes at most (default 20)"
    )
    add_report_args(parser)


def clean_quads_cmd(args):
    from .. import clean_quads

    mesh = read(args.infile, file_format=args.input_format)
    out, report = clean_quads(
        mesh,
        doublets=args.doublets,
        flat_corners=args.flat_corners,
        valence=args.valence,
        feature_angle=args.feature_angle,
        flat_corner_angle=args.flat_corner_angle,
        min_quality=args.min_quality,
        max_iterations=args.max_iterations,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        "{num_irregular_before} irregular points before, {num_irregular_after} after; {num_doublets} doublets merged, {num_doublets_left} left",
    )


def add_pillow_hex_args(parser):
    add_io_args(parser, "mesh to be written to")
    parser.add_argument(
        "--region",
        type=str,
        default="",
        help="a cell or side region to pillow; empty for the whole skin",
    )
    parser.add_argument(
        "--thickness",
        type=float,
        default=0.3,
        help="the sheet's thickness over the shortest edge at a point; in (0, 0.5) (default 0.3)",
    )
    parser.add_argument(
        "--iterations",
        type=int,
        default=3,
        help="rounds of optimisation; 0 leaves the points where they were put (default 3)",
    )
    parser.add_argument(
        "--rings",
        type=int,
        default=4,
        help="edges from the sheet the optimisation reaches (default 4)",
    )
    parser.add_argument(
        "--no-hold-interfaces",
        dest="hold_interfaces",
        action="store_false",
        help="do not keep the points between cells of different cell regions or blocks",
    )
    parser.add_argument(
        "--record-layer",
        dest="record_layer",
        action="store_true",
        help="attach pillow:layer cell data",
    )
    add_report_args(parser)


def pillow_hex_cmd(args):
    from .. import pillow_hex

    mesh = read(args.infile, file_format=args.input_format)
    out, report = pillow_hex(
        mesh,
        region=args.region,
        thickness=args.thickness,
        iterations=args.iterations,
        rings=args.rings,
        hold_interfaces=args.hold_interfaces,
        record_layer=args.record_layer,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        "{num_pillows} hexahedra inserted; least scaled Jacobian {min_scaled_jacobian_before:.3f} before, {min_scaled_jacobian_after:.3f} after",
    )
