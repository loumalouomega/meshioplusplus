"""The repair verbs: ``split-non-manifold``, ``fill-holes``, ``fix-cell-
orientation``, ``stitch``, ``remove-degenerate-faces``, ``resolve-self-
intersections``, ``wrap``, ``repair-ladder``. Each has its page in ``doc/``.

They exit with 0 when nothing of what they mend is left, 1 when some is (the
output is written all the same) and 2 when they could not run.
"""

import sys

from .._helpers import read, write
from .._repair_step import run_step
from ._common import add_io_args, split_csv


def _add_report_args(parser):
    parser.add_argument("--json", action="store_true", help="print the report as JSON")
    parser.add_argument("--quiet", "-q", action="store_true", help="print no summary")


def _run(args, name, options):
    try:
        res = run_step(
            name, read(args.infile, file_format=args.input_format), **options
        )
        write(args.outfile, res["mesh"], file_format=args.output_format)
    except Exception as exc:  # noqa: BLE001 -- reported, exit status 2
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        # The core's own text, so both command lines print the same bytes.
        print(res["json"])
    elif not args.quiet:
        print(f"{name.replace('_', '-')}\n{res['summary']}", end="")
    return 1 if res["defects_remain"] else 0


def split_non_manifold_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--no-vertices",
        action="store_true",
        help=("do not split the points whose faces form several fans"),
    )
    parser.add_argument(
        "--no-edges",
        action="store_true",
        help=("do not split the edges used by more than two faces"),
    )
    parser.add_argument(
        "--record-parent-ids",
        action="store_true",
        help=("attach repair:parent_cell and repair:source_point"),
    )
    _add_report_args(parser)


def split_non_manifold_cmd(args):
    return _run(
        args,
        "split_non_manifold",
        {
            "vertices": not args.no_vertices,
            "edges": not args.no_edges,
            "record_parent_ids": args.record_parent_ids,
        },
    )


def fill_holes_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--max-hole-edges",
        type=int,
        default=100,
        help=(
            "the most edges a hole may have to be closed; 0 for no limit "
            "(default: 100)"
        ),
    )
    parser.add_argument(
        "--max-hole-size",
        type=float,
        default=0.1,
        help=(
            "the longest bounding-box diagonal of a hole to close; 0 for no limit "
            "(default: 0.1)"
        ),
    )
    parser.add_argument(
        "--absolute", action="store_true", help=("max_hole_size is a length")
    )
    parser.add_argument(
        "--fill-style",
        choices=["fan", "flat", "curved"],
        default="curved",
        help=("how a hole is filled: fan, flat or curved (default: curved)"),
    )
    parser.add_argument(
        "--no-refine",
        action="store_true",
        help=("do not refine the patch to the density of the rim"),
    )
    parser.add_argument(
        "--density",
        type=float,
        default=2**0.5,
        help=("the higher, the finer the patch (default: sqrt(2))"),
    )
    parser.add_argument(
        "--keep-boundaries",
        type=str,
        default="",
        help=(
            "regions whose holes stay open: side regions, cell regions of lines "
            "or point regions; separated by commas"
        ),
    )
    parser.add_argument(
        "--fill-value",
        type=float,
        default=None,
        help=("the floating-point data of the new cells; NaN when not given"),
    )
    parser.add_argument(
        "--region-for-new-cells",
        type=str,
        default="",
        help=("the cell region the new cells join"),
    )
    parser.add_argument(
        "--record-parent-ids",
        action="store_true",
        help=("attach repair:parent_cell and repair:source_point"),
    )
    _add_report_args(parser)


def fill_holes_cmd(args):
    return _run(
        args,
        "fill_holes",
        {
            "max_hole_edges": args.max_hole_edges,
            "max_hole_size": args.max_hole_size,
            "relative": not args.absolute,
            "fill_style": args.fill_style,
            "refine": not args.no_refine,
            "density": args.density,
            "keep_boundaries": split_csv(args.keep_boundaries),
            "fill_value": args.fill_value,
            "region_for_new_cells": args.region_for_new_cells,
            "record_parent_ids": args.record_parent_ids,
        },
    )


def fix_cell_orientation_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--types",
        type=str,
        default="",
        help=("the cell types to look at; all when not given; separated by commas"),
    )
    _add_report_args(parser)


def fix_cell_orientation_cmd(args):
    return _run(args, "fix_cell_orientation", {"types": split_csv(args.types)})


def stitch_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--tolerance",
        type=float,
        default=1e-06,
        help=("how far apart two points may be to be joined (default: 1e-06)"),
    )
    parser.add_argument(
        "--absolute", action="store_true", help=("tolerance is a length")
    )
    parser.add_argument(
        "--no-t-junctions",
        action="store_true",
        help=("do not cut edges where a boundary point lies on them"),
    )
    parser.add_argument(
        "--only-within-component",
        action="store_true",
        help=("join only edges of one connected component"),
    )
    parser.add_argument(
        "--record-parent-ids",
        action="store_true",
        help=("attach repair:parent_cell and repair:source_point"),
    )
    _add_report_args(parser)


def stitch_cmd(args):
    return _run(
        args,
        "stitch",
        {
            "tolerance": args.tolerance,
            "relative": not args.absolute,
            "t_junctions": not args.no_t_junctions,
            "only_within_component": args.only_within_component,
            "record_parent_ids": args.record_parent_ids,
        },
    )


def remove_degenerate_faces_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--needle-ratio",
        type=float,
        default=0.01,
        help=(
            "a triangle whose shortest edge is below this fraction of its longest "
            "is a needle (default: 0.01)"
        ),
    )
    parser.add_argument(
        "--cap-angle",
        type=float,
        default=177.0,
        help=(
            "a triangle with an angle of at least this, in degrees, is a cap "
            "(default: 177)"
        ),
    )
    parser.add_argument(
        "--max-iterations", type=int, default=10, help=("rounds at most (default: 10)")
    )
    parser.add_argument(
        "--no-preserve-boundary",
        action="store_true",
        help=("do not keep the boundary where it is"),
    )
    parser.add_argument(
        "--no-preserve-features",
        action="store_true",
        help=(
            "do not keep the edges where the faces meet at more than " "feature_angle"
        ),
    )
    parser.add_argument(
        "--feature-angle",
        type=float,
        default=30.0,
        help=("the angle of a feature edge, in degrees (default: 30)"),
    )
    parser.add_argument(
        "--record-parent-ids",
        action="store_true",
        help=("attach repair:parent_cell and repair:source_point"),
    )
    _add_report_args(parser)


def remove_degenerate_faces_cmd(args):
    return _run(
        args,
        "remove_degenerate_faces",
        {
            "needle_ratio": args.needle_ratio,
            "cap_angle": args.cap_angle,
            "max_iterations": args.max_iterations,
            "preserve_boundary": not args.no_preserve_boundary,
            "preserve_features": not args.no_preserve_features,
            "feature_angle": args.feature_angle,
            "record_parent_ids": args.record_parent_ids,
        },
    )


def resolve_self_intersections_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--ring",
        type=int,
        default=1,
        help=("rings of faces to remove round the intersecting ones (default: 1)"),
    )
    parser.add_argument(
        "--max-iterations", type=int, default=10, help=("rounds at most (default: 10)")
    )
    parser.add_argument(
        "--max-hole-edges",
        type=int,
        default=100,
        help=(
            "the most edges a hole may have to be closed; 0 for no limit "
            "(default: 100)"
        ),
    )
    parser.add_argument(
        "--fill-value",
        type=float,
        default=None,
        help=("the floating-point data of the new cells; NaN when not given"),
    )
    parser.add_argument(
        "--region-for-new-cells",
        type=str,
        default="",
        help=("the cell region the new cells join"),
    )
    parser.add_argument(
        "--record-parent-ids",
        action="store_true",
        help=("attach repair:parent_cell and repair:source_point"),
    )
    _add_report_args(parser)


def resolve_self_intersections_cmd(args):
    return _run(
        args,
        "resolve_self_intersections",
        {
            "ring": args.ring,
            "max_iterations": args.max_iterations,
            "max_hole_edges": args.max_hole_edges,
            "fill_value": args.fill_value,
            "region_for_new_cells": args.region_for_new_cells,
            "record_parent_ids": args.record_parent_ids,
        },
    )


def wrap_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--cell-size",
        type=float,
        default=0.01,
        help=("the size of the lattice cells at the input (default: 0.01)"),
    )
    parser.add_argument(
        "--offset",
        type=float,
        default=0.0,
        help=(
            "everything within this distance of the input counts as inside "
            "(default: 0)"
        ),
    )
    parser.add_argument(
        "--absolute", action="store_true", help=("cell_size and offset are lengths")
    )
    parser.add_argument(
        "--isovalue",
        type=float,
        default=0.5,
        help=(
            "the winding number that counts as inside, between 0 and 1 (default: "
            "0.5)"
        ),
    )
    parser.add_argument(
        "--no-project",
        action="store_true",
        help=(
            "do not move the points onto the input where it is near (not with an "
            "offset)"
        ),
    )
    parser.add_argument(
        "--max-cells",
        type=int,
        default=20000000,
        help=("the most lattice cells to make (default: 20000000)"),
    )
    parser.add_argument(
        "--sharp-edges",
        action="store_true",
        help=("put points on the edges and corners of the input"),
    )
    parser.add_argument(
        "--feature-angle",
        type=float,
        default=30.0,
        help=(
            "the least angle between two faces that makes the edge between them "
            "sharp, in degrees (default: 30)"
        ),
    )
    parser.add_argument(
        "--close-gaps",
        type=float,
        default=0.0,
        help=(
            "fill the gaps up to this width without making the rest thicker; 0 "
            "for none; in the units of cell_size (default: 0)"
        ),
    )
    parser.add_argument(
        "--transfer-data",
        action="store_true",
        help=(
            "give the new cells and points the data and the cell regions of the "
            "nearest input"
        ),
    )
    parser.add_argument(
        "--local",
        action="store_true",
        help=("rebuild only the places with defects and keep every other cell"),
    )
    parser.add_argument(
        "--rings",
        type=int,
        default=1,
        help=(
            "with local: rings of cells round a defect to rebuild as well "
            "(default: 1)"
        ),
    )
    parser.add_argument(
        "--max-hole-size",
        type=float,
        default=0.1,
        help=(
            "with local: the longest bounding-box diagonal of a hole to close, in "
            "the units of cell_size; 0 for no limit (default: 0.1)"
        ),
    )
    parser.add_argument(
        "--keep-boundaries",
        type=str,
        default="",
        help=(
            "with local: regions whose holes stay open: side regions, cell "
            "regions of lines or point regions; separated by commas"
        ),
    )
    _add_report_args(parser)


def wrap_cmd(args):
    return _run(
        args,
        "wrap",
        {
            "cell_size": args.cell_size,
            "offset": args.offset,
            "relative": not args.absolute,
            "isovalue": args.isovalue,
            "project": not args.no_project,
            "max_cells": args.max_cells,
            "sharp_edges": args.sharp_edges,
            "feature_angle": args.feature_angle,
            "close_gaps": args.close_gaps,
            "transfer_data": args.transfer_data,
            "local": args.local,
            "rings": args.rings,
            "max_hole_size": args.max_hole_size,
            "keep_boundaries": split_csv(args.keep_boundaries),
        },
    )


def repair_ladder_args(parser):
    add_io_args(parser, "mesh file to be written to")
    parser.add_argument(
        "--steps",
        type=str,
        default="",
        help=(
            "the steps of a round, in order: clean, split_non_manifold, orient, "
            "stitch, fill_holes, orient_outward, remove_degenerate_faces, "
            "resolve_self_intersections, remove_islands, remove_orphans; the "
            "default ones when not given; separated by commas"
        ),
    )
    parser.add_argument(
        "--max-rounds", type=int, default=3, help=("rounds at most (default: 3)")
    )
    parser.add_argument(
        "--weld-tolerance",
        type=float,
        default=1e-09,
        help=("the distance within which points are joined (default: 1e-09)"),
    )
    parser.add_argument(
        "--absolute", action="store_true", help=("weld_tolerance is a length")
    )
    parser.add_argument(
        "--no-check-intersections",
        action="store_true",
        help=("do not count self-intersections in the diagnoses"),
    )
    parser.add_argument(
        "--resolve-self-intersections",
        action="store_true",
        help=("add that step to the default ones"),
    )
    parser.add_argument(
        "--remove-islands",
        action="store_true",
        help=("add that step to the default ones"),
    )
    parser.add_argument(
        "--stitch-tolerance",
        type=float,
        default=1e-06,
        help=(
            "stitch's tolerance, as a fraction of the bounding-box diagonal "
            "(default: 1e-06)"
        ),
    )
    parser.add_argument(
        "--max-hole-edges",
        type=int,
        default=100,
        help=(
            "the most edges a hole may have to be closed; 0 for no limit "
            "(default: 100)"
        ),
    )
    parser.add_argument(
        "--max-hole-size",
        type=float,
        default=0.1,
        help=(
            "the largest hole to close, as a fraction of the mesh's bounding-box "
            "diagonal; 0 for no limit (default: 0.1)"
        ),
    )
    parser.add_argument(
        "--fill-style",
        choices=["fan", "flat", "curved"],
        default="curved",
        help=("how a hole is filled: fan, flat or curved (default: curved)"),
    )
    parser.add_argument(
        "--keep-boundaries",
        type=str,
        default="",
        help=(
            "regions whose holes stay open: side regions, cell regions of lines "
            "or point regions; separated by commas"
        ),
    )
    parser.add_argument(
        "--needle-ratio",
        type=float,
        default=0.01,
        help=(
            "a triangle whose shortest edge is below this fraction of its longest "
            "is a needle (default: 0.01)"
        ),
    )
    parser.add_argument(
        "--cap-angle",
        type=float,
        default=177.0,
        help=(
            "a triangle with an angle of at least this, in degrees, is a cap "
            "(default: 177)"
        ),
    )
    parser.add_argument(
        "--feature-angle",
        type=float,
        default=30.0,
        help=(
            "the angle of an edge that remove_degenerate_faces keeps, in degrees "
            "(default: 30)"
        ),
    )
    parser.add_argument(
        "--ring",
        type=int,
        default=1,
        help=("rings of faces that resolve_self_intersections removes (default: 1)"),
    )
    parser.add_argument(
        "--min-island-diagonal",
        type=float,
        default=0.01,
        help=(
            "remove_islands drops the components below this fraction of the "
            "mesh's bounding-box diagonal (default: 0.01)"
        ),
    )
    parser.add_argument(
        "--fill-value",
        type=float,
        default=None,
        help=("the floating-point data of the new cells; NaN when not given"),
    )
    parser.add_argument(
        "--region-for-new-cells",
        type=str,
        default="",
        help=("the cell region the new cells join"),
    )
    parser.add_argument(
        "--record-parent-ids",
        action="store_true",
        help=("attach repair:parent_cell and repair:source_point"),
    )
    parser.add_argument(
        "--fallback",
        choices=["none", "local", "full"],
        default="none",
        help=(
            "what to do when the rounds leave defects: none, local (wrap the "
            "places that have some) or full (wrap the whole surface) (default: "
            "none)"
        ),
    )
    parser.add_argument(
        "--fallback-cell-size",
        type=float,
        default=0.01,
        help=(
            "the lattice cells of the fallback, as a fraction of the bounding-box "
            "diagonal (default: 0.01)"
        ),
    )
    parser.add_argument(
        "--fallback-sharp-edges",
        action="store_true",
        help=("put points on the edges and corners of the input in the fallback"),
    )
    _add_report_args(parser)


def repair_ladder_cmd(args):
    return _run(
        args,
        "repair_ladder",
        {
            "steps": split_csv(args.steps),
            "max_rounds": args.max_rounds,
            "weld_tolerance": args.weld_tolerance,
            "relative": not args.absolute,
            "check_intersections": not args.no_check_intersections,
            "resolve_self_intersections": args.resolve_self_intersections,
            "remove_islands": args.remove_islands,
            "stitch_tolerance": args.stitch_tolerance,
            "max_hole_edges": args.max_hole_edges,
            "max_hole_size": args.max_hole_size,
            "fill_style": args.fill_style,
            "keep_boundaries": split_csv(args.keep_boundaries),
            "needle_ratio": args.needle_ratio,
            "cap_angle": args.cap_angle,
            "feature_angle": args.feature_angle,
            "ring": args.ring,
            "min_island_diagonal": args.min_island_diagonal,
            "fill_value": args.fill_value,
            "region_for_new_cells": args.region_for_new_cells,
            "record_parent_ids": args.record_parent_ids,
            "fallback": args.fallback,
            "fallback_cell_size": args.fallback_cell_size,
            "fallback_sharp_edges": args.fallback_sharp_edges,
        },
    )
