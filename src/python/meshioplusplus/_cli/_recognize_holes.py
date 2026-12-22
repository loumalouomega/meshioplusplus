"""``recognize-holes``: the holes of a fitted skin and the patterns they make
(``doc/recognize_holes.md``)."""

from .._helpers import read, write
from .._recognize_holes import recognize_holes
from ._json import emit_json


def add_args(parser):
    parser.add_argument("infile", type=str, help="a fit_primitives skin")
    parser.add_argument("outfile", type=str, nargs="?", default=None)
    parser.add_argument("--input-format", "-i", type=str, default=None)
    parser.add_argument("--output-format", "-o", type=str, default=None)
    parser.add_argument(
        "--solid", type=str, default=None, help="the fit_cad result of the skin"
    )
    parser.add_argument("--tolerance", type=float, default=0.0)
    parser.add_argument("--angle-tolerance", type=float, default=1.0)
    parser.add_argument("--units", type=str, default="")
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def recognize_holes_cmd(args):
    out, r = recognize_holes(
        read(args.infile, file_format=args.input_format),
        read(args.solid, file_format=args.input_format) if args.solid else None,
        tolerance=args.tolerance,
        angle_tolerance=args.angle_tolerance,
        units=args.units,
        return_report=True,
    )
    if args.outfile:
        write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json(r)
        return
    print(
        f"{len(r['holes'])} hole(s), {r['num_classified']} classified; "
        f"{r['num_bosses']} boss(es)"
    )
    for k, p in enumerate(r["patterns"]):
        text = (
            f"pattern {k}: {p['model']}, {len(p['members'])} hole(s) of "
            f"diameter {p['diameter']:g}"
        )
        if p["grid"]:
            (nu, nv), (pu, pv) = p["grid"]["count"], p["grid"]["pitch"]
            text += f", {nu} x {nv} at {pu:g} x {pv:g}"
        if p["circle"]:
            text += f", {p['circle']['count']} on radius {p['circle']['radius']:g}"
        print(f"{text}; {len(p['missing'])} missing")
