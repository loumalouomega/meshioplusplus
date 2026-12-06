from .._helpers import _reader_names, _writer_names, read, write
from .._merge_partitions import merge_partitions


def add_args(parser):
    parser.add_argument(
        "files",
        nargs="+",
        type=str,
        help="the pieces of one decomposition, in piece order, followed by the output",
    )
    parser.add_argument(
        "--input-format",
        "-i",
        type=str,
        choices=_reader_names(),
        help="input file format (applied to every piece)",
        default=None,
    )
    parser.add_argument(
        "--output-format",
        "-o",
        type=str,
        choices=_writer_names(),
        help="output file format",
        default=None,
    )
    parser.add_argument(
        "--keep-ghosts",
        action="store_true",
        help="keep each piece's halo (each shared cell is still kept once)",
    )
    parser.add_argument(
        "--quiet",
        "-q",
        action="store_true",
        help="do not print the merge summary",
    )


def merge_partitions_cmd(args):
    if len(args.files) < 2:
        raise SystemExit(
            "merge-partitions: need at least one piece and an output file "
            "(e.g. `meshioplusplus merge-partitions p0.vtu p1.vtu out.vtu`)"
        )
    *infiles, outfile = args.files
    pieces = [read(f, file_format=args.input_format) for f in infiles]
    out, report = merge_partitions(
        pieces, drop_ghosts=not args.keep_ghosts, return_report=True
    )
    if not args.quiet:
        print(
            f"merged {report['num_pieces']} piece(s), dropping "
            f"{report['num_ghost_cells']} ghost cell(s)"
        )
        print(f"  points out: {len(out.points)}")
        print(f"  cells out:  {sum(len(cb.data) for cb in out.cells)}")
    write(outfile, out, file_format=args.output_format)
    return 0
