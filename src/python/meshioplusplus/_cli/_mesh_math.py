"""The verbs of the mathematics on meshes: ``error-metric``, ``vortex-criteria``,
``vector-field-topology``, ``helmholtz-hodge``, ``dec-operators``,
``mortar-interface``, ``pod`` and ``dmd`` (``doc/error_metric.md``,
``doc/vortex_criteria.md``, ``doc/vector_field_topology.md``,
``doc/dec_operators.md``, ``doc/mortar_interface.md`` and
``doc/modal_decomposition.md``)."""

from .._helpers import read, write
from ._common import add_io_args, split_csv
from ._hull import _io_args
from ._json import emit_json


def _finish(args, out, report, summary):
    write(args.outfile, out, file_format=args.output_format)
    if args.json:
        emit_json({"output": args.outfile, **report})
        return
    print(f"wrote {args.outfile}: {summary}")


def _num_points(report):
    kinds = ("nodes", "foci", "saddles", "centers", "degenerate")
    return sum(v for k, v in report.items() if k.split("_")[-1] in kinds)


def _add_sequence_args(parser):
    parser.add_argument(
        "infile",
        type=str,
        help="the sequence: a quoted glob ('out_*.vtu') or a multi-step file",
    )
    parser.add_argument("outfile", type=str, help="the mesh the modes are written to")
    parser.add_argument("--input-format", "-i", type=str, default=None)
    parser.add_argument("--output-format", "-o", type=str, default=None)
    parser.add_argument(
        "--input",
        action="append",
        default=[],
        metavar="FILE",
        help="a further step (repeatable)",
    )
    parser.add_argument(
        "--time-from",
        type=str,
        default="auto",
        choices=["auto", "file", "filename", "index"],
        help="where the step times come from (default: auto)",
    )
    parser.add_argument(
        "--times",
        type=str,
        default=None,
        metavar="T,T,...",
        help="the time of every step",
    )
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def _sequence(args):
    return {
        "source": [args.infile, *args.input] if args.input else args.infile,
        "file_format": args.input_format,
        "time_from": args.time_from,
        "times": [float(t) for t in split_csv(args.times)] if args.times else None,
        "return_report": True,
    }


def add_error_metric_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--array", type=str, required=True, help="the one-component point field"
    )
    parser.add_argument(
        "--target-vertices",
        type=float,
        required=True,
        help="the vertex count to aim at",
    )
    parser.add_argument(
        "--norm",
        type=float,
        default=2.0,
        help="the L^p norm of the error (at least 1); 0 is infinity",
    )
    parser.add_argument(
        "--hmin", type=float, default=0.0, help="the smallest size asked; 0 open"
    )
    parser.add_argument(
        "--hmax", type=float, default=0.0, help="the largest; 0 is the mesh's diagonal"
    )
    parser.add_argument(
        "--gradation",
        type=float,
        default=0.0,
        help="the largest growth per unit length (> 1); 0 skips",
    )
    parser.add_argument(
        "--output", type=str, default="metric", help="the metric's point-data name"
    )
    parser.add_argument(
        "--overwrite",
        dest="overwrite",
        action="store_true",
        help="replace an existing array of that name",
    )


def error_metric_cmd(args):
    from .. import error_metric

    out, report = error_metric(
        read(args.infile, file_format=args.input_format),
        array=args.array,
        target_vertices=args.target_vertices,
        norm=args.norm,
        hmin=args.hmin,
        hmax=args.hmax,
        gradation=args.gradation,
        output=args.output,
        overwrite=args.overwrite,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        f"metric of complexity {report['complexity']:.6g}, anisotropy up to "
        f"{report['max_anisotropy']:.4g}",
    )


def add_vortex_criteria_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--velocity", type=str, required=True, help="the 2- or 3-component point field"
    )
    parser.add_argument(
        "--criteria",
        type=str,
        default=None,
        metavar="NAME[,NAME...]",
        help="of q, lambda2, delta, enstrophy, helicity, wall_shear or all (default: every one but wall_shear)",
    )
    parser.add_argument(
        "--method",
        type=str,
        default="green-gauss",
        choices=["green-gauss", "least-squares"],
        help='"green-gauss" or "least-squares"',
    )
    parser.add_argument(
        "--location",
        type=str,
        default="cell",
        choices=["cell", "point"],
        help='where the criteria go: "cell" or "point"',
    )
    parser.add_argument(
        "--viscosity",
        type=float,
        default=1.0,
        help="the dynamic viscosity of the wall shear",
    )
    parser.add_argument(
        "--wall-regions",
        type=str,
        default=None,
        metavar="NAME[,NAME...]",
        help="the side regions that are walls (default: every outer facet)",
    )
    parser.add_argument(
        "--wall-facets",
        dest="wall_facets",
        action="store_true",
        help="also write the walls as cells, with their own stress",
    )
    parser.add_argument(
        "--overwrite",
        dest="overwrite",
        action="store_true",
        help="replace existing vortex:* arrays",
    )


def vortex_criteria_cmd(args):
    from .. import vortex_criteria

    out, report = vortex_criteria(
        read(args.infile, file_format=args.input_format),
        velocity=args.velocity,
        criteria=split_csv(args.criteria) if args.criteria else None,
        method=args.method,
        location=args.location,
        viscosity=args.viscosity,
        wall_regions=split_csv(args.wall_regions) if args.wall_regions else None,
        wall_facets=args.wall_facets,
        overwrite=args.overwrite,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        f"{report['num_skipped']} cell(s) without a gradient; "
        f"{report['num_wall_facets']} wall facet(s) with a stress",
    )


def add_vector_field_topology_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--array", type=str, required=True, help="the 2- or 3-component point field"
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=1e-10,
        help="the relative residual Newton stops at",
    )
    parser.add_argument(
        "--max-iterations", type=int, default=50, help="Newton steps at most"
    )
    parser.add_argument(
        "--merge-tolerance",
        type=float,
        default=1e-06,
        help="zeroes closer than this share of the diagonal are one",
    )
    parser.add_argument(
        "--center-tolerance",
        type=float,
        default=0.01,
        help="the growth of a center, as a share of its rotation",
    )
    parser.add_argument(
        "--offset",
        type=float,
        default=0.001,
        help="where lines start off a saddle, as a share of the diagonal",
    )
    parser.add_argument(
        "--max-length", type=float, default=2.0, help="the longest line, in diagonals"
    )
    parser.add_argument(
        "--max-steps", type=int, default=0, help="steps per line; 0 is 20000"
    )
    parser.add_argument(
        "--no-separatrices",
        dest="separatrices",
        action="store_false",
        help="do not trace the separatrices of the saddles",
    )


def vector_field_topology_cmd(args):
    from .. import vector_field_topology

    out, report = vector_field_topology(
        read(args.infile, file_format=args.input_format),
        array=args.array,
        tolerance=args.tolerance,
        max_iterations=args.max_iterations,
        merge_tolerance=args.merge_tolerance,
        center_tolerance=args.center_tolerance,
        offset=args.offset,
        max_length=args.max_length,
        max_steps=args.max_steps,
        separatrices=args.separatrices,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        f"{_num_points(report)} critical point(s), {report['num_saddles']} of them "
        f"saddles; {report['num_separatrices']} separatrices",
    )


def add_helmholtz_hodge_args(parser):
    _io_args(parser)
    parser.add_argument(
        "--array", type=str, required=True, help="the vector field, or an edge form"
    )
    parser.add_argument(
        "--location",
        type=str,
        default="point",
        choices=["point", "cell", "field"],
        help='"point", "cell", or "field" for one value per edge',
    )
    parser.add_argument(
        "--star",
        type=str,
        default="cotan",
        choices=["cotan", "circumcentric", "barycentric"],
        help='"cotan", "circumcentric" or "barycentric"',
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=1e-13,
        help="the relative residual iterative solves stop at",
    )
    parser.add_argument(
        "--overwrite",
        dest="overwrite",
        action="store_true",
        help="replace existing output arrays",
    )


def helmholtz_hodge_cmd(args):
    from .. import helmholtz_hodge

    out, report = helmholtz_hodge(
        read(args.infile, file_format=args.input_format),
        array=args.array,
        location=args.location,
        star=args.star,
        tolerance=args.tolerance,
        overwrite=args.overwrite,
        return_report=True,
    )
    _finish(
        args,
        out,
        report,
        f"energy {report['energy']:.6g}: exact {report['energy_exact']:.6g}, "
        f"coexact {report['energy_coexact']:.6g}, "
        f"harmonic {report['energy_harmonic']:.6g}",
    )


def add_pod_args(parser):
    _add_sequence_args(parser)
    parser.add_argument(
        "--field", type=str, required=True, help="the numeric array to decompose"
    )
    parser.add_argument(
        "--location",
        type=str,
        default="point",
        choices=["point", "cell"],
        help='"point" or "cell"',
    )
    parser.add_argument(
        "--num-modes", type=int, default=10, help="modes to return at most"
    )
    parser.add_argument(
        "--method",
        type=str,
        default="auto",
        choices=["auto", "snapshots", "randomized"],
        help='"auto", "snapshots" or "randomized"',
    )
    parser.add_argument(
        "--oversampling",
        type=int,
        default=10,
        help="extra directions of the randomized sketch",
    )
    parser.add_argument(
        "--power-iterations", type=int, default=1, help="passes that refine the sketch"
    )
    parser.add_argument("--seed", type=int, default=0, help="seed of the sketch")
    parser.add_argument(
        "--max-snapshots",
        type=int,
        default=64,
        help="the most steps held in memory at once",
    )
    parser.add_argument(
        "--no-subtract-mean",
        dest="subtract_mean",
        action="store_false",
        help="decompose the steps themselves, not their fluctuation",
    )
    parser.add_argument(
        "--no-mass-weighted",
        dest="mass_weighted",
        action="store_false",
        help="use the plain Euclidean product",
    )


def pod_cmd(args):
    from .. import sequence_pod

    out, report = sequence_pod(
        **_sequence(args),
        field=args.field,
        location=args.location,
        num_modes=args.num_modes,
        method=args.method,
        oversampling=args.oversampling,
        power_iterations=args.power_iterations,
        seed=args.seed,
        max_snapshots=args.max_snapshots,
        subtract_mean=args.subtract_mean,
        mass_weighted=args.mass_weighted,
    )
    _finish(
        args,
        out,
        report,
        f"{report['num_modes']} mode(s) of {report['num_steps']} step(s) hold "
        f"{100 * report['captured_energy']:.4g}% of the energy",
    )


def add_dmd_args(parser):
    _add_sequence_args(parser)
    parser.add_argument(
        "--field", type=str, required=True, help="the numeric array to decompose"
    )
    parser.add_argument(
        "--location",
        type=str,
        default="point",
        choices=["point", "cell"],
        help='"point" or "cell"',
    )
    parser.add_argument(
        "--rank",
        type=int,
        default=0,
        help="the rank of the linear map; 0 is every direction above tolerance",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=1e-10,
        help="the smallest singular value kept, over the largest",
    )
    parser.add_argument(
        "--delays", type=int, default=1, help="consecutive steps stacked into one state"
    )
    parser.add_argument(
        "--sparsity",
        type=float,
        default=0.0,
        help="0 keeps every mode, towards 1 fewer",
    )
    parser.add_argument(
        "--time-step",
        type=float,
        default=0.0,
        help="the spacing of the steps; 0 takes it from their times",
    )
    parser.add_argument(
        "--method",
        type=str,
        default="auto",
        choices=["auto", "snapshots", "randomized"],
        help='"auto", "snapshots" or "randomized"',
    )
    parser.add_argument(
        "--oversampling",
        type=int,
        default=10,
        help="extra directions of the randomized sketch",
    )
    parser.add_argument(
        "--power-iterations", type=int, default=1, help="passes that refine the sketch"
    )
    parser.add_argument("--seed", type=int, default=0, help="seed of the sketch")
    parser.add_argument(
        "--max-snapshots",
        type=int,
        default=64,
        help="the most steps held in memory at once",
    )
    parser.add_argument(
        "--max-directions",
        type=int,
        default=64,
        help="the largest subspace when rank is 0",
    )
    parser.add_argument(
        "--subtract-mean",
        dest="subtract_mean",
        action="store_true",
        help="decompose the steps themselves, not their fluctuation",
    )
    parser.add_argument(
        "--no-mass-weighted",
        dest="mass_weighted",
        action="store_false",
        help="use the plain Euclidean product",
    )


def dmd_cmd(args):
    from .. import sequence_dmd

    out, report = sequence_dmd(
        **_sequence(args),
        field=args.field,
        location=args.location,
        rank=args.rank,
        tolerance=args.tolerance,
        delays=args.delays,
        sparsity=args.sparsity,
        time_step=args.time_step,
        method=args.method,
        oversampling=args.oversampling,
        power_iterations=args.power_iterations,
        seed=args.seed,
        max_snapshots=args.max_snapshots,
        max_directions=args.max_directions,
        subtract_mean=args.subtract_mean,
        mass_weighted=args.mass_weighted,
    )
    _finish(
        args,
        out,
        report,
        f"{report['num_modes']} mode(s) of {report['num_steps']} step(s), relative "
        f"error {report['residual']:.3g}",
    )


def _save_matrices(path, matrices, **arrays):
    """An .npz with ``<name>_{indptr,indices,values,shape}`` per matrix."""
    import numpy as np

    for name, matrix in matrices.items():
        for key, value in zip(("indptr", "indices", "values", "shape"), matrix):
            arrays[f"{name}_{key}"] = np.asarray(value)
    np.savez(path, **arrays)


def _save_dec(path, res):
    """Write what ``dec_operators`` returned to an .npz; its report."""
    arrays = ("edges", "faces", "star0", "star1", "star2", "star3")
    _save_matrices(
        path,
        {key: res[key] for key in ("d0", "d1", "d2")},
        **{key: res[key] for key in arrays},
    )
    return {
        "dim": res["dim"],
        "num_points": int(res["d0"][3][1]),
        "num_edges": len(res["edges"]),
        "num_faces": len(res["faces"]),
        "num_clamped": res["num_clamped"],
        "num_degenerate": res["num_degenerate"],
    }


def add_dec_operators_args(parser):
    add_io_args(
        parser,
        "the .npz file the matrices and stars are written to",
        in_help="mesh of triangles or tetrahedra",
        output_format=False,
    )
    parser.add_argument(
        "--star",
        type=str,
        default="cotan",
        choices=["cotan", "circumcentric", "barycentric"],
        help="the Hodge star (default: cotan)",
    )
    parser.add_argument(
        "--positive",
        action="store_true",
        help="raise star entries to at least a thousandth of the barycentric ones",
    )
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def dec_operators_cmd(args):
    from .. import dec_operators

    res = dec_operators(
        read(args.infile, file_format=args.input_format),
        star=args.star,
        positive=args.positive,
        sparse=False,
    )
    info = {"output": args.outfile, **_save_dec(args.outfile, res)}
    if args.json:
        emit_json(info)
        return
    print(
        f"wrote {args.outfile}: {info['num_points']} point(s), {info['num_edges']} "
        f"edge(s), {info['num_faces']} face(s)"
    )


def add_mortar_interface_args(parser):
    parser.add_argument("slave", type=str, help="the mesh the field is carried to")
    parser.add_argument("master", type=str, help="the mesh the field comes from")
    parser.add_argument(
        "outfile", type=str, help="the .npz file the matrices are written to"
    )
    parser.add_argument(
        "--input-format", "-i", type=str, default=None, help="format of both meshes"
    )

    parser.add_argument(
        "--slave-region",
        type=str,
        default=None,
        help="the slave surface's side or cell region; empty is all of it",
    )
    parser.add_argument(
        "--master-region", type=str, default=None, help="the same for the master"
    )
    parser.add_argument(
        "--basis",
        type=str,
        default="dual",
        choices=["dual", "standard"],
        help='"dual" or "standard"',
    )
    parser.add_argument(
        "--max-gap",
        type=float,
        default=0.0,
        help="the greatest distance between the surfaces; 0 is a tenth of the mean edge",
    )
    parser.add_argument(
        "--normal-angle",
        type=float,
        default=45.0,
        help="the greatest angle between facets, in degrees",
    )
    parser.add_argument(
        "--order", type=int, default=0, help="the degree of the quadrature; 0 picks it"
    )
    parser.add_argument(
        "--quadrature",
        type=str,
        default=None,
        metavar="FILE",
        help="also write the quadrature points as a mesh",
    )
    parser.add_argument("--json", action="store_true", help="emit the report as JSON")


def mortar_interface_cmd(args):
    from .. import mortar_interface

    res = mortar_interface(
        read(args.slave, file_format=args.input_format),
        read(args.master, file_format=args.input_format),
        slave_region=args.slave_region,
        master_region=args.master_region,
        basis=args.basis,
        max_gap=args.max_gap,
        normal_angle=args.normal_angle,
        order=args.order,
        return_quadrature=args.quadrature is not None,
        sparse=False,
    )
    _save_matrices(args.outfile, {key: res.pop(key) for key in ("p", "d", "m")})
    cloud = res.pop("quadrature")
    if args.quadrature is not None:
        write(args.quadrature, cloud)
    if args.json:
        emit_json({"output": args.outfile, **res})
        return
    print(
        f"wrote {args.outfile}: {res['num_pairs']} facet pair(s) over "
        f"{100 * res['overlap_area'] / res['slave_area']:.4g}% of the slave surface"
    )
