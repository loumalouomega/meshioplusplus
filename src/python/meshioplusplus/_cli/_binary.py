import os

from ._common import add_io_args, read_in_place


def add_args(parser):
    add_io_args(parser, in_help="mesh file to convert")


def binary(args):
    # Imported when the verb runs, so building the parser loads no format.
    from .. import (
        ansys,
        flac3d,
        frd,
        gmsh,
        mdpa,
        openfoam,
        pcd,
        ply,
        stl,
        vtk,
        vtu,
        xdmf,
    )

    fmt, mesh = read_in_place(args)

    size = os.stat(args.infile).st_size
    print(f"File size before: {size / 1024 ** 2:.2f} MB")

    # # Some converters (like VTK) require `points` to be contiguous.
    # mesh.points = np.ascontiguousarray(mesh.points)

    # write it out
    if fmt == "ansys":
        ansys.write(args.infile, mesh, binary=True)
    elif fmt == "flac3d":
        flac3d.write(args.infile, mesh, binary=True)
    elif fmt == "frd":
        frd.write(args.infile, mesh, binary=True)
    elif fmt == "gmsh":
        gmsh.write(args.infile, mesh, binary=True)
    elif fmt == "mdpa":
        mdpa.write(args.infile, mesh, binary=True)
    elif fmt == "openfoam":
        openfoam.write(args.infile, mesh, binary=True)
    elif fmt == "pcd":
        pcd.write(args.infile, mesh, binary=True, point_dtype="keep")
    elif fmt == "ply":
        ply.write(args.infile, mesh, binary=True)
    elif fmt == "stl":
        stl.write(args.infile, mesh, binary=True)
    elif fmt == "vtk":
        vtk.write(args.infile, mesh, binary=True)
    elif fmt == "vtu":
        vtu.write(args.infile, mesh, binary=True)
    elif fmt == "xdmf":
        xdmf.write(args.infile, mesh, data_format="HDF")
    else:
        print(f"Don't know how to convert {args.infile} to binary format.")
        exit(1)

    size = os.stat(args.infile).st_size
    print(f"File size after: {size / 1024 ** 2:.2f} MB")
