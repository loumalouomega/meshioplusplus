"""A synthetic faulted corner-point grid and its Eclipse files, written here from the
published layout so that neither engine's writer checks its own reader."""

import struct

import numpy as np

DIMS = (4, 3, 3)
#: x of the pillars' feet moves by this for each unit of depth.
TILT = 0.25
#: The cells with i >= 2 lie deeper by this: a fault along the pillars of i = 2.
THROW = 1.5
#: Y-axis point, origin, X-axis point: a frame turned by 90 degrees.
MAPAXES = np.array([900.0, 2000.0, 1000.0, 2000.0, 1000.0, 2100.0])
LAYERS = np.array([2.0, 0.0, 1.0])  # the middle layer is pinched out


def pillars():
    nx, ny, _ = DIMS
    rows = []
    for j in range(ny + 1):
        for i in range(nx + 1):
            rows.append([10.0 * i, 20.0 * j, 0.0, 10.0 * i + 100 * TILT, 20.0 * j, 100])
    return np.array(rows)


def zcorn():
    nx, ny, nz = DIMS
    out = np.empty((2 * nz, 2 * ny, 2 * nx))
    tops = 50.0 + np.concatenate([[0.0], np.cumsum(LAYERS)])
    for k in range(nz):
        for i in range(nx):
            shift = THROW if i >= 2 else 0.0
            out[2 * k, :, 2 * i : 2 * i + 2] = tops[k] + shift
            out[2 * k + 1, :, 2 * i : 2 * i + 2] = tops[k + 1] + shift
    return out.reshape(-1)


def num_cells():
    return DIMS[0] * DIMS[1] * DIMS[2]


def actnum():
    """The pinched layer is off, and so is the first cell."""
    out = np.ones(num_cells(), dtype=np.int32)
    out[12:24] = 0
    out[0] = 0
    return out


def porosity():
    return 0.1 + 0.005 * np.arange(num_cells())


def satnum():
    return 1 + np.arange(num_cells(), dtype=np.int32) % 3


#: Across the fault, layer 1 of i = 2 meets layer 3 of i = 1 (0-based cells).
NNC = np.array([[1 + 24, 2], [5 + 24, 6]], dtype=np.int64)
TRANS = np.array([12.5, 0.75])


def cell_volumes():
    """Thickness by the area between the pillars: a sheared prism keeps both."""
    return np.repeat(LAYERS * 10.0 * 20.0, DIMS[0] * DIMS[1])


def num_points():
    """On the fault's pillars the depths of both sides, elsewhere one side's; the
    pinched layer has no depth of its own."""
    ny, sides = DIMS[1], DIMS[0] + 1 + 1
    # 50, 52, 53 on one side and 51.5, 53.5, 54.5 on the other: none in common.
    return (ny + 1) * sides * 3


def _numbers(values, per_line=6):
    words = [repr(float(v)) for v in values]
    lines = [words[i : i + per_line] for i in range(0, len(words), per_line)]
    return "\n".join(" ".join(ln) for ln in lines) + "\n/\n"


def write_grdecl(folder):
    """``CASE.GRDECL``, with its properties in an include one folder down."""
    nx, ny, nz = DIMS
    (folder / "include").mkdir()
    (folder / "include" / "props.inc").write_text(
        "-- properties\nPORO\n"
        + _numbers(porosity())
        + "SATNUM\n 12*1 11*2\n 1*2 12*3 /\n"
        + "BOX\n 1 4 1 1 2 2 /\nSATNUM\n 2*7 1* 9 /\nENDBOX\n"
    )
    deck = [
        "-- a faulted grid / not a record\nNOECHO\n",
        f"SPECGRID\n  {nx} {ny} {nz} 1 F / the size\n",
        "GRIDUNIT\n 'METRES' /\n",
        "MAPAXES\n" + _numbers(MAPAXES),
        "COORDSYS\n 1 3 'INCOMP' /\n",
        "COORD\n" + _numbers(pillars().reshape(-1)),
        "ZCORN\n" + _numbers(zcorn(), 8),
        "ACTNUM\n 0 11*1 12*0 12*1 /\n",
        "INCLUDE\n 'include/props.inc' /\n",
        "PERMX\n 36*1.5D2 /\n",
        "FAULTS\n 'F1' 3 3 1 3 1 3 'I' /\n/\n",
        "NNC\n 2 1 3 3 1 1 12.5 /\n 2 2 3 3 2 1 0.75 /\n/\n",
        "ECHO\nEND\nnot read\n",
    ]
    path = folder / "CASE.GRDECL"
    path.write_text("\n".join(deck))
    return path


def record(payload, order=">"):
    mark = struct.pack(order + "i", len(payload))
    return mark + payload + mark


def array(name, kind, values, order=">"):
    """One array of an unformatted output file."""
    code = {"INTE": "i4", "LOGI": "i4", "REAL": "f4", "DOUB": "f8"}.get(kind)
    if code is None:
        data, width, per = b"".join(v.ljust(8).encode() for v in values), 8, 105
    else:
        data = np.asarray(values, dtype=order + code).tobytes()
        width, per = int(code[1]), 1000
    out = record(
        name.ljust(8).encode() + struct.pack(order + "i", len(values)) + kind.encode(),
        order,
    )
    for at in range(0, len(data), width * per):
        out += record(data[at : at + width * per], order)
    return out


TIMES = [0.0, 31.0, 90.5]


def pressure(step):
    return 200.0 + 10.0 * step + 0.25 * np.arange(num_cells(), dtype=np.float32)


def _grid_bytes(order):
    head = np.zeros(100, dtype=int)
    head[:4] = 1, *DIMS
    head[24:26] = 1
    nnc = NNC + 1
    return b"".join(
        [
            array("FILEHEAD", "INTE", [3, 2007] + [0] * 98, order),
            array("MAPUNITS", "CHAR", ["METRES"], order),
            array("MAPAXES", "REAL", MAPAXES, order),
            array("GRIDUNIT", "CHAR", ["METRES", ""], order),
            array("GRIDHEAD", "INTE", head, order),
            array("COORD", "REAL", pillars().reshape(-1), order),
            array("ZCORN", "REAL", zcorn(), order),
            array("ACTNUM", "INTE", actnum(), order),
            array("ENDGRID", "INTE", [], order),
            array("NNCHEAD", "INTE", [2] + [0] * 9, order),
            array("NNC1", "INTE", nnc[:, 0], order),
            array("NNC2", "INTE", nnc[:, 1], order),
        ]
    )


def _step_bytes(step, order):
    on = actnum() != 0
    return b"".join(
        [
            array("INTEHEAD", "INTE", [0] * 95, order),
            array("LOGIHEAD", "LOGI", [-1, 0], order),
            array("DOUBHEAD", "DOUB", [TIMES[step], 0.0], order),
            array("STARTSOL", "MESS", [], order),
            array("PRESSURE", "REAL", pressure(step)[on], order),
            array("SWAT", "REAL", np.full(on.sum(), 0.1 * step), order),
            array("ENDSOL", "MESS", [], order),
        ]
    )


def write_egrid(folder, unified=True, order=">"):
    """``CASE.EGRID``, ``.INIT`` and three report steps."""
    path = folder / "CASE.EGRID"
    path.write_bytes(_grid_bytes(order))
    on = actnum() != 0
    (folder / "CASE.INIT").write_bytes(
        b"".join(
            [
                array("INTEHEAD", "INTE", [0] * 95, order),
                array("PORV", "REAL", porosity() * cell_volumes(), order),
                array("PORO", "REAL", porosity()[on], order),
                array("SATNUM", "INTE", satnum()[on], order),
                array("TRANNNC", "REAL", TRANS, order),
            ]
        )
    )
    if unified:
        steps = b"".join(
            array("SEQNUM", "INTE", [n], order) + _step_bytes(n, order)
            for n in range(3)
        )
        (folder / "CASE.UNRST").write_bytes(steps)
    else:
        for n in range(3):
            (folder / f"CASE.X{5 * n:04d}").write_bytes(_step_bytes(n, order))
    return path
