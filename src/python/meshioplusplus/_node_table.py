"""The ``.node``/``.ele`` tables TetGen and Triangle share (the writers' half)."""

import numpy as np


def _width(array):
    """The columns an array takes, one per component."""
    return max(int(np.prod(np.shape(array)[1:])), 1)


def _format_marker(value):
    value = float(value)
    if value == np.rint(value) and abs(value) < 9.2e18:
        return str(int(value))
    return f"{value:.16e}"


def _find_ref(arrays):
    """The first scalar array whose name holds ``:ref``."""
    return next(
        (k for k, (name, w) in enumerate(arrays) if w == 1 and ":ref" in name), None
    )


def num_columns(arrays):
    return sum(width for _, width in arrays)


def column_names(arrays):
    """``t``, or ``v[0], v[1], v[2]`` for a vector."""
    return ", ".join(
        name if width == 1 else f"{name}[{c}]"
        for name, width in arrays
        for c in range(width)
    )


def split_arrays(mesh):
    """``(attributes, markers)`` of the point data as ``(name, width)`` pairs: at
    most one marker column, the first scalar ``:ref`` array or else the first
    scalar one."""
    arrays = [(name, _width(mesh.point_data[name])) for name in sorted(mesh.point_data)]
    at = _find_ref(arrays)
    if at is None:
        at = next((k for k, (_, width) in enumerate(arrays) if width == 1), None)
    return (
        (arrays, []) if at is None else (arrays[:at] + arrays[at + 1 :], [arrays[at]])
    )


def write_rows(fh, mesh, dim, attributes, markers, float_fmt=".16e"):
    """The ``.node`` rows: index, coordinates, attribute and marker columns."""
    columns = [
        np.reshape(mesh.point_data[name], (len(mesh.points), width))
        for name, width in attributes
    ]
    marks = [mesh.point_data[name] for name, _ in markers]
    for i, point in enumerate(mesh.points):
        row = [str(i)]
        row += [format(float(x), float_fmt) for x in point[:dim]]
        row += [format(float(x), float_fmt) for values in columns for x in values[i]]
        row += [_format_marker(np.ravel(values)[i]) for values in marks]
        fh.write(" ".join(row) + "\n")


def cell_arrays(mesh, cell_type):
    """The cell data of an ``.ele`` table as ``(name, width)`` pairs, the first
    scalar ``:ref`` array in front."""
    arrays = []
    for name in sorted(mesh.cell_data):
        widths = [
            _width(values)
            for block, values in zip(mesh.cells, mesh.cell_data[name])
            if block.type == cell_type
        ]
        arrays.append((name, max(widths, default=1)))
    at = _find_ref(arrays)
    if at is not None:
        arrays.insert(0, arrays.pop(at))
    return arrays


def write_cells(fh, mesh, cell_type, arrays):
    """The ``.ele`` rows of every block of ``cell_type``, numbered on from block to
    block; a block without an array's data has 0."""
    index = 0
    for b, block in enumerate(mesh.cells):
        if block.type != cell_type:
            continue
        n = len(block.data)
        columns = []
        for name, width in arrays:
            values = mesh.cell_data[name]
            fits = b < len(values) and np.size(values[b]) == n * width
            columns.append(
                np.reshape(values[b], (n, width)) if fits else np.zeros((n, width))
            )
        for i, nodes in enumerate(block.data):
            row = [str(index)] + [str(int(v)) for v in nodes]
            row += [_format_marker(x) for values in columns for x in values[i]]
            fh.write(" ".join(row) + "\n")
            index += 1
