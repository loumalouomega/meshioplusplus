"""
I/O for Exodus II.

See
<https://src.fedoraproject.org/repo/pkgs/exodusii/922137.pdf/a45d67f4a1a8762bcf66af2ec6eb35f9/922137.pdf>,
in particular Appendix A (page 171, Implementation of EXODUS II with netCDF).
"""

import re

import numpy as np

from .. import _ghosts, _node_order, _provenance
from .._common import num_nodes_per_cell, warn
from .._exceptions import ReadError, WriteError
from .._files import is_nemesis_member
from .._mesh import Mesh, topological_dimension
from .._read_limits import open_netcdf

exodus_to_meshio_type = {
    "SPHERE": "vertex",
    # curves
    "BEAM": "line",
    "BEAM2": "line",
    "BEAM3": "line3",
    "BAR2": "line",
    # surfaces
    "SHELL": "quad",
    "SHELL4": "quad",
    "SHELL8": "quad8",
    "SHELL9": "quad9",
    "QUAD": "quad",
    "QUAD4": "quad",
    "QUAD5": "quad5",
    "QUAD8": "quad8",
    "QUAD9": "quad9",
    #
    "TRI": "triangle",
    "TRIANGLE": "triangle",
    "TRI3": "triangle",
    "TRI6": "triangle6",
    "TRI7": "triangle7",
    # 'TRISHELL': 'triangle',
    # 'TRISHELL3': 'triangle',
    # 'TRISHELL6': 'triangle6',
    # 'TRISHELL7': 'triangle',
    #
    # volumes
    "HEX": "hexahedron",
    "HEXAHEDRON": "hexahedron",
    "HEX8": "hexahedron",
    "HEX9": "hexahedron9",
    "HEX20": "hexahedron20",
    "HEX27": "hexahedron27",
    #
    "TETRA": "tetra",
    "TETRA4": "tetra",
    "TET4": "tetra",
    "TETRA8": "tetra8",
    "TETRA10": "tetra10",
    "TETRA14": "tetra14",
    #
    "PYRAMID5": "pyramid",
    "PYRAMID": "pyramid",
    "PYRAMID13": "pyramid13",
    "WEDGE6": "wedge",
    "WEDGE": "wedge",
    "WEDGE15": "wedge15",
    "WEDGE18": "wedge18",
}
meshio_to_exodus_type = {v: k for k, v in exodus_to_meshio_type.items()}
meshio_to_exodus_type["tetra"] = "TETRA"
meshio_to_exodus_type["tetra4"] = "TET4"

# The cell types of each family of element names (`_cell_type_of`).
_FAMILIES = {
    **dict.fromkeys(("SPHERE", "CIRCLE", "POINT"), ("vertex",)),
    **dict.fromkeys(
        ("BEAM", "BAR", "TRUSS", "ROD", "EDGE"), ("line", "line3", "line4")
    ),
    **dict.fromkeys(
        ("TRI", "TRIANGLE", "TRISHELL"), ("triangle", "triangle6", "triangle7")
    ),
    "QUAD": ("quad", "quad5", "quad8", "quad9"),
    "SHELL": ("quad", "quad8", "quad9", "triangle", "triangle6"),
    **dict.fromkeys(("TET", "TETRA"), ("tetra", "tetra8", "tetra10", "tetra14")),
    **dict.fromkeys(
        ("HEX", "HEXAHEDRON"),
        ("hexahedron", "hexahedron9", "hexahedron20", "hexahedron27"),
    ),
    "WEDGE": ("wedge", "wedge15", "wedge18"),
    **dict.fromkeys(("PYRAMID", "PYRA"), ("pyramid", "pyramid13", "pyramid14")),
}


def _cell_type_of(elem_type, n):
    """The mesh cell type of an element block: its ``elem_type``, an exact name of
    the table when the node count agrees, else the family the name's letters give
    with that count ("HEX" of 27 nodes is a hexahedron27, "SHELL" of 3 a
    triangle), as SEACAS's own tools decide; ``None`` when there is no such type.
    Twin of ``exo_cell_type``."""
    exact = exodus_to_meshio_type.get(elem_type)
    if exact is not None and num_nodes_per_cell.get(exact) == n:
        return exact
    family = _FAMILIES.get(re.split(r"\d", elem_type, maxsplit=1)[0], ())
    return next((t for t in family if num_nodes_per_cell.get(t) == n), None)


#: ``cell_data`` name prefix marking an Exodus per-element attribute. Twin of
#: ``kExodusAttributePrefix`` in ``src/cpp/include/meshioplusplus/formats/exodus.hpp``
#: — KEEP THE TWO IN SYNC. See that constant for why the prefix exists.
ATTRIBUTE_PREFIX = "exodus:attr:"


def _block_suffix(key, prefix):
    """The 1-based block number in ``<prefix><n>``, or ``None`` if not a match.

    ``None`` for a non-numeric suffix rather than a raised ``ValueError``: the
    C++ twin reaches these variables through ``std::atoi``, which yields 0 for
    garbage and so quietly matches no block. Failing the whole read where the
    other path shrugs would let the shim's fallback paper over a real difference.
    """
    if not key.startswith(prefix):
        return None
    rest = key[len(prefix) :]
    if not rest:
        return 1
    return int(rest) if rest.isdigit() else None


def _elem_type(value):
    """The ``elem_type`` attribute of a ``connect{k}`` variable, normalized.

    Twin of ``read_att_text`` in ``src/cpp/src/formats/exodus.cpp``. NetCDF.jl —
    what PeriLab and other Julia solvers write Exodus with — stores the C
    string's terminating NUL *inside* the attribute, so a ``SPHERE`` block's
    ``elem_type`` is 7 characters. ``netCDF4`` happens to strip that on the way
    in, which is why only the C++ reader ever failed on such files; the strip is
    repeated here so the two readers cannot disagree about a file either of them
    might see. Fixed-width writers pad with spaces instead.
    """
    text = value.elem_type
    if isinstance(text, bytes):
        text = text.decode("UTF-8", "replace")
    return text.strip("\x00 \t\r\n").upper()


# Exodus numbers an element's sides in its own order, which is NOT
# ``detail/cell_faces.hpp``'s. This is the Python twin of ``exo_face_index`` in
# ``src/cpp/src/formats/exodus.cpp`` — KEEP THE TWO IN SYNC. Each entry is the
# meshio++ facet index whose corner-node set equals that Exodus side's; the
# derivations are spelled out on the C++ side.
_EXODUS_SIDE_TO_FACET = {
    "tetra": (0, 1, 2, 3),
    "hexahedron": (2, 1, 3, 0, 4, 5),
    "wedge": (2, 3, 4, 0, 1),
    "pyramid": (1, 2, 3, 4, 0),
    # 2-D elements: Exodus walks the edges 1-2, 2-3, ... in the same order
    # ``detail/cell_edges.hpp`` does, so the mapping is the identity.
    "triangle": (0, 1, 2),
    "quad": (0, 1, 2, 3),
}

# Higher-order variants share their linear base's facet ordering.
_EXODUS_FACET_BASE = {
    "tetra4": "tetra",
    "tetra10": "tetra",
    "tetra14": "tetra",
    "hexahedron20": "hexahedron",
    "hexahedron27": "hexahedron",
    "wedge15": "wedge",
    "wedge18": "wedge",
    "pyramid13": "pyramid",
    "pyramid14": "pyramid",
    "triangle6": "triangle",
    "triangle7": "triangle",
    "quad8": "quad",
    "quad9": "quad",
}


def exodus_face_index(cell_type, exodus_side):
    """Map a 1-based Exodus side number to a meshio++ local facet index.

    Returns ``-1`` when the pair has no mapping, which the caller skips rather
    than storing a facet pointing at the wrong face.
    """
    base = _EXODUS_FACET_BASE.get(cell_type, cell_type)
    table = _EXODUS_SIDE_TO_FACET.get(base)
    if table is None or exodus_side < 1 or exodus_side > len(table):
        return -1
    return table[exodus_side - 1]


def _group_name(names, ids, index, prefix):
    """The name for set/block ``index``, or a stable synthetic one.

    SEACAS writes blank names for unnamed groups, but a group with no name is
    still a group — dropping it would lose the only handle a consumer has on it.
    """
    if index < len(names) and names[index]:
        return names[index]
    gid = ids[index] if index < len(ids) else index + 1
    return f"{prefix} {int(gid)}"


def _resolve_time_step(time_step, num_steps):
    """Resolve ``time_step`` against an actual step count.

    ``0`` is the first step (the historical behaviour); negative counts from the
    end. Out of range is an error naming the available count, never a silent
    clamp — quietly returning step 0 when step 7 was asked for is exactly the
    failure this option exists to remove. Twin of
    ``ReadOptions::ResolveTimeStep``.
    """
    if num_steps == 0:
        if time_step in (0, -1):
            return 0
        raise ReadError(
            f"meshio++: time step {time_step} requested, "
            "but this file carries no time steps"
        )
    resolved = num_steps + time_step if time_step < 0 else time_step
    if resolved < 0 or resolved >= num_steps:
        raise ReadError(
            f"meshio++: time step {time_step} is out of range: this file has "
            f"{num_steps} step{'' if num_steps == 1 else 's'}"
        )
    return resolved


def read(filename, time_step=0, piece=None):
    """An Exodus file, or a Nemesis family (``mesh.e.4.0`` names all four
    members, ``piece`` one of them) merged by its number maps."""
    from .._files import is_buffer, nemesis_family

    family = [] if is_buffer(filename, "r") else nemesis_family(filename)
    if not family:
        return _read_one(filename, time_step)
    if piece is not None:
        index = piece + len(family) if piece < 0 else piece
        if not 0 <= index < len(family):
            raise ReadError(
                f"Exodus: piece {piece} is out of range; the family has "
                f"{len(family)} member(s)"
            )
        return _read_one(family[index], time_step)
    from .._merge_by_global_id import merge_by_global_id

    pieces = [_read_one(member, time_step) for member in family]
    mesh = merge_by_global_id(pieces, "Exodus")
    mesh.info = list(getattr(pieces[0], "info", None) or [])
    mesh.qa_records = getattr(pieces[0], "qa_records", [])
    mesh.exodus_assemblies = getattr(pieces[0], "exodus_assemblies", [])
    mesh.time_values = getattr(pieces[0], "time_values", [])
    return mesh


def _open(filename):
    try:
        return open_netcdf(filename)
    except FileNotFoundError:
        raise
    except OSError as exc:
        raise ReadError(f"Exodus: cannot open '{filename}': {exc}") from None


def _read_one(filename, time_step=0):  # noqa: C901
    with _open(filename) as nc:
        # assert nc.version == np.float32(5.1)
        # assert nc.api_version == np.float32(5.1)
        # assert nc.floating_point_word_size == 8

        # assert b''.join(nc.variables['coor_names'][0]) == b'X'
        # assert b''.join(nc.variables['coor_names'][1]) == b'Y'
        # assert b''.join(nc.variables['coor_names'][2]) == b'Z'

        points = np.zeros((len(nc.dimensions["num_nodes"]), 3))
        # Our own files: the points' dimension and type are the variables'.
        exact_points = (
            EXACT_POINTS in nc.ncattrs() and int(nc.getncattr(EXACT_POINTS)) == 1
        )
        axes = {}
        point_arrays, cell_arrays = [], []
        point_data_names = []
        number_maps = {}  # node_num_map / elem_num_map, the global ids
        cell_data_names = []
        global_names = []
        set_var_names = {}  # 'nset' / 'sset' -> variable names
        set_var_values = {}  # (kind, variable, set) -> values, 1-based indices
        global_values = np.zeros(0)
        pd = {}
        cd = {}
        cells = []
        ns_names = []
        eb_names = []
        ss_names = []
        eb_ids = []
        ns_ids = []
        ss_ids = []
        raw_assemblies = []
        ns = []
        side_elems = {}
        side_sides = {}
        info = []
        qa_records = []
        # Per-element attributes, keyed by the block number `connect{k}` uses.
        # `block_keys` runs parallel to `cells`, since the two are collected in
        # netCDF variable order rather than by block number.
        attribs = {}
        attrib_names = {}
        block_keys = []
        # NSIDED / NFACED: node or face counts per element, face ids per element,
        # and the face blocks' node counts and node ids.
        ragged_counts = {}
        ragged_faces = {}
        face_counts = {}
        face_nodes = {}

        # Resolve the requested step up front, so an out-of-range request fails
        # before any heavy array is sliced rather than midway through.
        time_values = (
            np.asarray(nc.variables["time_whole"][:]).ravel()
            if "time_whole" in nc.variables
            else np.zeros(0)
        )
        step = _resolve_time_step(time_step, len(time_values))

        def _slice_step(value, key):
            # `time_whole` and a `vals_*` array can legitimately disagree on
            # length (a writer that died mid-step leaves a short array), so the
            # resolved step is re-checked against the array actually sliced.
            if step >= len(value):
                raise ReadError(
                    f"Exodus: time step {step} is out of range for '{key}', "
                    f"which has {len(value)} step{'' if len(value) == 1 else 's'}"
                )
            return value[step]

        for key, value in nc.variables.items():
            if key == "info_records":
                value.set_auto_mask(False)
                for c in value[:]:
                    try:
                        info += [b"".join(c).decode("UTF-8")]
                    except UnicodeDecodeError:
                        # https://github.com/nschloe/meshio/issues/983
                        pass
            elif key == "qa_records":
                # (num_qa_rec, four, len_string): their own side slot, so a
                # round trip does not grow `info`.
                value.set_auto_mask(False)
                for val in value:
                    qa_records.append(
                        [
                            b"".join(c).decode("UTF-8", "replace").rstrip("\x00")
                            for c in val[:]
                        ]
                    )
            elif _block_suffix(key, "attrib_name") is not None:
                # Tested before "attrib", which is its prefix.
                value.set_auto_mask(False)
                attrib_names[_block_suffix(key, "attrib_name")] = [
                    b"".join(c).decode("UTF-8").rstrip("\x00") for c in value[:]
                ]
            elif _block_suffix(key, "attrib") is not None:
                value.set_auto_mask(False)
                arr = np.asarray(value[:], dtype=np.float64)
                attribs[_block_suffix(key, "attrib")] = (
                    arr.reshape(-1, 1) if arr.ndim == 1 else arr
                )
            elif key[:8] == "ebepecnt":
                # elements' node counts (NSIDED) or face counts (NFACED)
                value.set_auto_mask(False)
                ragged_counts[_block_suffix(key, "ebepecnt") or 1] = np.asarray(
                    value[:], dtype=np.int64
                )
            elif key[:7] == "facconn" and "connect" + key[7:] in nc.variables:
                pass  # the faces of ordinary elements, which their nodes give
            elif key[:7] == "facconn":
                # NFACED element block: the face ids of every element
                value.set_auto_mask(False)
                k = _block_suffix(key, "facconn") or 1
                ragged_faces[k] = np.asarray(value[:], dtype=np.int64).ravel() - 1
                block_keys.append(k)
                cells.append(("polyhedron", ("nfaced", k)))
            elif key[:8] == "fbepecnt":
                value.set_auto_mask(False)
                face_counts[_block_suffix(key, "fbepecnt") or 1] = np.asarray(
                    value[:], dtype=np.int64
                )
            elif key[:6] == "fbconn":
                # face block: the node ids of every face
                value.set_auto_mask(False)
                k = _block_suffix(key, "fbconn") or 1
                nodes = np.asarray(value[:], dtype=np.int64)
                if nodes.ndim == 2:
                    # (faces, nodes per face): a face block of one shape, which
                    # has no fbepecnt
                    face_counts.setdefault(k, np.full(len(nodes), nodes.shape[1]))
                face_nodes[k] = nodes.ravel() - 1
            elif key[:7] == "connect" and _elem_type(value) == "NSIDED":
                value.set_auto_mask(False)
                k = int(key[7:] or 1)
                block_keys.append(k)
                cells.append(
                    ("polygon", ("nsided", k, np.asarray(value[:]).ravel() - 1))
                )
            elif key[:7] == "connect":
                elem_type = _elem_type(value)
                meshio_type = _cell_type_of(
                    elem_type, value.shape[1] if value.ndim == 2 else 1
                )
                if meshio_type is None:
                    raise ReadError(f"Exodus: unknown element type {elem_type}")
                block_keys.append(int(key[7:] or 1))
                # Exodus's quadratic solids list their nodes in SEACAS's order,
                # the "exodus" entries of the node-ordering registry.
                conn = value[:] - 1
                cells.append(
                    (meshio_type, _node_order.to_meshio("exodus", meshio_type, conn))
                )
            elif key in ("node_num_map", "elem_num_map"):
                value.set_auto_mask(False)
                number_maps[key] = np.asarray(value[:], dtype=np.int64).ravel()
            elif key == "coord":
                points = nc.variables["coord"][:].T
            elif key in ("coordx", "coordy", "coordz") and exact_points:
                axes[key] = np.asarray(value[:])
            elif key == "coordx":
                points[:, 0] = value[:]
            elif key == "coordy":
                points[:, 1] = value[:]
            elif key == "coordz":
                points[:, 2] = value[:]
            elif key in ("name_nset_var", "name_sset_var"):
                value.set_auto_mask(False)
                set_var_names[key[5:9]] = [
                    b"".join(c).decode("UTF-8").rstrip("\x00") for c in value[:]
                ]
            elif re.fullmatch(r"vals_[ns]set_var\d+[ns]s\d+", key):
                m = re.fullmatch(r"vals_([ns])set_var(\d+)[ns]s(\d+)", key)
                value.set_auto_mask(False)
                set_var_values[(m.group(1), int(m.group(2)), int(m.group(3)))] = (
                    np.asarray(_slice_step(value, key))
                )
            elif key == "name_glo_var":
                value.set_auto_mask(False)
                global_names = [
                    b"".join(c).decode("UTF-8").rstrip("\x00") for c in value[:]
                ]
            elif key == "vals_glo_var":
                value.set_auto_mask(False)
                global_values = np.asarray(_slice_step(value, key), dtype=np.float64)
            elif key == "name_nod_var":
                value.set_auto_mask(False)
                point_data_names = [b"".join(c).decode("UTF-8") for c in value[:]]
                point_arrays = _split_arrays(value, point_data_names)
            elif key[:12] == "vals_nod_var":
                idx = 0 if len(key) == 12 else int(key[12:]) - 1
                value.set_auto_mask(False)
                values = _slice_step(value, key)
                if len(key) == 12 and values.ndim == 2:
                    # The classic layout of the Exodus II 2.x API, one variable for
                    # them all: vals_nod_var(time_step, num_nod_var, num_nodes).
                    pd.update(enumerate(values))
                else:
                    pd[idx] = values
            elif key == "name_elem_var":
                value.set_auto_mask(False)
                cell_data_names = [b"".join(c).decode("UTF-8") for c in value[:]]
                cell_arrays = _split_arrays(value, cell_data_names)
            elif key[:13] == "vals_elem_var":
                # eb: element block
                m = re.match("vals_elem_var(\\d+)?(?:eb(\\d+))?", key)
                idx = 0 if m.group(1) is None else int(m.group(1)) - 1
                block = 0 if m.group(2) is None else int(m.group(2)) - 1

                value.set_auto_mask(False)
                if idx not in cd:
                    cd[idx] = {}
                cd[idx][block] = _slice_step(value, key)
            elif key.startswith("assembly_entity"):
                # An assembly: its members' ids and `_id`, `_type`, `_name`.
                attrs = {a: value.getncattr(a) for a in value.ncattrs()}
                name = attrs.get("_name", "")
                if isinstance(name, bytes):
                    name = name.decode("utf-8", "replace")
                raw_assemblies.append(
                    (
                        str(name).split("\0", 1)[0],
                        int(np.asarray(attrs.get("_id", 0)).ravel()[0]),
                        int(np.asarray(attrs.get("_type", 1)).ravel()[0]),
                        np.asarray(value[:]).ravel().astype(np.int64).tolist(),
                    )
                )
            elif key == "ns_names":
                value.set_auto_mask(False)
                ns_names = [b"".join(c).decode("UTF-8") for c in value[:]]
            elif key == "eb_names":
                value.set_auto_mask(False)
                eb_names = [b"".join(c).decode("UTF-8") for c in value[:]]
            elif key == "ss_names":
                value.set_auto_mask(False)
                ss_names = [b"".join(c).decode("UTF-8") for c in value[:]]
            elif key == "eb_prop1":
                eb_ids = np.asarray(value[:]).ravel().tolist()
            elif key == "ns_prop1":
                ns_ids = np.asarray(value[:]).ravel().tolist()
            elif key == "ss_prop1":
                ss_ids = np.asarray(value[:]).ravel().tolist()
            elif key.startswith("node_ns"):  # Expected keys: node_ns1, node_ns2
                ns.append(np.asarray(value[:]) - 1)  # Exodus is 1-based
            elif key.startswith("elem_ss"):  # side set: owning element ids
                side_elems[int(key[7:] or 1)] = np.asarray(value[:])
            elif key.startswith("side_ss"):  # side set: Exodus side numbers
                side_sides[int(key[7:] or 1)] = np.asarray(value[:])

        # Blocks in the file's own order, whatever that of its variables.
        order = sorted(range(len(cells)), key=block_keys.__getitem__)
        cells, block_keys, block_rows = _resolve_ragged_blocks(
            [cells[k] for k in order],
            [block_keys[k] for k in order],
            ragged_counts,
            ragged_faces,
            face_counts,
            face_nodes,
        )
        elements = _element_order([len(c[1]) for c in cells], block_keys, block_rows)

        if axes:
            points = np.column_stack([axes[k] for k in sorted(axes)])

        for k, name in enumerate(point_data_names):
            if k not in pd:
                raise ReadError(f"Exodus: no values for the nodal variable '{name}'")

        # The arrays this library split itself first, each as it was.
        point_data = {}
        joined = set()
        for first, count, trailing, name in point_arrays:
            joined.update(range(first, first + count))
            point_data[name] = np.column_stack(
                [pd[k] for k in range(first, first + count)]
            ).reshape(-1, *trailing)
        rest = [k for k in range(len(point_data_names)) if k not in joined]
        point_data_names = [point_data_names[k] for k in rest]
        pd = {k: pd[old] for k, old in enumerate(rest)}

        # Check if there are any <name>R, <name>Z tuples or <name>X, <name>Y, <name>Z
        # triplets in the point data. If yes, they belong together.
        single, double, triple = categorize(point_data_names)
        for name, idx in single:
            point_data[name] = pd[idx]
        for name, idx0, idx1 in double:
            point_data[name] = np.column_stack([pd[idx0], pd[idx1]])
        for name, idx0, idx1, idx2 in triple:
            point_data[name] = np.column_stack([pd[idx0], pd[idx1], pd[idx2]])

        cell_trailing = {}
        for first, count, trailing, name in cell_arrays:
            span = range(first, first + count)
            if not all(k in cd for k in span):
                continue
            blocks = set.intersection(*(set(cd[k]) for k in span))
            stacked = {b: np.column_stack([cd[k][b] for k in span]) for b in blocks}
            if not stacked:
                continue
            for k in span:
                del cd[k]
            cd[first], cell_data_names[first] = stacked, name
            cell_trailing[first] = trailing

        cell_data = {}
        for k, name in enumerate(cell_data_names):
            if k in cd:
                cell_data[name] = _element_variable(
                    name, cd[k], [len(c[1]) for c in cells], block_keys, block_rows
                )
                if k in cell_trailing:
                    cell_data[name] = [
                        a.reshape(len(a), *cell_trailing[k]) for a in cell_data[name]
                    ]

        cell_data.update(
            _attributes_to_cell_data(
                [len(cell) for _, cell in cells],
                block_keys,
                block_rows,
                attribs,
                attrib_names,
            )
        )

    # The number maps as the global ids of doc/ghosts.md: `global:node_id` per point,
    # `global:cell_id` per cell (block-major, as `elem_num_map` is). An identity map is
    # not kept. Twin of the C++ reader's block.
    node_ids = _number_map(number_maps.get("node_num_map"), len(points))
    if node_ids is not None:
        point_data[_ghosts.GLOBAL_NODE_ID] = node_ids
    cell_ids = _number_map(
        number_maps.get("elem_num_map"), sum(len(c[1]) for c in cells)
    )
    if cell_ids is not None:
        cell_ids = cell_ids[elements]
        cell_data[_ghosts.GLOBAL_CELL_ID] = np.split(
            cell_ids, np.cumsum([len(c[1]) for c in cells])[:-1]
        )

    field_data = {}
    # The time of the step actually returned, so the writer's
    # `field_data["exodus:time"]` closes into a round trip rather than being
    # write-only. `read_metadata` still owns the *whole* list of steps (below) --
    # this is the one value this mesh is a snapshot at. Twin of the identical
    # block at the end of the C++ reader.
    if step < len(time_values):
        field_data["exodus:time"] = np.array([float(time_values[step])])
    # Set variables: a value per node (or side) of a set, in the set's own order,
    # under the set's name as the regions use it.
    for (kind, var, set_no), values in sorted(set_var_values.items()):
        label = "nset" if kind == "n" else "sset"
        names = set_var_names.get(label, [])
        set_names, set_ids, prefix = (
            (ns_names, ns_ids, "Nodeset")
            if kind == "n"
            else (ss_names, ss_ids, "Sideset")
        )
        if var - 1 < len(names) and set_no >= 1:
            set_name = _group_name(set_names, set_ids, set_no - 1, prefix)
            field_data[f"exodus:{label}:{set_name}:{names[var - 1]}"] = values
    # Global variables (MOOSE's postprocessor values): one scalar each.
    for name, value in zip(global_names, global_values.ravel()):
        field_data[f"exodus:global:{name}"] = np.array([float(value)])

    mesh = Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=field_data,
        info=info,
    )
    # Attached after construction rather than passed as `regions=`, so
    # `block_bases` sees real CellBlocks and the global block-major numbering
    # comes from its one owner instead of being re-derived from raw tuples.
    # `point_sets` is a write-through view over these, so it needs no separate
    # argument -- and passing both would have the set setter wipe the regions.
    mesh.regions = _build_regions(
        mesh.cells,
        eb_names,
        eb_ids,
        ns_names,
        ns_ids,
        ns,
        ss_names,
        ss_ids,
        side_elems,
        side_sides,
        len(mesh.points),
        block_keys,
        elements,
    )
    # Side channel like `.regions`/`.info`: `read_metadata`'s generic
    # (no-native-core) fallback builds its summary from an already-read Mesh
    # and has nowhere else to learn the file's full time-series -- the
    # returned mesh itself only ever holds the one requested step.
    mesh.time_values = [float(v) for v in time_values]
    # Like `info`, a side channel the writers return to the file.
    mesh.qa_records = qa_records
    mesh.exodus_assemblies = _resolve_assemblies(
        raw_assemblies, eb_names, eb_ids, ns_names, ns_ids, ss_names, ss_ids
    )
    _add_assembly_regions(mesh, mesh.exodus_assemblies)
    return mesh


def _resolve_assemblies(raw, eb_names, eb_ids, ns_names, ns_ids, ss_names, ss_ids):
    """Assemblies with their members as the names of the regions the reader makes
    of them. Twin of ``exo_resolve_assemblies``."""

    def label(name, aid):
        return name or f"Assembly {aid}"

    out, dropped = [], 0
    tables = {
        1: (eb_ids, eb_names, "Block"),
        2: (ns_ids, ns_names, "Nodeset"),
        3: (ss_ids, ss_names, "Sideset"),
    }
    for name, aid, kind, members in raw:
        names = []
        for mid in members:
            found = ""
            if kind in tables:
                ids, labels, prefix = tables[kind]
                for k, i in enumerate(ids):
                    if int(i) == mid:
                        found = _group_name(labels, ids, k, prefix)
                        break
            elif kind == 16:
                for other in raw:
                    if other[1] == mid:
                        found = label(other[0], other[1])
            if found:
                names.append(found)
            else:
                dropped += 1
        out.append(
            {"name": label(name, aid), "id": aid, "type": kind, "members": names}
        )
    if dropped:
        warn(
            f"Exodus: {dropped} assembly member(s) name an entity the file does not "
            "define; dropped"
        )
    return sorted(out, key=lambda a: a["id"])


def _assembly_paths(assemblies):
    """Each assembly's ``/`` path (roadmap 8.5): its name below the first assembly
    listing it as a member, up to an assembly no other lists. A cycle stops at the
    assembly met twice. Twin of ``exo_assembly_paths``."""
    parent = {}
    for a in assemblies:
        if a["type"] == 16:
            for m in a["members"]:
                if m != a["name"]:
                    parent.setdefault(m, a["name"])
    out = []
    for a in assemblies:
        chain = [a["name"]]
        up = parent.get(a["name"])
        while up is not None and up not in chain:
            chain.append(up)
            up = parent.get(up)
        out.append("/".join(reversed(chain)))
    return out


def _add_assembly_regions(mesh, assemblies):
    """The assemblies as regions named by their path (roadmap 8.5): the union of
    the member blocks' cells, sets' points or sides, a nested assembly's members
    included. An assembly with no member, or with members of more than one kind,
    is an empty node of the region tree (``meshio:tree``). Twin of
    ``exo_add_assembly_regions``."""
    from .._regions import Region

    if not assemblies:
        return
    paths = _assembly_paths(assemblies)
    kinds = {1: "cell", 2: "point", 3: "side"}
    regions = list(mesh.regions)
    by_key = {(r.name, r.kind): r for r in regions}

    def gather(a, out, depth):
        if depth > len(assemblies):
            return  # a cycle
        for m in a["members"]:
            if a["type"] == 16:
                for child in assemblies:
                    if child["name"] == m and child is not a:
                        gather(child, out, depth + 1)
                continue
            kind = kinds.get(a["type"])
            region = by_key.get((m, kind)) if kind else None
            if region is None:
                continue
            out["kind"] = kind if out["kind"] in (None, kind) else "mixed"
            out["entries"].append(np.asarray(region.entries, dtype=np.int64))

    empty, added = [], []
    for a, path in zip(assemblies, paths):
        out = {"kind": None, "entries": []}
        gather(a, out, 0)
        kind = out["kind"]
        if kind in (None, "mixed") or not sum(len(e) for e in out["entries"]):
            empty.append(path)
            continue
        if (path, kind) in by_key:
            continue  # a block or set already has the name
        entries = np.concatenate(out["entries"])
        unique = np.unique(entries, axis=0) if kind == "side" else np.unique(entries)
        added.append(Region(path, kind, unique))

    def holds(name, path):
        return name == path or name.startswith(path + "/")

    # An empty node is implied when a region or another empty node is below it.
    names = [r.name for r in regions + added]
    tree = sorted(
        {
            p
            for p in empty
            if not any(holds(n, p) for n in names)
            and not any(o != p and holds(o, p) for o in empty)
        }
    )
    mesh.regions = regions + added
    if tree:
        mesh.field_data["meshio:tree"] = tree


_TYPE_NAMES = {1: "element block", 2: "node set", 3: "side set", 16: "assembly"}


def _assemblies_for_write(mesh):
    """The mesh's own assemblies, or those its regions describe."""
    piece = getattr(mesh, "_exodus_piece", None)
    if piece is not None:
        return piece.assemblies
    return getattr(mesh, "exodus_assemblies", None) or _assemblies_from_regions(mesh)


def _assemblies_from_regions(mesh):
    """The assemblies the cell regions describe, for a mesh that brings none of its
    own. Twin of ``exo_assemblies_from_regions``, which has the rules."""
    named = {}
    for r in getattr(mesh, "regions", None) or []:
        named.setdefault(r.name, []).append(r)
    bases = np.cumsum([0] + [len(cb.data) for cb in mesh.cells])

    def blocks_of(entries):
        """The blocks a region is made of; none when it holds part of one."""
        out = [
            k
            for k in range(len(mesh.cells))
            if bases[k + 1] > bases[k] and np.isin(bases[k], entries)
        ]
        size = sum(int(bases[k + 1] - bases[k]) for k in out)
        whole = [np.arange(bases[k], bases[k + 1]) for k in out]
        same = size == len(entries) and out
        return out if same and np.array_equal(np.concatenate(whole), entries) else []

    def segments(path):
        return [s for s in path.split("/") if s]

    found, has_name = {}, set()
    for name in sorted(named):
        if len(named[name]) != 1 or named[name][0].kind != "cell":
            continue
        blocks = blocks_of(np.asarray(named[name][0].entries))
        if not blocks:
            continue
        nested = len(segments(name)) > 1
        if len(blocks) > 1 or nested or any(n.startswith(name + "/") for n in named):
            if "/".join(segments(name)) == name:
                found[name] = blocks
        else:
            has_name.add(blocks[0])
    for k in range(len(mesh.cells)):
        over = [p for p, blocks in found.items() if blocks == [k]]
        if over and k not in has_name:
            del found[max(over, key=lambda p: len(segments(p)))]
    if not found:
        return []

    def leaf(path):
        return path.rpartition("/")[2]

    leaves = [leaf(p) for p in found]
    linked, out = set(), []
    for path, blocks in found.items():  # sorted: a parent before what is below it
        below = [p for p in found if p.rpartition("/")[0] == path]
        a = {"name": leaf(path) if path in linked else path, "id": len(out) + 1}
        # a chain of leaves gives the path back only from a root down
        whole_path = path in linked or "/" not in path
        unique = all(leaves.count(leaf(p)) == 1 for p in below)
        if (
            whole_path
            and unique
            and set().union(*(found[p] for p in below)) == {*blocks}
        ):
            linked.update(below)
            a.update(type=16, members=[leaf(p) for p in below])
        else:
            a.update(type=1, members=blocks)
        out.append(a)
    names = _block_names_from_regions(mesh, _assembly_paths(out))
    for a in out:
        if a["type"] == 1:
            a["members"] = [names[k] or f"Block {k}" for k in a["members"]]
    return out


def _write_assemblies(rootgrp, mesh, node_sets, side_sets):
    """``mesh.exodus_assemblies`` as ``assembly_entity<id>`` variables, their members
    mapped to the ids this write gives the blocks and sets. Twin of
    ``exo_put_assemblies``."""
    assemblies = _assemblies_for_write(mesh)
    if not assemblies:
        return
    blocks = _block_names_from_regions(mesh)
    dropped = 0
    for a in assemblies:
        kind = int(a["type"])
        ids = []
        for m in a["members"]:
            found = None
            if kind == 1:
                found = next(
                    (k for k, b in enumerate(blocks) if (b or f"Block {k}") == m), None
                )
            elif kind in (2, 3):
                found = next(
                    (
                        s[1]
                        for s in (node_sets if kind == 2 else side_sets)
                        if s[0] == m
                    ),
                    None,
                )
            elif kind == 16:
                found = next((int(o["id"]) for o in assemblies if o["name"] == m), None)
            if found is None:
                dropped += 1
            else:
                ids.append(int(found))
        if not ids:
            warn(
                f"Exodus: assembly '{a['name']}' has no member this mesh holds; not written"
            )
            continue
        aid = int(a["id"])
        dim = f"num_entity_assembly{aid}"
        rootgrp.createDimension(dim, len(ids))
        var = rootgrp.createVariable(f"assembly_entity{aid}", "i8", (dim,))
        var.setncattr("_id", np.int64(aid))
        var.setncattr("_type", np.int32(kind))
        var.setncattr("_name", str(a["name"]) + "\0")  # with its NUL, as SEACAS
        var.setncattr("_typename", _TYPE_NAMES.get(kind, "unknown") + "\0")
        var[:] = np.asarray(ids, dtype=np.int64)
    if dropped:
        warn(
            f"Exodus: {dropped} assembly member(s) name no block or set of this mesh; "
            "dropped"
        )


def _number_map(values, count):
    """A number map as an int64 array, or None when absent, of the wrong length or
    the identity ``1..count`` (what a file without the map means anyway). Twin of
    ``exo_number_map``."""
    if values is None or count == 0 or len(values) != count:
        return None
    if np.array_equal(values, np.arange(1, count + 1)):
        return None
    return values.astype(np.int64)


def _write_number_maps(rootgrp, mesh):
    """``node_num_map`` from ``global:node_id`` and ``elem_num_map`` from
    ``global:cell_id`` (block-major), each only when the mesh carries one integer per
    point or cell. Twin of ``exo_write_number_map``."""

    def put(name, dim, ids):
        fits = ids.size == 0 or (
            ids.min() >= np.iinfo(np.int32).min and ids.max() <= np.iinfo(np.int32).max
        )
        var = rootgrp.createVariable(name, "i4" if fits else "i8", (dim,))
        if ids.size:
            var[:] = ids

    def integer(a):
        return np.issubdtype(a.dtype, np.integer)

    ids = mesh.point_data.get(_ghosts.GLOBAL_NODE_ID)
    if ids is not None:
        ids = np.asarray(ids)
        if ids.size == len(mesh.points) and integer(ids):
            put("node_num_map", "num_nodes", ids.ravel().astype(np.int64))
    blocks = mesh.cell_data.get(_ghosts.GLOBAL_CELL_ID)
    if blocks is not None and len(blocks) == len(mesh.cells):
        arrays = [np.asarray(b) for b in blocks]
        if all(
            a.size == len(c.data) and integer(a) for a, c in zip(arrays, mesh.cells)
        ):
            flat = (
                np.concatenate([a.ravel() for a in arrays])
                if arrays
                else np.zeros(0, np.int64)
            )
            put("elem_num_map", "num_elem", flat.astype(np.int64))


def _resolve_ragged_blocks(cells, block_keys, counts, faces, face_counts, face_nodes):
    """Turn the ``NSIDED`` / ``NFACED`` placeholders of ``read`` into polygon
    and polyhedron blocks.

    ``NSIDED``: ``connect{k}`` holds every element's nodes back to back and
    ``ebepecnt{k}`` how many each has. ``NFACED``: ``facconn{k}`` holds every
    element's face ids and ``ebepecnt{k}`` how many each has; the faces are the
    rows of the face blocks (``fbconn{j}``, ``fbepecnt{j}``) numbered through
    them in block order. Polyhedra are grouped by node count into
    ``polyhedron<N>`` blocks, in first-seen order; the third value returned says
    which elements of its file block each mesh block holds (``None``: all, in
    order).
    """
    if not any(isinstance(d, tuple) for _, d in cells):
        return cells, block_keys, [None] * len(cells)
    face_rows = []
    for j in sorted(face_nodes):
        sizes = face_counts.get(j)
        if sizes is None:
            raise ReadError(f"Exodus: face block {j} has no fbepecnt{j}")
        offsets = np.concatenate([[0], np.cumsum(sizes)])
        if offsets[-1] != len(face_nodes[j]):
            raise ReadError(f"Exodus: fbepecnt{j} does not add up to fbconn{j}")
        face_rows += [
            face_nodes[j][offsets[i] : offsets[i + 1]] for i in range(len(sizes))
        ]
    out_cells = []
    out_keys = []
    out_rows = []
    for (cell_type, data), key in zip(cells, block_keys):
        if not isinstance(data, tuple):
            out_cells.append((cell_type, data))
            out_keys.append(key)
            out_rows.append(None)
            continue
        per_element = counts.get(key)
        if per_element is None:
            raise ReadError(f"Exodus: ragged block {key} has no ebepecnt{key}")
        offsets = np.concatenate([[0], np.cumsum(per_element)])
        if data[0] == "nsided":
            flat = data[2]
            if offsets[-1] != len(flat):
                raise ReadError(
                    f"Exodus: ebepecnt{key} does not add up to connect{key}"
                )
            rows = [flat[offsets[i] : offsets[i + 1]] for i in range(len(per_element))]
            out_cells.append(("polygon", rows))
            out_keys.append(key)
            out_rows.append(None)
            continue
        ids = faces[key]
        if offsets[-1] != len(ids):
            raise ReadError(f"Exodus: ebepecnt{key} does not add up to facconn{key}")
        if len(ids) and (ids.min() < 0 or ids.max() >= len(face_rows)):
            raise ReadError(f"Exodus: facconn{key} names a face the file does not have")
        groups = {}
        for i in range(len(per_element)):
            cell = [face_rows[f] for f in ids[offsets[i] : offsets[i + 1]]]
            n = np.unique(np.concatenate(cell)).size if cell else 0
            groups.setdefault(n, []).append((i, cell))
        for n, group in groups.items():
            out_cells.append((f"polyhedron{n}", [cell for _, cell in group]))
            out_keys.append(key)
            out_rows.append(np.array([i for i, _ in group], dtype=np.int64))
    return out_cells, out_keys, out_rows


def _element_order(block_sizes, block_keys, block_rows):
    """The file element of each mesh cell. A block of polyhedra becomes one mesh
    block per node count, so its elements no longer run in mesh order. Twin of
    ``ExoElementOrder``."""
    out, first, at = [], 0, 0
    for b, (n, rows) in enumerate(zip(block_sizes, block_rows)):
        if b == 0 or block_keys[b] != block_keys[b - 1]:
            first = at
        out.append(first + rows if rows is not None else np.arange(at, at + n))
        at += n
    return np.concatenate(out).astype(np.int64) if out else np.zeros(0, dtype=np.int64)


def _element_variable(name, of_block, block_sizes, block_keys, block_rows):
    """An element variable as one array per mesh block, NaN on a block the file has
    no values for (a zero of ``elem_var_tab``)."""
    first = np.asarray(next(iter(of_block.values())))
    out = []
    for n, key, rows in zip(block_sizes, block_keys, block_rows):
        values = of_block.get(key - 1)
        if values is None:
            dtype = first.dtype if first.dtype.kind == "f" else np.float64
            out.append(np.full((n,) + first.shape[1:], np.nan, dtype=dtype))
            continue
        total = sum(m for m, k in zip(block_sizes, block_keys) if k == key)
        if len(values) != total:
            raise ReadError(
                f"Exodus: the values of element variable '{name}' do not fit block {key}"
            )
        out.append(values if rows is None else values[rows])
    if len({a.dtype for a in out}) > 1:
        out = [a.astype(np.float64) for a in out]
    return out


def _attributes_to_cell_data(
    block_sizes, block_keys, block_rows, attribs, attrib_names
):
    """Turn Exodus per-element attributes into ``cell_data`` arrays.

    Twin of ``exo_add_attributes`` in ``src/cpp/src/formats/exodus.cpp`` — KEEP
    THE TWO IN SYNC. ``attrib{k}`` is ``(num_el_in_blk{k}, num_att_in_blk{k})``,
    one column per attribute; ``cell_data`` is the other way round, one entry per
    *name* holding one array per cell block. So the columns are transposed out
    here, and a block that does not carry a given attribute is filled with NaN —
    which is also the signal ``write`` reads back to leave it out again, so a
    file where only some blocks carry an attribute round-trips.

    Values are always float64 (Exodus attributes are floating point by
    definition, and the NaN fill needs somewhere to live).
    """
    if not attribs:
        return {}

    by_name = {}
    for b, key in enumerate(block_keys):
        arr = attribs.get(key)
        if arr is None:
            continue
        names = attrib_names.get(key, [])
        for c in range(arr.shape[1]):
            # An unnamed attribute is still an attribute; naming it by its
            # 1-based column is what lets two blocks agree on which is "first".
            name = names[c] if c < len(names) and names[c] else f"attribute{c + 1}"
            by_name.setdefault(ATTRIBUTE_PREFIX + name, {}).setdefault(b, arr[:, c])

    out = {}
    for name in sorted(by_name):
        columns = by_name[name]
        blocks = []
        for b, n in enumerate(block_sizes):
            values = np.full(n, np.nan)
            column = columns.get(b)
            if column is not None:
                if block_rows[b] is not None:
                    column = column[block_rows[b]]
                m = min(n, len(column))
                values[:m] = column[:m]
            blocks.append(values)
        out[name] = blocks
    return out


def _build_regions(  # noqa: C901
    cells,
    eb_names,
    eb_ids,
    ns_names,
    ns_ids,
    ns,
    ss_names,
    ss_ids,
    side_elems,
    side_sides,
    num_points,
    block_keys,
    elements,
):
    """Turn Exodus element blocks, node sets and side sets into Regions.

    Twin of ``exo_add_regions`` in ``src/cpp/src/formats/exodus.cpp``. Cell/Side
    entries are global block-major cell indices, taken from ``block_bases`` —
    the Python owner of ``detail/cell_index.hpp`` — rather than re-derived.
    """
    from .._regions import Region, block_bases

    bases = block_bases(cells)
    total_cells = int(bases[-1]) if len(bases) else 0
    regions = []

    # Element blocks -> Cell regions, one per file block whatever number of mesh
    # blocks it became. The name and tag come from per-block arrays at the file's
    # own block number (a block without elements has no `connect{k}`), which is
    # what keeps two blocks of the SAME element type distinguishable — exactly
    # what a materials assignment depends on.
    for first, cb in enumerate(cells):
        key = block_keys[first]
        if first > 0 and block_keys[first - 1] == key:
            continue
        last = first + block_keys.count(key)
        b = max(key, 1) - 1
        tag = eb_ids[b] if b < len(eb_ids) else -1
        regions.append(
            Region(
                _group_name(eb_names, eb_ids, b, "Block"),
                "cell",
                np.arange(bases[first], bases[last], dtype=np.int64),
                dim=topological_dimension.get(cb.type, -1),
                tag=tag,
            )
        )

    # Node sets -> Point regions.
    for k, nodes in enumerate(ns):
        nodes = np.asarray(nodes, dtype=np.int64).ravel()
        nodes = nodes[(nodes >= 0) & (nodes < num_points)]
        regions.append(
            Region(
                _group_name(ns_names, ns_ids, k, "Nodeset"),
                "point",
                nodes,
                tag=ns_ids[k] if k < len(ns_ids) else -1,
            )
        )

    # Side sets -> Side regions: (global cell, local facet) pairs. The facet goes
    # through exodus_face_index; an unmappable pair is skipped rather than stored
    # pointing at the wrong face.
    cell_of = np.argsort(elements)  # file element -> mesh cell
    for k, set_id in enumerate(sorted(side_elems)):
        elems = np.asarray(side_elems[set_id], dtype=np.int64).ravel() - 1
        sides = np.asarray(side_sides.get(set_id, []), dtype=np.int64).ravel()
        pairs = []
        for g, side in zip(elems, sides):
            if g < 0 or g >= total_cells:
                continue
            g = cell_of[g]
            b = int(np.searchsorted(bases, g, side="right")) - 1
            if b < 0 or b >= len(cells):
                continue
            facet = exodus_face_index(cells[b].type, int(side))
            if facet < 0:
                continue
            pairs.append((int(g), facet))
        regions.append(
            Region(
                _group_name(ss_names, ss_ids, k, "Sideset"),
                "side",
                np.asarray(pairs, dtype=np.int64).reshape(-1, 2),
                tag=ss_ids[k] if k < len(ss_ids) else -1,
            )
        )

    return regions


def categorize(names):
    # Check if there are any <name>R, <name>Z tuples or <name>X, <name>Y, <name>Z
    # triplets in the point data. If yes, they belong together.
    single = []
    double = []
    triple = []
    is_accounted_for = [False] * len(names)
    k = 0
    while True:
        if k == len(names):
            break
        if is_accounted_for[k]:
            k += 1
            continue
        name = names[k]
        if name[-1] == "X":
            ix = k
            try:
                iy = names.index(name[:-1] + "Y")
            except ValueError:
                iy = None
            try:
                iz = names.index(name[:-1] + "Z")
            except ValueError:
                iz = None
            if iy and iz:
                triple.append((name[:-1], ix, iy, iz))
                is_accounted_for[ix] = True
                is_accounted_for[iy] = True
                is_accounted_for[iz] = True
            else:
                single.append((name, ix))
                is_accounted_for[ix] = True
        elif name[-2:] == "_R":
            ir = k
            try:
                iz = names.index(name[:-2] + "_Z")
            except ValueError:
                iz = None
            if iz:
                double.append((name[:-2], ir, iz))
                is_accounted_for[ir] = True
                is_accounted_for[iz] = True
            else:
                single.append((name, ir))
                is_accounted_for[ir] = True
        else:
            single.append((name, k))
            is_accounted_for[k] = True

        k += 1

    if not all(is_accounted_for):
        raise ReadError()
    return single, double, triple


numpy_to_exodus_dtype = {
    "float32": "f4",
    "float64": "f8",
    "int8": "i1",
    "int16": "i2",
    "int32": "i4",
    "int64": "i8",
    "uint8": "u1",
    "uint16": "u2",
    "uint32": "u4",
    "uint64": "u8",
}


def _block_names_from_regions(mesh, assembly_paths=None):
    """One name per cell block, from the ``Cell`` region covering exactly it.

    The inverse of the reader's element-block half: it gives every ``connect{k}``
    a ``Cell`` region whose entries are the contiguous global range
    ``[base_k, base_k+1)``, named from ``eb_names``. A region matching that range
    exactly is therefore that block's name. A block with no such region gets
    ``""`` — which is what SEACAS itself writes when it has none. Twin of
    ``exo_block_names_from_regions`` in the C++ writer.
    """
    piece = getattr(mesh, "_exodus_piece", None)
    if piece is not None:
        return piece.block_names
    names = ["" for _ in mesh.cells]
    regions = getattr(mesh, "regions", None) or []
    if not regions:
        return names
    # An assembly's region (roadmap 8.5) does not name a block.
    if assembly_paths is None:
        assembly_paths = _assembly_paths(_assemblies_for_write(mesh))
    skip = set(assembly_paths)
    bases = [0]
    for cb in mesh.cells:
        bases.append(bases[-1] + len(cb.data))
    for r in regions:
        if getattr(r, "kind", None) != "cell" or r.name in skip:
            continue
        entries = np.asarray(r.entries).ravel()
        for k in range(len(mesh.cells)):
            n = bases[k + 1] - bases[k]
            if names[k] or n == 0 or entries.size != n:
                continue
            # Entries are canonical (sorted, de-duplicated), so "covers exactly
            # this block" is a first/last check, not a set comparison.
            if entries[0] == bases[k] and entries[-1] == bases[k + 1] - 1:
                names[k] = r.name
    return names


# The attribute of a name variable saying which variables are the components of one
# array: for each, its first variable (0-based), its number of trailing dimensions,
# and those. Twin of the C++ `kExoShapes` and `kExoExactPoints`.
SHAPES = "meshio_shapes"
EXACT_POINTS = "meshio_exact_points"


def _component_suffix(trailing, component):
    """What the name of an array's component ends in: Exodus holds scalars only, and
    names a vector's ``<name>X``, ``<name>Y``, ``<name>Z``."""
    if tuple(trailing) == (3,):
        return "XYZ"[component]
    if all(d == 1 for d in trailing):
        return ""
    return f"_{component + 1}"


def _num_components(shape):
    return int(np.prod(shape[1:], dtype=np.int64)) if len(shape) > 1 else 1


class _Variables:
    """The arrays of one kind (nodal or element) as the variables they become."""

    def __init__(self):
        self.names = []  # by variable
        self.shapes = []  # the `meshio_shapes` attribute
        self.first = [0]  # by array: its first variable

    def add(self, name, shape):
        trailing = [int(d) for d in shape[1:]]
        if trailing:
            self.shapes += [len(self.names), len(trailing), *trailing]
        self.names += [
            name + _component_suffix(trailing, c) for c in range(_num_components(shape))
        ]
        self.first.append(len(self.names))

    def define(self, rootgrp, dim, variable):
        rootgrp.createDimension(dim, len(self.names))
        var = rootgrp.createVariable(variable, "S1", (dim, "len_string"))
        var.set_auto_mask(False)
        if self.shapes:
            var.setncattr(SHAPES, np.asarray(self.shapes, dtype=np.int64))
        for k, name in enumerate(self.names):
            encoded = name.encode("utf-8")
            if encoded:
                var[k, : len(encoded)] = np.frombuffer(encoded, dtype="S1")


def _data_variables(mesh):
    """``(nodal arrays, their variables, element arrays, their variables)``."""
    nodal, element = _Variables(), _Variables()
    nodal_names = sorted(n for n in mesh.point_data if n != _ghosts.GLOBAL_NODE_ID)
    for name in nodal_names:
        nodal.add(name, np.shape(mesh.point_data[name]))
    element_names = []
    is_piece = getattr(mesh, "_exodus_piece", None) is not None
    for name in sorted(mesh.cell_data):
        if name.startswith(ATTRIBUTE_PREFIX) or name == _ghosts.GLOBAL_CELL_ID:
            continue
        if is_piece and name == _ghosts.PARTITION_PART:
            continue
        shapes = [np.shape(a) for a in mesh.cell_data[name]]
        if (
            not shapes
            or len(shapes) != len(mesh.cells)
            or len({_num_components(shape) for shape in shapes}) != 1
        ):
            warn(
                f"Exodus: cell_data '{name}' does not have one shape on every one of "
                f"the {len(mesh.cells)} blocks; not written as an element variable."
            )
            continue
        element_names.append(name)
        element.add(name, shapes[0])
    return nodal_names, nodal, element_names, element


def _write_components(rootgrp, prefix, first, suffix, entries, data):
    """``<prefix><k><suffix>(time_step, entries)`` for each component of ``data``."""
    data = np.asarray(data)
    columns = data.reshape(len(data), -1) if data.size else data
    for c in range(_num_components(data.shape)):
        var = rootgrp.createVariable(
            f"{prefix}{first + c + 1}{suffix}",
            numpy_to_exodus_dtype[data.dtype.name],
            ("time_step", entries),
            fill_value=False,
        )
        if data.size:
            var[0] = columns[:, c]


def _split_arrays(value, names):
    """The arrays ``meshio_shapes`` describes, as ``(first, count, trailing, name)``, or
    none when the attribute does not fit the names (a tool rewrote them)."""
    if SHAPES not in value.ncattrs():
        return []
    v = [int(x) for x in np.atleast_1d(np.asarray(value.getncattr(SHAPES)))]
    out, at, following = [], 0, 0
    while at < len(v):
        if at + 2 > len(v) or not following <= v[at] < len(names):
            return []
        first, ndim = v[at], v[at + 1]
        trailing = v[at + 2 : at + 2 + ndim]
        if ndim < 1 or len(trailing) != ndim or min(trailing) < 1:
            return []
        count = 1
        for extent in trailing:
            count *= extent
        if count > len(names) - first:
            return []
        suffix = _component_suffix(trailing, 0)
        if not names[first].endswith(suffix):
            return []
        name = names[first][: len(names[first]) - len(suffix)]
        if names[first : first + count] != [
            name + _component_suffix(trailing, c) for c in range(count)
        ]:
            return []
        out.append((first, count, trailing, name))
        at, following = at + 2 + ndim, first + count
    return out


def _write_element_variables(rootgrp, mesh, names, variables):
    """Write ordinary ``cell_data`` as Exodus element variables.

    ``name_elem_var`` plus one ``vals_elem_var{j}eb{k}`` per (variable, block),
    with the ``elem_var_tab`` truth table real Exodus readers expect. The
    ``ATTRIBUTE_PREFIX`` arrays are excluded: those are constant-in-time
    per-element *attributes* and already went out as ``attrib{k}``, a different
    Exodus concept — which is exactly why that prefix has to be explicit.

    An array of several values per cell is one variable per component, as Exodus
    has scalars only. Twin of the C++ writer's identical block.
    """
    if not variables.names:
        return
    variables.define(rootgrp, "num_elem_var", "name_elem_var")
    tab = rootgrp.createVariable("elem_var_tab", "i4", ("num_el_blk", "num_elem_var"))
    tab[:, :] = np.ones((len(mesh.cells), len(variables.names)), dtype="i4")
    for j, name in enumerate(names):
        for k, arr in enumerate(mesh.cell_data[name]):
            _write_components(
                rootgrp,
                "vals_elem_var",
                variables.first[j],
                f"eb{k + 1}",
                f"num_el_in_blk{k + 1}",
                arr,
            )


def _write_attributes(rootgrp, mesh):
    """Write ``cell_data`` under ``ATTRIBUTE_PREFIX`` back as ``attrib{k}``.

    Twin of the attribute block in ``write_exodus``. Everything else in
    ``cell_data`` goes out as element variables — see
    ``_write_element_variables``.
    """
    att_names = sorted(n for n in mesh.cell_data if n.startswith(ATTRIBUTE_PREFIX))
    if not att_names:
        return

    for k, cell_block in enumerate(mesh.cells):
        n = len(cell_block.data)
        names, columns = [], []
        for full in att_names:
            values = np.asarray(mesh.cell_data[full][k], dtype=np.float64)
            if values.ndim > 1 and int(np.prod(values.shape[1:])) != 1:
                raise WriteError(
                    f"Exodus: element attribute '{full}' must be scalar "
                    "(one value per element)"
                )
            values = values.reshape(-1)
            # All non-finite means the block never carried this attribute (that
            # NaN is what the reader fills in), so leaving it out is what makes a
            # mixed file round-trip rather than gaining NaN attributes.
            if not np.any(np.isfinite(values)):
                continue
            names.append(full[len(ATTRIBUTE_PREFIX) :])
            columns.append(values)
        if not names:
            continue

        dim_att = f"num_att_in_blk{k + 1}"
        rootgrp.createDimension(dim_att, len(names))
        var = rootgrp.createVariable(
            f"attrib{k + 1}", "f8", (f"num_el_in_blk{k + 1}", dim_att)
        )
        var[:] = np.column_stack(columns) if n else np.zeros((0, len(names)))
        name_var = rootgrp.createVariable(
            f"attrib_name{k + 1}", "S1", (dim_att, "len_string")
        )
        name_var.set_auto_mask(False)
        for i, name in enumerate(names):
            for j, letter in enumerate(name[:33]):
                name_var[i, j] = letter.encode()


def _sets_for_write(mesh, kind):
    """Validate and encode memberships before truncating the destination."""
    from .._regions import block_bases

    # An assembly's region (roadmap 8.5) goes back as the assembly, not as a set.
    skip = set(_assembly_paths(_assemblies_for_write(mesh)))
    regions = sorted(
        (r for r in mesh.regions if r.kind == kind and r.name not in skip),
        key=lambda r: (r.name, r.dim, r.tag),
    )
    ids = set()
    for region in regions:
        if "\0" in region.name:
            raise WriteError("Exodus: set names cannot contain NUL characters")
        if region.tag >= 0:
            if region.tag in ids:
                raise WriteError(f"Exodus: duplicate set id {region.tag}")
            ids.add(region.tag)
    bases = block_bases(mesh.cells)
    sets = []
    next_id = 1
    for region in regions:
        while next_id in ids:
            next_id += 1
        tag = region.tag if region.tag >= 0 else next_id
        ids.add(tag)
        entries = np.asarray(region.entries, dtype=np.int64)
        if kind == "point":
            if np.any(entries < 0) or np.any(entries >= len(mesh.points)):
                raise WriteError(
                    f"Exodus: node set '{region.name}' has an invalid point"
                )
            entities, sides = entries + 1, None
        else:
            entities = entries[:, 0] + 1
            sides = []
            for cell, facet in entries:
                if cell < 0 or cell >= bases[-1]:
                    raise WriteError(
                        f"Exodus: side set '{region.name}' has an invalid cell"
                    )
                block = int(np.searchsorted(bases, cell, side="right")) - 1
                cell_type = mesh.cells[block].type
                base = _EXODUS_FACET_BASE.get(cell_type, cell_type)
                table = _EXODUS_SIDE_TO_FACET.get(base, ())
                if facet not in table:
                    raise WriteError(
                        f"Exodus: side set '{region.name}' has an unsupported facet"
                    )
                sides.append(table.index(facet) + 1)
            sides = np.asarray(sides, dtype=np.int64)
        sets.append((region.name, tag, entities, sides))
    return sets


def _write_sets(rootgrp, sets, side=False):
    if not sets:
        return
    prefix = "ss" if side else "ns"
    dim = "num_side_sets" if side else "num_node_sets"
    rootgrp.createDimension(dim, len(sets))
    ids = rootgrp.createVariable(f"{prefix}_prop1", "i8", (dim,))
    ids.setncattr("name", "ID")
    status = rootgrp.createVariable(f"{prefix}_status", "i4", (dim,))
    names = rootgrp.createVariable(f"{prefix}_names", "S1", (dim, "len_string"))
    names.set_auto_mask(False)
    for k, (name, tag, entities, sides) in enumerate(sets, 1):
        ids[k - 1] = tag
        status[k - 1] = int(len(entities) > 0)
        encoded = name.encode("utf-8")
        names[k - 1, : len(encoded)] = np.frombuffer(encoded, dtype="S1")
        entry_dim = f"num_side_ss{k}" if side else f"num_nod_ns{k}"
        rootgrp.createDimension(entry_dim, len(entities))
        var = rootgrp.createVariable(
            f"elem_ss{k}" if side else f"node_ns{k}", "i8", (entry_dim,)
        )
        if len(entities):
            var[:] = entities
        if side:
            var = rootgrp.createVariable(f"side_ss{k}", "i8", (entry_dim,))
            if len(sides):
                var[:] = sides


def _write_file(filename, mesh, emit_step=True, double_time=False):
    import netCDF4

    node_sets = _sets_for_write(mesh, "point")
    side_sets = _sets_for_write(mesh, "side")
    nodal_names, nodal, element_names, element = (
        _data_variables(mesh) if emit_step else ([], _Variables(), [], _Variables())
    )
    names = [s[0] for s in node_sets + side_sets] + nodal.names + element.names
    string_size = max([33] + [len(n.encode("utf-8")) + 1 for n in names])
    with netCDF4.Dataset(filename, "w") as rootgrp:
        # set global data
        rootgrp.title = "\n".join(_provenance.lines(_provenance.SlotTier.BLOCK))
        rootgrp.version = np.float32(5.1)
        rootgrp.api_version = np.float32(5.1)
        rootgrp.floating_point_word_size = 8
        # The large model of the Exodus library: `coordx`... and one variable per nodal
        # variable. Without it the library looks for the other names.
        rootgrp.file_size = np.int32(1)
        # The points are read back as they were, not as (n, 3) doubles.
        rootgrp.setncattr(EXACT_POINTS, np.int32(1))

        # set dimensions
        total_num_elems = sum(len(c.data) for c in mesh.cells)
        rootgrp.createDimension("num_nodes", len(mesh.points))
        rootgrp.createDimension("num_dim", mesh.points.shape[1])
        rootgrp.createDimension("num_elem", total_num_elems)
        rootgrp.createDimension("num_el_blk", len(mesh.cells))
        rootgrp.createDimension("len_string", string_size)
        rootgrp.createDimension("len_line", 81)
        rootgrp.createDimension("four", 4)
        rootgrp.createDimension("time_step", None)

        # The single time step this writer emits -- a Mesh is one state. Its
        # recorded time comes from `field_data["exodus:time"]` (the
        # `<format>:<thing>` convention) rather than being hard-coded 0, so one
        # frame of a transient solve can be labelled correctly. A genuine
        # multi-step writer is a separate stateful object (the shape
        # `XdmfTimeSeriesWriter` has) and remains a follow-up. Twin of the C++
        # writer's identical block.
        data = rootgrp.createVariable(
            "time_whole", "f8" if double_time else "f4", ("time_step",)
        )
        t = 0.0
        if "exodus:time" in mesh.field_data:
            tv = np.asarray(mesh.field_data["exodus:time"]).ravel()
            if tv.size >= 1:
                t = float(tv[0])
            if tv.size > 1:
                warn(
                    f'Exodus: field_data["exodus:time"] has {tv.size} values but '
                    "this writer emits a single time step; using the first."
                )
        if emit_step:
            data[:] = t

        # points
        coor_names = rootgrp.createVariable(
            "coor_names", "S1", ("num_dim", "len_string")
        )
        coor_names.set_auto_mask(False)
        coor_names[0, 0] = b"X"
        coor_names[1, 0] = b"Y"
        if mesh.points.shape[1] == 3:
            coor_names[2, 0] = b"Z"
        for c, axis in enumerate("xyz"[: mesh.points.shape[1]]):
            data = rootgrp.createVariable(
                f"coord{axis}",
                numpy_to_exodus_dtype[mesh.points.dtype.name],
                ("num_nodes",),
            )
            data[:] = mesh.points[:, c]
        _write_number_maps(rootgrp, mesh)

        # cells
        # ParaView needs eb_prop1 -- some ID. The values don't seem to matter as
        # long as they are different for the for different blocks.
        data = rootgrp.createVariable("eb_prop1", "i4", "num_el_blk")
        for k in range(len(mesh.cells)):
            data[k] = k
        # eb_names, recovered from the Cell regions the reader derives from
        # them -- without this a block name comes back as the reader's synthetic
        # "Block N". Written only when at least one block has a name, so output
        # for a region-less mesh is unchanged. Twin of the C++ writer's
        # `exo_block_names_from_regions`.
        block_names = _block_names_from_regions(mesh)
        if any(block_names):
            names_var = rootgrp.createVariable(
                "eb_names", "S1", ("num_el_blk", "len_string")
            )
            names_var.set_auto_mask(False)
            for k, name in enumerate(block_names):
                for i, ch in enumerate(name[:33]):
                    names_var[k, i] = ch.encode()
        face_blocks = []  # (element block number, per-face node arrays), NFACED
        for k, cell_block in enumerate(mesh.cells):
            dim1 = f"num_el_in_blk{k + 1}"
            if cell_block.type.startswith(("polygon", "polyhedron")):
                _write_ragged_block(rootgrp, k + 1, cell_block, face_blocks)
                continue
            dim2 = f"num_nod_per_el{k + 1}"
            rootgrp.createDimension(dim1, cell_block.data.shape[0])
            rootgrp.createDimension(dim2, cell_block.data.shape[1])
            dtype = numpy_to_exodus_dtype[cell_block.data.dtype.name]
            data = rootgrp.createVariable(f"connect{k + 1}", dtype, (dim1, dim2))
            data.elem_type = meshio_to_exodus_type[cell_block.type]
            # Exodus is 1-based, in SEACAS's node order
            data[:] = (
                _node_order.from_meshio("exodus", cell_block.type, cell_block.data) + 1
            )
        _write_face_blocks(rootgrp, face_blocks)

        _write_attributes(rootgrp, mesh)
        _write_element_variables(rootgrp, mesh, element_names, element)

        # Point data: `name_nod_var` holds the names, `vals_nod_var{1,2,...}` the values.
        if nodal.names:
            nodal.define(rootgrp, "num_nod_var", "name_nod_var")
            for j, name in enumerate(nodal_names):
                _write_components(
                    rootgrp,
                    "vals_nod_var",
                    nodal.first[j],
                    "",
                    "num_nodes",
                    mesh.point_data[name],
                )

        _write_info_records(rootgrp, mesh)
        _write_qa_records(rootgrp, mesh)
        if emit_step:
            _write_globals(rootgrp, mesh)

        _write_sets(rootgrp, node_sets)
        _write_assemblies(rootgrp, mesh, node_sets, side_sets)
        _write_sets(rootgrp, side_sets, side=True)
        if getattr(mesh, "_exodus_piece", None) is not None:
            _write_piece(rootgrp, mesh, mesh._exodus_piece)
        if emit_step:
            _write_set_variables(rootgrp, mesh, node_sets, side_sets)


def _write_ragged_block(rootgrp, number, cell_block, face_blocks):
    """A ``polygon`` block as ``NSIDED`` (``connect`` holding every element's
    nodes, ``ebepecnt`` the count of each), a ``polyhedron`` block as ``NFACED``
    (``facconn`` holding every element's face ids, ``ebepecnt`` the count of
    each; the faces go to a face block of their own, one row per face, so a face
    two cells share is written twice)."""
    n = len(cell_block.data)
    dim_el = f"num_el_in_blk{number}"
    rootgrp.createDimension(dim_el, n)
    if cell_block.type.startswith("polygon"):
        rows = [np.asarray(r, dtype=np.int64) for r in cell_block.data]
        dim_nod = f"num_nod_per_el{number}"
        rootgrp.createDimension(dim_nod, sum(len(r) for r in rows))
        conn = rootgrp.createVariable(f"connect{number}", "i4", (dim_nod,))
        conn.elem_type = "NSIDED"
        conn[:] = (np.concatenate(rows) if rows else np.empty(0, dtype=np.int64)) + 1
        counts = rootgrp.createVariable(f"ebepecnt{number}", "i4", (dim_el,))
        counts[:] = [len(r) for r in rows]
        return
    faces = [[np.asarray(f, dtype=np.int64) for f in cell] for cell in cell_block.data]
    dim_fac = f"num_fac_per_el{number}"
    total = sum(len(c) for c in faces)
    rootgrp.createDimension(dim_fac, total)
    first = sum(len(rows) for _, rows in face_blocks)
    conn = rootgrp.createVariable(f"facconn{number}", "i4", (dim_fac,))
    conn.elem_type = "NFACED"
    conn[:] = np.arange(first, first + total) + 1
    counts = rootgrp.createVariable(f"ebepecnt{number}", "i4", (dim_el,))
    counts[:] = [len(c) for c in faces]
    face_blocks.append((number, [f for cell in faces for f in cell]))


def _write_face_blocks(rootgrp, face_blocks):
    """The face blocks the ``NFACED`` element blocks refer to."""
    if not face_blocks:
        return
    rootgrp.createDimension("num_fa_blk", len(face_blocks))
    rootgrp.createDimension("num_face", sum(len(rows) for _, rows in face_blocks))
    for j, (_, rows) in enumerate(face_blocks, 1):
        dim_fa = f"num_fa_in_blk{j}"
        dim_nod = f"num_nod_per_fa{j}"
        rootgrp.createDimension(dim_fa, len(rows))
        rootgrp.createDimension(dim_nod, sum(len(r) for r in rows))
        conn = rootgrp.createVariable(f"fbconn{j}", "i4", (dim_nod,))
        conn.elem_type = "NSIDED"
        conn[:] = (np.concatenate(rows) if rows else np.empty(0, dtype=np.int64)) + 1
        counts = rootgrp.createVariable(f"fbepecnt{j}", "i4", (dim_fa,))
        counts[:] = [len(r) for r in rows]


def _write_info_records(rootgrp, mesh):
    """``mesh.info`` as ``info_records`` (80 characters each, as Exodus has them), so
    ``ncdump -h`` and Exodus' own tools show the producing code's notes."""
    records = [str(r) for r in getattr(mesh, "info", None) or []]
    if not records:
        return
    rootgrp.createDimension("num_info", len(records))
    var = rootgrp.createVariable("info_records", "S1", ("num_info", "len_line"))
    var.set_auto_mask(False)
    for k, record in enumerate(records):
        encoded = record.encode("utf-8")[:80]
        var[k, : len(encoded)] = np.frombuffer(encoded, dtype="S1")


def _write_qa_records(rootgrp, mesh):
    """``mesh.qa_records`` (``[code, version, date, time]`` each, as the reader
    returns them) as ``qa_records``, each string cut to 32 bytes; no record of
    meshio++'s own is added. Twin of ``exo_write_records``."""
    records = getattr(mesh, "qa_records", None) or []
    if not records:
        return
    width = min(32, len(rootgrp.dimensions["len_string"]) - 1)
    rootgrp.createDimension("num_qa_rec", len(records))
    var = rootgrp.createVariable(
        "qa_records", "S1", ("num_qa_rec", "four", "len_string")
    )
    var.set_auto_mask(False)
    for k, record in enumerate(records):
        fields = [str(v) for v in record]
        if len(fields) != 4:
            raise WriteError(
                "Exodus: a QA record holds four strings (code, version, date, time)"
            )
        for c, field in enumerate(fields):
            encoded = field.encode("utf-8")[:width]
            if encoded:
                var[k, c, : len(encoded)] = np.frombuffer(encoded, dtype="S1")


def _write_set_variables(rootgrp, mesh, node_sets, side_sets):
    """``field_data["exodus:nset:<set>:<name>"]`` (and ``sset``) as set variables."""
    for label, letter, sets in (("nset", "n", node_sets), ("sset", "s", side_sets)):
        prefix = f"exodus:{label}:"
        index = {s[0]: k for k, s in enumerate(sets, 1)}
        entries = []  # (set number, variable name, values)
        for key, value in sorted(mesh.field_data.items()):
            if not key.startswith(prefix):
                continue
            set_name, _, var = key[len(prefix) :].rpartition(":")
            values = np.asarray(value, dtype=np.float64).ravel()
            k = index.get(set_name)
            if k is None or not var or len(values) != len(sets[k - 1][2]):
                warn(
                    f"Exodus: field_data '{key}' does not match a set of that name "
                    "and size; dropped"
                )
                continue
            entries.append((k, var, values))
        if not entries:
            continue
        var_names = sorted({var for _, var, _ in entries})
        dim = f"num_{label}_var"
        rootgrp.createDimension(dim, len(var_names))
        names = rootgrp.createVariable(f"name_{label}_var", "S1", (dim, "len_string"))
        names.set_auto_mask(False)
        for v, name in enumerate(var_names):
            for i, ch in enumerate(name[:33]):
                names[v, i] = ch.encode()
        for k, var, values in entries:
            v = var_names.index(var) + 1
            entry_dim = f"num_side_ss{k}" if letter == "s" else f"num_nod_ns{k}"
            out = rootgrp.createVariable(
                f"vals_{label}_var{v}{letter}s{k}",
                "f8",
                ("time_step", entry_dim),
                fill_value=False,
            )
            out[0] = values


def _write_globals(rootgrp, mesh):
    """``field_data["exodus:global:<name>"]`` scalars as global variables."""
    prefix = "exodus:global:"
    globals_ = [
        (name[len(prefix) :], float(np.asarray(value).ravel()[0]))
        for name, value in sorted(mesh.field_data.items())
        if name.startswith(prefix)
        and len(name) > len(prefix)
        and np.asarray(value).size == 1
    ]
    if not globals_:
        return
    rootgrp.createDimension("num_glo_var", len(globals_))
    names = rootgrp.createVariable("name_glo_var", "S1", ("num_glo_var", "len_string"))
    names.set_auto_mask(False)
    for k, (name, _) in enumerate(globals_):
        for i, letter in enumerate(name[:33]):
            names[k, i] = letter.encode()
    values = rootgrp.createVariable(
        "vals_glo_var", "f8", ("time_step", "num_glo_var"), fill_value=False
    )
    values[0] = [v for _, v in globals_]


class _Piece:
    """What a member of a Nemesis family says besides its own mesh. Twin of ``ExoPiece``."""

    def __init__(self, mesh, assemblies, block_names, node_sets, side_sets, count):
        self.assemblies = assemblies
        self.block_names = block_names
        # The whole mesh's counts.
        self.num_nodes = len(mesh.points)
        self.block_sizes = [len(c.data) for c in mesh.cells]
        self.node_sets = [(s[1], len(s[2])) for s in node_sets]
        self.side_sets = [(s[1], len(s[2])) for s in side_sets]
        self.count = count
        # Local 1-based numbers: the nodes no other piece has and the others, the
        # elements with no side on another piece and the others.
        self.internal_nodes, self.border_nodes = [], []
        self.internal_elems, self.border_elems = [], []
        # By neighbouring piece, what is shared with it, in the order both have it.
        self.node_maps, self.elem_maps = {}, {}


def _write_piece(rootgrp, mesh, piece):
    """The Nemesis part of a family's member, as SEACAS's ``decomp`` lays it out. Twin
    of ``exo_put_piece``."""

    def ints(name, dim, values):
        values = np.asarray(values, dtype=np.int64)
        fits = values.size == 0 or np.abs(values).max() <= np.iinfo(np.int32).max
        rootgrp.createVariable(name, "i4" if fits else "i8", (dim,))[:] = values

    rootgrp.nemesis_file_version = np.float32(2.6)
    rootgrp.nemesis_api_version = np.float32(2.6)
    rootgrp.createDimension("num_nodes_global", piece.num_nodes)
    rootgrp.createDimension("num_elems_global", sum(piece.block_sizes))
    rootgrp.createDimension("num_processors", piece.count)
    rootgrp.createDimension("num_procs_file", 1)
    rootgrp.createVariable("nem_ftype", "i4", ())[...] = 0

    rootgrp.createDimension("num_el_blk_global", len(piece.block_sizes))
    ints("el_blk_ids_global", "num_el_blk_global", range(len(piece.block_sizes)))
    ints("el_blk_cnt_global", "num_el_blk_global", piece.block_sizes)
    ints("eb_status", "num_el_blk", [int(len(c.data) > 0) for c in mesh.cells])
    for sets, prefix, entries in (
        (piece.node_sets, "ns", "node"),
        (piece.side_sets, "ss", "side"),
    ):
        if sets:
            dim = f"num_{prefix}_global"
            rootgrp.createDimension(dim, len(sets))
            ints(f"{prefix}_ids_global", dim, [tag for tag, _ in sets])
            ints(f"{prefix}_{entries}_cnt_global", dim, [n for _, n in sets])
            ints(f"{prefix}_df_cnt_global", dim, [0] * len(sets))

    for status, dim, name, values in (
        ("int_n_stat", "num_int_node", "node_mapi", piece.internal_nodes),
        ("bor_n_stat", "num_bor_node", "node_mapb", piece.border_nodes),
        ("ext_n_stat", "num_ext_node", "node_mape", []),
        ("int_e_stat", "num_int_elem", "elem_mapi", piece.internal_elems),
        ("bor_e_stat", "num_bor_elem", "elem_mapb", piece.border_elems),
    ):
        ints(status, "num_procs_file", [int(len(values) > 0)])
        if len(values):
            rootgrp.createDimension(dim, len(values))
            ints(name, dim, values)

    # The communication maps, one after another; `*_data_idx` is where each ends.
    for kind, maps, columns in (
        ("n", piece.node_maps, ("nids",)),
        ("e", piece.elem_maps, ("eids", "sids")),
    ):
        if not maps:
            continue
        neighbours = sorted(maps)
        sizes = [len(maps[p]) for p in neighbours]
        dim, count = f"num_{kind}_cmaps", f"{kind}cnt_cmap"
        rootgrp.createDimension(dim, len(maps))
        rootgrp.createDimension(count, sum(sizes))
        ints(f"{kind}_comm_ids", dim, neighbours)
        ints(f"{kind}_comm_stat", dim, [1] * len(maps))
        ints(f"{kind}_comm_data_idx", dim, np.cumsum(sizes))
        rows = np.concatenate(
            [np.reshape(maps[p], (-1, len(columns))) for p in neighbours]
        )
        for c, column in enumerate(columns):
            ints(f"{kind}_comm_{column}", count, rows[:, c])
        ints(f"{kind}_comm_proc", count, np.repeat(neighbours, sizes))


def _family_ids(arrays, count, name):
    """A mesh's global ids, or ``1..n`` when it has none that number its rows apart. Twin
    of ``exo_family_ids``."""
    if arrays is None:
        return np.arange(1, count + 1)
    arrays = [np.asarray(a).ravel() for a in arrays]
    if (
        sum(a.size for a in arrays) == count
        and arrays
        and all(np.issubdtype(a.dtype, np.integer) for a in arrays)
    ):
        ids = np.concatenate(arrays).astype(np.int64)
        if ids.size == 0 or (ids.min() > 0 and len(np.unique(ids)) == ids.size):
            return ids
    warn(
        f"Exodus: '{name}' does not number the {count} entries of the mesh with positive "
        f"integers of their own; the family is numbered 1 to {count}"
    )
    return np.arange(1, count + 1)


def _family_parts(mesh, count):
    """The part of every cell, block-major. Twin of ``exo_family_parts``."""
    blocks = mesh.cell_data[_ghosts.PARTITION_PART]
    if len(blocks) != len(mesh.cells) or any(b is None for b in blocks):
        raise WriteError("Exodus: partition:part must cover every cell block")
    blocks = [np.asarray(b) for b in blocks]
    for b, c in zip(blocks, mesh.cells):
        if b.size != len(c.data) or not np.issubdtype(b.dtype, np.integer):
            raise WriteError("Exodus: partition:part must hold one integer per cell")
    flat = [b.ravel().astype(np.int64) for b in blocks]
    parts = np.concatenate(flat) if flat else np.zeros(0, np.int64)
    bad = parts[(parts < 0) | (parts >= count)]
    if bad.size:
        raise WriteError(
            f"Exodus: partition:part holds {bad[0]}, and the family's name says "
            f"{count} pieces"
        )
    empty = np.flatnonzero(np.bincount(parts, minlength=count) == 0)
    if empty.size:
        raise WriteError(
            f"Exodus: piece {empty[0]} of the {count} of the family's name has no cell"
        )
    return parts


def _shared_sides(mesh, bases, shared):
    """``(cell, side)`` of every side of shared nodes only, grouped by its corners in the
    order both pieces list them."""
    from .._skin import _CELL_FACES
    from .._surface import _CELL_EDGES

    groups = {}
    for b, block in enumerate(mesh.cells):
        base_type = _EXODUS_FACET_BASE.get(block.type, block.type)
        table = _CELL_FACES.get(block.type) or _CELL_EDGES.get(block.type)
        if base_type not in _EXODUS_SIDE_TO_FACET or not table or not len(block.data):
            continue
        for side, facet in enumerate(_EXODUS_SIDE_TO_FACET[base_type], 1):
            _, corners, local = table[facet]
            nodes = np.asarray(block.data)[:, list(local[:corners])]
            for c in np.flatnonzero(shared[nodes].all(axis=1)):
                key = tuple(sorted([-1] * (4 - corners) + nodes[c].tolist()))
                groups.setdefault(key, []).append((bases[b] + int(c), side))
    return [sorted(groups[key]) for key in sorted(groups)]


def _write_family(base, count, mesh):
    """The members of the Nemesis family ``base`` of ``count`` pieces, one per value of
    ``partition:part``. Twin of ``exo_write_family``."""
    from .._crop import _subset_py
    from .._regions import Region, block_bases

    parts = _family_parts(mesh, count)
    if any(isinstance(c.data, list) or np.ndim(c.data) != 2 for c in mesh.cells):
        raise WriteError(
            "Exodus: a family of polygons or polyhedra of different sizes needs the C++ core"
        )
    bases = [int(b) for b in block_bases(mesh.cells)]
    kept = [
        [
            np.flatnonzero(parts[bases[b] : bases[b + 1]] == p)
            for b in range(len(mesh.cells))
        ]
        for p in range(count)
    ]
    num_points = len(mesh.points)
    has = np.zeros((count, num_points), dtype=bool)
    for p in range(count):
        for block, rows in zip(mesh.cells, kept[p]):
            has[p, np.asarray(block.data)[rows]] = True
    owners = has.sum(axis=0)
    if (owners == 0).any():
        warn(
            f"Exodus: {int((owners == 0).sum())} points belong to no cell and so to no "
            "piece; not written"
        )
    ids = mesh.point_data.get(_ghosts.GLOBAL_NODE_ID)
    node_ids = _family_ids(
        None if ids is None else [ids], num_points, _ghosts.GLOBAL_NODE_ID
    )
    cell_ids = _family_ids(
        mesh.cell_data.get(_ghosts.GLOBAL_CELL_ID), len(parts), _ghosts.GLOBAL_CELL_ID
    )
    assemblies = _assemblies_for_write(mesh)
    names = _block_names_from_regions(mesh)
    sets = _sets_for_write(mesh, "point"), _sets_for_write(mesh, "side")
    pieces = [_Piece(mesh, assemblies, names, *sets, count) for _ in range(count)]

    # Every cell's and every node's number in its piece: cells block-major, nodes
    # ascending (what `_subset_py` gives them).
    cell_number = np.zeros(len(parts), dtype=np.int64)
    for p in range(count):
        mine = parts == p
        cell_number[mine] = np.arange(1, mine.sum() + 1)
    node_number = np.cumsum(has, axis=1)
    for p, piece in enumerate(pieces):
        piece.internal_nodes = node_number[p][has[p] & (owners == 1)]
        piece.border_nodes = node_number[p][has[p] & (owners > 1)]
        for q in range(count):
            both = has[p] & has[q]
            if q != p and both.any():
                piece.node_maps[q] = node_number[p][both]
    at_border = np.zeros(len(parts), dtype=bool)
    for group in _shared_sides(mesh, bases, owners > 1):
        for i, (cell_a, side_a) in enumerate(group):
            for cell_b, side_b in group[i + 1 :]:
                a, b = int(parts[cell_a]), int(parts[cell_b])
                if a == b:
                    continue
                at_border[[cell_a, cell_b]] = True
                pieces[a].elem_maps.setdefault(b, []).append(
                    (cell_number[cell_a], side_a)
                )
                pieces[b].elem_maps.setdefault(a, []).append(
                    (cell_number[cell_b], side_b)
                )
    for p, piece in enumerate(pieces):
        piece.internal_elems = cell_number[(parts == p) & ~at_border]
        piece.border_elems = cell_number[(parts == p) & at_border]

    for p, piece in enumerate(pieces):
        out, point_map, cell_maps = _subset_py(mesh, kept[p], False)
        out.point_data[_ghosts.GLOBAL_NODE_ID] = node_ids[has[p]]
        out.cell_data[_ghosts.GLOBAL_CELL_ID] = [
            cell_ids[bases[b] + rows] for b, rows in enumerate(kept[p])
        ]
        # Every set in every member, empty or not. The blocks' names are the whole's.
        cell_map = np.full(len(parts), -1, dtype=np.int64)
        cell_map[parts == p] = np.arange((parts == p).sum())
        regions = []
        for region in mesh.regions:
            entries = np.asarray(region.entries, dtype=np.int64)
            if region.kind == "point":
                entries = point_map[entries]
                entries = entries[entries >= 0]
            elif region.kind == "side":
                entries = np.column_stack([cell_map[entries[:, 0]], entries[:, 1]])
                entries = entries[entries[:, 0] >= 0]
            else:
                continue
            regions.append(
                Region(region.name, region.kind, entries, region.dim, region.tag)
            )
        out.regions = regions
        out.info = getattr(mesh, "info", None)
        out.qa_records = getattr(mesh, "qa_records", None)
        out._exodus_piece = piece
        # SEACAS's name: the piece as wide as the count.
        _write_file(f"{base}.{count}.{p:0{len(str(count))}d}", out)


def write(filename, mesh):
    """Write a file, or the whole Nemesis family when ``filename`` is a member's
    (``mesh.e.4.0``) and ``partition:part`` says which piece each cell is in."""
    if _ghosts.PARTITION_PART in mesh.cell_data and is_nemesis_member(filename):
        base, count, _ = str(filename).rsplit(".", 2)
        if not 1 <= int(count) <= 1000000:
            raise WriteError(
                f"Exodus: '{filename}' does not name a family of 1 to 1000000 pieces"
            )
        _write_family(base, int(count), mesh)
        return
    _write_file(filename, mesh)


class TimeSeriesWriter:
    """Fixed Exodus geometry/sets/attributes and a stable time-dependent schema.

    ``write_points_cells(mesh)`` fixes the grid; ``write_data(time, mesh)``
    appends fields. Geometry and attributes on step meshes are ignored. The
    first step fixes field names, dtypes and shapes. No step meshes accumulate.
    """

    def __init__(self, filename):
        self.filename = str(filename)
        if not self.filename:
            raise WriteError("Exodus: series path is empty")
        self._geometry = None
        self._grid = None
        self._schema = None
        self._file = None
        self.num_steps = 0
        self.finalized = False

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.finalize()
        return False

    def write_points_cells(self, mesh):
        if self.finalized or self._grid is not None:
            raise WriteError("Exodus: write_points_cells requires a new, open series")
        geometry = mesh.copy()
        geometry.point_data.clear()
        geometry.cell_data = {
            n: v
            for n, v in geometry.cell_data.items()
            if n.startswith(ATTRIBUTE_PREFIX)
        }
        geometry.field_data.clear()
        _write_file(self.filename, geometry, emit_step=False, double_time=True)
        self._geometry = geometry
        self._grid = (len(mesh.points), [(c.type, len(c.data)) for c in mesh.cells])

    def write_data(self, time, mesh):
        import netCDF4

        if self.finalized or self._grid is None:
            raise WriteError(
                "Exodus: write_data requires write_points_cells and an open series"
            )
        if not np.isfinite(time):
            raise WriteError("Exodus: series time must be finite")
        grid = (len(mesh.points), [(c.type, len(c.data)) for c in mesh.cells])
        if grid != self._grid:
            raise WriteError(
                "Exodus: series cell blocks/counts do not match the fixed grid"
            )
        fields = []
        nodal = sorted(n for n in mesh.point_data if n != _ghosts.GLOBAL_NODE_ID)
        following = 0
        for name in nodal:
            data = np.asarray(mesh.point_data[name])
            fields.append((name, "vals_nod_var", following, "", data, len(mesh.points)))
            following += _num_components(data.shape)
        names = sorted(
            n
            for n in mesh.cell_data
            if not n.startswith(ATTRIBUTE_PREFIX) and n != _ghosts.GLOBAL_CELL_ID
        )
        following = 0
        for name in names:
            blocks = [np.asarray(a) for a in mesh.cell_data[name]]
            if len(blocks) != len(mesh.cells):
                raise WriteError(
                    f"Exodus: series field '{name}' must cover every cell block"
                )
            counts = {_num_components(a.shape) for a in blocks}
            if len(counts) > 1:
                raise WriteError(f"Exodus: series field '{name}' has an invalid shape")
            for b, data in enumerate(blocks, 1):
                fields.append(
                    (
                        name,
                        "vals_elem_var",
                        following,
                        f"eb{b}",
                        data,
                        len(mesh.cells[b - 1].data),
                    )
                )
            following += counts.pop() if counts else 0
        for name, _, _, _, data, rows in fields:
            if not name or len(name.encode("utf-8")) > 33 or "\0" in name:
                raise WriteError(
                    "Exodus: series field names must contain 1 to 33 non-NUL bytes"
                )
            if data.ndim == 0 or data.shape[0] != rows or 0 in data.shape[1:]:
                raise WriteError(f"Exodus: series field '{name}' has an invalid shape")
        schema = [
            (name, prefix, first, suffix, data.dtype.str, data.shape)
            for name, prefix, first, suffix, data, _ in fields
        ]
        if self._schema is not None and schema != self._schema:
            raise WriteError("Exodus: series field schema changed")
        if self._schema is None:
            first = self._geometry.copy()
            first.point_data = {
                n: np.asarray(mesh.point_data[n]) for n in sorted(mesh.point_data)
            }
            first.cell_data.update({n: mesh.cell_data[n] for n in names})
            _write_file(self.filename, first, double_time=True)
            self._file = netCDF4.Dataset(self.filename, "r+")
            self._schema = schema
            self._geometry = None
        for _, prefix, first, suffix, data, _ in fields:
            if data.size:
                for c, column in enumerate(data.reshape(len(data), -1).T):
                    var = self._file.variables[f"{prefix}{first + c + 1}{suffix}"]
                    var[self.num_steps] = column
        self._file.variables["time_whole"][self.num_steps] = float(time)
        self.num_steps += 1

    def flush(self):
        if self._file is not None:
            self._file.sync()

    def finalize(self):
        if self.finalized:
            return
        if self._file is not None:
            self._file.close()
            self._file = None
        self._geometry = None
        self.finalized = True
