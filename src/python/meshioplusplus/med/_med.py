"""
I/O for MED/Salome, cf.
<https://docs.salome-platform.org/latest/dev/MEDCoupling/developer/med-file.html>.
"""

import itertools
import re
from collections import defaultdict

import numpy as np

from .._common import flat_rows, num_nodes_per_cell, warn
from .._exceptions import ReadError, WriteError
from .._ip_rules import fit_reference_affine, reference_corners, set_ip_rule
from .._mesh import Mesh
from .._node_order import from_meshio, node_order, node_order_keys, to_meshio
from .._read_limits import open_hdf5
from .._units import (
    FIELD_UNIT_PREFIX,
    field_unit,
    field_unit_from_text,
    field_unit_name,
    med_length_unit,
    med_unit_coords,
    set_length_unit,
)
from ._med41 import FieldBitmaskWriter

# https://docs.salome-platform.org/5/med/dev/med__outils_8hxx.html
meshio_to_med_type = {
    "vertex": "PO1",
    "line": "SE2",
    "line3": "SE3",
    "line4": "SE4",
    "triangle": "TR3",
    "triangle6": "TR6",
    "triangle7": "TR7",
    "quad": "QU4",
    "quad8": "QU8",
    "quad9": "QU9",
    "tetra": "TE4",
    "tetra10": "T10",
    "hexahedron": "HE8",
    "hexahedron20": "H20",
    "hexahedron27": "H27",
    "pyramid": "PY5",
    "pyramid13": "P13",
    "wedge": "PE6",
    "wedge15": "P15",
    "wedge18": "P18",
    "polygon": "POG",
    "polygon2": "POG2",
}
med_to_meshio_type = {v: k for k, v in meshio_to_med_type.items()}

# meshio uses VTK node ordering for 3D cells; MED uses the same node structure
# but the opposite orientation (winding). The permutations between the two live
# in meshioplusplus/_node_order.py (twin of detail/node_order.cpp) under "med".
# They are derived so that after permutation, every face defined by
# MEDCoupling's INTERP_KERNEL model (SalomePlatform/medcoupling, CellModel.cxx)
# has an outward normal -- i.e. a valid MED cell. Applied on BOTH read and
# write, so the in-memory mesh stays in meshio convention and MED->MED
# round-trips are the identity, while meshio->MED output (e.g. from
# OpenFOAM/Abaqus) is correctly oriented for MED readers such as Salome and
# code_saturne. hexahedron27's is not its own inverse, so read and write use
# the two directions separately.
_med_node_perm = {
    cell_type: list(node_order("med", cell_type).to_meshio)
    for fmt, cell_type in node_order_keys()
    if fmt == "med"
}


def _reorder_med_cells(cell_type, data):
    """MED -> meshio node order for a (n, k) cell array (no-op for types with no
    "med" entry in the node-order registry). Shared by the reader of both the
    single- and multi-mesh paths so they cannot drift."""
    return to_meshio("med", cell_type, data)


def _med_cells_for_write(cell_type, data):
    """meshio -> MED node order for a (n, k) cell array; the inverse of
    :func:`_reorder_med_cells`, used by both writers."""
    return from_meshio("med", cell_type, data)


numpy_void_str = np.bytes_("")

MED_FLOAT32 = 4
MED_FLOAT64 = 6
MED_INT32 = 24
MED_INT64 = 26

numpy_to_med_type = {
    np.dtype("float32"): MED_FLOAT32,
    np.dtype("float64"): MED_FLOAT64,
    np.dtype("int32"): MED_INT32,
    np.dtype("int64"): MED_INT64,
}

# Dictionnaire de traduction pour le tracker MED 4.1
med_to_geo_type = {
    "PO1": "MED_POINT1",
    "SE2": "MED_SEG2",
    "SE3": "MED_SEG3",
    "SE4": "MED_SEG4",
    "TR3": "MED_TRIA3",
    "TR6": "MED_TRIA6",
    "TR7": "MED_TRIA7",
    "QU4": "MED_QUAD4",
    "QU8": "MED_QUAD8",
    "QU9": "MED_QUAD9",
    "TE4": "MED_TETRA4",
    "T10": "MED_TETRA10",
    "HE8": "MED_HEXA8",
    "H20": "MED_HEXA20",
    "H27": "MED_HEXA27",
    "PY5": "MED_PYRA5",
    "P13": "MED_PYRA13",
    "PE6": "MED_PENTA6",
    "P15": "MED_PENTA15",
    "P18": "MED_PENTA18",
    "POG": "MED_POLYGON",
    "POG2": "MED_POLYGON2",
}
med_type_to_entity = {
    "PO1": "MED_NODE_ELEMENT",
    "SE2": "MED_CELL",
    "SE3": "MED_CELL",
    "SE4": "MED_CELL",
    "TR3": "MED_CELL",
    "TR6": "MED_CELL",
    "TR7": "MED_CELL",
    "QU4": "MED_CELL",
    "QU8": "MED_CELL",
    "QU9": "MED_CELL",
    "TE4": "MED_CELL",
    "T10": "MED_CELL",
    "HE8": "MED_CELL",
    "H20": "MED_CELL",
    "H27": "MED_CELL",
    "PY5": "MED_CELL",
    "P13": "MED_CELL",
    "PE6": "MED_CELL",
    "P15": "MED_CELL",
    "P18": "MED_CELL",
    "POG": "MED_CELL",
    "POG2": "MED_CELL",
}


def _parse_med_field_name(name):
    """Parse 'Temperature[2] - 0.5' into ('Temperature', 2, 0.5)."""
    m = re.match(r"(.+)\[(\d+)\]\s*-\s*([0-9.eE+-]+)$", name)
    if m:
        try:
            return m.group(1), int(m.group(2)), float(m.group(3))
        except ValueError:
            pass
    return name, None, None


def _write_field_step(
    field_grp,
    step_name,
    ndt,
    nor,
    pdt,
    supp,
    data,
    med_type=None,
    profile="MED_NO_PROFILE_INTERNAL",
):
    """Write a single time step into a MED field group."""
    if step_name not in field_grp:
        ts = field_grp.create_group(step_name)
        ts.attrs.create("NDT", ndt)
        ts.attrs.create("NOR", nor)
        ts.attrs.create("PDT", pdt)
        ts.attrs.create("RDT", -1)
        ts.attrs.create("ROR", -1)
    else:
        ts = field_grp[step_name]

    if supp == "NOEU":
        typ = ts.create_group("NOE")
    elif supp == "ELNO":
        typ = ts.create_group("NOE." + med_type)
    else:
        typ = ts.create_group("MAI." + med_type)

    typ.attrs.create("GAU", numpy_void_str)
    typ.attrs.create("PFL", np.bytes_(profile))
    profile_grp = typ.create_group(profile)
    profile_grp.attrs.create("NBR", len(data))
    profile_grp.attrs.create("NGA", data.shape[1] if supp == "ELNO" else 1)
    profile_grp.attrs.create("GAU", numpy_void_str)
    profile_grp.create_dataset("CO", data=_med_flatten(data))


def _med_flatten(data):
    """MED's ``CO`` layout of a ``(n,)``, ``(n, k)`` or ``(n, points, k)`` array:
    component-major, the points of one entity together."""
    data = np.asarray(data)
    if data.ndim == 3:
        data = data.reshape(data.shape[0] * data.shape[1], -1)
    return data.flatten(order="F")


def _ip_layout(mesh, name):
    """``(points, width, rule_id)`` of ``field_data["meshio:ip:<name>"]``, or ``None``."""
    layout = mesh.field_data.get(f"meshio:ip:{name}")
    if layout is None:
        return None
    layout = np.asarray(layout).ravel()
    if layout.size < 2 or int(layout[0]) < 1 or int(layout[1]) < 1:
        return None
    rule = int(layout[2]) if layout.size >= 3 else -1
    return int(layout[0]), int(layout[1]), rule


def _ip_block(mesh, name, cell_type, data):
    """How a cell block of ``name`` goes to MED: ``(supp, data, rule)``, where
    ``supp`` is ``"ELEM"`` (one value per cell), ``"ELNO"`` (element-nodal,
    ``(n, nodes, k)`` in meshio++'s node order) or ``"ELGA"`` (Gauss points,
    ``(n, points, k)``, ``rule`` the ``(points, weights)`` in meshio++'s frame),
    or ``None`` to skip the block."""
    npc = num_nodes_per_cell.get(cell_type)
    coords = mesh.field_data.get(f"meshio:ip_coords:{name}:{cell_type}")
    weights = mesh.field_data.get(f"meshio:ip_weights:{name}:{cell_type}")
    if data.ndim > 2:
        if data.shape[1] == npc:
            return "ELNO", data, None
        if coords is not None and len(coords) == data.shape[1]:
            return "ELGA", data, (np.asarray(coords), np.asarray(weights))
        # Neither nodes nor points: a tensor per cell.
        return "ELEM", flat_rows(data), None
    layout = _ip_layout(mesh, name)
    if data.ndim != 2 or layout is None or layout[0] <= 1:
        return "ELEM", data, None
    points, width, rule_id = layout
    if data.shape[1] != points * width:
        return "ELEM", data, None
    grouped = data.reshape(len(data), points, width)
    if rule_id == 0 and npc is not None and npc <= points:
        return "ELNO", grouped[:, :npc, :], None
    if coords is not None and 1 <= len(coords) <= points:
        rule = (np.asarray(coords), np.asarray(weights))
        return "ELGA", grouped[:, : len(coords), :], rule
    return "ELEM", data, None


def _ensure_med_families(mesh):
    """
    Convert mesh.point_sets / mesh.cell_sets into MED families
    (mesh.point_tags, mesh.cell_tags, point_data["point_tags"],
    cell_data["cell_tags"]) when those are not already present.

    MED families use positive integers for nodes and negative integers
    for elements (MED spec / Salome / Code_Aster convention). Family 0 is
    reserved for entities that belong to no group.

    A node / cell may belong to SEVERAL groups: one family is created
    per unique combination of group names (intersection handling).
    """
    # Already converted (MED → MED round-trip): nothing to do
    has_point_tags = (
        hasattr(mesh, "point_tags")
        and mesh.point_tags
        and "point_tags" in mesh.point_data
    )
    has_cell_tags = (
        hasattr(mesh, "cell_tags") and mesh.cell_tags and "cell_tags" in mesh.cell_data
    )
    if has_point_tags and has_cell_tags:
        return mesh

    # Work on shallow copies so the original mesh object is untouched
    point_data = dict(mesh.point_data)
    cell_data = dict(mesh.cell_data)
    point_tags = dict(getattr(mesh, "point_tags", {}) or {})
    cell_tags = dict(getattr(mesh, "cell_tags", {}) or {})
    point_tag_groups = dict(getattr(mesh, "point_tag_groups", {}) or {})
    cell_tag_groups = dict(getattr(mesh, "cell_tag_groups", {}) or {})

    n_points = len(mesh.points)

    # point_sets → node families (positive ids, per MED spec)
    if not has_point_tags and mesh.point_sets:
        point_fam_array = np.zeros(n_points, dtype=np.int32)

        # Accumulate the set of group names for every point
        point_groups: list[set] = [set() for _ in range(n_points)]
        for set_name, indices in mesh.point_sets.items():
            for i in np.asarray(indices, dtype=np.int64):
                if 0 <= i < n_points:
                    point_groups[i].add(set_name)

        # One family per unique combination of groups
        combo_to_fam: dict = {}
        next_node_fam = 1  # node families: positive (MED spec)

        for i in range(n_points):
            combo = frozenset(point_groups[i])
            if not combo:
                continue  # family 0 — no group
            if combo not in combo_to_fam:
                fid = next_node_fam
                next_node_fam += 1
                combo_to_fam[combo] = fid
                sorted_names = sorted(combo)
                point_tags[fid] = sorted_names
                point_tag_groups[fid] = f"FAM_{fid}"  # nom de lien court et MED-safe
            point_fam_array[i] = combo_to_fam[combo]

        point_data["point_tags"] = point_fam_array

    # cell_sets / gmsh:physical → element families (negative ids, per MED spec).
    #
    # Two group conventions feed this: named cell_sets (Abaqus ELSET, Ansys,
    # FLAC3D, Gmsh 4.1 $PhysicalNames, MED) and Gmsh's cell_data array
    # "gmsh:physical" (one integer physical id per cell — Gmsh 2.2/4.0, MDPA,
    # and un-named Gmsh 4.1 groups). Both are folded into the same per-cell
    # group map so a cell belonging to several groups still gets one combined
    # family. Without the gmsh:physical path a .msh converted to .med would
    # silently lose every group.
    gmsh_physical = cell_data.get("gmsh:physical")
    if not has_cell_tags and (mesh.cell_sets or gmsh_physical is not None):
        n_blocks = len(mesh.cells)

        # One family-id array per cell block, initialised to 0
        cell_fam_arrays = [np.zeros(len(cb.data), dtype=np.int32) for cb in mesh.cells]

        # Accumulate group names per (block_idx, local_cell_idx)
        cell_groups_map: list[list[set]] = [
            [set() for _ in range(len(cb.data))] for cb in mesh.cells
        ]

        # Named cell_sets. cell_sets[set_name] is a list of length n_blocks;
        # cell_sets[set_name][block_idx] is an array of local indices.
        for set_name, per_block in (mesh.cell_sets or {}).items():
            for block_idx, indices in enumerate(per_block):
                if indices is None or len(indices) == 0:
                    continue
                for local_i in np.asarray(indices, dtype=np.int64):
                    if 0 <= local_i < len(cell_groups_map[block_idx]):
                        cell_groups_map[block_idx][local_i].add(set_name)

        # Gmsh physical ids, for ids NOT already exposed as a named cell_set
        # (avoids a duplicate group when Gmsh 4.1 carried both). The readable
        # name is field_data's name for that id, else "group_<id>".
        if gmsh_physical is not None:
            id_to_name = {}
            for gname, val in (mesh.field_data or {}).items():
                arr = np.asarray(val).ravel()
                if arr.size >= 1:
                    try:
                        id_to_name[int(arr[0])] = gname
                    except (ValueError, TypeError):
                        continue

            for block_idx, cb in enumerate(mesh.cells):
                if block_idx >= len(gmsh_physical) or gmsh_physical[block_idx] is None:
                    continue
                block_phys = np.asarray(gmsh_physical[block_idx]).ravel()
                for local_i in range(len(cb.data)):
                    pid = int(block_phys[local_i])
                    if pid == 0:
                        continue  # family 0 — no group
                    name = id_to_name.get(pid)
                    if name is not None and name in (mesh.cell_sets or {}):
                        continue  # already captured as a named cell_set
                    if name is None:
                        name = f"group_{pid}"
                    cell_groups_map[block_idx][local_i].add(name)

        combo_to_fam_cell: dict = {}
        next_cell_fam = -1  # element families: negative (MED spec)

        for block_idx in range(n_blocks):
            n_cells_in_block = len(mesh.cells[block_idx].data)
            for local_i in range(n_cells_in_block):
                combo = frozenset(cell_groups_map[block_idx][local_i])
                if not combo:
                    continue  # family 0 — no group
                if combo not in combo_to_fam_cell:
                    fid = next_cell_fam
                    next_cell_fam -= 1
                    combo_to_fam_cell[combo] = fid
                    sorted_names = sorted(combo)
                    cell_tags[fid] = sorted_names
                    cell_tag_groups[fid] = f"FAM_{fid}"  # nom de lien court et MED-safe
                cell_fam_arrays[block_idx][local_i] = combo_to_fam_cell[combo]

        cell_data["cell_tags"] = cell_fam_arrays

    # Rebuild the Mesh with the enriched data
    out = Mesh(
        points=mesh.points,
        cells=mesh.cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=mesh.field_data,
        point_sets=mesh.point_sets,
        cell_sets=mesh.cell_sets,
    )
    out.point_tags = point_tags
    out.cell_tags = cell_tags
    out.point_tag_groups = point_tag_groups
    out.cell_tag_groups = cell_tag_groups
    out.mesh_name = getattr(mesh, "mesh_name", "mesh")
    out.description = getattr(mesh, "description", "")
    out.unit_time = getattr(mesh, "unit_time", "")
    out.unit_coords = getattr(mesh, "unit_coords", "")
    return out


def _check_med_version(f, filename):
    """Refuse a file written by a MED major version newer than the 4.x data
    model this reader implements, with a clear diagnosis -- twinned with the
    C++ reader's identical check (`read_med` in med.cpp) so a file rejected
    by one is rejected by the other and never silently misread by whichever
    path is tried second."""
    info = f.get("INFOS_GENERALES")
    if info is None or "MAJ" not in info.attrs:
        return
    maj = int(info.attrs["MAJ"])
    if maj > 4:
        minor = int(info.attrs.get("MIN", 0))
        release = int(info.attrs.get("REL", 0))
        raise ReadError(
            f"MED file '{filename}' was written by MED {maj}.{minor}.{release}, "
            "newer than the MED 4.1 data model this reader implements"
        )


def _read_cell_block(med_cell_type, med_cell_type_group):
    """One MED cell group as ``(meshio cell type, (cell type, connectivity))``.

    Polygons (``POG``/``POG2``) carry a variable node count through ``INN``; every
    other type is a fixed-width ``NOD`` table, stored column-major and 1-based,
    which is reordered from MED's node order to meshio's. Shared by the
    single-mesh reader below and the multi-mesh one in ``_medmulti``.
    """
    cell_type = med_to_meshio_type[med_cell_type]
    if med_cell_type in ("POG", "POG2"):  # polygonal cells with variable node count
        nod = med_cell_type_group["NOD"][()] - 1
        inn = med_cell_type_group["INN"][()]
        polygons = [nod[inn[i] - 1 : inn[i + 1] - 1] for i in range(len(inn) - 1)]
        return cell_type, (cell_type, polygons)
    nod = med_cell_type_group["NOD"]
    n_cells = nod.attrs["NBR"]
    data = nod[()].reshape(n_cells, -1, order="F") - 1
    data = _reorder_med_cells(cell_type, data)  # MED -> meshio order
    return cell_type, (cell_type, data)


def read(filename):
    with open_hdf5(filename) as f:
        _check_med_version(f, filename)

        # Mesh ensemble
        mesh_ensemble = f["ENS_MAA"]
        meshes = mesh_ensemble.keys()
        if len(meshes) != 1:
            raise ReadError(f"Must only contain exactly 1 mesh, found {len(meshes)}.")
        mesh_name = next(iter(meshes))
        # Read nodal and cell data if they exist
        fields = [f["CHA"]] if "CHA" in f else []  # champs (fields) in French
        return _read_mesh_group(f, mesh_ensemble[mesh_name], mesh_name, fields)


def _read_mesh_group(f, mesh, mesh_name, fields=()):
    """One MED mesh group as a Mesh: what `read` reads and `read_med_multi`
    reads per mesh (roadmap 3.4.8), the twin of the C++ `med_read_impl`.

    `fields` is a sequence of mappings `{name: field group}`, each handed to
    `_read_data` in order (the whole `CHA` group for `read`, one filtered field
    at a time for the multi-mesh reader)."""
    mesh_description = (
        mesh.attrs.get("DES", b"").decode("latin-1").strip().rstrip("\x00")
    )
    mesh_unit_time = mesh.attrs.get("UNT", b"").decode("latin-1").strip().rstrip("\x00")
    mesh_unit_coords = (
        mesh.attrs.get("UNI", b"").decode("latin-1").strip().rstrip("\x00")
    )

    dim = mesh.attrs["ESP"]

    # Possible time-stepping
    if "NOE" not in mesh:
        # One needs NOE (node) and MAI (French maillage, meshing) data. If they
        # are not available in the mesh, check for time-steppings.
        time_step = mesh.keys()
        if len(time_step) != 1:
            raise ReadError(
                f"Must only contain exactly 1 time-step, found {len(time_step)}."
            )
        mesh = mesh[next(iter(time_step))]

    # Initialize data
    point_data = {}
    cell_data = {}
    field_data = {}

    # Points
    pts_dataset = mesh["NOE"]["COO"]
    n_points = pts_dataset.attrs["NBR"]
    points = pts_dataset[()].reshape((n_points, dim), order="F")

    # Point tags
    if "FAM" in mesh["NOE"]:
        tags = mesh["NOE"]["FAM"][()]
        point_data["point_tags"] = tags  # replacing previous "point_tags"

    # Global point numbering (NUM) -- optional; Salome/Code_Aster/Kratos
    # write it, mirrors the C++ reader's identical handling.
    if "NUM" in mesh["NOE"]:
        point_data["med:num"] = mesh["NOE"]["NUM"][()]

    # Information for point tags
    point_tags = {}
    point_tag_groups = {}
    if (
        "FAS" in mesh
    ):  # first check for FAS in the mesh, then in the root group, since some MED files have FAS only in the root group
        fas = mesh["FAS"]
    elif "FAS" in f and mesh_name in f["FAS"]:
        fas = f["FAS"][mesh_name]
    else:
        fas = None  # if FAS is not found, point_tags will be empty and the mesh.point_tags attribute will be an empty dict
    if fas is not None and "NOEUD" in fas:
        point_tags, point_tag_groups = _read_families(fas["NOEUD"])

    # CellBlock
    cells = []
    cell_types = []
    med_cells = mesh["MAI"]
    cell_num_blocks = []
    num_blocks_with_num = 0
    cell_tag_blocks = []
    any_cell_tags = False
    for med_cell_type, med_cell_type_group in med_cells.items():
        cell_type, cell_block = _read_cell_block(med_cell_type, med_cell_type_group)
        cell_types.append(cell_type)
        cells.append(cell_block)

        # Cell tags. One entry per block, always: a block the file left `FAM`
        # off of belongs to no family, and MED spells "no family" as id 0, so
        # zeros are the file's own meaning rather than a guess. Appending only
        # the blocks that *have* a FAM (as this did before v9.9.0) left
        # `cell_data["cell_tags"]` shorter than `mesh.cells`, violating the
        # one-array-per-block invariant; the C++ twin does the same thing now.
        if "FAM" in med_cell_type_group:
            cell_tag_blocks.append(np.asarray(med_cell_type_group["FAM"][()]))
            any_cell_tags = True
        else:
            cell_tag_blocks.append(None)

        # Global cell numbering (NUM) -- optional, and only carried when
        # *every* block has it (a partial NUM array is not a mesh-wide
        # numbering); mirrors the C++ reader's identical rule.
        if "NUM" in med_cell_type_group:
            cell_num_blocks.append(med_cell_type_group["NUM"][()])
            num_blocks_with_num += 1
        else:
            cell_num_blocks.append(None)

    if any_cell_tags:
        # Fill the blocks the file left `FAM` off of with family 0 -- see the
        # comment at the append site. Twin of the C++ reader's identical pass.
        n_missing = sum(1 for b in cell_tag_blocks if b is None)
        if n_missing:
            warn(
                "MED: some cell blocks carry no FAM dataset; those cells are "
                'reported as family 0 (MED\'s "no family").'
            )
            cell_tag_blocks = [
                np.zeros(len(cells[i][1]), dtype=np.int32) if b is None else b
                for i, b in enumerate(cell_tag_blocks)
            ]
        cell_data["cell_tags"] = cell_tag_blocks

    if num_blocks_with_num > 0:
        if num_blocks_with_num == len(cell_types):
            cell_data["med:num"] = cell_num_blocks
        else:
            warn(
                f"MED: cell NUM is present on only {num_blocks_with_num} of "
                f"{len(cell_types)} cell blocks; ignoring 'med:num' for this mesh."
            )

    # Information for cell tags
    cell_tags = {}
    cell_tag_groups = {}
    if fas is not None and "ELEME" in fas:
        cell_tags, cell_tag_groups = _read_families(fas["ELEME"])

    if fields:
        profiles = f["PROFILS"] if "PROFILS" in f else None
        gauss = f["GAUSS"] if "GAUSS" in f else None
        for group in fields:
            _read_data(
                group, profiles, cell_types, point_data, cell_data, field_data, gauss
            )

    # Reconstruct point_sets / cell_sets from MED families
    point_sets = _families_to_point_sets(point_tags, point_data.get("point_tags"))
    cell_sets = _families_to_cell_sets(
        cell_tags, cell_data.get("cell_tags"), len(cells)
    )

    # Construct the mesh object
    mesh = Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=field_data,
        point_sets=point_sets,
        cell_sets=cell_sets,
    )
    mesh.point_tags = point_tags
    mesh.cell_tags = cell_tags
    mesh.mesh_name = mesh_name
    mesh.description = mesh_description
    mesh.unit_time = mesh_unit_time
    mesh.unit_coords = mesh_unit_coords
    unit = med_length_unit(mesh_unit_coords)
    if unit is not None:
        set_length_unit(mesh, unit)
    mesh.point_tag_groups = point_tag_groups
    mesh.cell_tag_groups = cell_tag_groups
    return mesh


def _families_to_point_sets(point_tags, fam_array):
    """
    Reconstruct meshio point_sets from MED family data.

    point_tags : {family_id: [group_name, ...]}
    fam_array  : int32 array of length n_points (may be None)
    """
    point_sets = {}
    if fam_array is None or not point_tags:
        return point_sets

    for fid, names in point_tags.items():
        mask = fam_array == fid
        if not np.any(mask):
            continue
        indices = np.nonzero(mask)[0]
        for name in names:
            if name not in point_sets:
                point_sets[name] = indices
            else:
                point_sets[name] = np.unique(
                    np.concatenate([point_sets[name], indices])
                )
    return point_sets


def _families_to_cell_sets(cell_tags, fam_list, n_blocks):
    """
    Reconstruct meshio cell_sets from MED family data.

    cell_tags : {family_id: [group_name, ...]}
    fam_list  : list of int32 arrays, one per cell block (may be None)
    n_blocks  : total number of cell blocks
    """
    cell_sets = {}
    if fam_list is None or not cell_tags:
        return cell_sets

    for fid, names in cell_tags.items():
        for name in names:
            if name not in cell_sets:
                # One empty array per block
                cell_sets[name] = [np.array([], dtype=np.int32)] * n_blocks

        for block_idx, fam_array in enumerate(fam_list):
            mask = fam_array == fid
            if not np.any(mask):
                continue
            indices = np.nonzero(mask)[0].astype(np.int32)
            for name in names:
                existing = cell_sets[name][block_idx]
                merged = np.unique(np.concatenate([existing, indices]))
                # fam_list is a plain list — replace the slot
                cell_sets[name] = list(cell_sets[name])
                cell_sets[name][block_idx] = merged

    return cell_sets


def _read_data(
    fields, profiles, cell_types, point_data, cell_data, field_data, gauss=None
):
    if "med:field_units" not in field_data:
        field_data["med:field_units"] = {}
    if "med:step_meta" not in field_data:
        field_data["med:step_meta"] = {}

    for name, data in fields.items():
        # Preserve field units
        field_data["med:field_units"][name] = (
            data.attrs.get("UNI", numpy_void_str),
            data.attrs.get("UNT", numpy_void_str),
        )
        declared = _med_declared_unit(data.attrs.get("UNI", numpy_void_str))
        if declared is not None:
            field_data[FIELD_UNIT_PREFIX + name] = declared
        field_data["med:step_meta"][name] = []

        if "NOM" in data.attrs:
            if "med:nom" not in field_data:
                field_data["med:nom"] = []
            field_data["med:nom"].append(data.attrs["NOM"].decode().split())

        time_step = sorted(data.keys())
        if len(time_step) == 1:
            names = [name]
            key = time_step[0]
            med_data = data[key]
            field_data["med:step_meta"][name].append(
                {
                    "ndt": med_data.attrs.get("NDT", 0),
                    "nor": med_data.attrs.get("NOR", -1),
                    "pdt": med_data.attrs["PDT"],
                    "key": key,
                }
            )
        else:
            names = []
            for i, key in enumerate(time_step):
                med_data = data[key]
                t = med_data.attrs["PDT"]
                field_data["med:step_meta"][name].append(
                    {
                        "ndt": med_data.attrs.get("NDT", i),
                        "nor": med_data.attrs.get("NOR", -1),
                        "pdt": t,
                        "key": key,
                    }
                )
                names.append(name + f"[{i:d}] - {t:g}")

        for i, key in enumerate(time_step):
            med_data = data[key]
            name_i = names[i]
            for supp in med_data:
                if supp == "NOE":
                    point_data[name_i] = _read_nodal_data(med_data, profiles)
                else:
                    cell_type = med_to_meshio_type[supp.partition(".")[2]]
                    assert cell_type in cell_types
                    cell_index = cell_types.index(cell_type)
                    if name_i not in cell_data:
                        cell_data[name_i] = [None] * len(cell_types)
                    values = _read_cell_data(med_data[supp], profiles)
                    if supp.startswith("NOE.") and values.ndim == 3:
                        # ELNO values are in MED's node order.
                        values = _reorder_med_cells(cell_type, values)
                    cell_data[name_i][cell_index] = values
                    _read_supp_localization(
                        med_data[supp], gauss, name_i, cell_type, field_data
                    )


# MED's reference element of each type, node-major in MED's node order: the
# coordinates MEDCoupling's GaussInfo recognises
# (MEDCouplingGaussLocalization.GetDefaultReferenceCoordinatesOf, 9.15), except
# where that default disagrees with MED's connectivity (triangle6: GaussInfo's
# [0, 1] variant; hexahedron20/27: each mid-node at its connectivity slot's
# mid-edge or face). Twin of med_reference_coords in med.cpp; written as a
# localisation's COO.
_MED_REFERENCE = {
    "line": [-1, 1],
    "line3": [-1, 1, 0],
    "triangle": [-1, 1, -1, -1, 1, -1],
    "triangle6": [0, 0, 1, 0, 0, 1, 0.5, 0, 0.5, 0.5, 0, 0.5],
    "quad": [-1, 1, -1, -1, 1, -1, 1, 1],
    "quad8": [-1, 1, -1, -1, 1, -1, 1, 1, -1, 0, 0, -1, 1, 0, 0, 1],
    "quad9": [-1, -1, 1, -1, 1, 1, -1, 1, 0, -1, 1, 0, 0, 1, -1, 0, 0, 0],
    "tetra": [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0],
    "tetra10": [0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0.5, 0.5]
    + [0, 0, 0.5, 0, 0.5, 0, 0.5, 0.5, 0, 0.5, 0, 0.5, 0.5, 0, 0],
    "pyramid": [1, 0, 0, 0, 1, 0, -1, 0, 0, 0, -1, 0, 0, 0, 1],
    "wedge": [-1, 1, 0, -1, 0, 1, -1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 0],
    "hexahedron": [-1, -1, -1, 1, -1, -1, 1, 1, -1, -1, 1, -1]
    + [-1, -1, 1, 1, -1, 1, 1, 1, 1, -1, 1, 1],
    "hexahedron20": [
        -1,
        -1,
        -1,
        1,
        -1,
        -1,
        1,
        1,
        -1,
        -1,
        1,
        -1,
        -1,
        -1,
        1,
        1,
        -1,
        1,
        1,
        1,
        1,
        -1,
        1,
        1,
    ]
    + [0, -1, -1, 1, 0, -1, 0, 1, -1, -1, 0, -1, 0, -1, 1, 1, 0, 1, 0, 1, 1, -1, 0, 1]
    + [-1, -1, 0, 1, -1, 0, 1, 1, 0, -1, 1, 0],
    "hexahedron27": [
        -1,
        -1,
        -1,
        1,
        -1,
        -1,
        1,
        1,
        -1,
        -1,
        1,
        -1,
        -1,
        -1,
        1,
        1,
        -1,
        1,
        1,
        1,
        1,
        -1,
        1,
        1,
    ]
    + [0, -1, -1, 1, 0, -1, 0, 1, -1, -1, 0, -1, 0, -1, 1, 1, 0, 1, 0, 1, 1, -1, 0, 1]
    + [-1, -1, 0, 1, -1, 0, 1, 1, 0, -1, 1, 0, 0, 0, -1, 0, -1, 0, 1, 0, 0, 0, 1, 0]
    + [-1, 0, 0, 0, 0, 1, 0, 0, 0],
}


def _med_corners(cell_type, ref):
    """The MED reference nodes ``ref`` (node-major) at meshio++'s corners."""
    corners = reference_corners(cell_type)
    n = num_nodes_per_cell[cell_type]
    if ("med", cell_type) in set(node_order_keys()):
        perm = list(node_order("med", cell_type).to_meshio)
    else:
        perm = list(range(n))
    return np.asarray(ref, dtype=np.float64).reshape(n, -1)[perm[: len(corners)]]


def _read_supp_localization(supp_group, gauss, name, cell_type, field_data):
    """Attach the Gauss localisation a cell support names, in meshio++'s frame.

    Twin of med_read_localization in med.cpp: COO and GAU are stored
    component-major; the affine map between the file's reference corners and
    meshio++'s carries the points, its |det| the weights."""
    loc = supp_group.attrs.get("GAU", b"")
    loc = loc.decode("latin-1") if isinstance(loc, bytes) else str(loc)
    loc = loc.strip(" \x00")
    profile = supp_group[supp_group.attrs["PFL"]]
    nga = int(profile.attrs.get("NGA", 1))
    if not loc or nga <= 1 or not supp_group.name.split("/")[-1].startswith("MAI."):
        return
    corners = reference_corners(cell_type)
    why = None
    if gauss is None or loc not in gauss:
        why = f"/GAUSS/{loc} is missing"
    elif corners is None:
        why = f"cell type '{cell_type}' has no reference element"
    else:
        grp = gauss[loc]
        dim = corners.shape[1]
        fdim = int(grp.attrs.get("DIM", dim))
        n = num_nodes_per_cell[cell_type]
        coo, gau, val = (grp[k][()] for k in ("COO", "GAU", "VAL"))
        if int(grp.attrs.get("NBR", -1)) != nga or fdim < dim or fdim > 3:
            why = f"NBR/DIM disagree with the field (NGA {nga})"
        elif coo.size != n * fdim or gau.size != nga * fdim or val.size != nga:
            why = "COO/GAU/VAL sizes disagree with the cell type and NBR"
        else:
            coo = coo.reshape(fdim, n).T
            gau = gau.reshape(fdim, nga).T
            if np.abs(coo[:, dim:]).max(initial=0.0) > 1e-12 or (
                np.abs(gau[:, dim:]).max(initial=0.0) > 1e-12
            ):
                why = "the localisation is not flat in its extra dimensions"
            else:
                fit = fit_reference_affine(
                    _med_corners(cell_type, coo[:, :dim]), corners
                )
                if fit is None:
                    why = "its reference element is not an affine image of meshio++'s"
                else:
                    a, b, det = fit
                    set_ip_rule(
                        field_data, name, cell_type, gau[:, :dim] @ a.T + b, val * det
                    )
    if why is not None:
        warn(f"MED: field '{name}': Gauss localisation '{loc}' not carried ({why})")


def _write_localization(f, loc, cell_type, points, weights):
    """Write ``/GAUSS/<loc>`` for a ``[0, 1]``-frame rule in MED's reference frame
    (twin of med_write_localization); ``False`` when the type has none."""
    ref = _MED_REFERENCE.get(cell_type)
    corners = reference_corners(cell_type)
    if ref is None or corners is None:
        return False
    n = num_nodes_per_cell[cell_type]
    ref = np.asarray(ref, dtype=np.float64).reshape(n, -1)
    fit = fit_reference_affine(corners, _med_corners(cell_type, ref))
    if fit is None:
        return False
    a, b, det = fit
    gauss = f.require_group("GAUSS")
    if loc in gauss:
        return True
    pts = np.asarray(points, dtype=np.float64)[:, : corners.shape[1]] @ a.T + b
    grp = gauss.create_group(loc)
    grp.attrs.create("DIM", corners.shape[1])
    grp.attrs.create("GEO", _med_geo_code(cell_type))
    grp.attrs.create("NBR", len(pts))
    grp.attrs.create("INM", numpy_void_str)
    grp.create_dataset("COO", data=ref.flatten(order="F"))
    grp.create_dataset("GAU", data=pts.flatten(order="F"))
    grp.create_dataset("VAL", data=np.asarray(weights, dtype=np.float64) * det)
    return True


def _med_geo_code(cell_type):
    """MED's geometry code (``dim * 100 + nodes``: MED_HEXA8 308, ...)."""
    dims = {"line": 1, "triangle": 2, "quad": 2}
    family = cell_type.rstrip("0123456789") or cell_type
    dim = dims.get(family, 3)
    return dim * 100 + num_nodes_per_cell[cell_type]


def _read_nodal_data(med_data, profiles):
    profile = med_data["NOE"].attrs["PFL"]
    data_profile = med_data["NOE"][profile]
    n_points = data_profile.attrs["NBR"]
    if profile.decode() == "MED_NO_PROFILE_INTERNAL":  # default profile with everything
        values = data_profile["CO"][()].reshape(n_points, -1, order="F")
    else:
        n_data = profiles[profile].attrs["NBR"]
        index_profile = profiles[profile]["PFL"][()] - 1
        values_profile = data_profile["CO"][()].reshape(n_data, -1, order="F")
        values = np.full((n_points, values_profile.shape[1]), np.nan)
        values[index_profile] = values_profile
    if values.shape[-1] == 1:  # cut off for scalars
        values = values[:, 0]
    return values


def _read_cell_data(med_data, profiles):
    profile = med_data.attrs["PFL"]
    data_profile = med_data[profile]
    n_cells = data_profile.attrs["NBR"]
    n_gauss_points = data_profile.attrs["NGA"]
    # MED stores component-major, each component entity-major with the points
    # of one entity together (MEDCoupling's layout; detail of `flatten_f`).
    if profile.decode() == "MED_NO_PROFILE_INTERNAL":
        values = (
            data_profile["CO"][()]
            .reshape(n_cells * n_gauss_points, -1, order="F")
            .reshape(n_cells, n_gauss_points, -1)
        )
    else:
        n_data = profiles[profile].attrs["NBR"]
        index_profile = profiles[profile]["PFL"][()] - 1
        values_profile = (
            data_profile["CO"][()]
            .reshape(n_data * n_gauss_points, -1, order="F")
            .reshape(n_data, n_gauss_points, -1)
        )
        values = np.full(
            (n_cells, values_profile.shape[1], values_profile.shape[2]), np.nan
        )
        values[index_profile] = values_profile

    # Only 1 data point per cell, shape -> (n_cells, n_components)
    if n_gauss_points == 1:
        values = values[:, 0, :]
        if values.shape[-1] == 1:  # cut off for scalars
            values = values[:, 0]
    return values


def _read_families(fas_data):
    families = {}
    group_names = {}
    for _, node_set in fas_data.items():
        set_id = node_set.attrs["NUM"]
        group_name = node_set.name.split("/")[-1]
        if "GRO" not in node_set:
            families[set_id] = []
            group_names[set_id] = group_name
            continue
        n_subsets = node_set["GRO"].attrs["NBR"]
        nom_dataset = node_set["GRO"]["NOM"][()]
        name = [None] * n_subsets
        for i in range(n_subsets):
            name[i] = "".join([chr(x) for x in nom_dataset[i]]).strip().rstrip("\x00")
        families[set_id] = name
        group_names[set_id] = group_name
    return families, group_names


def _write_mesh_step(med_mesh, mesh, profile, write_num=True):
    """Write ``mesh``'s points and cells into ``med_mesh``'s single time step.

    ``NOE`` holds ``COO`` and, when present, ``FAM`` (``point_tags``) and
    ``NUM`` (``med:num``); ``MAI`` merges the blocks of each cell type.
    ``write_num=False`` never writes ``NUM`` (``write_med_multi``)."""
    # Time-step
    step = "-0000000000000000001-0000000000000000001"  # NDT NOR
    time_step = med_mesh.create_group(step)
    time_step.attrs.create("CGT", 1)
    time_step.attrs.create("NDT", -1)  # no time step (-1)
    time_step.attrs.create("NOR", -1)  # no iteration step (-1)
    time_step.attrs.create("PDT", -1.0)  # current time

    # Points
    nodes_group = time_step.create_group("NOE")
    nodes_group.attrs.create("CGT", 1)
    nodes_group.attrs.create("CGS", 1)
    nodes_group.attrs.create("PFL", np.bytes_(profile))
    coo = nodes_group.create_dataset("COO", data=mesh.points.flatten(order="F"))
    coo.attrs.create("CGT", 1)
    coo.attrs.create("NBR", len(mesh.points))

    # Point tags
    if "point_tags" in mesh.point_data:  # only works for med -> med
        family = nodes_group.create_dataset("FAM", data=mesh.point_data["point_tags"])
        family.attrs.create("CGT", 1)
        family.attrs.create("NBR", len(mesh.points))

    # Global point numbering (NUM) -- optional, written only when present.
    if write_num and "med:num" in mesh.point_data:
        num = nodes_group.create_dataset("NUM", data=mesh.point_data["med:num"])
        num.attrs.create("CGT", 1)
        num.attrs.create("NBR", len(mesh.points))

    # Cells (mailles in French)
    cells_by_type = {}
    cell_tags_by_type = {}
    cell_num_by_type = {}

    for k, cell_block in enumerate(mesh.cells):
        cell_type = cell_block.type
        if cell_type not in cells_by_type:
            cells_by_type[cell_type] = []
            cell_tags_by_type[cell_type] = []
            cell_num_by_type[cell_type] = []
        cells_by_type[cell_type].append(cell_block.data)
        if "cell_tags" in mesh.cell_data:
            cell_tags_by_type[cell_type].append(mesh.cell_data["cell_tags"][k])
        if write_num and "med:num" in mesh.cell_data:
            cell_num_by_type[cell_type].append(mesh.cell_data["med:num"][k])
    cells_group = time_step.create_group("MAI")
    cells_group.attrs.create("CGT", 1)
    for cell_type, cells_list in cells_by_type.items():
        med_type = meshio_to_med_type[cell_type]
        med_cells = cells_group.create_group(med_type)
        med_cells.attrs.create("CGT", 1)
        med_cells.attrs.create("CGS", 1)
        med_cells.attrs.create("PFL", np.bytes_(profile))
        if cell_type in ("polygon", "polygon2"):
            all_polygons = list(itertools.chain.from_iterable(cells_list))
            all_nodes = np.concatenate([c + 1 for c in all_polygons])
            lengths = [len(c) for c in all_polygons]
            inn = np.concatenate([[1], np.cumsum(lengths) + 1])
            nod = med_cells.create_dataset("NOD", data=all_nodes)
            nod.attrs.create("CGT", 1)
            nod.attrs.create("NBR", len(all_polygons))
            inn_ds = med_cells.create_dataset("INN", data=inn)
            inn_ds.attrs.create("CGT", 1)
            n_merged = len(all_polygons)
        else:
            # Merge cells of the same type
            merged_cells = np.concatenate(cells_list, axis=0)
            merged_cells = _med_cells_for_write(
                cell_type, merged_cells
            )  # meshio -> MED
            nod = med_cells.create_dataset(
                "NOD", data=merged_cells.flatten(order="F") + 1
            )
            nod.attrs.create("CGT", 1)
            nod.attrs.create("NBR", len(merged_cells))
            n_merged = len(merged_cells)

        # Cell tags
        if cell_tags_by_type.get(cell_type):
            merged_tags = np.concatenate(cell_tags_by_type[cell_type])
            family = med_cells.create_dataset("FAM", data=merged_tags)
            family.attrs.create("CGT", 1)
            family.attrs.create("NBR", n_merged)

        # Global cell numbering (NUM) -- optional, written only when present.
        if cell_num_by_type.get(cell_type):
            merged_num = np.concatenate(cell_num_by_type[cell_type])
            num = med_cells.create_dataset("NUM", data=merged_num)
            num.attrs.create("CGT", 1)
            num.attrs.create("NBR", n_merged)


def write(filename, mesh, med_version="4.1.0", **kwargs):
    import h5py

    # MED doesn't support compression,
    # <https://github.com/nschloe/meshio/issues/781#issuecomment-616438066>
    # compression = None
    # Use the specified MED version, default 4.1.0
    h5py.get_config().track_order = True
    mesh = _ensure_med_families(mesh)
    try:
        version_parts = [int(x) for x in med_version.split(".")]
        major = version_parts[0]
        minor = version_parts[1] if len(version_parts) > 1 else 0
        release = version_parts[2] if len(version_parts) > 2 else 0
    except ValueError:
        major, minor, release = 4, 1, 0
    f = h5py.File(filename, "w", track_order=True)

    # MED file format version
    info = f.create_group("INFOS_GENERALES")
    info.attrs.create("MAJ", major)
    info.attrs.create("MIN", minor)
    info.attrs.create("REL", release)

    # Meshes
    mesh_ensemble = f.create_group("ENS_MAA")
    mesh_name = getattr(mesh, "mesh_name", "mesh")
    med_mesh = mesh_ensemble.create_group(mesh_name)
    med_mesh.attrs.create("DIM", mesh.points.shape[1])  # mesh dimension
    med_mesh.attrs.create("ESP", mesh.points.shape[1])  # spatial dimension
    med_mesh.attrs.create("REP", 0)  # cartesian coordinate system (repère in French)
    unt = getattr(mesh, "unit_time", "")
    uni = getattr(mesh, "unit_coords", "") or med_unit_coords(
        mesh, mesh.points.shape[1]
    )
    desc = getattr(mesh, "description", None)
    if not desc:
        desc = "Mesh created with meshio++"
    med_mesh.attrs.create(
        "UNT", np.bytes_(unt.encode("latin-1")) if unt else numpy_void_str
    )
    med_mesh.attrs.create(
        "UNI", np.bytes_(uni.encode("latin-1")) if uni else numpy_void_str
    )
    med_mesh.attrs.create("SRT", 1)  # sorting type MED_SORT_ITDT
    # component names:
    names = ["X", "Y", "Z"][: mesh.points.shape[1]]
    med_mesh.attrs.create("NOM", np.bytes_("".join(f"{name:<16}" for name in names)))
    med_mesh.attrs.create("DES", np.bytes_(desc.encode("latin-1")))
    med_mesh.attrs.create("TYP", 0)  # mesh type (MED_NON_STRUCTURE)

    profile = "MED_NO_PROFILE_INTERNAL"
    _write_mesh_step(med_mesh, mesh, profile)

    # Families (FAS group)
    fas = f.create_group("FAS", track_order=True)
    families = fas.create_group(mesh_name, track_order=True)
    family_zero = families.create_group("FAMILLE_ZERO", track_order=True)
    family_zero.attrs.create("NUM", 0)

    try:
        if len(mesh.point_tags) > 0:
            node = families.create_group("NOEUD", track_order=True)
            _write_families(
                node, mesh.point_tags, getattr(mesh, "point_tag_groups", {})
            )
    except AttributeError:
        pass

    try:
        if len(mesh.cell_tags) > 0:
            element = families.create_group("ELEME", track_order=True)
            _write_families(
                element, mesh.cell_tags, getattr(mesh, "cell_tag_groups", {})
            )
    except AttributeError:
        pass

    # Fields (CHA group)
    has_point_data = any(k not in ("point_tags", "med:num") for k in mesh.point_data)
    has_cell_data = any(
        k not in ("cell_tags", "gmsh:physical", "med:num") for k in mesh.cell_data
    )

    if not has_point_data and not has_cell_data:
        f.close()
        return

    fields = f.create_group("CHA")
    field_comp_names = mesh.field_data.get("med:nom", [])
    step_meta = mesh.field_data.get("med:step_meta", {})
    field_units = mesh.field_data.get("med:field_units", {})
    name_idx = 0

    # Nodal fields
    nodal_groups = defaultdict(list)
    for name, data in mesh.point_data.items():
        if name in ("point_tags", "med:num"):
            continue
        base, idx, pdt = _parse_med_field_name(name)
        nodal_groups[base].append((idx, pdt, flat_rows(data)))

    for base_name, entries in nodal_groups.items():
        entries.sort(key=lambda x: x[0] if x[0] is not None else 0)
        comp_name = (
            field_comp_names[name_idx] if name_idx < len(field_comp_names) else None
        )
        name_idx += 1

        first_data = entries[0][2]
        n_components = 1 if first_data.ndim == 1 else first_data.shape[-1]
        units = field_units.get(
            base_name, (_med_unit_attr(mesh, base_name, n_components), numpy_void_str)
        )

        try:
            field = fields.create_group(base_name)
            field.attrs.create("MAI", np.bytes_(mesh_name))
            field.attrs.create(
                "TYP", numpy_to_med_type.get(first_data.dtype, MED_FLOAT64)
            )
            field.attrs.create("NCO", n_components)
            field.attrs.create(
                "UNI", units[0] if units[0] is not None else numpy_void_str
            )
            field.attrs.create(
                "UNT", units[1] if units[1] is not None else numpy_void_str
            )
            field.attrs.create("NOM", _nom_attr(comp_name, n_components))
        except ValueError:
            field = fields[base_name]

        tracker = FieldBitmaskWriter()

        meta_list = step_meta.get(base_name, [])
        for i, (idx, pdt_orig, data) in enumerate(entries):
            meta = meta_list[i] if i < len(meta_list) else {}
            ndt = meta.get("ndt", i + 1)
            nor = meta.get("nor", -1)
            pdt = meta.get("pdt", pdt_orig if pdt_orig is not None else 0.0)
            step_name = f"{ndt:020d}{nor:020d}"
            if step_name not in field:
                ts = field.create_group(step_name)
                ts.attrs.create("NDT", ndt)
                ts.attrs.create("NOR", nor)
                ts.attrs.create("PDT", pdt)
                ts.attrs.create("RDT", -1)
                ts.attrs.create("ROR", -1)
            else:
                ts = field[step_name]

            typ = ts.create_group("NOE")
            typ.attrs.create("GAU", numpy_void_str)
            typ.attrs.create("PFL", np.bytes_(profile))
            profile_grp = typ.create_group(profile)
            profile_grp.attrs.create("NBR", len(data))
            profile_grp.attrs.create("NGA", 1)
            profile_grp.attrs.create("GAU", numpy_void_str)
            profile_grp.create_dataset("CO", data=data.flatten(order="F"))
            tracker.notify("MED_NODE", "MED_NO_GEOTYPE", step_name)

        tracker.flush(field)

    # Cell data grouped by base field name for multi-timestep support
    cell_groups = defaultdict(list)
    for name, d in mesh.cell_data.items():
        if name in ("cell_tags", "gmsh:physical", "med:num"):
            continue
        base, idx, pdt_orig = _parse_med_field_name(name)
        for cell, data in zip(mesh.cells, d):
            if data is None:
                continue
            cell_groups[base].append((idx, pdt_orig, cell.type, data))

    for base_name, entries in cell_groups.items():
        entries.sort(key=lambda x: x[0] if x[0] is not None else 0)
        comp_name = (
            field_comp_names[name_idx] if name_idx < len(field_comp_names) else None
        )
        name_idx += 1

        first_data = entries[0][3]
        if first_data.ndim > 2:
            supp, grouped, _ = _ip_block(mesh, base_name, entries[0][2], first_data)
            first_data = grouped if supp == "ELEM" else first_data
        n_components = 1 if first_data.ndim == 1 else first_data.shape[-1]
        layout = _ip_layout(mesh, base_name)
        if first_data.ndim == 2 and layout is not None and layout[0] > 1:
            if first_data.shape[1] == layout[0] * layout[1]:
                n_components = layout[1]

        try:
            field = fields.create_group(base_name)
            field.attrs.create("MAI", np.bytes_(mesh_name))
            field.attrs.create(
                "TYP", numpy_to_med_type.get(first_data.dtype, MED_FLOAT64)
            )
            field.attrs.create("NCO", n_components)
            field.attrs.create("UNI", _med_unit_attr(mesh, base_name, n_components))
            field.attrs.create("UNT", numpy_void_str)
            field.attrs.create("NOM", _nom_attr(comp_name, n_components))
        except ValueError:
            field = fields[base_name]

        tracker = FieldBitmaskWriter()

        meta_list = step_meta.get(base_name, [])
        # One entry per (timestep, block): the step ordinal comes from the
        # timestep, so every block of one step lands in the same step group
        # rather than each block opening a step of its own.
        step_ids = list(dict.fromkeys(e[0] for e in entries))
        for idx, pdt_orig, cell_type, data in entries:
            i = step_ids.index(idx)
            if data.dtype == object:
                continue
            med_type = meshio_to_med_type[cell_type]

            supp, data, rule = _ip_block(mesh, base_name, cell_type, data)
            if supp is None:
                continue
            loc = ""
            if supp == "ELGA":
                loc = f"{base_name[:56]}_{med_type}"
                if not _write_localization(f, loc, cell_type, *rule):
                    continue

            meta = meta_list[i] if i < len(meta_list) else {}
            ndt = meta.get("ndt", i + 1)
            nor = meta.get("nor", -1)
            pdt = meta.get("pdt", pdt_orig if pdt_orig is not None else 0.0)
            step_name = f"{ndt:020d}{nor:020d}"

            if step_name not in field:
                ts = field.create_group(step_name)
                ts.attrs.create("NDT", ndt)
                ts.attrs.create("NOR", nor)
                ts.attrs.create("PDT", pdt)
                ts.attrs.create("RDT", -1)
                ts.attrs.create("ROR", -1)
            else:
                ts = field[step_name]

            if supp == "ELNO":
                typ = ts.create_group("NOE." + med_type)
                data = _med_cells_for_write(cell_type, data)  # MED's node order
            else:
                typ = ts.create_group("MAI." + med_type)

            typ.attrs.create("GAU", np.bytes_(loc))
            typ.attrs.create("PFL", np.bytes_(profile))
            profile_grp = typ.create_group(profile)
            profile_grp.attrs.create("NBR", len(data))
            nga = data.shape[1] if supp in ("ELNO", "ELGA") else 1
            profile_grp.attrs.create("NGA", nga)
            profile_grp.attrs.create("GAU", np.bytes_(loc))
            profile_grp.create_dataset("CO", data=_med_flatten(data))

            tracker.notify(
                "MED_NODE_ELEMENT" if supp == "ELNO" else "MED_CELL",
                med_to_geo_type.get(med_type, med_type),
                step_name,
            )

        tracker.flush(field)

    f.close()


def _write_data(
    fields,
    mesh_name,
    field_name,
    profile,
    name,
    supp,
    data,
    med_type=None,
):
    # Skip for general ELGA fields defined at unknown Gauss points
    if supp == "ELGA":
        return

    # Field
    try:  # a same MED field may contain fields of different natures
        field = fields.create_group(name)
        field.attrs.create("MAI", np.bytes_(mesh_name))
        field.attrs.create("TYP", numpy_to_med_type[data.dtype])
        field.attrs.create("UNI", numpy_void_str)  # physical unit
        field.attrs.create("UNT", numpy_void_str)  # time unit
        n_components = 1 if data.ndim == 1 else data.shape[-1]
        field.attrs.create("NCO", n_components)  # number of components
        field.attrs.create("NOM", _nom_attr(field_name, n_components))

        step = "0000000000000000000100000000000000000001"
        time_step = field.create_group(step)
        time_step.attrs.create("NDT", 1)
        time_step.attrs.create("NOR", 1)
        time_step.attrs.create("PDT", 0.0)
        time_step.attrs.create("RDT", -1)
        time_step.attrs.create("ROR", -1)

    except ValueError:
        field = fields[name]
        ts_name = list(field.keys())[-1]
        time_step = field[ts_name]

    if supp == "NOEU":
        typ = time_step.create_group("NOE")
    elif supp == "ELNO":
        typ = time_step.create_group("NOE." + med_type)
    else:
        typ = time_step.create_group("MAI." + med_type)

    typ.attrs.create("GAU", numpy_void_str)
    typ.attrs.create("PFL", np.bytes_(profile))
    profile = typ.create_group(profile)
    profile.attrs.create("NBR", len(data))
    if supp == "ELNO":
        profile.attrs.create("NGA", data.shape[1])
    else:
        profile.attrs.create("NGA", 1)
    profile.attrs.create("GAU", numpy_void_str)
    profile.create_dataset("CO", data=data.flatten(order="F"))


def _create_component_names(n_components):
    return [f"V{(i + 1)}" for i in range(n_components)]


def _med_declared_unit(uni):
    """The 8-float unit of a MED ``UNI`` attribute (16 characters per
    component) when every component names the same known unit, else ``None``."""
    text = uni.decode("latin-1") if isinstance(uni, bytes) else str(uni)
    if not text.strip(" \x00"):
        return None
    parts = {text[i : i + 16].strip(" \x00") for i in range(0, len(text), 16)}
    parts.discard("")
    if len(parts) != 1:
        return None
    return field_unit_from_text(parts.pop())


def _med_unit_attr(mesh, name, n_components):
    """``UNI`` for a field without ``med:field_units``: its declared
    ``meshio:unit:<array>`` by name, 16 characters per component."""
    unit = field_unit_name(field_unit(mesh, name))
    if not unit or len(unit) > 16:
        return numpy_void_str
    return np.bytes_(f"{unit:<16}" * max(int(n_components), 1))


def _nom_attr(comp_name, n_components):
    """MED's ``NOM`` field attribute: 16 characters *per component*.

    Explicit ``comp_name`` (from ``field_data["med:nom"]``) always wins.
    Otherwise a multi-component field gets MED's own default spelling
    ``V1..Vk`` so a strict consumer (Salome/MEDCoupling) reads k names rather
    than one blank slot -- writing a fixed 16 spaces for a k>1 field, as every
    writer here did before v9.9.0, is a deviation from the convention. A
    scalar field keeps the single 16-space string, so its bytes are unchanged.

    Twin of ``med_default_component_names`` in ``src/cpp/src/formats/med.cpp``;
    the two must agree, since the C++ and Python writers are compared against
    each other.
    """
    names = comp_name
    if not names:
        names = _create_component_names(n_components) if n_components > 1 else []
    if not names:
        return np.bytes_(f"{'':<16}")
    return np.bytes_("".join(f"{n:<16}" for n in names))


def _family_name(set_id, name):
    """Return the FAM object name corresponding to the unique set id and a list of
    subset names
    """
    return f"FAM_{set_id}_"


def _write_families(fm_group, tags, group_names=None):
    """Write MED family groups under FAS/[mesh_name]/NOEUD or ELEME.

    A family with no named groups must NOT have a GRO subgroup.
    GRO/NOM must be a H5T_ARRAY{[80] H5T_NATIVE_CHAR} dataset (one 80-char
    slot per group name), NOT a H5T_STRING/S80 dataset.

    If group_names is provided, the original HDF5 family directory name is
    reused instead of being regenerated by _family_name().
    """
    group_names = group_names or {}
    for set_id, name in tags.items():
        gname = group_names.get(set_id, _family_name(set_id, name))
        # Le nom de lien doit être un nom MED valide : pas de '/',
        # <= MED_NAME_SIZE (64) octets. Les libellés lisibles sont
        # stockés dans GRO/NOM, pas ici.
        gname = gname.replace("/", "_")
        if len(gname.encode("latin-1", "replace")) > 64:
            gname = f"FAM_{set_id}"
        family = fm_group.create_group(gname, track_order=True)
        family.attrs.create("NUM", set_id)

        if not name:
            continue

        group = family.create_group("GRO", track_order=True)
        group.attrs.create("NBR", len(name))

        dataset = group.create_dataset(
            "NOM", (len(name),), dtype=np.dtype(("i1", (80,)))
        )
        buf = np.full((len(name), 80), ord(" "), dtype="i1")
        for i, n in enumerate(name):
            name_bytes = n.encode("latin-1", "replace")
            if len(name_bytes) > 80:
                raise WriteError(
                    f"Family name '{n}' is too long for MED format (max 80 bytes)."
                )
            buf[i, : len(name_bytes)] = np.frombuffer(name_bytes, dtype="i1")
        dataset[...] = buf


def _series_step_name(ndt, nor):
    return f"{ndt:020d}{nor:020d}"


def _set_step_attrs(step, ndt, nor, pdt):
    for attr in ("NDT", "NOR", "PDT"):
        if attr in step.attrs:
            del step.attrs[attr]
    step.attrs.create("NDT", ndt)
    step.attrs.create("NOR", nor)
    step.attrs.create("PDT", pdt)


class SeriesWriter:
    """The Python twin of ``MedSeriesWriter``: the mesh with the first step, then one
    more step group (``NDT`` 2, 3, ... with the step's ``PDT`` as its time) in every
    field's ``CHA`` group. Use as a context manager."""

    def __init__(self, filename, med_version="4.1.0"):
        self._path = str(filename)
        self._version = med_version
        self._steps = 0
        self._shape = None
        self._fields = None
        self._closed = False

    def write(self, time, mesh):
        import os

        import h5py

        if self._closed:
            raise WriteError("MED series: the writer is finalized")
        shape = (len(mesh.points), [len(c.data) for c in mesh.cells])
        if self._steps and shape != self._shape:
            raise WriteError(
                f"MED series: step {self._steps}'s points or cells differ from the "
                "first step's; a file holds one mesh -- write one file per step with "
                "'{step}'"
            )
        if self._steps == 0:
            write(self._path, mesh, self._version)
            self._shape = shape
            with h5py.File(self._path, "r+") as f:
                self._fields = list(f["CHA"]) if "CHA" in f else []
                for name in self._fields:
                    _set_step_attrs(
                        f["CHA"][name][_series_step_name(1, -1)], 1, -1, time
                    )
        else:
            scratch = self._path + ".step.tmp"
            write(scratch, mesh, self._version)
            try:
                with h5py.File(scratch, "r") as src, h5py.File(self._path, "r+") as dst:
                    fields = list(src["CHA"]) if "CHA" in src else []
                    if fields != self._fields:
                        raise WriteError(
                            f"MED series: step {self._steps}'s fields differ from the "
                            "first step's"
                        )
                    ndt = self._steps + 1
                    for name in fields:
                        new_name = _series_step_name(ndt, -1)
                        src.copy(
                            src["CHA"][name][_series_step_name(1, -1)],
                            dst["CHA"][name],
                            name=new_name,
                        )
                        _set_step_attrs(dst["CHA"][name][new_name], ndt, -1, time)
            finally:
                os.remove(scratch)
        self._steps += 1

    def close(self):
        if self._closed:
            return
        if self._steps == 0:
            raise WriteError("MED series: no step was written")
        self._closed = True

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if exc[0] is None:
            self.close()
        else:
            self._closed = True
        return False
