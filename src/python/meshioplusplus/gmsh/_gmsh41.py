"""
I/O for Gmsh's msh format (version 4.1, as used by Gmsh 4.2.2+, and 4.2, the one of Gmsh 5),
cf. <http://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format>.

4.2 is 4.1 with the embedded entities of each entity after its bounding ones, a
``$Polytopes`` section for polygons and polyhedra, and the entries of the data and ghost
sections gathered in blocks. It is written when the mesh holds polygons or polyhedra.
"""

from functools import partial

import numpy as np

from .. import _read_limits as read_limits
from .._common import flat_rows, num_nodes_per_cell, raw_from_cell_data, warn
from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh
from .common import (
    KEPT_SECTIONS,
    POLYGON,
    POLYHEDRON,
    _capture_partitioned_entities_binary,
    _capture_section,
    _element_node_cell_data,
    _fast_forward_over_blank_lines,
    _fast_forward_to_end_block,
    _ghost_cell_data,
    _gmsh_to_meshio_order,
    _gmsh_to_meshio_type,
    _meshio_to_gmsh_order,
    _meshio_to_gmsh_type,
    _periodic_count,
    _periodic_end,
    _polytope_type,
    _read_data,
    _read_element_node_data,
    _read_physical_names,
    _remap_periodic,
    _split_element_node,
    _write_data,
    _write_data_42,
    _write_element_node_data,
    _write_kept_sections,
    _write_physical_names,
    checked_cell_data,
    point_data_from_raw,
)

c_int = np.dtype("i")
c_size_t = np.dtype("P")
c_double = np.dtype("d")


def _size_type(data_size):
    return np.dtype(f"u{data_size}")


def read_buffer(f, is_ascii: bool, data_size, version42=False):
    # The format is specified at
    # <http://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format>.

    # Initialize the optional data fields
    points = []
    blocks = None
    field_data = {}
    cell_data_raw = {}
    element_node = {}
    point_data_raw = {}
    physical_tags = None
    bounding_entities = None
    periodic = None
    point_params = None
    while True:
        # fast-forward over blank lines
        line, is_eof = _fast_forward_over_blank_lines(f)
        if is_eof:
            break

        if line[0] != "$":
            raise ReadError(f"Unexpected line {repr(line)}")

        environ = line[1:].strip()

        if environ == "PhysicalNames":
            _read_physical_names(f, field_data)
        elif environ == "Entities":
            # Read physical tags and information on bounding entities.
            # The information is passed to the processing of elements.
            physical_tags, bounding_entities = _read_entities(
                f, is_ascii, data_size, version42
            )
        elif environ == "Nodes":
            points, point_tags, point_entities, point_params = _read_nodes(
                f, is_ascii, data_size
            )
        elif environ == "Elements":
            blocks = _merge_blocks(_read_elements(f, is_ascii, data_size), blocks or [])
        elif version42 and environ == "Polytopes":
            blocks = _merge_blocks(
                blocks or [], _read_polytopes(f, is_ascii, data_size)
            )
        elif environ == "Periodic":
            if periodic is not None:
                raise ReadError("Gmsh: duplicate $Periodic section")
            periodic = _read_periodic(f, is_ascii, data_size)
        elif environ == "NodeData":
            _read_data(f, "NodeData", point_data_raw, data_size, is_ascii, version42)
        elif environ == "ElementData":
            _read_data(f, "ElementData", cell_data_raw, data_size, is_ascii, version42)
        elif environ == "ElementNodeData":
            _read_element_node_data(f, element_node, is_ascii, data_size, version42)
        elif is_ascii and environ in KEPT_SECTIONS:
            _capture_section(f, environ, field_data, version42)
        elif not is_ascii and environ == "PartitionedEntities":
            _capture_partitioned_entities_binary(f, data_size, field_data, version42)
        else:
            # From
            # <http://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format>:
            # ```
            # Any section with an unrecognized header is simply ignored: you can thus
            # add comments in a .msh file by putting them e.g. inside a
            # $Comments/$EndComments section.
            # ```
            # skip environment
            _fast_forward_to_end_block(f, environ)

    if blocks is None:
        raise ReadError("$Element section not found.")
    cells, cell_tags, cell_sets = _assemble_blocks(
        blocks, point_tags, physical_tags, bounding_entities, field_data
    )
    element_tags = [block[3] for block in blocks]
    point_data = point_data_from_raw(point_data_raw, point_tags + 1)
    cell_data = checked_cell_data(cells, cell_data_raw, element_tags)
    en_cell_data, en_field_data = _element_node_cell_data(
        cells, element_node, element_tags
    )
    cell_data.update(en_cell_data)
    field_data.update(en_field_data)
    cell_data.update(cell_tags)
    cell_data.update(_ghost_cell_data(field_data, element_tags))

    # Add node entity information to the point data
    point_data.update({"gmsh:dim_tags": point_entities})
    if point_params is not None:
        point_data["gmsh:parametric"] = point_params

    periodic = _remap_periodic(periodic, point_tags + 1)
    return Mesh(
        points,
        cells,
        point_data=point_data,
        cell_data=cell_data,
        field_data=field_data,
        cell_sets=cell_sets,
        gmsh_periodic=periodic,
    )


def _read_entities(f, is_ascii: bool, data_size, version42=False):
    # Read the entity section. Return physical tags of the entities, and (for
    # entities of dimension > 0) the bounding entities (so points that form
    # the boundary of a line etc).
    # Note that the bounding box of the entities is disregarded. Adding this
    # is not difficult, but for the moment, the entropy of adding more data
    # does not seem warranted.

    fromfile = partial(read_limits.fromfile, sep=" " if is_ascii else "")
    c_size_t = _size_type(data_size)
    physical_tags = ({}, {}, {}, {})
    bounding_entities = ({}, {}, {}, {})
    number = fromfile(f, c_size_t, 4)  # dims 0, 1, 2, 3
    for d, n in enumerate(number):
        for _ in range(n):
            (tag,) = fromfile(f, c_int, 1)
            fromfile(f, c_double, 3 if d == 0 else 6)  # discard bounding-box
            (num_physicals,) = fromfile(f, c_size_t, 1)
            physical_tags[d][tag] = list(fromfile(f, c_int, num_physicals))
            if d > 0:
                # Number of bounding entities
                num_BREP_ = fromfile(f, c_size_t, 1)[0]
                # Store bounding entities
                bounding_entities[d][tag] = fromfile(f, c_int, num_BREP_)
                if version42:  # (dim, tag) of each embedded entity: discarded
                    (num_embedded,) = fromfile(f, c_size_t, 1)
                    fromfile(f, c_int, 2 * int(num_embedded))

    _fast_forward_to_end_block(f, "Entities")
    return physical_tags, bounding_entities


def _read_nodes(f, is_ascii: bool, data_size):
    # Read node data: Node coordinates and tags.
    # Also find the entities of the nodes, and store this as point_data.
    # Note that entity tags are 1-offset within each dimension, thus it is
    # necessary to keep track of both tag and dimension of the entity

    fromfile = partial(read_limits.fromfile, sep=" " if is_ascii else "")
    c_size_t = _size_type(data_size)

    # numEntityBlocks numNodes minNodeTag maxNodeTag (all size_t)
    num_entity_blocks, total_num_nodes, _, _ = fromfile(f, c_size_t, 4)

    total_num_nodes = read_limits.check_count(total_num_nodes, f, "nodes", 4)
    points = np.empty((total_num_nodes, 3), dtype=float)
    tags = np.empty(total_num_nodes, dtype=int)
    dim_tags = np.empty((total_num_nodes, 2), dtype=int)
    params = None  # gmsh:parametric, when a node block is parametric

    # To save the entity block id for each node, initialize an array here,
    # populate it with num_nodes
    idx = 0
    for _ in range(num_entity_blocks):
        # entityDim(int) entityTag(int) parametric(int) numNodes(size_t)
        dim, entity_tag, parametric = fromfile(f, c_int, 3)
        if parametric not in (0, 1):
            raise ReadError("Gmsh: a node block's parametric flag is not 0 or 1")
        # A parametric node carries as many parameters as its entity's dimension
        # (u on a curve, u v on a surface, u v w in a volume).
        nparam = int(dim) if parametric else 0
        if nparam > 3:
            raise ReadError("Gmsh: node entity dimension outside 0..3")
        num_nodes = int(fromfile(f, c_size_t, 1)[0])

        # From <http://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format>:
        # > [...] tags can be "sparse", i.e., do not have to constitute a continuous
        # > list of numbers (the format even allows them to not be ordered).
        #
        # Following https://github.com/nschloe/meshio/issues/388, we read the tags and
        # populate the points array accordingly, thereby preserving the order of indices
        # of nodes/points.
        ixx = slice(idx, idx + num_nodes)
        tags[ixx] = fromfile(f, c_size_t, num_nodes) - 1

        # Store the point densely and in the order in which they appear in the file.
        # x(double) y(double) z(double) (* numNodes)
        record = fromfile(f, c_double, num_nodes * (3 + nparam)).reshape(
            (num_nodes, 3 + nparam)
        )
        points[ixx] = record[:, :3]
        if nparam:
            if params is None:
                params = np.full((total_num_nodes, 3), np.nan)
            params[ixx, :nparam] = record[:, 3:]

        # Entity tag and entity dimension of the nodes. Stored as point-data.
        dim_tags[ixx, 0] = dim
        dim_tags[ixx, 1] = entity_tag
        idx += num_nodes

    _fast_forward_to_end_block(f, "Nodes")

    return points, tags, dim_tags, params


def _read_elements(f, is_ascii, data_size):
    """The blocks of ``$Elements``: ``(entity dimension, entity tag, cell type, element
    tags, node tags)`` each."""
    fromfile = partial(read_limits.fromfile, sep=" " if is_ascii else "")
    c_size_t = _size_type(data_size)

    # numEntityBlocks numElements minElementTag maxElementTag (all size_t)
    num_entity_blocks, _, _, _ = fromfile(f, c_size_t, 4)
    read_limits.check_count(num_entity_blocks, f, "element blocks", 8)

    blocks = []
    for _ in range(num_entity_blocks):
        # entityDim(int) entityTag(int) elementType(int) numElements(size_t)
        dim, tag, type_ele = fromfile(f, c_int, 3)
        (num_ele,) = fromfile(f, c_size_t, 1)
        read_limits.check_count(num_ele, f, "elements", 2)
        tpe = _gmsh_to_meshio_type[type_ele]
        num_nodes_per_ele = num_nodes_per_cell[tpe]
        d = fromfile(f, c_size_t, int(num_ele * (1 + num_nodes_per_ele))).reshape(
            (num_ele, -1)
        )
        blocks.append((dim, tag, tpe, d[:, 0], d[:, 1:].astype(np.int64)))

    _fast_forward_to_end_block(f, "Elements")
    return blocks


def _read_polytopes(f, is_ascii, data_size):
    """The blocks of ``$Polytopes`` (format 4.2), as :func:`_read_elements` returns them but
    with a list of node tags per polygon, or a list of faces per polyhedron. The simplices
    a polytope may carry are its subdivision, which nothing here keeps."""
    fromfile = partial(read_limits.fromfile, sep=" " if is_ascii else "")
    c_size_t = _size_type(data_size)

    # numEntityBlocks numPolytopes minTag maxTag (all size_t)
    num_entity_blocks = fromfile(f, c_size_t, 4)[0]
    read_limits.check_count(num_entity_blocks, f, "polytope blocks", 4)

    blocks = []
    for _ in range(num_entity_blocks):
        # entityDim(int) entityTag(int) elementType(int) numPolytopes(size_t)
        dim, tag, kind = fromfile(f, c_int, 3)
        if kind not in (POLYGON, POLYHEDRON):
            raise ReadError(f"Gmsh: $Polytopes holds elements of type {kind}")
        num = int(fromfile(f, c_size_t, 1)[0])
        length = int(fromfile(f, c_size_t, num + 1)[-1])
        words = iter(fromfile(f, c_size_t, length).tolist())
        tags = []
        rows = []

        def nodes():
            row = [next(words) for _ in range(next(words))]
            return np.array(row, dtype=np.int64)

        try:
            for _ in range(num):
                tags.append(next(words))
                if kind == POLYGON:
                    rows.append(nodes())
                else:
                    rows.append([nodes() for _ in range(next(words))])
                for _ in range(next(words) * (3 if kind == POLYGON else 4)):
                    next(words)
        except StopIteration:
            raise ReadError(
                "Gmsh: $Polytopes records run past their last offset"
            ) from None
        if next(words, None) is not None:
            raise ReadError("Gmsh: $Polytopes records end before their last offset")
        tpe = "polygon" if kind == POLYGON else "polyhedron"
        blocks.append((dim, tag, tpe, np.array(tags, dtype=np.int64), rows))

    _fast_forward_to_end_block(f, "Polytopes")
    return blocks


def _merge_blocks(elements, polytopes):
    """The blocks of ``$Elements`` and ``$Polytopes`` in one order: each section keeps its
    own, and a polytope block precedes the element blocks whose first tag is larger. The
    writer tags the cells in the mesh's order, so its block order comes back. Twin of
    ``gmsh_block_order_42`` in ``gmsh.cpp``."""

    def first(block):
        return int(block[3][0]) if len(block[3]) else -1

    out = []
    left = list(polytopes)
    for block in elements:
        while left and first(left[0]) < first(block):
            out.append(left.pop(0))
        out.append(block)
    return out + left


def _assemble_blocks(blocks, point_tags, physical_tags, bounding_entities, field_data):
    """Cells, tag data and cell sets from the blocks of a file."""
    # Inverse point tags
    inv_tags = read_limits.Numbering(point_tags)

    def rows(nodes):
        found = inv_tags(nodes - 1)
        if (found < 0).any():
            raise ReadError("Gmsh: an element names a node outside $Nodes")
        return found

    cells = []
    physical = []
    geometrical = []
    bounding = []
    cell_sets = {name: [] for name in field_data}
    for dim, tag, tpe, tags, nodes in blocks:
        num = len(tags)
        if tpe == "polygon":
            cells.append(CellBlock(tpe, [rows(row) for row in nodes]))
        elif tpe == "polyhedron":
            cells.append(CellBlock(tpe, [[rows(row) for row in c] for c in nodes]))
        else:
            cells.append(CellBlock(tpe, _gmsh_to_meshio_order(tpe, rows(nodes))))

        # Find physical tag, if defined; only the first of several is kept.
        physicals = physical_tags[dim].get(tag, []) if physical_tags else []
        physical.append(np.full(num, physicals[0] if physicals else 0, int))
        geometrical.append(np.full(num, tag, int))
        for name, cell_set in cell_sets.items():
            group = field_data[name]
            inside = group[1] == dim and group[0] in physicals
            cell_set.append(np.arange(num if inside else 0, dtype=np.uint64))
        # Bounding entities (of lower dimension) if defined. Points have none.
        if bounding_entities:
            bounding.append(bounding_entities[dim].get(tag, None) if dim > 0 else None)

    cell_data = {}
    if any(block.any() for block in physical):
        cell_data["gmsh:physical"] = physical
    if blocks:
        cell_data["gmsh:geometrical"] = geometrical
    # The bounding entities are stored in the cell_sets.
    if bounding:
        cell_sets["gmsh:bounding_entities"] = bounding
    return cells, cell_data, cell_sets


def _read_periodic(f, is_ascii, data_size):
    fromfile = partial(read_limits.fromfile, sep=" " if is_ascii else "")
    c_size_t = _size_type(data_size)
    periodic = []
    # numPeriodicLinks(size_t)
    num_periodic = _periodic_count(f, fromfile(f, c_size_t, 1)[0])
    for _ in range(num_periodic):
        # entityDim(int) entityTag(int) entityTagMaster(int)
        edim, stag, mtag = fromfile(f, c_int, 3)
        # numAffine(size_t) value(double) ...
        num_affine = int(fromfile(f, c_size_t, 1)[0])
        if num_affine not in (0, 16):
            raise ReadError("Gmsh $Periodic: affine must have 0 or 16 coefficients")
        affine = fromfile(f, c_double, num_affine)
        # numCorrespondingNodes(size_t)
        num_nodes = _periodic_count(
            f, fromfile(f, c_size_t, 1)[0], 2 if is_ascii else 2 * c_size_t.itemsize
        )
        # nodeTag(size_t) nodeTagMaster(size_t) ...
        slave_master = fromfile(f, c_size_t, num_nodes * 2).reshape(-1, 2)
        periodic.append([edim, (stag, mtag), affine, slave_master])

    _periodic_end(f)
    return periodic


def _block_entities(mesh, block_tags=None):
    """One entity per cell block, for a mesh that brings no entity tags.

    The twin of the C++ writer's ``gmsh_synthesize_tags_41``: a block keeps its
    region tag (``block_tags``) as its entity tag while that tag is positive
    and no earlier block of the same dimension holds it; every other block is
    given the smallest positive tag still free in its dimension, in block
    order. A point belongs to the highest-dimension block touching it (ties go
    to the earlier block); points no block touches keep ``(0, 0)``. Returns the
    ``gmsh:dim_tags`` array and the per-block ``gmsh:geometrical`` list.
    """
    nblocks = len(mesh.cells)
    if block_tags is None:
        block_tags = [0] * nblocks
    taken = set()
    entity_tag = [0] * nblocks
    placed = [False] * nblocks
    for b, block in enumerate(mesh.cells):
        key = (block.dim, int(block_tags[b]))
        if block_tags[b] > 0 and key not in taken:
            taken.add(key)
            entity_tag[b] = int(block_tags[b])
            placed[b] = True
    next_free = {}
    for b, block in enumerate(mesh.cells):
        if placed[b]:
            continue
        candidate = next_free.get(block.dim, 1)
        while (block.dim, candidate) in taken:
            candidate += 1
        next_free[block.dim] = candidate
        taken.add((block.dim, candidate))
        entity_tag[b] = candidate
    n = len(mesh.points)
    point_dim = np.full(n, -1, dtype=np.int64)
    point_tag = np.zeros(n, dtype=np.int64)
    for block, tag in zip(mesh.cells, entity_tag):
        data = block.data
        if isinstance(data, np.ndarray) and data.size:
            idx = np.unique(data.reshape(-1))
        else:
            if block.type.startswith("polyhedron"):
                data = [face for faces in data for face in faces]
            idx = np.unique(np.concatenate(data)) if len(data) else []
        idx = np.asarray(idx, dtype=np.int64)
        idx = idx[(idx >= 0) & (idx < n)]
        higher = point_dim[idx] < block.dim
        point_dim[idx[higher]] = block.dim
        point_tag[idx[higher]] = tag
    dim_tags = np.column_stack([np.maximum(point_dim, 0), point_tag])
    geometrical = [
        np.full(len(block), tag, dtype=np.int64)
        for block, tag in zip(mesh.cells, entity_tag)
    ]
    return dim_tags, geometrical


def _split_by_physical(mesh):
    """Split every block whose ``gmsh:physical`` tags differ into one per tag.

    The twin of the C++ writer's ``gmsh_split_blocks_by_tag_41`` (roadmap
    6.1.2): a 4.1 element block lives on one entity with one physical group,
    so a block several regions share becomes several. Sub-blocks follow the
    order their tags first appear in, each keeping its cells in order, and every
    cell data array is split alike. Returns ``(cells, cell_data, tags)``, or
    ``None`` when every block is uniform or a block cannot be split (a cell
    array of the wrong length).
    """
    physical = mesh.cell_data["gmsh:physical"]
    groups = []
    any_split = False
    for block, tags in zip(mesh.cells, physical):
        tags = np.asarray(tags).reshape(-1)
        order = {}
        for c, t in enumerate(tags.tolist()):
            order.setdefault(t, []).append(c)
        groups.append(list(order.items()))
        if len(order) > 1:
            any_split = True
    if not any_split:
        return None
    for data in mesh.cell_data.values():
        if len(data) != len(mesh.cells):
            return None
        for block, arr, grp in zip(mesh.cells, data, groups):
            if len(grp) > 1 and (np.ndim(arr) == 0 or len(arr) != len(block)):
                return None
    cells = []
    cell_data = {name: [] for name in mesh.cell_data}
    tags_out = []
    for b, (block, grp) in enumerate(zip(mesh.cells, groups)):
        if len(grp) <= 1:
            cells.append(block)
            for name, data in mesh.cell_data.items():
                cell_data[name].append(data[b])
            tags_out.append(grp[0][0] if grp else 0)
            continue
        for tag, idx in grp:
            idx = np.asarray(idx, dtype=np.int64)
            if isinstance(block.data, np.ndarray):
                cells.append(CellBlock(block.type, block.data[idx]))
            else:
                cells.append(CellBlock(block.type, [block.data[i] for i in idx]))
            for name, data in mesh.cell_data.items():
                cell_data[name].append(np.asarray(data[b])[idx])
            tags_out.append(tag)
    return cells, cell_data, tags_out


def write(filename, mesh, float_fmt=".16e", binary=True, region_groups=False):
    """Writes msh files, cf.
    <http://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format>.

    A mixed mesh (several cell blocks) with no ``gmsh:dim_tags`` and no
    ``gmsh:geometrical`` gets one entity per block, as the C++ writer does.
    With ``region_groups`` (``gmsh:physical`` synthesised from the mesh's
    regions), a block several regions share is split into one per region and
    every block becomes an entity carrying its region's physical group.
    """
    mesh_point_data = mesh.point_data
    mesh_cell_data = mesh.cell_data
    cells = mesh.cells
    cell_sets = mesh.cell_sets
    if "gmsh:dim_tags" not in mesh.point_data and region_groups:
        split = _split_by_physical(mesh)
        if split is not None:
            cells, mesh_cell_data, block_tags = split
            cell_sets = {
                k: v for k, v in cell_sets.items() if k != "gmsh:bounding_entities"
            }
        else:
            mesh_cell_data = dict(mesh_cell_data)
            block_tags = []
            for b, (block, tags) in enumerate(
                zip(cells, mesh_cell_data["gmsh:physical"])
            ):
                tags = np.asarray(tags).reshape(-1)
                tag = int(tags[0]) if tags.size else 0
                if tags.size and np.any(tags != tag):
                    warn(
                        f"Gmsh writer: cell block {b} ('{block.type}') spans more "
                        "than one region; no single physical tag can be written "
                        "for it in format 4.1"
                    )
                    tag = 0
                    mesh_cell_data["gmsh:physical"] = list(
                        mesh_cell_data["gmsh:physical"]
                    )
                    mesh_cell_data["gmsh:physical"][b] = np.zeros(
                        len(block), dtype=np.int64
                    )
                block_tags.append(tag)
        view = Mesh(mesh.points, cells)
        dim_tags, geometrical = _block_entities(view, block_tags)
        mesh_point_data = dict(mesh.point_data)
        mesh_point_data["gmsh:dim_tags"] = dim_tags
        mesh_cell_data = dict(mesh_cell_data)
        mesh_cell_data["gmsh:geometrical"] = geometrical
    elif (
        "gmsh:dim_tags" not in mesh.point_data
        and "gmsh:geometrical" not in mesh.cell_data
        and len(mesh.cells) > 1
        and len(mesh.points) > 0
    ):
        dim_tags, geometrical = _block_entities(mesh)
        mesh_point_data = dict(mesh.point_data)
        mesh_point_data["gmsh:dim_tags"] = dim_tags
        mesh_cell_data = dict(mesh.cell_data)
        mesh_cell_data["gmsh:geometrical"] = geometrical

    # Filter the point data: gmsh:dim_tags are tags, the rest is actual point data.
    point_data = {}
    for key, d in mesh_point_data.items():
        if key not in ["gmsh:dim_tags"]:
            point_data[key] = d

    # Split the cell data: gmsh:physical and gmsh:geometrical are tags, the rest is
    # actual cell data.
    tag_data = {}
    cell_data = {}
    for key, d in mesh_cell_data.items():
        if key in ["gmsh:physical", "gmsh:geometrical", "cell_tags"]:
            tag_data[key] = d
        else:
            cell_data[key] = d
    cell_data, element_node = _split_element_node(cell_data, mesh.field_data)
    # Polygons and polyhedra exist from format 4.2 on; any other mesh is written as 4.1,
    # which every Gmsh since 4.2.2 reads.
    version42 = any(_polytope_type(c.type) is not None for c in cells)

    with open(filename, "wb") as fh:
        file_type = 1 if binary else 0
        data_size = c_size_t.itemsize
        fh.write(b"$MeshFormat\n")
        version = "4.2" if version42 else "4.1"
        fh.write(f"{version} {file_type} {data_size}\n".encode())
        if binary:
            np.array([1], dtype=c_int).tofile(fh)
            fh.write(b"\n")
        fh.write(b"$EndMeshFormat\n")

        if mesh.field_data:
            _write_physical_names(fh, mesh.field_data)

        _write_entities(
            fh, cells, tag_data, cell_sets, mesh_point_data, binary, version42
        )
        _write_nodes(fh, mesh.points, cells, mesh_point_data, float_fmt, binary)
        _write_elements(fh, cells, tag_data, binary)
        if version42:
            _write_polytopes(fh, cells, tag_data, binary)
        if mesh.gmsh_periodic is not None:
            _write_periodic(fh, mesh.gmsh_periodic, float_fmt, binary)

        _write_kept_sections(fh, mesh.field_data, binary, version42)
        if version42:
            _write_data_sections_42(
                fh, cells, point_data, cell_data, element_node, binary
            )
            return
        for name, dat in point_data.items():
            _write_data(fh, "NodeData", name, dat, binary)
        cell_data_raw = raw_from_cell_data(cell_data)
        for name, dat in cell_data_raw.items():
            _write_data(fh, "ElementData", name, dat, binary)
        for name, (blocks, comp) in element_node.items():
            _write_element_node_data(fh, name, blocks, comp, binary)


def _write_data_sections_42(fh, cells, point_data, cell_data, element_node, binary):
    """The data sections of a 4.2 file."""
    for name, dat in point_data.items():
        dat = flat_rows(dat)
        width = dat.shape[1] if dat.ndim > 1 else 1
        _write_data_42(fh, "NodeData", name, width, [(None, None, dat)], binary)
    for name, dat in raw_from_cell_data(cell_data).items():
        dat = flat_rows(dat)
        width = dat.shape[1] if dat.ndim > 1 else 1
        _write_data_42(fh, "ElementData", name, width, [(None, None, dat)], binary)
    for name, (blocks, comp) in element_node.items():
        rows = []
        for cell, block in zip(cells, blocks):
            block = np.asarray(block, dtype=float).reshape(len(block), -1)
            kind = _polytope_type(cell.type) or _meshio_to_gmsh_type[cell.type]
            rows.append((kind, block.shape[1] // comp if comp else 0, block))
        _write_data_42(fh, "ElementNodeData", name, comp, rows, binary)


def _write_entities(
    fh, cells, tag_data, cell_sets, point_data, binary, version42=False
):
    """Write entity section in a .msh file.

    The entity section links up to three kinds of information:
        1) The geometric objects represented in the mesh.
        2) Physical tags of geometric objects. This data will be a subset
           of that represented in 1)
        3) Which geometric objects form the boundary of this object.
           The boundary is formed of objects with dimension 1 less than
           the current one. A boundary can only be specified for objects of
           dimension at least 1.

    The entities of all geometric objects is pulled from
    point_data['gmsh:dim_tags']. For details, see the function _write_nodes().

    Physical tags are specified as tag_data, while the boundary of a geometric
    object is specified in cell_sets.

    """

    # The data format for the entities section is
    #
    #    numPoints(size_t) numCurves(size_t)
    #      numSurfaces(size_t) numVolumes(size_t)
    #    pointTag(int) X(double) Y(double) Z(double)
    #      numPhysicalTags(size_t) physicalTag(int) ...
    #    ...
    #    curveTag(int) minX(double) minY(double) minZ(double)
    #      maxX(double) maxY(double) maxZ(double)
    #      numPhysicalTags(size_t) physicalTag(int) ...
    #      numBoundingPoints(size_t) pointTag(int) ...
    #    ...
    #    surfaceTag(int) minX(double) minY(double) minZ(double)
    #      maxX(double) maxY(double) maxZ(double)
    #      numPhysicalTags(size_t) physicalTag(int) ...
    #      numBoundingCurves(size_t) curveTag(int) ...
    #    ...
    #    volumeTag(int) minX(double) minY(double) minZ(double)
    #      maxX(double) maxY(double) maxZ(double)
    #      numPhysicalTags(size_t) physicalTag(int) ...
    #      numBoundngSurfaces(size_t) surfaceTag(int) ...

    # The entities section is built on the node entities (and the cell-block
    # entities, below). If the node entities are not available, we leave this
    # section blank.
    if "gmsh:dim_tags" not in point_data:
        return

    fh.write(b"$Entities\n")

    # Array of dimension and entity tag per cell block.
    cell_dim_tags = np.empty((len(cells), 2), dtype=int)
    for ci, cell_block in enumerate(cells):
        cell_dim_tags[ci] = [
            cell_block.dim,
            tag_data["gmsh:geometrical"][ci][0],
        ]

    # Array of dimension and entity tag per node. Entity tags are reset for each
    # dimension, so the pair identifies an entity. The entity set is the union of
    # the node entities and the cell-block entities: a curve whose only nodes
    # sit on its end points owns none of its own, yet carries line elements (and
    # so does every block of a mixed mesh whose nodes belong to a higher entity).
    # Uniquify, so that each row in node_dim_tags represent a unique entity.
    node_dim_tags = np.unique(
        np.vstack(
            [np.asarray(point_data["gmsh:dim_tags"]).reshape(-1, 2), cell_dim_tags]
        ),
        axis=0,
    )

    # Write number of entities per dimension
    num_occ = np.bincount(node_dim_tags[:, 0], minlength=4)
    if num_occ.size > 4:
        raise ValueError("Encountered entity with dimension > 3")

    if binary:
        num_occ.astype(c_size_t).tofile(fh)
    else:
        fh.write(f"{num_occ[0]} {num_occ[1]} {num_occ[2]} {num_occ[3]}\n".encode())

    # We will only deal with bounding entities if this information is available
    has_bounding_elements = "gmsh:bounding_entities" in cell_sets

    # The node entities form a superset of cell entities. Write entity information
    # based on nodes, supplement with cell information when there is a matcihng
    # cell block.
    for dim, tag in node_dim_tags:
        # Find the matching cell block, if it exists
        matching_cell_block = np.nonzero(
            np.logical_and(cell_dim_tags[:, 0] == dim, cell_dim_tags[:, 1] == tag)
        )[0]
        if matching_cell_block.size > 1:
            # It is not 100% clear if this is not permissible, but the current
            # implementation for sure does not allow it.
            raise ValueError("Encountered non-unique CellBlock dim_tag")

        # The information to be written varies according to entity dimension,
        # whether entity has a physical tag, and between ascii and binary.
        # The resulting code is a bit ugly, but no simpler and clean option
        # seems possible.

        # Entity tag
        if binary:
            np.array([tag], dtype=c_int).tofile(fh)
        else:
            fh.write(f"{tag} ".encode())

        # Min-max coordinates for the entity. For now, simply put zeros here,
        # and hope that gmsh does not complain. To expand this, the point
        # coordinates must be made available to this function; the bounding
        # box can then be found by a min-max over the points of the matching
        # cell.
        if dim == 0:
            # Bounding box is a point
            if binary:
                np.zeros(3, dtype=c_double).tofile(fh)
            else:
                fh.write(b"0 0 0 ")
        else:
            # Bounding box has six coordinates
            if binary:
                np.zeros(6, dtype=c_double).tofile(fh)
            else:
                fh.write(b"0 0 0 0 0 0 ")

        # If there is a corresponding cell block, write physical tags (if any)
        # and bounding entities (if any)
        if matching_cell_block.size > 0 and "gmsh:physical" in tag_data:
            # entity has a physical tag, write this
            # ASSUMPTION: There is a single physical tag for this
            physical_tag = tag_data["gmsh:physical"][matching_cell_block[0]][0]
            if binary:
                np.array([1], dtype=c_size_t).tofile(fh)
                np.array([physical_tag], dtype=c_int).tofile(fh)
            else:
                fh.write(f"1 {physical_tag} ".encode())
        else:
            # The number of physical tags is zero
            if binary:
                np.array([0], dtype=c_size_t).tofile(fh)
            else:
                fh.write(b"0 ")

        if dim > 0:
            # Entities not of the lowest dimension can have their
            # bounding elements (of dimension one less) specified
            if has_bounding_elements and matching_cell_block.size > 0:
                # The bounding element should be a list
                bounds = cell_sets["gmsh:bounding_entities"][matching_cell_block[0]]
                num_bounds = 0 if bounds is None else len(bounds)
                if num_bounds > 0:
                    if binary:
                        np.array(num_bounds, dtype=c_size_t).tofile(fh)
                        np.array(bounds, dtype=c_int).tofile(fh)
                    else:
                        fh.write(f"{num_bounds} ".encode())
                        for bi in bounds:
                            fh.write(f"{bi} ".encode())
                else:
                    # Register that there are no bounding elements
                    if binary:
                        np.array([0], dtype=c_size_t).tofile(fh)
                    else:
                        fh.write(b"0 " if version42 else b"0")

            else:
                # Register that there are no bounding elements
                if binary:
                    np.array([0], dtype=c_size_t).tofile(fh)
                else:
                    fh.write(b"0 " if version42 else b"0")
            if version42:
                # No embedded entities
                if binary:
                    np.array([0], dtype=c_size_t).tofile(fh)
                else:
                    fh.write(b"0")
        # If ascii, enforce line change
        if not binary:
            fh.write(b"\n")

    if binary:
        fh.write(b"\n")
    # raise NotImplementedError
    fh.write(b"$EndEntities\n")


def _write_nodes(fh, points, cells, point_data, float_fmt, binary):
    """Write node information.

    If data on dimension and tags of the geometric entities which the nodes belong to
    is available available, the nodes will be grouped accordingly. This data is
    specified as point_data, using the key 'gmsh:dim_tags' and data as an
    num_points x 2 numpy array (first column is the dimension of the geometric entity
    of this node, second is the tag).

    If dim_tags are not available, all nodes will be assigned the same tag of 0. This
    only makes sense if a single cell block is present in the mesh; an error will be
    raised if len(cells) > 1.

    """
    if points.shape[1] == 2:
        # msh4 requires 3D points, but 2D points given.
        # Appending 0 third component.
        points = np.column_stack([points, np.zeros_like(points[:, 0])])

    fh.write(b"$Nodes\n")

    # The format for the nodes section is
    #
    # $Nodes
    #   numEntityBlocks(size_t) numNodes(size_t) minNodeTag(size_t) maxNodeTag(size_t)
    #   entityDim(int) entityTag(int) parametric(int; 0 or 1)
    #   numNodesInBlock(size_t)
    #     nodeTag(size_t)
    #     ...
    #     x(double) y(double) z(double)
    #        < u(double; if parametric and entityDim >= 1) >
    #        < v(double; if parametric and entityDim >= 2) >
    #        < w(double; if parametric and entityDim == 3) >
    #     ...
    #   ...
    # $EndNodes
    #
    n = points.shape[0]
    min_tag = 1
    max_tag = n
    is_parametric = 0

    # If node (entity) tag and dimension is available, we make a list of unique
    # combinations thereof, and a map from the full node set to the unique
    # set.
    if "gmsh:dim_tags" in point_data:
        # reverse_index_map maps from all nodes to their respective representation in
        # (the uniquified) node_dim_tags. This approach works for general orderings of
        # the nodes
        node_dim_tags, reverse_index_map = np.unique(
            point_data["gmsh:dim_tags"],
            axis=0,
            return_inverse=True,
        )
    else:
        # If entity information is not provided, we will assign the same entity for all
        # nodes. This only makes sense if the cells are of a single type
        if len(cells) != 1:
            raise WriteError(
                "Specify entity information (gmsh:dim_tags in point_data) "
                + "to deal with more than one cell type. "
            )

        dim = cells[0].dim
        tag = 0
        node_dim_tags = np.array([[dim, tag]])
        # All nodes map to the (single) dimension-entity object
        reverse_index_map = np.full(n, 0, dtype=int)

    num_blocks = node_dim_tags.shape[0]

    # First write preamble
    if binary:
        if points.dtype != c_double:
            warn(f"Binary Gmsh needs c_double points (got {points.dtype}). Converting.")
            points = points.astype(c_double)
        np.array([num_blocks, n, min_tag, max_tag], dtype=c_size_t).tofile(fh)
    else:
        fh.write(f"{num_blocks} {n} {min_tag} {max_tag}\n".encode())

    for j in range(num_blocks):
        dim, tag = node_dim_tags[j]

        node_tags = np.nonzero(reverse_index_map == j)[0]
        num_points_this = node_tags.size

        if binary:
            np.array([dim, tag, is_parametric], dtype=c_int).tofile(fh)
            np.array([num_points_this], dtype=c_size_t).tofile(fh)
            (node_tags + 1).astype(c_size_t).tofile(fh)
            points[node_tags].tofile(fh)
        else:
            fh.write(f"{dim} {tag} {is_parametric} {num_points_this}\n".encode())
            (node_tags + 1).astype(c_size_t).tofile(fh, "\n", "%d")
            fh.write(b"\n")
            np.savetxt(fh, points[node_tags], delimiter=" ", fmt="%" + float_fmt)

    if binary:
        fh.write(b"\n")

    fh.write(b"$EndNodes\n")


def _write_elements(fh, cells, tag_data, binary: bool) -> None:
    """write the $Elements block

    $Elements
      numEntityBlocks(size_t)
      numElements(size_t) minElementTag(size_t) maxElementTag(size_t)
      entityDim(int) entityTag(int) elementType(int; see below) numElementsInBlock(size_t)
        elementTag(size_t) nodeTag(size_t) ...
        ...
      ...
    $EndElements
    """
    fh.write(b"$Elements\n")

    # Polygons and polyhedra have a section of their own; tags follow the mesh's block
    # order across both, and so do the rows of the data sections.
    ordinary = [c for c in cells if _polytope_type(c.type) is None]
    total_num_cells = sum(len(c) for c in ordinary)
    num_blocks = len(ordinary)
    min_element_tag = 1
    max_element_tag = total_num_cells
    if binary:
        np.array(
            [num_blocks, total_num_cells, min_element_tag, max_element_tag],
            dtype=c_size_t,
        ).tofile(fh)

        tag0 = 1
        for ci, cell_block in enumerate(cells):
            if _polytope_type(cell_block.type) is not None:
                tag0 += len(cell_block)
                continue
            node_idcs = _meshio_to_gmsh_order(cell_block.type, cell_block.data)
            if node_idcs.dtype != c_size_t:
                # Binary Gmsh needs c_size_t. Converting."
                node_idcs = node_idcs.astype(c_size_t)

            # entityDim(int) entityTag(int) elementType(int)
            # numElementsBlock(size_t)

            # The entity tag should be equal within a CellBlock
            if "gmsh:geometrical" in tag_data:
                entity_tag = tag_data["gmsh:geometrical"][ci][0]
            else:
                entity_tag = 0

            cell_type = _meshio_to_gmsh_type[cell_block.type]
            np.array([cell_block.dim, entity_tag, cell_type], dtype=c_int).tofile(fh)
            n = node_idcs.shape[0]
            np.array([n], dtype=c_size_t).tofile(fh)

            if node_idcs.dtype != c_size_t:
                warn(
                    f"Binary Gmsh cells need c_size_t (got {node_idcs.dtype}). "
                    + "Converting."
                )
                node_idcs = node_idcs.astype(c_size_t)

            np.column_stack(
                [
                    np.arange(tag0, tag0 + n, dtype=c_size_t),
                    # increment indices by one to conform with gmsh standard
                    node_idcs + 1,
                ]
            ).tofile(fh)
            tag0 += n

        fh.write(b"\n")
    else:
        fh.write(
            "{} {} {} {}\n".format(
                num_blocks, total_num_cells, min_element_tag, max_element_tag
            ).encode()
        )

        tag0 = 1
        for ci, cell_block in enumerate(cells):
            if _polytope_type(cell_block.type) is not None:
                tag0 += len(cell_block)
                continue
            node_idcs = _meshio_to_gmsh_order(cell_block.type, cell_block.data)

            # entityDim(int) entityTag(int) elementType(int) numElementsBlock(size_t)

            # The entity tag should be equal within a CellBlock
            if "gmsh:geometrical" in tag_data:
                entity_tag = tag_data["gmsh:geometrical"][ci][0]
            else:
                entity_tag = 0

            cell_type = _meshio_to_gmsh_type[cell_block.type]
            n = len(cell_block.data)
            fh.write(f"{cell_block.dim} {entity_tag} {cell_type} {n}\n".encode())
            np.savetxt(
                fh,
                # Gmsh indexes from 1 not 0
                np.column_stack([np.arange(tag0, tag0 + n), node_idcs + 1]),
                "%d",
                " ",
            )
            tag0 += n

    fh.write(b"$EndElements\n")


def _write_polytopes(fh, cells, tag_data, binary):
    """The ``$Polytopes`` section (format 4.2), a block per block of polygons or
    polyhedra, without the subdivision into simplices Gmsh lets each of them carry

    $Polytopes
      numEntityBlocks(size_t) numPolytopes(size_t) minTag(size_t) maxTag(size_t)
      entityDim(int) entityTag(int) elementType(int; 34 or 35) numPolytopesInBlock(size_t)
        offset(size_t) ... (numPolytopesInBlock + 1, of the records that follow)
        tag(size_t) numNodes(size_t) nodeTag(size_t) ... numSimplices(size_t) ...
          (a polyhedron: numFaces(size_t) before its faces' numNodes and nodeTags)
        ...
      ...
    $EndPolytopes
    """
    blocks = []
    tag = 1
    for ci, cell_block in enumerate(cells):
        kind = _polytope_type(cell_block.type)
        if kind is not None and len(cell_block):
            entity = 0
            if "gmsh:geometrical" in tag_data:
                entity = int(tag_data["gmsh:geometrical"][ci][0])
            records = []
            for k, cell in enumerate(cell_block.data):
                faces = [cell] if kind == POLYGON else cell
                record = [tag + k] if kind == POLYGON else [tag + k, len(faces)]
                for face in faces:
                    record.append(len(face))
                    record.extend(int(p) + 1 for p in face)
                record.append(0)  # simplices
                records.append(record)
            blocks.append((cell_block.dim, entity, kind, records))
        tag += len(cell_block)

    def integers(values, dtype=c_size_t, end="\n"):
        if binary:
            np.array(values, dtype=dtype).tofile(fh)
        else:
            fh.write((" ".join(str(v) for v in values) + end).encode())

    fh.write(b"$Polytopes\n")
    tags = [record[0] for *_, records in blocks for record in records] or [0]
    integers([len(blocks), sum(len(b[3]) for b in blocks), tags[0], tags[-1]])
    for dim, entity, kind, records in blocks:
        integers([dim, entity, kind], c_int, " ")
        integers([len(records)])
        integers(np.cumsum([0] + [len(record) for record in records]).tolist())
        for record in records:
            integers(record)
    if binary:
        fh.write(b"\n")
    fh.write(b"$EndPolytopes\n")


def _write_periodic(fh, periodic, float_fmt: str, binary: bool) -> None:
    """write the $Periodic block

    specified as

    $Periodic
      numPeriodicLinks(size_t)
      entityDim(int) entityTag(int) entityTagMaster(int)
      numAffine(size_t) value(double) ...
      numCorrespondingNodes(size_t)
        nodeTag(size_t) nodeTagMaster(size_t)
        ...
      ...
    $EndPeriodic

    """

    def tofile(fh, value, dtype, **kwargs):
        ary = np.array(value, dtype=dtype)
        if binary:
            ary.tofile(fh)
        else:
            ary = np.atleast_2d(ary)
            fmt = float_fmt if dtype == c_double else "d"
            fmt = "%" + kwargs.pop("fmt", fmt)
            np.savetxt(fh, ary, fmt=fmt, **kwargs)

    fh.write(b"$Periodic\n")
    tofile(fh, len(periodic), c_size_t)
    for dim, (stag, mtag), affine, slave_master in periodic:
        tofile(fh, [dim, stag, mtag], c_int)
        if affine is None or len(affine) == 0:
            tofile(fh, 0, c_size_t)
        else:
            tofile(fh, len(affine), c_size_t, newline=" ")
            tofile(fh, affine, c_double, fmt=float_fmt)
        slave_master = np.array(slave_master, dtype=c_size_t)
        slave_master = slave_master.reshape(-1, 2)
        slave_master = slave_master + 1  # Add one, Gmsh is 1-based
        tofile(fh, len(slave_master), c_size_t)
        tofile(fh, slave_master, c_size_t)
    if binary:
        fh.write(b"\n")
    fh.write(b"$EndPeriodic\n")
