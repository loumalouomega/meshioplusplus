from __future__ import annotations

import shlex

import numpy as np
from numpy.typing import ArrayLike

from .. import _ghosts, _node_order
from .. import _read_limits as read_limits
from .._common import cell_data_from_raw, flat_rows, warn
from .._exceptions import ReadError, WriteError

c_int = np.dtype("int32")
c_double = np.dtype("float64")


def _header_int(f, tag):
    """One integer header line of a data section; anything else is ReadError."""
    line = f.readline().decode()
    try:
        return int(line)
    except ValueError:
        raise ReadError(
            f"Gmsh ${tag}: header line {line.strip()!r} is not an integer"
        ) from None


def _rows_by_tag(row_tags, tags, what):
    """The data row of every entry of ``tags`` (the file's node or element tags, in the
    order the mesh holds them), -1 for one without a row; ``None`` when the rows are to be
    taken by position: they are in that order already, or numbered another way. Twin of ``gmsh_rows_by_tag`` in ``gmsh.cpp``.
    """
    row_tags = np.asarray(row_tags, dtype=np.int64).reshape(-1)
    tags = np.asarray(tags, dtype=np.int64).reshape(-1)
    if len(row_tags) >= len(tags) and np.array_equal(row_tags[: len(tags)], tags):
        return None
    # The first row of each tag, in tag order.
    known, first = np.unique(row_tags, return_index=True)
    if len(known) == 0:
        return None
    at = np.minimum(np.searchsorted(known, tags), len(known) - 1)
    hit = known[at] == tags
    named = len(np.unique(at[hit]))
    if named == 0 or (named < len(tags) and len(row_tags) >= len(tags)):
        return None
    if named < len(known):
        warn(
            f"Gmsh: {len(known) - named} row(s) of {what} name no node or element of "
            "the file; dropped"
        )
    return np.where(hit, first[at], -1)


def data_by_tag(raw, tags, what):
    """A data section's ``(row tags, values)`` in the order of ``tags``, NaN where it has
    no row."""
    row_tags, values = raw
    rows = _rows_by_tag(row_tags, tags, what)
    if rows is None:
        return values
    out = np.array(values[rows], dtype=float)
    out[rows < 0] = np.nan
    return out


def point_data_from_raw(point_data_raw, point_tags):
    """``point_data`` from the ``$NodeData`` sections."""
    return {
        name: data_by_tag(raw, point_tags, f"'{name}'")
        for name, raw in point_data_raw.items()
    }


def checked_cell_data(cells, cell_data_raw, element_tags):
    """``cell_data`` from the ``$ElementData`` sections; ``element_tags`` holds the
    file's tags per block. A section whose rows go by position and are fewer than the
    elements is refused, as in the C++ reader.
    """
    if not cell_data_raw:
        return {}
    tags = np.concatenate([np.empty(0, dtype=np.int64), *element_tags])
    out = {}
    for name, raw in cell_data_raw.items():
        data = data_by_tag(raw, tags, f"'{name}'")
        if len(data) < len(tags):
            raise ReadError(
                "Gmsh: cell data has fewer values than the elements it annotates"
            )
        out[name] = data[: len(tags)]
    return cell_data_from_raw(cells, out)


def _remap_periodic(periodic, point_tags):
    """Resolve file node tags to point rows without a max-tag-sized allocation."""
    if not periodic:
        return periodic
    rows = {int(tag): i for i, tag in enumerate(point_tags)}
    if len(rows) != len(point_tags):
        raise ReadError("Gmsh $Periodic: duplicate node tag")
    for record in periodic:
        dim, (slave, master), affine, pairs = record
        if not 0 <= dim <= 3 or slave < 1 or master < 1:
            raise ReadError("Gmsh $Periodic: invalid entity dimension/tag")
        if affine is not None and (
            len(affine) not in (0, 16) or not np.isfinite(affine).all()
        ):
            raise ReadError("Gmsh $Periodic: invalid affine coefficients")
        try:
            record[3] = np.array(
                [rows[int(tag)] for tag in pairs.flat], dtype=np.int64
            ).reshape(-1, 2)
        except KeyError as exc:
            raise ReadError("Gmsh $Periodic: node tag outside $Nodes") from exc
    return periodic


def _validate_periodic(periodic, num_points):
    """Validate metadata before a reference writer opens its output file."""
    for record in periodic or []:
        if len(record) != 4 or len(record[1]) != 2:
            raise WriteError("Gmsh $Periodic: invalid record shape")
        dim, (slave, master), affine, pairs = record
        if any(not isinstance(v, (int, np.integer)) for v in [dim, slave, master]):
            raise WriteError("Gmsh $Periodic: entity tags must be integers")
        if not 0 <= dim <= 3 or not all(
            0 < v <= np.iinfo(np.int32).max for v in [slave, master]
        ):
            raise WriteError("Gmsh $Periodic: invalid entity dimension/tag")
        if affine is not None:
            affine = np.asarray(affine, dtype=float)
            if (
                affine.ndim != 1
                or affine.size not in (0, 16)
                or not np.isfinite(affine).all()
            ):
                raise WriteError(
                    "Gmsh $Periodic: affine must have 0 or 16 finite coefficients"
                )
        pairs = np.asarray(pairs)
        if pairs.ndim != 2 or pairs.shape[1] != 2 or pairs.dtype.kind not in "iu":
            raise WriteError("Gmsh $Periodic: pairs must be integer (N,2)")
        if np.any(pairs < 0) or np.any(pairs >= num_points):
            raise WriteError("Gmsh $Periodic: point index outside mesh")


def _periodic_count(f, value, stride=1):
    """Refuse negative or implausible counts before NumPy allocates."""
    value = int(value)
    position = f.tell()
    f.seek(0, 2)
    remaining = f.tell() - position
    f.seek(position)
    if value < 0 or value > remaining // stride:
        raise ReadError("Gmsh $Periodic: invalid count")
    return value


def _periodic_end(f):
    marker, _ = _fast_forward_over_blank_lines(f)
    if marker != "$EndPeriodic":
        raise ReadError("Gmsh $Periodic: expected $EndPeriodic")


def _fast_forward_to_end_block(f, block):
    """fast-forward to end of block"""
    # See also https://github.com/nschloe/pygalmesh/issues/34

    for line in f:
        try:
            line = line.decode()
        except UnicodeDecodeError:
            pass
        if line.strip() == f"$End{block}":
            break
    else:
        warn(f"${block} not closed by $End{block}.")


def _fast_forward_over_blank_lines(f):
    is_eof = False
    while True:
        line = f.readline().decode()
        if not line:
            is_eof = True
            break
        elif len(line.strip()) > 0:
            break
    # Stripped: some writers (FEconv's samples) indent every line.
    return line.strip(), is_eof


def _read_physical_names(f, field_data):
    line = f.readline().decode()
    num_phys_names = int(line)
    for _ in range(num_phys_names):
        line = shlex.split(f.readline().decode())
        key = line[2]
        value = np.array(line[1::-1], dtype=int)
        field_data[key] = value
    _fast_forward_to_end_block(f, "PhysicalNames")


#: The sections kept verbatim as ``field_data["gmsh:section:<Name>"]`` (their text body, as
#: ``uint8``) and written back: ghost elements, interpolation schemes, partitioned entities
#: and parametrizations. ASCII files only. Twins of ``kGmshKeptSections`` in ``gmsh.cpp``.
SECTION_PREFIX = "gmsh:section:"
#: Private key carrying each block's element tags from ``_read_elements`` to the reader.
ELEMENT_TAGS = "\0element_tags"
KEPT_SECTIONS = (
    "GhostElements",
    "InterpolationScheme",
    "PartitionedEntities",
    "Parametrizations",
)


def _capture_section(f, name, field_data, version42=False):
    """A kept section's body, line by line to its ``$End`` line, into ``field_data``; in
    the 4.1 layout whatever the file's version."""
    target = f"$End{name}"
    body = b""
    for line in f:
        if line.decode("latin-1").strip() == target:
            break
        body += line.rstrip(b"\r\n") + b"\n"
    if version42 and name == "PartitionedEntities":
        body = _drop_embedded_text(body)
    elif version42 and name == "GhostElements":
        body = _ghosts_by_element(body)
    field_data[SECTION_PREFIX + name] = np.frombuffer(body, dtype=np.uint8).copy()


def _ghost_cell_data(field_data, tag_blocks):
    """``{"partition:ghost": [per block]}`` from a kept ``$GhostElements`` section: 1 for
    an element the section lists (a ghost), 0 for an owned one. ``tag_blocks`` holds the
    file's element tags per cell block. Twin of ``gmsh_add_ghost_cells`` in ``gmsh.cpp``.
    """
    body = field_data.get(SECTION_PREFIX + "GhostElements")
    if body is None or tag_blocks is None:
        return {}
    words = np.asarray(body, dtype=np.uint8).tobytes().split()
    try:
        count = int(words[0])
        pos, ghosts = 1, set()
        for _ in range(count):
            tag, num = int(words[pos]), int(words[pos + 2])
            if num < 0:
                return {}
            ghosts.add(tag)
            pos += 3 + num
    except (IndexError, ValueError):
        return {}
    if count < 0:
        return {}
    return {
        _ghosts.PARTITION_GHOST: [
            np.array([int(t) in ghosts for t in tags], dtype=np.int64)
            for tags in tag_blocks
        ]
    }


def _drop_embedded_text(body):
    """A 4.2 file's ``$PartitionedEntities`` text as 4.1 has it: without the embedded
    entities that end every curve, surface and volume line. Twin of
    ``gmsh_drop_embedded_text`` in ``gmsh.cpp``."""
    lines = body.split(b"\n")
    if lines and not lines[-1]:
        lines.pop()
    try:
        at = 2 + int(lines[1])
        points = int(lines[at].split()[0])
        out = lines[: at + 1 + points]
        for line in lines[at + 1 + points :]:
            words = line.split()
            # tag parentDim parentTag numPartitions ... 6 doubles numPhysical ...
            # numBounding ...
            p = 4 + int(words[3]) + 6
            p += 1 + int(words[p])
            p += 1 + int(words[p])
            out.append(b" ".join(words[:p]) + b" ")
    except (IndexError, ValueError):
        return body
    return b"".join(line + b"\n" for line in out)


def _ghosts_by_element(body):
    """A 4.2 file's ``$GhostElements`` text as 4.1 has it: 4.2 lists the elements per pair
    of owner and ghost partition, 4.1 a row per element. Twin of
    ``gmsh_ghosts_by_element`` in ``gmsh.cpp``."""
    try:
        numbers = [int(w) for w in body.split()]
        ghosts = {}
        pos = 2
        for _ in range(numbers[0]):
            owner, ghost, count = numbers[pos : pos + 3]
            pos += 3
            if count < 0 or pos + count > len(numbers):
                return body
            for tag in numbers[pos : pos + count]:
                entry = ghosts.setdefault(tag, [owner])
                entry[0] = owner
                entry.append(ghost)
            pos += count
    except (IndexError, ValueError):
        return body
    out = [f"{len(ghosts)}"]
    for tag in sorted(ghosts):
        owner, *ghost = ghosts[tag]
        out.append(" ".join(str(v) for v in (tag, owner, len(ghost), *ghost)))
    return ("\n".join(out) + "\n").encode()


def _capture_partitioned_entities_binary(f, data_size, field_data, version42=False):
    """Exact binary byte-span walker for MSH 4.1 ``$PartitionedEntities``; the embedded
    entities of a 4.2 file (``version42``) are left out, so the section is 4.1's."""
    import struct

    sz_fmt = "<I" if data_size == 4 else "<Q"
    chunks = []

    def read_exact(n):
        raw = f.read(n)
        if len(raw) != n:
            raise ReadError("Gmsh: truncated binary $PartitionedEntities")
        chunks.append(raw)
        return raw

    def read_size_t():
        return struct.unpack(sz_fmt, read_exact(data_size))[0]

    read_size_t()  # numPartitions
    num_ghost = read_size_t()
    read_exact(num_ghost * 8)

    n_pts = read_size_t()
    n_crv = read_size_t()
    n_srf = read_size_t()
    n_vol = read_size_t()

    for _ in range(n_pts):
        read_exact(12)  # tag, parentDim, parentTag
        n_part = read_size_t()
        read_exact(n_part * 4)
        read_exact(24)  # 3 doubles
        n_phys = read_size_t()
        read_exact(n_phys * 4)

    for _ in range(n_crv + n_srf + n_vol):
        read_exact(12)  # tag, parentDim, parentTag
        n_part = read_size_t()
        read_exact(n_part * 4)
        read_exact(48)  # 6 doubles
        n_phys = read_size_t()
        read_exact(n_phys * 4)
        n_bnd = read_size_t()
        read_exact(n_bnd * 4)
        if version42:
            kept = len(chunks)
            n_emb = read_size_t()
            read_exact(n_emb * 8)  # (int32 dim, int32 tag)
            del chunks[kept:]

    # Consume optional newline + $EndPartitionedEntities line.
    end_line = f.readline()
    if end_line in (b"\n", b"\r\n"):
        end_line = f.readline()
    if end_line.decode("latin-1").strip() != "$EndPartitionedEntities":
        raise ReadError(f"Gmsh: expected $EndPartitionedEntities, got {end_line!r}")
    field_data[SECTION_PREFIX + "PartitionedEntities"] = np.frombuffer(
        b"".join(chunks), dtype=np.uint8
    ).copy()


def _write_kept_sections(fh, field_data, binary, version42=False):
    """The kept sections back as ``$Name ... $EndName``."""
    for name in KEPT_SECTIONS:
        if binary and name != "PartitionedEntities":
            continue
        body = field_data.get(SECTION_PREFIX + name)
        if body is None:
            continue
        if version42 and name in ("PartitionedEntities", "GhostElements"):
            warn(
                f"Gmsh: ${name} dropped; Gmsh does not partition meshes with polygons "
                "or polyhedra"
            )
            continue
        fh.write(f"${name}\n".encode())
        fh.write(np.asarray(body, dtype=np.uint8).tobytes())
        if binary:
            fh.write(b"\n")
        fh.write(f"$End{name}\n".encode())


def _read_data_header(f, tag):
    """The tags of a ``$NodeData``/``$ElementData``/``$ElementNodeData`` section:
    ``(first string tag, component count, item count)``."""
    # Read string tags
    num_string_tags = _header_int(f, tag)
    string_tags = [
        f.readline().decode().strip().replace('"', "") for _ in range(num_string_tags)
    ]
    # The real tags typically only contain one value, the time.
    # Discard it.
    num_real_tags = _header_int(f, tag)
    for _ in range(num_real_tags):
        f.readline()
    num_integer_tags = _header_int(f, tag)
    if num_integer_tags < 3:
        raise ReadError(f"Gmsh ${tag}: needs at least three integer tags")
    integer_tags = [_header_int(f, tag) for _ in range(num_integer_tags)]
    num_components = integer_tags[1]
    num_items = integer_tags[2]
    if num_components < 0 or num_items < 0:
        raise ReadError(f"Gmsh ${tag}: negative component or item count")
    return string_tags[0] if string_tags else "", num_components, num_items


#: The ``cell_data`` name prefix of a ``$ElementNodeData`` section (a value per
#: element per node), and of the ``field_data`` entry holding its component count.
#: Twins of ``kGmshElementNodePrefix`` and ``kGmshElementNodeComponents`` in ``gmsh.cpp``.
ELEMENT_NODE_PREFIX = "gmsh:element_node:"
ELEMENT_NODE_COMPONENTS = "gmsh:element_node_components:"


def _read_data_blocks_42(f, is_ascii, data_size, num_components, per_node):
    """The blocks of a 4.2 data section as ``(tags, values)`` pairs: four counts (blocks,
    entries, smallest and largest tag), then per block its entry count, preceded in
    ``$ElementNodeData`` by the element type and its node count (both int), all its tags
    and all its values. Twin of ``gmsh_read_data_blocks_42`` in ``gmsh.cpp``."""
    sep = " " if is_ascii else ""
    c_size = np.dtype(f"u{data_size}")

    def integers(count, dtype=c_size):
        out = read_limits.fromfile(f, dtype=dtype, count=int(count), sep=sep)
        if len(out) != count:
            raise ReadError("Gmsh: truncated data block")
        return out.astype(np.int64)

    blocks = []
    num_blocks = integers(4)[0]
    read_limits.check_count(num_blocks, f, "data blocks", 1)
    for _ in range(num_blocks):
        width = num_components * (int(integers(2, c_int)[1]) if per_node else 1)
        entries = int(integers(1)[0])
        tags = integers(entries)
        values = read_limits.fromfile(f, dtype=c_double, count=entries * width, sep=sep)
        if len(values) != entries * width:
            raise ReadError("Gmsh: truncated data block")
        blocks.append((tags, values.reshape(entries, width)))
    return blocks


def _read_element_node_data(f, out, is_ascii, data_size=8, version42=False):
    """A ``$ElementNodeData`` section into ``out[name] = (components, rows, tags)``, one
    row per element (its ``nodes * components`` values, in the file's node order)."""
    tag = "ElementNodeData"
    name, num_components, num_items = _read_data_header(f, tag)
    rows = []
    tags = []
    if version42:
        for block_tags, values in _read_data_blocks_42(
            f, is_ascii, data_size, num_components, True
        ):
            tags.extend(block_tags.tolist())
            rows.extend(values)
    elif is_ascii:
        for _ in range(num_items):
            parts = f.readline().decode().split()
            if len(parts) < 2:
                raise ReadError(f"Gmsh ${tag}: truncated element row")
            count = int(parts[1])
            values = np.array([float(v) for v in parts[2:]])
            if len(values) != count * num_components:
                raise ReadError(f"Gmsh ${tag}: an element row has the wrong length")
            tags.append(int(parts[0]))
            rows.append(values)
    else:
        for _ in range(num_items):
            head = read_limits.fromfile(f, dtype=c_int, count=2)
            if len(head) != 2:
                raise ReadError(f"Gmsh ${tag}: truncated element row")
            values = read_limits.fromfile(
                f, dtype=c_double, count=int(head[1]) * num_components
            )
            tags.append(int(head[0]))
            rows.append(values)
    _fast_forward_to_end_block(f, tag)
    # The first time step of a name.
    out.setdefault(name, (num_components, rows, tags))


def _element_node_cell_data(cells, element_node, element_tags):
    """``cell_data`` and ``field_data`` entries for the ``$ElementNodeData`` sections:
    per block, the rows of its elements as ``(cells, nodes * components)``, NaN for an
    element without one. ``element_tags`` holds the file's tags per block."""
    sizes = [len(c[1] if isinstance(c, tuple) else c.data) for c in cells]
    total = sum(sizes)
    cell_data, field_data = {}, {}
    for name, (num_components, rows, row_tags) in element_node.items():
        order = _rows_by_tag(row_tags, np.concatenate(element_tags), f"'{name}'")
        if order is not None:
            rows = [rows[k] if k >= 0 else np.empty(0) for k in order.tolist()]
        elif len(rows) < total:
            raise ReadError(
                "Gmsh: element-node data has fewer rows than the elements it annotates"
            )
        blocks, at = [], 0
        max_nodes = 0
        for size in sizes:
            chunk = rows[at : at + size]
            at += size
            widths = {len(r) for r in chunk if len(r)}
            if len(widths) > 1:
                raise ReadError("Gmsh: element-node rows of one block differ in length")
            if widths:
                missing = np.full(next(iter(widths)), np.nan)
                chunk = [r if len(r) else missing for r in chunk]
            if widths and num_components > 0:
                w = next(iter(widths))
                if w > 0 and w % num_components == 0:
                    max_nodes = max(max_nodes, w // num_components)
            blocks.append(
                np.array(chunk, dtype=float).reshape(len(chunk), -1)
                if chunk
                else np.empty((0, 0))
            )
        cd_key = ELEMENT_NODE_PREFIX + name
        cell_data[cd_key] = blocks
        field_data[ELEMENT_NODE_COMPONENTS + name] = np.array(
            [num_components], dtype=np.int64
        )
        if max_nodes > 0 and num_components > 0:
            field_data["meshio:ip:" + cd_key] = np.array(
                [max_nodes, num_components, 0], dtype=np.int64
            )
    return cell_data, field_data


def _write_data_42(fh, tag, name, num_components, blocks, binary):
    """A 4.2 data section (:func:`_read_data_blocks_42`) from ``(element type, nodes,
    values)`` blocks, the first two ``None`` outside ``$ElementNodeData``; its entries
    are tagged 1 to N in order."""
    time, step = _SERIES_LABEL if _SERIES_LABEL is not None else (0.0, 0)
    time = f"{0.0}" if _SERIES_LABEL is None else f"{time:.17g}"
    total = sum(len(values) for _, _, values in blocks)
    fh.write(
        f'${tag}\n1\n"{name}"\n1\n{time}\n3\n{step}\n{num_components}\n'
        f"{total}\n".encode()
    )
    c_size = np.dtype("u8")

    def integers(values, dtype=c_size, end="\n"):
        if binary:
            np.asarray(values, dtype=dtype).tofile(fh)
        else:
            fh.write((" ".join(str(int(v)) for v in values) + end).encode())

    integers([len(blocks), total, min(total, 1), total])
    first = 1
    for gmsh_type, nodes, values in blocks:
        values = np.asarray(values, dtype=c_double).reshape(len(values), -1)
        if gmsh_type is not None:
            integers([gmsh_type, nodes], c_int, " ")
        integers([len(values)])
        tags = np.arange(first, first + len(values), dtype=c_size)
        first += len(values)
        if binary:
            tags.tofile(fh)
            values.tofile(fh)
        else:
            fh.write("".join(f"{t}\n" for t in tags.tolist()).encode())
            fh.write(
                "".join(
                    " ".join(repr(v) for v in row) + "\n" for row in values.tolist()
                ).encode()
            )
    if binary:
        fh.write(b"\n")
    fh.write(f"$End{tag}\n".encode())


def _write_element_node_data(fh, name, blocks, num_components, binary):
    """One ``$ElementNodeData`` section from per-block ``(cells, nodes * components)``
    arrays; elements are tagged 1 to N in block order."""
    fh.write(b"$ElementNodeData\n")
    fh.write(f'1\n"{name}"\n1\n{0.0}\n3\n0\n{num_components}\n'.encode())
    total = sum(len(b) for b in blocks)
    fh.write(f"{total}\n".encode())
    tag = 1
    for block in blocks:
        block = np.asarray(block, dtype=float).reshape(len(block), -1)
        nodes = block.shape[1] // num_components if num_components else 0
        for row in block:
            if binary:
                np.array([tag, nodes], dtype=c_int).tofile(fh)
                row.astype(c_double).tofile(fh)
            else:
                fh.write(
                    (
                        f"{tag} {nodes} " + " ".join(repr(float(v)) for v in row) + "\n"
                    ).encode()
                )
            tag += 1
    if binary:
        fh.write(b"\n")
    fh.write(b"$EndElementNodeData\n")


def _split_element_node(cell_data, field_data):
    """``(plain cell_data, {name: (blocks, components)})``: the ``gmsh:element_node:``
    arrays set apart, for the writers."""
    plain, special = {}, {}
    for key, value in cell_data.items():
        if key.startswith(ELEMENT_NODE_PREFIX):
            name = key[len(ELEMENT_NODE_PREFIX) :]
            comp = field_data.get(ELEMENT_NODE_COMPONENTS + name)
            if comp is None:
                raise WriteError(
                    f"Gmsh: '{key}' needs field_data['{ELEMENT_NODE_COMPONENTS}{name}'] "
                    "holding its component count"
                )
            special[name] = (value, int(np.asarray(comp).ravel()[0]))
        else:
            plain[key] = value
    return plain, special


def _read_data(f, tag, data_dict, data_size, is_ascii, version42=False):
    """A ``$NodeData`` or ``$ElementData`` section into ``data_dict[name] = (row tags,
    values)``."""
    name, num_components, num_items = _read_data_header(f, tag)
    if version42:
        blocks = _read_data_blocks_42(f, is_ascii, data_size, num_components, False)
        row_tags = np.concatenate([np.empty(0, np.int64), *(t for t, _ in blocks)])
        data = np.concatenate([np.empty((0, num_components)), *(v for _, v in blocks)])
    elif is_ascii:
        # We need to read num_items * (1 + num_components) floats.
        # np.fromfile(..., sep=" ") can be flaky if there are newlines or other
        # whitespace issues.
        # Instead, read the raw string and split it.
        data = []
        while len(data) < num_items * (1 + num_components):
            line = f.readline().decode().split()
            if not line:
                break
            try:
                data.extend([float(val) for val in line])
            except ValueError:
                raise ReadError(
                    f"Gmsh ${tag}: value line {line!r} is not numeric"
                ) from None
        data = np.array(data).reshape((num_items, 1 + num_components))
        # The first entry is the node or element tag
        row_tags = data[:, 0].astype(np.int64)
        data = data[:, 1:]
    else:
        # binary
        dtype = [("index", c_int), ("values", c_double, (num_components,))]
        data = read_limits.fromfile(f, count=num_items, dtype=dtype)
        row_tags = data["index"].astype(np.int64)
        data = np.ascontiguousarray(data["values"])

    _fast_forward_to_end_block(f, tag)

    # The gmsh format cannot distinguish between data of shape (n,) and (n, 1).
    # If shape[1] == 1, cut it off.
    if data.shape[1] == 1:
        data = data[:, 0]

    # The first time step of a name.
    data_dict.setdefault(name, (row_tags, data))


# Translate meshio types to gmsh codes
# http://gmsh.info//doc/texinfo/gmsh.html#MSH-file-format-version-2
_gmsh_to_meshio_type = {
    1: "line",
    2: "triangle",
    3: "quad",
    4: "tetra",
    5: "hexahedron",
    6: "wedge",
    7: "pyramid",
    8: "line3",
    9: "triangle6",
    10: "quad9",
    11: "tetra10",
    12: "hexahedron27",
    13: "wedge18",
    14: "pyramid14",
    15: "vertex",
    16: "quad8",
    17: "hexahedron20",
    18: "wedge15",
    19: "pyramid13",
    21: "triangle10",
    23: "triangle15",
    25: "triangle21",
    26: "line4",
    27: "line5",
    28: "line6",
    29: "tetra20",
    30: "tetra35",
    31: "tetra56",
    36: "quad16",
    37: "quad25",
    38: "quad36",
    42: "triangle28",
    43: "triangle36",
    44: "triangle45",
    45: "triangle55",
    46: "triangle66",
    47: "quad49",
    48: "quad64",
    49: "quad81",
    50: "quad100",
    51: "quad121",
    62: "line7",
    63: "line8",
    64: "line9",
    65: "line10",
    66: "line11",
    71: "tetra84",
    72: "tetra120",
    73: "tetra165",
    74: "tetra220",
    75: "tetra286",
    90: "wedge40",
    91: "wedge75",
    92: "hexahedron64",
    93: "hexahedron125",
    94: "hexahedron216",
    95: "hexahedron343",
    96: "hexahedron512",
    97: "hexahedron729",
    98: "hexahedron1000",
    106: "wedge126",
    107: "wedge196",
    108: "wedge288",
    109: "wedge405",
    110: "wedge550",
}
_meshio_to_gmsh_type = {v: k for k, v in _gmsh_to_meshio_type.items()}


#: The element types of a 4.2 file's ``$Polytopes`` blocks.
POLYGON = 34
POLYHEDRON = 35


def _polytope_type(cell_type):
    """The element type of a ``$Polytopes`` block of ``cell_type`` cells (``polygon``,
    ``polygon5``, ``polyhedron``, ...), or ``None`` for a type of ``$Elements``."""
    if cell_type.startswith("polygon"):
        return POLYGON
    return POLYHEDRON if cell_type.startswith("polyhedron") else None


def _gmsh_to_meshio_order(cell_type: str, idx: ArrayLike) -> np.ndarray:
    # Gmsh cells are mostly ordered like VTK; the exceptions are gmsh's
    # entries in the node-ordering registry (_node_order.py).
    return _node_order.to_meshio("gmsh", cell_type, np.asarray(idx))


def _meshio_to_gmsh_order(cell_type: str, idx: ArrayLike) -> np.ndarray:
    return _node_order.from_meshio("gmsh", cell_type, np.asarray(idx))


def _write_physical_names(fh, field_data):
    # Write physical names
    entries = []
    for phys_name in field_data:
        if phys_name.startswith(
            (ELEMENT_NODE_COMPONENTS, SECTION_PREFIX, "meshio:ip:")
        ):
            continue
        try:
            phys_num, phys_dim = field_data[phys_name]
            phys_num, phys_dim = int(phys_num), int(phys_dim)
            entries.append((phys_dim, phys_num, phys_name))
        except (ValueError, TypeError):
            warn("Field data contains entry that cannot be processed.")
    entries.sort()
    if entries:
        fh.write(b"$PhysicalNames\n")
        fh.write(f"{len(entries)}\n".encode())
        for entry in entries:
            fh.write('{} {} "{}"\n'.format(*entry).encode())
        fh.write(b"$EndPhysicalNames\n")


# The time and step index of the data sections of a write, set by
# ``gmsh.SeriesWriter`` around it (a plain write leaves it ``None``: 0.0 and 0).
_SERIES_LABEL = None


def _write_data(fh, tag, name, data, binary):
    fh.write(f"${tag}\n".encode())
    # <http://gmsh.info/doc/texinfo/gmsh.html>:
    # > Number of string tags.
    # > gives the number of string tags that follow. By default the first
    # > string-tag is interpreted as the name of the post-processing view and
    # > the second as the name of the interpolation scheme. The interpolation
    # > scheme is provided in the $InterpolationScheme section (see below).
    fh.write(f"{1}\n".encode())
    fh.write(f'"{name}"\n'.encode())
    fh.write(f"{1}\n".encode())
    time, step = _SERIES_LABEL if _SERIES_LABEL is not None else (0.0, 0)
    fh.write((f"{0.0}\n" if _SERIES_LABEL is None else f"{time:.17g}\n").encode())
    # three integer tags:
    fh.write(f"{3}\n".encode())
    # time step
    fh.write(f"{step}\n".encode())
    # number of components
    data = flat_rows(data)
    num_components = data.shape[1] if len(data.shape) > 1 else 1
    if num_components not in [1, 3, 9]:
        raise WriteError("Gmsh only permits 1, 3, or 9 components per data field.")

    # Cut off the last dimension in case it's 1. This avoids problems with
    # writing the data.
    if len(data.shape) > 1 and data.shape[1] == 1:
        data = data[:, 0]

    fh.write(f"{num_components}\n".encode())
    # num data items
    fh.write(f"{data.shape[0]}\n".encode())
    # actually write the data
    if binary:
        if num_components == 1:
            dtype = [("index", c_int), ("data", c_double)]
        else:
            dtype = [("index", c_int), ("data", c_double, num_components)]
        tmp = np.empty(len(data), dtype=dtype)
        tmp["index"] = 1 + np.arange(len(data))
        tmp["data"] = data
        tmp.tofile(fh)
        fh.write(b"\n")
    else:
        fmt = " ".join(["{}"] + ["{!s}"] * num_components) + "\n"
        # TODO unify
        if num_components == 1:
            for k, x in enumerate(data):
                fh.write(fmt.format(k + 1, x).encode())
        else:
            for k, x in enumerate(data):
                fh.write(fmt.format(k + 1, *x).encode())

    fh.write(f"$End{tag}\n".encode())
