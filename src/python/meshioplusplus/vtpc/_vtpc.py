"""VTK XML PartitionedDataSetCollection (.vtpc), the pure-Python reference (roadmap
2.4.10.2). Twin of ``formats/vtpc.cpp``, which has the reasons."""

from __future__ import annotations

import base64
import os
import re
import xml.etree.ElementTree as ET

import numpy as np

from .. import _provenance
from .. import _pvtk_index as _ix
from .._common import warn
from .._exceptions import ReadError, WriteError
from .._mesh import Mesh
from .._regions import Region

_KIND = "vtkPartitionedDataSetCollection"
_MAX_DEPTH = 256
_TREE = "meshio:tree"


def _node_name(name):
    """``name`` as ``vtkDataAssembly`` allows a node to be called."""
    out = re.sub(r"[^A-Za-z0-9_.-]", "", name)
    if not out or out == "dataset" or not re.match(r"[A-Za-z_]", out):
        out = "_" + out
    return out


def _segments(path):
    return [s for s in path.split("/") if s]


# --------------------------------------------------------------------------- #
# reading                                                                     #
# --------------------------------------------------------------------------- #
def _walk(node, parent, depth, positions, out, filename):
    """Read an assembly node and what is below it into ``out``."""
    if depth > _MAX_DEPTH:
        raise ReadError(
            f"meshio++: vtpc: the DataAssembly is nested deeper than {_MAX_DEPTH} "
            f"levels: {filename}"
        )
    shown = node.get("label") or node.tag
    path = "" if depth == 0 else f"{parent}/{shown}" if parent else shown
    datasets = set()
    for child in node.findall("dataset"):
        index = int(child.get("id", -1))
        if index not in positions:
            warn(
                f"meshio++: vtpc: assembly node '{path}' lists dataset {index}, which "
                "the file does not have"
            )
            continue
        datasets.add(positions[index])
        if depth:
            out["covered"] |= {
                (positions[index], shown),
                (positions[index], node.tag),
            }
    is_region = bool(datasets) or node.get("kind") == "cell"
    if is_region and depth:
        out["nodes"].append(
            (path, sorted(datasets), int(node.get("dim", -1)), int(node.get("tag", -1)))
        )
    below = [child for child in node if child.tag != "dataset"]
    for child in below:
        _walk(child, path, depth + 1, positions, out, filename)
    if not is_region and not below and depth:
        out["empty"].append(path)


def _assembly_root(element, filename):
    if element is None:
        return None
    text = element.text or ""
    if element.get("encoding") == "base64" or (not len(element) and text.strip()):
        try:
            return ET.fromstring(base64.b64decode(text))
        except (ValueError, ET.ParseError) as exc:
            raise ReadError(
                f"Could not parse the DataAssembly of {filename}: {exc}"
            ) from exc
    return element[0] if len(element) else None


def _parse(filename):
    """``(names, files, nodes, empty)``: ``files`` as ``(path, partition, dataset)``,
    ``nodes`` as ``(path, datasets, dim, tag)``."""
    try:
        root = ET.parse(str(filename)).getroot()
    except ET.ParseError as exc:
        raise ReadError(f"Could not parse .vtpc XML: {filename}: {exc}") from exc
    if root.tag != "VTKFile":
        raise ReadError(f"Expected tag 'VTKFile': {filename}")
    if root.get("type") != _KIND:
        raise ReadError(f"Expected type {_KIND}: {filename}")
    pdc = root.find(_KIND)
    if pdc is None:
        raise ReadError(f"Expected tag '{_KIND}': {filename}")

    names, files, positions = [], [], {}
    for at, dataset in enumerate(pdc.findall("Partitions")):
        positions.setdefault(int(dataset.get("index", at)), at)
        names.append(dataset.get("name", ""))
        for seq, file in enumerate(dataset.findall("DataSet")):
            path = _ix.resolve_path(filename, file.get("file", ""), "vtpc")
            files.append((path, int(file.get("index", seq)), at))

    out = {"nodes": [], "empty": [], "covered": set()}
    top = _assembly_root(pdc.find("DataAssembly"), filename)
    if top is not None:
        _walk(top, "", 0, positions, out, filename)
    for at, name in enumerate(names):
        if not name:
            if top is None and len(names) > 1:
                out["nodes"].append((f"block_{at}", [at], -1, -1))
        elif not out["covered"] & {(at, name), (at, _node_name(name))}:
            out["nodes"].append((name, [at], -1, -1))
    return names, files, out["nodes"], out["empty"]


def read(filename, piece=None):
    names, files, nodes, empty = _parse(filename)
    if piece is not None:
        path = files[_ix.resolve_piece(piece, len(files))][0]
        return _ix.read_child(path, extensions=_ix.SERIAL_EXTENSIONS)

    pieces = [
        _ix.read_child(path, extensions=_ix.SERIAL_EXTENSIONS) for path, _, _ in files
    ]
    counts = np.bincount([d for _, _, d in files], minlength=1)
    if counts.max() > 1:
        _ix.tag_partitions(pieces, [p for _, p, _ in files])
    if not pieces:
        out, maps = _ix.empty_mesh(), []
    elif len(pieces) == 1:  # as read
        out = pieces[0]
        maps = [np.arange(sum(len(cb.data) for cb in out.cells))]
    else:
        out, maps = _ix.merge_shared(pieces, [d for _, _, d in files])
    for path, datasets, dim, tag in nodes:
        cells = [m for m, (_, _, d) in zip(maps, files) if d in datasets]
        entries = np.sort(np.concatenate(cells)) if cells else np.empty(0)
        out.regions.append(
            Region(path, "cell", entries.astype(np.int64), dim=dim, tag=tag)
        )
    if empty:
        out.field_data[_TREE] = sorted(set(empty))
    return out


# --------------------------------------------------------------------------- #
# writing                                                                     #
# --------------------------------------------------------------------------- #
def _new_node(label):
    return {"label": label, "attributes": "", "datasets": [], "below": [], "own": False}


def _node_at(root, segments, new_leaf):
    node = root
    for d, segment in enumerate(segments):
        leaf = new_leaf and d + 1 == len(segments)
        for child in node["below"]:
            if child["label"] == segment and not (leaf and child["own"]):
                node = child
                break
        else:
            node["below"].append(_new_node(segment))
            node = node["below"][-1]
    return node


def _render(node, name, depth, ids, lines):
    pad = "  " * depth
    head = f'{pad}<{name}{" type=" if not depth else ""}'
    if not depth:
        head += '"vtkDataAssembly" version="1.0"'
    head += f' id="{next(ids)}"'
    if depth:
        head += f' label={_ix.quote(node["label"])}{node["attributes"]}'
    if not node["datasets"] and not node["below"]:
        lines.append(head + "/>")
        return
    lines.append(head + ">")
    lines += [f'{pad}  <dataset id="{i}"/>' for i in node["datasets"]]
    used = set()
    for child in node["below"]:
        base = unique = _node_name(child["label"])
        k = 0
        while unique in used:
            k += 1
            unique = f"{base}_{k}"
        used.add(unique)
        _render(child, unique, depth + 1, ids, lines)
    lines.append(f"{pad}</{name}>")


def _atoms(mesh, assembly):
    """``[(name, cells)]``: the cells by the set of cell regions they are in."""
    total = sum(len(cb.data) for cb in mesh.cells)
    regions = sorted(
        (r for r in mesh.regions if r.kind == "cell"),
        key=lambda r: (r.name, r.dim, r.tag),
    )
    label = np.zeros(total, dtype=np.int64)
    cells = []
    for region in regions:
        entries = np.unique(np.asarray(region.entries, dtype=np.int64))
        if len(entries) and (entries[0] < 0 or entries[-1] >= total):
            raise WriteError(
                f"meshio++: vtpc: region '{region.name}' names a cell the mesh does "
                "not have"
            )
        cells.append(entries)
        inside = np.zeros(total, dtype=np.int64)
        inside[entries] = 1
        label = np.unique(2 * label + inside, return_inverse=True)[1].reshape(-1)
    # numbered by first cell
    _, first, inverse = np.unique(label, return_index=True, return_inverse=True)
    rank = np.argsort(np.argsort(first))
    label = rank[inverse.reshape(-1)]
    order = np.argsort(label, kind="stable")
    groups = np.split(order, np.cumsum(np.bincount(label))[:-1]) if total else [order]
    names = [""] * len(groups)
    smallest = [0] * len(groups)
    for r, (region, entries) in enumerate(zip(regions, cells)):
        segments = _segments(region.name) or [f"region_{r}"]
        node = _node_at(assembly, segments, True)
        node["own"] = True
        node["attributes"] = ' kind="cell"'
        if region.dim != -1:
            node["attributes"] += f' dim="{region.dim}"'
        if region.tag != -1:
            node["attributes"] += f' tag="{region.tag}"'
        node["datasets"] = [int(a) for a in np.unique(label[entries])]
        for a in node["datasets"]:
            if smallest[a] == 0 or len(entries) < smallest[a]:
                smallest[a], names[a] = len(entries), segments[-1]
    return list(zip(names, groups))


def _subset(mesh, cells):
    """``mesh`` cut down to the global ``cells``, its point and side regions with it."""
    from .._crop import crop

    total = sum(len(cb.data) for cb in mesh.cells)
    keep = np.zeros(total)
    keep[cells] = 1.0
    ends = np.cumsum([len(cb.data) for cb in mesh.cells])[:-1]
    marked = Mesh(
        mesh.points,
        mesh.cells,
        point_data=mesh.point_data,
        cell_data={**mesh.cell_data, "vtpc:keep": np.split(keep, ends)},
        field_data=mesh.field_data,
        regions=[r for r in mesh.regions if r.kind != "side"],
    )
    out = crop(marked, where=("vtpc:keep", "==", 1.0))
    del out.cell_data["vtpc:keep"]
    filled = [b for b, cb in enumerate(out.cells) if len(cb.data)]
    if len(filled) < len(out.cells):
        # a crop keeps empty blocks; what counts blocks here is the global cell
        out = Mesh(
            out.points,
            [out.cells[b] for b in filled],
            point_data=out.point_data,
            cell_data={k: [v[b] for b in filled] for k, v in out.cell_data.items()},
            field_data=out.field_data,
            regions=out.regions,
        )
    # the crop would report the facets of the other files as lost
    for side in (r for r in mesh.regions if r.kind == "side"):
        entries = np.array(side.entries, dtype=np.int64).reshape(-1, 2)
        entries = entries[np.isin(entries[:, 0], cells)]
        entries[:, 0] = np.searchsorted(cells, entries[:, 0])
        out.regions.append(
            Region(side.name, "side", entries, dim=side.dim, tag=side.tag)
        )
    return out


def write(filename, mesh, binary=True, compression="zlib", header_type=None):
    from itertools import count

    from .. import vtu

    filename = str(filename)
    parent = os.path.dirname(filename)
    stem = os.path.splitext(os.path.basename(filename))[0]
    os.makedirs(os.path.join(parent, stem), exist_ok=True)

    assembly = _new_node("")
    atoms = _atoms(mesh, assembly)
    for path in mesh.field_data.get(_TREE, []):
        _node_at(assembly, _segments(str(path)), False)
    rest = Mesh(
        mesh.points,
        mesh.cells,
        point_data=mesh.point_data,
        cell_data=mesh.cell_data,
        field_data={k: v for k, v in mesh.field_data.items() if k != _TREE},
        regions=[r for r in mesh.regions if r.kind != "cell"],
    )
    part = mesh.cell_data.get(_ix.PARTITION_PART)
    part = None if part is None or not mesh.cells else np.concatenate(part).reshape(-1)

    lines = [
        '<?xml version="1.0"?>',
        f"<!-- {_provenance.lines(_provenance.SlotTier.BOUNDED)[0]} -->",
        f'<VTKFile type="{_KIND}" version="1.0" byte_order="LittleEndian">',
        f"  <{_KIND}>",
    ]
    for a, (name, cells) in enumerate(atoms):
        shown = f" name={_ix.quote(name)}" if name else ""
        lines.append(f'    <Partitions index="{a}"{shown}>')
        parts = [cells]
        if part is not None and len(cells):
            parts = [cells[part[cells] == p] for p in np.unique(part[cells])]
        for p, those in enumerate(parts):
            rel = f"{stem}/{stem}_{a}_{p}.vtu"
            whole = len(atoms) == 1 and len(parts) == 1
            vtu.write(
                os.path.join(parent, rel),
                rest if whole else _subset(rest, those),
                binary=binary,
                compression=compression,
                header_type=header_type,
            )
            lines.append(f'      <DataSet index="{p}" file={_ix.quote(rel)}/>')
        lines.append("    </Partitions>")
    if assembly["below"]:
        tree = ['<?xml version="1.0"?>']
        _render(assembly, "Regions", 0, count(), tree)
        text = base64.b64encode(("\n".join(tree) + "\n").encode("utf-8")).decode()
        lines += [
            '    <DataAssembly encoding="base64">',
            f"      {text}",
            "    </DataAssembly>",
        ]
    lines += [f"  </{_KIND}>", "</VTKFile>"]
    with open(filename, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
