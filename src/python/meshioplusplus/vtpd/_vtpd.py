"""VTK XML PartitionedDataSet (.vtpd), the pure-Python reference (roadmap 2.4.10.1)."""

from __future__ import annotations

import os
import xml.etree.ElementTree as ET
from xml.sax.saxutils import quoteattr

import numpy as np

from .. import _provenance
from .. import _pvtk_index as _ix
from .._crop import crop
from .._exceptions import ReadError


def _parse(filename):
    """``[(partition, name, path)]``."""
    tree = ET.parse(str(filename))
    root = tree.getroot()
    if root.tag != "VTKFile":
        raise ReadError(f"Expected tag 'VTKFile': {filename}")
    if root.attrib.get("type") != "vtkPartitionedDataSet":
        raise ReadError(f"Expected type vtkPartitionedDataSet: {filename}")
    pds = root.find("vtkPartitionedDataSet")
    if pds is None:
        raise ReadError(f"Expected tag 'vtkPartitionedDataSet': {filename}")
    refs = []
    for seq, ds in enumerate(pds.findall("DataSet")):
        path = _ix.resolve_path(filename, ds.get("file", ""), "vtpd")
        index = int(ds.get("index", seq))
        refs.append((index, ds.get("name") or f"part_{index}", path))
    return refs


def read(filename, piece=None):
    refs = _parse(filename)
    if not refs:
        return _ix.empty_mesh()
    if piece is not None:
        path = refs[_ix.resolve_piece(piece, len(refs))][2]
        return _ix.read_child(path, extensions=_ix.SERIAL_EXTENSIONS)
    meshes = [
        _ix.read_child(path, extensions=_ix.SERIAL_EXTENSIONS) for _, _, path in refs
    ]
    _ix.tag_partitions(meshes, [index for index, _, _ in refs])
    return _ix.merge_pieces(meshes, [name for _, name, _ in refs])


def _split_by_partition(mesh):
    pdata = mesh.cell_data.get("partition:part")
    if pdata is None or len(pdata) != len(mesh.cells) or not mesh.cells:
        return [(0, mesh)]
    part_ids = set()
    for bi in range(len(mesh.cells)):
        arr = np.asarray(pdata[bi]).ravel()
        for val in arr:
            part_ids.add(int(val))
    if len(part_ids) <= 1:
        pid = next(iter(part_ids), 0)
        return [(pid, mesh)]
    return [
        (pid, crop(mesh, where=("partition:part", "==", float(pid))))
        for pid in sorted(part_ids)
    ]


def write(filename, mesh, binary=True, compression="zlib", header_type=None):
    from .. import vtu as vtu_pkg

    filename = str(filename)
    parent = os.path.dirname(os.path.abspath(filename))
    stem = os.path.splitext(os.path.basename(filename))[0]
    piece_dir = os.path.join(parent, stem)
    os.makedirs(piece_dir, exist_ok=True)

    pieces = _split_by_partition(mesh)
    lines = [
        '<?xml version="1.0"?>',
        f"<!-- {_provenance.lines(_provenance.SlotTier.BOUNDED)[0]} -->",
        '<VTKFile type="vtkPartitionedDataSet" version="1.0" byte_order="LittleEndian">',
        "  <vtkPartitionedDataSet>",
    ]
    for pid, piece in pieces:
        rel = f"{stem}/part_{pid}.vtu"
        abs_piece = os.path.join(parent, rel)
        vtu_pkg.write(
            abs_piece,
            piece,
            binary=binary,
            compression=compression,
            header_type=header_type,
        )
        lines.append(f'    <DataSet index="{pid}" file={quoteattr(rel)}/>')
    lines.append("  </vtkPartitionedDataSet>")
    lines.append("</VTKFile>")
    with open(filename, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
