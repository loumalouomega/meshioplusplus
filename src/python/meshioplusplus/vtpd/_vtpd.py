"""VTK XML PartitionedDataSet (.vtpd), the pure-Python reference (roadmap 2.4.10.1)."""

from __future__ import annotations

import os
import xml.etree.ElementTree as ET
from xml.sax.saxutils import quoteattr

import numpy as np

from .. import _provenance
from .._crop import crop
from .._exceptions import ReadError
from .._merge import _merge_py
from .._mesh import Mesh
from .._pvtk_index import share_field_data


def _read_piece(path):
    ext = os.path.splitext(path)[1].lower()
    if ext == ".vtu":
        from .. import vtu as pkg
    elif ext == ".vtp":
        from .. import vtp as pkg
    elif ext == ".vti":
        from .. import vti as pkg
    elif ext == ".vtr":
        from .. import vtr as pkg
    elif ext == ".vts":
        from .. import vts as pkg
    else:
        raise ReadError(f"Unsupported .vtpd piece '{path}': extension '{ext}'")
    return pkg.read(path)


def read(filename, piece=-1):
    tree = ET.parse(str(filename))
    root = tree.getroot()
    if root.tag != "VTKFile":
        raise ReadError(f"Expected tag 'VTKFile': {filename}")
    if root.attrib.get("type") != "vtkPartitionedDataSet":
        raise ReadError(f"Expected type vtkPartitionedDataSet: {filename}")
    pds = root.find("vtkPartitionedDataSet")
    if pds is None:
        raise ReadError(f"Expected tag 'vtkPartitionedDataSet': {filename}")

    base = os.path.dirname(os.path.abspath(str(filename)))
    refs = []
    for seq, ds in enumerate(pds.findall("DataSet")):
        file_attr = ds.attrib.get("file", "")
        if not file_attr:
            raise ReadError(f"<DataSet> is missing its 'file' attribute: {filename}")
        p = file_attr if os.path.isabs(file_attr) else os.path.join(base, file_attr)
        idx = int(ds.attrib.get("index", seq))
        refs.append((idx, p))

    if not refs:
        return Mesh(np.zeros((0, 3), dtype=np.float64), [])

    if piece >= 0:
        if piece >= len(refs):
            raise ReadError(
                f"meshio++: vtpd: piece {piece} out of range (have {len(refs)})"
            )
        return _read_piece(refs[piece][1])

    meshes = []
    for idx, p in refs:
        m = _read_piece(p)
        if m.cells:
            m.cell_data["partition:part"] = [
                np.full(len(cb.data), idx, dtype=np.int64) for cb in m.cells
            ]
        meshes.append(m)

    if len(meshes) == 1:
        return meshes[0]

    merged, _point_maps, _cell_maps = _merge_py(
        meshes,
        weld=False,
        atol=1e-8,
        source_tag=False,
        data_policy="fill",
        drop_duplicate_cells=False,
    )
    share_field_data(merged, meshes)
    return merged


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
