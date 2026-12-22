"""Binary MSH 4.1 verbatim $PartitionedEntities round-trip (roadmap 2.3.6.3)."""

import struct

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus import _fallback
from meshioplusplus.gmsh import main as _gmsh_py


@pytest.fixture(params=["core", "python"])
def engine(request, monkeypatch):
    if request.param == "core":
        monkeypatch.setattr(_fallback, "_strict", True)
        return mio.gmsh.read, mio.gmsh.write
    return _gmsh_py.read, _gmsh_py.write


def _build_binary_msh41_with_partitioned_entities(path):
    # Craft 24 bytes (3 doubles) containing literal "\n$EndPar" inside binary payload.
    poison_xyz = b"\n$EndPar" + b"titioned" + b"Entities"
    assert len(poison_xyz) == 24

    # $PartitionedEntities binary payload (data_size = 8, little-endian).
    part_body = b"".join(
        [
            struct.pack("<Q", 2),  # numPartitions
            struct.pack("<Q", 1),  # numGhostEntities
            struct.pack("<ii", 10, 1),  # (ghostEntityTag, partition)
            struct.pack("<QQQQ", 1, 0, 0, 0),  # numPoints=1, others=0
            # Point entity 0: tag=1, parentDim=0, parentTag=1, 1 partition, poison xyz, 0 phys tags
            struct.pack("<iii", 1, 0, 1),
            struct.pack("<Q", 1),
            struct.pack("<i", 2),
            poison_xyz,
            struct.pack("<Q", 0),
        ]
    )

    header = b"$MeshFormat\n4.1 1 8\n" + struct.pack("<i", 1) + b"\n$EndMeshFormat\n"
    part_sec = b"$PartitionedEntities\n" + part_body + b"\n$EndPartitionedEntities\n"
    nodes_sec = (
        b"$Nodes\n"
        + struct.pack("<QQQQ", 1, 3, 1, 3)
        + struct.pack("<iiiQ", 2, 1, 0, 3)
        + struct.pack("<QQQ", 1, 2, 3)
        + struct.pack("<9d", 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0)
        + b"\n$EndNodes\n"
    )
    elems_sec = (
        b"$Elements\n"
        + struct.pack("<QQQQ", 1, 1, 1, 1)
        + struct.pack("<iiiQ", 2, 1, 2, 1)
        + struct.pack("<QQQQ", 1, 1, 2, 3)
        + b"\n$EndElements\n"
    )
    path.write_bytes(header + part_sec + nodes_sec + elems_sec)
    return part_body


def test_binary_partitioned_entities_round_trip(tmp_path, engine):
    read, write = engine
    src = tmp_path / "part.msh"
    expected_body = _build_binary_msh41_with_partitioned_entities(src)

    mesh = read(src)
    assert "gmsh:section:PartitionedEntities" in mesh.field_data
    got = bytes(
        np.asarray(mesh.field_data["gmsh:section:PartitionedEntities"], dtype=np.uint8)
    )
    assert got == expected_body

    dst = tmp_path / "out.msh"
    write(dst, mesh, fmt_version="4.1", binary=True)
    re_mesh = read(dst)
    re_got = bytes(
        np.asarray(
            re_mesh.field_data["gmsh:section:PartitionedEntities"], dtype=np.uint8
        )
    )
    assert re_got == expected_body
