"""OpenVDB (``.vdb``) sparse-volume reader and writer, backed by the optional
``meshioplusplus-openvdb`` provider add-on (Apache-2.0 since OpenVDB 12.0.0) or
a core built with ``-DMESHIOPLUSPLUS_WITH_OPENVDB=ON``.
"""

from .. import _core
from .._files import is_buffer
from .._helpers import register_format

_NEEDS_OPENVDB = (
    "OpenVDB (.vdb) format requires the OpenVDB provider: install "
    "meshioplusplus-openvdb (pip install meshioplusplus[openvdb]) or build "
    "with -DMESHIOPLUSPLUS_WITH_OPENVDB=ON"
)


def read(filename):
    """Read an OpenVDB ``.vdb`` file into a uniform 3D hexahedral lattice."""
    if is_buffer(filename, "r"):
        raise NotImplementedError("meshio++: openvdb: reading needs a file path")
    from .._plugins import load_plugins

    load_plugins()
    reader = getattr(_core, "openvdb_read", None) if _core is not None else None
    if reader is None:
        raise NotImplementedError(f"meshio++: openvdb: {_NEEDS_OPENVDB}")
    return reader(str(filename))


def write(filename, mesh):
    """Write a uniform 3D hexahedral lattice (such as ``voxelize`` or ``sdf``)
    to an OpenVDB ``.vdb`` file."""
    if is_buffer(filename, "w"):
        raise NotImplementedError("meshio++: openvdb: writing needs a file path")
    from .._plugins import load_plugins

    load_plugins()
    writer = getattr(_core, "openvdb_write", None) if _core is not None else None
    if writer is None:
        raise NotImplementedError(f"meshio++: openvdb: {_NEEDS_OPENVDB}")
    writer(str(filename), mesh)


register_format("openvdb", [".vdb"], read, {"openvdb": write})

__all__ = ["read", "write"]
