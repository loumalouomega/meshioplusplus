from .. import _core  # noqa: F401 (the shims look it up at call time)
from .._helpers import register_format
from .._shims import vtk_xml_shims
from ._vtpd import read as _py_read  # noqa: F401
from ._vtpd import write as _py_write  # noqa: F401

read, write = vtk_xml_shims(
    __name__,
    "vtpd",
    """Read a VTK XML PartitionedDataSet (``.vtpd``) file, merging pieces with
    ``partition:part`` cell data; ``piece`` keeps one file.""",
    """Write a mesh as a VTK XML PartitionedDataSet (``.vtpd``): one ``.vtu``
    piece per ``partition:part`` value plus the index file.""",
    pieces=True,
)

register_format("vtpd", [".vtpd"], read, {"vtpd": write})

__all__ = ["read", "write"]
