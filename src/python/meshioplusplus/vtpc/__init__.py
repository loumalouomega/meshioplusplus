from .. import _core  # noqa: F401 (the shims look it up at call time)
from .._helpers import register_format
from .._shims import vtk_xml_shims
from ._vtpc import read as _py_read  # noqa: F401
from ._vtpc import write as _py_write  # noqa: F401

read, write = vtk_xml_shims(
    __name__,
    "vtpc",
    """Read a VTK XML PartitionedDataSetCollection (``.vtpc``) file: its pieces
    merged, and every node of its data assembly that lists datasets a cell region
    named by the node's ``/`` path. ``piece`` keeps one file, counted over every
    dataset.""",
    """Write a mesh as a VTK XML PartitionedDataSetCollection (``.vtpc``): one
    dataset per distinct set of cell regions, the regions as the data assembly over
    them, and one ``.vtu`` per dataset and ``partition:part``.""",
    pieces=True,
)

register_format("vtpc", [".vtpc"], read, {"vtpc": write})

__all__ = ["read", "write"]
