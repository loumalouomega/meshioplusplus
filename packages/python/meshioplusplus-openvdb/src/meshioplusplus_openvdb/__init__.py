"""OpenVDB (.vdb) sparse-volume I/O for meshio++: importing it registers the provider."""

from . import _openvdb

__version__ = _openvdb.__version__
__openvdb_version__ = _openvdb.__openvdb_version__

__all__ = ["__version__", "__openvdb_version__"]
