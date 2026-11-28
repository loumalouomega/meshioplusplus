"""Manifold surface booleans for meshio++: importing it registers the provider."""

from . import _manifold

__version__ = _manifold.__version__
__manifold_version__ = _manifold.__manifold_version__

__all__ = ["__version__", "__manifold_version__"]
