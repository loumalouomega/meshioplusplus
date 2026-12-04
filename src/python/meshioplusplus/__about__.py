from importlib import import_module as _import_module
from typing import Any

try:
    # Written at build time (pyproject.toml's [[tool.scikit-build.generate]]),
    # so importing the package does not pay for importlib.metadata.
    from ._version import __version__ as _generated_version

    __version__: str = _generated_version
except ImportError:  # a source tree on sys.path rather than an installed build
    _metadata: Any = None
    for _mod_name in ("importlib.metadata", "importlib_metadata"):
        try:
            _metadata = _import_module(_mod_name)
            break
        except ImportError:
            continue

    if _metadata is not None:
        try:
            __version__ = str(_metadata.version("meshioplusplus"))
        except Exception:
            __version__ = "unknown"
    else:
        __version__ = "unknown"

__all__ = ["__version__"]
