"""Desktop GUI for meshio++.

The package is split so that everything except the window is testable without
Qt or VTK:

* :mod:`.session` -- documents, view state, the command log and macros. Imports
  neither Qt nor VTK.
* :mod:`.vtk_adapter` -- meshio++ ``Mesh`` to ``vtkUnstructuredGrid`` without
  copying where the layouts agree. Imports VTK only.
* :mod:`.ui` -- the Qt window, the VTK viewport and the IPython console.
"""

from .session import Document, Session, ViewState, find_macros, macro_dirs

__all__ = ["Document", "Session", "ViewState", "macro_dirs", "find_macros"]
