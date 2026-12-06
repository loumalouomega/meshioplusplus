"""Record ParaView's Fides reading and writing as the ``vtx`` Fides schema's oracle.

Run with ParaView's ``pvpython`` (the Kitware 6.0.1 binary was used)::

    pvpython tools/gen_fides_reference.py fixtures tests/python/meshes/fides
    pvpython tools/gen_fides_reference.py read file.bp out.npz

``fixtures`` has ``FidesWriter`` write one ``.bp`` per data model (``unstructured`` with two cell types and ``uniform``; ``FidesWriter`` writes no rectilinear grid, so ``rectilinear.bp`` is written with the ``adios2`` Python package, per ``tests/python/test_vtx_fides.py``, and recorded with ``read``) and, next to each, a
``<name>.reference.npz`` of what ``FidesReader`` (after ``MergeBlocks``) shows:
``points``, ``connectivity``, ``types``, ``point/<name>`` and ``cell/<name>``
(a grid reads as its points and cells). ``read`` records the same for any Fides file, which is how the tests
check a file meshio++ wrote against ParaView.
"""

import sys
from pathlib import Path

import numpy as np


def _record(path, out):
    from paraview import servermanager
    from paraview import simple as pv
    from vtkmodules.util.numpy_support import vtk_to_numpy

    reader = pv.FidesReader(FileName=str(path))
    reader.UpdatePipelineInformation()
    merged = pv.MergeBlocks(Input=reader)
    merged.UpdatePipeline()
    grid = servermanager.Fetch(merged)
    # MergeBlocks turns an image or rectilinear grid into an unstructured one
    res = {
        "points": vtk_to_numpy(grid.GetPoints().GetData()).astype(np.float64),
        "connectivity": vtk_to_numpy(grid.GetCells().GetConnectivityArray()),
        "types": vtk_to_numpy(grid.GetCellTypesArray()).astype(np.int64),
    }
    for data, kind in ((grid.GetPointData(), "point"), (grid.GetCellData(), "cell")):
        for i in range(data.GetNumberOfArrays()):
            array = data.GetArray(i)
            res[f"{kind}/{array.GetName()}"] = vtk_to_numpy(array)
    np.savez(out, **res)


def _fixtures(directory):
    import numpy as np
    from paraview import simple as pv
    from vtkmodules.numpy_interface import dataset_adapter as dsa
    from vtkmodules.util.numpy_support import numpy_to_vtk
    from vtkmodules.vtkCommonCore import vtkPoints
    from vtkmodules.vtkCommonDataModel import vtkImageData, vtkUnstructuredGrid

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)

    ug = vtkUnstructuredGrid()
    points = vtkPoints()
    points.SetData(
        numpy_to_vtk(
            np.array(
                [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1]], dtype=float
            )
        )
    )
    ug.SetPoints(points)
    ug.InsertNextCell(5, 3, [0, 1, 2])
    ug.InsertNextCell(10, 4, [0, 1, 2, 4])
    w = dsa.WrapDataObject(ug)
    w.PointData.append(np.arange(15, dtype=float).reshape(5, 3), "vec")
    w.PointData.append(np.arange(5, dtype=float), "sc")
    w.CellData.append(np.array([7, 8], dtype=np.int32), "ci")

    img = vtkImageData()
    img.SetDimensions(3, 2, 2)
    img.SetOrigin(1.0, 2.0, 3.0)
    img.SetSpacing(0.5, 2.0, 1.5)
    w = dsa.WrapDataObject(img)
    w.PointData.append(np.arange(12, dtype=float), "p")

    for name, data in (("unstructured", ug), ("uniform", img)):
        path = directory / f"{name}.bp"
        producer = pv.TrivialProducer()
        producer.GetClientSideObject().SetOutput(data)
        pv.FidesWriter(Input=producer, FileName=str(path)).UpdatePipeline(0.0)
        _record(path, directory / f"{name}.reference.npz")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "fixtures":
        _fixtures(sys.argv[2])
    elif len(sys.argv) == 4 and sys.argv[1] == "read":
        _record(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
