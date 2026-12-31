"""Write tests/python/meshes/cgns/polyhedra_paraview.cgns with ParaView's CGNS writer.

Two unit cubes sharing a face and a hexagonal prism apart from them, all polyhedra
(``NGON_n`` and ``NFACE_n`` sections), a point and a cell field. Run it with ParaView's
Python: ``pvpython tools/gen_cgns_polyhedra_fixture.py OUT.cgns``.
"""

import math
import sys

import vtk
from paraview.simple import CreateWriter, TrivialProducer

grid, points = vtk.vtkUnstructuredGrid(), vtk.vtkPoints()
points.SetDataTypeToDouble()
for z in (0.0, 1.0):
    for y in (0.0, 1.0):
        for x in (0.0, 1.0, 2.0):
            points.InsertNextPoint(x, y, z)
for z in (1.0, 3.0):
    for k in range(6):
        a = math.pi * k / 3
        points.InsertNextPoint(5 + math.cos(a), math.sin(a), z)
grid.SetPoints(points)


def box(i):
    a, b, c, d = i, i + 1, i + 4, i + 3
    e, f, g, h = (n + 6 for n in (a, b, c, d))
    return [
        [a, d, c, b],
        [e, f, g, h],
        [a, b, f, e],
        [b, c, g, f],
        [c, d, h, g],
        [d, a, e, h],
    ]


ring = list(range(12, 18))
prism = [ring[::-1], [n + 6 for n in ring]]
prism += [[12 + k, 12 + (k + 1) % 6, 18 + (k + 1) % 6, 18 + k] for k in range(6)]
for faces in (box(0), box(1), prism):
    ids = vtk.vtkIdList()
    ids.InsertNextId(len(faces))
    for face in faces:
        ids.InsertNextId(len(face))
        for n in face:
            ids.InsertNextId(n)
    grid.InsertNextCell(vtk.VTK_POLYHEDRON, ids)
for data, name, values in (
    (grid.GetPointData(), "Height", [grid.GetPoint(i)[2] for i in range(24)]),
    (grid.GetCellData(), "Label", [10.0, 20.0, 30.0]),
):
    array = vtk.vtkDoubleArray()
    array.SetName(name)
    for v in values:
        array.InsertNextValue(v)
    data.AddArray(array)
producer = TrivialProducer()
producer.GetClientSideObject().SetOutput(grid)
producer.UpdatePipeline()
CreateWriter(sys.argv[1], producer).UpdatePipeline()
