#!/usr/bin/env python3
"""Regenerate ``tests/python/meshes/step_ap242``: AP242 files written by
OpenCASCADE, the references of the kernel-free STEP reader.

Needs OpenCASCADE's Python bindings (``pip install cadquery-ocp``); the files name
the version that wrote them. The part is a 40 x 30 x 10 plate with a hole of
diameter 12 through its middle.

* ``plate_pmi.step``: the B-rep and its triangles, with datums, tolerances and
  dimensions;
* ``plate_assembly.step``: two instances of it, the second turned and moved;
* ``plate_shell.step``: the triangles alone, as a ``TESSELLATED_SHELL``.

    python tools/gen_step_fixtures.py [outdir]
"""

import math
import pathlib
import sys

import OCP.XCAFDimTolObjects as X
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.collections import Sequence_TDF_Label
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.Interface import Interface_Static
from OCP.STEPCAFControl import STEPCAFControl_Writer
from OCP.STEPControl import STEPControl_StepModelType
from OCP.TCollection import TCollection_ExtendedString, TCollection_HAsciiString
from OCP.TDataStd import TDataStd_Name
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS, TopoDS_Face, TopoDS_Shell
from OCP.XCAFDoc import (
    XCAFDoc_Datum,
    XCAFDoc_Dimension,
    XCAFDoc_DocumentTool,
    XCAFDoc_GeomTolerance,
)


def plate():
    box = BRepPrimAPI_MakeBox(40.0, 30.0, 10.0).Shape()
    axis = gp_Ax2(gp_Pnt(20, 15, -1), gp_Dir(0, 0, 1))
    shape = BRepAlgoAPI_Cut(
        box, BRepPrimAPI_MakeCylinder(axis, 6.0, 12.0).Shape()
    ).Shape()
    BRepMesh_IncrementalMesh(shape, 0.5)
    return shape


def faces(shape):
    explorer = TopExp_Explorer(shape, TopAbs_FACE)
    while explorer.More():
        yield TopoDS.Face(explorer.Current())
        explorer.Next()


def document():
    doc = TDocStd_Document(TCollection_ExtendedString("XmlOcaf"))
    return doc, XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())


def name(label, text):
    TDataStd_Name.Set_s(label, TCollection_ExtendedString(text))


def save(doc, path, tessellated):
    writer = STEPCAFControl_Writer()
    Interface_Static.SetIVal_s("write.step.schema", 5)  # AP242
    Interface_Static.SetIVal_s("write.step.tessellated", tessellated)
    writer.SetDimTolMode(True)
    writer.SetNameMode(True)
    writer.Transfer(doc, STEPControl_StepModelType.STEPControl_AsIs)
    writer.Write(str(path))


def assembly(path):
    doc, shapes = document()
    part = shapes.AddShape(plate(), False)
    name(part, "plate")
    stack = shapes.NewShape()
    name(stack, "stack")
    shapes.AddComponent(stack, part, TopLoc_Location(gp_Trsf()))
    turn, move = gp_Trsf(), gp_Trsf()
    turn.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), math.pi / 2)
    move.SetTranslation(gp_Vec(100, 0, 50))
    move.Multiply(turn)
    shapes.AddComponent(stack, part, TopLoc_Location(move))
    shapes.UpdateAssemblies()
    save(doc, path, 1)


def shell(path):
    """The faces with their triangulation and no surface."""
    builder, out = BRep_Builder(), TopoDS_Shell()
    builder.MakeShell(out)
    for face in faces(plate()):
        bare = TopoDS_Face()
        builder.MakeFace(bare, BRep_Tool.Triangulation_s(face, TopLoc_Location()))
        bare.Orientation(face.Orientation())
        builder.Add(out, bare)
    doc, shapes = document()
    name(shapes.AddShape(out, False), "plate")
    save(doc, path, 2)


def pmi(path):
    doc, shapes = document()
    shape = plate()
    part = shapes.AddShape(shape, False)
    name(part, "plate")
    tool = XCAFDoc_DocumentTool.DimTolTool_s(doc.Main())
    label = {}
    for face in faces(shape):
        surface = BRepAdaptor_Surface(face)
        key = "hole"
        if surface.GetType() != GeomAbs_Cylinder:
            point = surface.Value(
                (surface.FirstUParameter() + surface.LastUParameter()) / 2,
                (surface.FirstVParameter() + surface.LastVParameter()) / 2,
            )
            key = (round(point.X()), round(point.Y()), round(point.Z()))
        label[key] = shapes.AddSubShape(part, face)
    top, bottom = label[20, 15, 10], label[20, 15, 0]
    side, hole = label[0, 15, 5], label["hole"]

    def enum(kind, value):
        return getattr(getattr(X, kind), f"{kind}_{value}")

    def tolerance(kind, value, feature, datums=(), diameter=False, mmc=False):
        out = tool.AddGeomTolerance()
        data = X.XCAFDimTolObjects_GeomToleranceObject()
        data.SetType(enum("XCAFDimTolObjects_GeomToleranceType", kind))
        data.SetValue(value)
        if diameter:
            data.SetTypeOfValue(
                enum("XCAFDimTolObjects_GeomToleranceTypeValue", "Diameter")
            )
        if mmc:
            data.SetMaterialRequirementModifier(
                enum("XCAFDimTolObjects_GeomToleranceMatReqModif", "M")
            )
        XCAFDoc_GeomTolerance.Set_s(out).SetObject(data)
        tool.SetGeomTolerance(feature, out)
        for i, (face, letter) in enumerate(datums):
            datum = tool.AddDatum()
            what = X.XCAFDimTolObjects_DatumObject()
            what.SetName(TCollection_HAsciiString(letter))
            what.SetPosition(i + 1)
            XCAFDoc_Datum.Set_s(datum).SetObject(what)
            on = Sequence_TDF_Label()
            on.Append(face)
            tool.SetDatum(on, datum)
            tool.SetDatumToGeomTol(datum, out)

    def dimension(kind, value, lower, upper, *features):
        out = tool.AddDimension()
        data = X.XCAFDimTolObjects_DimensionObject()
        data.SetType(enum("XCAFDimTolObjects_DimensionType", kind))
        data.SetValue(value)
        data.SetUpperTolValue(upper)
        data.SetLowerTolValue(lower)
        XCAFDoc_Dimension.Set_s(out).SetObject(data)
        tool.SetDimension(*features, out)

    tolerance("Flatness", 0.05, top)
    tolerance("Cylindricity", 0.03, hole)
    tolerance("Perpendicularity", 0.1, hole, [(bottom, "A")], diameter=True)
    tolerance("Parallelism", 0.08, top, [(bottom, "A")])
    both = [(bottom, "A"), (side, "B")]
    tolerance("Position", 0.2, hole, both, diameter=True, mmc=True)
    dimension("Size_Diameter", 12.0, 0.05, 0.1, hole)
    dimension("Location_LinearDistance", 10.0, 0.2, 0.2, bottom, top)
    save(doc, path, 1)


def main():
    root = pathlib.Path(__file__).resolve().parent.parent
    out = root / "tests" / "python" / "meshes" / "step_ap242"
    if len(sys.argv) > 1:
        out = pathlib.Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    pmi(out / "plate_pmi.step")
    assembly(out / "plate_assembly.step")
    shell(out / "plate_shell.step")


if __name__ == "__main__":
    main()
