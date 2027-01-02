"""Figures drawn for the paper (``paper/``), at the size of its text block.

They show what ``architecture`` and ``regions`` show, with fewer and larger
words: those two are 900 units wide, and shrunk to a page their labels would be
5 pt high. ``gen_diagrams.py --pdf`` writes these; no documentation page uses them.
"""

from collections import OrderedDict

from diaglib import palette as P
from diaglib.svg import Canvas


def layers():
    c = Canvas(520, 300, "The layers of meshio++")
    rows = [
        (["Python"], P.PYTHON, 12, 92),
        (["Fortran, Julia, R,", "Octave, Rust"], P.CABI, 112, 130),
        (["Browser"], P.WASM, 250, 92),
        (["Command lines,", "agents, viewers"], P.INK_2, 350, 158),
    ]
    for label, colour, x, w in rows:
        c.box(x, 12, w, 44, label, color=colour, size=P.SIZE_SMALL)
    surfaces = [
        (["Python binding"], "and a Python engine", P.PYTHON, 12, 116),
        (["C interface"], "handles, no exceptions", P.CABI, 136, 140),
        (["WebAssembly"], "the browser's build", P.WASM, 284, 116),
        (["C++"], "headers, module", P.CORE, 408, 100),
    ]
    for label, sub, colour, x, w in surfaces:
        c.box(
            x, 84, w, 44, label, color=colour, size=P.SIZE_LABEL, sub=sub, sub_size=10
        )
        c.arrow(x + w / 2, 128, x + w / 2, 148, stroke=P.INK_2, sw=1.2)
    for x0, x1, colour in (
        (58, 58, P.PYTHON),
        (177, 190, P.CABI),
        (296, 330, P.WASM),
        (429, 458, P.INK_2),
    ):
        c.arrow(x0, 56, x1, 82, stroke=colour, sw=1.2)
    c.rrect(12, 150, 496, 138, fill=P.CORE, fill_opacity=0.05, stroke=P.CORE, rx=8)
    c.text(24, 170, "one C++20 core", anchor="start", weight="700", fill=P.CORE)
    parts = [
        ("Format registry", "reader, writer, options", P.FORMATS, 24, 150),
        ("Operations", "meshes and fields", P.CORE, 184, 150),
        ("Providers", "CAD kernel, meshers", P.DATA, 344, 152),
    ]
    for label, sub, colour, x, w in parts:
        c.box(x, 180, w, 44, label, color=colour, sub=sub, sub_size=10)
    c.box(
        24,
        236,
        472,
        40,
        "Access functions over the mesh",
        color=P.INK_2,
        fill_opacity=0.06,
        sub="three storage layouts: Python's, the browser's, Kratos's",
        sub_size=10,
    )
    return c.render()


def groups():
    c = Canvas(520, 236, "Each format's word for a group of cells maps to a region")
    sources = [
        ("Gmsh", "physical group"),
        ("Exodus", "block, node set, side set"),
        ("Abaqus", "node set, element set, surface"),
        ("MED", "family, group"),
        ("OpenFOAM", "patch, zone"),
        ("Kratos", "sub-model part"),
    ]
    for k, (fmt, what) in enumerate(sources):
        y = 10 + k * 37
        c.box(12, y, 218, 30, f"{fmt}: {what}", color=P.FORMATS, size=P.SIZE_SMALL)
        c.line(230, y + 15, 266, 117, stroke=P.FORMATS, sw=1.2)
    c.rrect(268, 62, 108, 110, fill=P.REGIONS, fill_opacity=0.1, stroke=P.REGIONS, rx=8)
    c.text(322, 84, "Region", size=P.SIZE_TITLE, weight="700")
    for k, field in enumerate(("name", "dimension", "tag", "entries")):
        c.text(322, 104 + k * 17, field, size=P.SIZE_SMALL, fill=P.INK_2)
    kinds = [
        ("points", "point", P.DATA),
        ("cells", "cell", P.CORE),
        ("sides", "cell, facet", P.CABI),
    ]
    for k, (kind, entry, colour) in enumerate(kinds):
        y = 24 + k * 68
        c.arrow(376, 117, 410, y + 24, stroke=P.REGIONS, sw=1.4)
        c.box(412, y, 96, 48, kind, color=colour, sub=entry)
    return c.render()


PAPER = OrderedDict([("layers", layers), ("groups", groups)])
