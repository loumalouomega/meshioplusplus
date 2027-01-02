"""The callouts of a STEP file (datums, geometric tolerances, dimensions), the
twin of ``detail/step_pmi.cpp``: the field data ``step:pmi`` (JSON text as uint8
bytes) and a cell region ``pmi:<name>`` for each set of faces a callout names."""

from __future__ import annotations

import math

import numpy as np

from .._common import warn
from .._json_text import dumps
from ._part21 import Enum, Ref, StepFile, at, refs
from ._tessellated import add_region, linked_face, unit_factor

NAME = "step:pmi"

_TOLERANCES = {
    "ANGULARITY_TOLERANCE": "angularity",
    "CIRCULAR_RUNOUT_TOLERANCE": "circular_runout",
    "COAXIALITY_TOLERANCE": "coaxiality",
    "CONCENTRICITY_TOLERANCE": "concentricity",
    "CYLINDRICITY_TOLERANCE": "cylindricity",
    "FLATNESS_TOLERANCE": "flatness",
    "LINE_PROFILE_TOLERANCE": "line_profile",
    "PARALLELISM_TOLERANCE": "parallelism",
    "PERPENDICULARITY_TOLERANCE": "perpendicularity",
    "POSITION_TOLERANCE": "position",
    "ROUNDNESS_TOLERANCE": "circularity",
    "STRAIGHTNESS_TOLERANCE": "straightness",
    "SURFACE_PROFILE_TOLERANCE": "surface_profile",
    "SYMMETRY_TOLERANCE": "symmetry",
    "TOTAL_RUNOUT_TOLERANCE": "total_runout",
}
_DIMENSIONS = (
    "DIMENSIONAL_SIZE",
    "ANGULAR_SIZE",
    "DIMENSIONAL_LOCATION",
    "ANGULAR_LOCATION",
    "DIRECTED_DIMENSIONAL_LOCATION",
)


class _Pmi:
    def __init__(self, mesh, file: StepFile):
        self.mesh, self.file = mesh, file
        self.items: dict = {}
        self.related: dict = {}
        self.relating: dict = {}
        self.values: dict = {}
        self.limits: dict = {}
        self.zones: dict = {}
        self.regions: dict = {}
        self.names: set = set()
        self.unplaced = 0
        faces = mesh.cell_data["step:face"][0]
        bodies = mesh.cell_data["step:body"][0]
        # A part placed several times has its callouts on the first.
        self.cells: dict = {}
        for face in np.unique(faces):
            cells = np.flatnonzero(faces == face)
            self.cells[int(face)] = cells[bodies[cells] == bodies[cells[0]]]

    def index(self):
        file = self.file
        for ident in file:
            keyword = file.simple(ident)
            args = file.args(ident, keyword)
            if keyword in (
                "GEOMETRIC_ITEM_SPECIFIC_USAGE",
                "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
            ):
                item = at(args, 4)
                found = [item] if isinstance(item, Ref) else refs(item)
                self.items.setdefault(at(args, 2), []).extend(found)
            elif keyword in (
                "SHAPE_ASPECT_RELATIONSHIP",
                "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP",
            ):
                self.related.setdefault(at(args, 2), []).append(at(args, 3))
                self.relating.setdefault(at(args, 3), []).append(at(args, 2))
            elif keyword == "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION":
                shown = file.args(at(args, 1), "SHAPE_DIMENSION_REPRESENTATION")
                if shown is not None:
                    self.values[at(args, 0)] = refs(at(shown, 1))
            elif keyword == "PLUS_MINUS_TOLERANCE":
                limits = file.args(at(args, 0), "TOLERANCE_VALUE")
                if limits is not None:
                    self.limits[at(args, 1)] = (at(limits, 0), at(limits, 1))
            elif keyword == "TOLERANCE_ZONE":
                form = file.args(at(args, 5), "TOLERANCE_ZONE_FORM")
                for tolerance in refs(at(args, 4)):
                    self.zones[tolerance] = at(form, 0, str) or ""

    def measure(self, ident):
        """A value with its unit, in millimetres or degrees."""
        parts = self.file.parts(ident)
        for keyword, args in parts.items():
            item = keyword == "MEASURE_REPRESENTATION_ITEM"
            if not item and not keyword.endswith("MEASURE_WITH_UNIT"):
                continue
            value, unit = at(args, int(item), (int, float)), at(args, 1 + item, Ref)
            if value is None or isinstance(value, Ref) or unit is None:
                continue
            factor = unit_factor(self.file, unit)
            if not factor > 0.0:
                return None
            if "PLANE_ANGLE_UNIT" in self.file.parts(unit):
                factor = factor * 180.0 / math.pi
            return value * factor
        return None

    def faces(self, aspect, depth=0) -> set:
        """The faces an aspect is on: its own, else those of the aspects it is
        made of or, for a datum, established by."""
        out: set = set()
        if depth > 16:
            return out
        if aspect in self.items:
            for item in self.items[aspect]:
                keyword = self.file.simple(item)
                members = [item]
                if keyword in (
                    "SET_REPRESENTATION_ITEM",
                    "COMPOUND_REPRESENTATION_ITEM",
                ):
                    members = refs(at(self.file.args(item, keyword), 1))
                out.update(linked_face(self.file, m) for m in members)
            return out
        datum = "DATUM" in self.file.parts(aspect)
        for other in (self.relating if datum else self.related).get(aspect, ()):
            if "DATUM" not in self.file.parts(other):
                out |= self.faces(other, depth + 1)
        return out

    def region(self, aspect, name="") -> str:
        faces = tuple(sorted(f for f in self.faces(aspect) if f in self.cells))
        if not faces:
            self.unplaced += 1
            return ""
        if faces not in self.regions:
            if name:
                label = f"pmi:{name}"
            else:
                label = f"pmi:face{faces[0]}"
                label += f"+{len(faces) - 1}" if len(faces) > 1 else ""
            taken = {r.name for r in self.mesh.regions}
            while label in taken:
                label += "_"
            cells = np.concatenate([self.cells[f] for f in faces])
            add_region(self.mesh, label, np.sort(cells), faces[0])
            self.regions[faces] = label
        return self.regions[faces]

    def unique(self, name, kind) -> str:
        out, k = name, 2 if name else 1
        while not out or out in self.names:
            out, k = f"{name or kind}_{k}", k + 1
        self.names.add(out)
        return out

    def datum(self, ident, depth=0) -> str:
        """The letter of a datum, or ``A-B`` for a common one."""
        parts = self.file.parts(ident)
        if depth > 8:
            return ""
        if "DATUM" in parts:
            return at(parts["DATUM"], 4, str) or ""
        if "DATUM_REFERENCE" in parts:
            return self.datum(at(parts["DATUM_REFERENCE"], 1), depth + 1)
        for keyword in ("DATUM_REFERENCE_COMPARTMENT", "DATUM_REFERENCE_ELEMENT"):
            base = at(parts.get(keyword), 4)
            if isinstance(base, Ref):
                return self.datum(base, depth + 1)
            if base is not None:
                found = (self.datum(i, depth + 1) for i in refs(base))
                return "-".join(t for t in found if t)
        return ""

    def tolerance(self, ident, kind):
        parts = self.file.parts(ident)
        alone = len(parts) == 1
        args = next(iter(parts.values())) if alone else parts.get("GEOMETRIC_TOLERANCE")
        limit = self.measure(at(args, 2, Ref))
        if limit is None or len(args) < 4:
            return None
        with_datums = parts.get("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE")
        datums = []
        for system in refs(at(args, 4) if alone else at(with_datums, 0)):
            compartments = [system]
            found = self.file.args(system, "DATUM_SYSTEM")
            if found is not None:
                compartments = refs(at(found, 4))
            datums += [t for t in map(self.datum, compartments) if t]
        modifiers = at(parts.get("GEOMETRIC_TOLERANCE_WITH_MODIFIERS"), 0, list) or []
        return {
            "name": self.unique(at(args, 0, str) or "", kind),
            "type": kind,
            "limit": limit,
            "region": self.region(at(args, 3, Ref)),
            "datums": datums,
            "modifiers": [str(m).lower() for m in modifiers if isinstance(m, Enum)],
            "zone": self.zones.get(ident, ""),
        }

    def dimension(self, ident, keyword):
        args = self.file.args(ident, keyword)
        size = keyword.endswith("_SIZE")
        name = at(args, 1 if size else 0, str) or ""
        aspects = [a for a in (args[:1] if size else args[2:4]) if isinstance(a, Ref)]
        label = name.lower()
        if keyword.startswith("ANGULAR"):
            kind = "angle"
        elif "diameter" in label:
            kind = "diameter"
        elif "radius" in label:
            kind = "radius"
        elif not size or "distance" in label:
            kind = "distance"
        else:
            kind = label or "size"
        nominal = lower = upper = None
        for measure in self.values.get(ident, ()):
            parts = self.file.parts(measure)
            own = parts.get("REPRESENTATION_ITEM") if len(parts) > 1 else None
            if len(parts) == 1:
                own = next(iter(parts.values()))
            what, value = at(own, 0, str), self.measure(measure)
            if value is None:
                continue
            if what == "upper limit":
                upper = value
            elif what == "lower limit":
                lower = value
            elif nominal is None:
                nominal = value
        if nominal is None and lower is not None and upper is not None:
            nominal = 0.5 * (lower + upper)
        if nominal is not None:
            lower = None if lower is None else lower - nominal
            upper = None if upper is None else upper - nominal
        if ident in self.limits:
            lower, upper = map(self.measure, self.limits[ident])
        return {
            "name": self.unique("", kind),
            "type": kind,
            "regions": [self.region(a) for a in aspects],
            "nominal": nominal,
            "lower": lower,
            "upper": upper,
        }

    def read(self):
        self.index()
        letters: dict = {}
        for ident in self.file:
            if "DATUM" in self.file.parts(ident):
                letters.setdefault(self.datum(ident), ident)
        letters.pop("", None)
        datums = [
            {"name": letter, "region": self.region(letters[letter], letter)}
            for letter in sorted(letters)
        ]
        tolerances, dimensions = [], []
        for ident in self.file:
            for keyword in self.file.parts(ident):
                if keyword in _TOLERANCES:
                    tolerances.append(self.tolerance(ident, _TOLERANCES[keyword]))
                elif keyword in _DIMENSIONS:
                    dimensions.append(self.dimension(ident, keyword))
        tolerances = [t for t in tolerances if t is not None]
        if not (datums or tolerances or dimensions):
            return
        if self.unplaced:
            warn(f"step: {self.unplaced} callout reference(s) name no face of the mesh")
        text = dumps(
            {"datums": datums, "tolerances": tolerances, "dimensions": dimensions},
            indent=0,
        )
        self.mesh.field_data[NAME] = np.frombuffer(
            text.encode("utf-8"), dtype=np.uint8
        ).copy()


def attach(mesh, file: StepFile):
    """Add the callouts of ``file`` to ``mesh``, whose cell data ``step:face``
    tells the B-rep face of each cell."""
    _Pmi(mesh, file).read()
