"""Draw on a sketch plane: entities, edits, defects and domains."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QFormLayout, QListWidget, QListWidgetItem

from .. import sketch_geometry as sg
from ..sketch_planes import parse_coord
from .dock_kit import ToolDock, fill_table
from .tool_panels import section


class DrawingDock(ToolDock):
    def __init__(self, window):
        super().__init__("Sketch drawing", "drawingDock", window)
        self._build_plane()
        self._build_entities()
        self._build_edit()
        self._build_checks()
        self.finish()

    # -- plane ----------------------------------------------------------------
    def _build_plane(self):
        layout = section(self.layout_, "Sketch plane")
        form = QFormLayout()
        layout.addLayout(form)
        self.plane_kind = self.combo(
            "Plane source", ("datum", "picked face", "three points")
        )
        self.datum = self.combo("Datum plane", ("xy", "yz", "zx"))
        self.three = self.line("Three points", hint="x,y,z ; x,y,z ; x,y,z")
        form.addRow("From", self.plane_kind)
        form.addRow("Datum", self.datum)
        form.addRow("Points", self.three)
        self.start_button = self.button(layout, "Start drawing", self.start)
        self.axes_label = self.line("Plane axes and normal")
        self.axes_label.setReadOnly(True)
        layout.addWidget(self.axes_label)

    def start(self):
        kind = self.plane_kind.currentText()
        if kind == "datum":
            ok = self.run("sketch_start", "datum", datum=self.datum.currentText())
        elif kind == "picked face":
            cell = getattr(self.window, "_last_query_cell", None)
            ok = self.run("sketch_start", "face", cell=cell)
        else:
            points = self.attempt(
                "read the points",
                lambda: [
                    [float(v) for v in part.split(",")]
                    for part in self.three.text().split(";")
                ],
            )
            if points is None:
                return
            ok = self.run("sketch_start", "points", points=points)
        if ok:
            self.refresh()
            self.status.setText("Drawing started")

    # -- entities -------------------------------------------------------------
    def _build_entities(self):
        layout = section(self.layout_, "Draw")
        self.command = self.line(
            "Drawing command",
            hint="line 0,0 @2,0 | circle 1,1 0.5 | slot 0,0 6 1 | tarc 2,2 "
            "| arc 0,0 2,0 1,1 | spline 0,0 1,1 2,0 | construction 0,0 0,5",
        )
        self.command.returnPressed.connect(self.draw)
        layout.addWidget(self.command)
        self.button(layout, "Draw", self.draw)
        self.entities = self.table(
            layout, "Entities", ("#", "Type", "Points", "Closed", "Ends")
        )
        self.button(layout, "Undo sketch", self.undo)

    def draw(self):
        if self.run("sketch_draw", self.command.text()):
            self.command.clear()
            self.refresh()

    def undo(self):
        if self.run("sketch_undo"):
            self.refresh()

    # -- editing --------------------------------------------------------------
    def _build_edit(self):
        layout = section(self.layout_, "Edit and snap")
        form = QFormLayout()
        layout.addLayout(form)
        self.operation = self.combo(
            "Edit", ("trim", "extend", "split", "offset", "mirror", "delete")
        )
        self.argument = self.line(
            "Edit argument",
            hint="point x,y | distance | two points x,y x,y for mirror",
        )
        form.addRow("Edit selected", self.operation)
        form.addRow("At / distance", self.argument)
        self.button(layout, "Apply edit", self.edit)
        self.snap_point = self.line("Point to snap", hint="x,y")
        self.snap_override = self.combo(
            "Snap override",
            (
                "all",
                "off",
                "vertex",
                "midpoint",
                "intersection",
                "centre",
                "tangent",
                "grid",
            ),
        )
        self.grid = self.number("Grid spacing", 0.0, 0.0, 1e9)
        form.addRow("Snap", self.snap_point)
        form.addRow("Using", self.snap_override)
        form.addRow("Grid", self.grid)
        self.button(layout, "Snap point", self.snap)

    def edit(self):
        row = self.entities.currentRow()
        if row < 0:
            self.status.setText("Select an entity first")
            return
        op = self.operation.currentText()
        words = self.argument.text().split()

        def arguments():
            if op == "delete":
                return ()
            if op == "offset":
                return (float(words[0]),)
            if op == "mirror":
                return (parse_coord(words[0]), parse_coord(words[1]))
            return (parse_coord(words[0]),)

        args = self.attempt("read the edit", arguments)
        if args is not None and self.run("sketch_edit", op, row, *args):
            self.refresh()

    def snap(self):
        point = self.attempt(
            "read the point", lambda: parse_coord(self.snap_point.text())
        )
        if point is None:
            return None
        override = self.snap_override.currentText()
        found = self.attempt(
            "snap",
            lambda: self.session.sketch_snap(
                point[0],
                point[1],
                grid=self.grid.value() or None,
                override=None if override == "all" else override,
            ),
        )
        if found is None:
            return None
        (x, y), relation = found
        self.snap_point.setText(f"{x:.9g},{y:.9g}")
        self.status.setText(f"Snapped to {x:.6g},{y:.6g}: records {relation}")
        return found

    # -- defects and domains ----------------------------------------------------
    def _build_checks(self):
        layout = section(self.layout_, "Defects, domains and solids")
        self.button(layout, "Check the sketch", self.check)
        self.issues = self.table(layout, "Sketch defects", ("Defect", "Point"))
        self.issues.itemSelectionChanged.connect(self.zoom)
        self.domain_list = QListWidget()
        self.domain_list.setAccessibleName("Domains to sweep")
        self.domain_list.setMaximumHeight(120)
        layout.addWidget(self.domain_list)
        form = QFormLayout()
        layout.addLayout(form)
        self.distance = self.number("Extrude distance", 1.0, -1e9, 1e9)
        self.layers = self.number("Layers", 1.0, 1.0, 1000.0, 0)
        self.axis = self.line("Revolve axis", "0,0 0,1", "x,y x,y")
        self.angle = self.number("Revolve angle", 360.0, -360.0, 360.0, 2)
        form.addRow("Distance", self.distance)
        form.addRow("Layers", self.layers)
        form.addRow("Axis", self.axis)
        form.addRow("Angle", self.angle)
        self.button(layout, "Extrude selected domains", self.extrude)
        self.button(layout, "Revolve selected domains", self.revolve)

    def check(self):
        issues = self.attempt("check the sketch", self.session.sketch_defects)
        if issues is None:
            return None
        self._issues = issues
        fill_table(
            self.issues,
            [(d["kind"], " ".join(f"{v:.4g}" for v in d["point"])) for d in issues],
        )
        found = self.session.sketch_domains()
        self.domain_list.clear()
        for i, d in enumerate(found):
            item = QListWidgetItem(
                f"{i}: {d['kind']} area {d['area']:.6g}, {len(d['holes'])} hole(s)"
            )
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Checked)
            self.domain_list.addItem(item)
        total = sum(d["area"] for d in found)
        self.status.setText(
            f"{len(issues)} defect(s); {len(found)} domain(s), area {total:.6g}"
        )
        return issues

    def zoom(self):
        row = self.issues.currentRow()
        scene = getattr(self.window, "scene", None)
        if row < 0 or scene is None:
            return
        plane = self.session._drawing()["plane"]
        world = plane.to_world(np.asarray(self._issues[row]["point"]))[0]
        scene.focus_point(world, 0.2)
        self.window._render_canvas()

    def checked_domains(self):
        return [
            i
            for i in range(self.domain_list.count())
            if self.domain_list.item(i).checkState() == Qt.Checked
        ]

    def extrude(self):
        if self.run(
            "sketch_extrude",
            self.distance.value(),
            self.checked_domains(),
            layers=int(self.layers.value()),
        ):
            self.status.setText("Added the extruded volume")

    def revolve(self):
        axis = self.attempt(
            "read the axis",
            lambda: [parse_coord(w) for w in self.axis.text().split()],
        )
        if axis and self.run(
            "sketch_revolve",
            axis[0],
            axis[1],
            self.angle.value(),
            self.checked_domains(),
        ):
            self.status.setText("Added the revolved volume")

    # -- shared -----------------------------------------------------------------
    def refresh(self):
        state = self.session._drawing()
        fill_table(
            self.entities,
            [
                (
                    i,
                    e["type"],
                    len(e["points"]),
                    "yes" if e["closed"] else "no",
                    " ".join(f"{v:.4g}" for v in (*e["points"][0], *e["points"][-1])),
                )
                for i, e in enumerate(state["entities"])
            ],
        )
        info = self.session.sketch_plane_info()
        self.axes_label.setText(
            "u {u}  v {v}  n {normal}".format(
                **{
                    k: [round(x, 4) for x in v]
                    for k, v in info.items()
                    if k != "matrix"
                }
            )
        )
        self.preview()

    def preview(self):
        """Draw the entities and the plane's axes over the model."""
        state = self.session._drawing()
        plane = state["plane"]
        points, segments = [], []
        for e in state["entities"]:
            for a, b in sg.segments_of(e):
                segments.append((len(points), len(points) + 1))
                points.extend(plane.to_world(np.asarray([a, b])))
        if points:
            span = float(np.linalg.norm(np.ptp(np.asarray(points), axis=0))) or 1.0
            for axis in (plane.u, plane.v, plane.n):
                segments.append((len(points), len(points) + 1))
                points += [plane.origin, plane.origin + 0.2 * span * axis]
        self.overlay(
            np.asarray(points) if points else None, segments, color=(0.2, 0.8, 1.0)
        )
