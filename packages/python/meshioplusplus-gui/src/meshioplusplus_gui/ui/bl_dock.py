"""Boundary-layer stack design from flow conditions."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import bl_design
from .parameter_help import group, parameter
from .tool_panels import section

FIELDS = (
    ("y_plus", "Target y+", 1.0),
    ("velocity", "Flow velocity (m/s)", 10.0),
    ("length", "Reference length (m)", 1.0),
    ("nu", "Kinematic viscosity (m²/s)", 1.5e-5),
    ("ratio", "Growth ratio", 1.2),
    ("thickness", "Stack thickness (m)", 0.02),
    ("core_size", "Core mesh size (m)", 0.01),
)


class BoundaryLayerDock(QDockWidget):
    def __init__(self, window):
        super().__init__("Boundary layer", window)
        self.setObjectName("boundaryLayerDock")
        self.window = window
        body = QWidget()
        self.setWidget(body)
        layout = QVBoxLayout(body)
        form = group(layout, "Flow conditions", "fluid")
        self.fields = {}
        for key, label, default in FIELDS:
            if key == "ratio":
                form = group(layout, "Layer growth", "material")
            box = QDoubleSpinBox()
            box.setDecimals(8)
            box.setRange(0.0, 1e12)
            box.setValue(default)
            box.setAccessibleName(label)
            self.fields[key] = box
            parameter(form, label, box)
        options0 = section(layout, "Solve a prescribed stack")
        form = QFormLayout()
        options0.addLayout(form)
        self.solve_for = QComboBox()
        self.solve_for.addItems(("first height", "ratio", "count", "thickness"))
        self.solve_for.setAccessibleName("Solve for")
        parameter(form, "Solve the stack for", self.solve_for)
        self.count = QDoubleSpinBox()
        self.count.setDecimals(0)
        self.count.setRange(1, 10000)
        self.count.setValue(12)
        self.count.setAccessibleName("Layer count")
        parameter(form, "Layer count", self.count)
        self.first_height = QDoubleSpinBox()
        self.first_height.setDecimals(10)
        self.first_height.setRange(0.0, 1e9)
        self.first_height.setValue(1e-4)
        self.first_height.setAccessibleName("First height")
        parameter(form, "First height (m)", self.first_height)
        options1 = section(layout, "Wall, symmetry and volume mesh")
        form = QFormLayout()
        options1.addLayout(form)
        self.wall = QLineEdit()
        self.wall.setAccessibleName("Wall region")
        self.wall.setPlaceholderText("wall region name")
        parameter(form, "Wall region", self.wall)
        self.symmetry_plane = QLineEdit()
        self.symmetry_plane.setPlaceholderText("px py pz  nx ny nz (optional)")
        self.symmetry_plane.setAccessibleName("Symmetry plane")
        self.symmetry_plane.setToolTip(
            "A plane (point, then normal) that the layers must not leave: the "
            "layer points above wall points lying on it are projected back."
        )
        parameter(form, "Symmetry plane", self.symmetry_plane)
        self.inward = QCheckBox("Extrude against the facet normal")
        self.inward.setAccessibleName("Extrude against the normal")
        form.addRow("", self.inward)
        self.normals_button = QPushButton("Show the wall normals")
        self.normals_button.clicked.connect(self.show_normals)
        self.rays_button = QPushButton("Preview the layer rays in the viewport")
        self.rays_button.clicked.connect(self.preview_rays)
        options2 = section(layout, "Gap and boundary roles")
        form = QFormLayout()
        options2.addLayout(form)
        self.gap = QDoubleSpinBox()
        self.gap.setDecimals(8)
        self.gap.setRange(0.0, 1e9)
        self.gap.setValue(0.02)
        self.gap.setAccessibleName("Channel gap")
        parameter(form, "Channel gap (m)", self.gap)
        self.compare_button = QPushButton("Compare strategies for this gap")
        self.compare_button.clicked.connect(self.compare)
        self.roles = QLineEdit()
        self.roles.setAccessibleName("Layer roles")
        self.roles.setPlaceholderText("Wall=wall, Inlet=exclude, Mid=symmetry")
        parameter(form, "Layer roles", self.roles)
        self.roles_button = QPushButton("Assign the layer roles")
        self.roles_button.clicked.connect(self.assign_roles)
        self.yplus_button = QPushButton("Colour the walls by the y+ of the first layer")
        self.yplus_button.clicked.connect(self.attach_y_plus)
        self.measure_button = QPushButton("Measure the first layer on these walls")
        self.measure_button.clicked.connect(self.measure)
        self.solve_button = QPushButton("Solve the stack")
        self.solve_button.clicked.connect(self.solve)
        self.button = QPushButton("Design stack")
        self.button.clicked.connect(self.design)
        layout.addWidget(self.button)
        options0.addWidget(self.solve_button)
        options3 = section(layout, "Assign wall patches")
        form = QFormLayout()
        options3.addLayout(form)
        options2.addWidget(self.roles_button)
        self.paint_name = QLineEdit()
        self.paint_name.setAccessibleName("Painted patch name")
        self.paint_name.setPlaceholderText("name for the selected facets, e.g. Painted")
        parameter(form, "Selected facets as", self.paint_name)
        self.paint_role = QComboBox()
        self.paint_role.addItems(("wall", "exclude", "symmetry"))
        self.paint_role.setAccessibleName("Painted patch role")
        parameter(form, "Role of those facets", self.paint_role)
        self.paint_button = QPushButton("Give the selected facets this role")
        self.paint_button.clicked.connect(self.paint)
        options3.addWidget(self.paint_button)
        self.grow_button = QPushButton("Grow the layers into a new volume mesh")
        self.grow_button.clicked.connect(self.grow)
        options1.addWidget(self.grow_button)
        options4 = section(layout, "Inspect and compare")
        self.explain_button = QPushButton(
            "Explain how the wall patches meet their neighbours"
        )
        self.explain_button.clicked.connect(self.explain)
        options4.addWidget(self.explain_button)
        options4.addWidget(self.measure_button)
        options4.addWidget(self.yplus_button)
        options4.addWidget(self.compare_button)
        options4.addWidget(self.rays_button)
        options4.addWidget(self.normals_button)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(("Layer", "Height", "Distance from wall"))
        self.table.setAccessibleName("Layers")
        layout.addWidget(self.table)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        layout.addWidget(self.status)

    def show_normals(self):
        """Draw each wall facet's normal (blue) and the side the layers would
        grow to (green: along the normal, or against it when the box is
        ticked) so the extrusion side can be chosen before generating."""
        import numpy as np

        from ..boundary_layers import facet_normals

        name = self.wall.text().strip()
        if not name:
            self.status.setText("Name the wall region first")
            return None
        try:
            mesh = self.window.session._require(None).mesh
            res = facet_normals(mesh, name)
        except Exception as exc:
            self.status.setText(f"Cannot show normals: {exc}")
            return None
        sign = -1.0 if self.inward.isChecked() else 1.0
        res["growth"] = res["centre"] + sign * (res["end"] - res["centre"])
        self.normals = res
        self.status.setText(
            f"{len(res['cells'])} facet(s) of '{name}': layers grow "
            + ("against" if sign < 0 else "along")
            + " the facet normal"
        )
        scene = getattr(self.window, "scene", None)
        if scene is not None and len(res["cells"]):
            pts = np.array(
                [
                    p
                    for k in range(len(res["cells"]))
                    for p in (res["centre"][k], res["growth"][k])
                ]
            )
            scene.show_overlay_lines(
                pts,
                [[2 * i, 2 * i + 1] for i in range(len(res["cells"]))],
                color=(0.2, 0.8, 0.3),
            )
        return res

    def preview_rays(self):
        """Draw a ray of the stack thickness from each facet of the wall
        region towards the wall facing it; red ones close the channel."""
        import numpy as np

        from ..boundary_layers import collision_rays

        name = self.wall.text().strip()
        if not name:
            self.status.setText("Name the wall region first")
            return None
        try:
            mesh = self.window.session._require(None).mesh
            res = collision_rays(
                mesh,
                name,
                self.fields["thickness"].value(),
                skip=getattr(self, "layer_roles", {}).get("blocked"),
            )
        except Exception as exc:
            self.status.setText(f"Cannot preview: {exc}")
            return None
        self.rays = res
        hit = len(res["colliding"])
        worst = min(res["clearance"]) if res["clearance"] else None
        self.status.setText(
            f"{len(res['cells'])} ray(s) from '{name}'; {hit} would collide"
            + ("" if worst is None else f"; least clearance {worst:.4g}")
        )
        scene = getattr(self.window, "scene", None)
        if scene is not None and res["cells"]:
            pick = [k for k, c in enumerate(res["cells"]) if c in set(res["colliding"])]
            keep = pick or list(range(len(res["cells"])))
            pts = np.array(
                [res[e][k] for k in keep for e in ("start", "end")], float
            ).reshape(-1, 3)
            scene.show_overlay_lines(
                pts,
                [[2 * i, 2 * i + 1] for i in range(len(keep))],
                color=(1.0, 0.2, 0.2) if pick else (0.2, 0.8, 0.3),
            )
        return res

    def assign_roles(self):
        """Give named boundary regions a role (wall, exclude, symmetry); the
        layer preview skips excluded and symmetry facets afterwards."""
        from ..boundary_layers import ROLES, assign_roles

        roles = {}
        try:
            for part in self.roles.text().split(","):
                if not part.strip():
                    continue
                if "=" not in part:
                    raise ValueError(f"expected name=role, got {part.strip()!r}")
                name, role = (x.strip() for x in part.split("=", 1))
                roles[name] = role
            if not roles:
                raise ValueError(f"give name=role pairs (roles: {', '.join(ROLES)})")
            res = assign_roles(self.window.session._require(None).mesh, roles)
        except Exception as exc:
            self.status.setText(f"Cannot assign roles: {exc}")
            return None
        self.layer_roles = res
        self.status.setText(
            "; ".join(
                f"{n}: {r['role']} ({r['facets']} facet(s))"
                for n, r in res["regions"].items()
            )
        )
        return res

    def grow(self):
        """Grow the stack (first height, growth ratio and layer count above)
        from the wall facets with ``meshioplusplus.boundary_layer`` and add
        the layers as the document ``<name>-layers``. The facets are the
        painted or assigned wall roles when there are any, else the named wall
        region; excluded and symmetry facets get no layers. The mesh library
        grows layers from the whole surface it is given, so a wall patch that
        should end at a symmetry plane is cut there by leaving the plane out,
        not by stopping the layers on it."""
        import meshioplusplus as mio

        from ..boundary_layers import _region_cell_indices, wall_surface

        session = self.window.session
        try:
            doc = session._require(None)
            roles = getattr(self, "layer_roles", None)
            if roles and roles["growth"]:
                facets = roles["growth"]
            else:
                name = self.wall.text().strip()
                if not name:
                    raise ValueError("name the wall region or assign the layer roles")
                facets = [int(c) for c in _region_cell_indices(doc.mesh, name)]
            surface = wall_surface(doc.mesh, facets)
            result, report = mio.boundary_layer(
                surface,
                self.first_height.value(),
                num_layers=int(self.count.value()),
                growth=self.fields["ratio"].value(),
                reverse=self.inward.isChecked(),
                return_report=True,
            )
        except (ValueError, KeyError, RuntimeError, AttributeError) as exc:
            self.status.setText(f"Cannot grow the layers: {exc}")
            return None
        held = 0
        text = self.symmetry_plane.text().replace(",", " ").split()
        if text:
            from ..boundary_layers import hold_on_plane

            try:
                nums = [float(t) for t in text]
                if len(nums) != 6:
                    raise ValueError("give a point and a normal, six numbers")
                result, held = hold_on_plane(result, surface.points, nums[:3], nums[3:])
            except ValueError as exc:
                self.status.setText(f"Cannot use the symmetry plane: {exc}")
                return None
        name = f"{doc.name}-layers"
        if name in session.documents:
            session.close(name)
        source = doc.name
        session.add(result, name)
        session.activate(source)  # keep designing on the surface, not the layers
        self.status.setText(
            f"Grew {report['num_cells']} cell(s) ({report['num_wedges']} wedge, "
            f"{report['num_hexahedra']} hexahedron) as {name}; worst scaled "
            f"Jacobian {report['min_scaled_jacobian']:.3g}; "
            f"{report['num_collapsed']} collapsed point(s)"
            + (f"; {held} point(s) held on the symmetry plane" if held else "")
        )
        return report

    def paint(self):
        """Turn the working selection (made with the window, lasso or brush
        pick) into a named patch and give it the chosen role, added to the
        roles already assigned. Only surface facets can take a role."""
        name = self.paint_name.text().strip()
        if not name:
            self.status.setText("Name the patch first")
            return None
        session = self.window.session
        doc = session._require(None)
        chosen = session.working_selection()
        if not chosen:
            self.status.setText("Select some facets first")
            return None
        surface, offset = set(), 0
        for block in doc.mesh.cells:
            if block.dim == 2:
                surface.update(range(offset, offset + len(block)))
            offset += len(block)
        off = [c for c in chosen if c not in surface]
        if off:
            self.status.setText(
                f"{len(off)} selected cell(s) are not surface facets (first: {off[0]})"
            )
            return None
        try:
            session.promote_selection(name)
            session.promote_selection_to_region(name)
            roles = {
                n: r["role"]
                for n, r in getattr(self, "layer_roles", {}).get("regions", {}).items()
            }
            roles[name] = self.paint_role.currentText()
            from ..boundary_layers import assign_roles

            self.layer_roles = assign_roles(session._require(None).mesh, roles)
        except (KeyError, ValueError) as exc:
            self.status.setText(f"Cannot paint: {exc}")
            return None
        self.roles.setText(", ".join(f"{n}={r}" for n, r in roles.items()))
        self.status.setText(
            f"{len(chosen)} facet(s) are now {name}: {self.paint_role.currentText()}"
        )
        return self.layer_roles

    def explain(self):
        """What happens to the layers where each wall meets another patch with
        a role, using the roles assigned above."""
        from ..boundary_layers import explain_neighbours

        roles = {
            n: r["role"]
            for n, r in getattr(self, "layer_roles", {}).get("regions", {}).items()
        }
        if not roles:
            self.status.setText("Assign the layer roles first")
            return None
        try:
            rows = explain_neighbours(self.window.session._require(None).mesh, roles)
        except ValueError as exc:
            self.status.setText(f"Cannot explain: {exc}")
            return None
        self.status.setText(
            "\n".join(r["text"] for r in rows)
            if rows
            else "No wall shares nodes with another named patch"
        )
        return rows

    def attach_y_plus(self):
        """Store the y+ of each wall node's first layer as the point field
        ``first_layer_y_plus`` (NaN off the walls) so the viewport can colour
        it; one undoable edit."""
        import copy

        import numpy as np

        from ..boundary_layers import measure_first_height

        names = [w.strip() for w in self.wall.text().split(",") if w.strip()]
        if not names:
            self.status.setText("Name the wall region(s) first")
            return None
        try:
            session = self.window.session
            doc = session._require(None)
            res = measure_first_height(doc.mesh, names)
            values = np.full(len(doc.mesh.points), np.nan)
            for row in res.values():
                for node, h in row["heights"].items():
                    values[node] = bl_design.achieved_y_plus(
                        h,
                        self.fields["velocity"].value(),
                        self.fields["length"].value(),
                        self.fields["nu"].value(),
                    )
            if np.isnan(values).all():
                raise ValueError("no layer grew on these walls")
            out = copy.deepcopy(doc.mesh)
            out.point_data["first_layer_y_plus"] = values
            session._replace(doc, out, label="wall y+")
        except Exception as exc:
            self.status.setText(f"Cannot colour by y+: {exc}")
            return None
        self.status.setText(
            "Added the point field first_layer_y_plus; colour the viewport by it"
        )
        return values

    def measure(self):
        """After generation, measure the achieved first-layer height on the
        named walls (comma-separated region names) against the first-height
        field; shows one row per wall."""
        from ..boundary_layers import layer_thickness, measure_first_height

        names = [w.strip() for w in self.wall.text().split(",") if w.strip()]
        if not names:
            self.status.setText("Name the wall region(s) first")
            return None
        try:
            mesh = self.window.session._require(None).mesh
            res = measure_first_height(mesh, names, self.first_height.value() or None)
            stacks = layer_thickness(mesh, names)
            for name, row in res.items():
                row["stack"] = stacks.get(name)
        except Exception as exc:
            self.status.setText(f"Cannot measure: {exc}")
            return None
        self.table.setRowCount(len(res))
        for i, (name, r) in enumerate(sorted(res.items())):
            mean = "none grew" if r["mean"] is None else f"{r['mean']:.5g}"
            span = (
                ""
                if r["mean"] is None
                else f" ({r['minimum']:.4g} to {r['maximum']:.4g})"
            )
            share = (
                f", {r['within_10pct']:.0%} within 10% of the target"
                if "within_10pct" in r
                else ""
            )
            if r["mean"] is not None:
                yp = [
                    bl_design.achieved_y_plus(
                        r[k],
                        self.fields["velocity"].value(),
                        self.fields["length"].value(),
                        self.fields["nu"].value(),
                    )
                    for k in ("minimum", "mean", "maximum")
                ]
                share += f", y+ {yp[0]:.3g} / {yp[1]:.3g} / {yp[2]:.3g}"
                st = r.get("stack")
                if st and st["thickness"]:
                    share += (
                        f"; {st['layers'][0]}-{st['layers'][2]} layer(s), "
                        + f"thickness {st['thickness'][0]:.4g} to "
                        + f"{st['thickness'][2]:.4g}"
                    )
                r["y_plus"] = dict(zip(("minimum", "mean", "maximum"), yp))
            for c, t in enumerate(
                (
                    name,
                    f"{r['nodes']} node(s), {r['missing']} without a layer "
                    + f"({r['survival']:.0%} survive)",
                    mean + span + share,
                )
            ):
                self.table.setItem(i, c, QTableWidgetItem(t))
        self.status.setText(f"Measured {len(res)} wall patch(es)")
        return res

    def compare(self):
        """Compare truncation, reduced growth and exclusion for the gap,
        starting from the solved first height, ratio and count fields."""
        try:
            rows = bl_design.compare_strategies(
                self.first_height.value(),
                self.fields["ratio"].value(),
                int(self.count.value()),
                self.gap.value(),
                self.fields["core_size"].value() or None,
            )
        except ValueError as exc:
            self.status.setText(f"Cannot compare: {exc}")
            return None
        self.table.setRowCount(len(rows))
        self.table.setColumnCount(max(self.table.columnCount(), 3))
        for i, r in enumerate(rows):
            jump = "" if r["jump"] is None else f", core/last {r['jump']:.3g}"
            for c, t in enumerate(
                (
                    r["strategy"],
                    f"{r['count']} layer(s), ratio {r['ratio']:.4g}",
                    f"{r['thickness']:.5g}{jump}"
                    + ("" if r["fits"] else " (collides)")
                    + (f" - {r['note']}" if r["note"] else ""),
                )
            ):
                self.table.setItem(i, c, QTableWidgetItem(t))
        ok = [r["strategy"] for r in rows if r["fits"] and r["strategy"] != "exclude"]
        self.status.setText(
            "Strategies that keep the fronts apart: "
            + (", ".join(ok) if ok else "only excluding the wall")
        )
        return rows

    def solve(self):
        """Solve first height, ratio, count or thickness from the other three
        (the thickness and ratio fields above, the count and first height
        here) and show the resulting layer table."""
        which = self.solve_for.currentText()
        given = dict(
            first=self.first_height.value(),
            ratio=self.fields["ratio"].value(),
            count=self.count.value(),
            thickness=self.fields["thickness"].value(),
        )
        key = "first" if which == "first height" else which
        given[key] = None
        try:
            res = bl_design.solve_stack(**given)
        except ValueError as exc:
            self.status.setText(f"Cannot solve: {exc}")
            return None
        if key == "first":
            self.first_height.setValue(res["first"])
        elif key == "ratio":
            self.fields["ratio"].setValue(res["ratio"])
        elif key == "count":
            self.count.setValue(res["count"])
        else:
            self.fields["thickness"].setValue(res["thickness"])
        heights, total = bl_design.layers(res["first"], res["ratio"], int(res["count"]))
        self.table.setRowCount(len(heights))
        for i in range(len(heights)):
            for c, t in enumerate((str(i + 1), f"{heights[i]:.5g}", f"{total[i]:.5g}")):
                self.table.setItem(i, c, QTableWidgetItem(t))
        self.status.setText(
            f"Solved {which}: {res[key]:.6g}; {int(res['count'])} layer(s) of "
            f"growth {res['ratio']:.6g} from {res['first']:.5g} reach "
            f"{res['achieved']:.6g}"
        )
        return res

    def design(self):
        try:
            res = bl_design.plan(**{k: b.value() for k, b in self.fields.items()})
        except ValueError as exc:
            self.status.setText(f"Cannot design: {exc}")
            return None
        n = res["count"]
        self.table.setRowCount(n)
        for i in range(n):
            for c, t in enumerate(
                (str(i + 1), f"{res['heights'][i]:.5g}", f"{res['total'][i]:.5g}")
            ):
                self.table.setItem(i, c, QTableWidgetItem(t))
        jump = res["transition"]
        advice = (
            "smooth transition"
            if 0.5 <= jump <= 2.0
            else "abrupt transition to the core mesh: adjust the ratio or thickness"
        )
        self.status.setText(
            f"First layer {res['first']:.5g}; {n} layer(s) reach {res['total'][-1]:.5g}; "
            f"last layer {res['last']:.5g}; core/last {jump:.3g} ({advice})"
        )
        a = bl_design.assumptions(
            self.fields["y_plus"].value(),
            self.fields["velocity"].value(),
            self.fields["length"].value(),
            self.fields["nu"].value(),
        )
        self.assumptions = a
        self.status.setText(
            self.status.text()
            + f". Assumes {a['model']}: Re {a['reynolds']:.3g}, "
            + f"Cf {a['skin_friction']:.3g}, friction velocity "
            + f"{a['friction_velocity']:.3g} m/s"
        )
        return res
