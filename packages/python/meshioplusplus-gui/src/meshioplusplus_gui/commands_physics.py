"""Session commands of the physics helpers (roadmap 20.24 to 20.29)."""

from __future__ import annotations

from . import fastener_design as fd
from . import flow_thermal as ft
from . import layup_design as ld
from . import load_schedule as ls
from . import material_tables as mt
from . import problem_schema as ps


class PhysicsCommands:
    # 20.24
    def problem_form(self, values, schema=None) -> dict:
        return ps.form(schema or ps.HEAT, values)

    def problem_support(self, values, solver: str, schema=None) -> dict:
        return ps.support(schema or ps.HEAT, values, solver)

    def problem_deck_diff(self, values, previous: str = "", schema=None) -> str:
        return ps.deck_diff(schema or ps.HEAT, values, previous)

    def problem_migration(self, case, schema=None) -> dict:
        return ps.migration_preview(schema or ps.HEAT, case)

    # 20.25
    def material_table(self, text: str, query=None, **meta) -> dict:
        table = mt.Table.from_csv(text, **meta)
        out = dict(record=table.record(), problems=table.problems())
        if query is not None:
            out["value"] = float(table.at(query))
        return out

    def orthotropic_check(self, **constants) -> dict:
        out = mt.orthotropic_stiffness(**constants)
        return dict(valid=out["valid"], errors=out["errors"])

    def cylinder_frames(self, axis=(0, 0, 1), origin=(0, 0, 0), document=None) -> dict:
        """Frames at the cell centroids, drawn later by the fibre overlay."""
        mesh = self._require(document).mesh
        import numpy as np

        points = np.asarray(mesh.points, float)
        centres = np.vstack([points[b.data].mean(axis=1) for b in mesh.cells])
        out = mt.wrap_frames(centres, axis, origin)
        return dict(
            centres=centres,
            tangent=out["frames"]["tangent"],
            degenerate=out["degenerate"],
            jumps=out["jumps"],
        )

    def material_revisions(self, library, copies) -> list:
        return mt.compare_library(library, copies)

    def material_update(self, library, copies, names, runs=()) -> dict:
        return mt.apply_revision(library, copies, names, runs)

    # 20.26
    def beam_section_preview(self, kind: str, roll_deg: float = 0.0, **dims) -> dict:
        return ld.beam_preview(kind, roll_deg, **dims)

    def ply_stack(self, plies, material, **options) -> dict:
        return ld.build_stack(plies, material, **options)

    def shell_reversal(self, seed: int, thickness: float, document=None) -> dict:
        mesh = self._require(document).mesh
        cells = [row for b in mesh.cells if b.dim == 2 for row in b.data]
        return ld.reverse_shell(mesh.points, cells, seed, thickness)

    def ply_export_check(self, report, solver: str) -> dict:
        return ld.export_check(report, solver)

    # 20.27
    def load_scrub(self, functions, boundaries) -> list:
        return ls.scrub({k: ls.Knots(v) for k, v in functions.items()}, boundaries)

    def load_combinations(self, cases, combinations, exclusive=(), kinds=None) -> dict:
        return ls.combine(cases, combinations, exclusive=exclusive, case_kinds=kinds)

    def load_audit(self, functions, deck, times) -> list:
        return ls.audit_against_deck(
            {k: ls.Knots(v) for k, v in functions.items()}, deck, times
        )

    # 20.28
    def bolt_pattern(self, holes, **options) -> dict:
        return fd.bolt_pattern(holes, **options)

    def fastener_deck(self, fasteners, restraints=None) -> dict:
        lines = [line for f in fasteners for line in fd.deck_lines(f)]
        return dict(deck="\n".join(lines), **fd.dependency_graph(fasteners, restraints))

    def fastener_channels(self, fasteners, history) -> dict:
        return fd.channels(fasteners, history)

    # 20.29
    def inlet_mapping(
        self, coords, table_x, table_v, shift: float = 0.0, area_weights=None
    ) -> dict:
        out = ft.map_inlet(
            coords, table_x, table_v, shift=shift, area_weights=area_weights
        )
        out["values"] = out["values"].tolist()
        return out

    def temperature_handoff(
        self,
        source: str,
        field: str,
        time: float,
        reference: float,
        radius: float,
        document=None,
    ) -> dict:
        """Map a stage temperature from one document onto another's nodes, as a
        new point field (one undoable edit)."""
        src = self._require(source)
        doc = self._require(document)
        out = ft.handoff(
            src.mesh.points,
            src.mesh.point_data[field],
            doc.mesh.points,
            time=time,
            reference=reference,
            radius=radius,
        )
        mesh = doc.mesh.copy()
        mesh.point_data[f"{field}_mapped"] = out["values"]
        self._replace(doc, mesh, label="temperature handoff")
        return dict(uncovered=out["uncovered"], time=out["time"])

    def mass_balance(self, contributions, rel_tol: float = 1e-3) -> dict:
        return ft.balance(contributions, rel_tol=rel_tol)

    def set_patch_values(self, name: str, nodes, values, document=None) -> None:
        """A point field holding values on a patch, NaN elsewhere."""
        import numpy as np

        doc = self._require(document)
        mesh = doc.mesh.copy()
        field = np.full(len(mesh.points), np.nan)
        field[list(nodes)] = values
        mesh.point_data[name] = field
        self._replace(doc, mesh, label=f"set {name}")
