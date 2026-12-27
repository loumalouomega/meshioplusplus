"""Session commands of the solver and analysis helpers (roadmap 20.30-20.36)."""

from __future__ import annotations

import numpy as np

from . import deck_audit as da
from . import derived as dv
from . import design_study as ds
from . import job_run as jr
from . import sample_inspect as si


class SolverCommands:
    # 20.30
    def deck_tree(self, path) -> dict:
        out = da.include_tree(path)
        return dict(tree=out["tree"], records=da.classify(out["records"]))

    def deck_compare(self, one, two, ignore_renumbering: bool = True) -> list:
        return da.compare(
            da.include_tree(one)["records"],
            da.include_tree(two)["records"],
            ignore_renumbering=ignore_renumbering,
        )

    def deck_line(self, path, file: str, line: int) -> dict:
        """Entities of a deck line, selected on the active model."""
        return da.link_line(da.include_tree(path)["records"], file, line)

    # 20.31
    def job_simulation(self, stages: str, fail=()) -> dict:
        """Simulate the stage graph; ``fail`` names stages that fail once."""
        left = set(fail)

        def runner(name):
            if name in left:
                left.discard(name)
                return False
            return True

        run = jr.Orchestrator(stages, runner)
        self.__dict__["_orchestrator"] = run
        return dict(status=run.run(), held=run.held())

    def job_retry(self, name: str) -> dict:
        run = self.__dict__["_orchestrator"]
        return dict(status=run.retry(name), launches=dict(run.launches))

    # 20.32
    def study_design(
        self, parameters, kind: str = "latin", n: int = 20, seed: int = 0
    ) -> dict:
        ranges = {
            k: (tuple(v) if len(v) == 2 and not isinstance(v[0], str) else list(v))
            for k, v in parameters.items()
        }
        out = ds.design(ranges, kind, n, seed)
        out["coverage"] = ds.coverage(out["rows"], ranges)
        return out

    def study_analysis(self, rows, responses, records, objectives, limits=None) -> dict:
        table = ds.outcomes(rows, responses, records)
        return dict(
            table=table,
            pareto=ds.pareto(table, objectives, limits),
        )

    def study_sensitivity(self, table, response: str, names, seed: int = 0) -> dict:
        return ds.analyse(table, response, names, seed=seed)

    def job_save(self, path: str, external=None) -> dict:
        """Persist the queue for recovery after a restart."""
        return self.__dict__["_orchestrator"].save(path, external)

    def job_restore(self, stages: str, path: str, confirmed=None) -> dict:
        """Reload a queue; a running stage resumes only when its external id
        is listed in ``confirmed``."""
        run = jr.Orchestrator(stages)
        lost = run.restore(path, confirm=lambda n, i: i in (confirmed or ()))
        self.__dict__["_orchestrator"] = run
        return dict(status=dict(run.status), lost=lost)

    def job_resources(self, estimated, actual) -> dict:
        from .job_graph import compare_resource_use

        return compare_resource_use(estimated, actual)

    # 20.33
    def derived_recipes(self, sources, expressions, rule=None) -> dict:
        recipes = dv.Recipes(sources)
        for name, expr in expressions.items():
            recipes.define(name, expr, rule)
        recipes.evaluate()
        self.__dict__["_recipes"] = recipes
        return {k: v.tolist() for k, v in recipes.values.items()}

    def derived_change(self, source: str, values) -> dict:
        recipes = self.__dict__["_recipes"]
        stale = recipes.set_source(source, values)
        return dict(stale=stale)

    def derived_rate(self, times, values, gap=None, restarts=()) -> dict:
        d, missing, stencils = dv.rate(times, values, gap=gap, restarts=restarts)
        return dict(derivative=d.tolist(), missing=missing, stencils=stencils)

    # 20.34
    def stress_methods(
        self, field: str, material: str | None = None, document=None
    ) -> dict:
        """Raw, element, extrapolated and per-material nodal values of an
        integration-point cell field."""
        mesh = self._require(document).mesh
        block = next(i for i, b in enumerate(mesh.cells) if b.dim == 2)
        groups = (
            None if material is None else np.asarray(mesh.cell_data[material][block])
        )
        return si.compare_methods(
            mesh.cells[block].data,
            mesh.cell_data[field][block],
            len(mesh.points),
            groups,
        )

    def recovery_difference(
        self, field: str, material: str | None = None, document=None
    ) -> dict:
        """Map where the superconvergent patch recovery of an integration-point
        cell field departs from the nodal average.

        Stores ``<field>:patch`` (the recovered field), ``<field>:average`` and
        ``<field>:difference`` (their largest gap over the materials meeting at
        a node) as point data, and ``<field>:unsupported`` as cell data, 1 on
        the cells whose element family has no patch recovery, in one undoable
        edit."""
        import copy

        doc = self._require(document)
        mesh = doc.mesh
        if field not in mesh.cell_data:
            raise KeyError(f"no cell field {field!r}")
        n = len(mesh.points)
        blocks, groups, unsupported, families = [], [], [], set()
        for i, block in enumerate(mesh.cells):
            samples = np.asarray(mesh.cell_data[field][i])
            good = si.patch_supported(block.type, samples)
            unsupported.append(np.full(len(block.data), 0 if good else 1, np.int64))
            if not good:
                families.add(block.type)
                continue
            blocks.append((block.type, block.data, samples))
            names = None if material is None else mesh.cell_data[material][i]
            groups += (
                [0] * len(block.data) if names is None else np.ravel(names).tolist()
            )
        if not blocks:
            raise ValueError(
                "patch recovery needs triangles with 3 samples or quads with 4; "
                f"found {', '.join(sorted(families))}"
            )
        points = np.zeros((n, 3))
        points[:, : mesh.points.shape[1]] = mesh.points
        patch = si.patch_recovery(points, blocks, groups)
        average = {g: np.zeros(n) for g in patch}
        count = {g: np.zeros(n) for g in patch}
        start = 0
        for _, conn, samples in blocks:
            mine = groups[start : start + len(conn)]
            start += len(conn)
            nodal = si.compare_methods(conn, samples, n, mine)
            for item_node, items in nodal["contributions"].items():
                for c in items:
                    average[c["material"]][item_node] += c["value"]
                    count[c["material"]][item_node] += 1
        with np.errstate(invalid="ignore", divide="ignore"):
            average = {g: v / count[g] for g, v in average.items()}
        used = np.sum([np.isfinite(v) for v in patch.values()], axis=0)
        total = {
            key: np.where(
                used > 0,
                np.sum([np.nan_to_num(v) for v in part.values()], axis=0)
                / np.maximum(used, 1),
                np.nan,
            )
            for key, part in (("patch", patch), ("average", average))
        }
        gap = np.where(
            used > 0,
            np.max(
                [np.nan_to_num(np.abs(patch[g] - average[g])) for g in patch], axis=0
            ),
            np.nan,
        )
        out = copy.deepcopy(mesh)
        out.point_data[f"{field}:patch"] = total["patch"]
        out.point_data[f"{field}:average"] = total["average"]
        out.point_data[f"{field}:difference"] = gap
        out.cell_data[f"{field}:unsupported"] = unsupported
        self._replace(doc, out, label="map recovery difference")
        return dict(
            nodes=int((used > 0).sum()),
            max_difference=float(np.nanmax(gap)),
            node_of_max=int(np.nanargmax(gap)),
            unsupported_cells=int(sum(int(u.sum()) for u in unsupported)),
            unsupported_types=sorted(families),
        )

    def stress_node(self, field: str, node: int, material=None, document=None) -> dict:
        return si.inspect_node(self.stress_methods(field, material, document), node)

    def integration_points(self, document=None) -> list:
        mesh = self._require(document).mesh
        block = next(b for b in mesh.cells if b.dim == 2)
        return si.quadrature_points(mesh.points, block.data, block.type)

    # 20.36
    def flow_criterion_view(
        self, field: str, method: str = "green-gauss", document=None
    ) -> dict:
        """Vorticity and vortex criteria with their association, method and
        the boundary support that is missing, ready to view side by side."""
        doc = self._require(document)
        out = self.add_vortex_fields(field, method=method, document=doc.name)
        mesh = self._require(doc.name).mesh
        boundary = 0
        if any(b.dim == 3 for b in mesh.cells):
            import meshioplusplus as mio

            boundary = len(mio.extract_surface(mesh).points)
        out["boundary_nodes_with_one_sided_support"] = boundary
        out["views"] = [f"{a}" for a in out["arrays"]]
        return out

    # 20.31
    def stage_edges(self, stages: str) -> list:
        """Each dependency with the output the upstream stage declares."""
        from .job_graph import order, parse_jobs

        return [
            dict(source=need, target=job["name"], carries=f"{need} output")
            for job in order(parse_jobs(stages))
            for need in job["needs"]
        ]

    # 20.33
    def derived_from_fields(self, name: str, expression: str, document=None) -> dict:
        """A point field from an expression over the model's point fields,
        with the recipe kept for provenance."""
        from . import field_expr

        doc = self._require(document)
        sources = {
            k: np.asarray(v, float)
            for k, v in doc.mesh.point_data.items()
            if np.asarray(v).ndim == 1
        }
        values = np.asarray(field_expr.evaluate(expression, sources), float)
        mesh = doc.mesh.copy()
        mesh.point_data[name] = values
        self._replace(doc, mesh, label=f"derived field {name}")
        recipes = self.__dict__.setdefault("_provenance", {})
        recipes[name] = dict(
            expression=expression,
            revision=len(recipes) + 1,
            reads=sorted(field_expr.reads(expression)),
        )
        return dict(name=name, **recipes[name])

    def provenance(self, name: str) -> dict:
        return dict(self.__dict__.get("_provenance", {}).get(name, {}))

    def freeze_derived(self, name: str, document=None) -> dict:
        """Copy a derived field into an independent array beside its recipe."""
        doc = self._require(document)
        record = self.provenance(name)
        if not record:
            raise KeyError(f"{name!r} is not a derived field")
        mesh = doc.mesh.copy()
        frozen = f"{name}_r{record['revision']}"
        mesh.point_data[frozen] = np.array(mesh.point_data[name], copy=True)
        self._replace(doc, mesh, label=f"freeze {name}")
        return dict(name=frozen, **record)
