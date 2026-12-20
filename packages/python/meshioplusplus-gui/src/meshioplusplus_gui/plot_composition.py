"""Linked plot panels, shared cursors and layout grids (no Qt)."""

from __future__ import annotations

import numpy as np

CHARTS = ("line", "step", "scatter", "phase", "histogram", "cumulative", "heatmap")
TIME_CHARTS = ("line", "step", "scatter", "heatmap")
SCALES = ("linear", "log", "symlog")
STYLES = {
    "ocean": ("#1263a3", "#ca551a", "#188361", "#9042ae"),
    "ink": ("#1b2434", "#596e82", "#837256", "#634657"),
}


def _role(curve):
    """Stable identifiers, independent of document name and history order."""
    return {
        k: curve[k]
        for k in ("field", "component", "entity", "id", "statistic", "unit")
        if k in curve
    }


def _histories(histories):
    sources = {}
    for c in histories:
        if len(c["times"]) < 2:
            continue
        label = c["label"]
        if label in sources:
            raise ValueError(f"Ambiguous history label {label!r}")
        sources[label] = c
    return sources


class Panel:
    def __init__(self, name, xlabel, ylabel, unit=""):
        self.name, self.xlabel, self.ylabel, self.unit = name, xlabel, ylabel, unit
        self.curves = {}
        self.chart = "line"
        self.linked = True
        self.scale = "linear"
        self.band = None
        self.bins = 20
        self.x_source = None
        self.caption = name

    def settings(self):
        return dict(
            name=self.name,
            xlabel=self.xlabel,
            ylabel=self.ylabel,
            unit=self.unit,
            caption=self.caption,
            chart=self.chart,
            linked=self.linked,
            scale=self.scale,
            band=self.band,
            bins=self.bins,
            x_source=self.x_source,
            curves=list(self.curves),
        )

    def configure(self, spec):
        if not isinstance(spec["linked"], bool) or not isinstance(spec["caption"], str):
            raise ValueError("Invalid caption or axis link")
        if spec["x_source"] is not None and not isinstance(spec["x_source"], str):
            raise ValueError("Invalid phase source")
        if spec["chart"] not in CHARTS or spec["scale"] not in SCALES:
            raise ValueError("Unknown chart type or axis scale")
        if not isinstance(spec["bins"], int) or not 1 <= spec["bins"] <= 1000:
            raise ValueError("Choose 1 to 1000 histogram bins")
        band = spec["band"]
        if band is not None and (
            len(band) != 2 or not np.isfinite(band).all() or band[0] >= band[1]
        ):
            raise ValueError("A band needs a finite lower and upper limit")
        if spec["scale"] == "log" and spec["chart"] in (
            "line",
            "step",
            "scatter",
            "phase",
        ):
            if not any(
                np.any(np.isfinite(y) & (y > 0)) for _, y in self.curves.values()
            ):
                raise ValueError("Log scale requires positive values")
        for key in ("chart", "scale", "bins", "band", "linked", "x_source", "caption"):
            setattr(self, key, spec[key])

    def add(self, label, x, y):
        x, y = np.asarray(x, float), np.asarray(y, float)
        if (
            x.ndim != 1
            or y.shape != x.shape
            or not len(x)
            or not np.isfinite(x).all()
            or np.any(np.diff(x) <= 0)
        ):
            raise ValueError(f"{label} needs increasing times and one value per sample")
        self.curves[label] = (x, y)

    def value_at(self, x):
        return {
            k: float(np.interp(x, cx, cy, left=np.nan, right=np.nan))
            for k, (cx, cy) in self.curves.items()
        }


class Composition:
    """Panels that share one cursor and optionally one x range."""

    def __init__(self, panels):
        self.panels = list(panels)
        self.cursor = None
        self.linked = True

        self.sources = {}

    @classmethod
    def from_histories(cls, histories):
        sources = _histories(histories)
        panels = {}
        for label, c in sources.items():
            field = str(c.get("field") or label)
            unit = c.get("unit", "")
            key = field if not unit else f"{field} ({unit})"
            panel = panels.setdefault(key, Panel(key, "Time", field, unit))
            panel.add(label, c["times"], c["values"])
        if not panels:
            raise ValueError("Record a time history with two or more steps first")
        obj = cls(panels.values())
        obj.sources = sources
        return obj

    def move(self, label, destination):
        source = next(p for p in self.panels if label in p.curves)
        target = next((p for p in self.panels if p.name == destination), None)
        if target is source:
            return
        if target is None:
            if not destination.strip():
                raise ValueError("Name the new panel")
            target = Panel(destination, source.xlabel, source.ylabel, source.unit)
            self.panels.append(target)
        if (target.ylabel, target.unit) != (source.ylabel, source.unit):
            raise ValueError(
                "Move curves only between panels of the same quantity and unit"
            )
        target.curves[label] = source.curves.pop(label)
        if not source.curves:
            self.panels.remove(source)

    def recipe(self, columns=2, style="ocean", width=8, height=6):
        return dict(
            version=1,
            columns=columns,
            style=style,
            width=width,
            height=height,
            roles={name: _role(c) for name, c in self.sources.items()},
            panels=[p.settings() for p in self.panels],
        )

    @classmethod
    def relink(cls, recipe, histories):
        if recipe["version"] != 1 or recipe["style"] not in STYLES:
            raise ValueError("Unknown recipe version or style")
        if (
            type(recipe["columns"]) is not int
            or not 1 <= recipe["columns"] <= 6
            or not all(1 <= recipe[k] <= 40 for k in ("width", "height"))
        ):
            raise ValueError("Invalid grid or export size")
        if not isinstance(recipe["roles"], dict) or not isinstance(
            recipe["panels"], list
        ):
            raise ValueError("Invalid panel or source list")
        available = _histories(histories)
        obj = cls([])
        resolved = set()
        for label, role in recipe["roles"].items():
            if not isinstance(role, dict):
                raise ValueError(f"Invalid source role for {label!r}")
            c = available.get(label)
            if c is None and "id" in role:
                candidates = [
                    h
                    for h in available.values()
                    if all(
                        h.get(k) == role.get(k)
                        for k in ("entity", "id", "field", "component")
                    )
                ]
                matches = [h for h in candidates if _role(h) == role]
                if candidates and not matches:
                    raise ValueError(
                        f"Incompatible source metadata or unit for {label!r}"
                    )
                if len(matches) == 1:
                    c = matches[0]
            if c is None or c["label"] in resolved:
                raise ValueError(f"Missing or ambiguous source {label!r}")
            if _role(c) != role:
                raise ValueError(
                    f"Incompatible field, component, entity or unit for {label!r}"
                )
            resolved.add(c["label"])
            obj.sources[label] = c
        used, names = set(), set()
        for spec in recipe["panels"]:
            if not all(
                isinstance(spec[k], str) for k in ("name", "xlabel", "ylabel", "unit")
            ) or not isinstance(spec["curves"], list):
                raise ValueError("Invalid panel labels or curves")
            panel = Panel(spec["name"], spec["xlabel"], spec["ylabel"], spec["unit"])
            if panel.name in names or not spec["curves"]:
                raise ValueError(
                    "Each panel needs a unique name and at least one curve"
                )
            names.add(panel.name)
            if spec["chart"] == "phase" and spec["x_source"] not in obj.sources:
                raise ValueError("Missing phase plot source")
            for label in spec["curves"]:
                if label in used:
                    raise ValueError(f"Repeated curve {label!r}")
                c = obj.sources[label]
                if (str(c.get("field") or label), c.get("unit", "")) != (
                    panel.ylabel,
                    panel.unit,
                ):
                    raise ValueError(f"Incompatible axis quantity for {label!r}")
                panel.add(label, c["times"], c["values"])
                used.add(label)
            panel.configure(spec)
            obj.panels.append(panel)
        if not used or used != set(obj.sources):
            raise ValueError("Every source must belong to a panel")
        return obj

    def interval(self, origin, lo, hi):
        """Finite samples inside a time brush, including both endpoints."""
        from .results_display import sample_summary

        rows = []
        for panel in self.panels:
            if panel.chart not in TIME_CHARTS or not (
                panel is origin or (origin.linked and panel.linked)
            ):
                continue
            for label, (t, y) in panel.curves.items():
                indices = np.flatnonzero((t >= lo) & (t <= hi) & np.isfinite(y))
                if len(indices):
                    stats = sample_summary(y[indices], indices)
                    rows.append(
                        dict(
                            panel=panel.name,
                            label=label,
                            indices=indices.tolist(),
                            count=len(indices),
                            **stats,
                        )
                    )
        return rows

    def draw(self, figure, columns, style="ocean"):
        """Draw the same grid on an interactive or an export figure."""
        figure.clear()
        rows, cells = grid_layout(len(self.panels), columns)
        grid = figure.add_gridspec(rows, columns)
        axes, shared = {}, None
        for panel, (r, c, _, span) in zip(self.panels, cells):
            link = panel.linked and panel.chart in TIME_CHARTS
            axis = figure.add_subplot(
                grid[r, c : c + span], sharex=shared if link else None
            )
            if link and shared is None:
                shared = axis
            axes[axis] = panel
            self._draw_panel(axis, panel, STYLES[style])
        return axes

    def _draw_panel(self, ax, panel, colours):
        from cycler import cycler

        ax.set_prop_cycle(cycler(color=colours))
        chart = panel.chart
        xlabel = panel.xlabel
        ylabel = panel.ylabel + (f" ({panel.unit})" if panel.unit else "")
        if chart == "heatmap":
            t = next(iter(panel.curves.values()))[0]
            values = [
                np.interp(t, x, y, left=np.nan, right=np.nan)
                for x, y in panel.curves.values()
            ]
            half = np.diff(t) / 2
            edges = np.r_[t[0] - half[0], t[:-1] + half, t[-1] + half[-1]]
            image = ax.pcolormesh(
                edges, np.arange(len(values) + 1) - 0.5, values, shading="flat"
            )
            ax.set_yticks(range(len(values)), list(panel.curves))
            ax.figure.colorbar(image, ax=ax, label=ylabel)
            ylabel = ""
        else:
            for label, (t, y) in panel.curves.items():
                if chart == "phase":
                    other = self.sources[panel.x_source]
                    x = np.interp(
                        t, other["times"], other["values"], left=np.nan, right=np.nan
                    )
                    ax.plot(x, y, label=label)
                    xlabel = panel.x_source
                elif chart == "step":
                    ax.step(t, y, where="post", label=label)
                elif chart == "scatter":
                    ax.scatter(t, y, s=12, label=label)
                elif chart in ("histogram", "cumulative"):
                    finite = np.sort(y[np.isfinite(y)])
                    if chart == "histogram":
                        ax.hist(finite, bins=panel.bins, alpha=0.6, label=label)
                    elif len(finite):
                        ax.step(
                            finite,
                            np.arange(1, len(finite) + 1) / len(finite),
                            where="post",
                            label=label,
                        )
                else:
                    ax.plot(t, y, label=label)
            if chart in ("histogram", "cumulative"):
                xlabel, ylabel = ylabel, (
                    "Count" if chart == "histogram" else "Cumulative probability"
                )
            if panel.band:
                ax.axhspan(*panel.band, color="#eabe53", alpha=0.2)
            ax.set_yscale(panel.scale)
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=8)
        ax.set(title=panel.caption, xlabel=xlabel, ylabel=ylabel)

    def set_cursor(self, x):
        self.cursor = float(x)
        return {p.name: p.value_at(x) for p in self.panels}

    def shared_range(self):
        xs = [c[0] for p in self.panels for c in p.curves.values()]
        return (min(x.min() for x in xs), max(x.max() for x in xs))

    def mismatched_units(self):
        """Panels plotted on one y axis whose units differ."""
        units = {p.unit for p in self.panels if p.unit}
        return sorted(units) if len(units) > 1 else []


def grid_layout(count, columns=2):
    """(row, column, row_span, col_span) for ``count`` panels, the last one
    spanning when the grid is ragged."""
    rows = -(-count // columns)
    cells = [(i // columns, i % columns, 1, 1) for i in range(count)]
    rem = count % columns
    if rem:
        r, c, _, _ = cells[-1]
        cells[-1] = (r, c, 1, columns - c)
    return rows, cells
