"""Session commands of boundary-layer inspection (roadmap 20.21)."""

from __future__ import annotations

import numpy as np

from . import layer_inspect as li


class LayerInspectCommands:
    def probe_layers(self, origin, direction, length=None, document=None) -> dict:
        """Surviving layer count and heights along a ray through the mesh."""
        return li.layer_probe(self._require(document).mesh, origin, direction, length)

    def layer_ribbons(
        self, origin, normal, heights, inward: bool = True, document=None
    ) -> dict:
        """Stack fronts on a section, with the first folding layer."""
        return li.ribbon_preview(
            self._require(document).mesh, origin, normal, heights, inward
        )

    def layer_thickness_from_wall(self, wall: str, document=None) -> dict:
        """Reach of every layer cell from a wall document, any cell type."""
        doc = self._require(document)
        parts = li.cell_layer_thickness(doc.mesh, self._require(wall).mesh)
        values = np.concatenate(parts)
        return dict(
            minimum=float(values.min()),
            mean=float(values.mean()),
            maximum=float(values.max()),
        )

    def wall_yplus(self, field: str, target: float, document=None) -> dict:
        report = li.yplus_overlay(self._require(document).mesh, field, target)
        del report["ratio"]
        return report

    def layer_provider_options(
        self,
        provider: str,
        first_height: float,
        growth: float,
        layers: int,
        roles=None,
        reverse: bool = False,
    ) -> dict:
        return li.layer_options(
            provider,
            first_height=first_height,
            growth=growth,
            layers=layers,
            roles=roles,
            reverse=reverse,
        )

    def netgen_layers(
        self,
        first_height,
        layers,
        roles=None,
        document=None,
        as_new="netgen layers",
        **options,
    ):
        """Mesh a CAD document with Netgen, layers on its wall faces."""
        from . import netgen_layers as nl

        doc, part = self._cad_part(document)
        mesh = nl.grow(
            part.shape,
            roles,
            first_height=first_height,
            layers=layers,
            **options,
        )
        return self._take(doc, mesh, as_new)
