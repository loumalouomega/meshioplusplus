"""Session commands of the layered result scenes (roadmap 20.6).

Each layer reads one document's mesh, which is shared and never modified; only
the derived geometry of visible layers is kept, and hidden derived data is
evicted first when a memory budget is set.
"""

from __future__ import annotations

from typing import Optional

from .layers import (
    LayerStack,
    ResultLayer,
    available_fields,
    layer_bytes,
    layer_geometry,
)

#: Default budget of the derived layer data kept in memory.
LAYER_BUDGET = 512 * 1024 * 1024


class LayerCommands:
    """Independent contour, threshold, slice and glyph layers."""

    @property
    def layer_stack(self) -> LayerStack:
        stack = self.__dict__.get("_layer_stack")
        if stack is None:
            stack = self.__dict__["_layer_stack"] = LayerStack()
        return stack

    def _set_layer_stack(self, data) -> None:
        self.__dict__["_layer_stack"] = LayerStack.from_dict(data or {})

    def _revision(self, name: str) -> Optional[str]:
        doc = self.documents.get(name)
        if doc is None or doc.history is None:
            return None
        return doc.history.current_id

    def _layers_changed(self, name=None) -> None:
        self.scenes_modified = True
        self._emit("layers", name)

    def add_result_layer(
        self,
        name: str,
        kind: str,
        source_field: str,
        color_field: Optional[str] = None,
        *,
        document: Optional[str] = None,
        params: Optional[dict] = None,
        cmap: str = "rainbow",
        opacity: float = 1.0,
        color_range=None,
        clip_scope: str = "global",
    ) -> ResultLayer:
        """Add a layer and compute it once, so a bad setting fails here."""
        doc = self._require(document)
        layer = ResultLayer(
            name=name,
            document=doc.name,
            kind=kind,
            source_field=source_field,
            color_field=color_field,
            color_range=tuple(color_range) if color_range else None,
            cmap=cmap,
            opacity=opacity,
            clip_scope=clip_scope,
            params=dict(params or {}),
            source_revision=self._revision(doc.name),
        )
        fields = available_fields(doc.mesh)
        for spec in (layer.source_field, layer.color_field):
            if spec not in fields:
                raise KeyError(f"{doc.name!r} has no field {spec!r}")
        geometry = layer_geometry(doc.mesh, layer)
        self.layer_stack.add(layer)
        self.layer_stack.cache_derived(layer.name, geometry, layer_bytes(geometry))
        self._layers_changed(name)
        return layer

    def set_result_layer(self, name: str, **changes) -> None:
        """Change one layer's settings; a locked layer refuses."""
        stack = self.layer_stack
        layer = stack._find(name)
        if layer.locked and set(changes) - {"visible"}:
            raise ValueError(f"layer {name!r} is locked")
        allowed = {
            "color_field",
            "source_field",
            "color_range",
            "cmap",
            "opacity",
            "clip_scope",
            "params",
            "visible",
        }
        unknown = set(changes) - allowed
        if unknown:
            raise ValueError(f"unknown layer settings: {sorted(unknown)}")
        data = layer.to_dict()
        data.update(changes)
        updated = ResultLayer.from_dict(data)  # validates
        if updated.document in self.documents:
            mesh = self.documents[updated.document].mesh
            fields = available_fields(mesh)
            for spec in (updated.source_field, updated.color_field):
                if spec not in fields:
                    raise KeyError(f"no field {spec!r}")
            geometry = layer_geometry(mesh, updated)
            updated.missing_source = None
            updated.source_revision = self._revision(updated.document)
        layer.__dict__.update(updated.__dict__)
        if updated.document in self.documents:
            stack.cache_derived(name, geometry, layer_bytes(geometry))
        self._layers_changed(name)

    def remove_result_layer(self, name: str) -> None:
        self.layer_stack.remove(name)
        self._layers_changed(name)

    def duplicate_result_layer(self, name: str, new_name: Optional[str] = None) -> str:
        layer = self.layer_stack.duplicate(name, new_name)
        self._layers_changed(layer.name)
        return layer.name

    def reorder_result_layers(self, names) -> None:
        self.layer_stack.reorder(list(names))
        self._layers_changed()

    def lock_result_layer(self, name: str, locked: bool = True) -> None:
        self.layer_stack.lock(name, locked)
        self._layers_changed(name)

    def solo_result_layer(self, name: Optional[str] = None) -> None:
        """Show only one layer; ``None`` restores the visibility before."""
        if name is None:
            self.layer_stack.unsolo()
        else:
            self.layer_stack.solo(name)
        self._layers_changed(name)

    def layer_meshes(self, budget: int = LAYER_BUDGET) -> list:
        """``[(layer, mesh)]`` of the visible layers, in draw order.

        A layer whose document or field is gone is skipped and named in its
        ``missing_source``.  Derived data of hidden layers is dropped first when
        the cache exceeds ``budget``.
        """
        stack = self.layer_stack
        stack.validate_sources(
            {
                name: available_fields(doc.mesh)
                for name, doc in self.documents.items()
            }
        )
        out = []
        for layer in stack.layers:
            if layer.document not in self.documents:
                layer.missing_source = layer.document
                continue
            if not layer.visible or layer.missing_source:
                continue
            cached = stack._derived_cache.get(layer.name)
            revision = self._revision(layer.document)
            if cached is None or layer.source_revision != revision:
                mesh = self.documents[layer.document].mesh
                geometry = layer_geometry(mesh, layer)
                layer.source_revision = revision
                stack.cache_derived(layer.name, geometry, layer_bytes(geometry))
                cached = stack._derived_cache[layer.name]
            out.append((layer, cached[0]))
        if stack.memory_report()["total_bytes"] > budget:
            stack.evict_hidden()
        return out

    def missing_layer_sources(self) -> list[str]:
        """One line per layer that cannot be drawn, naming what is missing."""
        self.layer_meshes()
        lines = []
        for layer in self.layer_stack.layers:
            if layer.missing_source:
                what = (
                    f"document {layer.document!r}"
                    if layer.document not in self.documents
                    else f"field {layer.missing_source!r} of {layer.document!r}"
                )
                lines.append(f"{layer.name}: missing {what}")
        return lines
