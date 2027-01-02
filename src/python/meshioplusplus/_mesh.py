from __future__ import annotations

import copy
from typing import Any, Mapping, Sequence, Union

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._common import num_nodes_per_cell, warn
from ._ragged import csr_of
from ._regions import CellSetsView, PointSetsView

topological_dimension: dict[str, int] = {
    "line": 1,
    "polygon": 2,
    "polygon2": 2,
    "triangle": 2,
    "quad": 2,
    "tetra": 3,
    "hexahedron": 3,
    "wedge": 3,
    "pyramid": 3,
    "line3": 1,
    "triangle6": 2,
    "triangle7": 2,
    "quad9": 2,
    "tetra10": 3,
    "hexahedron27": 3,
    "wedge15": 3,
    "wedge18": 3,
    "pyramid13": 3,
    "pyramid14": 3,
    "quad6": 2,
    "wedge12": 3,
    "penta_prism": 3,
    "hexa_prism": 3,
    "hexahedron24": 3,
    "hexahedron1331": 3,
    "vertex": 0,
    "quad8": 2,
    "hexahedron20": 3,
    "triangle10": 2,
    "triangle15": 2,
    "triangle21": 2,
    "line4": 1,
    "line5": 1,
    "line6": 1,
    "tetra20": 3,
    "tetra35": 3,
    "tetra56": 3,
    "quad16": 2,
    "quad25": 2,
    "quad36": 2,
    "triangle28": 2,
    "triangle36": 2,
    "triangle45": 2,
    "triangle55": 2,
    "triangle66": 2,
    "quad49": 2,
    "quad64": 2,
    "quad81": 2,
    "quad100": 2,
    "quad121": 2,
    "line7": 1,
    "line8": 1,
    "line9": 1,
    "line10": 1,
    "line11": 1,
    "tetra84": 3,
    "tetra120": 3,
    "tetra165": 3,
    "tetra220": 3,
    "tetra286": 3,
    "wedge40": 3,
    "wedge75": 3,
    "hexahedron64": 3,
    "hexahedron125": 3,
    "hexahedron216": 3,
    "hexahedron343": 3,
    "hexahedron512": 3,
    "hexahedron729": 3,
    "hexahedron1000": 3,
    "wedge126": 3,
    "wedge196": 3,
    "wedge288": 3,
    "wedge405": 3,
    "wedge550": 3,
    "VTK_LAGRANGE_CURVE": 1,
    "VTK_LAGRANGE_TRIANGLE": 2,
    "VTK_LAGRANGE_QUADRILATERAL": 2,
    "VTK_LAGRANGE_TETRAHEDRON": 3,
    "VTK_LAGRANGE_HEXAHEDRON": 3,
    "VTK_LAGRANGE_WEDGE": 3,
    "VTK_LAGRANGE_PYRAMID": 3,
    "VTK_BEZIER_CURVE": 1,
    "VTK_BEZIER_TRIANGLE": 2,
    "VTK_BEZIER_QUADRILATERAL": 2,
    "VTK_BEZIER_TETRAHEDRON": 3,
    "VTK_BEZIER_HEXAHEDRON": 3,
    "VTK_BEZIER_WEDGE": 3,
    "VTK_BEZIER_PYRAMID": 3,
}


class CellBlock:
    type: str
    data: Any
    dim: int
    tags: list[str]

    def __init__(
        self,
        cell_type: str,
        data: Union[list[Any], NDArray[Any]],
        tags: Union[list[str], None] = None,
    ) -> None:
        self.type = cell_type
        self.data = data

        if cell_type.startswith("polyhedron"):
            self.dim = 3
        elif cell_type.startswith("polygon"):
            self.dim = 2
            # Store as an ndarray when every polygon in the block has the same
            # vertex count (uniform). Keep a Python list only for ragged blocks
            # (e.g. MED Voronoi meshes mixing 4-7-gons), which cannot fit a
            # rectangular array. This keeps the common uniform case compatible
            # with writers that expect ndarray data (vtu/vtk/gmsh/...).
            csr = csr_of(self.data)  # type: ignore[no-untyped-call]
            if csr is not None:
                # Rows read from the core carry their CSR arrays (roadmap 5.6):
                # uniform rows are the flat buffer reshaped, which is what
                # ``np.asarray`` of them gives, without visiting each row.
                flat, offsets, _ = csr
                widths = np.diff(offsets)
                if len(widths) and (widths == widths[0]).all():
                    self.data = flat.reshape(len(widths), int(widths[0]))
            else:
                try:
                    arr: Union[NDArray[Any], None] = np.asarray(self.data)
                except ValueError:
                    arr = None
                if arr is not None and arr.ndim == 2:
                    self.data = arr
        else:
            self.data = np.asarray(self.data)
            self.dim = topological_dimension[cell_type]

        self.tags = [] if tags is None else tags

    def __repr__(self) -> str:
        items = [
            "meshio++ CellBlock",
            f"type: {self.type}",
            f"num cells: {len(self.data)}",
            f"tags: {self.tags}",
        ]
        return "<" + ", ".join(items) + ">"

    def __len__(self) -> int:
        return len(self.data)


class Mesh:
    points: NDArray[Any]
    cells: list[CellBlock]
    point_data: dict[str, NDArray[Any]]
    cell_data: dict[str, list[Any]]
    field_data: dict[str, Any]
    regions: list[Any]
    _extra_cell_sets: dict[str, Any]
    gmsh_periodic: Any
    info: Any

    def __init__(
        self,
        points: ArrayLike,
        cells: Union[
            dict[str, ArrayLike], Sequence[Union[tuple[str, ArrayLike], CellBlock]]
        ],
        point_data: Union[dict[str, ArrayLike], None] = None,
        cell_data: Union[dict[str, list[ArrayLike]], None] = None,
        field_data: Union[dict[str, Any], None] = None,
        point_sets: Union[dict[str, ArrayLike], None] = None,
        cell_sets: Union[dict[str, list[ArrayLike]], None] = None,
        gmsh_periodic: Any = None,
        info: Any = None,
        regions: Union[Sequence[Any], None] = None,
    ) -> None:
        self.points = np.asarray(points)
        if isinstance(cells, dict):
            # Let's not deprecate this for now.
            # warn(
            #     "cell dictionaries are deprecated, use list of tuples, e.g., "
            #     '[("triangle", [[0, 1, 2], ...])]',
            #     DeprecationWarning,
            # )
            # old dict, deprecated
            #
            # convert dict to list of tuples
            cells = list(cells.items())

        self.cells = []
        for cell_block in cells:
            if isinstance(cell_block, tuple):
                cell_type, data = cell_block
                cell_block = CellBlock(
                    cell_type,
                    # polyhedron data cannot be converted to numpy arrays
                    # because the sublists don't all have the same length
                    (
                        data  # type: ignore[arg-type]
                        if cell_type.startswith(("polyhedron", "polygon"))
                        else np.asarray(data)
                    ),
                )
            self.cells.append(cell_block)

        self.point_data = {} if point_data is None else point_data  # type: ignore[assignment]
        self.cell_data = {} if cell_data is None else cell_data
        self.field_data = {} if field_data is None else field_data

        # Named groups of points / cells / cell facets (see _regions.py). This
        # is the storage; `point_sets` / `cell_sets` below are views over it.
        # `_extra_cell_sets` is the escape hatch for `cell_sets` entries that
        # are not cell-index data at all (gmsh's `gmsh:bounding_entities`).
        self.regions = [] if regions is None else list(regions)
        self._extra_cell_sets = {}

        # Add through the views rather than assigning the properties: the
        # property setters *replace* all regions of their kind, which would wipe
        # the `regions=` argument above when the caller passes both (every
        # C++-backed reader does — it hands over regions and no sets).
        if point_sets:
            pview: Any = PointSetsView(self)  # type: ignore[no-untyped-call]
            for name, idx in point_sets.items():
                pview[name] = idx
        if cell_sets:
            cview: Any = CellSetsView(self)  # type: ignore[no-untyped-call]
            for name, blocks in cell_sets.items():
                cview[name] = blocks

        self.gmsh_periodic = gmsh_periodic
        self.info = info

        # assert point data consistency and convert to numpy arrays
        for key, item in self.point_data.items():
            self.point_data[key] = np.asarray(item)
            if len(self.point_data[key]) != len(self.points):
                raise ValueError(
                    f"len(points) = {len(self.points)}, "
                    f'but len(point_data["{key}"]) = {len(self.point_data[key])}'
                )

        # assert cell data consistency and convert to numpy arrays
        for key, cdata in self.cell_data.items():
            if len(cdata) != len(cells):
                raise ValueError(
                    f"Incompatible cell data '{key}'. "
                    f"{len(cells)} cell blocks, but '{key}' has {len(cdata)} blocks."
                )

            for k in range(len(cdata)):
                if cdata[k] is None:
                    continue
                cdata[k] = np.asarray(cdata[k])
                if len(cdata[k]) != len(self.cells[k]):
                    raise ValueError(
                        "Incompatible cell data. "
                        + f"Cell block {k} ('{self.cells[k].type}') "
                        + f"has length {len(self.cells[k])}, but "
                        + f"corresponding cell data item has length {len(cdata[k])}."
                    )

    # ------------------------------------------------------------------ #
    # point_sets / cell_sets: compat views over `regions`                 #
    # ------------------------------------------------------------------ #
    # These are the historical meshio API and keep working unchanged. Reading
    # one materializes the shape it always had; writing one creates or replaces
    # the matching regions. See _regions.py for the two accommodations that
    # make that lossless (the passthrough escape hatch, and None -> empty).

    @property
    def point_sets(self) -> Any:
        return PointSetsView(self)  # type: ignore[no-untyped-call]

    @point_sets.setter
    def point_sets(self, value: Union[Mapping[str, Any], None]) -> None:
        self.regions[:] = [r for r in self.regions if r.kind != "point"]
        view: Any = PointSetsView(self)  # type: ignore[no-untyped-call]
        for name, idx in (value or {}).items():
            view[name] = idx

    @property
    def cell_sets(self) -> Any:
        return CellSetsView(self)  # type: ignore[no-untyped-call]

    @cell_sets.setter
    def cell_sets(self, value: Union[Mapping[str, Any], None]) -> None:
        self.regions[:] = [r for r in self.regions if r.kind != "cell"]
        self._extra_cell_sets.clear()
        view: Any = CellSetsView(self)  # type: ignore[no-untyped-call]
        for name, blocks in (value or {}).items():
            view[name] = blocks

    def __repr__(self) -> str:
        lines = ["<meshio++ mesh object>", f"  Number of points: {len(self.points)}"]
        special_cells = [
            "polygon",
            "polyhedron",
            "VTK_LAGRANGE_CURVE",
            "VTK_LAGRANGE_TRIANGLE",
            "VTK_LAGRANGE_QUADRILATERAL",
            "VTK_LAGRANGE_TETRAHEDRON",
            "VTK_LAGRANGE_HEXAHEDRON",
            "VTK_LAGRANGE_WEDGE",
            "VTK_LAGRANGE_PYRAMID",
            "VTK_BEZIER_CURVE",
            "VTK_BEZIER_TRIANGLE",
            "VTK_BEZIER_QUADRILATERAL",
            "VTK_BEZIER_TETRAHEDRON",
            "VTK_BEZIER_HEXAHEDRON",
            "VTK_BEZIER_WEDGE",
            "VTK_BEZIER_PYRAMID",
        ]
        if len(self.cells) > 0:
            lines.append("  Number of cells:")
            for cell_block in self.cells:
                string = cell_block.type
                if cell_block.type in special_cells:
                    if isinstance(cell_block.data, np.ndarray):
                        string += f"({cell_block.data.shape[1]})"
                lines.append(f"    {string}: {len(cell_block)}")
        else:
            lines.append("  No cells.")

        if self.point_sets:
            names = ", ".join(self.point_sets.keys())
            lines.append(f"  Point sets: {names}")

        if self.cell_sets:
            names = ", ".join(self.cell_sets.keys())
            lines.append(f"  Cell sets: {names}")

        side_names = [r.name for r in self.regions if r.kind == "side"]
        if side_names:
            # Side regions have no point_sets/cell_sets equivalent, so this is
            # the only place they show up in the summary.
            lines.append(f"  Side sets: {', '.join(side_names)}")

        if self.point_data:
            names = ", ".join(self.point_data.keys())
            lines.append(f"  Point data: {names}")

        if self.cell_data:
            names = ", ".join(self.cell_data.keys())
            lines.append(f"  Cell data: {names}")

        if self.field_data:
            names = ", ".join(self.field_data.keys())
            lines.append(f"  Field data: {names}")

        return "\n".join(lines)

    def copy(self) -> Mesh:
        return copy.deepcopy(self)

    def write(
        self, path_or_buf: Any, file_format: Union[str, None] = None, **kwargs: Any
    ) -> None:
        # avoid circular import
        from ._helpers import write

        write(path_or_buf, self, file_format, **kwargs)

    def get_cells_type(self, cell_type: str) -> NDArray[Any]:
        if not any(c.type == cell_type for c in self.cells):
            return np.empty((0, num_nodes_per_cell[cell_type]), dtype=int)
        return np.concatenate([c.data for c in self.cells if c.type == cell_type])

    def get_cell_data(self, name: str, cell_type: str) -> NDArray[Any]:
        return np.concatenate(
            [d for c, d in zip(self.cells, self.cell_data[name]) if c.type == cell_type]
        )

    @property
    def cells_dict(self) -> dict[str, NDArray[Any]]:
        grouped: dict[str, list[Any]] = {}
        for cell_block in self.cells:
            if cell_block.type not in grouped:
                grouped[cell_block.type] = []
            grouped[cell_block.type].append(cell_block.data)
        return {key: np.concatenate(value) for key, value in grouped.items()}

    @property
    def cell_data_dict(self) -> dict[str, dict[str, NDArray[Any]]]:
        grouped: dict[str, dict[str, list[Any]]] = {}
        for key, value_list in self.cell_data.items():
            grouped[key] = {}
            for value, cell_block in zip(value_list, self.cells):
                if cell_block.type not in grouped[key]:
                    grouped[key][cell_block.type] = []
                grouped[key][cell_block.type].append(value)

        return {
            key: {cell_type: np.concatenate(val) for cell_type, val in per_type.items()}
            for key, per_type in grouped.items()
        }

    @property
    def cell_sets_dict(self) -> dict[str, dict[str, NDArray[Any]]]:
        sets_dict: dict[str, dict[str, list[Any]]] = {}
        for key, member_list in self.cell_sets.items():
            sets_dict[key] = {}
            offsets: dict[str, int] = {}
            for members, cells in zip(member_list, self.cells):
                if members is None:
                    continue
                if cells.type in offsets:
                    offset = offsets[cells.type]
                    offsets[cells.type] += cells.data.shape[0]
                else:
                    offset = 0
                    offsets[cells.type] = cells.data.shape[0]
                if cells.type in sets_dict[key]:
                    sets_dict[key][cells.type].append(members + offset)
                else:
                    sets_dict[key][cells.type] = [members + offset]
        return {
            key: {
                cell_type: np.concatenate(members)
                for cell_type, members in sets.items()
                if sum(map(np.size, members))
            }
            for key, sets in sets_dict.items()
        }

    @classmethod
    def read(cls, path_or_buf: Any, file_format: Union[str, None] = None) -> Mesh:
        # avoid circular import
        from ._helpers import read

        # 2021-02-21
        warn("meshioplusplus.Mesh.read is deprecated, use meshioplusplus.read instead")
        mesh: Mesh = read(path_or_buf, file_format)
        return mesh

    def cell_sets_to_data(self, data_name: Union[str, None] = None) -> None:
        # Later overlapping sets win; uncovered cells receive -1.
        if not self._extra_cell_sets and self._sets_data_core(
            "sets_to_data", "cell", name=data_name, order=list(self.cell_sets)
        ):
            return
        default_value = -1
        if len(self.cell_sets) > 0:
            intfun: list[Any] = []
            for k, c in enumerate(zip(*self.cell_sets.values())):
                # Go for -1 as the default value. (NaN is not int.)
                arr = np.full(len(self.cells[k]), default_value, dtype=int)
                for i, cc in enumerate(c):
                    if cc is None:
                        continue
                    arr[cc] = i
                intfun.append(arr)

            for item in intfun:
                num_default = np.sum(item == default_value)
                if num_default > 0:
                    warn(
                        f"{num_default} cells are not part of any cell set. "
                        f"Using default value {default_value}."
                    )
                    break

            if data_name is None:
                data_name = "-".join(self.cell_sets.keys())
            self.cell_data[data_name] = intfun
            self.cell_sets = {}

    def point_sets_to_data(self, join_char: str = "-") -> None:
        if self._sets_data_core(
            "sets_to_data", "point", join=join_char, order=list(self.point_sets)
        ):
            return
        # now for the point sets
        # Go for -1 as the default value. (NaN is not int.)
        default_value = -1
        if len(self.point_sets) > 0:
            intfun = np.full(len(self.points), default_value, dtype=int)
            for i, cc in enumerate(self.point_sets.values()):
                intfun[cc] = i

            if np.any(intfun == default_value):
                warn(
                    "Not all points are part of a point set. "
                    f"Using default value {default_value}."
                )

            data_name = join_char.join(self.point_sets.keys())
            self.point_data[data_name] = intfun
            self.point_sets = {}

    # This used to be int_data_to_sets(), converting _all_ cell and point data.
    # This is not useful in many cases, as one usually only wants one
    # particular data array (e.g., "MaterialIDs") converted to sets.
    def cell_data_to_sets(self, key: str) -> None:
        """Convert scalar integer cell_data to cell_sets."""
        data = self.cell_data[key]

        # handle all int and uint data
        if not all(v.dtype.kind in ["i", "u"] for v in data):
            raise RuntimeError(f"cell_data['{key}'] is not int data.")

        if self._sets_data_core("data_to_sets", "cell", key=key):
            return

        tags = np.unique(np.concatenate(data))

        # try and get the names by splitting the key along "-" (this is how
        # sets_to_int_data() forms the key)
        names = key.split("-")
        # remove duplicates and preserve order
        # <https://stackoverflow.com/a/7961390/353337>:
        names = list(dict.fromkeys(names))
        if len(names) != len(tags):
            # alternative names
            names = [f"set-{key}-{tag}" for tag in tags]

        # TODO there's probably a better way besides np.where, something from
        # np.unique or np.sort
        for name, tag in zip(names, tags):
            self.cell_sets[name] = [np.nonzero(d == tag)[0] for d in data]

        # remove the cell data
        del self.cell_data[key]

    def point_data_to_sets(self, key: str) -> None:
        """Convert point_data to point_sets."""
        data = self.point_data[key]

        # handle all int and uint data
        if not all(v.dtype.kind in ["i", "u"] for v in data):
            raise RuntimeError(f"point_data['{key}'] is not int data.")

        if self._sets_data_core("data_to_sets", "point", key=key):
            return

        tags = np.unique(data)

        # try and get the names by splitting the key along "-" (this is how
        # sets_to_int_data() forms the key
        names = key.split("-")
        # remove duplicates and preserve order
        # <https://stackoverflow.com/a/7961390/353337>:
        names = list(dict.fromkeys(names))
        if len(names) != len(tags):
            # alternative names
            names = [f"set-key-{tag}" for tag in tags]

        # TODO there's probably a better way besides np.where, something from
        # np.unique or np.sort
        for name, tag in zip(names, tags):
            self.point_sets[name] = np.nonzero(data == tag)[0]

        # remove the cell data
        del self.point_data[key]

    def _sets_data_core(self, operation: str, location: str, **kwargs: Any) -> bool:
        """Use the native data-only kernel without replacing Python metadata."""
        if operation == "sets_to_data" and not kwargs.get("order"):
            return True  # An empty set collection is a no-op, without a mesh clone.
        if location == "cell" and self._extra_cell_sets:
            # The reference view knows how to resolve metadata-name collisions.
            return False
        try:
            from . import _core
        except ImportError:
            return False
        if _core is None or not hasattr(_core, operation):
            return False
        from ._fallback import core_op_declined

        try:
            result = getattr(_core, operation)(self, location, **kwargs)
        except Exception as exc:
            if not core_op_declined(exc, operation):
                raise
            return False
        # Do not replace geometry, info, field_data, property sets, or the
        # non-membership metadata stored in _extra_cell_sets. Native conversion
        # may not represent those, and these methods must not touch them.
        if location == "point":
            self.point_data = result.point_data
        else:
            self.cell_data = result.cell_data
        if operation == "sets_to_data" and kwargs.get("order"):
            # Preserve the historical Python warning channel and wording.
            key = kwargs.get("name")
            if key is None:
                key = kwargs.get("join", "-").join(kwargs["order"])
            if location == "point":
                if np.any(result.point_data[key] == -1):
                    warn(
                        "Not all points are part of a point set. Using default value -1."
                    )
            else:
                for values in result.cell_data[key]:
                    count = np.sum(values == -1)
                    if count:
                        warn(
                            f"{count} cells are not part of any cell set. Using default value -1."
                        )
                        break
        if operation == "sets_to_data":
            # Core meshes canonicalize region order. Removing cell sets must
            # not reorder the point sets used by a subsequent conversion (or
            # replace unrelated side-region objects and their metadata).
            self.regions[:] = [r for r in self.regions if r.kind != location]
        else:
            self.regions[:] = result.regions
        return True
