from __future__ import annotations

import os
import pathlib
from io import BytesIO
from typing import Union
from xml.etree import ElementTree as ET

import numpy as np
from numpy.typing import ArrayLike

from .._common import raw_from_cell_data, write_xml
from .._exceptions import ReadError, WriteError
from .._mesh import CellBlock, Mesh
from ._grid import (
    Document,
    Leaf,
    entity_rows,
    is_temporal,
    read_attributes,
    read_set,
    read_topology,
    series_mesh_grid,
    split_cell_data,
)
from .common import (
    attribute_type,
    dtype_to_format_string,
    meshio_to_xdmf_type,
    meshio_type_to_xdmf_index,
    numpy_to_xdmf_dtype,
)
from .main import XdmfWriter


class TimeSeriesReader:
    """A time series whose steps share the points and cells of one grid. A file whose
    steps bring their own mesh is read step by step with
    ``meshioplusplus.read(filename, time_step=k)``."""

    def __init__(self, filename):
        self.filename = pathlib.Path(filename)
        self._doc = Document(filename)
        grids = self._doc.grids
        collections = [g for g in grids if is_temporal(g)]
        if not collections:
            raise ReadError("XDMF: the document has no temporal collection of grids")
        # get the collection at once
        self.collection = collections[0].findall("Grid")
        self.num_steps = len(self.collection)
        self.cells = None
        self.regions = []
        self.mesh_grid = series_mesh_grid(grids)
        if self.mesh_grid is None:
            raise ReadError("Couldn't find the mesh grid")
        self._leaf = Leaf(self.mesh_grid, None, "")
        self._elements = None
        self._num_points = 0

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self._doc.close()

    def read_points_cells(self):
        points, self.cells, self._elements = read_topology(self._doc, self._leaf)
        self._num_points = len(points)
        regions = {}
        for c in self._leaf.sets():
            read_set(self._doc, c, regions)
        self.regions = list(regions.values())
        return points, self.cells

    def read_data(self, k: int):
        if self._elements is None:
            raise ReadError("XDMF: read_points_cells comes before read_data")
        grid = self.collection[k]
        time = grid.find("Time")
        if time is None:
            raise ReadError(f"XDMF: step {k} has no <Time>")
        point_data = {}
        cell_data = {}
        for name, center, data in read_attributes(self._doc, [grid]):
            if center == "NODE":
                point_data[name] = entity_rows(
                    data, self._num_points, self._elements.dims is not None, name
                )
            elif center == "CELL":
                cell_data[name] = split_cell_data(
                    data, self.cells, self._elements, name
                )
        return float(time.attrib["Value"]), point_data, cell_data


class TimeSeriesWriter:
    """Transient XDMF3 writer: one static grid plus one ``<Grid>`` per step.

    The pure-Python reference writer, and the documented public API:
    ``write_points_cells(points, cells)`` then ``write_data(t, point_data=,
    cell_data=)``, used as a context manager. Requires ``h5py`` for the default
    ``data_format="HDF"``.

    There is also a C++ writer, reachable **explicitly** as
    ``meshioplusplus._core.XdmfTimeSeriesWriter`` (see
    ``doc/xdmf_time_series.md``). It is deliberately *not* wired underneath
    this class -- the two are not drop-in equivalents:

    * its two methods take whole ``Mesh`` objects rather than raw arrays;
    * its ``"HDF"`` companion is a **sibling of the .xdmf**
      (``<path minus extension>.h5``) rather than ``<stem>.h5`` resolved
      against the process's working directory, which is what this class does
      and what breaks as soon as the output path has a directory component;
    * it emits arrays in the uniform API's sorted-name order.

    Reach for the C++ one when you already hold a ``Mesh`` (a solver loop
    updating one in place is the motivating case), when the output path has a
    directory component, or when you want the write to cost no Python per
    step. Reach for this one when you have loose numpy arrays, need ``h5py``
    interop, or are running against a build with no compiled core.
    """

    # Reuse the single-grid region encoder, with this writer's payload store.
    _write_ids = XdmfWriter._write_ids
    _write_set = XdmfWriter._write_set
    write_sets = XdmfWriter.write_sets

    def __init__(self, filename, data_format: str = "HDF") -> None:
        if data_format not in ["XML", "Binary", "HDF"]:
            raise WriteError(
                "Unknown XDMF data format "
                f"'{data_format}' (use 'XML', 'Binary', or 'HDF'.)"
            )

        self.filename = pathlib.Path(filename)
        self.data_format = data_format
        self.data_counter = 0

        self.xdmf_file = ET.Element("Xdmf", Version="3.0")

        self.domain = ET.SubElement(self.xdmf_file, "Domain")
        self.collection = ET.SubElement(
            self.domain,
            "Grid",
            Name="TimeSeries_meshio",
            GridType="Collection",
            CollectionType="Temporal",
        )

        ET.register_namespace("xi", "https://www.w3.org/2001/XInclude/")

        self.has_mesh = False
        self.mesh_name = "mesh"

    def __enter__(self):
        if self.data_format == "HDF":
            import h5py

            self.h5_filename = self.filename.stem + ".h5"
            self.h5_file = h5py.File(self.h5_filename, "w")
        return self

    def __exit__(self, *_):
        write_xml(self.filename, self.xdmf_file)
        if self.data_format == "HDF":
            self.h5_file.close()

    def write_points_cells(
        self,
        points: ArrayLike,
        cells: Union[
            dict[str, ArrayLike], list[Union[tuple[str, ArrayLike], CellBlock]]
        ],
        *,
        regions=None,
    ) -> None:
        """Write the shared topology and optional fixed point/cell/side regions."""
        if isinstance(cells, dict):
            cells = list(cells.items())
        mesh = Mesh(points, cells, regions=regions)
        # <Grid Name="mesh" GridType="Uniform">
        #   <Topology NumberOfElements="16757" TopologyType="Triangle" NodesPerElement="3">
        #     <DataItem Dimensions="16757 3" NumberType="UInt" Format="HDF">maxwell.h5:/Mesh/0/mesh/topology</DataItem>
        #   </Topology>
        #   <Geometry GeometryType="XY">
        #     <DataItem Dimensions="8457 2" Format="HDF">maxwell.h5:/Mesh/0/mesh/geometry</DataItem>
        #   </Geometry>
        # </Grid>
        grid = ET.SubElement(
            self.domain, "Grid", Name=self.mesh_name, GridType="Uniform"
        )
        self.points(grid, mesh.points)
        self.cells(mesh.cells, grid)
        self.write_sets(mesh, grid)
        self.has_mesh = True

    def write_data(self, t, point_data=None, cell_data=None):
        cell_data = {} if cell_data is None else cell_data
        # <Grid>
        #   <xi:include xpointer="xpointer(//Grid[@Name=&quot;TimeSeries_phi&quot;]/Grid[1]/*[self::Topology or self::Geometry])" />
        #   <Time Value="3.3333333333333335e-05" />
        #   <Attribute Name="phi" AttributeType="Scalar" Center="Node">
        #     <DataItem Dimensions="8457 1" Format="HDF">maxwell.h5:/VisualisationVector/1</DataItem>
        #   </Attribute>
        # </Grid>
        grid = ET.SubElement(self.collection, "Grid")
        if not self.has_mesh:
            raise WriteError()
        ptr = f'xpointer(//Grid[@Name="{self.mesh_name}"]/*[self::Topology or self::Geometry or self::Set])'
        ET.SubElement(grid, "{http://www.w3.org/2003/XInclude}include", xpointer=ptr)
        ET.SubElement(grid, "Time", Value=str(t))

        if point_data:
            self.point_data(point_data, grid)

        # permit old dict structure, convert it to list of tuples
        for name, entry in cell_data.items():
            if isinstance(entry, dict):
                cell_data[name] = np.array(list(entry.values()))
        if cell_data:
            self.cell_data(cell_data, grid)

    def numpy_to_xml_string(self, data):
        if self.data_format == "XML":
            s = BytesIO()
            fmt = dtype_to_format_string[data.dtype.name]
            np.savetxt(s, data.flatten(), fmt)
            return s.getvalue().decode()
        elif self.data_format == "Binary":
            bin_filename = f"{self.filename.stem}{self.data_counter}.bin"
            self.data_counter += 1
            # write binary data to file
            with open(bin_filename, "wb") as f:
                data.tofile(f)
            return bin_filename

        if self.data_format != "HDF":
            raise WriteError()
        name = f"data{self.data_counter}"
        self.data_counter += 1
        self.h5_file.create_dataset(name, data=data)
        return os.path.basename(self.h5_filename) + ":/" + name

    def points(self, grid, points):
        if points.shape[1] == 2:
            geometry_type = "XY"
        else:
            if points.shape[1] != 3:
                raise WriteError("Need 3D points.")
            geometry_type = "XYZ"

        geo = ET.SubElement(grid, "Geometry", GeometryType=geometry_type)
        dt, prec = numpy_to_xdmf_dtype[points.dtype.name]
        dim = "{} {}".format(*points.shape)
        data_item = ET.SubElement(
            geo,
            "DataItem",
            DataType=dt,
            Dimensions=dim,
            Format=self.data_format,
            Precision=prec,
        )
        data_item.text = self.numpy_to_xml_string(points)

    def cells(
        self,
        cells: Union[
            dict[str, ArrayLike], list[Union[tuple[str, ArrayLike], CellBlock]]
        ],
        grid: ET.Element,
    ) -> None:
        if isinstance(cells, dict):
            # convert dict to list of tuples
            cells = list(cells.items())

        # conver to cell_blocks
        cell_blocks = []
        for cell_block in cells:
            if isinstance(cell_block, tuple):
                cell_type, data = cell_block
                cell_block = CellBlock(cell_type, np.asarray(data))
            cell_blocks.append(cell_block)

        if len(cell_blocks) == 1:
            meshio_type = cell_blocks[0].type
            num_cells = len(cell_blocks[0].data)
            xdmf_type = meshio_to_xdmf_type[meshio_type][0]
            topo = ET.SubElement(
                grid,
                "Topology",
                TopologyType=xdmf_type,
                NumberOfElements=str(num_cells),
            )
            dt, prec = numpy_to_xdmf_dtype[cell_blocks[0].data.dtype.name]
            data_item = ET.SubElement(
                topo,
                "DataItem",
                DataType=dt,
                Dimensions="{} {}".format(*cell_blocks[0].data.shape),
                Format=self.data_format,
                Precision=prec,
            )
            data_item.text = self.numpy_to_xml_string(cell_blocks[0].data)
        elif len(cell_blocks) > 1:
            total_num_cells = sum(len(c.data) for c in cell_blocks)
            topo = ET.SubElement(
                grid,
                "Topology",
                TopologyType="Mixed",
                NumberOfElements=str(total_num_cells),
            )
            total_num_cell_items = sum(np.prod(c.data.shape) for c in cell_blocks)
            dim = (
                total_num_cell_items
                + total_num_cells
                + sum(len(c.data) for c in cell_blocks if c.type in {"vertex", "line"})
            )
            dim = str(dim)
            cd = np.concatenate(
                [
                    # prepend column with xdmf type index
                    np.insert(
                        (
                            np.insert(c.data, 0, c.data.shape[1], axis=1)
                            if c.type in {"vertex", "line"}
                            else c.data
                        ),
                        0,
                        meshio_type_to_xdmf_index[c.type],
                        axis=1,
                    ).flatten()
                    for c in cell_blocks
                ]
            )
            dt, prec = numpy_to_xdmf_dtype[cd.dtype.name]
            data_item = ET.SubElement(
                topo,
                "DataItem",
                DataType=dt,
                Dimensions=dim,
                Format=self.data_format,
                Precision=prec,
            )
            data_item.text = self.numpy_to_xml_string(cd)

    def point_data(self, point_data: dict[str, np.ndarray], grid: ET.Element):
        for name, data in point_data.items():
            att = ET.SubElement(
                grid,
                "Attribute",
                Name=name,
                AttributeType=attribute_type(data),
                Center="Node",
            )
            dt, prec = numpy_to_xdmf_dtype[data.dtype.name]
            dim = " ".join([str(s) for s in data.shape])
            data_item = ET.SubElement(
                att,
                "DataItem",
                DataType=dt,
                Dimensions=dim,
                Format=self.data_format,
                Precision=prec,
            )
            data_item.text = self.numpy_to_xml_string(data)

    def cell_data(
        self, cell_data: dict[str, list[np.ndarray]], grid: ET.Element
    ) -> None:
        raw = raw_from_cell_data(cell_data)
        for name, data in raw.items():
            att = ET.SubElement(
                grid,
                "Attribute",
                Name=name,
                AttributeType=attribute_type(data),
                Center="Cell",
            )
            dt, prec = numpy_to_xdmf_dtype[data.dtype.name]
            dim = " ".join([str(s) for s in data.shape])
            data_item = ET.SubElement(
                att,
                "DataItem",
                DataType=dt,
                Dimensions=dim,
                Format=self.data_format,
                Precision=prec,
            )
            data_item.text = self.numpy_to_xml_string(data)
