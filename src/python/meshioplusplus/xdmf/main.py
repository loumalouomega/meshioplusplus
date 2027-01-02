"""
I/O for XDMF.
https://xdmf.org/index.php/XDMF_Model_and_Format
"""

import os
import pathlib
from io import BytesIO
from xml.etree import ElementTree as ET

import numpy as np

from .._common import raw_from_cell_data, warn, write_xml
from .._exceptions import WriteError
from .._mesh import topological_dimension
from .._regions import block_bases
from ._grid import read_mesh
from .common import (
    attribute_type,
    dtype_to_format_string,
    meshio_to_xdmf_type,
    meshio_type_to_xdmf_index,
    numpy_to_xdmf_dtype,
)


def read(filename, time_step=0):
    """Read a document: one mesh, whatever grids it has. ``time_step`` counts in its
    time series (negative from the end)."""
    return read_mesh(filename, time_step)


class XdmfReader:
    def __init__(self, filename):
        self.filename = filename

    def read(self):
        return read_mesh(self.filename)


def _block_dim(block):
    """A block's topological dimension (a polyhedron is 3, a polygon 2)."""
    if block.type.startswith("polyhedron"):
        return 3
    if block.type.startswith("polygon"):
        return 2
    return topological_dimension.get(block.type, 3)


def _is_tag_dim(data):
    """Whether a field array is the integer pair of a gmsh-style group."""
    return data.dtype.kind in "iu" and data.shape == (2,)


class XdmfWriter:
    def __init__(
        self, filename, mesh, data_format="HDF", compression="gzip", compression_opts=4
    ):
        import h5py

        if data_format not in ["XML", "Binary", "HDF"]:
            raise WriteError(
                "Unknown XDMF data format "
                f"'{data_format}' (use 'XML', 'Binary', or 'HDF'.)"
            )

        self.filename = pathlib.Path(filename)
        self.data_format = data_format
        self.data_counter = 0
        self.compression = compression
        self.compression_opts = None if compression is None else compression_opts

        if data_format == "HDF":
            self.h5_filename = self.filename.with_suffix(".h5")
            self.h5_file = h5py.File(self.h5_filename, "w")

        xdmf_file = ET.Element("Xdmf", Version="3.0")

        domain = ET.SubElement(xdmf_file, "Domain")
        grid = ET.SubElement(domain, "Grid", Name="Grid")
        self.write_field_data(mesh.field_data, grid)
        self.write_points(grid, mesh.points)
        self.write_cells(mesh.cells, grid)
        self.write_point_data(mesh.point_data, grid)
        self.write_cell_data(mesh.cell_data, grid)
        self.write_grid_data(mesh.field_data, grid)
        self.write_sets(mesh, grid)

        ET.register_namespace("xi", "https://www.w3.org/2001/XInclude/")

        write_xml(filename, xdmf_file)

    def numpy_to_xml_string(self, data):
        if self.data_format == "XML":
            s = BytesIO()
            fmt = dtype_to_format_string[data.dtype.name]
            np.savetxt(s, data, fmt)
            return "\n" + s.getvalue().decode()
        elif self.data_format == "Binary":
            base = os.path.splitext(self.filename)[0]
            bin_filename = f"{base}{self.data_counter}.bin"
            self.data_counter += 1
            # write binary data to file
            with open(bin_filename, "wb") as f:
                data.tofile(f)
            return bin_filename

        if self.data_format != "HDF":
            raise WriteError(f'Unknown data format "{self.data_format}"')
        name = f"data{self.data_counter}"
        self.data_counter += 1
        self.h5_file.create_dataset(
            name,
            data=data,
            compression=self.compression,
            compression_opts=self.compression_opts,
        )
        return os.path.basename(self.h5_filename) + ":/" + name

    def _write_ids(self, parent, ids):
        ids = np.asarray(ids, dtype=np.int64).reshape(-1)
        if ids.size == 0:
            ET.SubElement(
                parent,
                "DataItem",
                DataType="Int",
                Dimensions="0",
                Format="XML",
                Precision="8",
            )
            return
        dt, prec = numpy_to_xdmf_dtype[ids.dtype.name]
        data_item = ET.SubElement(
            parent,
            "DataItem",
            DataType=dt,
            Dimensions=str(ids.size),
            Format=self.data_format,
            Precision=prec,
        )
        data_item.text = self.numpy_to_xml_string(ids)

    def _write_set(self, grid, region, set_type, ids, local=None):
        s = ET.SubElement(grid, "Set", Name=region.name, SetType=set_type)
        if region.dim != -1:
            ET.SubElement(s, "Information", Name="meshio++:dim", Value=str(region.dim))
        if region.tag != -1:
            ET.SubElement(s, "Information", Name="meshio++:tag", Value=str(region.tag))
        self._write_ids(s, ids)
        if local is not None:
            self._write_ids(s, local)

    def write_sets(self, mesh, grid):
        """Regions as ``<Set>`` s, the twin of the core's ``xdmf_write_sets``
        (same order: the regions' canonical ``(kind, name, dim, tag)`` order)."""
        order = {"point": 0, "cell": 1, "side": 2}
        regions = sorted(
            getattr(mesh, "regions", []),
            key=lambda r: (order[r.kind], r.name, r.dim, r.tag),
        )
        bases = block_bases(mesh.cells)
        for region in regions:
            if region.kind != "side":
                self._write_set(
                    grid,
                    region,
                    "Node" if region.kind == "point" else "Cell",
                    region.entries,
                )
                continue
            pairs = np.asarray(region.entries, dtype=np.int64).reshape(-1, 2)
            is_edge = np.zeros(len(pairs), dtype=bool)
            for i, cell in enumerate(pairs[:, 0].tolist()):
                b = int(np.searchsorted(bases, cell, side="right")) - 1
                if 0 <= b < len(mesh.cells):
                    is_edge[i] = _block_dim(mesh.cells[b]) == 2
            faces, edges = pairs[~is_edge], pairs[is_edge]
            if len(faces) or not len(edges):
                self._write_set(grid, region, "Face", faces[:, 0], faces[:, 1])
            if len(edges):
                self._write_set(grid, region, "Edge", edges[:, 0], edges[:, 1])

    def write_points(self, grid, points):
        if points.shape[1] > 3:
            raise WriteError("Can only write points up to dimension 3.")

        geometry_type = "XYZ"[: points.shape[1]]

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

    def write_cells(self, cells, grid):
        if len(cells) == 0:
            return
        if len(cells) == 1:
            meshio_type = cells[0].type
            num_cells = len(cells[0].data)
            xdmf_type = meshio_to_xdmf_type[meshio_type][0]
            topo = ET.SubElement(
                grid,
                "Topology",
                TopologyType=xdmf_type,
                NumberOfElements=str(num_cells),
                NodesPerElement=str(cells[0].data.shape[1]),
            )
            dt, prec = numpy_to_xdmf_dtype[cells[0].data.dtype.name]
            dim = "{} {}".format(*cells[0].data.shape)
            data_item = ET.SubElement(
                topo,
                "DataItem",
                DataType=dt,
                Dimensions=dim,
                Format=self.data_format,
                Precision=prec,
            )
            data_item.text = self.numpy_to_xml_string(cells[0].data)

        else:
            assert len(cells) > 1
            total_num_cells = sum(c.data.shape[0] for c in cells)
            topo = ET.SubElement(
                grid,
                "Topology",
                TopologyType="Mixed",
                NumberOfElements=str(total_num_cells),
            )
            total_num_cell_items = sum(np.prod(c.data.shape) for c in cells)
            num_vertices_and_lines = sum(
                c.data.shape[0] for c in cells if c.type in {"vertex", "line"}
            )
            dim = str(total_num_cell_items + total_num_cells + num_vertices_and_lines)
            cd = np.concatenate(
                [
                    np.hstack(
                        [
                            np.full(
                                (
                                    cell_block.data.shape[0],
                                    2 if cell_block.type in {"vertex", "line"} else 1,
                                ),
                                meshio_type_to_xdmf_index[cell_block.type],
                            ),
                            cell_block.data,
                        ]
                    ).flatten()
                    for cell_block in cells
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

    def write_point_data(self, point_data, grid):
        self._write_attributes(point_data, "Node", grid)

    def write_cell_data(self, cell_data, grid):
        self._write_attributes(raw_from_cell_data(cell_data), "Cell", grid)

    def write_grid_data(self, field_data, grid):
        """The ``field_data`` that are no ``[tag, dim]`` pairs, as attributes of the
        grid."""
        arrays = {}
        for name in sorted(field_data):
            data = np.asarray(field_data[name])
            if _is_tag_dim(data):
                continue
            if data.size == 0 or data.dtype.name not in numpy_to_xdmf_dtype:
                warn(f"XDMF: field_data '{name}' is empty or no numbers; not written")
                continue
            arrays[name] = np.atleast_1d(data)
        self._write_attributes(arrays, "Grid", grid)

    def _write_attributes(self, arrays, center, grid):
        for name, data in arrays.items():
            att = ET.SubElement(
                grid,
                "Attribute",
                Name=name,
                AttributeType=attribute_type(data),
                Center=center,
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

    def write_field_data(self, field_data, grid):
        """``field_data`` as one Information element holding
        ``<main><map key=".." dim="..">tag</map></main>``, which the readers take
        back. The payload is escaped text rather than CDATA (ElementTree has no
        CDATA); an XML parser hands both back identically. Only ``[tag, dim]``
        integer pairs have this form; :meth:`write_grid_data` writes the rest."""
        main = ET.Element("main")
        for name in sorted(field_data):
            data = np.asarray(field_data[name])
            if not _is_tag_dim(data):
                continue
            entry = ET.SubElement(main, "map", key=name, dim=str(int(data.flat[1])))
            entry.text = str(int(data.flat[0]))
        if len(main):
            info = ET.SubElement(
                grid, "Information", Name="Information", Value=str(len(main))
            )
            info.text = ET.tostring(main, encoding="unicode")


def write(*args, **kwargs):
    XdmfWriter(*args, **kwargs)
