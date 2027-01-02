import numpy as np

from .._common import num_nodes_per_cell
from .._exceptions import ReadError
from .._mesh import CellBlock

numpy_to_xdmf_dtype = {
    "int8": ("Int", "1"),
    "int16": ("Int", "2"),
    "int32": ("Int", "4"),
    "int64": ("Int", "8"),
    "uint8": ("UInt", "1"),
    "uint16": ("UInt", "2"),
    "uint32": ("UInt", "4"),
    "uint64": ("UInt", "8"),
    "float32": ("Float", "4"),
    "float64": ("Float", "8"),
}
xdmf_to_numpy_type = {v: k for k, v in numpy_to_xdmf_dtype.items()}

dtype_to_format_string = {
    "int32": "%d",
    "int64": "%d",
    "uint32": "%d",
    "uint64": "%d",
    "float32": "%.7e",
    "float64": "%.16e",
}


# See
# <https://xdmf.org/index.php/XDMF_Model_and_Format#XML_Element_.28Xdmf_ClassName.29_and_Default_XML_Attributes>
# <https://gitlab.kitware.com/xdmf/xdmf/blob/master/Xdmf.dtd#L34>
# for XDMF types.
# There appears to be no particular consistency, so allow for different
# alternatives as well.
meshio_to_xdmf_type = {
    "vertex": ["Polyvertex"],
    "line": ["Polyline"],
    "line3": ["Edge_3"],
    "quad": ["Quadrilateral"],
    "quad8": ["Quadrilateral_8", "Quad_8"],
    "quad9": ["Quadrilateral_9", "Quad_9"],
    "pyramid": ["Pyramid"],
    "pyramid13": ["Pyramid_13"],
    "tetra": ["Tetrahedron"],
    "triangle": ["Triangle"],
    "triangle6": ["Triangle_6", "Tri_6"],
    "tetra10": ["Tetrahedron_10", "Tet_10"],
    "wedge": ["Wedge"],
    "wedge15": ["Wedge_15"],
    "wedge18": ["Wedge_18"],
    "hexahedron": ["Hexahedron"],
    "hexahedron20": ["Hexahedron_20", "Hex_20"],
    "hexahedron24": ["Hexahedron_24", "Hex_24"],
    "hexahedron27": ["Hexahedron_27", "Hex_27"],
    "hexahedron64": ["Hexahedron_64", "Hex_64"],
    "hexahedron125": ["Hexahedron_125", "Hex_125"],
    "hexahedron216": ["Hexahedron_216", "Hex_216"],
    "hexahedron343": ["Hexahedron_343", "Hex_343"],
    "hexahedron512": ["Hexahedron_512", "Hex_512"],
    "hexahedron729": ["Hexahedron_729", "Hex_729"],
    "hexahedron1000": ["Hexahedron_1000", "Hex_100"],
    "hexahedron1331": ["Hexahedron_1331", "Hex_1331"],
}
xdmf_to_meshio_type = {v: k for k, vals in meshio_to_xdmf_type.items() for v in vals}


# Check out
# <https://gitlab.kitware.com/xdmf/xdmf/blob/master/XdmfTopologyType.cpp>
# for the list of indices.
xdmf_idx_to_meshio_type = {
    0x1: "vertex",
    0x2: "line",
    0x4: "triangle",
    0x5: "quad",
    0x6: "tetra",
    0x7: "pyramid",
    0x8: "wedge",
    0x9: "hexahedron",
    0x22: "line3",
    0x23: "quad9",
    0x24: "triangle6",
    0x25: "quad8",
    0x26: "tetra10",
    0x27: "pyramid13",
    0x28: "wedge15",
    0x29: "wedge18",
    0x30: "hexahedron20",
    0x31: "hexahedron24",
    0x32: "hexahedron27",
    0x33: "hexahedron64",
    0x34: "hexahedron125",
    0x35: "hexahedron216",
    0x36: "hexahedron343",
    0x37: "hexahedron512",
    0x38: "hexahedron729",
    0x39: "hexahedron1000",
    0x40: "hexahedron1331",
    # 0x41: 'hexahedron_spectral_64',
    # 0x42: 'hexahedron_spectral_125',
    # 0x43: 'hexahedron_spectral_216',
    # 0x44: 'hexahedron_spectral_343',
    # 0x45: 'hexahedron_spectral_512',
    # 0x46: 'hexahedron_spectral_729',
    # 0x47: 'hexahedron_spectral_1000',
    # 0x48: 'hexahedron_spectral_1331',
}
meshio_type_to_xdmf_index = {v: k for k, v in xdmf_idx_to_meshio_type.items()}


_VERTEX, _LINE, _POLYGON, _POLYHEDRON = 1, 2, 3, 16


def _scan_mixed(data):
    """The elements of a mixed topology as ``(type, first node, nodes or faces)``."""
    # https://xdmf.org/index.php/XDMF_Model_and_Format#Arbitrary
    # https://gitlab.kitware.com/xdmf/xdmf/blob/master/XdmfTopologyType.hpp#L394
    size = len(data)

    def count_at(i):
        if i >= size:
            raise ReadError("XDMF reader: mixed topology ends inside a cell")
        if not 1 <= data[i] <= size:
            raise ReadError(
                f"XDMF reader: mixed topology has a cell of {data[i]} nodes or faces"
            )
        return data[i]

    out = []
    at = 0
    while at < size:
        xdmf_type = data[at]
        if xdmf_type in (_VERTEX, _LINE, _POLYGON):
            # The writers put the node count after the type of these three.
            n = count_at(at + 1)
            first, end = at + 2, at + 2 + n
        elif xdmf_type == _POLYHEDRON:
            n = count_at(at + 1)
            first = end = at + 2
            for _ in range(n):
                end += 1 + count_at(end)
        elif xdmf_type in xdmf_idx_to_meshio_type:
            n = num_nodes_per_cell[xdmf_idx_to_meshio_type[xdmf_type]]
            first, end = at + 1, at + 1 + n
        else:
            raise ReadError(f"XDMF reader: unknown mixed topology index {xdmf_type}")
        if end > size:
            raise ReadError("XDMF reader: mixed topology ends inside a cell")
        out.append((xdmf_type, first, n))
        at = end
    return out


def _polyhedra(data, run):
    """A run of polyhedra by unique node count, in first-seen order: the blocks, and
    the position in the run of each cell."""
    groups = {}
    for k, (_, at, num_faces) in enumerate(run):
        faces = []
        for _ in range(num_faces):
            faces.append(np.array(data[at + 1 : at + 1 + data[at]], dtype=np.int64))
            at += 1 + data[at]
        count = len(np.unique(np.concatenate(faces)))
        groups.setdefault(count, ([], []))
        groups[count][0].append(faces)
        groups[count][1].append(k)
    blocks = [CellBlock(f"polyhedron{n}", cells) for n, (cells, _) in groups.items()]
    return blocks, [k for _, rows in groups.values() for k in rows]


def translate_mixed_cells(data):
    """The cells of a mixed topology, ``(type1, p0, p1, ..., type2, p10, ...)``: one
    block per run of equal types, the number of elements, and the element each cell
    came from (``None`` when the cells are the elements)."""
    flat = np.asarray(data, dtype=np.int64)
    data = flat.tolist()
    elements = _scan_mixed(data)
    cells = []
    parents = []
    start = 0
    while start < len(elements):
        xdmf_type = elements[start][0]
        end = start + 1
        while end < len(elements) and elements[end][0] == xdmf_type:
            end += 1
        run = elements[start:end]
        if xdmf_type in (_VERTEX, _LINE):
            # One of more nodes has no type of its own: the parts it is made of.
            width = 1 if xdmf_type == _VERTEX else 2
            parts = [
                (data[at + i : at + i + width], k)
                for k, (_, at, n) in enumerate(run, start)
                for i in range(n - width + 1)
            ]
            conn = np.array([p for p, _ in parts], dtype=np.int64).reshape(-1, width)
            cells.append(CellBlock("vertex" if width == 1 else "line", conn))
            parents += [k for _, k in parts]
        elif xdmf_type == _POLYHEDRON:
            blocks, rows = _polyhedra(data, run)
            cells += blocks
            parents += [start + k for k in rows]
        elif xdmf_type == _POLYGON:
            rows = [data[at : at + n] for _, at, n in run]
            same = len({len(r) for r in rows}) == 1
            cells.append(
                CellBlock(
                    "polygon",
                    (
                        np.array(rows, dtype=np.int64)
                        if same
                        else [np.array(r, dtype=np.int64) for r in rows]
                    ),
                )
            )
            parents += range(start, end)
        else:
            first = np.array([at for _, at, _ in run])
            index = first[:, None] + np.arange(run[0][2])
            cells.append(CellBlock(xdmf_idx_to_meshio_type[xdmf_type], flat[index]))
            parents += range(start, end)
        start = end
    identity = parents == list(range(len(elements)))
    return cells, len(elements), None if identity else np.array(parents, dtype=np.int64)


def attribute_type(data):
    # <https://xdmf.org/index.php/XDMF_Model_and_Format#Attribute>
    if len(data.shape) == 1 or (len(data.shape) == 2 and data.shape[1] == 1):
        return "Scalar"
    elif len(data.shape) == 2 and data.shape[1] in [2, 3]:
        return "Vector"
    elif (len(data.shape) == 2 and data.shape[1] == 9) or (
        len(data.shape) == 3 and data.shape[1] == 3 and data.shape[2] == 3
    ):
        return "Tensor"
    elif len(data.shape) == 2 and data.shape[1] == 6:
        return "Tensor6"
    # Any other width (and higher ranks) is a Matrix, as the C++ writer says.
    return "Matrix"
