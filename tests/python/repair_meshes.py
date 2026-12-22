"""The defective meshes the repair family's tests share, each with one known defect.

``tests/cpp/repair_fixtures.hpp`` builds the same ones, T1 to T18.
"""

import numpy as np

import meshioplusplus as mio

CUBE_POINTS = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ],
    dtype=float,
)
#: Two triangles a side, facing out: bottom, top, front (y = 0), right, back, left.
CUBE_TRIANGLES = np.array(
    [
        [0, 2, 1],
        [0, 3, 2],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [1, 2, 6],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
    ]
)


def triangles(points, cells):
    return mio.Mesh(
        np.asarray(points, float), [("triangle", np.asarray(cells, np.int64))]
    )


def _joined(*parts):
    """One mesh of ``(points, cells)`` parts, each on points of its own."""
    points, cells, base = [], [], 0
    for pts, tri in parts:
        points.append(np.asarray(pts, float))
        cells.append(np.asarray(tri) + base)
        base += len(pts)
    return triangles(np.concatenate(points), np.concatenate(cells))


def cube():
    """T1: the unit cube, closed: 8 points, 18 edges, 12 triangles."""
    return triangles(CUBE_POINTS, CUBE_TRIANGLES)


def exploded(mesh):
    """Every triangle on three points of its own, as an STL file has it."""
    cells = mesh.cells[0].data
    return triangles(
        mesh.points[cells].reshape(-1, 3), np.arange(cells.size).reshape(-1, 3)
    )


def cube_soup():
    """T2: T1 as an STL soup: 36 points on 8 places."""
    return exploded(cube())


def jittered_soup():
    """T3: T2 with every coordinate moved by up to 1e-10."""
    out = cube_soup()
    noise = np.random.default_rng(7).uniform(-1e-10, 1e-10, out.points.shape)
    return triangles(out.points + noise, out.cells[0].data)


def open_box():
    """T4: T1 without its top: one square hole."""
    return triangles(CUBE_POINTS, np.delete(CUBE_TRIANGLES, [2, 3], axis=0))


def cut_sphere():
    """T5: a unit icosphere without its polar cap."""
    sphere = mio.icosa_sphere(1.0, 3)
    cells = sphere.cells[0].data
    keep = sphere.points[cells][:, :, 2].mean(axis=1) < 0.8
    return triangles(sphere.points, cells[keep])


def flipped_triangle():
    """T6: T1 with its first triangle turned."""
    cells = CUBE_TRIANGLES.copy()
    cells[0] = cells[0][[0, 2, 1]]
    return triangles(CUBE_POINTS, cells)


def inside_out_cube():
    """T7: T1 inside out."""
    return triangles(CUBE_POINTS, CUBE_TRIANGLES[:, [0, 2, 1]])


def nested_spheres(cavity_inward=False):
    """T8: spheres of radius 2 and 1 about one centre, the inner one facing outward
    (the defect) or inward, as a cavity's wall should."""
    outer, inner = mio.icosa_sphere(2.0, 3), mio.icosa_sphere(1.0, 3)
    cells = inner.cells[0].data
    if cavity_inward:
        cells = cells[:, [0, 2, 1]]
    return _joined((outer.points, outer.cells[0].data), (inner.points, cells))


def touching_cubes():
    """T9: two unit cubes that share one vertex."""
    cells = CUBE_TRIANGLES + 7  # the second cube's corner k is point k + 7 ...
    cells[CUBE_TRIANGLES == 0] = 6  # ... but for corner 0, the first one's corner 6
    return triangles(
        np.concatenate([CUBE_POINTS, CUBE_POINTS[1:] + 1.0]),
        np.concatenate([CUBE_TRIANGLES, cells]),
    )


def fin():
    """T10a: three triangles on one edge."""
    return triangles(
        [[0, 0, 0], [1, 0, 0], [0.5, 1, 0], [0.5, -1, 0], [0.5, 0, 1]],
        [[0, 1, 2], [1, 0, 3], [0, 1, 4]],
    )


def tetrahedra_on_an_edge():
    """T10b: the surfaces of two tetrahedra that share one edge."""

    def faces(a, b, c, d):
        return [[a, c, b], [a, b, d], [b, c, d], [c, a, d]]

    return triangles(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, -1, 0], [0, 0, -1]],
        faces(0, 1, 2, 3) + faces(0, 1, 4, 5),
    )


def t_junction():
    """T11: a triangle on the edge from (0, 0) to (2, 0), and two below it that meet
    at (1, 0)."""
    return triangles(
        [[0, 0, 0], [2, 0, 0], [1, 1, 0], [1, 0, 0], [1, -1, 0]],
        [[0, 1, 2], [0, 4, 3], [3, 4, 1]],
    )


def needle_and_cap():
    """T12: a flat patch with one needle (short edge 1/256) and one cap (height 1/1024)."""
    return triangles(
        [
            [0, 0, 0],
            [1, 0, 0],
            [0.5, 1 / 1024, 0],
            [0.5, 1, 0],
            [0.5, -1, 0],
            [2, 0, 0],
            [2, 1 / 256, 0],
        ],
        [[0, 1, 2], [1, 3, 2], [3, 0, 2], [1, 0, 4], [1, 5, 6], [1, 6, 3], [5, 1, 4]],
    )


def overlapping_cubes():
    """T13: two unit cubes, one moved by half a side along each axis."""
    return _joined((CUBE_POINTS, CUBE_TRIANGLES), (CUBE_POINTS + 0.5, CUBE_TRIANGLES))


def _quad_split(nodes):
    """Two triangles for each square of a grid of node ids."""
    a, b, c, d = nodes[:-1, :-1], nodes[1:, :-1], nodes[1:, 1:], nodes[:-1, 1:]
    return np.stack([np.stack([a, b, c], -1), np.stack([a, c, d], -1)], 2).reshape(
        -1, 3
    )


def torus(around=24, tube=12):
    """T14: a torus of radii 1 and 0.25: Euler characteristic 0, genus 1."""
    u, v = np.meshgrid(
        2 * np.pi * np.arange(around) / around,
        2 * np.pi * np.arange(tube) / tube,
        indexing="ij",
    )
    r = 1 + 0.25 * np.cos(v)
    points = np.stack([r * np.cos(u), r * np.sin(u), 0.25 * np.sin(v)], -1)
    nodes = np.arange(around * tube).reshape(around, tube)
    nodes = np.pad(nodes, ((0, 1), (0, 1)), mode="wrap")
    return triangles(points.reshape(-1, 3), _quad_split(nodes))


def open_grid(n=4):
    """T15: a flat grid of ``n`` x ``n`` squares, two triangles each."""
    y, x = np.meshgrid(np.arange(n + 1.0), np.arange(n + 1.0), indexing="ij")
    points = np.stack([x, y, np.zeros_like(x)], -1).reshape(-1, 3)
    nodes = np.arange((n + 1) ** 2).reshape(n + 1, n + 1)
    return triangles(points, _quad_split(nodes.T))


_SOLIDS = {
    "tetra": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
    "pyramid": [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, 1]],
    "wedge": [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1]],
    "hexahedron": CUBE_POINTS,
}
_SOLIDS["tetra10"] = _SOLIDS["tetra"] + [
    [0.5, 0, 0],
    [0.5, 0.5, 0],
    [0, 0.5, 0],
    [0, 0, 0.5],
    [0.5, 0, 0.5],
    [0, 0.5, 0.5],
]
SOLID_TYPES = ("tetra", "tetra10", "pyramid", "wedge", "hexahedron")


def solid(cell_type, mirrored=True):
    """T16: one cell reflected across x = 0 without renumbering its nodes, or, with
    ``mirrored=False``, as it should be."""
    points = np.array(_SOLIDS[cell_type], float)
    if mirrored:
        points[:, 0] = -points[:, 0]
    return mio.Mesh(points, [(cell_type, np.arange(len(points))[None])])


def tangled_hexahedron():
    """T17: a hexahedron with one corner pushed through to the far side."""
    points = CUBE_POINTS.copy()
    points[6] = -0.5
    return mio.Mesh(points, [("hexahedron", np.arange(8)[None])])


def mixed():
    """T18: the unit cube as 12 tetrahedra round its centre, its 12 boundary triangles
    and 4 lines, with point data, cell data and one region of each kind."""
    points = np.concatenate([CUBE_POINTS, [[0.5, 0.5, 0.5]]])
    tets = np.column_stack([CUBE_TRIANGLES[:, [0, 2, 1]], np.full(12, 8)])
    return mio.Mesh(
        points,
        [
            ("tetra", tets),
            ("triangle", CUBE_TRIANGLES),
            ("line", np.array([[0, 4], [1, 5], [2, 6], [3, 7]])),
        ],
        point_data={"temperature": points @ [1.0, 2.0, 4.0]},
        cell_data={"tag": [np.arange(12), np.arange(12, 24), np.arange(24, 28)]},
        regions=[
            mio.Region("top", "point", np.array([4, 5, 6, 7]), tag=1),
            mio.Region("walls", "cell", np.array([12, 13, 14, 15]), dim=2, tag=2),
            mio.Region("inlet", "side", np.array([[0, 3], [1, 3]]), dim=2, tag=3),
        ],
    )


#: Every fixture by its number in the C++ header.
ALL = {
    "t01": cube,
    "t02": cube_soup,
    "t03": jittered_soup,
    "t04": open_box,
    "t05": cut_sphere,
    "t06": flipped_triangle,
    "t07": inside_out_cube,
    "t08": nested_spheres,
    "t09": touching_cubes,
    "t10a": fin,
    "t10b": tetrahedra_on_an_edge,
    "t11": t_junction,
    "t12": needle_and_cap,
    "t13": overlapping_cubes,
    "t14": torus,
    "t15": open_grid,
    "t16": lambda: solid("wedge"),
    "t17": tangled_hexahedron,
    "t18": mixed,
}
