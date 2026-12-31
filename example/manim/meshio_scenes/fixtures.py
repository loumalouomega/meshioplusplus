"""Every mesh of the episodes: built from primitives or read from ``example/data``.

Nothing is downloaded, and nothing is random without a seed.
"""

import functools

import numpy as np

import meshioplusplus as mio

from .storyboard import ROOT

DATA = ROOT.parent / "data"


def plate(n=5, cell_type="triangle"):
    """A flat disk."""
    return mio.disk(1.0, n, cell_type=cell_type)


def wave(points, phase=0.0):
    """A smooth scalar field, for colouring."""
    x, y = np.asarray(points)[:, 0], np.asarray(points)[:, 1]
    return np.sin(3 * x + phase) * np.cos(2 * y - 0.5 * phase)


@functools.lru_cache(None)
def hook(faces=2500):
    """The hook's skin, decimated so that one path per face is practical."""
    skin = mio.extract_surface(mio.read(DATA / "hook.mdpa"))
    return mio.decimate(skin, target_faces=faces)


@functools.lru_cache(None)
def bunny():
    """The bunny as it is in the file: for the raster path."""
    return mio.read(DATA / "Bunny.stl")


def midpoint_start(coarse, fine):
    """``fine`` as it was before its points moved: every new point in the middle of
    the edge it splits. For ``subdivide_surface(coarse)`` of one level, whose three
    corner children of a triangle are ``(a, ab, ca)``, ``(b, bc, ab)``, ``(c, ca, bc)``.
    """
    corners = coarse.cells[0].data
    children = fine.cells[0].data.reshape(len(corners), 4, 3)
    out = fine.copy()
    out.points[: len(coarse.points)] = coarse.points
    for k in range(3):
        a, b = corners[:, k], corners[:, (k + 1) % 3]
        middle = (coarse.points[a] + coarse.points[b]) / 2
        out.points[children[:, k, 1]] = middle
    return out


def rough_disk(n=5, amount=0.35, seed=7):
    """A disk whose inner points were moved at random."""
    mesh = plate(n)
    radius = np.linalg.norm(mesh.points, axis=1)
    inner = radius < 1 - 1e-9
    moves = np.random.default_rng(seed).uniform(-1, 1, mesh.points.shape) / n
    mesh.points[inner] += amount * moves[inner]
    mesh.points[:, 2:] = 0.0
    return mesh


def quality(mesh, name="scaled_jacobian"):
    """One quality value per cell."""
    data = mio.attach_quality(mesh).cell_data[f"quality:{name}"]
    return np.concatenate([np.ravel(block) for block in data])


def ripples(folder, steps=16):
    """A wave running over a plate, as a series of files."""
    mesh = plate(8)
    radius = np.linalg.norm(mesh.points, axis=1)
    paths = []
    for step in range(steps):
        time = step / (steps - 1)
        out = mesh.copy()
        front = radius - 1.6 * time
        out.point_data["height"] = np.cos(9 * front) * np.exp(-6 * front**2)
        out.points = np.c_[mesh.points[:, :2], np.zeros(len(mesh.points))]
        paths.append(str(folder / f"ripple_{step:03d}.vtu"))
        out.write(paths[-1])
    return mio.TimeSeries(paths, times=np.linspace(0, 1, steps))


@functools.lru_cache(None)
def cad_model():
    """A capped cylinder as trimmed NURBS faces (Kratos CAD JSON)."""
    path = ROOT.parent.parent / "tests/python/meshes/cad_json"
    return mio.read(path / "capped_cylinder.cad.json")


def reference_cell(cell_type):
    """One cell in its reference coordinates, centred on its corners' middle."""
    mesh = mio.reference_cells([cell_type])
    mesh.points = mesh.points - (mesh.points.max(axis=0) + mesh.points.min(axis=0)) / 2
    return mesh
