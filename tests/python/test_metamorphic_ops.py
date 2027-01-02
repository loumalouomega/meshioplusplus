"""Metamorphic relations over every operation (roadmap 3.26).

``metamorphic_spec.py`` says what each operation is held to and why; this runs it:

* moving a mesh and then operating on it gives what operating and then moving does;
* the order points and cells are stored in does not change what is integrated;
* what undoes itself, or is done already, changes nothing.

A public name with no relation here is exempt by name, with a reason.
"""

import numpy as np
import pytest

import meshioplusplus

from . import metamorphic_check as check
from . import metamorphic_spec as spec

# doc/reference/exceptions.md: what an operation raises when its backend is not built
_ABSENT = (NotImplementedError, ImportError)


@pytest.mark.parametrize("name", sorted(spec.RELATIONS))
def test_moves_with_the_mesh(name):
    try:
        wrong = check.check(name)
    except _ABSENT as exc:
        pytest.skip(str(exc).splitlines()[0])
    assert not wrong, "\n".join(wrong)


def test_a_narrower_relation_says_why():
    for name, rel in spec.RELATIONS.items():
        assert rel.why or tuple(rel.motions) == spec.FREE, name


def test_every_public_function_has_a_relation_or_a_reason():
    left = []
    for name in meshioplusplus.__all__:
        value = getattr(meshioplusplus, name)
        if not callable(value) or isinstance(value, type):
            continue
        exempt = (
            name in spec.EXEMPT
            or name.startswith(tuple(spec.EXEMPT_PREFIXES))
            or name.endswith(tuple(spec.EXEMPT_SUFFIXES))
        )
        if name in spec.RELATIONS:
            assert name not in spec.EXEMPT, name
        elif not exempt:
            left.append(name)
    assert not left, (
        f"{left}: add a relation to tests/python/metamorphic_spec.py, or a reason "
        "to its EXEMPT"
    )
    public = set(meshioplusplus.__all__)
    assert set(spec.RELATIONS) | set(spec.EXEMPT) <= public


def test_the_checker_sees_a_hidden_length():
    """An operation with an absolute tolerance, and one that forgets to turn a
    vector, both fail."""
    spec.RELATIONS["bad tolerance"] = spec.Rel(
        lambda m, T: meshioplusplus.clean(m, weld=True, atol=1e-2)
    )
    spec.RELATIONS["bad vector"] = spec.Rel(
        lambda m, T: meshioplusplus.Mesh(
            m.points, m.cells, point_data={"v": spec.make("tet").point_data["v"]}
        )
    )
    try:
        assert any("[shrink]" in line for line in check.check("bad tolerance"))
        wrong = check.check("bad vector")
        assert wrong and all(line.startswith("[turn] v") for line in wrong)
    finally:
        del spec.RELATIONS["bad tolerance"], spec.RELATIONS["bad vector"]


# --------------------------------------------------------------------------- #
# The order of points and cells
# --------------------------------------------------------------------------- #


def _spectrum(mesh):
    out = meshioplusplus.laplacian_eigenmodes(mesh, 6, return_report=True)[1]
    return out["eigenvalues"]


_INTEGRATED = {
    "compute_stats": ("mixed", meshioplusplus.compute_stats),
    "compute_quality": ("mixed", meshioplusplus.compute_quality),
    "mass_properties": ("mixed", lambda m: meshioplusplus.mass_properties(m)["total"]),
    "data_integrate": (
        "tet",
        lambda m: meshioplusplus.data_integrate(m, ["c"]),
    ),
    "check_conformity": (
        "tet",
        lambda m: meshioplusplus.check_conformity(m, return_report=True)[1],
    ),
    "laplacian_eigenmodes": ("shell", _spectrum),
    "hausdorff_distance": (
        "shell",
        lambda m: meshioplusplus.hausdorff_distance(
            m, meshioplusplus.icosa_sphere(1.0, 2)
        )["distance"],
    ),
    "surface_watertight_check": (
        "shell",
        meshioplusplus.surface_watertight_check,
    ),
    "convex_hull": (
        "shell",
        lambda m: meshioplusplus.convex_hull(m.points, return_report=True)[1],
    ),
    "error estimate": (
        "tet",
        lambda m: meshioplusplus.estimate_error(m, "f", return_report=True)[1],
    ),
}


def _shuffled(mesh, seed=2):
    """``mesh`` with its points, and the cells of each block, in another order."""
    rng = np.random.default_rng(seed)
    n = len(mesh.points)
    order = rng.permutation(n)
    new = np.empty(n, dtype=np.int64)
    new[order] = np.arange(n)
    cells, orders = [], []
    for block in mesh.cells:
        q = rng.permutation(len(block.data))
        orders.append(q)
        if block.type.startswith("polyhedron"):
            data = [
                [[int(new[p]) for p in face] for face in block.data[int(c)]] for c in q
            ]
        else:
            data = new[np.asarray(block.data)][q]
        cells.append((block.type, data))
    return meshioplusplus.Mesh(
        np.asarray(mesh.points)[order],
        cells,
        point_data={k: np.asarray(v)[order] for k, v in mesh.point_data.items()},
        cell_data={
            k: [np.asarray(b)[q] for b, q in zip(v, orders)]
            for k, v in mesh.cell_data.items()
        },
    )


@pytest.mark.parametrize("name", sorted(_INTEGRATED))
def test_order_of_storage_does_not_matter(name):
    on, run = _INTEGRATED[name]
    mesh = spec.make(on).copy()
    mesh.regions = []
    still = spec.Similarity()
    skip = {
        "cell_arrays",
        "worst_cell",
        "worst_index",
        "worst_point_a",
        "worst_point_b",
    }
    wrong = check.compare(run(mesh), run(_shuffled(mesh)), still, {}, skip, tol=1e-9)
    if name == "laplacian_eigenmodes":  # an iteration, stopped at its tolerance
        wrong = check.compare(
            run(mesh), run(_shuffled(mesh)), still, {}, skip, tol=1e-6
        )
    assert not wrong, "\n".join(wrong)


# --------------------------------------------------------------------------- #
# Idempotence and inverses
# --------------------------------------------------------------------------- #


def _undone(mesh):
    """Green closure removed from a refined mesh, and removed from that again."""
    fine = meshioplusplus.refine(
        mesh, cells=[3, 40], record_hierarchy=True, record_levels=True
    )
    once = meshioplusplus.undo_green(fine)
    assert len(mesh.cells[0].data) < len(once.cells[0].data) < len(fine.cells[0].data)
    return once, meshioplusplus.undo_green(once)


def _twice(run):
    return lambda m: (run(m), run(run(m)))


_mirror = lambda m: meshioplusplus.mirror(  # noqa: E731
    m, origin=(0.3, 0.1, 0.2), normal=(1.0, 0.2, 0.1), reflect_vector_data=True
)

_IDENTITIES = {
    # done already: doing it again changes nothing
    "clean": ("tet", _twice(lambda m: meshioplusplus.clean(m, weld=True))),
    "repair": ("shell", _twice(meshioplusplus.repair)),
    "fix_cell_orientation": ("mixed", _twice(meshioplusplus.fix_cell_orientation)),
    "convert_cells": (
        "hex",
        _twice(lambda m: meshioplusplus.convert_cells(m, "simplexify")),
    ),
    "split_non_manifold": ("shell", _twice(meshioplusplus.split_non_manifold)),
    # its own inverse, or undone by another
    "flip_normals": (
        "shell",
        lambda m: (m, meshioplusplus.flip_normals(meshioplusplus.flip_normals(m))),
    ),
    "undo_green": ("tet", _undone),
    "mirror": ("tet", lambda m: (m, _mirror(_mirror(m)))),
    "data_rename": (
        "tet",
        lambda m: (
            m,
            meshioplusplus.data_rename(
                meshioplusplus.data_rename(m, "point", "f", "k"), "point", "k", "f"
            ),
        ),
    ),
    "convert_cells back": (
        "tet",
        lambda m: (
            m,
            meshioplusplus.convert_cells(
                meshioplusplus.convert_cells(m, "elevate"), "linearize"
            ),
        ),
    ),
}


@pytest.mark.parametrize("name", sorted(_IDENTITIES))
def test_identity(name):
    on, run = _IDENTITIES[name]
    expected, got = run(spec.make(on).copy())
    wrong = check.compare(expected, got, spec.Similarity(), {}, tol=1e-12)
    assert not wrong, "\n".join(wrong)
