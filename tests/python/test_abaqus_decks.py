"""Input decks without parts, as people write them, in both engines."""

import io

import numpy as np
import pytest

import meshioplusplus as mio
from meshioplusplus.abaqus import _abaqus

NODES = (
    "*NODE\n1,0,0,0\n2,1,0,0\n3,1,1,0\n4,0,1,0\n5,0,0,1\n6,1,0,1\n7,1,1,1\n8,0,1,1\n"
)
TRIS = "*ELEMENT, TYPE=S3\n1,1,2,3\n2,1,3,4\n"
QUADS = "*ELEMENT, TYPE=S4R, ELSET=quads\n10,5,6,7,8\n"


@pytest.fixture(params=["core", "python"])
def read(request, monkeypatch, tmp_path):
    monkeypatch.setenv("MESHIOPLUSPLUS_STRICT_CORE", "1")
    reader = mio.abaqus.read if request.param == "core" else _abaqus.read

    def run(deck):
        path = tmp_path / "deck.inp"
        path.write_bytes(deck.encode())
        return reader(path)

    return run


def _sets(mesh):
    points = {k: np.asarray(v).tolist() for k, v in mesh.point_sets.items()}
    cells = {k: [np.asarray(b).tolist() for b in v] for k, v in mesh.cell_sets.items()}
    return points, cells


def test_comments_may_stand_between_data_lines(read):
    mesh = read(
        "*NODE\n1,0,0,0\n** half way\n2,1,0,0\n3,1,1,0\n4,0,1,0\n"
        "*ELEMENT, TYPE=S3\n1,1,2,3\n**\n2,1,3,4\n"
        "*NSET, NSET=n\n1,\n** more\n4\n"
    )
    assert len(mesh.points) == 4
    assert mesh.cells[0].data.tolist() == [[0, 1, 2], [0, 2, 3]]
    assert _sets(mesh)[0] == {"n": [0, 3]}


@pytest.mark.parametrize(
    "cards, points, cells",
    [
        # The set of an *ELEMENT card is its own block, whichever block that is.
        ("", {}, {"quads": [[], [0]]}),
        # A name used again, in any case, adds to the set.
        (
            "*ELSET, ELSET=quads\n1\n*ELSET, ELSET=QUADS\n2, 10\n",
            {},
            {"quads": [[0, 1], [0]]},
        ),
        ("*NSET, NSET=n\n3, 1\n*NSET, NSET=N\n1, 4\n", {"n": [0, 2, 3]}, None),
        # Sets of sets, and ids beside names.
        ("*ELSET, ELSET=b\n1, quads\n", {}, {"b": [[0], [0]], "quads": [[], [0]]}),
        ("*NSET, NSET=m\nk\n*NSET, NSET=k\n2\n", {"m": [1], "k": [1]}, None),
        ("*ELSET, ELSET=quads\nquads, 1\n", {}, {"quads": [[0], [0]]}),
        # The nodes of an element set.
        ("*NSET, NSET=n, ELSET=Quads\n", {"n": [4, 5, 6, 7]}, None),
        ("*NSET, NSET=g, GENERATE\n2, 8, 3\n", {"g": [1, 4, 7]}, None),
        # An id the deck does not define is left out.
        ("*NSET, NSET=n\n1, 77\n", {"n": [0]}, None),
    ],
)
def test_sets(read, cards, points, cells):
    got_points, got_cells = _sets(read(NODES + TRIS + QUADS + cards))
    assert got_points == points
    assert got_cells == (cells or {"quads": [[], [0]]})


def test_nodes_of_a_card_form_a_set_and_may_be_cylindrical(read):
    # The example of Abaqus' manual: R, theta in degrees, Z.
    mesh = read("*NODE, NSET=DISC, SYSTEM=C\n1, 10., 20., 5\n2, 1.D0, 90\n")
    angle = np.deg2rad(20.0)
    expected = [[10 * np.cos(angle), 10 * np.sin(angle), 5], [0, 1, 0]]
    assert np.allclose(mesh.points, expected, atol=1e-15)
    assert _sets(mesh)[0] == {"DISC": [0, 1]}


def test_a_surface_names_elements_and_sets(read):
    mesh = read(
        NODES + TRIS + QUADS + "*SURFACE, NAME=s, TYPE=ELEMENT\n"
        "Quads, S2\n1, S1\n1, SPOS\n2, SNEG\n99, S1\n"
    )
    (side,) = [r for r in mesh.regions if r.kind == "side"]
    assert side.entries.tolist() == [[0, 0], [1, 1], [2, 1]]


@pytest.mark.parametrize(
    "deck, match",
    [
        ("*NODE, SYSTEM=S\n1, 1., 20., 5\n", "SYSTEM=S"),
        ("*SYSTEM\n1., 0., 0.\n" + NODES, "SYSTEM"),
        (NODES + TRIS + "*ELSET, ELSET=a\nb\n*ELSET, ELSET=b\na\n", "cycle"),
        (NODES + TRIS + "*ELSET, ELSET=a\nzz\n", "unknown ELSET 'zz'"),
        (NODES + "*ELEMENT, TYPE=S3\n1,1,2,77\n", "unknown node id"),
        (NODES + "*ELEMENT, TYPE=S3\n1,1,2\n", "bad element data"),
        (NODES + "*ELEMENT, TYPE=XYZ\n1,1,2\n", "not supported: XYZ"),
        (NODES + TRIS + "*ELSET\n1\n", "ELSET without a name"),
    ],
)
def test_refusals(read, deck, match):
    with pytest.raises(mio.ReadError, match=match):
        read(deck)


@pytest.mark.parametrize("parts", [False, True])
def test_sets_of_sets_do_not_double_without_end(read, parts):
    # Each set names the one before twice: 2^30 members if repeats were kept.
    sets = "*NSET, NSET=s0\n1, 2\n" + "".join(
        f"*NSET, NSET=s{k}\ns{k - 1}, s{k - 1}\n" for k in range(1, 31)
    )
    body = NODES + sets
    mesh = read(f"*PART, NAME=p\n{body}*END PART\n" if parts else body)
    assert _sets(mesh)[0]["p/s30" if parts else "s30"] == [0, 1]


@pytest.mark.parametrize("module", [mio.abaqus, _abaqus], ids=["core", "python"])
def test_a_set_over_two_blocks_survives_a_rewrite(read, tmp_path, module):
    mesh = mio.Mesh(
        np.random.default_rng(0).random((7, 3)),
        [("triangle", [[0, 1, 2], [1, 2, 3]]), ("quad", [[3, 4, 5, 6]])],
        cell_sets={"all": [np.array([0, 1]), np.array([0])]},
    )
    path = tmp_path / "a.inp"
    module.write(path, mesh)
    assert _sets(read(path.read_text()))[1] == {"all": [[0, 1], [0]]}


def test_a_stream_is_read():
    mesh = _abaqus.read_buffer(io.StringIO(NODES + TRIS))
    assert len(mesh.cells[0].data) == 2
