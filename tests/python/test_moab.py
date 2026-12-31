import numpy as np
import pytest

import meshioplusplus

from . import helpers

h5py = pytest.importorskip("h5py")

# One block per type: an H5M file has one element group per type.
_TRI_QUAD = meshioplusplus.Mesh(
    helpers.tri_quad_mesh.points,
    [("triangle", [[0, 1, 5], [0, 5, 6]]), ("quad", [[1, 2, 4, 5]])],
)


@pytest.mark.parametrize(
    "mesh",
    [
        helpers.empty_mesh,
        helpers.line_mesh,
        helpers.tri_mesh,
        helpers.tri_mesh_2d,
        helpers.tet_mesh,
        helpers.quad_mesh,
        _TRI_QUAD,
        helpers.hex_mesh,
        helpers.wedge_mesh,
        helpers.pyramid_mesh,
        helpers.triangle6_mesh,
        helpers.quad8_mesh,
        helpers.tet10_mesh,
        helpers.hex20_mesh,
        helpers.wedge15_mesh,
        helpers.pyramid13_mesh,
        helpers.add_cell_data(_TRI_QUAD, [("a", (), np.float64)]),
        helpers.add_cell_data(helpers.tet_mesh, [("b", (3,), np.int32)]),
    ],
)
def test_io(mesh, tmp_path):
    helpers.write_read(
        tmp_path, meshioplusplus.h5m.write, meshioplusplus.h5m.read, mesh, 1.0e-15
    )


def test_generic_io(tmp_path):
    helpers.generic_io(tmp_path / "test.h5m")
    # With additional, insignificant suffix:
    helpers.generic_io(tmp_path / "test.0.h5m")


def _engines():
    from meshioplusplus import _core
    from meshioplusplus.h5m import _h5m

    out = [("python", _h5m.read, _h5m.write)]
    if getattr(_core, "__has_hdf5__", False):
        out.append(
            (
                "core",
                lambda p: _core.h5m_read(str(p)),
                lambda p, m: _core.h5m_write(str(p), m, True, 4),
            )
        )
    return out


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_cell_data_is_written_per_block(tmp_path, capfd, name, read, write):
    mesh = meshioplusplus.Mesh(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [
            ("triangle", [[0, 1, 2]]),
            ("vertex", [[0]]),
            ("tetra", [[0, 1, 2, 3]]),
        ],
        cell_data={"c": [np.array([1.0]), np.array([2.0]), np.array([3.0])]},
    )
    path = tmp_path / "m.h5m"
    write(path, mesh)
    assert "'vertex'" in capfd.readouterr().err  # named, not a literal '%s'
    with h5py.File(path) as f:
        elements = f["tstt"]["elements"]
        assert elements["Tri3"]["tags"]["c"][()].tolist() == [1.0]
        assert elements["Tet4"]["tags"]["c"][()].tolist() == [3.0]
        assert f["tstt"]["tags"]["c"].attrs["class"] == 2
    back = read(path)
    assert [c.type for c in back.cells] == ["triangle", "tetra"]
    assert [a.tolist() for a in back.cell_data["c"]] == [[1.0], [3.0]]


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_a_tag_one_group_lacks_reads_as_zero(tmp_path, name, read, write):
    path = tmp_path / "m.h5m"
    meshioplusplus.h5m.write(path, _TRI_QUAD)
    with h5py.File(path, "a") as f:
        f["tstt/elements/Quad4"].create_group("tags")["mat"] = np.array([7], np.int32)
    mesh = read(path)
    types = [c.type for c in _TRI_QUAD.cells]
    assert [c.type for c in mesh.cells] == types
    assert [a.tolist() for a in mesh.cell_data["mat"]] == [
        [7] if t == "quad" else [0] * len(c) for t, c in zip(types, mesh.cells)
    ]


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_hex20_is_written_in_moab_order(tmp_path, name, read, write):
    # MOAB's canonical numbering puts the vertical mid-edges (corners 0-4, 1-5,
    # 2-6, 3-7) before the top ring; VTK has them last.
    path = tmp_path / "h.h5m"
    write(path, helpers.hex20_mesh)
    with h5py.File(path) as f:
        row = f["tstt/elements/Hex20/connectivity"][0] - 1
    assert row.tolist() == list(range(12)) + [16, 17, 18, 19, 12, 13, 14, 15]
    back = read(path)
    assert back.cells[0].data.tolist() == helpers.hex20_mesh.cells[0].data.tolist()


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_two_blocks_of_one_type_are_refused(tmp_path, name, read, write):
    mesh = meshioplusplus.Mesh(
        helpers.tri_mesh.points, helpers.tri_mesh.cells + helpers.tri_mesh.cells
    )
    with pytest.raises(meshioplusplus.WriteError, match="merge them"):
        write(tmp_path / "t.h5m", mesh)


def test_engines_agree(tmp_path):
    engines = _engines()
    if len(engines) < 2:
        pytest.skip("the core has no HDF5")
    mesh = helpers.add_cell_data(_TRI_QUAD, [("a", (2,), np.float64)])
    for name, _, write in engines:
        write(tmp_path / f"{name}.h5m", mesh)
    reads = [
        [read(tmp_path / f"{n}.h5m") for n, _, _ in engines] for _, read, _ in engines
    ]
    for a in [m for row in reads for m in row]:
        b = reads[0][0]
        assert [c.type for c in a.cells] == [c.type for c in b.cells]
        for ca, cb in zip(a.cells, b.cells):
            assert ca.data.tolist() == cb.data.tolist()
        assert sorted(a.cell_data) == sorted(b.cell_data)
        for k in a.cell_data:
            for x, y in zip(a.cell_data[k], b.cell_data[k]):
                np.testing.assert_array_equal(x, y)


def _dagmc_file(path):
    """A DAGMC-shaped model in MOAB's set layout: two triangles, each its own
    surface set (one range-compressed, one listed), a volume whose children are
    both surfaces, a group naming the volume ``mat:steel`` and a vertex set; the
    CATEGORY and NAME tags sparse and opaque (32 bytes), GLOBAL_ID dense."""
    mesh = meshioplusplus.Mesh(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]],
        [("triangle", [[0, 1, 2], [1, 3, 2]])],
    )
    meshioplusplus.h5m.write(path, mesh)
    with h5py.File(path, "a") as f:
        tstt = f["tstt"]
        tri0 = int(tstt["elements/Tri3/connectivity"].attrs["start_id"])
        del tstt["sets"]
        sets = tstt.create_group("sets")
        start = int(tstt.attrs["max_id"]) + 1
        surf_a, surf_b, vol, group, vertex = range(start, start + 5)
        contents = [
            tri0,
            1,
            tri0 + 1,
            vol,
            1,
        ]  # range pair; list; group's volume; node 1
        # end indices (inclusive) of contents, children, parents; flags (8: ranges)
        table = [
            [1, -1, -1, 8],
            [2, -1, -1, 2],
            [2, 1, -1, 2],
            [3, 1, -1, 2],
            [4, 1, -1, 2],
        ]
        lst = sets.create_dataset("list", data=np.asarray(table, dtype=np.int64))
        lst.attrs["start_id"] = np.int64(start)
        sets.create_dataset("contents", data=np.asarray(contents, dtype=np.uint64))
        sets.create_dataset("children", data=np.asarray([surf_a, surf_b], np.uint64))
        sets.create_dataset("parents", data=np.zeros(0, np.uint64))
        sets.create_group("tags").create_dataset(
            "GLOBAL_ID", data=np.asarray([10, 11, 1, 7, 3], np.int32)
        )
        opaque = np.dtype("V32")

        def sparse(name, ids, values):
            g = tstt["tags"].create_group(name)
            g.attrs["class"] = np.int32(1)
            g["type"] = opaque
            g.create_dataset("id_list", data=np.asarray(ids, np.uint64))
            g.create_dataset(
                "values",
                data=np.asarray([v.encode().ljust(32, b"\0") for v in values], opaque),
            )

        sparse(
            "CATEGORY",
            [surf_a, surf_b, vol, group, vertex],
            ["Surface", "Surface", "Volume", "Group", "Vertex"],
        )
        sparse("NAME", [group], ["mat:steel"])
        tstt.attrs["max_id"] = np.uint64(vertex)
    return path


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_dagmc_sets_are_regions(tmp_path, name, read, write):
    mesh = read(_dagmc_file(tmp_path / "dagmc.h5m"))
    regions = {r.name: r for r in mesh.regions}
    assert sorted(regions) == [
        "dagmc:surface:10",
        "dagmc:surface:11",
        "dagmc:vertex:3",
        "dagmc:volume:1",
        "mat:steel",
    ]
    assert regions["dagmc:surface:10"].entries.tolist() == [0]
    assert regions["dagmc:surface:11"].entries.tolist() == [1]
    assert (regions["dagmc:surface:11"].dim, regions["dagmc:surface:11"].tag) == (2, 11)
    assert sorted(regions["dagmc:volume:1"].entries.tolist()) == [0, 1]
    assert sorted(regions["mat:steel"].entries.tolist()) == [0, 1]
    assert regions["mat:steel"].tag == 7
    assert regions["dagmc:vertex:3"].kind == "point"
    assert regions["dagmc:vertex:3"].entries.tolist() == [0]


def _model():
    """Two tetrahedral cells sharing a face, as a surface mesh with DAGMC's
    regions and senses, two curves, a vertex, Cubit-style sets and plain ones."""
    Region = meshioplusplus.Region
    faces = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3], [1, 2, 4], [2, 3, 4]]
    faces.append([3, 1, 4])
    return meshioplusplus.Mesh(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]],
        [("line", [[0, 1], [1, 2], [2, 0]]), ("triangle", faces)],
        regions=[
            Region("dagmc:vertex:1", "point", [0], dim=0, tag=1),
            Region("dagmc:curve:1", "cell", [0, 1, 2], dim=1, tag=1),
            Region("dagmc:curve:2", "cell", [1], dim=1, tag=2),
            Region("dagmc:surface:2", "cell", [6], dim=2, tag=2),
            Region("dagmc:surface:10", "cell", [3, 4, 5], dim=2, tag=10),
            Region("dagmc:surface:3", "cell", [7, 8, 9], dim=2, tag=3),
            Region("dagmc:volume:1", "cell", [3, 4, 5, 6], dim=3, tag=1),
            Region("dagmc:volume:2", "cell", [6, 7, 8, 9], dim=3, tag=2),
            Region("mat:fuel", "cell", [3, 4, 5, 6], tag=1),
            Region("boundary:Vacuum", "cell", [7, 8, 9], tag=2),
            Region("material_set:5", "cell", [3, 5], tag=5),
            Region("neumann_set:6", "cell", [4], tag=6),
            Region("dirichlet_set:7", "point", [0, 2], tag=7),
            Region("A", "cell", [3, 5]),
            Region("A/b", "cell", [3]),
            Region("probe " + "\u00f1" * 40, "point", [1, 2, 3], tag=4),
            Region("nothing", "cell", []),
        ],
        field_data={
            "dagmc:surface_sense": [[2, 1, 2], [3, 2, -1], [10, 1, -1]],
            "dagmc:group_members": [[1, 3, 1], [2, 2, 3]],
        },
    )


def _region_rows(mesh):
    return sorted(
        (r.name, r.kind, r.dim, r.tag, np.asarray(r.entries).tolist())
        for r in mesh.regions
    )


def _field_rows(mesh):
    return {k: np.asarray(v).tolist() for k, v in mesh.field_data.items()}


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_regions_are_written_as_sets(tmp_path, name, read, write):
    mesh = _model()
    path = tmp_path / "model.h5m"
    write(path, mesh)
    back = read(path)
    assert _region_rows(back) == _region_rows(mesh)
    assert _field_rows(back) == _field_rows(mesh)
    with h5py.File(path) as f:
        tstt = f["tstt"]
        start = int(tstt["sets/list"].attrs["start_id"])
        table = tstt["sets/list"][()]
        assert int(tstt.attrs["max_id"]) == start + len(table) - 1
        ids = tstt["sets/tags/GLOBAL_ID"][()].tolist()
        # DAGMC numbers the geometry in file order: by dimension, then by id.
        assert ids[:8] == [1, 1, 2, 2, 3, 10, 1, 2]
        handle = {
            (d, i): start + k
            for k, (d, i) in enumerate(zip([0, 1, 1, 2, 2, 2, 3, 3], ids))
        }

        def column(which, handle):
            data = tstt[f"sets/{['contents', 'children', 'parents'][which]}"][()]
            k = handle - start
            lo = table[k - 1, which] + 1 if k else 0
            return data[lo : table[k, which] + 1].tolist()

        assert column(1, handle[3, 1]) == [handle[2, 2], handle[2, 10]]
        assert column(2, handle[2, 2]) == [handle[3, 1], handle[3, 2]]
        assert column(1, handle[2, 10]) == [handle[1, 1], handle[1, 2]]
        assert column(1, handle[1, 1]) == [handle[0, 1]]
        # A volume's triangles are its surfaces'; a group holds sets.
        assert column(0, handle[3, 1]) == []
        named = tstt["tags/NAME"]
        text = [bytes(v).rstrip(b"\0").decode() for v in named["values"][()]]
        fuel = int(named["id_list"][text.index("mat:fuel")])
        assert column(0, fuel) == [handle[3, 1]]
        nested = int(named["id_list"][text.index("A/b")])
        assert column(2, nested) == [int(named["id_list"][text.index("A")])]
        assert max(map(len, (t.encode() for t in text))) <= 31
        sense = tstt["tags/GEOM_SENSE_2"]
        assert int(sense.attrs["is_handle"]) == 1
        sides = dict(zip(sense["id_list"][()].tolist(), sense["values"][()].tolist()))
        assert sides[handle[2, 2]] == [handle[3, 1], handle[3, 2]]
        assert sides[handle[2, 3]] == [handle[3, 2], 0]
        # DAGMC reads the history, and only as variable-length strings.
        assert h5py.check_string_dtype(tstt["history"].dtype).length is None


def test_engines_write_the_same_sets(tmp_path):
    engines = _engines()
    if len(engines) < 2:
        pytest.skip("only one engine")
    dumps = []
    for i, (_, _, write) in enumerate(engines):
        write(tmp_path / f"{i}.h5m", _model())
        out = {}

        def visit(key, item):
            attrs = {k: np.asarray(v).tolist() for k, v in item.attrs.items()}
            data = item[()] if isinstance(item, h5py.Dataset) else None
            if key != "history":
                out[key] = (
                    attrs,
                    None if data is None else (data.dtype, data.tolist()),
                )

        with h5py.File(tmp_path / f"{i}.h5m") as f:
            f["tstt"].visititems(visit)
        dumps.append(out)
    assert dumps[0] == dumps[1]


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
def test_group_members_are_worked_out(tmp_path, capfd, name, read, write):
    """Without field data, a group holds the volumes that make up its cells, less
    those the others enclose."""
    Region = meshioplusplus.Region
    mesh = _model()
    mesh.field_data = {}
    # A volume inside another: its surface bounds both.
    mesh.regions = [
        Region("dagmc:surface:1", "cell", [3, 4, 5, 6], dim=2, tag=1),
        Region("dagmc:surface:2", "cell", [7, 8, 9], dim=2, tag=2),
        Region("dagmc:volume:1", "cell", [3, 4, 5, 6], dim=3, tag=1),
        Region("dagmc:volume:2", "cell", [3, 4, 5, 6, 7, 8, 9], dim=3, tag=2),
        Region("mat:shell", "cell", [3, 4, 5, 6, 7, 8, 9], tag=8),
        Region("wall", "side", [[3, 0]]),
    ]
    path = tmp_path / "nested.h5m"
    write(path, mesh)
    err = capfd.readouterr()
    said = " ".join((err.out + err.err).split())
    assert "group 'mat:shell' is written without the volumes" in said
    assert "side region 'wall' dropped" in said
    assert "without surface senses" in said
    back = read(path)
    assert _field_rows(back) == {"dagmc:group_members": [[8, 3, 2]]}
    assert _region_rows(back) == [r for r in _region_rows(mesh) if r[1] != "side"]


@pytest.mark.parametrize("name, read, write", _engines(), ids=lambda v: str(v)[:6])
@pytest.mark.parametrize("layout", ["dense", "dimension only"])
def test_other_layouts_of_the_set_tags(tmp_path, name, read, write, layout):
    """Cubit's exporter writes the set tags as dense columns, and some meshers
    give the dimension without the category."""
    path = tmp_path / "model.h5m"
    write(path, _model())
    with h5py.File(path, "a") as f:
        tstt = f["tstt"]
        if layout == "dimension only":
            del tstt["tags/CATEGORY"]
        else:
            start = int(tstt["sets/list"].attrs["start_id"])
            for tag, blank in (("CATEGORY", b""), ("NAME", b""), ("MATERIAL_SET", -1)):
                ids = tstt[f"tags/{tag}/id_list"][()] - start
                values = tstt[f"tags/{tag}/values"][()]
                column = np.full(len(tstt["sets/list"]), blank, dtype=values.dtype)
                column[ids] = values
                tstt[f"sets/tags/{tag}"] = column
                del tstt[f"tags/{tag}/id_list"], tstt[f"tags/{tag}/values"]
    want = _model()
    back = read(path)
    if layout == "dense":
        assert _region_rows(back) == _region_rows(want)
        assert _field_rows(back) == _field_rows(want)
    else:  # the groups have no dimension, so they are plain names here
        geometry = [r for r in _region_rows(want) if r[0].startswith("dagmc:")]
        assert [r for r in _region_rows(back) if r[0].startswith("dagmc:")] == geometry
