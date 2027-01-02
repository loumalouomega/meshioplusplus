"""``tools/compare_digests.py`` on hand-made runs."""

import importlib.util
import pathlib
import struct
import zlib

_PATH = pathlib.Path(__file__).parents[2] / "tools" / "compare_digests.py"
_spec = importlib.util.spec_from_file_location("compare_digests", _PATH)
compare_digests = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(compare_digests)


def _run(directory, rows):
    """A CSV and its dumps: ``rows`` maps an op to ``(kind, values)`` records."""
    dumps = directory / "dumps"
    dumps.mkdir(parents=True)
    lines = ["backend,threads,op,cells,median_s,runs,digest"]
    for op, parts in rows.items():
        data = b""
        for kind, values in parts:
            raw = struct.pack(f"<{len(values)}{'d' if kind else 'q'}", *values)
            data += struct.pack("<BQ", kind, len(raw)) + raw
        (dumps / f"{op}_8.bin").write_bytes(data)
        lines.append(f"SEQ,1,{op},8,0.1,1,{zlib.crc32(data):x}")
    (directory / "run.csv").write_text("\n".join(lines) + "\n")
    return str(directory / "run.csv"), str(dumps)


def test_the_distance_is_in_units_of_the_last_place(tmp_path, capsys):
    one_up = struct.unpack("<d", struct.pack("<q", 0x3FF0000000000001))[0]
    a = _run(
        tmp_path / "a",
        {
            "same": [(1, [1.0, 2.0])],
            "near": [(0, [3]), (1, [1.0, 4.0])],
            "sign": [(1, [5e-324])],
            "counts": [(0, [3])],
            "nan": [(1, [float("nan"), 1.0])],
        },
    )
    b = _run(
        tmp_path / "b",
        {
            "same": [(1, [1.0, 2.0])],
            "near": [(0, [3]), (1, [one_up, 4.0])],
            "sign": [(1, [-5e-324])],
            "counts": [(0, [4])],
            "nan": [(1, [0.0, 1.0])],
        },
    )
    allow = tmp_path / "allow.txt"
    allow.write_text("# rows\nnear\nsign\nnan\nsame\n")
    args = [a[0], b[0], "--dumps", a[1], b[1]]
    assert compare_digests.main(args) == 0
    out = capsys.readouterr().out
    assert "5 rows in both, 1 equal, 4 different" in out
    assert "near: 1 ulp, 5.6e-17 of" in out
    assert "sign: 2 ulp" in out
    assert "counts: structure" in out and "nan: structure" in out
    assert compare_digests.main(args + ["--allow", str(allow)]) == 1
    out = capsys.readouterr().out
    assert "error: counts differs" in out and "near differs" not in out
    assert "note: same is allowed to differ" in out
    allow.write_text("near\nsign\nnan\ncounts\n")
    assert compare_digests.main(args + ["--allow", str(allow)]) == 0
