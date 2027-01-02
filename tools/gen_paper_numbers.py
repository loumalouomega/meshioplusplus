#!/usr/bin/env python3
"""Write the counts and tables the paper states (roadmap 14.5.3).

    python tools/gen_paper_numbers.py                # from this tree
    python tools/gen_paper_numbers.py --at v24.0.0   # from that tag's tree
    python tools/gen_paper_numbers.py --check [--at TAG]

``--check`` alone holds the numbers and tables to the results, and leaves the counts as
they are written: they change with every commit, and are checked ``--at`` the tag.

``paper/numbers.tex`` gets one ``\\newcommand`` per number and ``paper/tables/*.tex``
the tables, so that no number is typed into the text. Counts come from the sources of
the version described, timings from ``paper/experiments/results/``. Standard library
only, and nothing is built or imported.

How the counts are made: a format is a name of the format table that
``tools/gen_format_table.py`` writes; what it reads and writes is the declaration of
``tests/python/conformance_spec.py``; an operation is a public function held to a
metamorphic relation; a test is a test function in the sources, so a parametrised one
counts once; a line of code is a line that is not blank, in a tracked file that is not
vendored, generated or a fixture (``NOT_CODE``).
"""

from __future__ import annotations

import argparse
import ast
import csv
import io
import json
import pathlib
import re
import statistics
import subprocess
import sys
import tarfile
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper"
RESULTS = PAPER / "experiments" / "results"

# Not counted as code: vendored, generated, or data.
NOT_CODE = (
    "src/cpp/third_party/",
    "src/single_include/",
    "src/cpp/modules/",
    "src/cpp/src/detail/hex_dual_scheme_tables.cpp",
    "src/cpp/src/detail/colormap.cpp",
    "src/cpp/src/detail/mcp_tools_table.hpp",
    "src/cpp/src/operations/pipeline_table.hpp",
    "src/python/meshioplusplus/_viewer_assets/",
    "src/python/meshioplusplus/_format_table.py",
    "src/python/meshioplusplus/_pipeline_table.py",
    "src/python/meshioplusplus/_colormap.py",
    "src/python/meshioplusplus/nastran_h5/_schema.py",
    "tests/fuzz/regressions/",
    "tests/python/meshes/",
    "tests/python/input/",
    "paper/",
    "doc/",
    "example/",
)
LANGUAGES = {
    "Core": ("src/cpp/", ("cpp", "hpp", "h")),
    "Python": ("src/python/", ("py",)),
    "Bindings": ("bindings/", ("cpp", "hpp", "h", "c", "f90", "jl", "R", "m", "rs")),
    "Tests": ("tests/", ("cpp", "hpp", "py", "f90", "c", "mjs")),
}


def literal(path, name):
    """The value of a module's top-level literal assignment."""
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        targets = getattr(node, "targets", [getattr(node, "target", None)])
        if any(isinstance(t, ast.Name) and t.id == name for t in targets):
            value = node.value
            if isinstance(value, ast.Call):  # "a b c".split()
                return ast.literal_eval(value.func.value).split()
            return ast.literal_eval(value)
    raise SystemExit(f"{path}: no literal {name}")


def keys_of(path, name):
    """The string keys a module gives a top-level dict, however it makes the values."""
    found = []
    for node in ast.parse(path.read_text(encoding="utf-8")).body:
        targets = getattr(node, "targets", [getattr(node, "target", None)])
        if any(isinstance(t, ast.Name) and t.id == name for t in targets):
            value = node.value
            if isinstance(value, ast.Call):  # OrderedDict([(key, ...), ...])
                found += [item.elts[0].value for item in value.args[0].elts]
            else:
                found += [key.value for key in value.keys if key is not None]
    return found


def files_of(root, tracked):
    """Repository-relative paths of the tree's files."""
    if tracked:
        out = subprocess.run(
            ["git", "-C", str(root), "ls-files"],
            check=True,
            capture_output=True,
            text=True,
        )
        return out.stdout.splitlines()
    return [p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()]


def code_lines(root, files):
    counts = dict.fromkeys(LANGUAGES, 0)
    for name in files:
        if name.startswith(NOT_CODE):
            continue
        for label, (prefix, suffixes) in LANGUAGES.items():
            if name.startswith(prefix) and name.rsplit(".", 1)[-1] in suffixes:
                text = (root / name).read_text(encoding="utf-8", errors="replace")
                counts[label] += sum(1 for line in text.splitlines() if line.strip())
    return counts


def conformance(root):
    """The counts of the conformance declarations."""
    path = root / "tests" / "python" / "conformance_spec.py"
    spec, read_only = literal(path, "SPEC"), keys_of(path, "READ_ONLY")
    linear = {"line", "triangle", "quad", "tetra", "hexahedron", "wedge", "pyramid"}
    out = dict.fromkeys(
        ("every cell", "exact points", "point data", "cell data", "regions"), 0
    )
    for entry in spec.values():
        cells = entry.get("cells", {})
        kept = {t for t, how in cells.items() if how in ("exact", "reordered")}
        out["every cell"] += linear <= kept
        out["exact points"] += entry.get("points") == "exact"
        for key, name in (("point data", "point_data"), ("cell data", "cell_data")):
            out[key] += any(v != "missing" for v in entry.get(name, {}).values())
        out["regions"] += bool(entry.get("regions"))
    return len(spec), len(read_only), out


def counts(root, tracked=True):
    """{macro name: text} of what the sources say."""
    files = files_of(root, tracked)
    package = root / "src" / "python" / "meshioplusplus"
    tests = root / "tests"
    writable, read_only, classes = conformance(root)
    header = root / "bindings/c/include/meshioplusplus/meshioplusplus.h"
    functions = re.findall(
        r"^MIO_API\b[^;{]*?\b(mio_\w+)\s*\(", header.read_text("utf-8"), re.M
    )
    steps = json.loads((root / "tools" / "pipeline_steps.json").read_text("utf-8"))
    relations = keys_of(tests / "python" / "metamorphic_spec.py", "RELATIONS")
    shapes = literal(tests / "python" / "metamorphic_spec.py", "SHAPES")
    known = (tests / "python" / "upstream_meshio_known.txt").read_text("utf-8")
    version = re.search(
        r'^version = "([^"]+)"', (root / "pyproject.toml").read_text("utf-8"), re.M
    ).group(1)
    abi = re.search(
        r"MESHIOPLUSPLUS_ABI_VERSION\s+(\d+)",
        (root / "src/cpp/include/meshioplusplus/abi_version.hpp").read_text("utf-8"),
    ).group(1)
    bindings = sorted(
        {n.split("/")[1] for n in files if n.startswith("bindings/") and "/" in n[9:]}
    )
    regressions = [n for n in files if n.startswith("tests/fuzz/regressions/")]
    cpp_tests = py_tests = 0
    for name in files:
        if name.startswith("tests/cpp/") and name.endswith(".cpp"):
            text = (root / name).read_text("utf-8")
            cpp_tests += len(re.findall(r"^TEST(?:_F|_P)?\(", text, re.M))
        elif name.startswith("tests/python/") and name.endswith(".py"):
            text = (root / name).read_text("utf-8")
            py_tests += len(re.findall(r"^\s*def test_", text, re.M))
    lines = code_lines(root, files)
    values = {
        "Version": version,
        "AbiVersion": abi,
        "Formats": len(literal(package / "_format_table.py", "FORMAT_MODULES")),
        "WritableFormats": writable,
        "ReadableFormats": writable
        + read_only
        - len(keys_of(tests / "python" / "conformance_spec.py", "_READ_AS")),
        "ReadOnlyFormats": read_only,
        "FormatsEveryCell": classes["every cell"],
        "FormatsExactPoints": classes["exact points"],
        "FormatsPointData": classes["point data"],
        "FormatsCellData": classes["cell data"],
        "FormatsRegions": classes["regions"],
        "PipelineSteps": len(steps["steps"]),
        "RelationOperations": len(set(relations) | set(shapes)),
        "CFunctions": len(set(functions)),
        "McpTools": len(keys_of(package / "mcp" / "_tools.py", "TOOL_REGISTRY")),
        "Bindings": len(bindings),
        "FuzzTargets": len(
            [n for n in files if re.match(r"tests/fuzz/fuzz_\w+\.cpp", n)]
        ),
        "FuzzRegressions": len([n for n in regressions if not n.endswith(".md")]),
        "UpstreamDivergences": sum(
            1 for line in known.splitlines() if line.strip().startswith("tests/")
        ),
        "CppTests": cpp_tests,
        "PythonTests": py_tests,
    }
    for label, number in lines.items():
        values[f"{label}Lines"] = 1000 * round(number / 1000)
    return values


def inherited(text):
    """The totals of ``paper/INHERITED.md`` (``tools/measure_inheritance.py``)."""
    row = re.search(
        r"^\| Python package \| ([\d,]+) \| ([\d,]+) \((\d+) %\) \| ([\d,]+) "
        r"\((\d+) % inherited\)",
        text,
        re.M,
    )
    mesh = re.search(r"^\| Test meshes[^|]*\| ([\d,]+) \| ([\d,]+) ", text, re.M)
    base = re.search(r"Against meshio ([\d.]+\d)", text)
    lane = re.search(r"^\| \*\*together\*\* \| [\d,]+ \| ([\d,]+) ", text, re.M)
    number = [int(g.replace(",", "")) for g in row.groups()]
    return {
        "MeshioVersion": base.group(1),
        "MeshioLines": number[0],
        "MeshioLinesKept": number[1],
        "MeshioSharePercent": number[2],
        "PackageLines": number[3],
        "InheritedPercent": number[4],
        "MeshlaneLinesKept": int(lane.group(1).replace(",", "")),
        "MeshioMeshes": int(mesh.group(1).replace(",", "")),
        "MeshioMeshesKept": int(mesh.group(2).replace(",", "")),
    }


def read_csv(path):
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def ratio_text(value):
    """A speed ratio: two figures, as precise as a timing deserves."""
    return f"{value:.0f}" if value >= 9.95 else f"{value:.1f}"


def ratios(rows, other, base="meshio++"):
    """{(row, what): median of `other` over that of `base`}"""
    medians = {(r["row"], r["what"], r["library"]): float(r["median_s"]) for r in rows}
    return {
        (row, what): value / medians[row, what, base]
        for (row, what, library), value in medians.items()
        if library == other and (row, what, base) in medians
    }


def measured():
    """The numbers the text takes from the results, and the tier it quotes."""
    tier = "M" if (RESULTS / "M" / "scaling.csv").exists() else "S"
    folder = RESULTS / tier
    io_rows, scaling = read_csv(folder / "io.csv"), read_csv(folder / "scaling.csv")
    machine = json.loads((folder / "machine.json").read_text("utf-8"))
    values = {
        "ResultsTier": tier,
        "ResultsVersion": machine["versions"]["meshio++"],
        "ResultsCpu": re.sub(r"\((R|TM)\)", "", machine["cpu"]),
        "ResultsCores": machine["logical_cpus"],
        "ResultsMemoryGB": round(int(machine["memory"].split()[0]) / 1e6),
        "ResultsPython": machine["python"],
        "ResultsPyvista": machine["versions"]["PyVista/VTK"],
        "ResultsTrimesh": machine["versions"]["trimesh"],
        "ResultsMeshio": machine["versions"]["meshio"],
        "ResultsRuns": io_rows[0]["runs"],
    }
    for kind in ("volume", "surface"):
        row = next(r for r in io_rows if (r["row"] == "stl") == (kind == "surface"))
        values[f"Results{kind.capitalize()}Cells"] = int(row["cells"])
    for label, other in (("Meshio", "meshio"), ("Vtk", "PyVista/VTK")):
        every = ratios(io_rows, other)
        for what in ("read", "write"):
            some = sorted(v for (_, w), v in every.items() if w == what)
            prefix = f"{label}{what.capitalize()}"
            values[f"{prefix}Least"] = ratio_text(some[0])
            values[f"{prefix}Median"] = ratio_text(statistics.median(some))
            values[f"{prefix}Most"] = ratio_text(some[-1])
    threads = max(int(r["threads"]) for r in scaling)
    gains = []
    for name in {r["row"] for r in scaling}:
        times = {
            int(r["threads"]): float(r["median_s"]) for r in scaling if r["row"] == name
        }
        gains.append(times[1] / times[threads])
    values["ScalingThreads"] = threads
    values["ScalingLeast"] = ratio_text(min(gains))
    values["ScalingMost"] = ratio_text(max(gains))
    return values


def tex(value):
    if isinstance(value, int):
        return f"{value:,}".replace(",", "{,}")
    return str(value).replace("&", "\\&").replace("_", "\\_").replace("%", "\\%")


def committed(text):
    """The values of a written ``numbers.tex``."""
    found = dict(re.findall(r"^\\newcommand\{\\(\w+)\}\{(.*)\}$", text, re.M))
    return {
        name: (
            int(value.replace("{,}", "")) if re.fullmatch(r"[\d{},]+", value) else value
        )
        for name, value in found.items()
    }


GENERATED = "% Written by tools/gen_paper_numbers.py: edit the script, not this file.\n"


def numbers_tex(values):
    lines = [f"\\newcommand{{\\{k}}}{{{tex(v)}}}" for k, v in values.items()]
    return GENERATED + "\n".join(lines) + "\n"


def seconds(value):
    """A time in milliseconds, three significant figures at most."""
    ms = 1e3 * float(value)
    digits = 0 if ms >= 99.95 else 1 if ms >= 9.995 else 2
    return f"{ms:,.{digits}f}".replace(",", "{,}")


def table(columns, header, rows):
    return "\n".join(
        [
            GENERATED + f"\\begin{{tabular}}{{{columns}}}",
            "\\toprule",
            *header,
            "\\midrule",
            *rows,
            "\\bottomrule",
            "\\end{tabular}",
            "",
        ]
    )


NAMES = {
    "vtu": "VTU, zlib",
    "vtk": "VTK legacy, binary",
    "gmsh": "Gmsh 4.1, binary",
    "abaqus": "Abaqus, text",
    "nastran": "Nastran, text",
    "stl": "STL, binary",
    "ply": "PLY, binary",
    "obj": "OBJ, text",
    "extract_surface": "surface of a volume",
    "normals": "point normals",
    "smooth": "Laplacian smoothing",
    "decimate": "decimation to half",
    "distance": "signed distance",
}


def timing_table(rows, libraries, groups):
    """Medians in ms; the fastest of a row's group in bold."""
    columns = list(groups)
    medians = {(r["row"], r["what"], r["library"]): r["median_s"] for r in rows}
    names = list(dict.fromkeys(r["row"] for r in rows))
    body = []
    for name in names:
        cells = [NAMES[name]]
        for what in columns:
            some = {
                lib: medians[name, what, lib]
                for lib in libraries
                if (name, what, lib) in medians
            }
            best = min(some.values(), key=float) if some else None
            for lib in libraries:
                text = seconds(some[lib]) if lib in some else "--"
                cells.append(f"\\textbf{{{text}}}" if some.get(lib) == best else text)
        body.append(" & ".join(cells) + " \\\\")
    width = len(libraries)
    head = [" & ".join([""] + [tex(x) for x in libraries] * len(columns)) + " \\\\"]
    if len(columns) > 1:
        spans = [f"\\multicolumn{{{width}}}{{c}}{{{groups[w]}}}" for w in columns]
        rules = [
            f"\\cmidrule(lr){{{2 + k * width}-{1 + (k + 1) * width}}}"
            for k in range(len(columns))
        ]
        head = [" & ".join(["", *spans]) + " \\\\", "".join(rules), *head]
    return table("l" + "r" * (width * len(columns)), head, body)


def scaling_table(rows):
    threads = sorted({int(r["threads"]) for r in rows})
    times = {(r["row"], int(r["threads"])): float(r["median_s"]) for r in rows}
    body = []
    for name in dict.fromkeys(r["row"] for r in rows):
        cells = [NAMES[name], *(seconds(times[name, t]) for t in threads)]
        cells.append(ratio_text(times[name, 1] / times[name, threads[-1]]))
        body.append(" & ".join(cells) + " \\\\")
    head = " & ".join(
        ["", *(f"{t} thread{'s' if t > 1 else ''}" for t in threads), "speed-up"]
    )
    return table("l" + "r" * (len(threads) + 1), [head + " \\\\"], body)


def tools_table(rows, values):
    """The comparison of 14.3.1, from ``paper/tools.csv``, whose own row is counted."""
    rows[0].update(
        version=values["Version"],
        reads=str(values["ReadableFormats"]),
        writes=str(values["WritableFormats"]),
    )
    body = []
    for row in rows:
        cells = [row["tool"] + (f"~\\cite{{{row['cite']}}}" if row["cite"] else "")]
        cells += [
            tex(row[k])
            for k in (
                "version",
                "reads",
                "writes",
                "languages",
                "operations",
                "licence",
            )
        ]
        body.append(" & ".join(cells) + " \\\\")
    head = "Tool & Version & Reads & Writes & Languages & Operations & Licence \\\\"
    columns = "".join(
        f">{{\\raggedright\\arraybackslash}}p{{{width}cm}}" for width in (2.9, 2.5, 1.9)
    )
    return table(f"@{{}}llll{columns}@{{}}", [head], body)


def outputs(values):
    tier = values["ResultsTier"]
    io_rows = read_csv(RESULTS / tier / "io.csv")
    ops = read_csv(RESULTS / tier / "ops.csv")
    libraries = ["meshio++", "meshio", "PyVista/VTK", "trimesh"]
    return {
        "numbers.tex": numbers_tex(values),
        "tables/io_read.tex": timing_table(
            io_rows, ["meshio++", "meshio++ (Python)", *libraries[1:]], {"read": ""}
        ),
        "tables/io_write.tex": timing_table(
            io_rows, ["meshio++", "meshio++ (Python)", *libraries[1:]], {"write": ""}
        ),
        "tables/operations.tex": timing_table(
            ops, ["meshio++", "PyVista/VTK", "trimesh"], {"operation": ""}
        ),
        "tables/scaling.tex": scaling_table(read_csv(RESULTS / tier / "scaling.csv")),
        "tables/tools.tex": tools_table(read_csv(PAPER / "tools.csv"), values),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--at", metavar="TAG", help="count that tag's tree")
    parser.add_argument("--check", action="store_true", help="fail if one is stale")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        if args.at:
            archive = subprocess.run(
                ["git", "-C", str(ROOT), "archive", args.at],
                check=True,
                capture_output=True,
            )
            with tarfile.open(fileobj=io.BytesIO(archive.stdout)) as tar:
                tar.extractall(folder, filter="data")
            values = counts(pathlib.Path(folder), tracked=False)
        elif args.check:
            values = committed((PAPER / "numbers.tex").read_text("utf-8"))
        else:
            values = counts(ROOT)
    values.update(inherited((PAPER / "INHERITED.md").read_text("utf-8")))
    values.update(measured())
    stale = []
    for name, text in outputs(values).items():
        path = PAPER / name
        if args.check:
            if not path.exists() or path.read_text("utf-8") != text:
                stale.append(name)
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    if stale:
        print(f"stale: {', '.join(stale)} (run tools/gen_paper_numbers.py)")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
