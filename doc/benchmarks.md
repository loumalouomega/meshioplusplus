# Benchmarks

How does the meshio++ C++ core compare with the original pure-Python [meshio](https://github.com/nschloe/meshio)? The [`benchmark/`](https://github.com/loumalouomega/meshioplusplus/tree/master/benchmark) folder times read and write conversions on the formats that **both** libraries support, on the same in-memory mesh.

Both libraries expose an identical `Mesh` / `read` / `write` API, so the harness ([`benchmark/bench.py`](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/bench.py)) hands one geometry to each and times it. The legacy pure-Python meshio is imported from source (it needs no build); meshio++ is the installed package. The headline input is the bundled **`example.msh`** — a real Gmsh mesh of a mechanical bracket (~52k nodes, ~293k cells, mixed triangles + tetrahedra). Reproduce everything with [`benchmark/01_benchmark.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/01_benchmark.ipynb).

For a comparison with the current releases of meshio, PyVista/VTK and trimesh at one million cells, on stated terms and with the rows where meshio++ is slower, see [`paper/experiments/`](https://github.com/loumalouomega/meshioplusplus/tree/master/paper/experiments): `benchmark/compare.py` measures it and `run_all.sh` repeats it from locked versions.

## Where the C++ core helps (and where it doesn't)

meshio++ moves the parsing/serialising hot loops into C++, so the win is largest exactly where pure-Python is slowest — **text/ASCII formats**:

- **VTU binary + zlib** — the zlib block compression parallelises across cores (the C++ core defaults to an **OpenMP** backend with dynamic scheduling, which also load-balances hybrid P+E-core CPUs), so this is the biggest win: **~16× write**, ~2.3× read.
- **VTU ASCII** — the C++ number formatter and parser are several times faster than the Python/numpy text path (~7× write, ~5× read).
- **XDMF (HDF5)** — reads are much faster on mixed-topology meshes (~10× on the bracket). On a single-block mesh both libraries spend most of their time in gzip, which HDF5 runs on one thread; since v16.15.0 meshio++ writes gzip datasets in ~1 MiB row chunks compressed in parallel, and inflates any row-chunked gzip dataset in parallel on read, so that time now divides across cores (a SEQ build still runs it on one; the Linux wheels build the THREADS backend since v19.1).
- **MED (HDF5)** — with the Eigen-backed Fortran↔C transpose fused with the node reorder, MED writes faster (~1.1× in `benchmark/results.csv`). Reads measured 0.81–0.93× there; v16.15.0 removed the two zero-fills of every dataset the reader immediately overwrites and made the family-to-region pass one sweep over the entities instead of one per family, which brings the single-block read level with pure Python.
- **Gmsh binary** — the reader decodes straight from the slurped buffer into an owning array that is *moved* into the cell block (no copy), so reads are **~1.7×** faster; the writer buffers each block into one `write`. `benchmark/results.csv` (July 2026) shows the write at 0.68×, but re-measuring on v16.14.0 against meshio 5.3.5 put it at about 1.9×: the recorded figure does not reproduce, and the notebook's next run replaces it.
- **VTK binary** — writes at parity (fused gather+byte-swap, one `write`). Reads now **beat** pure-Python both on single-cell-type meshes (~1.45×, the connectivity `NDArray` is moved straight into the cell block) and on mixed-topology meshes (**~1.1×** on the bracket, up from ~0.4× originally): reader output buffers skip the zero-fill they immediately overwrite, and the per-type block copy is chunked across threads so its first-touch page faults are serviced concurrently. Endianness conversion uses single-instruction `bswap` intrinsics throughout.

For **plain binary dumps**, pure-Python meshio streams the whole array through numpy's `fromfile`/`tofile` at C speed — a high bar — but with the redundant connectivity copies removed (the reader now *adopts* the byte-swapped buffer as the cell array in the common single-type case), meshio++'s VTK/Gmsh reads now land **at or above parity** there. HDF5 (MED, XDMF) is even-to-faster. MDPA is the ~1× control: a C++ reader exists, but Python's `read()` deliberately keeps calling the pure-Python one (see [formats](./formats.md#when-the-native-path-declines)), so this benchmark measures the same code on both sides of the comparison.

These formats were previously *slower* in meshio++ (VTK/Gmsh binary and MED read all landed at 0.2–0.6×); the current numbers reflect an optimisation pass — bulk-buffered binary I/O (one `write` per section, fused gather+byte-swap; bulk `memcpy` decode on read), **zero-copy cell reconstruction** (the connectivity buffer is reshaped and moved into the cell block, not copied), a real parallel backend (OpenMP by default), thread-capping for the memory-bandwidth-bound loops, and Eigen for the MED transpose. Output stays byte-identical throughout (the round-trip and reference-file tests are the gate).

This is the honest shape of it: meshio++ is a large win for text and compute-bound formats (ASCII, zlib) and now at or above parity on the binary and HDF5 formats too — including single-cell-type binary *reads*, which the zero-copy reconstruction brought level with (or past) numpy's vectorised `fromfile`. Mixed-topology binary reads, which can't adopt the buffer directly, land just under parity.

### v16.18–v16.21: I/O and operation parallelism

Four releases moved more of the remaining serial work into C++ and onto more cores, all byte-identical to what came before (`test_io_baseline.py` pins the writers; `bench_ops --hash` pins the operations across backends and thread counts):

- **A shared text tokenizer** (v16.21.0, `detail/text_cursor.hpp`): `mdpa`, `su2`, `avsucd` and `tecplot` parse `string_view` tokens of the mapped file instead of allocating a `std::string` per line and token — on `bench.py`'s M meshes, su2 reads 3.5× faster, avsucd 2.9×, tecplot 2.1×, and the C++ mdpa reader (used by every flat binding but not by Python's own `read()`, see [formats](./formats.md#when-the-native-path-declines)) 3.2×. VTU ASCII arrays and XDMF `DataItem`s parse straight into their typed array the same way.
- **Nineteen more readers through `FileSource`** (v16.20.0; see [memory-mapped reading](./mmap.md#coverage)), and ASCII writers (VTU, VTP, legacy VTK, Medit, Tecplot, OpenFOAM points, Abaqus, Ansys `.cdb`, LS-DYNA) formatting rows in parallel chunks instead of serially or through a per-row heap string.
- **Raw appended VTU** (v16.21.0, `appended=True`/`--appended`; see [VTU](./formats/vtu.md)): on a 216,000-hexahedron grid, 2.6× faster to write and 6.9× faster to read than inline binary, and 1.6×/1.4× with zlib.
- **Operation parallelism** (v16.18.0–v16.19.0): the distance kernel (`shrinkwrap`, `remesh_volume`, `sample_distance`/`distance_to_surface`), welding (`clean`, `merge`), the shared facet table's counting sort (`extract_surface`, `isosurface`, `slice`), `cell_data_to_point_data`/`gradient`/`hessian`'s gather, `compute_normals`, `remesh_volume` and `remesh`'s setup passes, and the `proximity_graph` pair search (`neighbor_pairs`, in the C++ core since v16.18.0 — see [proximity graphs](./proximity_graphs.md)) all moved from a serial or hash-map-based pass to a parallel one.

## Real mesh (`example.msh`)

Read/write time (log scale) and speedup on the actual bracket mesh:

![read/write timings on example.msh](/benchmarks/benchmark_times.svg)

![speedup on example.msh](/benchmarks/benchmark_speedup.svg)

Speedup = *legacy time / meshio++ time*. Bars in the shaded region mean meshio++ is faster; to the left of the dashed line the pure-Python numpy path wins.

## Does the speedup grow with mesh size?

Both libraries are O(n), so the relative speedup settles to a per-format constant on non-trivial meshes — but the edges behave differently by format:

- **Text formats (VTU ASCII)** — the write speedup *climbs* out of the small-mesh regime as fixed per-call overheads amortise, then plateaus. A large real mesh realises the full speedup; a tiny one does not.
- **Compressed binary (VTU + zlib)** — the OpenMP-parallel zlib compression *grows* with size as there is more work to spread across cores.
- **Plain binary (VTK/Gmsh)** — writes track parity; single-cell-type reads now match or beat numpy (the connectivity buffer is adopted with no copy).

![speedup vs mesh size](/benchmarks/benchmark_scaling.svg)

::: tip Parallel backend
The C++ core parallelises with a compile-time backend (`AUTO` → OpenMP by default). Memory-bandwidth-bound loops (byte-swap, transpose, gather) are thread-capped because they saturate bandwidth after a few threads; compute-bound loops (zlib, base64) use all cores. Check the active backend with `python -c "import meshioplusplus._core as c; print(c.__parallel_backend__)"` — if it prints `stl` without TBB linked, `parallel_for` runs sequentially.
:::

## Reproducing

```sh
uv pip install --python .venv matplotlib jupyter nbconvert ipykernel
cd benchmark
../.venv/bin/jupyter nbconvert --to notebook --execute --inplace 01_benchmark.ipynb
```

The notebook records the machine, library versions, and the inputs (the bundled `example.msh` bracket plus a synthetic tetrahedral cube and a size sweep), runs the harness, writes `results.csv`, and regenerates the plots above. Numbers are single-machine and indicative — the *shape* of the result is the point, not the exact factors.

### OFF, Medit, XYZ and UNV: second reader batch

The [112-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch2.csv) covers these four readers on the same M/L harness inputs, compiler settings, SEQ/OpenMP/TBB modules and thread limits as the MFM experiment. Before modules come from the preserved original archive, with the four source files verified against its source commit; after modules and source snapshots are separately archived under `build/text-io-batch2/`. Timing medians use seven uninstrumented repeats after warmup. Allocation counts are three identical warmed native-dispatch reads in separate instrumented processes; they include Python dispatch/binding overhead and are cumulative ordinary `operator new` requests, not peak memory. Digests include geometry, point/cell/field data and regions and agree across both stages and all seven configurations for every format/size pair.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| OFF | 3.6 → 0.9 ms | 9.0 → 2.5 ms | 22,097 → 47 | 54,498 → 48 |
| Medit ASCII | 38.0 → 33.8 ms | 148.7 → 132.5 ms | 140,017 → 49 | 526,889 → 41 |
| XYZ | 1.8 → 1.0 ms | 4.5 → 2.5 ms | 58,455 → 29,487 | 144,621 → 72,693 |
| UNV | 95.5 → 99.6 ms | 387.2 → 394.5 ms | 5,377,168 → 5,237,200 | 20,778,542 → 20,251,694 |

OFF replaces both file extraction and its count-line stream with `TextStream` over a `FileSource`. Medit retains its comment-aware tokenizer but returns views and parses bounded prefixes. XYZ retains comment/column/delimiter/PTS and molecular-file rules while viewing its source lines and numeric tokens; header names remain owned and the output arrays are copied. UNV normalizes short Fortran real fields into a terminated stack buffer instead of an owned string; long fields still have an owned fallback. None changes writer code, public API or installed headers, so C++ ABI 22 is unchanged. The remaining private-cursor consolidation and dtype-switch work are not part of this batch.

The [32-row SEQ confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch2_seq_confirmation.csv) records before→after and after→before orders rather than replacing the original sweep. OFF, Medit and XYZ retain read gains in both orders. UNV is an allocation-only result, not a speedup: M reads are 94.43→95.04 and 98.51→96.21 ms; L reads are 388.35→389.39 and 385.29→391.07 ms, with no material slowdown. Writer medians fluctuate despite identical implementations, notably UNV M (210.55→214.77 and 179.73→211.94 ms); no writer speedup is claimed. Keep those noisy observations in the evidence. Direct native suites run on MESHIO/NATIVE/KRATOS; fresh-process Python tests exercise both forced buffered and mmap-attempt paths, CRLF/no-final-newline and owned results after unlinking and replacing the source.

### EnSight, VTK, Ansys, Patran and Tecplot: stream batch

The [140-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch3.csv) and [40-row SEQ confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch3_seq_confirmation.csv) preserve matching file/mesh digests before and after on all seven configurations. The driver uses the harness's M/L inputs with `binary=False` for EnSight, VTK and Ansys, so it actually measures their ASCII paths; Tecplot and Patran use their usual text writers. Archived modules/source/compile commands and raw logs are in `build/text-io-batch3/`. The timing/count methodology is the same as the second batch, including separate instrumentation and both SEQ measurement orders.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| EnSight ASCII | 16.3 → 16.9 ms | 60.5 → 58.9 ms | 57 → 54 | 49 → 46 |
| VTK ASCII | 20.0 → 20.7 ms | 76.2 → 75.1 ms | 67 → 61 | 59 → 53 |
| Ansys ASCII | 408.2 → 416.4 ms | 2127.8 → 2164.5 ms | 6,615,646 → 6,615,645 | 25,592,351 → 25,592,350 |
| Patran mesh | 292.3 → 287.7 ms | 1353.3 → 1330.9 ms | 5,611,802 → 5,611,802 | 21,721,422 → 21,721,422 |
| Tecplot | 57.6 → 57.2 ms | 455.8 → 443.2 ms | 257,406 → 257,406 | 998,402 → 998,402 |

These are small stream-overhead cleanups, not bulk-reader speedups. EnSight's case/time/id records, VTK's header-token splitter, Ansys's zone-name record and Patran's result header now use `TextStream`. Patran's mesh-only harness does **not** exercise result headers; its existing direct C++ and native/reference Python text/binary-result tests cover that migration, with no result-reader performance claim. Tecplot's allocating stream helper had no call sites: removing it has no runtime effect, and its counts remain identical. Confirmation SEQ read medians do not show a material slowdown; unchanged writer timings remain noisy (including EnSight and Patran L) and are retained rather than interpreted as a gain. All changes are core-private/non-inline implementations; API, installed headers and ABI 22 are unchanged. The remaining allocating tokenizers and private-cursor consolidation remain open.

### Femap, PCD and Radioss engine records: fourth batch

Femap's comma fields now view its source records, with bounded real parsing and owned titles/results. PCD's header fields view the source; ASCII data, header integers and viewpoint numbers use a terminated stack buffer for short tokens and an owned long-token fallback, retaining the existing C parser's range/errno and embedded-NUL semantics. Radioss engine records use shared blank-separated views and bounded whole-token floating parsing. Radioss fixed/comma fields and include-expanded source lines are **not** migrated in this batch. No writer, installed header or public API changes; ABI 22 remains unchanged.

The [84-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch4.csv) measures Femap, **ASCII** PCD (`binary=False`) and Radioss **starter** meshes on the harness's M/L inputs, with the same seven configurations and separate timing/allocation instrumentation. All before/after file and full parsed-data digests agree. Archives are under `build/text-io-batch4-ascii/`. The starter harness does not exercise engine fields: Radioss's direct native/native-reference engine tests and the new long-token/ignored-nonnumeric test cover that path, but no engine performance gain is claimed.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| Femap | 328.1 → 211.7 ms | 1482.7 → 968.5 ms | 8,480,531 → 6,197,003 | 32,859,077 → 24,013,789 |
| PCD ASCII | 1.0 → 1.1 ms | 2.7 → 2.6 ms | 106 → 96 | 106 → 96 |
| Radioss starter | 232.6 → 250.9 ms | 1140.5 → 1141.0 ms | 5,267,765 → 5,267,765 | 20,742,055 → 20,742,055 |

Femap cumulative requested bytes drop from 1,713,613,273 to 973,491,843 for M and 6,683,154,139 to 3,808,758,163 for L (about 43%); these are not peak-memory measurements. The [24-row SEQ confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch4_seq_confirmation.csv) retains both orders: Femap M 328.75→193.21 and 319.86→190.42 ms, L 1506.31→978.33 and 1487.66→974.36 ms. Radioss's initial M slowdown does not reproduce (232.27→231.49 and 229.37→231.69 ms). PCD is a small allocation result, not a speedup claim: M 1.03→0.98 and 1.04→0.98 ms; L 2.51→2.69 and 2.59→2.55 ms, with the small one-order regression retained as timing variability rather than hidden. Native tests run on all three mesh backends, and the fresh-process ownership/prefix/error tests also pass on the original archived SEQ module, proving they pin existing behavior rather than broaden parsing.

### DEX, IP, FLUX and PERMAS: line-view batch

The [112-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch5.csv) and [32-row both-order confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch5_seq_confirmation.csv) retain identical before/after file and full mesh digests on all seven configurations. All four readers now view `FileSource` lines instead of owning every line; FLUX and PERMAS also view blank-separated body tokens. IP still owns each parenthesis-normalized record and its column names; DEX owns header metadata. Existing numeric-prefix and stream-extraction behavior, writer bytes, public API and installed headers are unchanged, leaving ABI 22 unchanged. DEX requires a nodal field: the harness now supplies `benchmark:field = arange(npoints)` only for that input, without mutating the shared meshes or changing conformance.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| DEX | 9.3 → 8.6 ms | 37.7 → 33.2 ms | 233,124 → 186,567 | 877,949 → 702,411 |
| IP | 1.5 → 1.1 ms | 3.6 → 2.6 ms | 39,108 → 26,093 | 101,030 → 67,375 |
| FLUX | 159.2 → 66.9 ms | 554.9 → 261.9 ms | 985,651 → 257,419 | 3,825,865 → 998,433 |
| PERMAS | 66.7 → 37.7 ms | 268.7 → 153.6 ms | 2,470,195 → 1,987,474 | 9,547,803 → 7,690,314 |

The first FLUX candidate allocated a temporary token vector per record, increasing M/L allocation calls to 2,455,382/9,511,276 despite a read gain. Its original raw matrix is preserved in `build/text-io-batch5/after/`; the published matrix uses `after-refined/`, which reuses that vector and reduces requested bytes to 217,824,419/868,814,051 from 433,964,810/1,728,718,042. This is cumulative allocation traffic, not peak RSS. Before source/settings and all archived modules remain in the same tree. Confirmation reproduces all four reader gains, including FLUX M 163.71→65.01 and 162.14→65.65 ms, L 545.95→259.36 and 553.04→262.12 ms. Writer timing fluctuations are retained, including FLUX L 830.57→885.25 ms in the reversed order; writer code is unchanged and no writer performance gain is claimed. Focused native tests cover MESHIO/NATIVE/KRATOS, and Python checks cover source ownership, CRLF/no-final-newline and forced buffered/mmap-attempt reads.

### Abaqus, Ansys coded databases, Marc, Nastran and Netgen: deck-line batch

These five readers now view their mapped/buffered source lines. Marc retains each included file in stable `deque<FileSource>` storage through deck parsing and keeps its formatted post-file source alive with the post reader; returned names, sets and arrays remain owned. Netgen views its inflated gzip buffer instead of copying it into a string stream, retaining concatenated-member handling and count bounds. Abaqus data-section rows and Nastran flattened logical cards remain owned; their tokenizers are not closed by this batch. No installed headers/API/writer changes; ABI 22 is unchanged.

The [140-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch6.csv) has identical before/after file and mesh digests across all seven configurations. The source/module/settings archives are in `build/text-io-batch6-lines/`; the published after archive is `after-refined/`. The first Netgen candidate copied each view into a temporary string before stripping it, leaving M allocation calls essentially unchanged; its raw evidence remains in `after/`, and the refinement strips the view directly. The harness uses normal text/deck writers, not gzip, includes or Marc post results; those paths are covered by native/native-reference fixtures and fresh-process source-ownership tests, including a nested Marc include.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| Abaqus | 93.3 → 89.5 ms | 369.1 → 322.9 ms | 2,711,303 → 2,407,418 | 10,444,757 → 9,270,901 |
| Ansys coded database | 179.8 → 166.1 ms | 718.0 → 597.4 ms | 5,143,990 → 4,840,073 | 19,900,568 → 18,726,691 |
| Marc deck | 156.2 → 154.9 ms | 628.8 → 567.4 ms | 4,242,675 → 3,938,765 | 16,405,217 → 15,231,347 |
| Nastran | 212.8 → 206.4 ms | 871.7 → 798.6 ms | 7,338,703 → 6,988,158 | 28,345,645 → 26,996,182 |
| Netgen | 67.6 → 56.9 ms | 267.9 → 213.3 ms | 2,220,753 → 1,916,854 | 8,568,399 → 7,394,529 |

The [40-row confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch6_seq_confirmation.csv) retains both SEQ orders and reader gains. Netgen M reads are 65.47→55.38 and 65.70→54.95 ms, L 258.96→210.18 and 259.36→215.44 ms. All readers reduce cumulative requested bytes as well as allocation calls; these are not peak-memory measurements. Unchanged writer timings remain noisy, including Abaqus L 133.99→163.92 ms in the reversed order; no writer speedup is claimed. The five-format/ownership/gate tests pass on SEQ/OpenMP/TBB and direct native suites run on MESHIO/NATIVE/KRATOS.

### LS-DYNA, Radioss card fields and GiD quoted tokens

The [84-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch7.csv) and [24-row both-order confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch7_seq_confirmation.csv) match file/full-mesh digests across both stages and all seven configurations. This batch uses the immediately preceding rebuilt modules as its baseline, with source snapshots and implementation diffs at both stages in `build/text-io-batch7/`, because Radioss's engine fields were already migrated. Compiler commands and settings match. LS-DYNA views lines and block records over each include's source, explicitly retaining the original split's final empty record. Radioss fixed/comma fields view the stable expanded deck lines; numeric parsing still calls the existing owned card parser. GiD views quoted/unquoted tokens over each record and parses short numbers from terminated stack buffers; metadata names and long-number fallbacks remain owned. No writer, installed-header or API changes; ABI 22 is unchanged.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| LS-DYNA | 198.2 → 188.6 ms | 934.8 → 1000.3 ms | 3,449,240 → 2,841,425 | 13,372,224 → 11,024,489 |
| Radioss starter | 230.3 → 241.3 ms | 1139.8 → 1098.1 ms | 5,267,759 → 5,267,759 | 20,742,052 → 20,742,052 |
| GiD ASCII | 126.9 → 137.7 ms | 561.4 → 576.4 ms | 1,823,380 → 1,823,380 | 7,043,186 → 7,043,186 |

The initial timing regressions are retained rather than replaced. Both-order confirmation reproduces no material reader slowdown: LS-DYNA M 192.61→173.98 and 193.61→172.06 ms, L 947.52→890.69 and 938.45→877.37 ms; Radioss M 231.70→220.86 and 233.06→219.69 ms, L 1158.20→1099.74 and 1144.19→1098.79 ms; GiD M 129.59→124.70 and 129.95→122.82 ms, L 610.72→556.40 and 605.44→555.03 ms. Cumulative requested bytes decrease for every reader/configuration, even where allocation call counts stay identical because the numeric strings used small-string storage. They are not peak-memory measurements. Unchanged writer timing noise is retained, with no writer gain claimed. Ownership/prefix tests also pass on the baseline SEQ module; direct native tests cover all three mesh backends, and Python suites include GiD ASCII/binary/HDF5 paths and LS-DYNA/Radioss include/metadata behavior.

### Shared-card views and bounded Fortran numbers

The [196-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch8.csv) and [56-row both-order confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch8_seq_confirmation.csv) preserve file/full-mesh digests across both stages and all seven configurations. Six readers (LS-DYNA, Ansys coded databases, Marc, Radioss, Patran and UNV) use core-private card/token views and short terminated number buffers; Nastran also uses the bounded numeric counterpart while keeping its reassembled logical cards owned. The installed `keyword_card.hpp` owning API is unchanged. Direct tests compare values, signed zero, error messages, D/implicit exponents, range limits, embedded NULs and stack/owned-buffer boundaries against that API. No writer/public-header/signature/default changes; ABI 22 is unchanged. Source/module/settings archives are in `build/text-io-batch8-cards/`, against the preceding rebuilt modules.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| LS-DYNA | 171.6 → 160.0 ms | 891.7 → 916.4 ms | 2,841,428 → 2,328,212 | 11,024,492 → 9,029,996 |
| Ansys coded database | 152.4 → 146.6 ms | 603.5 → 563.7 ms | 4,840,073 → 4,700,105 | 18,726,691 → 18,199,843 |
| Marc deck | 147.1 → 124.7 ms | 581.9 → 473.4 ms | 3,938,765 → 2,806,066 | 15,231,347 → 10,860,888 |
| Radioss starter | 221.2 → 245.5 ms | 1210.2 → 1198.6 ms | 5,267,765 → 4,882,853 | 20,742,055 → 19,246,183 |
| Patran neutral | 288.2 → 294.0 ms | 1414.9 → 1821.8 ms | 5,611,802 → 5,611,802 | 21,721,422 → 21,721,422 |
| Nastran | 197.9 → 213.2 ms | 839.1 → 895.8 ms | 6,988,158 → 6,754,878 | 26,996,182 → 26,055,382 |
| UNV | 91.2 → 103.1 ms | 374.7 → 400.9 ms | 5,237,200 → 5,237,200 | 20,251,694 → 20,251,694 |

Initial regressions are retained, including Patran L's reader 1414.88→1821.78 ms and unchanged writer 1221.52→1413.31 ms. Confirmation reproduces reader gains for LS-DYNA, Ansys, Marc and Patran, with no material confirmed SEQ slowdown for the other three. Patran M reads are 293.46→263.01 and 289.81→264.15 ms, L 1330.39→1219.53 and 1274.99→1190.54 ms. Marc L reads are 582.27→457.77 and 566.54→465.27 ms. Nastran's small increases (M 193.94→197.97, L 784.05→796.93 ms in the reversed order) and all writer fluctuations remain in the confirmation; Nastran/Radioss/UNV have no speedup claim. UNV's benchmark takes the already migrated free-field mesh path, so unchanged allocation counts/bytes are expected; fixed-record fixtures cover its migrated paths. Patran's call counts stay identical while requested bytes fall from 703,906,827→457,390,491 (M) and 2,736,711,739→1,783,419,723 (L), primarily smaller token-vector storage. These are cumulative requests, not peak RSS. Marc post results and other non-mesh records are covered by fixtures, not those mesh timing rows.

The initial confirmation launch accidentally permitted an editable-install rebuild, which failed on the full `/tmp` filesystem before any confirmation timing row was collected. Its failure log remains in the archive; recovery explicitly disables editable rebuilds and uses project-local temporary storage with the same archived modules and measurement paths. The focused gates passed 908 Python tests (four optional skips) per SEQ/OpenMP/TBB module and 118 native tests per MESHIO/NATIVE/KRATOS backend. The remaining allocating Abaqus/Netgen tokenizers and Nastran logical-card storage are separate work, not claimed as closed here.

### Shared byte and record cursors

Eight format-private adapters now share the core-private `TextCursor`/`RecordCursor` implementations: Gmsh, VTK legacy, EnSight ASCII, UNV, MFEM, MDPA, GiD and Femap. They retain comments, quoting, binary positioning, diagnostics and any deliberately owned normalized names/tokens. Gmsh still reads integer identifiers through the floating path (`2.0` and `1e3`), and tests cover hexadecimal coordinates, signed zero, prefix position/failure behavior, long fields, embedded NULs and source replacement. Installed headers, writer code/bytes and public APIs are unchanged; ABI 22 is unchanged. The [224-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch9.csv) and [64-row both-order confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch9_seq_confirmation.csv) match file/full exposed-mesh digests across both stages and all seven configurations, against the preceding rebuilt modules with matching compiler commands. Source/module/settings archives are in `build/text-io-batch9-cursors/`.

| SEQ reader | M read before → after | L read before → after |
| --- | ---: | ---: |
| Gmsh 4.1 ASCII | 22.2 → 20.5 ms | 89.1 → 74.8 ms |
| VTK legacy ASCII | 19.9 → 16.6 ms | 78.2 → 60.0 ms |
| EnSight ASCII | 16.4 → 13.6 ms | 62.7 → 48.9 ms |
| UNV | 95.4 → 102.8 ms | 404.9 → 407.1 ms |
| MFEM | 113.5 → 129.1 ms | 854.5 → 861.9 ms |
| MDPA native | 31.8 → 36.0 ms | 125.3 → 130.7 ms |
| GiD ASCII | 126.4 → 140.9 ms | 694.5 → 662.1 ms |
| Femap neutral | 204.7 → 215.2 ms | 1078.1 → 970.4 ms |

Allocation calls and cumulative requested bytes are identical for every format/configuration: this is consolidation/bounded prefix parsing, not an allocation-cleanup claim. Both SEQ orders reproduce Gmsh, VTK and EnSight reader gains: Gmsh L 82.81→69.99 and 81.28→69.03 ms, VTK L 76.04→54.05 and 75.36→53.93 ms, EnSight L 58.35→44.40 and 58.66→44.82 ms. The other adapters are neutral within the retained fluctuations, not speedups; GiD's reversed-order increases (M 118.42→122.72, L 533.69→550.47 ms) oppose the first order's modest gains, while Femap L rises 915.60→922.10 and 918.92→923.10 ms. Initial regressions and unchanged-writer noise remain published, including Gmsh L writes 297.61→390.37 ms and VTK L confirmation writes 158.98→201.77 ms.

Gmsh 4.1 uses a directly tested single-type tetrahedral input, without changing its mixed-cell conformance rejection. MDPA is explicitly read through `_core.mdpa_read` at both stages: its public Python shim deliberately uses the Python reference and would not measure the native cursor. The CSV identifies that reader; its digest covers the standard mesh exposed by the binding, while native MDPA tests cover property/side-channel behavior. The initial input-selection and Python-MDPA digest failures remain in the archive, before any complete matrix was recorded. ASCII selection is explicit for Gmsh, VTK and EnSight; binary/other grammar paths are covered by fixtures, not those timing rows. Focused gates passed 1,147 Python tests with one expected failure per SEQ/OpenMP/TBB module, 240 native tests per MESHIO/NATIVE/KRATOS backend and 174 ownership/compatibility tests on the archived baseline SEQ module.

### Remaining deck-token views

Abaqus comma fields/data-section rows, Netgen whitespace fields, Nastran logical-card chunks/fields and FLAC3D ASCII rows now use bounded views. Nested include sources and inflated gzip buffers remain live through parsing. Ordinary Nastran large fields are adjacent source views; tolerated mixed free/fixed continuations retain stable owned concatenations in a deque rather than extending a view across commas. Duplicates, trailing empty fields, numeric-prefix leniency, names/sets, connectivity and writers are unchanged. The [112-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch10.csv) and [32-row both-order confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch10_seq_confirmation.csv) preserve file/full-mesh digests across stages and all seven configurations. They compare the preceding rebuilt modules with matching compiler commands/settings; archives are in `build/text-io-batch10-tokens/`. No installed headers/public APIs changed; ABI 22 is unchanged.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| Abaqus | 86.0 → 52.1 ms | 335.7 → 198.3 ms | 2,407,418 → 1,613,016 | 9,270,901 → 6,220,739 |
| Nastran | 233.7 → 196.1 ms | 916.9 → 723.0 ms | 6,754,878 → 6,171,676 | 26,055,382 → 23,828,820 |
| Netgen | 59.0 → 38.7 ms | 232.8 → 141.4 ms | 1,916,854 → 1,426,326 | 7,394,529 → 5,518,201 |
| FLAC3D ASCII | 70.2 → 41.6 ms | 285.3 → 153.7 ms | 2,220,781 → 818,521 | 8,568,429 → 3,170,489 |

Both SEQ orders reproduce reader gains: Abaqus L 320.06→179.13 and 314.77→177.55 ms, Nastran L 822.18→655.01 and 811.48→662.90 ms, Netgen L 219.87→136.29 and 219.46→136.82 ms, FLAC3D L 277.26→147.94 and 272.31→147.93 ms. All four reduce allocation calls and cumulative requested bytes in every configuration. SEQ L requested bytes fall from 1,068,508,549→657,547,999 (Abaqus), 2,432,190,351→1,703,386,391 (Nastran), 792,157,678→473,771,897 (Netgen) and 782,706,085→201,687,829 (FLAC3D); these are cumulative requests, not peak RSS. Unchanged-writer noise remains published, including reversed-order Abaqus L writes 131.75→164.42 ms and Netgen L 265.34→289.25 ms; no writer speedup is claimed.

Focused tests pass 346 Python cases per SEQ/OpenMP/TBB module and 60 native cases per MESHIO/NATIVE/KRATOS backend. The archived baseline also passes 187 ownership/compatibility cases, including long native prefixes, source replacement, 300 mixed-format Nastran joins, nested Abaqus includes and Netgen gzip. The native Abaqus include-local/global id behavior predates this batch and differs from the Python reference for the cross-include set in that test; its expected data is pinned directly rather than claiming new reference compatibility. Gzip, binary FLAC3D and richer set/property paths are fixture-covered but not measured by the ASCII mesh rows.

### Source-copy removal and temporary ownership guards

DEX numeric tokens now view the source and use bounded prefix parsing; D/d-exponent normalization uses a short terminated stack buffer or an owned fallback for long tokens. Gmsh time/metadata headers, OBJ trimmed rows and OpenFOAM vector/field text retain existing source views rather than first constructing strings. PLY's ASCII face path names its row owner explicitly. This is **not a dangling-read crash fix**: the preceding `TextStream(std::string&&)` already moved temporary strings into `mOwned`. That owning overload is retained and directly tested with short and long temporaries. A const owning temporary, which cannot move into the owner, is now rejected; the genuinely borrowing `TextCursor` also rejects owning rvalues. Public APIs, installed headers, writer code/bytes and ABI 22 are unchanged.

The [140-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch11.csv) and [40-row both-order confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch11_seq_confirmation.csv) preserve file/full-mesh digests against the preceding rebuilt modules and across all seven configurations, with matching compiler commands/settings. Archives, the corrected ownership audit and the retained test-key failure/recovery are in `build/text-io-batch11-lifetimes/`. Gmsh timings select ASCII; OBJ, OpenFOAM and DEX also use text paths. PLY timing uses its **default binary** writer/reader, not an ASCII performance claim; ASCII faces are exercised by its fixtures and source-replacement tests. OpenFOAM field-copy removal is fixture-covered, not timed by the geometry-only mesh input.

| SEQ reader | M read before → after | L read before → after | M allocation calls before → after | L allocation calls before → after |
| --- | ---: | ---: | ---: | ---: |
| Gmsh 4.1 ASCII | 18.4 → 21.4 ms | 70.2 → 76.6 ms | 56 → 56 | 45 → 45 |
| OBJ | 2.60 → 2.60 ms | 6.33 → 6.39 ms | 64,100 → 44,180 | 161,286 → 108,986 |
| PLY binary | 2.01 → 1.97 ms | 4.59 → 4.97 ms | 132,377 → 132,377 | 326,779 → 326,779 |
| OpenFOAM geometry | 212.7 → 225.4 ms | 874.5 → 880.6 ms | 8,565,369 → 8,565,369 | 33,499,026 → 33,499,026 |
| DEX | 8.98 → 7.89 ms | 36.75 → 30.09 ms | 186,570 → 140,042 | 702,414 → 526,926 |

DEX gains reproduce in both SEQ orders (M 8.57→6.99 and 8.46→7.00 ms, L 35.21→29.82 and 34.89→29.30 ms). OBJ L reads are 6.07→5.77 and 6.07→5.74 ms; other copy-removal paths are neutral or fluctuating, not reader speedup claims. The initial Gmsh slowdown is much smaller in confirmation (M 19.47→20.20 and 19.34→19.72 ms, L 69.01→68.90 and 69.12→69.51 ms); PLY M changes direction between orders (2.02→1.85 and 1.99→2.28 ms). All observed timing rows remain published. In particular, unchanged OBJ M writes increase in both orders (6.14→6.52 and 5.78→6.64 ms), an unfavorable observation requiring follow-up rather than a broad no-writer-regression claim. DEX and OBJ reduce cumulative allocation requests in all configurations; SEQ L bytes fall 52,300,098→46,859,989 and 10,825,536→9,407,320 respectively. Gmsh, PLY binary and OpenFOAM geometry allocations/bytes are unchanged.

The focused gates pass 615 Python tests with one optional skip per SEQ/OpenMP/TBB module, 78 selected native cases per MESHIO/NATIVE/KRATOS backend (one external `checkMesh` test skipped), and 201 source-ownership cases on the archived baseline SEQ module. Seven standalone cursor parity/lifetime tests pass AddressSanitizer and UndefinedBehaviorSanitizer. DEX long exponents, signed zero and embedded-NUL prefixes preserve native semantics; source replacement checks both mapped and buffered reads in fresh processes.

### Dtype-hoisted OFF, IP, FLUX and PERMAS writers

Roadmap §3.1.2's first writer batch. The OFF, IP, FLUX and PERMAS writers build one core-private `detail::DoubleView`/`detail::Int64View` per point, connectivity or reference array before the row loop, instead of calling `read_double`/`read_int` (a `dispatch_dtype` switch) per element. The view points into the array when its dtype already is float64/int64 and otherwise makes one converted copy, element for element as `read_double`/`read_int` convert it, so the written bytes cannot change. Readers are untouched. The change lives in non-inline `.cpp` bodies and a private header: no installed header, signature or layout changes, and C++ ABI 22 is unchanged.

The [112-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch12_float64_int64.csv) and [32-row two-round confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch12_float64_int64_seq_confirmation.csv) use the harness's canonical float64/int64 inputs, the zero-copy case, through strict Python dispatch. File and full-mesh digests agree across stages and all seven configurations. Reader and writer allocation calls and requested bytes are identical before and after in every configuration: canonical inputs allocate no view storage.

| SEQ writer | M write, round 1 | M write, round 2 | L write, round 1 | L write, round 2 |
| --- | ---: | ---: | ---: | ---: |
| OFF | 6.64 → 6.29 ms | 6.98 → 6.88 ms | 13.07 → 13.87 ms | 14.23 → 13.21 ms |
| IP | 4.09 → 4.25 ms | 4.60 → 4.51 ms | 9.92 → 10.50 ms | 10.56 → 9.87 ms |
| FLUX | 229.32 → 224.40 ms | 231.05 → 225.72 ms | 850.81 → 860.19 ms | 895.45 → 863.10 ms |
| PERMAS | 73.23 → 74.44 ms | 81.27 → 74.05 ms | 287.84 → 300.61 ms | 302.76 → 275.20 ms |

These timings are **neutral**: every L row changes direction between rounds, and the writers spend their time formatting numbers, not dispatching on the dtype. No writer speedup is claimed for canonical inputs. The unchanged readers fluctuate the same way (PERMAS L 150.38→158.57 and 153.02→155.99 ms; FLUX L 293.26→301.37 and 389.78→287.40 ms), and all rows remain published. The hoist pays off for non-canonical inputs (float32 points, int32 connectivity), where the per-element switch is replaced by one parallel conversion. `test_text_io_dtypes.cpp` and `test_text_io_dtypes.py` pin byte identity across all ten dtypes and in 2-D and 3-D, and check that a caller's arrays are not modified.

### Dtype-hoisted Gmsh, FEBio, Z88, Patran, Femap and MDPA writers

Roadmap §3.1.2's second writer batch, in the same shape as the [first](#dtype-hoisted-off-ip-flux-and-permas-writers): the Gmsh 2.2/4.1 (ASCII and binary), FEBio, Z88, Patran, Femap and MDPA writers read their points, connectivity, per-cell tags/types/properties and data arrays through one private `detail::DoubleView`/`detail::Int64View` per array, instead of a `read_double`/`read_int` dtype switch per element. Z88's constraint and surface-load arrays, MDPA's per-value formatter (now a small array-level helper) and Femap's mesh fingerprint use views too. Readers are untouched. The change is in non-inline `.cpp` bodies and a private header, so installed headers and C++ ABI 22 are unchanged.

The [168-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch13_float64_int64.csv) (SEQ at one thread; OpenMP and TBB at 1/4/8) and the [48-row two-round confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch13_float64_int64_seq_confirmation.csv) use the canonical float64/int64 benchmark inputs, where a view is zero-copy. Gmsh timing selects its ASCII 4.1 path; the binary paths and the 2.2 writer are covered by the dtype tests. Written-file and parsed-mesh SHA-256 values agree across stages, backends and thread counts, and reader and writer allocation calls and requested bytes are identical before and after in every configuration: canonical inputs allocate no view storage.

| SEQ writer | M write, round 1 | M write, round 2 | L write, round 1 | L write, round 2 |
| --- | ---: | ---: | ---: | ---: |
| Gmsh 4.1 ASCII | 101.3 → 99.9 ms | 100.3 → 91.7 ms | 387.5 → 386.1 ms | 383.9 → 384.4 ms |
| FEBio | 79.4 → 75.7 ms | 81.3 → 76.4 ms | 312.2 → 300.6 ms | 310.0 → 305.2 ms |
| Z88 | 170.1 → 175.6 ms | 172.0 → 172.7 ms | 703.3 → 687.6 ms | 674.2 → 675.6 ms |
| Patran | 472.5 → 482.2 ms | 480.7 → 479.4 ms | 1859.0 → 1892.4 ms | 1873.5 → 1831.7 ms |
| Femap | 201.4 → 224.2 ms | 208.3 → 210.5 ms | 799.4 → 846.0 ms | 862.7 → 833.0 ms |
| MDPA | 136.9 → 138.2 ms | 133.6 → 127.4 ms | 514.7 → 525.9 ms | 486.3 → 514.2 ms |

These timings are **neutral**: FEBio writes are the only ones that improve in all four cells (about 1.5–5%); the others change direction between rounds, and Femap's and MDPA's first-round increases are not reproduced in round 2 but are retained. The writers spend their time formatting numbers, so no canonical-input speedup is claimed. The unchanged readers fluctuate by more than the writers do (Femap L 1850.3 → 1472.8 and 1805.0 → 1784.9 ms; Z88 L 639.2 → 761.4 and 750.1 → 764.5 ms), which bounds how much any one cell can be trusted. All rows remain published. The hoist matters for non-canonical inputs (float32 points, int32 connectivity), where the per-element switch becomes one parallel conversion.

`test_text_io_dtypes.cpp` and `test_text_io_dtypes.py` now pin byte identity against canonical storage across all ten dtypes, in 2-D and 3-D, for every writer in both batches, and check that the caller's arrays are not modified. NATIVE and KRATOS ingest arrays as canonical float64/int64, so on those backends the check exercises the same path through converted copies.

Measured on this session's container (4 cores, GCC 13.3 with `-O3 -DNDEBUG -ffp-contract=off`, SEQ/OpenMP/TBB modules built from the same tree), seven repeats after one warmup, TBB capped with `tbb::global_control` and OpenMP with `OMP_NUM_THREADS`; absolute times are not comparable with the earlier batches' machine. The first matrix hashed MDPA's parsed `properties_0` dictionary through its pointer bytes, which varied between processes while every written file was identical; the digest now hashes the dictionary's text and MDPA was re-measured, so the published MDPA rows come from that second run and the other formats from the first.

### Dtype-hoisted CGNS, MED, libMesh, PCD, GiD and glTF

Roadmap §3.1.2's third batch. These formats read their points, connectivity, offsets, tags and data through one private `detail::DoubleView`/`detail::Int64View` per array instead of a `read_double`/`read_int` dtype switch per element, in the writers and in the per-value loops of the CGNS, MED and PCD readers (MED's polyhedron and polygon offset tables, CGNS coordinate and connectivity columns, PCD's coordinate and normal columns). libMesh builds its per-block `p_level` views on first use, so only the blocks of written cells are touched; PCD's ASCII writer holds one view per output column; glTF's colour, attribute, normal and region loops are hoisted, and its per-cell `gltf_cell_ids` keeps its single read because a view per cell would cost more than the switch. The changes are in non-inline `.cpp` bodies and a private header, so installed headers and C++ ABI 22 are unchanged.

The [140-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch14_float64_int64.csv) (SEQ at one thread; OpenMP and TBB at 1/4/8) and the [40-row two-round confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch14_float64_int64_seq_confirmation.csv) use the canonical float64/int64 inputs through strict Python dispatch, on the HDF5-enabled modules. CGNS and MED outputs embed per-write HDF5 metadata that varies between processes, so their `file_sha256` is the digest of every dataset's name, dtype, shape and bytes; every other format hashes the file bytes. All digests, and the parsed-mesh digests, agree across stages, backends and thread counts, and reader and writer allocation calls and requested bytes are identical before and after in every configuration. glTF is write-only, so the round-trip harness cannot time it; it is covered by the dtype tests only.

| SEQ | M write, rounds 1 / 2 | L write, rounds 1 / 2 | M read, rounds 1 / 2 | L read, rounds 1 / 2 |
| --- | ---: | ---: | ---: | ---: |
| CGNS | 51.1 → 53.1 / 52.6 → 43.6 ms | 211.3 → 170.7 / 220.4 → 220.9 ms | 14.6 → 14.7 / 14.7 → 11.8 ms | 57.9 → 56.6 / 77.6 → 47.6 ms |
| MED | 8.5 → 8.5 / 8.5 → 8.4 ms | 35.7 → 35.5 / 59.7 → 33.7 ms | 2.4 → 2.4 / 2.4 → 2.6 ms | 7.1 → 7.6 / 28.4 → 8.1 ms |
| libMesh | 101.1 → 95.9 / 93.0 → 94.8 ms | 376.7 → 352.1 / 408.7 → 413.3 ms | 137.2 → 157.1 / 173.7 → 161.4 ms | 620.9 → 708.8 / 633.8 → 716.7 ms |
| PCD | 0.5 → 0.7 / 0.5 → 0.7 ms | 0.9 → 0.8 / 1.0 → 0.7 ms | 0.2 → 0.2 / 0.2 → 0.2 ms | 0.5 → 0.5 / 0.5 → 0.4 ms |
| GiD | 120.0 → 119.1 / 124.0 → 129.0 ms | 482.8 → 491.5 / 470.9 → 495.6 ms | 201.9 → 194.3 / 194.4 → 198.3 ms | 902.5 → 898.7 / 872.0 → 843.5 ms |

These timings are **neutral**, and two observations are unfavorable and retained rather than explained away. libMesh L **reads** are about 12% slower in both orders (620.9 → 708.8 and 633.8 → 716.7 ms) although the libMesh reader code is untouched in this batch, so this is not attributable to the hoist and remains open for follow-up (code layout or another cause has not been ruled out). PCD M **writes** rise by 0.2 ms in both rounds (0.5 → 0.7 ms), while L changes direction; at sub-millisecond scale this is retained as an observation, and no PCD speedup is claimed. The CGNS and MED rows include 2–4x outliers in single cells (MED L reads 28.4 ms, CGNS L reads 77.6 ms) that appear only in the second round's before run; their cause was not isolated, and they are the reason no CGNS or MED claim is made. The hoist pays off for non-canonical inputs, where the per-element switch becomes one parallel conversion.

A first measurement of this batch caught two allocation regressions before publication, which were fixed rather than documented as expected: the PCD reader made a converted double copy of every float32 coordinate column (+3 allocation calls, up to +436 KB requested), and the CGNS reader's `std::deque` of coordinate views cost two allocations. PCD now converts each column in place with one dtype dispatch per column and CGNS uses a fixed array; the published matrix is the rerun, and the same harness change (dataset digests for the HDF5 outputs) applies to both stages. `test_text_io_dtypes.cpp` and `test_text_io_dtypes.py` pin libMesh, GiD and glTF byte for byte against canonical storage across all ten dtypes, and PCD, CGNS and MED, which record each array's dtype in the file, by round-tripped values; every writer is also checked to leave the caller's arrays untouched.

Measured in the same container and with the same build settings as the [previous batch](#dtype-hoisted-gmsh-febio-z88-patran-femap-and-mdpa-writers), with HDF5 enabled and NetCDF disabled, seven repeats after one warmup.

### Dtype-hoisted OBJ, STL, PLY, TetGen, UGRID, DOLFIN, FreeFEM, AVS-UCD, WKT, Triangle, SVG and TikZ writers

Roadmap §3.1.2's fourth batch, the simple text writers. They read points, connectivity, tags and data through one private `detail::DoubleView`/`detail::Int64View` per array instead of a `read_double`/`read_int` dtype switch per element. Arrays that were looked up by name or block inside a row loop (Triangle, TetGen, AVS-UCD, FreeFEM) get one view before the loop; an array absent for a block keeps its original fallback value, so no view is made for it. The PLY writer holds one view per scalar point property, of the kind its dtype is written as; the PLY reader's per-column loop and scalar header read are unchanged. The changes are in non-inline `.cpp` bodies and a private header, so installed headers and C++ ABI 22 are unchanged.

The [252-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch15_float64_int64.csv) (SEQ at one thread; OpenMP and TBB at 1/4/8) and the [72-row two-round confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch15_float64_int64_seq_confirmation.csv) cover the nine formats the round-trip harness can time, on the canonical float64/int64 inputs. Triangle writes 2-D points only and the harness inputs are 3-D, and SVG and TikZ are write-only, so those three are covered by the dtype tests alone. Written-file and parsed-mesh SHA-256 values agree across stages, backends and thread counts, and reader and writer allocation calls and requested bytes are identical before and after in every configuration. The before modules are built from `d545e00`, and the after modules from the same tree plus the batch's diff.

| SEQ | M write, rounds 1 / 2 | L write, rounds 1 / 2 | M read, rounds 1 / 2 | L read, rounds 1 / 2 |
| --- | ---: | ---: | ---: | ---: |
| AVS-UCD | 145.33 → 143.51 / 146.99 → 148.27 ms | 568.63 → 554.35 / 558.62 → 539.13 ms | 85.16 → 87.23 / 80.03 → 87.66 ms | 337.33 → 334.77 / 328.72 → 335.81 ms |
| DOLFIN | 240.56 → 239.58 / 239.59 → 235.01 ms | 937.75 → 934.54 / 926.88 → 936.87 ms | 211.29 → 209.22 / 211.74 → 205.76 ms | 836.79 → 819.79 / 816.98 → 803.70 ms |
| FreeFEM | 119.80 → 122.17 / 128.09 → 117.68 ms | 468.92 → 476.48 / 466.23 → 467.15 ms | 65.68 → 64.26 / 66.08 → 65.03 ms | 265.27 → 256.29 / 263.18 → 254.60 ms |
| OBJ | 8.16 → 8.30 / 8.07 → 7.97 ms | 19.71 → 20.58 / 18.95 → 19.71 ms | 5.06 → 5.23 / 5.06 → 5.29 ms | 12.63 → 13.62 / 12.47 → 13.10 ms |
| PLY | 2.21 → 2.16 / 2.30 → 2.10 ms | 4.82 → 5.29 / 5.09 → 4.85 ms | 4.01 → 3.95 / 3.84 → 3.94 ms | 9.62 → 9.85 / 9.40 → 9.87 ms |
| STL | 47.31 → 49.84 / 54.56 → 47.65 ms | 129.59 → 120.00 / 119.78 → 118.93 ms | 22.93 → 23.02 / 23.00 → 22.81 ms | 60.44 → 57.93 / 56.45 → 57.31 ms |
| TetGen | 125.03 → 122.04 / 129.69 → 118.69 ms | 480.00 → 473.45 / 483.45 → 469.04 ms | 110.68 → 116.20 / 116.88 → 114.66 ms | 518.14 → 518.21 / 500.29 → 502.56 ms |
| UGRID | 96.07 → 96.28 / 101.01 → 95.72 ms | 377.36 → 362.46 / 370.52 → 363.86 ms | 59.16 → 59.42 / 62.89 → 60.25 ms | 237.63 → 239.00 / 236.66 → 240.33 ms |
| WKT | 44.50 → 42.76 / 44.07 → 43.32 ms | 107.75 → 109.45 / 109.27 → 109.30 ms | 25.23 → 23.49 / 23.44 → 23.21 ms | 59.75 → 60.75 / 59.57 → 58.55 ms |

These timings are **neutral**. Most writer cells move by a few percent in either direction, and the writers spend their time formatting numbers, so no canonical-input speedup is claimed. Two retained observations point the same way in both rounds. OBJ L writes are about 4% slower (19.71 → 20.58 and 18.95 → 19.71 ms); this is the writer follow-up promised by the [OBJ M-write observation](#source-copy-removal-and-temporary-ownership-guards), whose M writes are now neutral (8.16 → 8.30 and 8.07 → 7.97 ms), so that earlier increase is not reproduced. The unchanged OBJ reader moves by a similar amount in the same direction (L 12.63 → 13.62 and 12.47 → 13.10 ms), which suggests a shift common to the module rather than a writer effect, but this was not isolated. The hoist pays off for non-canonical inputs, where the per-element switch becomes one parallel conversion.

`test_text_io_dtypes.cpp` and `test_text_io_dtypes.py` extend the earlier batches to these writers. Every file a writer produces, including companions such as TetGen's `.ele` and DOLFIN's mesh-function files, is compared with canonical storage across all ten dtypes. UGRID (integer labels), AVS-UCD (integer materials) and DOLFIN (`float` versus `int` mesh functions) choose their output by whether an array is float or integer, so they are compared with the same class in float64 or int64 rather than always float64/int64. PLY records property dtypes in its header and is checked by round-tripped values.

### Dtype-hoisted SU2, Netgen, Elmer, MPHTXT, Code_Aster, Nastran, Tecplot, UNV, Fluent and Radioss writers

Roadmap §3.1.2's fifth batch, the deck and structured-text writers. They read points, connectivity, tags and data through one private `detail::DoubleView`/`detail::Int64View` per array instead of a `read_double`/`read_int` dtype switch per element. Writers that address cells by `(block, row)` (SU2's zones and markers, Elmer's partition labels, Fluent's `ansys:zone`, Radioss's cards and sides) keep one view per block, made on first use, so a block the original never read cannot start throwing. Tecplot's per-component columns, UNV's field blocks and Netgen's index and identification tables are viewed once per array. Per-cell helpers whose caller cannot hold a view (Fluent's `fl_ring`) and single scalar header reads keep their `read_int`. The changes are in non-inline `.cpp` bodies and a private header, so installed headers and C++ ABI 22 are unchanged.

The [280-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch16_float64_int64.csv) (SEQ at one thread; OpenMP and TBB at 1/4/8) and the [80-row two-round confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch16_float64_int64_seq_confirmation.csv) cover all ten formats on the canonical float64/int64 inputs; Elmer's output is a directory, so its file digest covers every file in it. Written-file and parsed-mesh SHA-256 values agree across stages, backends and thread counts. The before modules are built from `01aa7d6` and the after modules from `5f09e29`.

**Allocations.** Reader allocation calls and requested bytes are identical before and after everywhere. Writer allocation calls are not quite identical: the per-block view caches are vectors sized by the number of cell blocks, which add a **constant** number of allocation calls per write, independent of mesh size and thread count: +2 for SU2 (34 → 36 on M, 36 → 38 on L; about 80 bytes), +1 for Fluent and +1 for Radioss. The Fluent writer's allocation count also varies by a few calls between repeats at several threads in the unchanged before module too (for example 8,823,343, 8,823,321 and 8,823,343 for three repeats), so the harness records the median of three repeats and tolerates 0.01%; any larger spread would fail the run.

| SEQ | M write, rounds 1 / 2 | L write, rounds 1 / 2 | M read, rounds 1 / 2 | L read, rounds 1 / 2 |
| --- | ---: | ---: | ---: | ---: |
| Fluent | 568.2 → 614.0 / 578.7 → 570.6 ms | 2421.0 → 2596.6 / 2454.7 → 2402.7 ms | 699.3 → 816.2 / 692.8 → 711.4 ms | 3332.2 → 4022.4 / 3189.1 → 3282.8 ms |
| Code_Aster | 88.6 → 104.0 / 93.1 → 86.6 ms | 349.6 → 354.2 / 351.5 → 356.4 ms | 355.9 → 366.1 / 355.4 → 316.0 ms | 1612.8 → 1840.9 / 1685.4 → 1600.3 ms |
| Elmer | 104.9 → 109.5 / 104.1 → 102.4 ms | 414.3 → 448.5 / 408.0 → 405.9 ms | 133.5 → 156.5 / 133.2 → 133.9 ms | 648.7 → 801.1 / 597.3 → 574.6 ms |
| MPHTXT | 68.9 → 69.9 / 67.7 → 66.1 ms | 276.1 → 281.9 / 275.5 → 264.2 ms | 41.8 → 48.8 / 42.9 → 43.9 ms | 202.7 → 221.8 / 197.3 → 202.6 ms |
| Nastran | 645.0 → 690.5 / 660.7 → 643.0 ms | 2685.7 → 2560.8 / 2552.0 → 2522.2 ms | 383.8 → 392.4 / 377.9 → 383.1 ms | 1697.3 → 1548.8 / 1538.1 → 1528.4 ms |
| Netgen | 113.1 → 123.6 / 117.9 → 114.9 ms | 461.3 → 466.1 / 440.7 → 442.3 ms | 84.1 → 90.4 / 82.8 → 81.9 ms | 337.3 → 339.5 / 331.0 → 334.4 ms |
| Radioss | 656.3 → 716.0 / 661.9 → 683.0 ms | 2831.8 → 2684.0 / 2659.4 → 2666.0 ms | 508.1 → 527.1 / 502.9 → 505.4 ms | 2171.4 → 2112.8 / 2063.9 → 2054.6 ms |
| SU2 | 125.6 → 129.0 / 125.4 → 129.1 ms | 494.1 → 472.8 / 505.3 → 478.3 ms | 49.2 → 50.1 / 48.1 → 50.5 ms | 205.8 → 204.9 / 206.8 → 200.8 ms |
| Tecplot | 86.6 → 95.9 / 86.5 → 90.8 ms | 343.0 → 338.7 / 336.9 → 355.8 ms | 123.3 → 158.1 / 120.8 → 124.9 ms | 655.7 → 534.3 / 562.5 → 533.0 ms |
| UNV | 307.2 → 317.5 / 300.3 → 318.9 ms | 1178.6 → 1204.8 / 1249.0 → 1197.6 ms | 225.7 → 236.4 / 222.3 → 230.3 ms | 941.5 → 863.5 / 897.2 → 882.8 ms |

These timings are **neutral, and not separable from a measurement-order effect**. Across the twenty writer cells, round 1 (before measured first) has the after module slower by a median of +3.1% (16 of 20 cells slower), and round 2 (after measured first) has it faster by a median of −1.3% (8 of 20 slower): the module measured second in a round tends to be slower. The readers, which this batch does not touch, show the same pattern (median +4.2% in round 1 and +0.5% in round 2), so the writer differences are no larger than the drift seen in code that did not change. No writer speedup or slowdown is claimed; every row is retained.

The first run of this matrix stopped at 8 OpenMP threads because the harness required three identical allocation counts; the cause was the Fluent jitter described above, present in both modules, and the harness was relaxed as described rather than the row dropped. The finished stages were kept and the rest re-run in the same session. `test_text_io_dtypes.cpp` and `test_text_io_dtypes.py` extend the earlier batches to these writers, including integer tags that exercise the per-block lookups (`unv:pid`/`unv:mid`, `nastran:ref`, `radioss:part`, `mphtxt:geom`, `ansys:zone`, `gmsh:physical` for SU2). Every file a writer produces, walked recursively for Elmer, is compared with canonical storage across all ten dtypes; SU2 and Netgen choose their region tags by whether an array is float or integer, so they are compared with the same class in float64 or int64.

### Dtype-hoisted VTKHDF, MFEM, Marc, FLAC3D, EnSight, XDMF, LS-DYNA, MFM, DEX, H5M, MFF, VTP, VTS, OpenFOAM, XYZ and MDPA-table loops

Roadmap §3.1.2's sixth batch, the remaining per-element loops. After the earlier batches the roughly 123 remaining `read_double`/`read_int` calls were classified: single header or scalar values, small name decodes, one-cell lookups and per-call helpers stay (glTF's `gltf_cell_ids`, Fluent's `fl_ring`, the PLY reader's coordinate columns, most of CGNS's and Gmsh's reads). The per-element ones were hoisted: the VTKHDF, MFEM, Marc, FLAC3D, EnSight, LS-DYNA, MFM, DEX, MFF, VTP, VTS, OpenFOAM, XYZ and MDPA-table writers, the GiD HDF5 reader's column loops, XDMF's mixed-topology header scan, and Gmsh's periodic-pair validation. Where one array is read once in its own dtype (VTKHDF's piece merge and points, XDMF's integer values, H5M's connectivity shift) the dtype is switched once per array and values are converted straight into the destination, so no converted copy is added; elsewhere one view per array is made before the loop, and writers that look cells up by block keep one lazily made view per block. The changes are in non-inline `.cpp` bodies and a private header, so installed headers and C++ ABI 22 are unchanged.

The [420-row matrix](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch17_float64_int64.csv) (SEQ at one thread; OpenMP and TBB at 1/4/8) and the [120-row two-round confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_batch17_float64_int64_seq_confirmation.csv) cover the fifteen of these formats the round-trip harness can time, on the canonical float64/int64 inputs, on the HDF5-enabled modules. VTS needs a lattice mesh and OpenFOAM's hoisted loop needs boundary patches the harness input does not have, so VTS is covered by its existing tests only. HDF5-backed outputs (H5M, VTKHDF, XDMF's `.h5`) are digested by dataset name, dtype, shape and bytes, and H5M's `tstt/history` record, which holds the write's timestamp, is excluded; the first run of this matrix hashed it and showed a spurious file-digest difference, so H5M was re-measured alone with that fix and its published rows come from that rerun. Written-file and parsed-mesh SHA-256 values agree across stages, backends and thread counts. The before modules are built from `b75ff79` and the after modules from `b85ea7a`.

**Allocations.** Reader allocation calls and requested bytes are identical before and after everywhere. Writer allocation calls differ only by constants from the per-column and per-block cache vectors, independent of mesh size and thread count: +1 call (+40 bytes) for Marc and +2 calls (+240 bytes) for XYZ. One OpenFOAM configuration (8 OpenMP threads, M) shows −11 calls (−312 bytes), the same scheduling-dependent jitter seen in the Fluent writer, which the harness tolerates to 0.01% per repeat.

| SEQ | M write, rounds 1 / 2 | L write, rounds 1 / 2 | M read, rounds 1 / 2 | L read, rounds 1 / 2 |
| --- | ---: | ---: | ---: | ---: |
| DEX | 64.26 → 64.51 / 69.91 → 69.74 ms | 234.70 → 248.52 / 232.38 → 250.11 ms | 17.66 → 18.52 / 16.68 → 17.68 ms | 60.40 → 70.42 / 66.14 → 73.71 ms |
| EnSight | 7.28 → 5.92 / 11.15 → 6.31 ms | 27.81 → 25.88 / 31.95 → 22.76 ms | 2.99 → 3.24 / 3.80 → 2.96 ms | 10.27 → 15.09 / 9.21 → 9.76 ms |
| FLAC3D | 185.40 → 169.40 / 209.91 → 207.20 ms | 734.50 → 687.27 / 749.69 → 675.90 ms | 123.98 → 124.80 / 134.43 → 148.69 ms | 453.04 → 544.55 / 456.90 → 414.76 ms |
| H5M | 89.02 → 87.79 / 84.80 → 82.77 ms | 296.87 → 318.22 / 307.43 → 312.00 ms | 22.11 → 22.04 / 22.20 → 22.53 ms | 78.48 → 78.31 / 81.98 → 79.84 ms |
| LS-DYNA | 388.53 → 401.67 / 397.13 → 448.89 ms | 1841.16 → 1773.61 / 1824.26 → 1911.06 ms | 354.56 → 388.43 / 357.96 → 399.66 ms | 1799.80 → 1861.25 / 1814.12 → 1778.26 ms |
| Marc | 773.25 → 764.17 / 774.14 → 741.92 ms | 3192.52 → 3252.28 / 3113.02 → 3061.13 ms | 298.32 → 320.90 / 292.45 → 300.06 ms | 1300.57 → 1267.52 / 1309.63 → 1260.33 ms |
| MDPA | 169.81 → 169.23 / 173.44 → 164.79 ms | 669.97 → 663.68 / 668.42 → 650.02 ms | 1363.27 → 1542.71 / 1458.11 → 1386.98 ms | 5807.70 → 5684.09 / 5761.55 → 5864.17 ms |
| MFEM | 160.27 → 180.94 / 167.56 → 159.54 ms | 626.16 → 612.71 / 597.19 → 655.74 ms | 313.67 → 356.91 / 326.37 → 332.46 ms | 1450.34 → 1392.60 / 1422.43 → 1393.20 ms |
| MFF | 1.04 → 0.36 / 0.84 → 0.85 ms | 0.51 → 0.72 / 0.32 → 0.43 ms | 0.02 → 0.02 / 0.02 → 0.03 ms | 0.03 → 0.03 / 0.02 → 0.03 ms |
| MFM | 280.44 → 278.73 / 255.71 → 244.07 ms | 979.18 → 955.38 / 973.95 → 967.21 ms | 153.79 → 152.87 / 171.66 → 151.89 ms | 667.60 → 631.27 / 612.28 → 648.01 ms |
| OpenFOAM | 908.34 → 920.43 / 911.14 → 946.15 ms | 3816.32 → 3911.22 / 3671.21 → 3898.58 ms | 480.02 → 476.51 / 458.78 → 499.93 ms | 2132.10 → 2117.31 / 1948.20 → 1995.52 ms |
| VTKHDF | 105.88 → 104.19 / 109.13 → 103.78 ms | 430.31 → 404.18 / 386.89 → 401.58 ms | 33.79 → 32.39 / 33.49 → 30.76 ms | 130.12 → 142.52 / 136.73 → 143.21 ms |
| VTP | 20.82 → 19.75 / 21.58 → 19.71 ms | 48.56 → 53.38 / 50.71 → 60.60 ms | 2.52 → 2.59 / 2.85 → 2.39 ms | 6.12 → 6.24 / 5.86 → 6.47 ms |
| XDMF | 78.61 → 83.25 / 78.19 → 74.59 ms | 282.97 → 261.65 / 263.94 → 267.14 ms | 18.95 → 18.72 / 18.60 → 17.98 ms | 63.16 → 63.08 / 63.29 → 66.79 ms |
| XYZ | 12.24 → 7.35 / 7.64 → 7.24 ms | 16.25 → 16.04 / 16.75 → 20.04 ms | 2.34 → 1.99 / 2.32 → 2.17 ms | 4.86 → 4.79 / 4.85 → 5.67 ms |

These timings are **neutral**. Across the thirty writer cells the median change is about −1.2% in round 1 (before measured first; 11 of 30 cells slower) and −1.0% in round 2 (after measured first; 13 of 30 slower), with no order effect like the one in the [previous batch](#dtype-hoisted-su2-netgen-elmer-mphtxt-code-aster-nastran-tecplot-unv-fluent-and-radioss-writers); the readers, which are mostly untouched, move by +0.3% and +2.1%. Individual cells scatter by several percent to tens of percent in both directions. No writer speedup or slowdown is claimed; every row is retained. The MFF cells are sub-millisecond and meaningless as ratios. DEX L looked slower in both rounds for both its hoisted writer (234.70 → 248.52 and 232.38 → 250.11 ms) and its untouched reader (60.40 → 70.42 and 66.14 → 73.71 ms), so it was re-measured alone in three interleaved before/after rounds of seven repeats: the medians are writes 260.9 → 237.6 ms and reads 69.2 → 70.4 ms, so the first observation does not reproduce.

The first run of this matrix stopped when its background time limit was reached after all fourteen main stages; the two confirmation rounds were then run from the same modules. `test_text_io_dtypes.cpp` and `test_text_io_dtypes.py` extend the earlier batches to these writers: EnSight (ASCII and binary), FLAC3D (ASCII and binary), DEX, MFM, Marc, LS-DYNA, MFEM, MFF and XYZ byte for byte, and VTP, VTKHDF, H5M and XDMF, which record dtypes in the file, by round-tripped values. H5M stores connectivity as Int32/Int64/UInt32/UInt64 only, so its round-trip test skips the other index dtypes.

### WASM size after dtype hoisting

Roadmap §3.1.2. Each `dispatch_dtype` site instantiates its body once per dtype, so the hoisting batches could have grown the WASM artifacts. The `wasm.yml` job's *Report artifact size* step answers it: v16.30.0, released before any batch, against v16.31.0, which carries all six.

| Artifact | v16.30.0 | v16.31.0 | Change |
| --- | ---: | ---: | ---: |
| `meshioplusplus_wasm.wasm` (SEQ) | 12,240,518 B | 12,229,812 B | −10,706 B (−0.09%) |
| `meshioplusplus_wasm_mt.wasm` (threaded) | 12,966,704 B | 12,961,386 B | −5,318 B (−0.04%) |

Both artifacts shrank (v16.31.0 also carries the text-cursor readers, so the figure is the net of both), so no site falls back to one converting view. The figures come from the `wasm.yml` runs of the two tag pushes, 37109655002 and 37301176188.

### Dtype-hoisted gradient, diff, refine and convert_cells loops

Roadmap §3.3.2. `gradient`'s per-cell loader (`grad_load_cell`) read each corner's node id, coordinates and field values through `read_int`/`read_double`, and `diff` did the same per element for its array comparison, its cell connectivity and its unordered point correspondence; `refine` and `convert_cells` (`Elevate` and the subdividing modes) wrote each new point and point-data value through `write_double`. Each of those switched on the dtype once per value. Now each array is taken once through the existing `Int64View`/`DoubleView`, and the writes go through `DoubleSink`, a new write-side twin in the core-private `detail/typed_view.hpp`: a hot loop stores into a plain `double*`, and one `Commit()` converts the appended range into the destination with exactly `write_double`'s rounding and saturation. On a float64 destination the sink is the array itself and `Commit()` does nothing. The sink covers only the appended rows, so the copied originals are never round-tripped through `double` (that would corrupt an int64 array's large values). The changes are in `.cpp` bodies and a private header; installed headers and C++ ABI 22 are unchanged. `partition`'s dual-graph map was the only leftover of the roadmap item; it is [flat](#flat-dual-graph-in-partition) now.

New `meshioplusplus_bench_ops` rows give the loops something to measure: `gradient_gg` (Green-Gauss, which runs `grad_load_cell` on every cell; the existing `gradient` row is least squares), `diff` (the cube against its jittered twin), and `*_narrow` rows (`gradient_narrow`, `diff_narrow`, `refine_narrow`, `elevate_narrow`, `linearize_narrow`) that run on the same meshes stored as float32 points and data and int32 connectivity. On canonical float64/int64 input a view is zero-copy, so the gain there is only the removed per-element branch; the narrow rows are where a converted copy is made.

**Determinism.** The 88 rows of tiers M and L (162,000 and 750,000 tetrahedra), SEQ at one thread and OpenMP at 1, 4 and 8, all carry the digest of the pre-change run (`BASELINE=` sweep), and agree across backends and thread counts; [all 176 rows](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/dtype_hoist_ops.csv). TBB is not installed in the development container, so its leg was skipped. The container has four cores and is shared; the sweep above is a median of 3.

**SEQ is not slower.** A 3-run median scatters by up to 15 percent on rows whose code did not change (`linearize` read +9% and +17%), so the SEQ comparison was repeated with the old and new binaries interleaved: three rounds, each a median of seven runs, tier M, one thread.

| Row (M, 162,000 cells) | Before | After | Change |
| --- | ---: | ---: | ---: |
| `diff` | 23.06 ms | 20.13 ms | −12.7% |
| `diff_narrow` | 23.07 ms | 22.59 ms | −2.1% |
| `gradient_gg` | 117.64 ms | 111.60 ms | −5.1% |
| `gradient_narrow` | 115.02 ms | 118.04 ms | +2.6% |
| `gradient` (least squares) | 415.51 ms | 421.62 ms | +1.5% |
| `refine` | 97.50 ms | 96.94 ms | −0.6% |
| `refine_narrow` | 104.27 ms | 98.70 ms | −5.3% |
| `elevate` | 43.12 ms | 42.62 ms | −1.1% |
| `elevate_narrow` | 45.60 ms | 42.92 ms | −5.9% |
| `linearize` (unchanged code) | 3.55 ms | 3.52 ms | −1.1% |

`diff` gains about 13 percent, `gradient_gg` and the narrow `refine`/`elevate` rows gain about 5 percent, and nothing is slower beyond the noise (`linearize`, untouched, is the control and sits at −1%). The least-squares `gradient` row is dominated by the stencil fit, not by `grad_load_cell`. These are modest gains: the per-element switch was a predictable branch, and the real saving is the one that scales with narrow-dtype input. The OpenMP rows of the 3-run sweep scatter in both directions by more than the gains above, so no parallel speedup is claimed.

`test_typed_view.cpp` pins `DoubleSink` against `write_double` for all ten dtypes (rounding, saturation, NaN and infinities, an untouched prefix, an empty range); the existing gradient, diff, refine, convert_cells and operation-golden suites cover the call sites.

### Reused scratch in `gradient`, and reserved output in the surface and cleaning operations

Roadmap §3.2.2 and §3.2.3. `gradient` allocated about eight heap blocks per cell inside `parallel_for`: its gradient buffer, a `GradCell` (corners, values, mean and face rings), a `GradStencil` in the least-squares branch, and the Green-Gauss and least-squares accumulators. They are now `thread_local` and reset for every use; `grad_load_cell` already resets every member it fills, so no value carries over between cells and the arithmetic and its order are untouched. Four smaller changes follow the same rule of moving allocation without changing a result: `marching` (the engine under `isosurface` and `slice`) keeps its at-most-four-corner ring in a `std::array` and reserves its three staged output blocks from per-kind face counts; `clean` keeps its sorted-copy and coordinate vectors per thread; `feature_edges` reserves its output from the crease-edge count, which bounds what it keeps; and `convert_cells` reserves the polygon fan's exact size (an n-gon is n − 2 triangles). The polyhedron fan is left alone: its size is only known per cell, and reserving `size + extra` per cell would reallocate every cell and go quadratic. The changes are in `.cpp` bodies, so installed headers and C++ ABI 22 are unchanged.

New `meshioplusplus_bench_ops` rows: `gradient_surface` (Green-Gauss on the triangulated surface, the 2-D ring path) and `simplexify_ragged` (`convert_cells` Simplexify of the polyhedron-and-polygon mesh the `reorder_ragged` row uses).

**Determinism.** The 96 rows of tiers M and L (162,000 and 750,000 tetrahedra), SEQ at one thread and OpenMP at 1, 4 and 8, all carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 192 rows](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/scratch_reuse_ops.csv). TBB is not installed in the development container, so its leg was skipped. The container has four cores and is shared.

**SEQ is not slower.** A 3-run median scatters by tens of percent on this container, so each step was also measured with the old and new binaries interleaved: three rounds, each a median of seven runs, tier M, one thread.

| Row (M, 162,000 cells) | Before | After | Change |
| --- | ---: | ---: | ---: |
| `gradient` (least squares) | 412.59 ms | 305.12 ms | −26.0% |
| `gradient_gg` (Green-Gauss, 3-D) | 108.04 ms | 68.78 ms | −36.3% |
| `gradient_narrow` (float32/int32 input) | 110.64 ms | 67.93 ms | −38.6% |
| `gradient_surface` (2-D ring path) | 2.88 ms | 1.98 ms | −31.4% |
| `hessian` (two `gradient` passes) | 257.19 ms | 174.87 ms | −32.0% |
| `slice` | 8.32 ms | 7.71 ms | −7.3% |
| `isosurface` | 15.94 ms | 15.37 ms | −3.6% |
| `feature_edges` | 313.36 ms | 304.95 ms | −2.7% |
| `clean` / `clean_weld` | 81.31 / 187.44 ms | 82.05 / 185.65 ms | +0.9% / −1.0% |
| `simplexify_ragged` | 372.70 ms | 372.41 ms | −0.1% |

The gradient family gains 26 to 39 percent and reproduces in the full SEQ sweep at both sizes (−22% to −41% at M, −25% to −37% at L). The sweep's OpenMP rows at 4 threads, the core count, show the same family 15 to 33 percent faster, except `gradient_surface` at L, a 4 ms row, which is unchanged. The other changes are small or neutral: `slice`, `isosurface` and `feature_edges` gain a few percent, and `clean`, `clean_weld` and `simplexify_ragged` are neutral within noise, so those edits are kept only as removed allocations that cost nothing measurable. Single-measurement swings in the sweep that did not reproduce are not claimed: `undo_green` read −35% at M in one run and +1% in the interleaved re-measure (the change does not touch it). The 8-thread OpenMP rows oversubscribe the four cores and scatter run to run (`gradient_surface` at L read 16 to 24 ms over five repeats against a single 12 ms baseline run), so they cannot separate a change from noise and no 8-thread claim is made.

`thread_local` scratch keeps the capacity of the largest cell a thread has seen for the life of the thread; a cell's face rings are the only part that scales with the cell, so this is bounded by the largest polyhedron in the mesh.

### Scratch in the per-cell and per-polyhedron loops, and a CSR source list in `convert_cells`

Roadmap §3.2.2 and §3.2.3. Four loops allocated a vector per cell inside `parallel_for`: `quality`'s corner coordinates (and, for polyhedra, its face rings), `point_data_to_cell_data`'s node list, and the polyhedron node list of the centroid helpers in `interpolate` and `partition`. They are `thread_local` now and reset on every use (`cell_rings` and `read_corner_coords` clear their outputs on entry), so nothing carries over between cells. `davg_cell_nodes` also drops its per-polyhedron `std::unordered_set` for a linear scan that keeps first-seen order, which is the summation order, so the floating-point sums are unchanged. The `interpolate` and `partition` helpers keep their sort and unique, whose ascending order is their summation order.

`convert_cells` Simplexify of a polyhedron block now counts the raw faces once and reserves the tetrahedra, parent ids and source lists from that count, and stores the points each new point averages as one flat list with offsets (CSR) instead of one `std::vector` per new point, which was one heap block per face and per cell. `feature_edges` counts its skin faces before pushing their rings. `subdivide.cpp` kept the vector-of-vectors form until it got a `bench_ops` row; see [the next section](#csr-source-lists-in-subdivide). The changes are in `.cpp` bodies, so installed headers and C++ ABI 22 are unchanged; `read_corner_coords` keeps its exported signature, which is why `quality` uses scratch vectors and not `std::array`.

New `meshioplusplus_bench_ops` rows: `quality`, `quality_ragged`, `data_average`, `data_average_ragged`, `interpolate_cells` (a cell field of the ragged mesh onto itself, the path that reaches the centroid helper), `partition_ragged` (an 8-part space-filling-curve cut, so no KaHIP is needed) and `feature_edges_ragged`.

**Determinism.** The 88 rows of tiers M and L plus the 44 of tier S, SEQ at one thread and OpenMP at 1, 4 and 8, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 264 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/scratch_reuse_ops_2.csv). TBB is not installed in the development container, so its leg was skipped. The full C++ suite passes on the OpenMP build (1,810 of 1,816; the six skips are optional codecs, locales and tools).

**SEQ is not slower.** Interleaved old and new binaries, three rounds, each a median of seven runs, tier M, one thread:

| Row (M, 162,000 cells) | Before | After | Change |
| --- | ---: | ---: | ---: |
| `data_average` | 8.02 ms | 4.97 ms | −38.0% |
| `data_average_ragged` | 59.18 ms | 27.10 ms | −54.2% |
| `simplexify_ragged` | 327.61 ms | 278.75 ms | −14.9% |
| `quality_ragged` | 271.84 ms | 233.95 ms | −13.9% |
| `feature_edges` | 275.47 ms | 245.94 ms | −10.7% |
| `feature_edges_ragged` | 262.63 ms | 239.46 ms | −8.8% |
| `interpolate_cells` | 649.63 ms | 609.13 ms | −6.2% |
| `quality` | 53.05 ms | 49.90 ms | −5.9% |
| `partition` / `partition_ragged` | 47.07 / 172.19 ms | 46.41 / 170.00 ms | −1.4% / −1.3% |

The data-average and polyhedron rows gain the most, because they allocated per polyhedron; the tetrahedral `quality`, `partition` and `partition_ragged` rows are within noise, so those edits are kept as removed allocations that cost nothing measurable. `interpolate` read +12.6% in the same table, but its point-data path runs none of the changed code and six further interleaved rounds put it at +3% (0.239 against 0.232 s), inside the round-to-round scatter. The sweep's OpenMP rows at 4 threads are mixed at tier M (`quality` +23% in one run, −12% at L) and show no claim either way for the same reason: a 3-run median on this four-core shared container scatters by tens of percent, and the 8-thread rows oversubscribe it.

`thread_local` scratch keeps the capacity of the largest cell a thread has seen for the life of the thread, so it is bounded by the largest polyhedron in the mesh.

### CSR source lists in `subdivide`

Roadmap §3.2.2. `subdivide` kept the plain-average source nodes of each new apex point as one `std::vector<std::int64_t>` per polyhedron, a heap block per cell. It now stores them as one flat node list plus offsets, the form `convert_cells` Simplexify uses, and reserves the offsets by the block's cell count (at most one apex per cell). The point-data and coordinate averages read the slices in the same order, so the sums are unchanged. The change is in a `.cpp` body: installed headers and C++ ABI 22 are unchanged.

New `meshioplusplus_bench_ops` rows: `subdivide_ragged` (the polyhedron block of the ragged mesh, where every cell gets an apex) and `read_stl` (the ASCII STL reader over the surface mesh, which the registry writes as ASCII; it has no code change here and is the control for the noise below, and the baseline for the reader migration of §3.1.1.1). The registry read helper takes the mesh to write, so it also serves the surface rows.

**Determinism.** `subdivide_ragged` rows of tiers M and L, SEQ at one thread and OpenMP at 1 and 4, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 24 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/subdivide_csr.csv). TBB is not installed in the development container, so its leg was skipped.

**SEQ is not slower.** Interleaved old and new binaries, three rounds, each a median of seven runs, tier M, one thread:

| Round | Before | After |
| --- | ---: | ---: |
| 1 | 473.0 ms | 440.3 ms |
| 2 | 487.9 ms | 429.2 ms |
| 3 | 469.1 ms | 452.8 ms |
| Mean | 476.7 ms | 440.7 ms (−7.6%) |

The gain is small because the allocation was one block per polyhedron, while the per-face `child`, `face_nodes` and apex-triangle vectors of the same loop still allocated several blocks per face; [the next section](#flat-child-faces-in-subdivide) removes those. A single sweep of five runs at tier L gives 2.27 → 2.16 s on SEQ and 2.31 → 2.08 s on OpenMP at one thread, inside the noise of that harness (the unchanged `read_stl` row moves by up to ±10% between sweeps).

### Flat child faces in `subdivide`

Roadmap §3.2.2. The output loop of `subdivide` built, for every parent face of `m` nodes, a `std::vector<std::vector<std::int64_t>>` of child faces, a `face_nodes` vector for the original face and one three-node vector per apex triangle: `2 + m` heap blocks per child polyhedron. It then moved the nested result into `AddPolyhedronBlock`, whose nested overload counts and flattens it a second time. The staged block now holds the CSR triple `AddPolyhedronBlock` already takes (nodes, row offsets, face offsets), appended to directly, and moves it into the CSR overload. Child order, the order of faces inside a child (the original face, then the apex triangles in ring order) and every node id are unchanged. The change is in a `.cpp` body: installed headers and C++ ABI 23 are unchanged.

The three vectors, and the parent ids, are reserved once per block. A polyhedron input block states every cell's face and node counts, so its totals are summed exactly; a rectangular block repeats one cell shape, so the first cell's counts times the cell count serve as a hint. A parent cell with `F` faces and `S` ring nodes adds `F` children, `F + S` rows and `4S` nodes. No reserve is made per cell, which would defeat the geometric growth of the vectors.

**Determinism.** `subdivide_ragged` rows of tiers M and L, SEQ at one thread and OpenMP at 1 and 4, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 24 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/subdivide_flat_faces.csv). A regression test, `Subdivide.ChildLayoutIsPinnedForConvexNonConvexAndMixedInput`, pins the exact layout (every child, face and node in order) of a non-convex prism, a wedge, a polyhedron block subdivided a second time and a mixed two-block mesh, with digests taken from the nested-vector implementation. TBB is not installed in the development container, so its leg was skipped.

**SEQ is not slower.** Medians of five runs, one thread unless noted, before and after in separate sweeps on the same machine (the unchanged `read_stl` row is the control):

| Backend | Tier | Before | After |
| --- | --- | ---: | ---: |
| SEQ | M (162,000 cells) | 478.8 ms | 247.2 ms (−48%) |
| SEQ | L (750,000 cells) | 2453.3 ms | 1179.7 ms (−52%) |
| OpenMP, 1 thread | M | 471.9 ms | 245.6 ms (−48%) |
| OpenMP, 1 thread | L | 2114.7 ms | 1263.1 ms (−40%) |
| OpenMP, 4 threads | M | 544.6 ms | 266.0 ms (−51%) |
| OpenMP, 4 threads | L | 2389.3 ms | 1298.3 ms (−46%) |

`subdivide` is serial in its output loop, so OpenMP at four threads gains nothing over one thread; the gain is the same on every backend. The sweeps were not interleaved, but the change is several times the ±10% the control row moves between sweeps.

### CSR staging in `convert_cells`

Roadmap §3.2.2. `convert_cells` staged every polygon and polyhedron block it passes through unchanged (every ragged block `Linearize`, `Elevate` and `Simplexify` do not convert) as a `std::vector<std::vector<std::int64_t>>` of rows, or a vector of vectors of vectors of faces, a heap block per row and per face, then handed the nested result to `AddPolygonBlock` or `AddPolyhedronBlock`, whose nested overloads count and flatten it again; `Linearize` also remapped every id through the nest. `CcellsOutBlock` now holds the CSR triple those functions take (nodes, row offsets, face offsets), filled straight from the input block with exact reserves (the input states every row and face size), remapped as one flat array, and moved into the CSR overloads. Rows, faces and node ids come out in the same order. The change is in a `.cpp` body: installed headers and C++ ABI 23 are unchanged.

New `meshioplusplus_bench_ops` row: `linearize_ragged` (`Linearize` of the ragged mesh, where both blocks pass through, so the row is the copy and nothing else). A regression test, `ConvertCells.LinearizeRenumbersPolygonAndPolyhedronBlocksThroughThePrune`, pins the renumbering of both ragged blocks when the quadratic block beside them loses its mid-edge nodes, with expectations computed by hand and checked on the old and the new code.

**Determinism.** All 48 rows of `simplexify_ragged`, `linearize_ragged`, `linearize`, `elevate`, `linearize_narrow`, `elevate_narrow`, `agglomerate` and `read_stl` (tiers M and L, SEQ at one thread and OpenMP at 1 and 4) carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/convert_cells_csr.csv). TBB is not installed in the development container, so its leg was skipped.

**Medians of five runs, `linearize_ragged`:**

| Backend | Tier | Before | After |
| --- | --- | ---: | ---: |
| SEQ | M (162,000 cells) | 82.0 ms | 16.1 ms (−80%) |
| SEQ | L (750,000 cells) | 407.5 ms | 95.1 ms (−77%) |
| OpenMP, 1 thread | L | 444.6 ms | 95.5 ms (−79%) |
| OpenMP, 4 threads | L | 461.6 ms | 95.0 ms (−79%) |

The other rows that go through `convert_cells` (`simplexify_ragged`, `linearize`, `elevate` and the `_narrow` pair) do not pass a large ragged block through and move within the noise of the unchanged `read_stl` control, which swings by up to ±40% between sweeps on its few-millisecond rows. `simplexify_ragged` is +2% at tier L on SEQ: it converts its polygons rather than copying them.

**A null result: `agglomerate`.** The same staging struct and a nested `merged_cells` of one vector per external face are in `agglomerate.cpp`, and the roadmap listed them with this item. A rewrite to a flat store, with `agg_closed` taking a range of it, gave identical digests and a row of −5% to +2% on SEQ and OpenMP at one thread at tier L (the unchanged code ran −8% to +11% between two sweeps), so the allocations are not where `agglomerate` spends its time (the facet table and the grouping are). It was reverted rather than kept without a measured gain, and the numbers are in the CSV under `agglomerate_rewrite_reverted`. `Agglomerate.MergedLayoutIsPinnedWithAndWithoutCoplanarFusion` stays: it pins the exact layout, including fused coplanar rings and the reversed winding of faces seen from a group's far side, which no test pinned before.

### Pipeline row: what a shared facet table could save

Roadmap §3.3.1.1. A topology-preserving step followed by a step that reads the facets (`Smooth` then `ExtractSurface`) builds a facet table twice over the same cells: `smooth.cpp`'s boundary pass and `surface.cpp` each fill their own records (`SmoothFacetRecord`, `SurfaceFacetRecord`, with different payloads) and group them through `group_facet_slots`. The roadmap asked for a measurement before any layout was changed, so `meshioplusplus_bench_ops` gains the row `pipeline_smooth_surface` (a `Smooth` of ten iterations on the jittered volume, then `ExtractSurface`, through `run_pipeline_steps`). It changes no library code, so installed headers and C++ ABI 23 are unchanged.

**Determinism.** The row's digests agree across SEQ and OpenMP at 1 and 4 threads, tiers M and L ([all 18 rows](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/pipeline_smooth_surface.csv), with the `extract_surface` and `smooth_volume` rows it is made of).

**Medians of three runs, tier L (750,000 cells):**

| Backend | `extract_surface` | `smooth_volume` | `pipeline_smooth_surface` |
| --- | ---: | ---: | ---: |
| SEQ | 0.535 s | 12.29 s | 13.13 s |
| OpenMP, 1 thread | 0.527 s | 11.93 s | 12.49 s |
| OpenMP, 4 threads | 0.359 s | 3.36 s | 3.70 s |

**Where the time goes.** Temporary `steady_clock` timing around the record fill and the key grouping (not kept) gave, on SEQ at tier L, about 0.50 s of `extract_surface`'s 0.54 s (the table is the operation) and about 0.42 s of `smooth_volume`'s 12.3 s. A cache that spared the second reader its build would save at most about 0.47 s of the chain's 13.1 s on SEQ (3.6%), and at most all of `extract_surface` on four OpenMP threads (0.36 s of 3.70 s, 10%). It matters only when the step before the reader is cheap: with one smoothing iteration in place of ten (a one-off run, SEQ, tier L) the chain took 2.24 s and the table was about 0.46 s of it (20%).

**Conclusion.** The saving is bounded by one table build, a few percent for the default `Smooth` and not more than a fifth at one iteration, and it needs the two operations to share one record structure first (they do not today), plus either a cache on the `Mesh`, which changes the layout `test_abi_layout.cpp` pins on all three backends (Tier A), or a cache owned by the pipeline executor and additive overloads of every reader. That is not worth an ABI bump on this evidence, so the roadmap records it under *Deliberately not*, to be reopened by a workload that chains several facet readers after cheap topology-preserving steps. The row stays, so that workload can be measured.

### The STL ASCII reader on the text cursor

Roadmap §3.1.1.1. The ASCII STL reader did a `getline`, an `lstrip` that copied the line, a `std::vector<std::string>` of tokens per line and `parse_double` on a `std::string`; it already included `text_cursor.hpp`, but only for `TextStream`. It now reads the file through `open_source` (mapped above the size threshold), takes lines with `split_lines` and tokens with `split_blanks` into one reused vector of views, and parses the last three tokens of each data line with `parse_double_prefix`, the bounded form of the lenient parse it replaces. Lines are skipped by the same rule (blank, or starting after leading whitespace with `solid`, `outer loop`, `endloop`, `endfacet` or `endsolid`), a line with fewer than three tokens is skipped, and a row count that is not a multiple of four is still `Malformed ascii STL`. The binary reader takes its records from the same mapping instead of a second stream. A file of 80 to 83 bytes, too short to hold a triangle count, is read as ASCII as before (the `size >= 84` guard keeps the count read inside the mapping), and the file-size check, the skipped header line of the fallback and the under-80-byte path are unchanged. Output is byte-identical, and the change is in `.cpp` bodies, so installed headers and C++ ABI 22 are unchanged.

Eight tests pin the ASCII behaviour: exponents and signs, CRLF line endings, tabs, form feeds and blank lines, short lines, a truncated facet, the under-80-byte file, an empty solid, and files of 80, 81 and 83 bytes. The first seven passed against the old reader before it was changed; the 80 to 83 byte test came with the new `size >= 84` guard. A ninth checks the binary reader's single-precision vertices.

**Determinism.** The `read_stl` rows of tiers M and L, SEQ at one thread and OpenMP at 1 and 4, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 12 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/stl_ascii_reader.csv). TBB is not installed in the development container, so its leg was skipped. The full C++ suite passes on a SEQ build (1,819 of 1,825; the six skips are optional codecs, locales and tools). `benchmark/bench.py` and the Python tests need the extension module, which the development container cannot build, so they were not run; the Python reader is unchanged.

**SEQ is not slower; it is faster.** Interleaved old and new binaries, three rounds, each a median of seven runs, one thread:

| Round | M before | M after | L before | L after |
| --- | ---: | ---: | ---: | ---: |
| 1 | 22.7 ms | 9.5 ms | 47.3 ms | 27.8 ms |
| 2 | 25.0 ms | 9.6 ms | 71.0 ms | 26.6 ms |
| 3 | 23.6 ms | 14.4 ms | 45.8 ms | 34.1 ms |
| Mean | 23.8 ms | 11.2 ms (−53%) | 54.7 ms | 29.5 ms (−46%) |

The row times the read of the surface of the M and L volume meshes (tier labels are the volume's cell counts, 162,000 and 750,000). Round 2's old L value and round 3's new values are outliers of the shared container; the medians of the three rounds are 23.6 → 9.6 ms (M) and 47.3 → 27.8 ms (L). What remains in the read is the point de-duplication (`dedup`), which keys an `unordered_map<std::string, …>` by 24 bytes per vertex row.

### Frozen bucket grid in DistanceQuery, ABI 23

Roadmap §3.3.1.2. `build_distance_query` grouped its (bucket, triangle) pairs in parallel and then moved each bucket into a `SpatialGrid`, an `unordered_map` of one vector per cell, one at a time; every nearest-triangle query then paid one node lookup per cell its shell visited. The grid is built once and only searched, so `DistanceQuery` now holds a `BucketTable` (the new installed header `detail/bucket_table.hpp`): the keys in first-seen order, the offsets of each bucket and the ids of every bucket in flat arrays, and an open-addressing index at most half full that maps a key to its bucket. The build scans the run sizes in parallel and fills the flat id array in parallel, so there is no vector per bucket; the index is filled serially over flat memory. Shell and box traversals, the ascending ids of each bucket and the occupied box are `SpatialGrid`'s, so the triangle-id tie-break of `sd_nearest_triangle` sees the same candidates in the same order. `SpatialGrid` itself is unchanged, so `merge`, `interpolate`, `conservative_interpolate` and `periodic` are untouched. The roadmap suggested a sorted bucket table; a hash index was chosen instead because a shell visits many cells and a binary search per cell would have made queries slower.

`DistanceQuery` changes layout (232 → 272 bytes), a Tier A change, so **C++ ABI 22 becomes 23** ([the ABI table](./abi.md)); `test_abi_layout.cpp` pins `DistanceQuery`, `BucketTable` (160 bytes) and `BucketView` (16), and the pins compile on the MESHIO, NATIVE and KRATOS mesh backends. The language bindings do not expose `DistanceQuery`.

New `meshioplusplus_bench_ops` row: `distance_build` (the grid and normal tables of a surface's triangle soup, with the soup made outside the timed runs; in hash mode its digest walks every bucket of the occupied box, so a change of the grid cannot hide behind the normal tables).

**The build was never the cost.** `distance_build` takes about 3 ms at tier M and 10 ms at tier L, against 0.04 to 9 s for the operations that call it, so the roadmap's serial map insertion is a fraction of a percent of any of them. The gain below comes from the queries: a probe over contiguous memory instead of a pointer chase per visited cell. The serial index build costs a little (the row is within noise of the old build in the interleaved runs, and a few percent either way in single sweeps).

**Determinism.** The 72 rows of the six distance rows at tiers M and L, SEQ at one thread and OpenMP at 1 and 4, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 72 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/distance_grid.csv). TBB is not installed in the development container, so its leg was skipped. The full C++ suite passes on a SEQ build (1,826 of 1,832; the six skips are optional codecs, locales and tools), including seven `BucketTable` tests that compare it with a serially filled `SpatialGrid` over random shells and boxes, an empty table, one bucket, negative and 2^40-offset keys, and a thousand-bucket probe test. The Python wrappers (`compute_sdf`, `hausdorff` and the rest) need the extension module, which the development container cannot build, so their tests were not run here.

**Queries are not slower.** Interleaved old and new binaries, three rounds, each a median of seven runs (five at tier L); [the raw rounds](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/distance_grid_interleaved.csv). Mean of the three rounds:

| Row | SEQ, M | OpenMP 4, M | OpenMP 4, L |
| --- | ---: | ---: | ---: |
| `compute_sdf` | 1851 → 1703 ms (−8.0%) | 503 → 424 ms (−15.8%) | 1060 → 1000 ms (−5.7%) |
| `hausdorff` | 933 → 899 ms (−3.7%) | 290 → 237 ms (−18.4%) | 1218 → 1167 ms (−4.2%) |
| `sample_distance` | 835 → 796 ms (−4.8%) | 214 → 192 ms (−10.1%) | 2257 → 2006 ms (−11.1%) |
| `distance_to_surface` | 809 → 777 ms (−3.9%) | 209 → 199 ms (−4.7%) | not run |
| `shrinkwrap` | 45.5 → 47.1 ms (+3.6%) | 15.8 → 15.1 ms (−4.9%) | 73.5 → 67.4 ms (−8.3%) |

`shrinkwrap` at SEQ tier M is the one row that reads slower on average; it is a 45 ms call whose rounds (44.7 to 45.9 ms before, 45.4 to 48.7 ms after) overlap, and it reads faster at four threads. A single earlier OpenMP sweep had shown `shrinkwrap` +12 to +18% and `hausdorff` +8% in two cells; the interleaved rounds above do not reproduce it, which marks that sweep as noise (five runs each, one container).

### TetGen and Triangle readers on the text cursor

Roadmap §3.1.1.1. Both readers opened a classic-locale stream, took each line with `getline`, split it with a `TextStream` into one `std::string` per token, kept every token of the file in a vector of strings, and parsed each with `strtoll(c_str())` or `parse_double(std::string)`. They now map the file with `FileSource`, walk it with `TextCursor::Line`, split blank-separated tokens into views (`split_blanks`) and parse them in place: TetGen with `strtoll_token` and `parse_double_prefix`, the lenient forms it replaces, and Triangle with `TextCursor::IntPrefix` and `DoublePrefix`, whose "consumed nothing" result is the old `end == begin` check. The views point into the mapped file, so TetGen keeps its two sources in `read_tetgen`'s scope beside their tokens, and Triangle's token stream owns its source on the heap, which a move of the stream cannot relocate (the buffered `FileSource` stores its bytes in a `std::string`, whose small buffer would move). The order of errors is unchanged: the `.node` file is read and checked before the `.ele` file is opened. Output is byte-identical, and the change is in `.cpp` bodies, so installed headers and C++ ABI 23 are unchanged.

The two readers differ in one rule, which the tests pin so a shared tokenizer cannot blur it: Triangle strips a comment from the first `#` anywhere on a line, while TetGen skips only a line that starts with `#`, so a `#` after data on a TetGen data line adds tokens and fails the size check.

New `meshioplusplus_bench_ops` rows: `read_tetgen` (the tetrahedral cube with its point field, so an attribute column is parsed) and `read_triangle` (a planar lattice of about as many triangles as the cube has tetrahedra, from a new 2-D helper, because the cube has three-component points). Both go through the registry's reader, with the `.node`/`.ele` pair written once outside the timed region.

Seventeen new TetGen cases (a new `test_tetgen.cpp`) and nineteen Triangle cases pin the behaviour, and all of them passed against the old readers before either was changed: comments, blank lines, CRLF, tabs, form feeds and vertical tabs, tokens split across lines, lenient numbers (`1.5abc`, `12xyz`, a lone `+` or `-`), `nan`, `inf`, an overflow to infinity, a hexadecimal float and an underflow to zero (recorded from the reader as it was, signed NaN included), saturated integers, zero- and one-based numbering, every named `ReadError`, a lone `.node` file as a point cloud, and the `.poly` paths (inline and sibling vertices, markers, skipped holes and regions, every malformed section). The Triangle fuzz regression corpus passes before and after.

**Determinism.** The `read_tetgen` and `read_triangle` rows of tiers M and L, SEQ at one thread and OpenMP at 1 and 4, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 24 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/tetgen_triangle_readers.csv). TBB is not installed in the development container, so its leg was skipped. The full C++ suite passes on a SEQ build (1,862 of 1,868; the six skips are optional codecs, locales and tools). `benchmark/bench.py` and the Python tests need the extension module, which the development container cannot build, so they were not run; the Python readers are unchanged.

**SEQ is not slower; it is faster.** Interleaved old and new binaries, three rounds, each a median of seven runs, one thread; [the raw rounds](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/tetgen_triangle_readers_interleaved.csv). Mean of the three rounds:

| Row | Tier M, before | Tier M, after | Tier L, before | Tier L, after |
| --- | ---: | ---: | ---: | ---: |
| `read_tetgen` | 62.7 ms | 32.3 ms (−48%) | 360.4 ms | 203.8 ms (−43%) |
| `read_triangle` | 69.0 ms | 28.5 ms (−59%) | 422.6 ms | 209.2 ms (−51%) |

The tier labels are the cube's cell counts (162,000 and 750,000); the Triangle lattice has about as many triangles. The remaining time of each read was not profiled.

### FreeFEM and UGRID ASCII readers on the text cursor

Roadmap §3.1.1.1. The FreeFEM reader took each line of a classic-locale `ifstream` with `getline`, split it with a `TextStream` into one `std::string` per token, and parsed values with `strtoll(c_str())` and `parse_double(std::string)`. It now maps the file with `FileSource`, takes lines from a `TextCursor`, splits them into views with `split_blanks` and parses them in place with `strtoll_token` and `parse_double_prefix`, the lenient forms it replaces; the row bound `size / 2` uses the source's size instead of a second stat of the file. The UGRID reader already mapped an ASCII file, but `next_token` copied every token into a `std::string` and called `strtoll`/`parse_double` on it; it now returns a view and parses the same two ways. The binary UGRID flavours, which stream from an `ifstream`, are untouched. FreeFEM's skip rule for blank and whitespace-only lines, its exact three-token header, its per-row token counts and every error message are unchanged, and so is UGRID's lack of any line structure. The change is in `.cpp` bodies, so installed headers and C++ ABI 23 are unchanged.

**One intentional difference.** UGRID's `next_token` skipped blanks with `std::isspace`, which follows the process's C locale, while `text_is_blank` is the six classic blank characters. They differ only under a non-"C" `setlocale` for bytes at or above `0x80` (for example `0xA0` in a Latin-1 locale), where the old reader could split a token on a byte that is not a blank in the file's encoding. The migrated reader no longer depends on the locale, which is the rule for number I/O in this project. No test added here exercises the difference, because it needs a non-"C" locale installed.

New `meshioplusplus_bench_ops` rows: `read_freefem` (a `.msh` file; the registry is given the format, since `.msh` resolves to Gmsh by extension) and `read_ugrid` (a `.ugrid` file, which carries no binary key and so reads as ASCII), both over the tetrahedral cube with its point field.

Sixteen new FreeFEM cases (a new `test_freefem_text.cpp`) and fourteen UGRID cases (a new `test_ugrid_text.cpp`) pin the behaviour, and all of them passed against the old readers before either was changed: blank and whitespace-only lines, CRLF, tabs, form feeds and vertical tabs, extra tokens on a row, a row split across lines (refused for FreeFEM), UGRID's tokens in any layout, lenient numbers (`1.5abc`, `2xyz`, a lone `-`, a word with no digits), `nan`, `inf`, an overflow to infinity, a hexadecimal float and an underflow to zero (recorded from the readers as they were, signed NaN included), saturated integers, UGRID's connectivity range check, every named `ReadError`, and the count bounds. They read values through the dtype-neutral helpers, so they hold on the NATIVE backend, which widens points to Float64. The FreeFEM and UGRID fuzz regression corpora pass before and after.

**Determinism.** The `read_freefem` and `read_ugrid` rows of tiers M and L, SEQ at one thread and OpenMP at 1 and 4, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 24 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/freefem_ugrid_readers.csv). TBB is not installed in the development container, so its leg was skipped. The full C++ suite passes on the MESHIO build (1,892 of 1,898) and on the NATIVE build (1,901 of 1,907); the six skips are optional codecs, locales and tools. `benchmark/bench.py` and the Python tests need the extension module, which the development container cannot build, so they were not run; the Python readers are unchanged.

**SEQ is not slower; it is faster.** Interleaved old and new binaries, three rounds, each a median of seven runs, one thread; [the raw rounds](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/freefem_ugrid_readers_interleaved.csv). Mean of the three rounds:

| Row | Tier M, before | Tier M, after | Tier L, before | Tier L, after |
| --- | ---: | ---: | ---: | ---: |
| `read_freefem` | 43.8 ms | 26.3 ms (−40%) | 217.1 ms | 116.5 ms (−46%) |
| `read_ugrid` | 45.8 ms | 21.6 ms (−53%) | 201.3 ms | 73.1 ms (−64%) |

The tier labels are the cube's cell counts (162,000 and 750,000). One old `read_ugrid` round at tier L (237 ms against 179 and 188) is an outlier of the shared container; the medians of the three rounds, 188 → 70 ms, give the same picture. The remaining time of each read was not profiled.

### OBJ reader on the text cursor, and the OBJ writer profile

Roadmap §3.1.1.1. The OBJ reader opened a classic-locale `ifstream`, took each line with `getline`, trimmed it with `std::isspace`, built a `TextStream` and a `std::string` tag per line, a `std::vector<double>` per `vn`/`vt` row (kept in a `vector<vector<double>>`), and per `f` item a `std::string`, a `substr` and a `std::stoll`. It now maps the file with `FileSource`, takes lines from a `TextCursor`, reads the tag as a view, stores `v` points and `vn`/`vt` rows flat (a width and a row count, with the "rows of one attribute with different lengths" check made when the array is built, as before), and parses each face item's leading integer in place with a local `obj_stoll` that keeps `std::stoll`'s contract (the integer prefix of the item before any `/`, `std::invalid_argument` when there is no digit, `std::out_of_range` beyond int64). Numbers on `v`, `vn` and `vt` lines are still read through `TextStream`, because their grammar is a stream extraction's (a word, `inf`, `nan` or a hexadecimal float stores 0 and ends the line, an overflow stores the largest finite value), which a rewrite onto `from_chars` would change. The change is in `.cpp` bodies, so installed headers and C++ ABI 23 are unchanged.

**Profile first.** The roadmap kept an OBJ writer observation open (M neutral, L about 4% slower, the unchanged reader drifting the same way) and asked for a profile of both paths rather than another timing sweep. Callgrind over the M-tier surface (5,402 points and 10,800 triangles, with a `vn` and a `vt` per point) gives: the old reader spends about 36% of its instructions in `TextStream::operator>>(double&)` (a bounded copy and `parse_double` per number, about 500 instructions each), about 15% in `read_obj` itself, and the rest in `operator new`/`free`, `std::string` operations and the `std::stoll`/`getline` library paths, so the per-line and per-item allocation was close to half of it. The writer spends about 80% of its instructions inside libc's `vsnprintf` for the `%.17g` coordinate and attribute text (`snprintf_c`, then `__printf_fp`), and the OBJ code around it is the rest; `%.17g` is the format that makes the round trip exact, so it is not replaced. A writer whose cost is the C library's float formatting moves with the container's load and the library version, not with the OBJ code, which is why its L timing drifted with an unchanged reader. The observation is closed on that evidence: there is no OBJ-specific cost to remove.

New `meshioplusplus_bench_ops` rows: `read_obj` and `write_obj`, over the triangle surface of the tetrahedral cube with a normal and a texture coordinate per point (so `vn` and `vt` lines are parsed and written), through the registry. The read row writes the file once outside the timed region; the write row's digest is that of the mesh read back from what it wrote.

Forty cases (a new `test_obj_text.cpp`) pin the behaviour, and all of them passed against the old reader before it was changed: comments and blank lines, CRLF, tabs, form feeds and vertical tabs, a last line with no newline, a vertex short of three numbers, a bare `v`, extra vertex tokens, exponents and signs, `inf`/`nan`/hexadecimal values and overflow (recorded as the stream extraction gave them), `1.5abc`, tags that only look like tags (`v1`, `vp`, `V`, `v,1`), zero-width and mismatched `vn`/`vt` rows and the order of their errors, the face item forms `1`, `1/2`, `1//3`, `1/2/3`, indices that are negative, zero, out of range or beyond int64, the `std::invalid_argument` and `std::out_of_range` of a bad item, block splitting on face size, group numbering, empty trailing groups and long tokens. The existing round-trip test and the OBJ fuzz regression corpus pass before and after. A differential fuzz of 130,000 random files (random tags, separators, numbers, signs, exponents, words and line endings) found no difference between the old and the new reader in the returned mesh, the error type or the message.

**Determinism.** The `read_obj` and `write_obj` rows of tiers M and L, SEQ at one thread and OpenMP at 1, 4 and 8, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [all 32 rows, before and after](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/obj_reader.csv). TBB is not installed in the development container, so its leg was skipped. The Python extension cannot be built in the development container, so `benchmark/bench.py` and the Python tests were not run; the Python reader is unchanged.

**SEQ is not slower; it is faster.** Interleaved old and new binaries, three rounds, each a median of seven runs, one thread; [the raw rounds](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/obj_reader_interleaved.csv). Mean of the three rounds:

| Row | Tier M, before | Tier M, after | Tier L, before | Tier L, after |
| --- | ---: | ---: | ---: | ---: |
| `read_obj` | 8.44 ms | 3.97 ms (−53%) | 24.46 ms | 12.44 ms (−49%) |
| `write_obj` (unchanged code) | 14.57 ms | 18.10 ms | 41.50 ms | 36.65 ms |

The tier labels are the cube's cell counts (162,000 and 750,000); the surface mesh the rows time is smaller. The writer rows are the same code before and after and differ by −12% to +24% between rounds, which is the container's noise (the first round alone moves them by 30%), the same drift as the retained observation. What remains in the read is the number parse of the `v`, `vn` and `vt` lines.

### OpenFOAM and Elmer readers on the text cursor

Roadmap §3.1.1.1, the last two readers of the item. **OpenFOAM** already mapped each file (`read_whole`) and parsed lines with a `TextStream`, but the ASCII path copied the data several times: `strip_comments_and_header` built the whole file again character by character, then walked it with `getline` and `openfoam_strip`, appending every kept line to a third string, and `parse_points_ascii`, `parse_faces_ascii` and `parse_int_list_ascii` took a `getline` string, a stripped copy and (points, faces) a third copy and a fresh stream per line; the field list parser did the same, and `detect_format` reopened the file with an `ifstream` just to read two header lines. The comment pass now copies the runs between slashes in bulk, the header pass and the parsers walk views of the stripped text with a `TextCursor` (a reused buffer holds a point's text with its parentheses blanked), the header is detected from the mapping the body is parsed from (one open, not two), and the nonuniform field list parses its scalar entries with `parse_double_prefix`. The quirks stay: `openfoam_strip` trims only space, tab, CR and LF, a `FoamFile` line followed by its brace on the next line leaks the block into the body (the header pass ends at depth 0 on the first line), an unterminated `/*` swallows the rest of the file, a points line that gives fewer than three numbers is skipped, a face line without both parentheses is skipped, and the count line is any all-digit line. The binary readers are unchanged. **Elmer** walked each text file with an `ifstream` and `getline`, copied each of three coordinate tokens into a `std::string` for `parse_double`, and read `mesh.names` with two copies of every line. It now maps each file, walks it with a `TextCursor`, parses coordinates in place with `parse_double_token` (the whole token must be a number, as before) and folds case in `mesh.names` without copying. Line numbers, the separators (space, tab and CR only) and every message are unchanged. Both changes are in `.cpp` bodies, so installed headers and C++ ABI 23 are unchanged.

**Two defects the pin tests and a differential fuzz found in the OpenFOAM reader**, fixed first and in their own commits so the migrated reader is compared with a reader that has them fixed. A points file read short of the faces' point ids (one line on one physical line, a line with two numbers, a word) left the cell reconstruction indexing past the end of the point list: a points file written on one line crashed the reader, and a skipped point read from whatever memory followed. `read_raw_polymesh` now checks every face's point ids, the owner and neighbour lengths and ids, and each patch's face range, and throws `ReadError`. And a binary list's count comes from the file's own text, so a truncated or edited points, faces, owner, zone or field file was read past its end and a count of billions was allocated; each binary list now has to lie inside the file. An ASCII field whose values do not match its declaration (a vector line with two numbers, a uniform vector with none) was read from uninitialised capacity and is now skipped with a warning, and a nonuniform list's reservation is capped by the text it can come from. These change behaviour only for inputs that were undefined before.

New `meshioplusplus_bench_ops` rows: `read_openfoam` (the tetrahedral cube with its point field, as a `.foam` case whose `constant/polyMesh` the writer creates) and `read_elmer` (the cube's tetrahedra plus the triangles of its surface, as a mesh directory, so the boundary file is parsed too). Both go through the registry's reader with the case written once outside the timed region.

Fifty-one cases (a new `test_openfoam_text.cpp`) and thirty-one (`test_elmer_text.cpp`) pin the behaviour. The formatting cases (comments, CRLF, tabs, blank lines, header layouts, a missing final newline, a wrong count, several entries per line) compare each variant with the reference case written by `write_openfoam` or `write_elmer`; the odd cases (skipped lines, `inf`, `nan`, hexadecimal and overflowing coordinates, form feeds, bad ids, counts and names, an unknown element type with and without `mLenient`, missing files, a big-endian `arch`) record the readers' own text; the field cases cover uniform and nonuniform scalars and vectors, CRLF, short lists and the two field errors. Each passed against the pre-migration reader before it was changed (the points-on-one-line case crashed it; its expectation is the new `ReadError`). The existing 28 OpenFOAM and 13 Elmer cases pass before and after. A differential fuzz compared the pre-migration object (its symbols renamed) with the migrated one over mutated cases (comments, deleted, duplicated, truncated and CRLF lines, replaced tokens drawn from numbers, words, parentheses, huge and negative ids, and a lenient flag for Elmer): 12,000 OpenFOAM cases (about a quarter refused) and 18,000 Elmer cases (about half refused), including time-directory fields and `mesh.names`, with no difference in the mesh, the field values, the error type or the message.

**Determinism.** The `read_openfoam` and `read_elmer` rows of tiers M and L, SEQ at one thread and OpenMP at 1, 4 and 8, carry the digest of the pre-change run (`BASELINE=` sweep) and agree across backends and thread counts; [OpenFOAM](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/openfoam_reader.csv) and [Elmer](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/elmer_reader.csv), 16 rows each, before and after. TBB is not installed in the development container, so its leg was skipped. The Python extension cannot be built in the development container, so `benchmark/bench.py` and the Python tests were not run; the Python readers are unchanged.

**SEQ is not slower; it is faster.** Interleaved old and new binaries, one thread, each a median of seven runs (OpenFOAM, three rounds) or nine (Elmer, five rounds); [OpenFOAM rounds](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/openfoam_reader_interleaved.csv) and [Elmer rounds](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/elmer_reader_interleaved.csv). Mean of the rounds:

| Row | Tier M, before | Tier M, after | Tier L, before | Tier L, after |
| --- | ---: | ---: | ---: | ---: |
| `read_openfoam` | 317.6 ms | 264.0 ms (−17%) | 1614.1 ms | 1217.3 ms (−25%) |
| `read_elmer` | 50.6 ms | 46.2 ms (−9%) | 280.0 ms | 259.0 ms (−8%) |

The tier labels are the cube's cell counts (162,000 and 750,000). A callgrind run of the migrated OpenFOAM read at tier M puts about 39% of the read in `read_raw_polymesh` (of which the comment and header pass is about 5% of the read), about 28% in the per-cell reconstruction (`reconstruct_cell`, a tetrahedron's `build_tetra` alone about 14%) and the rest in assembling the mesh, so the tokenizer was never most of it, which is why the gain is a fifth to a quarter and not a half. Elmer's gain is the size the roadmap predicted for a per-line copy: its remaining time is the `from_chars` and `parse_double` of the numbers and the element accumulation.

### CSR ragged readers and `reorder`

Roadmap §3.2.1. The EnSight (`nsided`/`nfaced`), CGNS (`NGON_n`/`NFACE_n`), Tecplot (face-based zones), VTKHDF and Fluent readers, and `reorder`, build the ragged `(flat, rowOffsets, faceOffsets)` triple directly and hand it to the CSR `AddPolygonBlock`/`AddPolyhedronBlock` overloads, instead of one `std::vector` per cell and per face that the nested overload then flattened again. The `polyhedron<N>` grouping (N the unique node count, first-seen order) the EnSight and CGNS readers share is one core-private helper, `detail/polyhedron_groups.hpp`; a section whose cells all land in one group hands over its staged arrays without a copy. `reorder` computes each new cell's size serially, prefix-sums the offsets, then fills at those fixed positions in `parallel_for_bw`, so its output stays independent of the thread count. Every changed body is in a `src/cpp/src` file, so there is no ABI change.

The benchmark is the new `reorder_ragged`, `read_ragged_ensight` and `read_ragged_tecplot` rows of `meshioplusplus_bench_ops` (tiers M and L, 162,000 and 750,000 tetrahedra recast as polyhedra, plus one triangle each as a polygon block), SEQ and OpenMP at 1 and 4 threads, median of 3 on a shared four-core container ([all 60 rows](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/ragged_csr.csv)). The digest of every row equals the pre-change digest and agrees across backends and thread counts (`BASELINE=` sweep).

| Row (M / L cells) | SEQ, 1 thread | OpenMP, 4 threads |
| --- | ---: | ---: |
| EnSight read | 80.3 → 17.7 / 504.8 → 137.6 ms | 96.5 → 17.8 / 567.3 → 144.8 ms |
| Tecplot read | 343.0 → 251.6 / 1983.7 → 1442.4 ms | 357.9 → 266.0 / 2060.2 → 1357.3 ms |
| `reorder_ragged` | 453.3 → 416.5 / 2197.0 → 2097.5 ms | 294.5 → 278.8 / 1763.7 → 1275.9 ms |

EnSight reads are 3.7 to 5.4 times faster and Tecplot's 1.3 to 1.5 times; `reorder` of ragged blocks gains 5 to 40 percent and SEQ is not slower. Most of `reorder_ragged`'s time is the node-adjacency and ordering passes, which this change does not touch. The unchanged `reorder` and `reorder_hilbert` rows move by up to 20 percent in either direction between the two sweeps, which is the noise floor of this container. VTKHDF and CGNS need HDF5 and cgnslib, which the development container lacks, and Fluent's reader has no writer to produce a polyhedral file, so those three are covered by their tests and not timed here.

WASM's `Int32Array` row offsets overflow past 2³¹ node entries in one ragged block, the same limit as the connectivity.

### Python boundary: class cache, byte order and ragged rows

Roadmap §3.4.3. `bindings/python/np_conversions.hpp` converts a `Mesh` on every call into the core and back. Three per-call costs were removed: the `Mesh` and `Region` class lookup (now a leaked cache), the per-array `dtype.byteorder` attribute lookup (now a read of the descriptor's byte-order character), and the per-node and per-row work of ragged blocks (a row that is already an integer array is copied with one `insert`, and a ragged block returns as views of one buffer instead of one array per row).

`benchmark/bench_boundary.py` times `clean` on each case, so both directions are in one number and no file I/O is involved. `clean` runs on the sequential `STL` backend here and is not parallel in these rows, so SEQ is not slower by construction.

| Case (min of 7) | Before | After |
| --- | ---: | ---: |
| 200,000 polygons | 0.316 s | 0.134 s |
| 50,000 polyhedra | 0.530 s | 0.256 s |
| tiny mesh, 20,000 calls | 0.445 s | 0.410 s |

The tiny-mesh case moves by under 10 percent, within the run-to-run noise (its median ran 0.57 → 0.48 s): each call also pays the Python wrapper in `clean`, which is far larger than the lookups removed. The class cache matters to callers that go straight to a binding in a loop. Reproduce with `python benchmark/bench_boundary.py --repeats 7` on the base and on the changed build.

### Flat dual graph in partition

Roadmap §3.3.1. `partition_dual_graph` (the KaHIP method's input) paired facets through one serial `std::unordered_map` from facet key to first owner, appended each edge to a `std::vector<std::int64_t>` per cell, then sorted and deduplicated those lists. It now groups the facet records with `detail::group_facet_slots` (the sorted-run table that `smooth`, `surface` and `face_mesh` already use): a run's head is the first record in stored order, which is the owner the map kept, and each later record with a different parent adds an owner-parent edge, so a non-manifold facet still connects every later parent to its first owner. The neighbour lists are one flat array (degree count, prefix sum, fill), sorted and deduplicated in place per cell in `parallel_for`, then packed into the CSR the library takes. Each list is sorted before it is packed, so the graph does not depend on fill order. The change is in a `.cpp` body: installed headers and C++ ABI 23 are unchanged. The non-KaHIP path (`partition`'s shared-node ghost layers) is a different neighbour definition and is untouched.

The `partition` row of `meshioplusplus_bench_ops` already runs this path in a KaHIP build (Auto resolves to KaHIP), over the tetrahedral cube into 8 parts.

**Determinism.** The digest of every row equals the pre-change one on SEQ, OpenMP and TBB at 1, 4 and 8 threads, tiers M and L (`BASELINE=` sweep), against a KaHIP v3.25 build.

**SEQ is not slower.** Interleaved, six rounds, tier M (162,000 cells), `OMP_NUM_THREADS=1`:

| Row | Before (median / best) | After (median / best) |
| --- | ---: | ---: |
| `partition` | 1.002 / 0.975 s | 0.919 / 0.860 s |

KaHIP's own partitioning dominates the row, so the gain is the graph build alone. The single (not interleaved) OpenMP sweeps read 12 to 15 percent faster at tier M for 1, 4 and 8 threads and 3 to 12 percent at tier L; the TBB sweep is within noise (−10.6 to +1.4 percent), so only the SEQ figure above is claimed.

### Reserved output in agglomerate and interfaces

Roadmap §3.2.2. The four `performance-inefficient-vector-operation` diagnostics left in `agglomerate.cpp` (the `outline` of a planar patch) and `interfaces.cpp` (the `add_i64`, `add_f64` and `measures` lists) now reserve what the code already holds: the patch's directed-edge count (the sum of its face sizes) for the edge list and the outline and heads and ring derived from it, the number of output blocks for the per-type lists and the cell-data array lists, and each block's facet count for its per-facet columns (times the block's width for the connectivity, plus one for a polygon block's offsets). The audit's diagnostics over those three files go from 24 to 20 (Clang-Tidy 18.1.3, the version in the development container; the four cleared are these). No count is read from a file header. Changes are in `.cpp` bodies: installed headers and C++ ABI 23 are unchanged.

`meshioplusplus_bench_ops` gains the rows `region_adjacency` and `find_interface`, which the interface operations lacked, over the tetrahedral cube cut into a lower and an upper Cell region (a planar interface), and their digests include the report.

**Determinism.** The digests of `agglomerate`, `region_adjacency` and `find_interface` equal the pre-change ones on SEQ, OpenMP and TBB at 1, 4 and 8 threads, tiers M and L.

**SEQ is not slower, and not faster.** Interleaved, six rounds, tier M, median (best): `agglomerate` 0.635 (0.581) → 0.633 (0.593) s, `find_interface` 0.488 (0.447) → 0.490 (0.444) s, `region_adjacency` 0.512 (0.437) → 0.472 (0.447) s. The medians move less than the spread between rounds, so these reserves are a clean audit and a tidier allocation pattern, not a measured speedup: the vectors involved are patch- or block-sized.

### Reserved output in the formats

Roadmap §3.2.2, the last of it. A fresh audit of the formats (Clang-Tidy 23.1.1, 2026-10-07) still listed the 44 `performance-inefficient-vector-operation` diagnostics of the first count, in 23 translation units; each now reserves before its loop. The rule was a bound the code already holds, never a count read from a file on its own, and the sites sort into two kinds:

- **39 with an exact bound in hand**: the size of the container the loop walks (a record's words in Abaqus `.fil`, the tokens of a FEBio facet, the result sets of Femap and OP2, Marc's increments, MFEM's face and element lists, the sizes of xplt's blocks, the regions or blocks of the mesh being written in LS-DYNA, VTK, VTKHDF, UNV and Tecplot, and the like), a fixed ten (an LS-DYNA element's node fields) or, for the Ansys `.rst` sector rotations, the sector count the reader already allocates two vectors of.
- **5 from a count the file declares**, each clamped by what the input can hold: the three Ansys `.rst` DOF label lists (by the header record's length; `rst_solution` already rejects a larger count before the other two run), libMesh's `IntVector` (by the input's size over the narrowest item, `Width` bytes in XDR and two in text), MFEM's communication-group ranks (by the lexer's remaining tokens) and Radioss animation's `Texts` (by the bytes left over each text's width, the bound `Take` enforces; a new `AnimCursor::Remaining()`). A corrupt count therefore reserves no more than the file could fill, and the reader still fails where it failed before.

The rescan of the changed files reports no `performance-inefficient-vector-operation` diagnostic. The meshes read back by a write and read of the 17 touched formats `benchmark/bench.py` round-trips (tier M, a point scalar, a point vector and a cell scalar added) have the same digests before and after, and so do the written files except VTKHDF's, whose HDF5 object timestamps differ between two writes of the same mesh anyway. Timings are neutral: tier M, five repeats, every read and write within ±8% both ways (measured beside a concurrent build), as expected for lists that are mostly a handful of entries. The touched readers' tests and fuzz regressions pass under AddressSanitizer and UndefinedBehaviorSanitizer. Changes are in `.cpp` bodies: installed headers and C++ ABI 23 are unchanged.

### Lazy format and operation imports

Roadmap §3.4.2. `import meshioplusplus` used to import all 77 format subpackages, about 130 operation and helper modules and the `_core` extension: 556 modules. Formats register themselves when imported, so the package now carries a generated table of which subpackage registers which format name and extension (`_format_table.py`, written by `tools/gen_format_table.py` and checked by `test_format_table.py`), and `read` and `write` import only the subpackages their path or format name selects. The three registries are read-through: a public read (`reader_map`, `extension_to_filetypes`, `formats()`, or the error message that lists every writer) imports the rest first, so each still shows every format, in the same order for the extensions several formats share. Operations and submodules load through a module `__getattr__` (PEP 562); `__all__` is unchanged, so `from meshioplusplus import *` loads everything. Importing the package now loads 221 modules, none of them `_core`, and numpy is most of what is left.

Wall time, Python 3.12, interleaved old and new in fresh interpreters, 15 each, median (best), `SKBUILD_EDITABLE_SKIP` set:

| | Old | New |
| --- | ---: | ---: |
| `import meshioplusplus` | 328 (276) ms | 186 (159) ms |
| import, then `read` of one PLY file | 299 (271) ms | 196 (168) ms |
| modules loaded after the import | 556 | 221 |
| modules loaded after the PLY read | 556 | 232 |

The first read of a format pays for loading its subpackage (12.4 ms median for PLY, against 1.1 ms before), so the saving shrinks for a process that touches many formats and is gone for one that lists them all. The MCP server imports the whole package for its tool table, so it gains nothing. The command-line tool used to as well, filling the `choices` of its format options from `reader_map`; since roadmap 5.12.1 they come from the table (`READER_NAMES` and `WRITER_NAMES`, with installed plugins added), and the verbs that write a fixed list of formats import them when they run, so building the parser loads no format subpackage: 488 modules instead of 731 after `build_parser()`. `test_format_table.py` keeps the formats off that path. The parser also imported every verb's module, about 270 modules; `main` now builds only the verb on its command line (roadmap 5.12.1): a table in `_cli/_main.py` registers every verb's name, aliases and help line, so `--help` and the "invalid choice" error still list them all, and the verb named is the only one whose module is imported and whose arguments are added. `build_parser()` and the `completion` verb build them all; `test_cli.py` checks that each verb's lazily built parser has the full parser's help text and handler, and that `--help` imports no verb module. Fresh interpreters, old and new interleaved, 15 each, median (best):

| | Old | New |
| --- | ---: | ---: |
| `meshioplusplus --help` | 239 (213) ms, 480 modules | 145 (113) ms, 269 modules |
| `meshioplusplus info --help` | 244 (209) ms, 480 modules | 149 (115) ms, 277 modules |
| `build_parser()` | 229 (187) ms, 480 modules | 255 (203) ms, 481 modules |

`build_parser()` does the same work either way (the extra module is `_ragged`, roadmap 5.6); its rows differ within the noise of a fresh interpreter: timed inside the process, 25 interleaved runs read 86 against 96 ms, and under `cProfile` the new build was the faster, 0.16 against 0.19 s. `test_import_footprint.py` keeps the formats, operations and `_core` off the import path and checks that a write and read of one STL file loads `stl` alone.

### Flat tables in the facet and weld paths

Roadmap 5.4.2, 5.4.4, 5.5.1, 5.6 and 5.7.3, landed through [landing a performance change](#landing-a-performance-change): every changed row's digest equals the one before the change, on SEQ and OpenMP at 1 and 4 threads, tiers S and M.

- **`smooth`'s inversion guard** computes a cell's before-move measure once per Jacobi pass instead of once per probing node, and ODT's per-tetrahedron circumcentre and volume likewise; both depend on the previous iterate alone. The after-move measure keeps its own direct calls: folding all four measures into one dispatch stopped the compiler inlining the corner reader and made the surface row 2.5 times slower, which callgrind showed before it landed.
- **Point welding on raw bits.** The STL, glTF and WKT readers used to weld through a hash map keyed on a heap string or vector per vertex; `detail/exact_weld.hpp` groups fixed-size keys with `group_slots` and numbers them with `number_first_seen`, the ids a serial sweep gives. STL compares bytes, glTF and WKT compare values (`-0.0` meets `+0.0`; a NaN meets nothing), which for glTF fixes a hash that only sometimes let the two zeros meet.
- **`feature_edges` from the skin alone.** `detail/face_skin.hpp` builds the cell rings `build_global_faces` builds and keeps the faces with one selected side, without the face table's node copy, owner and neighbour arrays or signed cell faces. The ring build, shared, counts nodes in its first pass and so runs `cell_rings` twice instead of three times.
- **`region_adjacency` and the boundary facets** (`find_interface`, `split_interface`) collect flat records grouped by `group_facet_slots` instead of a `std::map` keyed on a vector per facet, membership is CSR, and the pairs are sorted by (region a, region b, key), the map's order.
- **Ragged rows into the core** (`np_conversions.hpp`): a row that is a C-contiguous int64 array is taken by reference, and rows back to back in memory, the views `mesh_to_py` and the readers hand out, are copied as one span: 97 to 51 ns a row in a pybind11 harness of the old and new loops over a million views of one buffer, 100 to 92 ns over separate arrays. The way out, one numpy view per row, was what was left of 5.6; see [ragged rows that carry their CSR](#ragged-rows-that-carry-their-csr).

Tier L (750,000 tetrahedra, about 30,000 skin triangles), SEQ, median of three runs, the old and new `meshioplusplus_bench_ops` back to back:

| Row | Old | New |
| --- | ---: | ---: |
| `smooth_volume` | 9.86 s | 6.58 s |
| `smooth` (the skin, guard on) | 58.2 ms | 47.3 ms |
| `region_adjacency` | 1.55 s | 0.64 s |
| `find_interface` | 1.45 s | 0.54 s |
| `read_stl` (ASCII) | 34.8 ms | 21.0 ms |
| `feature_edges` | 1.17 s | 1.17 s |

The skin-only `feature_edges` saved memory rather than time: two thirds of its instructions were `orient_rings`, the per-cell orientation every face table runs, which the next section takes on. The new rows `read_stl_binary`, `read_gltf_weld` and `read_wkt` take 5.1, 2.0 and 71.8 ms at tier L.

**`select_points(method="farthest")`** (roadmap 5.10.2) runs its greedy loop in the core (`detail/farthest_points.hpp`, bound to Python only): one fused sweep per selection updates the distances and finds the farthest, with numpy's arithmetic, NaN propagation and first-maximum rule, so the selection is the numpy loop's. 1,000 of 1,000,000 points: 6.0 s in numpy, 2.5 s native on one thread.

### Ragged rows that carry their CSR

Roadmap 5.6. A ragged block the core hands to Python is now a `meshioplusplus._ragged.CsrRows`, a `list` of the same row views that also keeps the flat buffer and its offsets (`data.csr()`), and `ragged_cellblock_from_py` takes such a block back with one copy of each instead of visiting its rows; any change to the list's shape drops the arrays ([mesh data model](./mesh_data_model.md#cellblock)). `benchmark/bench_boundary.py` gained a second step, `clean` again on the block the first one returned, carried and as plain lists (the way in before). Quiet machine, min of 9, seconds:

| Case | Step 1 | Step 2, carried | Step 2, as lists |
| --- | ---: | ---: | ---: |
| 200,000 polygons | 0.084 | 0.080 | 0.079 |
| 50,000 polyhedra (300,000 faces) | 0.191 | 0.165 | 0.174 |

The round trip barely moves, because the way in was already cheap: the span copy of the [flat tables](#flat-tables-in-the-facet-and-weld-paths) took back-to-back views at about 51 ns a row, 10 to 15 ms of these rows, and that is what the carried arrays save. What the round trip pays is the way out, one view per row: about 0.35 µs each from Python (`flat[a:b]`, 70 ms for the 200,000 rows), less from the binding, still most of the step. A `list` cannot defer them: C code, numpy's among it, reads a list's items directly, never through an override, so the views must exist. The arrays are what the Python layers can now vectorise over without walking the rows.

### Spatial grids, orientation and number formatting

Roadmap 5.4.1 and 5.7.1, and the cost the previous section found in `orient_rings`; landed the same way, every digest equal to the previous commit's on SEQ and OpenMP at 1 and 4 threads.

- **Frozen grids in the interpolation family.** `interpolate`, `conservative_interpolate`, `periodic`, `check_conformity`, the triangle-pair search under `find_intersections` and the point k-NN of `register_rigid` and `reconstruct_surface` built a `SpatialGrid`, an `unordered_map` from cell key to a heap vector, and only searched it afterwards. They now build the `BucketTable` the distance query uses (`detail/bucket_build.hpp`, which the distance query's own grid build moved into too): one serial sweep numbers the cells in first-seen order through a flat open-addressing table and a second places the ids, so every bucket lists its ids ascending, as the serial inserts left them, and every shell and box visit is unchanged. The sweep is serial on purpose: the parallel grouping the distance query had used cost more on one thread than the inserts it replaced. `GridKeyHash`'s low bits cluster for neighbouring cells, and under linear probing that made the first version eight times slower than the map; a splitmix64 finalizer on the probe index fixed it. `merge`'s weld keeps its growable grid, since it inserts as it welds.
- **`orient_rings` without a map.** The per-cell orientation every face table runs (`build_global_faces`, the selection skin, the OpenFOAM and CGNS writers) kept an `unordered_map` of vectors from edge to uses for each cell; the uses are now one list sorted stably by edge, and the scratch, with `poly_measure`'s, is reused across the cells a thread orients.
- **`to_chars` for the plain precisions.** `CNumber::Append` (`detail/row_writer.hpp`) formats a format that is a literal prefix, `%.<P>e` or `%.<P>g` and a literal suffix with `std::to_chars`, which the standard specifies to give printf's bytes in the "C" locale; a non-finite value, any other format, a multi-character decimal point or a library without floating-point `to_chars` keeps `snprintf`. `test_row_writer_to_chars.cpp` compares the two byte for byte over 400,000 values (subnormals, signed zeros, both extremes, infinities and NaNs) in 17 formats. 333 to 96 ns a value for `%.17g`, 248 to 69 for `%.16e`. The OBJ writer, which called `snprintf_c` with three numbers at a time, now appends each through `CNumber`, which also repairs every decimal separator in a comma locale rather than the first of the line.

Tier L, median of three runs, the pre-change binaries against these:

| Row | SEQ old | SEQ new | OpenMP ×4 old | OpenMP ×4 new |
| --- | ---: | ---: | ---: | ---: |
| `interpolate` | 1.59 s | 1.02 s | 1.44 s | 0.90 s |
| `interpolate_cells` | 4.11 s | 2.58 s | 2.02 s | 0.90 s |
| `compute_sdf` | 3.02 s | 2.88 s | 0.83 s | 0.75 s |
| `distance_build` | 8.2 ms | 6.1 ms | 5.2 ms | 5.0 ms |
| `feature_edges` | 1.40 s | 0.92 s | | |
| `write_obj` | 27.1 ms | 17.6 ms | | |

### The Python layers' graph kernels

Roadmap 5.10.1, 5.10.3 and 5.10.5. The machine-learning and Blender layers stay Python ([non-goals](./roadmap.md#non-goals-and-decisions-taken)) but no longer loop per polygon or per component. `edge_index(kind="node")` expands the core's node adjacency (`_core.adjacency`), whose rows are already sorted and hold both directions, instead of collecting edges in Python and sorting them twice; a mesh with a polyhedron block, whose face rings the core counts and the export skips, keeps the Python path. `bistride_hierarchy` groups each level's components with one stable sort of the labels instead of a `label == c` scan per component, and its BFS keeps depths in an array rather than a dict. The Blender inverse gathers the polygons' loops with offsets instead of one `arange` per polygon, and finds the loose edges by a sorted search over packed edge keys instead of a Python set. Each output is byte-identical to the old one (`test_edge_index_core_path_equals_the_python_twin`, and a differential run against the previous modules).

Python 3.12, one run after a warm-up, SEQ build:

| Call | Input | Old | New |
| --- | --- | ---: | ---: |
| `edge_index` | `box(dims=(60, 60, 60), cell_type="tetra")`, 1.3M tetrahedra | 0.76 s | 0.20 s |
| `edge_index` | 200k ragged polygons, 5 to 8 sides | 2.83 s | 0.08 s |
| `bistride_hierarchy`, 2 levels | 300 × 300 grid graph, one component | 1.40 s | 0.47 s |
| `bistride_hierarchy`, 1 level | 20,000 triangles, as many components | 1.78 s | 1.40 s |
| `_mesh_from_blender_arrays` | 300k polygons and as many edges | 2.00 s | 0.54 s |

The many-component row is now bound by the per-component Python work (the centroid seed and the BFS start), not by the scan.

### VTP encodings for the browser viewer

Roadmap §3.4.5.1. The viewer's worker writes every operation result as a zlib-compressed VTP and vtk.js parses it on the main thread. `benchmark/bench_vtp_inflate.py` writes a triangulated surface (a point scalar, a float64 cell vector and the int64 `surface:parent_cell`) in three encodings and times the writer and the base64 and inflate steps; `benchmark/vtp_inflate.js` times vtk.js 32.9.0's `XMLPolyDataReader` on the same files (`vtp_inflate.csv`, `vtp_inflate_vtkjs.csv`). Native SEQ build for the writer, Node 22 for vtk.js, minimum of five runs.

| Cells | Encoding | File | Write | vtk.js parse | Write + parse |
| --- | --- | ---: | ---: | ---: | ---: |
| 20 000 | zlib | 1.0 MB | 22.2 ms | 50.8 ms | 73.0 ms |
| 20 000 | raw, 4-byte header | 2.1 MB | 2.0 ms | `RangeError` | |
| 20 000 | raw, 8-byte header | 2.1 MB | | 55.6 ms | 57.6 ms |
| 180 000 | zlib | 9.5 MB | 159.2 ms | 421.2 ms | 580.4 ms |
| 180 000 | raw, 4-byte header | 19.2 MB | 30.1 ms | `RangeError` | |
| 180 000 | raw, 8-byte header | 19.2 MB | | 529.7 ms | 559.8 ms |
| 980 000 | zlib | 52.6 MB | 946.4 ms | 2575.9 ms | 3522.3 ms |
| 980 000 | raw, 4-byte header | 104.6 MB | 150.6 ms | `RangeError` | |
| 980 000 | raw, 8-byte header | 104.6 MB | | 3014.5 ms | 3165.1 ms |

The 8-byte-header file has no native writer yet (`header_type` falls back to the Python reference writer), so its write column is empty and the last column pairs its parse with the native 4-byte-header write, which differs only in the header. Two results. First, vtk.js reads the uncompressed 8-byte-header file and rejects the 4-byte one (`start offset of Float64Array should be a multiple of 8`), as the roadmap predicted. Second, skipping the inflate does not speed up the parse: vtk.js is 10 to 26% slower on the uncompressed file, because the XML text and base64 decode double with the bytes and fflate's inflate is a small part of its time. What an uncompressed file saves is the producer-side compression, 3.5 to 21% of write plus parse here. The worker's `applyOps` (read, operations, write) was not measured, because there is no WASM toolchain in the development container, and an uncompressed result is twice the size to hold and transfer.

### A typed-array channel for the browser viewer

Roadmap §3.4.5, which closes with it, and 3.4.5.1 above, which it supersedes: there is no VTP left on the viewer's render path to compress or not. The worker calls `surfaceBuffersOps` instead of `convertSurfaceOps`, which runs the same read, pipeline and surface extraction and returns the surface as the typed arrays a `vtkPolyData` is built from, numbered as the VTP file numbers its cells ([WASM](./wasm.md#handing-the-surface-to-a-renderer-as-arrays)). `benchmark/viewer_surface.mjs` times both paths on one WASM build and checks, before timing, that the two `vtkPolyData` hold the same points, cells and arrays value for value: the old path is `convertSurfaceOps` to a zlib VTP and `FS.readFile` in the worker, then `XMLPolyDataReader` on the main thread; the new one is `surfaceBuffersOps` in the worker, then the `vtkPolyData` built as `Renderer.loadSurface` builds it. The inputs are the zlib surfaces of the table above and `bench.py`'s tetrahedral grids at tiers M and L written as VTU with a point vector, a point scalar and a cell scalar. SEQ WASM build (Emscripten 6.0.9), Node 26, vtk.js 32.9.0, median of five, empty pipeline with `keepProvenance`:

| Input | Cells drawn | Read | VTP: worker + main | Arrays: worker + main | Speed-up |
| --- | ---: | ---: | ---: | ---: | ---: |
| surface, 20 000 triangles | 20 000 | 7.8 ms | 52.3 + 30.4 = 82.7 ms | 8.2 + 0.3 = 8.4 ms | 9.8× |
| surface, 180 000 triangles | 180 000 | 72.4 ms | 491.3 + 254.1 = 745.3 ms | 75.1 + 0.2 = 75.4 ms | 9.9× |
| surface, 980 000 triangles | 980 000 | 406.0 ms | 2724.5 + 1357.3 = 4081.7 ms | 409.6 + 0.2 = 409.8 ms | 10.0× |
| tetrahedra, tier M (257 250) | 14 700 | 27.0 ms | 90.5 + 12.6 = 103.1 ms | 70.5 + 0.1 = 70.7 ms | 1.5× |
| tetrahedra, tier L (998 250) | 36 300 | 101.6 ms | 326.8 + 31.7 = 358.5 ms | 276.2 + 0.2 = 276.3 ms | 1.3× |

*Read* is `readMesh` of the same file, which also copies the mesh into JavaScript, so it bounds the read from above. On a surface input the new worker half is the read and little else, and the main-thread half is a fraction of a millisecond at every size: the VTP's write (zlib), its base64 and inflate and vtk.js's XML parse were nine tenths of the old path. On a volume the surface is small and the skin extraction dominates, so the gain is the VTP's share of a smaller total. The main-thread half is what a user feels as a frozen page, and it falls from 13 ms–1.36 s to under 0.3 ms.

**The replay stays.** Every apply re-reads the file and replays the whole pipeline, which is what makes undo exact (a shortened pipeline replayed from pristine bytes). With the VTP gone, the read is a visible share of an apply. The same build, with `surfaceBuffersOps` timed against the read bound above:

| Input | `quality` | `smooth`, 10 Laplacian passes | both |
| --- | ---: | ---: | ---: |
| surface, 180 000 triangles | 69% of 105 ms | 26% of 276 ms | 24% of 305 ms |
| surface, 980 000 triangles | 69% of 566 ms | 25% of 1543 ms | 22% of 1742 ms |
| tetrahedra, tier M | 20% of 135 ms | 2% of 1099 ms | 2% of 1159 ms |
| tetrahedra, tier L | 20% of 518 ms | 2% of 4611 ms | 2% of 4864 ms |

The read dominates only the cheapest operation on a large surface. Caching a read mesh, or a prefix of the pipeline, between applies would hold a second copy of the mesh in a 32-bit heap that MEMFS already shares with the staged file, and would make undo depend on cache invalidation; the roadmap records it as not taken.

### A bounding-volume hierarchy for the distance query and a grid for find_interface

Roadmap 5.3 and 5.4.2, landed through [landing a performance change](#landing-a-performance-change): every row's digest equals the one before the change on SEQ and OpenMP at 1 and 4 threads, tiers S and M, except `distance_build`'s, which digests the accelerator's own layout and moved with it. The new rows `distance_to_surface_graded` (the cube with every coordinate cubed, a graded skin, against its own points) and `find_interface_proximity` (the halves matched by proximity) were added first, so their baseline digests came from the old algorithms; `closest_points` and `closest_points_graded` time the accelerator's build and `query_closest_points` alone.

- **The nearest-triangle search is a tree.** It walked a bucket grid in Chebyshev shells outwards from the query's own bucket until the shell's `(r - 1) * cell` bound passed the best distance: `O((d / cell)^3)` probes for a point at distance `d`, which for a point deep inside a volume is of the order of the triangle count, and every bucket of the skin's faces parallel to the shell. Two replacements were measured, both returning the minimum under `(distance², triangle id)` and so the old answer bit for bit (a test compares each with a scan of every triangle). An **occupancy pyramid** over the grid (5.3.1), the grid's occupancy at block sizes doubling up to at most four blocks per axis, descended best first with Euclidean bounds, was 2 to 3 times faster than the shells, but a cell's bound is the cell's, so a point far from the surface still opened every bucket of a patch around its nearest one. A **bounding-volume hierarchy** (5.3.2) of the triangles' boxes, sorted by the Morton key of their centres, split at the median and searched depth first, nearer child first, was a further 2 to 4 times faster with its build included, on the uniform and the graded skin alike, and replaced the grid in `DistanceQuery` (ABI 40). The reason it had been decided against, that its visit order would make the equidistant-triangle tiebreak observable, the total order answers. `grid_cell_size`, which sized the grid's buckets, is accepted and ignored.
- **`find_interface`'s matching.** The conforming mode grouped each side's facets into a `std::map` keyed on a heap vector per facet; both sides' records are now grouped by `group_facet_slots`, as `region_adjacency`'s are, and paired within each run. The proximity mode projected every master facet's centroid onto every target facet, and each of its corners onto every target again, `O(S × T)`; a `BucketTable` over the target facets' boxes grown by the tolerance (the `check_conformity` pattern) lists, for a point, every target that can be within the tolerance of it, in the order the scan met them, so the best target and its tiebreak are the scan's, and the master facets are matched in parallel.

Tier L (750,000 tetrahedra, about 30,000 skin triangles), median of three runs, seconds; "pyramid" is the occupancy pyramid this change measured and did not take:

| Row | SEQ old | SEQ pyramid | SEQ new | OpenMP ×4 old | OpenMP ×4 new |
| --- | ---: | ---: | ---: | ---: | ---: |
| `sample_distance` | 7.38 | 2.59 | 0.63 | 2.09 | 0.16 |
| `distance_to_surface` | 7.25 | 2.55 | 0.59 | 1.87 | 0.16 |
| `distance_to_surface_graded` | 2.25 | 1.11 | 0.46 | 0.54 | 0.13 |
| `closest_points` | | 2.64 | 0.61 | | 0.16 |
| `closest_points_graded` | | 1.26 | 0.45 | | 0.12 |
| `compute_sdf` | 3.68 | 1.44 | 0.38 | 1.17 | 0.10 |
| `remesh_volume` | 6.01 | 2.71 | 1.25 | 1.75 | 0.51 |
| `hausdorff` | 4.59 | 2.51 | 0.69 | 1.11 | 0.19 |
| `shrinkwrap` | 0.218 | 0.121 | 0.058 | 0.053 | 0.023 |
| `distance_build` | 0.0060 | 0.0062 | 0.0059 | 0.0047 | 0.0043 |
| `find_interface_proximity` | 66.8 | | 0.73 | 73.3 | 0.66 |
| `find_interface` (conforming) | 0.79 | | 0.77 | 0.70 | 0.61 |

`distance_build` and the conforming `find_interface` are within run-to-run noise of their old times (three alternating runs of five each: 5.9 to 9.0 ms and 0.79 to 0.83 s old, 5.8 to 5.9 ms and 0.73 to 0.80 s new); the conforming mode's matching was never its cost, which is the boundary facets both modes collect.

At tier XL (the 10,368,000-tetrahedron cube, about 173,000 skin triangles; `SEQ`, one thread, a warmup and one timed run, each row in its own process on a 15 GiB machine) the three rows that timed out in the [XL spike](./spikes.md) finish: `sample_distance` in 9.56 s, `distance_to_surface` in 9.51 s and `remesh_volume` in 18.87 s, with peak resident sets of 6.3, 6.3 and 10.0 GB, the setup's and `remesh_volume`'s own lattice. `compute_sdf` takes 0.62 s, `hausdorff` 5.18 s, `shrinkwrap` 0.42 s, `find_interface` 13.94 s and `find_interface_proximity` 13.84 s, its matching no longer the cost; the rows are in [`benchmark/xl_ops_seq.csv`](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/xl_ops_seq.csv). That machine's harness setup took 14 s where the spike's took 62 s, so only the timeouts compare across the two.

### Facet keys without records

Roadmap 5.4.3, landed through [landing a performance change](#landing-a-performance-change): every row's digest equals the one before the change on SEQ, THREADS at 1 and 4 threads and OpenMP at 1 and 4 threads, tiers S and M.

Every facet table grouped a record per facet: `extract_surface`'s held a 64-byte `FacetKey` (a size, four inline ids and a `std::vector` for longer faces), three indices and a parent, 88 bytes, and `group_facet_slots` copied each key into a 40-byte flat key again before sorting; `smooth`'s boundary marking (80 bytes), the dual graph behind `adjacency(kind="cell")` and KaHIP's `partition` (72 bytes) and the global face table (a `FacetKey` per slot) repeated the layout. `detail::group_facets` now takes a facet's id count and its ids straight from the mesh: at most four ids below `2^32 - 1` points are two to four `uint32` padded with `0xFFFFFFFF` (12 bytes for a tetrahedron's face), other short keys the flat key, and polyhedron faces sorted CSR rows. The record is gone: a slot's cell and local facet follow from its block's slot range, and the passes that emit the boundary walk blocks, cells and facets in slot order, which is the order they walked the records in. `FacetKey` itself, part of the exported `FaceLookup`, is unchanged.

Tier L, SEQ, one thread, the old and new `meshioplusplus_bench_ops` alternated, the median of two medians of three runs, seconds; peak resident set of the whole process (the setup included, which extracts the surface once itself):

| Row | Old | New |
| --- | ---: | ---: |
| `extract_surface` | 0.556 | 0.218 |
| `extract_skin` | 0.601 | 0.209 |
| `extract_surface_ragged` (polyhedra) | 0.539 | 0.206 |
| `adjacency_cell` | 0.537 | 0.269 |
| `adjacency_cell_ragged` | 0.528 | 0.281 |
| `smooth_volume` | 6.97 | 6.43 |
| `region_adjacency` | 0.668 | 0.600 |
| `find_interface` | 0.572 | 0.538 |
| `tet_to_poly` | 2.62 | 2.35 |
| `read_openfoam` (three alternating runs of five) | 1.05 to 1.09 | 1.01 to 1.03 |
| peak, `extract_surface`, tier L | 474 MB | 353 MB |
| peak, `extract_surface`, tier XL (10,368,000 tetrahedra) | 6.46 GB | 4.69 GB |
| peak, `adjacency_cell`, tier XL | 6.54 GB | 4.69 GB |

### Profiling `optimize_volume`

Roadmap 5.5.2. `valgrind --tool=callgrind --toggle-collect='meshioplusplus::optimize_volume*'` over the `optimize_volume` row at tier S (SEQ, RelWithDebInfo), inclusive instructions:

| Function | Share |
| --- | ---: |
| `optimize_volume` (63.2 G instructions) | 100% |
| `optvol_smooth_worst` (worst-cell smoothing) | 73.1% |
| `optvol_min_dihedral` (within it, mostly) | 70.2% |
| `acos` | 30.9% |
| `optvol_pass_edge_removal` | 10.7% |
| `optvol_pass_multi_face` | 7.3% |
| `optvol_guarded_odt` | 6.0% |
| `optvol_pass_23` | 2.6% |
| the five comparison sorts of the face and edge tables, together | 7.4% |

The comparison sorts of each sweep's face and edge tables, which the roadmap named as the likely cost, come to 7.4% between them: replacing them with `group_slots` would save at most that, and was not taken. `optvol_min_dihedral` took `acos` of all six edges of every tet a probe evaluates; `acos` is decreasing, with a slope of magnitude at least 1 and an error of about an ulp, so a cosine more than `1e-12` below the largest one already evaluated cannot give the least angle, and its `acos` is now skipped. The result is the same bit for bit (the row's digest at tiers S and M on every backend). Tier S, SEQ: 4.56 s to 3.34 s. What is left is the smoothing's algorithm, every tet of a star at every probe.

That is what the next change removed. The smoothing's kernel is now `detail::tet_flip_smooth_worst` (`detail/tet_flips.cpp`, shared with `adapt_volume`), and its line search stops looking at a probe once one tet of the star is at or below the acceptance threshold, since the star's least angle only falls as tets are added and the search reads nothing but the comparison ([the argument](./optimize_volume.md#scope-and-determinism)). Digests are unchanged at tiers S and M (SEQ) and on every backend and thread count at tier S; no arithmetic moved.

| Row (SEQ) | Instructions, tier S | Time, tier S | Time, tier M |
| --- | ---: | ---: | ---: |
| `optimize_volume` | 25.03 G to 14.86 G (−41%) | 2.39 s to 1.53 s | 39.9 s to 25.0 s |
| `adapt_volume` | 29.56 G to 23.47 G (−21%) | 2.87 s to 2.39 s | 18.8 s to 16.2 s |

### VTK XML parsed in place

Roadmap 5.7.4. The VTK XML readers gave pugixml's `load_buffer` the file's bytes, which it copies, so a read held the file twice; they now parse with `load_buffer_inplace` in a private copy-on-write mapping ([memory-mapped reading](./mmap.md#coverage)). A 960 MB inline-binary VTU of 20,000,000 points, read in a fresh process through the single header of the commit before and after (`ru_maxrss`, one thread): peak 2,715 MB to 1,799 MB, the file's size less the pages pugixml writes, and 4.1 s to 3.3 s.

### A THREADS backend for the Linux wheels

Roadmap 5.2. The manylinux wheels were built SEQ because gcc-toolset's libgomp cannot be linked statically, so none of the parallel paths on this page reached a pip user on Linux. The THREADS backend ([installation](./installation.md)) is a pool of `std::thread` workers inside the core: one pool per process, the caller taking chunks beside the workers, OpenMP's chunk of `max(grain / 4, 1)` claimed dynamically. Its digests equal SEQ's and OpenMP's on every row at tiers S and M, at one and four threads. Tier L, median of two medians of five runs, seconds (`benchmark/threads_text_io_L.csv`):

| Row | SEQ | THREADS ×1 | THREADS ×4 | OpenMP ×4 |
| --- | ---: | ---: | ---: | ---: |
| `sample_distance` | 0.595 | 0.594 | 0.164 | 0.161 |
| `clean_weld` | 0.848 | 0.867 | 0.342 | 0.327 |
| `extract_surface` | 0.210 | 0.200 | 0.109 | 0.098 |
| `smooth_volume` | 6.27 | 6.76 | 1.95 | 1.85 |
| `merge` | 0.187 | 0.187 | 0.098 | 0.090 |
| `refine` | 0.623 | 0.632 | 0.378 | 0.365 |

THREADS runs within 11% of OpenMP at four threads. At one thread it adds an indirect call per `parallel_for` and the exception guard, which `smooth_volume`, many short loops per pass, shows at 8%.

The published manylinux wheels, side by side (roadmap 5.2.1): 18.1.0, the last SEQ one, and 21.3.0, the newest THREADS one on PyPI at the time, Python 3.13 on a 4-core container, `MESHIOPLUSPLUS_NUM_THREADS` setting the threads. The operations run on 750,000 tetrahedra, median of five calls, the better of two rounds; the formats are `benchmark/bench.py --sizes L --formats vtu,xdmf --repeats 5` on 998,250 cells, zlib-compressed. Between the two releases the operations changed as well as the backend, so the threads' own share is the ×1 to ×4 step.

| | 18.1.0 (SEQ) | 21.3.0 ×1 | 21.3.0 ×4 |
| --- | ---: | ---: | ---: |
| `extract_surface` | 0.483 s | 0.179 s | 0.107 s |
| `merge` | 0.105 s | 0.102 s | 0.054 s |
| `clean` (weld) | 0.334 s | 0.221 s | 0.131 s |
| `refine` | 0.531 s | 0.527 s | 0.336 s |
| `smooth`, ten Taubin iterations | 7.41 s | 1.55 s | 0.72 s |
| `sample_distance` | 1.35 s | 0.177 s | 0.057 s |
| `vtu` write / read | 0.815 / 0.136 s | 0.942 / 0.159 s | 0.239 / 0.065 s |
| `xdmf` write / read | 0.176 / 0.095 s | 0.190 / 0.104 s | 0.063 / 0.061 s |

Both wheels crash in the first text conversion on Ubuntu 24.04, the libstdc++ symbol clash that v23 fixed ([the plan](./python_packages_plan.md)); they were timed with the system's `libstdc++.so.6` preloaded, which avoids it.

The macOS wheel contained no `libomp.dylib`: `AUTO` found no OpenMP and built SEQ, so a macOS user had no threads at all. The macOS and Linux jobs now build the THREADS backend alike, and the wheel's smoke test fails when the backend is another one (roadmap 5.2.2).

### Chunked number parsing, and writers one number at a time

Roadmap 5.7.2 and 5.7.1. `detail/chunked_parse.hpp` cuts a run of numbers at blanks into chunks, counts each chunk's tokens in parallel, prefix-sums the counts and parses each chunk into its slots in parallel; a token the reader's own parser would not take whole sends the reader back to its serial loop, so the values and errors are the serial ones (`test_chunked_parse`). The writers format their rows in parallel chunks through `CNumber` (`to_chars` for `%.16e` and `%.17g`). Tier L, same runs as above, seconds; "before" is the commit before the batch:

| Row | SEQ before | SEQ after | THREADS ×4 | OpenMP ×4 before | OpenMP ×4 after |
| --- | ---: | ---: | ---: | ---: | ---: |
| `read_vtu_ascii` | 0.258 | 0.244 | 0.111 | 0.230 | 0.113 |
| `read_vtk_ascii` | 0.062 | 0.070 | 0.055 | 0.066 | 0.056 |
| `read_gmsh_ascii` (4.1) | 0.096 | 0.098 | 0.101 | 0.102 | 0.095 |
| `read_gmsh22_ascii` | 0.266 | 0.254 | 0.241 | 0.248 | 0.236 |
| `write_gmsh` (ASCII) | 0.356 | 0.305 | 0.323 | 0.343 | 0.307 |
| `write_off` | 0.0142 | 0.0094 | 0.0091 | 0.0178 | 0.0072 |
| `write_stl` (ASCII) | 0.077 | 0.030 | 0.0153 | 0.083 | 0.0158 |

`read_vtk_ascii`'s SEQ row reads 10% slower inside `bench_ops`, where the chunked path is never taken; callgrind counts the same instructions for the read before and after, and the read of the same file alone, through the single header, times the same either way (0.085 to 0.090 s), so it is the benchmark process's heap, not the reader. Alone, the legacy VTK read of that 31 MB file goes from 0.080 s at one thread to 0.051 s at four. The Gmsh rows barely move: their nodes are parsed in parallel, but their element blocks, still serial, were most of the read; the next batch takes them on.

**The rest of the ASCII readers** (roadmap 5.7.2, second batch). Gmsh 4.1 and 4.0 element blocks go through the same token parse as their nodes (the element tag read and dropped, a 4.0 node tag below 1 or outside `int32` refused). Gmsh 2.2's `$Elements` has a line of its own length per element, so its lines are indexed (a serial walk over the newlines), parsed and checked in parallel, the blocks `append_element` would open decided by a serial pass over each line's type and tag count, and the rows filled in parallel; a token that is not a whole integer, an unknown type, a bad tag count or a short row sends the section back to the serial loop, extra integers after a row are ignored as before. Medit's `Vertices` and element tables go through `parse_tokens`, a `#` anywhere in a table refusing it (no number parse takes a token holding one), so a commented table reads serially. ASCII STL is cut by `chunk_lines` into chunks of whole lines, each read by the serial rule into its own rows, joined in order. Every digest equals the commit before on SEQ, OpenMP and THREADS at 1 and 4 threads, tiers S and M. Tier L, median of three interleaved rounds of `--runs 3`, seconds (`benchmark/chunked_readers_L.csv`):

| Row | SEQ before | SEQ after | THREADS ×4 before | THREADS ×4 after | OpenMP ×4 before | OpenMP ×4 after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `read_medit` | 0.130 | 0.148 | 0.153 | 0.032 | 0.152 | 0.034 |
| `read_stl` (ASCII) | 0.029 | 0.026 | 0.025 | 0.018 | 0.023 | 0.018 |
| `read_gmsh_ascii` (4.1) | 0.092 | 0.091 | 0.081 | 0.066 | 0.091 | 0.066 |
| `read_gmsh22_ascii` | 0.244 | 0.240 | 0.246 | 0.121 | 0.248 | 0.117 |

SEQ takes none of the parallel paths. `read_medit`'s SEQ row moved within the noise of the benchmark process, not the reader: Cachegrind counts the same instructions for the read before and after (2.307 and 2.308 G at tier M, three runs), and five more interleaved rounds at tier L timed the new binary faster (0.12 against 0.15 s). The Gmsh 4.1 read is now mostly its `$Entities` and the mesh assembly; STL's is the weld.

### Appended rows deflated in parallel

Roadmap 5.8.1. `append_rows` (`detail/hdf5_util.cpp`), which a [VTKHDF time series](./vtkhdf_time_series.md) uses for every step's arrays, wrote through `H5Dwrite`, so HDF5's deflate filter compressed each step on one thread. The whole chunks of an append now go through the direct-chunk writer that whole-dataset writes already use: compressed in parallel with `compress2` at the dataset's level, the last one zero-padded as HDF5 pads it, and written in ascending order. Rows that finish the dataset's partly written last chunk still go through HDF5, which reads, extends and re-deflates that chunk. `H5Util.AppendedGzipChunksMatchHdf5sOwnFilter` grows one dataset through `append_rows` and a twin through plain `H5Dwrite` over seven appends (head-only, aligned, unaligned with a tail, one chunk), and requires every stored chunk to be the same bytes with the same filter mask. XDMF does not append: its series writes each step's datasets whole, which were already parallel.

A series chunk is one step's rows, capped at 4 MiB, so the parallel path is only taken when one array of one step spans more than one chunk after its head. Ten steps of a hexahedral cube with a vector and a scalar point field, gzip 6, `VtkhdfTimeSeriesWriter.write_data` through the Python binding (OpenMP build, best of three):

| Points | 1 thread | 4 threads |
| ---: | ---: | ---: |
| 226,981 | 3.32 s | 3.24 s |
| 1,771,561 | 20.5 s | 8.0 s |

One thread runs the same compression on the caller, which is the work the `H5Dwrite` path did; below about 8 MiB per array and step there is nothing to spread.

### Link-time optimisation

Roadmap 5.12.3. `-DMESHIOPLUSPLUS_ENABLE_LTO=ON` sets `INTERPROCEDURAL_OPTIMIZATION` for every target of the tree (GCC 13.3, `-flto=auto`). It stays **off by default**. A SEQ tree with it and one without (no HDF5, no OpenCASCADE, the instruction gate's configuration) were compared:

- **Output**: every row of `meshioplusplus_bench_ops` (265 at tiers S and M) has the same digest in both.
- **Size**: the native CLI's text goes from 23.1 to 15.9 MB and `meshioplusplus_bench_ops`' from 21.4 to 13.6 MB, about a third less. The full LTO build of both took 6.5 minutes on 4 cores.
- **Speed**: mixed. Over the rows above 10 ms, two interleaved rounds, one thread, the geometric mean of LTO's time over the plain build's is 1.017 at tier S and 0.974 at tier M, and single rows move both ways by 20% to 60%. Cachegrind separates the real changes from the noise:

| Row (tier S) | Instructions, plain | With LTO | Ratio |
| --- | ---: | ---: | ---: |
| `read_vtk_ascii` | 11.3 M | 15.9 M | 1.40 |
| `mesh_cad_surface_untangle` | 269 M | 331 M | 1.23 |
| `gradient` | 203 M | 231 M | 1.14 |
| `read_ugrid` | 13.4 M | 14.5 M | 1.08 |
| `smooth_volume` | 942 M | 965 M | 1.02 |
| `split` | 9.64 M | 9.67 M | 1.00 |
| `hausdorff` | 154 M | 152 M | 0.99 |
| `decimate` | 43.2 M | 40.6 M | 0.94 |

Cross-unit inlining changes which loops GCC unrolls and vectorises, and on this core it costs about as much as it saves. A default would also need the instruction-count baseline re-recorded under it, and every consumer of the installed C++ API to accept LTO objects. The option is there for a builder who wants the smaller binaries; the wheels and the release binaries do not set it.

### Compression outside the library lock

Roadmap 5.8.2, first step. The process-wide lock that serialises HDF5 and the other non-thread-safe libraries ([threads and the GIL](./architecture.md#threads-and-the-gil)) is held for a whole read or write, so the deflate of one file's datasets kept every other thread out of HDF5. `detail::LibraryUnlock` gives every level the calling thread holds back for a stretch that makes no library call, and takes them again after; the parallel compress of `h5u_write_deflate_chunks` (whole-dataset writes and appended rows) and the parallel inflate of `h5u_read_deflate_chunks` run inside one. The invariant, no two threads inside the libraries, is unchanged: the chunks are read and written under the lock, only zlib runs outside it. `LibraryLock.UnlockReleasesEveryLevelAndRestoresThem` and `LibraryLock.ConcurrentGzipVtkhdfRoundTripsWithTheLockGivenUp` (eight threads, multi-chunk gzip datasets) cover it.

A 125,000-hexahedron box with a vector and a scalar point field written and read as gzip-6 VTKHDF through `_core.vtkhdf_write`/`vtkhdf_read`, k files at once from a `ThreadPoolExecutor`, `OMP_NUM_THREADS=1` as the architecture page recommends for a thread pool (best of three, OpenMP build, 4 cores):

| Files at once | Write before | Write after | Read before | Read after |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.45 s | 0.42 s | 0.10 s | 0.09 s |
| 2 | 0.87 s | 0.48 s | 0.18 s | 0.18 s |
| 4 | 1.73 s | 0.61 s | 0.37 s | 0.37 s |

Writes now overlap. Reads did not: a profile of one read showed half its instructions in HDF5's own inflate under `H5Dread`, reached through `read_dataset_rows`, the row windows the VTKHDF reader takes for its steps and pieces, which the parallel inflate did not cover. The second step extends `h5u_read_deflate_chunks` to any window of rows that spans more than one chunk (the window's chunks are read raw under the lock, inflated in parallel without it, and only the window's rows kept; `H5Util.RowWindowsOfAGzipDatasetMatchH5Dread` checks ten windows against `H5Dread`), and `read_vtkhdf` assembles its mesh from the arrays it has read with the lock given up. On the same files:

| Read | Before | After |
| --- | ---: | ---: |
| 2 files at once, 1 thread each | 0.18 s | 0.13 s |
| 4 files at once, 1 thread each | 0.37 s | 0.24 s |
| 1 file, 4 threads | 102 ms | 67.5 ms |
| 1 file, 1 thread | 97 ms | 95 ms |

What still runs under the lock is the HDF5 calls themselves (opening the file, reading the raw chunks and the small offset tables) and, in the writers, the preparation of the arrays between them.

### `decimate_volume` and `conservative_interpolate` rows

Roadmap 5.1.2. The two operations had no row in `meshioplusplus_bench_ops` because they were too slow for the sweep. Both were profiled at tier S under Callgrind before the rows were added; each change below leaves the rows' digests unchanged on SEQ and THREADS at one and four threads (tiers S and M for `conservative_interpolate`, S for `decimate_volume`), and `decimate_volume`'s output is also byte-identical before and after on boxes of 6, 9, 12 and 14 cells a side.

- **`decimate_volume`** spent 35% of its instructions on the inversion guard's "before" volumes and 30% rebuilding the link ring of each endpoint on every attempt. A tet's volume is now kept until one of its corners moves (a commit moves only the survivor), and a vertex's ring until its tets change (the endpoints, the corners of the tets that die and the survivor's new ring). Tier S goes from 1.48 to 0.86 s (SEQ).
- **Why it still grows far faster than the cell count.** The greedy order collapses onto one survivor again and again: on a box of 16 cells a side (24,576 tetrahedra) one vertex ends with 696 tets around it against 24 in the input, and every attempt on it walks that whole star, with 234,410 rejected collapses for 12,290 tets removed. Box sides 12, 14, 16 took 1.5, 22.6 and 110 s before, 0.96 and 10.3 s (12, 14) after. Bounding the star (a valence cap, or a priority that penalises a growing star) would change which collapses happen; that is a behaviour change for its own entry, so the row runs at tier S only.
- **`conservative_interpolate`** grows linearly (15.6x the cells, 13.9x the time from S to M) but allocated in every tetra-tetra clip: about a third of its instructions were `malloc` and `free`. The clip now reuses per-thread buffers, with every value computed as before. Tier S goes from 0.60 to 0.29 s and tier M from 12.2 to 5.75 s (SEQ; 1.6 s on four threads). The row runs at tiers S and M. A box-separation reject before the clip was tried and dropped: on these meshes nearly every candidate the grid returns has a box touching the target's, so it skipped almost nothing.

| Row (tier S, SEQ) | Before | After | Instructions |
| --- | ---: | ---: | ---: |
| `decimate_volume` | 1.48 s | 0.86 s | 8.89 G |
| `conservative_interpolate` | 0.60 s | 0.29 s | 3.14 G |

### Result-file reader and transform rows

Roadmap 5.1.2 and 5.14. `meshioplusplus_bench_ops` gains rows for the four result-file readers and for the operations an in-place `transform` would touch. Every existing row's digest is unchanged against the run before them (SEQ), and the new rows agree on SEQ and OpenMP at one and four threads (tier S).

- **`read_d3plot`, `read_op2`, `read_rst`, `read_xplt`** read the last of four states of a file written through each format's series writer (`LsdynaD3plotSeriesWriter`, `NastranOp2SeriesWriter`, `AnsysRstSeriesWriter`, `XpltSeriesWriter`), the tetrahedral cube with a displacement field under the name each writer keeps (`displacement`, `DISPLACEMENT`, `U`). The cost is in the state records: OP2 and the Ansys results file are four to six times the d3plot and xplt reads of the same mesh. From Python, `benchmark/bench.py`'s `all_formats()` already sweeps the four as volume formats.
- **`transform`** applies a skew rotation and a translation to the cube with a vector point field and a vector cell field, rotating both; **`mirror`** reflects it across `x = 0.5` with its vector data; **`flip_normals`** reverses the cube's surface; **`pipeline_transform_chain`** runs three `Transform` steps through `run_pipeline_steps` and writes the result as `vtu`.

| Row (SEQ) | S | M | L |
| --- | ---: | ---: | ---: |
| `read_d3plot` | 0.95 ms | 16.6 ms | 132 ms |
| `read_op2` | 2.9 ms | 68.9 ms | 623 ms |
| `read_rst` | 4.3 ms | 77.7 ms | 457 ms |
| `read_xplt` | 1.0 ms | 16.2 ms | 106 ms |
| `transform` | 0.04 ms | 1.2 ms | 6.8 ms |
| `mirror` | 0.19 ms | 4.0 ms | 23.9 ms |
| `flip_normals` | 0.01 ms | 0.09 ms | 0.28 ms |
| `pipeline_transform_chain` | 11.7 ms | 170 ms | 824 ms |

#### What an in-place `transform` could save

Roadmap 5.14 asked what share of a transform chain the copies are. The answer bounds it from above without stubbing anything: at tier L the chain's `vtu` write alone is 694 ms of its 789 ms (88%), and the three `transform` calls together are at most 20 ms (2.5%) even if every instruction in them were a copy, which it is not (each also transforms the points and rotates the vectors). A whole clone of the mesh is 2.2 ms (0.3%). The data-only operations are the same question with the points untouched, and the answer is the same: `data_rename` 3.7 ms, `data_drop` 3.5 ms and `data_calc` (`norm(velocity)`) 7.3 ms at tier L, each under 1% of the write that follows them in any pipeline that ends in a file. Tier M gives the same proportions (write 149 of 164 ms; `transform` 1.1 ms). The second, in-place entry point was therefore not added; the decision is recorded in the [roadmap's non-goals](./roadmap.md#non-goals-and-decisions-taken).

### Cell volumes without rebuilding the rings, and what bounds `decimate_volume`'s star

Roadmap 5.1.4. `valgrind --tool=callgrind --toggle-collect='meshioplusplus::decimate_volume*'` over the `decimate_volume` row at tier S put 34% of its instructions under `dv_tet_volume`, 1.26 million calls that reached `detail::cell_volume_from_corners` and, through it, the polyhedron `poly_measure`. That function rebuilt the cell's rings (three vectors) on every call although they depend on the cell type alone, and the three allocations were most of its cost. Each thread now keeps the rings of the last type it measured, and `poly_measure` receives the same input as before, so every volume is bit-identical (the digests of the whole tier S sweep are unchanged on SEQ and OpenMP at one and four threads). The shared kernel serves other operations too:

| Row (tier S, SEQ) | Instructions | Time |
| --- | ---: | ---: |
| `decimate_volume` | 8.86 G to 6.83 G (−23%) | 0.61 s to 0.46 s |
| `clean` | 54.7 M to 29.8 M (−45%) | 3.2 ms to 1.9 ms |
| `clean_weld` | 113 M to 63.6 M (−44%) | 7.1 ms to 4.3 ms |
| `octree_mesh_tet` | 6.66 G to 6.45 G (−3.2%) | |
| `tetrahedralize_octree` | 4.77 G to 4.63 G (−2.9%) | |
| `optimize_volume` | 14.86 G to 14.61 G (−1.7%) | |

Two things were tried for the superlinear growth and not kept. A sorted merge in place of the pairwise comparison of the duplicate-tet guard changed no output and no time (the guard is not where the time goes, and the guards reject in this order: the inversion guard takes 90% of the rejected attempts, 100,716 of 110,140 at 14 cells a side). Bounding the star changes which collapses happen, so it was measured as an experiment on Kuhn cubes of 8, 12 and 14 cells a side at half the tets, with the quality of `compute_quality` on the result:

| Rule (14 cells a side, 16,464 tets) | Time | Least dihedral | Largest aspect ratio | Inverted |
| --- | ---: | ---: | ---: | ---: |
| today | 2.7 s | 0.06° | 4.1e4 | 0 |
| valence cap 48 (a collapse refused when the survivor would have more tets) | 0.10 s | 0.10° | 7.4e5 | 0 (one at 12 a side) |
| valence cap 72 | 0.17 s | 0.00° | 1.5e9 | 1 |
| score × (1 + 0.5 × tets around both ends / 24) | 9.2 s | 0.33° | 7.1e3 | 0 |

The cap is 25 times faster and ends in degenerate and, in two of the six configurations, inverted tetrahedra: the collapses it forbids are the ones that were absorbing the slivers. The penalty gives better quality and is 3.5 times slower, and a factor of 2 changed nothing against 0.5. Neither is a better default, so the rule stands as it was and roadmap 5.1.4 is closed into the [non-goals](./roadmap.md#non-goals-and-decisions-taken) (a cap would be an option, a layout change to `DecimateVolumeOptions`). The unchanged rule's time at 16 cells a side (24,576 tets) is 38 s, with 234,410 rejected collapses; 30 cells a side was not run. The meshes are Kuhn cubes: the roadmap's graded Netgen mesh needs Netgen, which was not installed.

### Which byte-level kernels dominate a read (vector kernels, measured)

Roadmap 5.15 asked whether a kernel dominates enough to justify variants selected at run time. `valgrind --tool=callgrind` over the rows below at tier M (SEQ), collecting only the registry call a row times; the new rows `read_vtu_base64`, `read_vtk_binary` and `write_vtu_base64` exist for this and sit beside `read_vtu_ascii`:

| Row | Largest shares |
| --- | --- |
| `read_vtu_ascii` | `vtu_parse_ascii` 57%, libc `isspace` 17%, `std::from_chars` 8%, the XML parse 8% |
| `read_vtu_base64` (zlib-compressed, the writer's default) | zlib inflate 46% and `adler32` 16%, base64 decoding 17% (`vtub_decode_groups_window`) and 5% (its constructor), the XML parse 3% |
| `write_vtu_base64` | zlib deflate over 90%; base64 encoding is under 1% |
| `read_vtk_binary` (big-endian legacy VTK) | buffer zero-fill 49% (`memset`, in array construction), the byte-swapping read loop 35%; the row takes 0.13 ms at tier S and 2.3 ms at M |
| `distance_to_surface` | `sd_nearest_triangle` (with the bounding-volume box tests inlined in it) 74% and `closest_point_on_triangle` 21%, both floating-point arithmetic |

No kernel qualifies. Base64 is the largest byte kernel and 17% to 22% of a read dominated by zlib; encoding is not visible on the write side. The byte swap is 35% of a read that takes two milliseconds at 160,000 tetrahedra. The floating-point paths (number text, the distance query) are arithmetic and not the comparisons whose vector form is bit-identical to the scalar one. So the dispatch layer (`target_clones` on GCC and Clang, a `cpuid` pointer for MSVC, a WASM build flag, a scalar-against-vector test and an environment override) is not built, and the decision against intrinsics and `-march` flags stands.

The profile did show a cost that needs no vector unit: `vtu_parse_ascii` counted and skipped tokens through libc's `isspace`, a function call per byte. It now uses `text_is_blank`, the classic-locale test the other text readers share. Output is unchanged (the tier S sweep's digests agree on SEQ and OpenMP at one and four threads); `read_vtu_ascii` falls from 24.7 M to 19.0 M instructions (−23%) at tier S and from 31.7 ms to 24.5 ms at tier M.

### Read-ahead in sequences

Roadmap 5.11.1. `"Prefetch": true` reads step `i + 1` on a second thread while step `i` is processed and written ([sequences](./sequences.md#prefetch)). Eight VTU files of 82,944 tetrahedra, one per step, through the C++ engine (`run_sequence_json`), best of three, written one file per step:

| Chain | Threads | Serial | Prefetch |
| --- | ---: | ---: | ---: |
| none (a copy) | 1 | 0.630 s | 0.562 s (−11%) |
| `ExtractSurface` | 1 | 0.242 s | 0.180 s (−26%) |
| none | 2 | 0.337 s | 0.290 s (−14%) |
| `ExtractSurface` | 2 | 0.182 s | 0.131 s (−28%) |
| none | 4 | 0.195 s | 0.192 s |
| `ExtractSurface` | 4 | 0.141 s | 0.161 s (+14%) |
| `Smooth`, 5 iterations | 4 | 0.763 s | 0.829 s (+9%) |

With fewer threads than cores the second thread has a core of its own and the read hides behind the processing; with a thread per core it competes with the operations' parallel loops for them. So the option is off by default and aimed at the serial build the release CLI is. At two threads, with `ExtractSurface`, a prefetching run is already faster than the serial run at four threads. The files are bit-identical to the serial run's (a test in `test_sequence.py` compares them, for both engines, and the failure case: a step that cannot be read).

The other half of roadmap 5.11, fields-only reads (skip the geometry of a static series after its first step), was measured on a build with HDF5: twelve steps of 162,000 tetrahedra, one step read in full against the same step read with `points_only` (which reads the points and cells and no data):

| Format | Full step read | Geometry only | Geometry share |
| --- | ---: | ---: | ---: |
| XDMF | 1.4 ms | 0.9 ms | 66% |
| VTKHDF | 4.6 ms | 4.1 ms | 88% |

and a whole step of an XDMF series converted to VTU files takes 39.8 ms, so the read is 3.5% of it and the geometry 2%. A flag that skipped the geometry would save at most that, which is why it was not built ([roadmap](./roadmap.md#non-goals-and-decisions-taken)). Exodus has no series writer here, so it was not measured.

### The physics-ML layers and the converters

Roadmap 5.1.2. `benchmark/bench_ml.py` times the Python layers a training loop calls on top of the C++ operations, and the payload layers of the ParaView and Blender converters, which import neither VTK nor Blender and so run without the host application. A Kuhn tetrahedral cube of 30 cells a side (29,791 points, 162,000 tetrahedra) with one smooth point field, SEQ-agnostic Python entry points, best of five in milliseconds:

| Layer | Case | Time |
| --- | --- | ---: |
| `sample_grid` | onto a 32³ lattice | 124 ms |
| `sample_grid` | onto a 64³ lattice | 155 ms |
| `select_points` | `farthest`, 2,048 points | 28 ms |
| `select_points` | `grid`, 2,048 points | 16 ms |
| `select_points` | `random`, 2,048 points | 0.9 ms |
| `proximity_graph` | radius 0.083 over the points | 158 ms |
| `proximity_graph` | 8 nearest neighbours | 38 ms |
| ParaView | mesh to the VTK payload (`_to_vtk_payload`) | 0.75 ms |
| Blender | mesh to the `bpy` arrays (`_to_blender_payload`, which first reduces the tetrahedra to their surface) | 9.9 ms |
| Blender | the surface's arrays back to a mesh | 0.3 ms |
| dataset | eight manifest entries, saved and loaded | 0.24 ms |

Nothing here is slow for the size: the lattice sampler grows with the lattice and the proximity graph with the radius, both parallel in the core, and the converters move whole arrays. The ParaView payload is a view of the mesh's arrays (0.75 ms at 162,000 cells), so a conversion there is dominated by VTK's own object construction, which this layer does not include. The WASM ingestion of a JavaScript mesh (roadmap 5.9) is the one integration without a number: it needs the Emscripten build.

### Profile-guided optimisation

Roadmap 5.12. `-DMESHIOPLUSPLUS_PGO=GENERATE` then `USE` (GCC and Clang, one build directory; see [installation](./installation.md)) was measured against the plain build and link-time optimisation on four SEQ Release builds of `meshioplusplus_bench_ops` (GCC 13.3, the release CLI's backend): plain, LTO, PGO, and PGO with LTO. The profile came from one training run of the harness itself, `meshioplusplus_bench_ops --tier S --tier M` (12.5 minutes instrumented, 347 profile files). The gate held: all 145 rows of tier S have the same digest in all four builds, on one thread.

Instruction counts, tier S, one thread, against the plain build (`bench_instructions.py`):

| Build | Median row | Whole sweep | Rows more than 1% slower | Rows more than 5% faster | Worst rows |
| --- | ---: | ---: | ---: | ---: | --- |
| LTO | +1.0% | +2.5% | 72 | 14 | `read_vtk_binary` +50%, `read_vtk_ascii` +40%, `read_vtu_ascii` +37% |
| PGO | −3.6% | −4.3% | 36 | 55 | `voxelize` +49%, `read_stl_binary` +49%, `read_gltf_weld` +40%, `fit_primitives` +28% |
| PGO with LTO | −5.0% | −7.2% | 36 | 72 | `voxelize` +49%, `fit_primitives` +44%, `read_stl_binary` +39%, `read_gltf_weld` +38% |

The counts fall for most rows (the surface and region extractions by 20 to 35%), and the rows that rise are the ones the profile weighs least, whose cold code is laid out for size. The time does not follow: over the 18 rows that take 30 ms or more in the plain build (7.5 s of the sweep), best of five, one thread, the median ratio of time is 1.007 for LTO, 1.008 for PGO and 1.013 for PGO with LTO, and the total 1.027, 1.007 and 0.996: `decimate_volume` 471 ms plain, 439 LTO, 507 PGO, 396 with both; `optimize_volume` 1497, 1498, 1538, 1527 ms; `adapt_volume` 2446, 2454, 2432, 2445 ms. The shorter rows are inside the noise.

The roadmap's bar for putting a two-stage build in the release workflows was no row more than 2% slower and a median at least 5% faster. PGO fails the first part on 36 rows (by instruction count) and shows no gain in time on the rows where time is spent, so the release builds do not use it; the option stays, off by default, for a workload that resembles the training run.

### The JS-to-core copy in WebAssembly

Roadmap 5.9. `writeMesh` of a JS mesh object copied every typed array into the core one element at a time through embind and then a second time into the core's own buffer. A typed array whose element type converts value for value to the destination's dtype is now written straight into that memory with one `set` on a typed-array view of it; a plain `Array`, a BigInt array into anything but a 64-bit integer, and a narrowing keep the element path ([WebAssembly](./wasm.md#passing-typed-arrays-is-the-fast-path)).

`tests/wasm/bench.mjs`, Node 22 with the sequential artifact built by Emscripten 6.0.3 without zlib, HDF5 or netCDF (the build the container could make), a Kuhn cube of 998,250 tetrahedra and 175,616 points with one point field and one cell field, best of three:

| Step | Before | After |
| --- | ---: | ---: |
| `writeMesh` (JS object to the core to a binary `.vtk`) | 846.6 ms | 251.0 ms (−70%) |
| `readMesh` (the file to the core to a JS object) | 86.5 ms | 86.2 ms |

The threaded artifact measures the same (248 ms and 88 ms). Behaviour is unchanged: a script writing the same mesh with every combination of connectivity (`Int32Array`, `Uint16Array`, `BigInt64Array`, a plain `Array`, a subarray view) and point data (`Float64Array`, `Float32Array`, `Int32Array`, `Int16Array`, `Uint8Array`, `BigInt64Array`, a plain `Array`) and hashing what `readMesh` returns gives the same SHA-256 on the artifact before and after, and `tests/wasm/smoke.mjs` passes the same 223 steps on both (the 31 that fail need HDF5 or netCDF, which that build lacks). A new smoke step pins the equivalence of the array flavours.

### The WebAssembly heap ceiling

Roadmap 5.13.1. The artifacts are linked with `-sMAXIMUM_MEMORY=4GB`. `tests/wasm/bench.mjs` at larger sizes (a write to a binary `.vtk` and a read-back, one run each, sequential artifact; the sizes are Kuhn cubes of 130, 140, 150, 160, 180 and 200 cells a side):

| Tetrahedra | 2 GB ceiling | 4 GB ceiling |
| ---: | --- | --- |
| 13.2 M | `writeMesh` 5.2 s, `readMesh` 1.4 s | 5.9 s, 1.6 s |
| 16.5 M | `std::bad_alloc` in `readMesh` | 8.3 s, 2.1 s |
| 20.3 M | `std::bad_alloc` | 9.7 s, 2.5 s |
| 24.6 M | `std::bad_alloc` | 13.2 s, 2.8 s |
| 35.0 M | `std::bad_alloc` | `std::bad_alloc` |
| 48.0 M | `std::bad_alloc` | `std::bad_alloc` |

The ceiling for this round trip moves from between 13 and 16 million tetrahedra to between 25 and 35 million. The times at 13.2 million differ by the noise of two single runs; nothing is paid for the larger ceiling until the heap grows past 2 GB. See [WebAssembly](./wasm.md#the-heap-ceiling).

### Profiling `boundary_layer`

Roadmap 5.17.1. The row grows four layers on the CAD box's skin twice, once from triangles and once from quads with the layers reversed. It was the second-heaviest row at 19.4 G instructions. Callgrind put 99% of the row in `bl_front_crossings`, the test that no layer cell crosses the front. Its rounds of re-sweeping, which the roadmap item had suspected, held almost nothing. Within the front test, 92% went to `tri_tri_intersect` and 72% to `orient3d`'s exact stage. Every cell face on the box's flat walls is coplanar with its neighbours' wall triangles, so the floating-point filter cannot decide them. The exact stage then built each expansion in a `std::vector`, and `operator new` and `free` alone took about 35% of the row.

Two changes, each leaving every digest of tiers S and M unchanged on SEQ, OpenMP and THREADS at 1, 4 and 8 threads:

- **The exact stages of `orient2d` and `orient3d` on the stack** (`detail/predicates.cpp`). They perform the same expansion arithmetic in the same order on fixed buffers: at most 192 components for `orient3d` and 16 for `orient2d`. Their values are therefore bit-identical to the vector code's, which `Predicates.ExactStagesMatchTheVectorArithmetic` checks on 20,000 coplanar and collinear inputs. `incircle`, `insphere` and the exact constructions of `detail/expansion.hpp` keep the vector code.
- **A box test before `tri_tri_intersect`** in `bl_front_crossings`. A front triangle is tested against a cell face only when their boxes touch. Two closed triangles with strictly disjoint boxes cannot meet, and the test is exact, so only pairs it would have answered false are skipped.

| Row | Before | Stack expansions | And the box test |
| --- | ---: | ---: | ---: |
| `boundary_layer`, instructions (tier S) | 19.41 G | 7.67 G | 1.13 G |
| tier S, SEQ | 1.27 s | 0.61 s | 0.106 s |
| tier M, SEQ | 8.30 s | | 0.59 s |
| tier M, THREADS, 4 threads | 2.24 s | | 0.21 s |

The front test is still 82% of what remains. Most of it is now `inside`'s orient3d pairs, with `tri_tri_intersect` at 13% and the two surface meshes at 13%. Rejecting a point by the cell's box before `inside` was not taken: `inside` accepts the points within the half-spaces of a nearly convex cell, which a box does not bound in general.

The stack expansions also move the other rows whose predicates reach the exact stage: `hull` falls 54%, `silhouette` 11%, `mesh_cad_surface_lop_corners` 3.1%, `delaunay_2d` 3.2%, `mesh_cad_surface_reparam` 2.1% and `clip` 1.8%.

### Profiling `octree_mesh_tet`

Roadmap 5.17.2. The item suspected `octree_mesh_fix_volumes`, the three whole-mesh passes (collapse, cap, sliver) of the tetrahedral output. Callgrind on the `octree_mesh_tet` row (tier S, the warmup and one run) puts them under 4%. Since the volume fix, the passes are skipped when no tetrahedron needs them. The row splits as follows:

| Phase (`octree_mesh_tet`, tier S) | Share |
| --- | ---: |
| `octree_mesh_optimize` | 48% |
| of which `tet_dihedral_angles` (`atan2`, `acos`) | 24% |
| of which `optimize_volume`'s flips | 16% |
| `octree_mesh_stuffed_lattice` | 35% |
| of which the winding number at the lattice vertices (`fast_windings`) | 17% |
| of which the cut points' bisection on the winding number | 16% |
| the octree, the skin and the rest | 17% |

`tetrahedralize_octree` has the same shape: the optimizer takes 40%, the lattice 37% and the surface mesh and Hausdorff check the rest.

**Taken: each dihedral angle once** (`operations/octree_mesh_optimize.cpp`). `octmo_min_dihedral` and `octmo_max_dihedral` each called `tet_dihedral_angles` for the same tetrahedron, and the two were always paired. One call now gives both, since the six angles come back ascending. The optimizer also recomputed angles nothing read: a whole-mesh pass right after the ODT relocation, and every tetrahedron again on each of the dihedral-floor guard's up to 64 sweeps. Now only the tetrahedra around the nodes the previous sweep put back are recomputed; the others' corners did not move. Every value is the one the old code computed, and every digest of the octree rows at tiers S and M is unchanged on SEQ, OpenMP and THREADS at 1, 4 and 8 threads.

| Row (SEQ) | Instructions, tier S | Tier S | Tier M |
| --- | ---: | ---: | ---: |
| `octree_mesh_tet` | 6.45 G → 5.49 G | 0.64 → 0.57 s | 4.06 → 3.41 s |
| `tetrahedralize_octree` | 4.63 G → 4.06 G | 0.52 → 0.44 s | 5.14 → 4.55 s |

**Not taken: the cut points' bisection.** `isosurface_stuff` asks for the interface point on each edge that changes sign. The callback walks the skin crossings of the edge from its inside end. When no crossing takes the winding number below the threshold, it falls back to 40 steps of bisection, each a full `fast_winding`. That fallback exists for open skins, yet it takes 16% of this row on a closed box. Why it is reached has not been measured; a crossing that lands on a triangle edge, reported twice or not at all, is the likely cause. Any faster answer would have to give the same 40 comparisons to keep the cut points' bits, so changing it is a behaviour change. It is left open in the roadmap, as are the lattice's own winding numbers, which already use the fast approximation.

### Profiling `adapt_volume` and `conservative_interpolate`

Roadmap 5.17.3. Callgrind on each row at tier S (SEQ, the warmup and one timed run, inclusive instructions as a share of the operation's own count; `adapt_volume`'s input, the octree tetrahedra built once by the warmup, is left out). The roadmap's rule was to write an item only for a phase that holds more than a third of a row and has a shape that keeps the output. Neither row has one, so no item was written.

| `adapt_volume` (23.2 G a run) | Share |
| --- | ---: |
| `InEnvelope`: the moved boundary's distance to the input skin (`query_surface_projections_filtered`) | 27% |
| `SmoothInteriorPass` | 27% |
| of which the shared worst-cell smoothing (`tet_flip_smooth_worst`) | 22% |
| `SwapPass` | 15% |
| `TryCollapse` | 15% |
| the Hausdorff check of the result | 5% |
| `tet_min_dihedral`, across the passes | 19% |

The two largest phases are each just over a quarter. The smoothing was the subject of [profiling optimize_volume](#profiling-optimize_volume). The envelope queries are nearest-triangle searches (`sd_nearest_triangle_if`) through the same `DistanceQuery` the distance rows reworked, first with [a frozen bucket grid](#frozen-bucket-grid-in-distancequery-abi-23) and then with [a bounding-volume hierarchy](#a-bounding-volume-hierarchy-for-the-distance-query-and-a-grid-for-find_interface).

| `conservative_interpolate` (3.1 G a run) | Share |
| --- | ---: |
| `cons_build_overlap`, inclusive | 98% |
| of which its own instructions: the tetrahedron-tetrahedron clip, inlined | 87% |
| of which the candidate lists' sorts (exclusive) | 6% |
| reading the points | 2% |

The phase above a third is the overlap computation itself. Its allocations were removed under roadmap 5.1.2 ([those rows](#decimate_volume-and-conservative_interpolate-rows)), where a box-separation reject before the clip was also measured and dropped.

### Rows for every operation

Roadmap 5.1.5. Forty-six rows were added to `meshioplusplus_bench_ops` for the operations that had none, so the determinism check and the instruction gate now see a change to them. Each runs on the tier's cube, its surface or its points, with the options a user would pass first, and its digest covers the returned mesh and the result's counters and measures (the transform for `registration`, `register_landmarks` and `auto_align`; the pixels for `bake_texture`; the report for `stats`, `check_quality`, `check_tetrahedra`, `data_info` and `data_integrate`):

- **Cutting and outlines:** `clip` and `silhouette` of the surface, and `fit_curves` on a chained `slice` of it. The planes sit 0.3 of a lattice step off the lattice so that no point lies on one.
- **Graphs:** `multiscale_graph` (three bistride coarsenings of the tetrahedral cube) and `multiscale_graph_decimate` (three decimations of the surface), each with edge features and the interpolation.
- **Surface geometry:** `geodesic` (from point 0), `parameterize`, `bake_texture` (a 256² image of a point field on the parameterized surface), `eigenmodes` (ten Laplacian modes), `offset_surface` and `thicken` (half a lattice step), `remove_islands` (the surface beside a copy shrunk to a fiftieth), `deviation` (the inflated surface against the surface), `measure` (two seeded planes, their distance and a flatness), `auto_align`, `refine_patches` and `constrain_primitives` (the cube's segmented and fitted skin), `recognize_holes` (an 8 × 8 grid of fitted tubes), and `fit_cad_iterate` (two rounds on the native backend).
- **Curved cells, sweeps and clean-up:** `check_curved_jacobian` and `untangle_curved` (the quadratic cube with every 200th inner node thrown into its neighbours), `sweep_path` (a square of quads round a trefoil), `loft` (four sections), `sweep_hex` (the skin of a bent block), `clean_quads` (a square of quads with a doublet in every seventh), `pillow_hex` (a block of hexahedra), and `boundary_layer_curved` (layers on the quadratic cube's skin). Their digests agree on SEQ, OpenMP, THREADS and TBB; `NATIVE` and `KRATOS` agree with each other and widen the 32-bit cell data to 64 bits, as for `boundary_layer`, so the rows that attach some differ from `MESHIO`'s.
- **Point sets:** `hull` (the jittered cube's points), `delaunay_2d` (its bottom face), `point_normals` and `reconstruct_surface` (the surface's points, with no cells), and `registration` (point-to-point ICP of the shifted surface onto the surface, from the identity) and `register_landmarks` (the same points as landmarks).
- **Volume:** `diagnose_volume` (the cube; `diagnose` is the same report of its surface), `untangle` and `check_tetrahedra` (the cube with every 50th interior point pushed 1.5 lattice steps along a diagonal), `morph` (a smooth displacement field), `check_conformity` (the green-closed refinement of `undo_green`), `tessellate` (the quadratic cube, one level), `select` (a box) and `edit_regions` (union, intersection and difference of two overlapping boxes).
- **Repair:** each operation on the cube with the defect it mends: `split_non_manifold` (two cubes joined at a face), `fill_holes` (the surface without the triangles round every 60th point), `fix_cell_orientation` (every other tetrahedron mirrored), `stitch` and `repair_ladder` (the surface with holes, no point shared), `remove_degenerate_faces` (every 50th point almost on a neighbour), and `resolve_self_intersections` and `wrap` (two cubes overlapping at a corner, their edges not aligned, the wrap with cells of two lattice steps), with `wrap_sharp`, `wrap_close` (gaps of three cells) and `wrap_local` for the options. On four threads at tier M (10,800 triangles a cube surface), `split_non_manifold` takes 12 ms, `fill_holes` 3 ms, `fix_cell_orientation` 10 ms on 162,000 tetrahedra, `stitch` 36 ms, `remove_degenerate_faces` 2 ms, `repair_ladder` 0.2 s, `resolve_self_intersections` 1 to 1.5 s and `wrap` 3 s, nearly all of it winding numbers. The `untangle` row was re-recorded 3.7% higher when wedges and pyramids joined it, since every corner now asks which of four shapes it belongs to; its digest did not move.
- **Fields and data:** `estimate_error` (the Zienkiewicz-Zhu indicator of the smooth field, a tenth of the cells marked), `error_size` (sizes for half its global error), `metric` (`prepare_metric` on a graded diagonal metric with a gradation of 1.3), `colorize`, `coordinates` (cylindrical components of a rotating velocity), `blend` (the cube and its jittered twin, points included), `iga_sample` (the CAD box refined to the tier's lattice and elevated once), `stats`, `check_quality`, and the data operations `data_calc`, `data_condition`, `data_info`, `data_manage`, `data_integrate` and `tensor_invariants`.
- **Ragged:** `clean_ragged` and `merge_ragged` (welded onto itself) on the polyhedron and polygon blocks of `reorder_ragged`, the rows [CSR staging in `clean` and `merge`](#csr-staging-in-clean-and-merge) is measured on.

`cut` and `cut_quadrature` run only in a build with CutCells (`MESHIOPLUSPLUS_WITH_CUTCELLS`), as `tetrahedralize` runs only with Netgen; the gate's SEQ build has neither, so neither is gated. Five operations have no row. `remesh_quads` runs an external `quadriflow` or Instant Meshes executable as a subprocess, whose output the harness cannot pin. MMG's `adapt`, `mesh_domain`, `move` and `discretize_levelset` (and `metric_from_hessian` beside them) need the MMG add-on. `profile_solid` needs a CAD provider. `hollow` is `thicken` inward with its own default, the same path and the same digest. The sequence driver reads and writes files, so its cost is the formats' rows. Format detection (`detect_format`, `sniff_format`) is not an operation.

At tier S every new row finishes in under 0.8 s on SEQ, and every one in under 2.3 s at tier M. These rows run above 100 M instructions at tier S, and they are the ones the next audit reads, as the [performance roadmap](./roadmap.md#performance) read the last:

| Row (tier S) | Instructions |
| --- | ---: |
| `eigenmodes` | 1,431 M |
| `check_conformity` | 973 M |
| `untangle` | 704 M |
| `registration` | 325 M |
| `estimate_error` | 261 M |
| `clean_ragged` | 222 M |
| `tessellate` | 215 M |
| `parameterize` | 159 M |
| `metric` | 158 M |
| `morph` | 118 M |
| `reconstruct_surface` | 106 M |
| `data_integrate` | 100 M |

Two of them look heavy for their work. `check_conformity` only checks a green-closed refinement for hanging nodes, yet costs 27 times the `refine` row (36 M). `data_integrate` integrates one three-component cell field over 10,368 tetrahedra at about 10 k instructions a cell. Neither has been profiled.

### Rows for the math on meshes

Nine rows cover the operations of the former roadmap section 15, on the same cube of 10,368 tetrahedra at tier S. Their digests agree on SEQ, OpenMP, TBB and the THREADS pool, on one and on four threads.

| Row | Input | Instructions (tier S) |
| --- | --- | ---: |
| `estimate_error_spr` | the smooth field of `estimate_error`, the indicator from the recovered patches | 535 M |
| `error_metric` | the same field, a complexity of as many vertices as the cube has | 254 M |
| `vortex_criteria` | the five volume criteria and the wall shear of an array of cells of rotation and strain | 287 M |
| `vector_field_topology` | the same flow: its zeros and their separatrices | 212 M |
| `dec_operators` | the cube: three incidence matrices and the circumcentric stars | 177 M |
| `helmholtz_hodge` | the same flow | 3,914 M |
| `mortar_interface` | two unit squares of 4n and 3n divisions, cut along opposite diagonals | 212 M |
| `sequence_pod` | forty snapshots of two travelling waves held in memory, four modes | 118 M |
| `sequence_dmd` | the same snapshots | 117 M |

`helmholtz_hodge` is the most expensive row of the table: it solves for a potential on the points and one on the faces, and the face system is the larger and the denser of the two. It gains nothing from four threads. The two sequence rows count the building of each snapshot, which is part of what they visit.

### Rows for reconstruction, deformation and UVs

Seven rows cover the methods of the former roadmap section 17. Their digests agree on SEQ, OpenMP, TBB and the THREADS pool, on one and on four threads, and on the MESHIO, NATIVE and KRATOS meshes.

| Row | Input | Instructions (tier S) |
| --- | --- | ---: |
| `parameterize_slim` | the surface of `parameterize`, by SLIM and with skyline packing | 1,020 M |
| `reconstruct_poisson` | the points of `reconstruct_surface`, screened Poisson | 191 M |
| `reconstruct_pivot` | the same points, ball pivoting | 76 M |
| `deform_arap` | the surface, one side held and the other turned | 56 M |
| `deform_arap_volume` | the tetrahedra, with the same handles | 731 M |
| `deform_cage` | the cube in a sheared cage of 192 triangles, mean value coordinates | 355 M |
| `deform_cage_green` | the same, Green coordinates | 394 M |

`deform_arap_volume` spends its time on the factorisation of the volume's matrix, done once, whose fill grows faster than the points do; it has no row at tier L.

## Every format

`benchmark/bench.py` also times a write and a read of **every** format meshio++ both writes and reads back, each fed the largest input its [conformance declaration](./conformance.md) says it keeps: the synthetic tetrahedral cube for volume formats, its surface for surface formats (STL, OBJ, PLY, …), its points for point clouds.

An explicitly tested single-type exception also participates: MFM rejects the mixed conformance mesh but round-trips the harness's tetrahedral cube. This does not change its conformance declaration or imply mixed-cell support. Gmsh 4.1 was a second exception until its writer allocated an entity per cell block (its conformance row now passes), so it is selected through the conformance table like any other format, still on the tetrahedral cube. Use `--formats mfm,gmsh` to measure those reader/writer paths.

```sh
python benchmark/bench.py --sizes S,M --out results_all.csv            # every format
python benchmark/bench.py --sizes L --formats vtu,gmsh22,xdmf,med      # a subset
python benchmark/bench.py --sizes M,L --formats mfm --repeats 7      # single-type MFM
python benchmark/bench.py --sizes L --formats vtu,stl_binary --memory  # with peak RSS
```

A format's default write is one encoding; `VARIANTS` adds a row for another, so far `stl_binary` (STL written with `binary=True`, read back by the same reader). A variant is swept only when its base format is, with the same input kind, so a narrowed conformance table gives no variant row. `--memory` adds `write_peak_mb` and `read_peak_mb` (roadmap 5.1.3): each write and each read runs again in a fresh interpreter that first loads the input (from an `.npz`, without the transient peak of building it), the format and `_core`, then resets the high-water mark (`/proc/self/clear_refs`, Linux) and reports how far the operation raised it above the resident set it started from. Elsewhere the reset is not available and the column is the rise over the process's earlier peak, a lower bound. One subprocess per operation makes the sweep slower, so the flag is off by default.

| `--sizes M --memory` | write | read | write peak | read peak |
| --- | ---: | ---: | ---: | ---: |
| `stl` (ASCII) | 55.8 ms | 18.6 ms | +2.2 MB | +9.1 MB |
| `stl_binary` | 2.7 ms | 3.5 ms | +2.1 MB | +2.7 MB |
| `vtu` | 160.0 ms | 70.9 ms | +17.7 MB | +27.1 MB |

The sizes are 6·(n−1)³ tetrahedra for n = 16, 36 and 56 points per edge (about 20k, 250k and 1M). Legacy meshio is optional here: with `MESHIO_LEGACY_SRC` pointing at a source checkout's `src`, or `meshio` installed, the curated comparison above fills its legacy columns; without it only the meshio++ columns are written.

### Text I/O: MFM baseline

The first prerequisite for roadmap §3.1.1 was MFM benchmark coverage. Its original native reader stored the remaining file in owning token strings, including the discarded reference arrays. The [before/after evidence](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_mfm.csv) preserves all 14 baseline rows and adds 14 after rows on MESHIO: SEQ at one thread and OpenMP/TBB at 1/4/8 threads. Written-file SHA-256 values and parsed-mesh SHA-256 values (points, block types/connectivity and `mfm:ref`, including array shapes and dtypes) agree across stages and all configurations; parsed arrays also match the generated input, with the writer's default subdomain value of one.

Recorded on 2026-10-03 against native source commit `3b0791205bd68cdd50d3127d1aa9d08047ba9900`, AMD Ryzen 7 255, Release/MESHIO, HDF5/netCDF/zlib enabled. SEQ/TBB use Clang 23.1.1 and OpenMP uses GCC 16.2.1, all with `-O3 -DNDEBUG -ffp-contract=off`. Timings use the harness's one warmup and median of seven runs, without an allocation interposer or concurrent project builds/tests. TBB is explicitly capped with `tbb::global_control`; OpenMP uses `OMP_NUM_THREADS` with dynamic adjustment disabled. Compare each configuration with its own later result, not compiler-to-compiler timings.

| SEQ input | Cells | Read median | Write median | Reader allocation calls | Cumulative requested bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| M tetrahedral grid | 257,250 | 166.6 ms | 188.2 ms | 140,031 | 551,509,791 (525.96 MiB) |
| L tetrahedral grid | 998,250 | 576.3 ms | 523.6 ms | 526,913 | 2,203,755,809 (2101.67 MiB) |

Allocation counting is separate: ordinary global `operator new` requests around a warmed-up direct native read, with three identical count/byte results per configuration and size. These are cumulative requests, **not peak RSS**; pathname lengths can affect small allocations, so the same input path is retained before and after. The local `build/text-io-mfm/{before,after}/` archives preserve copied native modules with SHA-256 checks, source/helper snapshots, actual compile commands, CMake caches and raw JSON/logs; editable auto-rebuilding is disabled and each measurement explicitly loads its archived module. The after source is anchored at `2d39e4020d2cac0a8372e170eb9ce92296741614` plus the preserved MFM implementation diff; compiler versions and actual MFM compile commands match the baseline.

### MFM: bounded token views

The reader now uses `FileSource`, `TextStream` for the header and blank-separated token views for the body. Bounded prefix helpers retain its lenient C-library number semantics; discarded reference tokens and trailing tokens remain ignored. Mesh arrays own their storage after the source is released. The writer is unchanged. This changes an exported non-inline implementation only: no installed headers, signatures, layouts or default arguments change, C++ ABI 22 stays unchanged, and the single header is regenerated.

| SEQ input | Original read median | Token-view read median | Reader allocation calls after | Cumulative requested bytes after |
| --- | ---: | ---: | ---: | ---: |
| M tetrahedral grid | 166.6 ms | 39.1 ms (4.27×) | 57 | 279,846,415 (266.88 MiB) |
| L tetrahedral grid | 576.3 ms | 248.7 ms (2.32×) | 59 | 1,117,887,823 (1066.10 MiB) |

The unchanged writer showed noise in the initial sequential sweep (SEQ M/L 188.2/523.6 → 198.4/591.6 ms), so a separate [uninstrumented SEQ confirmation](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/text_io_mfm_seq_confirmation.csv) retains both measurement orders, before→after and after→before, with seven repetitions each. M writer medians are 192.1→195.8 and 193.3→194.1 ms; L medians are 536.0→533.9 and 540.9→534.9 ms. No material writer slowdown reproduces. Confirmation read medians are 166.6→38.5 and 171.1→38.6 ms for M, and 742.6→154.8 and 680.3→153.8 ms for L; the original sweep remains in the evidence rather than being replaced by more favorable timings. No parallel speedup or peak-RSS reduction is claimed.

Direct native tests on MESHIO/NATIVE/KRATOS and Python tests cover every supported linear type, native/reference geometry parity, mixed-type write rejection, blank/CRLF input, missing final newline, empty meshes, section truncation, existing lenient prefixes and ownership after removing/overwriting the input. The shared tokenizer and locale guards, plus Gmsh's native/reference ASCII byte comparisons, remain the gate. MFM is removed from the roadmap's remaining stream-reader list; the other readers and dtype-hoisting work remain open.

## Operations

`meshioplusplus_bench_ops` (built with `-DMESHIOPLUSPLUS_BUILD_BENCHMARKS=ON`, `src/cpp/benchmark/bench_ops.cpp`) times the operations on the same cube — a structured Kuhn tetrahedralisation, every tet positively oriented so its surface is consistently wound — or on its surface: `extract_surface`, `extract_skin`, `smooth` (the surface) and `smooth_volume` (a jittered cube), `refine`, `elevate` (`convert_cells` to quadratic), `merge` (welding a mesh onto itself), `clean` and `clean_weld` (two unwelded copies of the cube), `compute_sdf` (48³ grid), `decimate` (half the surface), `partition` (8 parts), `reorder` (RCM) and `reorder_hilbert`, `reorder_ragged` (RCM over a polyhedron block and a polygon block built from the cube's tetrahedra) and `read_ragged_ensight`/`read_ragged_tecplot` (registry reads of that ragged mesh, from a file written once outside the timed region), `optimize_volume` (the jittered cube), `agglomerate`, `split` (by component), `undo_green` (a green-closed refinement of every seventh cell), `hessian`, `compute_normals`, `compute_curvature`, `shrinkwrap` (an inflated copy of the surface onto the surface), `voxelize`, and since v16.19.0 `remesh` (a quarter of the surface's points as clusters), `remesh_volume` (1.5 lattice steps), `octree` (inside-filled, one level finer than the lattice) and, since v17.12.0, `octree_mesh_castellated`, `octree_mesh_tet` (`octree_mesh` with sizes from one to eight lattice steps) `octree_mesh_hex` (its hexahedral output on a grid of two lattice steps) and, unreleased, `octree_mesh_hex_graded` (its graded hexahedral dual, sizes from two to eight lattice steps), `sample_distance` and `distance_to_surface` (the jittered cube's points against the surface), `isosurface` (two levels) and `slice` of a smooth point field, `linearize` (`convert_cells` back from quadratic), `interpolate` (barycentric, onto the jittered cube), `repair`, `sobolev_deform` (a surface displacement field) and `gradient` (least squares, at the points), `gradient_gg` (Green-Gauss), `gradient_surface` (Green-Gauss on the surface), `simplexify_ragged` (`convert_cells` Simplexify of the ragged mesh), `quality`/`quality_ragged` (`attach_quality` on the cube and on the ragged mesh), `data_average`/`data_average_ragged` (`point_data_to_cell_data` on the cube and on the ragged mesh with a point field), `interpolate_cells` (a cell field of the ragged mesh onto itself), `partition_ragged` (an 8-part space-filling-curve cut of the ragged mesh), `feature_edges_ragged`, `diff` (the cube against its jittered twin) and the `*_narrow` rows (`gradient_narrow`, `diff_narrow`, `refine_narrow`, `elevate_narrow`, `linearize_narrow`) that run on the same meshes stored as float32 points and data and int32 connectivity, and `fit_cad_adaptive`/`fit_cad_network` (`fit_cad` on the native backend with `freeform_mode` adaptive and network, over the cube's skin with a monkey saddle lifted onto its top face, so the freeform stage and the patch network have a region to fit; the digest is the returned mesh). Tiers S, M and L are about 10k, 160k and 750k tetrahedra; `--tier XL` (about 10M) is opt-in. Output is one CSV row per tier and operation: `backend,threads,op,cells,median_s,runs,digest`.

The rows `render_frame_160x96` and `render_ss4_800x480` time the [software rasterizer](./tui.md) (v16.33.0) on the cube: a terminal-sized frame, and a 4x-supersampled image with smooth shading, every edge and a mapped field. They hash the frame's pixels and its cell-id buffer, so the determinism check below holds the raster to its contract; what they showed about the frame budget is recorded in [terminal rendering](./tui.md#design-decisions).

The parallel backend is a compile-time choice, so `tools/bench_ops.sh` configures one tree per backend (SEQ, OpenMP, TBB; one that fails to configure is skipped) and sweeps `OMP_NUM_THREADS`, which the benchmark also applies to TBB:

```sh
CMAKE_BUILD_PARALLEL_LEVEL=4 tools/bench_ops.sh benchmark/results_ops.csv "SEQ OPENMP TBB" "1 2 4 8" -- --tier S --tier M
```

### Tier XL

`--tier XL` (10,368,000 tetrahedra) builds a derived input only when a selected row reads it, so `--ops` runs fit in memory; before, the setup held every derived copy of the cube at once and was killed at 13.6 GB on a 15 GiB machine. Every row was run alone at XL, one thread on the `SEQ` backend, with its peak resident memory: [`benchmark/xl_ops_seq.csv`](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/xl_ops_seq.csv), and the write-side memory of one XL mesh per format in [`benchmark/xl_writes.csv`](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/xl_writes.csv). The table and what it decided for streaming writes and out-of-core operations are in the [long-run findings](./spikes.md#scale-at-10m-cells). The VTU writer's footprint and the ragged `reorder` and `simplexify` rows were then fixed with every digest unchanged; the CSV files carry the new measurements, and the before and after are under [what landed](./spikes.md#what-landed). Every row that fits the harness's time cap now completes at XL: `undo_green`, the last row killed by the out-of-memory killer, runs in 2.05 s with a 12.0 GB peak.

```sh
build/bench-ops-seq/meshioplusplus_bench_ops --tier XL --runs 1 --ops feature_edges
```

### fit_cad's freeform rows at scale

`fit_cad_adaptive` and `fit_cad_network` run the native backend over the cube's skin (12 n² triangles) with a monkey saddle lifted onto its top face, which becomes one adaptive B-spline face or a patch network. Single-threaded on the OpenMP backend, one run each:

| Tier | Skin triangles (saddle top) | `fit_cad_adaptive` | `fit_cad_network` |
| --- | --- | --- | --- |
| L | 30,000 (5,000) | 0.11 s | 0.96 s |
| XL | 172,800 (28,800) | 0.69 s | 4.1 s |

The digests agree at 1 and 4 threads and on the `NATIVE` mesh backend (tiers S to L). The rows never fail CI on time.

### fit_cad freeform KPIs

The quality of [`fit_cad`](fit_cad.md)'s freeform faces, measured over every fixture of its golden, freeform and kinematic sets (`tests/cpp/fit_cad_fixtures.hpp`) in each freeform mode and with both backends, as the [freeform plan](fit_cad_freeform_plan.md) records each of its steps against: the faceted area share, validity and closedness, faces by type and control points, the two-sided distance and the normal deviation of the [validation report](fit_cad.md#validation-report) (as multiples of the tolerance), the largest G1 angle, the STEP file read back by OpenCASCADE, and the time. `meshioplusplus_fit_cad_kpi` (built with the tests) measures, `tools/fit_cad_kpi.py` writes `benchmark/fit_cad_kpi.csv` and regenerates the tables below, and `--compare OLD.csv` prints a change's deltas and fails on a lost solid or a rise in the faceted share. It is out of CI: the full set takes minutes, the hook of notebook 39 (`--hook example/data/hook.mdpa`) hours. The first table is the faceted area share (✗ a solid that is not valid or not closed); the second each fixture's run with the least of it.

<!-- fit_cad_kpi:begin -->

| Fixture | native legacy | native adaptive | native network | native auto | occt legacy | occt adaptive | occt network | occt auto |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| box | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| capped_cylinder | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| turned_part | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| filleted_plate | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| saddle_box | 0.174 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| wavy_capped | 0.705 | 0 | 0 | 0 | 0 | 0 | 0.0047 | 0 |
| threaded_rod | 0.716 | 0.606 | 0.606 | 0.606 | 0.247 | 0.0775 | 0.0775 | 0.0775 |
| rounded_box | 0.372 | 0 | 0.0191 | 0 | 0 | 0 | 0 | 0 |
| noisy_turned_part | 7.08e-05 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| monkey_saddle | 0.195 | 0 | 0 | 0 | 0.195 | 0 | 0 | 0 |
| gaussian_bump | 0.182 | 0.0013 | 0 | 0 | 0.182 | 0.0725 | 0 | 0.0725 |
| s_band | 0.173 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| hood | 0.375 | 0 | 0.00527 | 0 | 0.375 | 0.112 | 0.141 | 0.126 |
| organic_torus | 1 | 0 | 0.00675 | 0 | 1 | 0.961 | 0.931 | 0.961 |
| cc_valence3 | 1 | 0 | 0 | 0 | 1 | 0.937 | 0 | 0 |
| cc_valence5 | 1 | 0 | 0 | 0 | 1 | 0.876 | 0 | 0 |
| cc_valence6 | 1 | 0 | 0 | 0 | 1 | 0.813 | 0 | 0 |
| g1_loaf | 0.577 | 0 | 0 | 0 | 0.577 | 0 | 0 | 0 |
| extruded_lobe | 0.615 | 0 | 0 | 0 | 0.615 | 0.615 | 0.615 | 0.615 |
| revolved_wave | 0.705 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| helical_sweep | 0.712 | 0.604 | 0.604 | 0.604 | 0.764 | 0.764 | 0.764 | 0.764 |
| sphere_handle | 1 | 0.152 | 0.0628 | 0.191 | 1 | 0.668 | 0.651 | 0.664 |
| double_torus | 0.985 | 0.125 | 0.0112 | 0.243 | 0.976 | 0.55 | 0.542 | 0.658 |

| Fixture | Run | Faces (B-spline) | Control points | Mesh→CAD max / P95 | CAD→mesh max / P95 | Normal max / P95 (°) | G1 max (°) | STEP read back | Time (s) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| box | native network | 6 (0) | 0 | 2.62e-14 / 1.31e-14 tol | 5.23e-14 / 2.62e-14 tol | 0 / 0 | 0 | valid (1) | 0.016 |
| capped_cylinder | native network | 3 (0) | 0 | 0.412 / 0.412 tol | 0.444 / 0.444 tol | 1.88 / 1.88 | 0 | valid (1.00645) | 0.026 |
| turned_part | native legacy | 6 (0) | 0 | 0.845 / 0.111 tol | 0.192 / 0.0897 tol | 5.7 / 2.19 | 0 | valid (0.979737) | 0.266 |
| filleted_plate | native adaptive | 8 (0) | 0 | 3.07 / 0.067 tol | 0.217 / 0.189 tol | 11.3 / 1.25 | 0 | valid (1) | 0.036 |
| saddle_box | native adaptive | 6 (1) | 36 | 0.0236 / 0.0213 tol | 0.0118 / 0.0109 tol | 0.9 / 0.864 | 0 | valid (0.999912) | 0.17 |
| wavy_capped | native auto | 4 (2) | 162 | 0.101 / 0.0652 tol | 0.0812 / 0.0615 tol | 3.33 / 2.94 | 0 | valid (1.00073) | 2.51 |
| threaded_rod | occt network | 54 (6) | 3714 | 9.87 / 0.101 tol | 0.642 / 0.0745 tol | 3.74 / 0.938 | 0 | valid (1.00328) | 36.2 |
| rounded_box | native adaptive | 26 (20) | 772 | 0.247 / 0.131 tol | 0.21 / 0.116 tol | 4.76 / 3.16 | 0 | valid (1.00037) | 0.442 |
| noisy_turned_part | native network | 7 (1) | 36 | 0.289 / 0.0365 tol | 0.0872 / 0.0291 tol | 19.8 / 3.71 | 0 | valid (1.0309) | 0.49 |
| monkey_saddle | native adaptive | 6 (1) | 36 | 0.2 / 0.0815 tol | 0.262 / 0.0926 tol | 3.07 / 2.18 | 0 | valid (1.00013) | 0.165 |
| gaussian_bump | native network | 21 (16) | 599 | 0.572 / 0.0809 tol | 0.754 / 0.263 tol | 8.91 / 1.73 | 1.14 | valid (0.999932) | 0.931 |
| s_band | native auto | 6 (1) | 36 | 0.247 / 0.101 tol | 0.194 / 0.0976 tol | 2.56 / 0.651 | 0 | valid (0.99979) | 0.18 |
| hood | native auto | 5 (1) | 195 | 0.519 / 0.137 tol | 0.46 / 0.0763 tol | 10.8 / 1.81 | 0 | valid (1.00082) | 0.927 |
| organic_torus | native auto | 4 (4) | 900 | 1.13 / 0.436 tol | 0.77 / 0.421 tol | 87 / 6.14 | 0 | valid (1.00671) | 2.55 |
| cc_valence3 | native auto | 2 (2) | 220 | 0.287 / 0.242 tol | 0.285 / 0.23 tol | 2.3 / 1.55 | 0 | valid (0.997522) | 0.682 |
| cc_valence5 | native adaptive | 2 (2) | 230 | 0.305 / 0.205 tol | 0.305 / 0.196 tol | 3.05 / 1.61 | 0 | valid (1.14815) | 0.82 |
| cc_valence6 | native adaptive | 2 (2) | 544 | 0.341 / 0.167 tol | 0.35 / 0.162 tol | 3.27 / 1.79 | 0 | valid (0.820597) | 2.11 |
| g1_loaf | native network | 28 (25) | 458 | 0.483 / 0.284 tol | 0.493 / 0.289 tol | 3.15 / 2.2 | 0.783 | valid (0.996529) | 0.37 |
| extruded_lobe | native network | 67 (65) | 1108 | 0.414 / 0.228 tol | 0.419 / 0.233 tol | 3.92 / 1.82 | 2.49 | valid (1.0006) | 2.2 |
| revolved_wave | native adaptive | 4 (2) | 162 | 0.338 / 0.217 tol | 0.271 / 0.205 tol | 3.33 / 2.94 | 0 | valid (1.00073) | 2.34 |
| helical_sweep | native adaptive | 2503 (18) | 648 | 0.713 / 0.707 tol | 0.835 / 3.41e-13 tol | 14.3 / 14.3 | 0 | valid (1.00008) | 11.3 |
| sphere_handle | native network | 843 (66) | 3493 | 1.25 / 0.198 tol | 21.3 / 0.0734 tol | 71.7 / 8.51 | 0 | valid (1.00106) | 24.6 |
| double_torus | native network | 187 (69) | 4558 | 1.99 / 0.262 tol | 2.89 / 0.25 tol | 85.8 / 16.1 | 0 | NOT valid | 35 |

<!-- fit_cad_kpi:end -->

The baseline above is every option at its default (OpenCASCADE 7.6.3, GCC 13.3, Release, the jobs run five at a time on four cores, so the times are high by up to that factor), measured with the validation report. Read with it:

- **The modes.** Every fixture the legacy mode leaves partly faceted is all faces in some freeform mode, except the threaded rod and the helical sweep (thread flanks the freeform faces cannot follow and OpenCASCADE's helical faces only partly take) and, with OpenCASCADE, the extruded lobe (0.615 in every mode: its wall, which the native adaptive face takes whole, fails OpenCASCADE's checks), the genus fixtures and the Gaussian bump and hood. These are the targets of the later steps.
- **The read-back.** Every file reads back as a valid closed solid but the native network's double torus (and, in the full set, OpenCASCADE's adaptive one), and the native network writes no NURBS form of the hood, which is then neither measured nor read back. The native cages of valence 5 and 6 read back valid with 1.15 and 0.82 of the skin's volume.
- **The distances.** Every face lies within its tolerance of the skin both ways but where the fit lets it: a native face's corners and analytic faces' polygons (the filleted plate's 3.1 tolerances), the adaptive face of the organic torus that folds within its tolerance (87 degrees at one facet), the sphere with a handle's network patch that runs past its patch (21 tolerances CAD to mesh), and OpenCASCADE's multi-turn helical flanks, whose trims in the NURBS form cover less than the faces (9.9 tolerances on the threaded rod).

The freeform plan's [steps 3 and 4](fit_cad_freeform_plan.md#step-3-the-fit-schedule) were measured against this baseline: `freeform_fit_schedule="continuation"` takes the hood's OpenCASCADE adaptive faces from 0.112 of the area as facets with 324 control points to none with 46, the cages of valence 3, 5 and 6 from 0.94, 0.88 and 0.81 to 0.72, 0.55 and 0.23, and cuts the control points of most freeform faces by a third to two thirds, but leaves 0.42 to 0.44 of the native organic and double tori as facets where the default leaves 0 to 0.13; `freeform_objective="sdm"` changes the faceted share by less than 0.03 on all but the sphere with a handle and the double torus, either way. Neither is a default.

Its [step 5](fit_cad_freeform_plan.md#step-5-kinematic-surfaces), `kinematic_surfaces=1` over the golden and kinematic sets (`benchmark/fit_cad_kpi_kinematic.csv`, `--compare` against the baseline): the lobed prism goes from 0.615 of its area facets to none in every OpenCASCADE mode and the native legacy one, two exact extrusions; the wavy wall (golden `wavy_capped`, kinematic `revolved_wave`) from 0.705 natively in legacy (and 0.0047 through OpenCASCADE's network) to none, two exact revolutions; the native threaded rod and helical sweep from 0.61 to 0.72 to 0.25, helical faces; the native rounded box from 0.372 (legacy) and 0.019 (network) to 0.055 and 0, its straight edge blends twelve extrusions. Nothing else moves: no run loses its validity, closedness or read-back, and every kinematic face lies within the tolerance both ways (at most 0.26 of it). OpenCASCADE's thread flanks keep their thread faces (0.764 of the helical sweep and 0.0775 to 0.247 of the threaded rod still facets, edges between the flanks and their cylinders that fail).

Its [step 7](fit_cad_freeform_plan.md#step-7-a-coupled-g1-network), `freeform_g1_solve="coupled"` over the golden and freeform sets in the network and auto modes (`benchmark/fit_cad_kpi_coupled.csv`, `--compare` against the baseline; three jobs at a time on four cores): the largest G1 angle of the network mode falls, with both backends, on the hood from 2.87 to 0.28 degrees, the monkey saddle from 1.18 to 0.37, the Gaussian bump from 1.14 to 0.84 and the wavy wall from 26.1 to 3.8; on the cube cages of valence 3 and 6 from 2.46 and 1.62 to 0.93 and 0.57 away from their extraordinary vertices (the new `max_g1_away_deg` column) and to 6.0 and 2.8 at them (`max_g1_ev_deg`, 18.9 and 16.4 under the sweeps); the cage of valence 5, the S band and the loaf keep their sweeps. OpenCASCADE's hood leaves less as facets (0.141 to 0.132 network, 0.126 to 0.108 auto), its wavy wall more (0.0047 to 0.047: three coupled patches within the tolerance by the network's test that the kernel's triangulated check puts 1.08 and 1.12 tolerances from the skin). No run loses its validity, closedness or read-back; where the coupled steps run they take one to four times the sweeps' time, and elsewhere the time is the baseline's.

### Flooded inside test in `octree_mesh`

The winding numbers of the lattice points away from a closed skin dominated the time of a uniformly fine `octree_mesh`; they are now flooded through the leaves the skin does not cut ([inside and outside](octree_mesh.md#inside-and-outside)). Measured on 2026-10-27 in the Python package (Release, STL backend, four threads of an Intel Xeon), the best of two runs with the flood switched off and on:

| Input | Points | Not evaluated | Total | Stage |
| --- | ---: | ---: | ---: | ---: |
| sphere (20 480 triangles), castellated, uniform `h = 0.025` | 283 409 | 1 326 246 | 30.3 → 18.1 s | output 24.3 → 10.9 s |
| sphere, tetrahedra, uniform `h = 0.04` | 142 019 | 601 242 | 33.2 → 28.0 s | stuffing 9.1 → 4.7 s |
| sphere, tetrahedra, graded 0.02 to 0.4 | 2 921 | 3 970 | 0.83 → 0.83 s | stuffing 0.13 → 0.10 s |
| Stanford bunny (112 402 triangles), castellated, uniform `h = 1.5` | 92 612 | 708 045 | 22.4 → 10.2 s | output 21.3 → 8.1 s |

The flood itself costs up to 1.3 s in the `octree` stage on these trees, most of it testing every skin triangle against the leaves it may reach (a skin lying on a leaf face escapes the cut flags' closed test, and the flood must not cross it). A graded mesh has few points away from the skin and gains nothing. The marking was rewritten in December 2026 ([below](#octree-prepare)): one thread, the flood goes from 2.02 to 0.59 s on the castellated sphere and from 0.47 to 0.14 s on the tetrahedral one, with equal digests. Seventy-two `octree_mesh` outputs hash identically with the flood on and off, with equal near-threshold recheck counts: the cube, the sphere and a cylinder, castellated, tetrahedral and hexahedral, graded and uniform; then a cylinder and two boxes whose faces lie on lattice planes, at four size pairs each, and a decimated bunny.

### Determinism check

Every operation's output is meant to be byte-identical across parallel backends and thread counts; the serial phases in several operations exist to guarantee that. `--hash` makes each row carry a 64-bit digest of its result — points, connectivity, point/cell/field data and regions in block and sorted-name order, plus the result's index maps and counters — taken from the untimed warmup run, and `tools/bench_ops.sh` then fails if one row's digest differs between any two backends or thread counts. With `BASELINE=<earlier.csv>` it also fails if a digest differs from that earlier sweep, which is how a change that must not alter output proves it:

```sh
CMAKE_BUILD_PARALLEL_LEVEL=4 tools/bench_ops.sh before.csv "SEQ OPENMP TBB" "1 4 8" -- --hash --tier S --tier M --runs 1
# ... change the code ...
BASELINE=before.csv CMAKE_BUILD_PARALLEL_LEVEL=4 tools/bench_ops.sh after.csv "SEQ OPENMP TBB" "1 4 8" -- --hash --tier S --tier M --runs 1
```

The `determinism` job in `ci.yml` runs the first form on the small tier at 1 and 4 threads on every pull request. The digest is also available to the C++ tests (`src/cpp/benchmark/mesh_digest.hpp`), where golden digests pin an operation's output across a rewrite.

`MESH_BACKENDS="MESHIO NATIVE KRATOS"` compares the [mesh backends](./cpp_backends.md) too, with `--canonical`: numbers are then hashed as `double` or `int64`, since NATIVE and KRATOS store nothing else. A change of an output's width shows only without it.

#### Across architectures

`tools/compare_digests.py A.csv B.csv` compares the digests of two builds, and with `--dumps DIR_A DIR_B` (the directories two runs of `meshioplusplus_bench_ops --hash --canonical --dump DIR` filled) says how far apart a differing row is, in units of the last place and relative to the array's largest value, or `structure` when a count or an index moved. `--allow FILE` fails on a differing row the file does not list.

Tier S, SEQ, GCC 13 with glibc 2.39 on x86-64 (a CPU with FMA) as the reference, December 2026. The aarch64 build ran under `qemu-aarch64`, the wasm32 one (Emscripten 4.0.9) in Node:

| Compared with x86-64 glibc | Rows in both | Bit-identical | Why the others differ |
| --- | --- | --- | --- |
| aarch64, glibc 2.39 | 257 | 251 | `quality`, `diagnose_volume`, `parameterize_slim`, `sequence_pod`, `sequence_dmd`, `vector_field_topology` (`benchmark/arch_rows.txt`): glibc's `hypot`, `cbrt` and `exp2` and libgcc's complex division are compiled once per architecture, fused on aarch64 and not on x86-64 |
| wasm32, musl | 257 | 207 | the maths library: 48 of the 50 are identical when the x86-64 build runs with musl's |

The arithmetic itself (`+`, `-`, `*`, `/`, `sqrt`) gives the same bits on the three, since the core is compiled with `-ffp-contract=off`. The rest is the maths library: most differing rows are within 4 units of the last place, such as `quality`, `coordinates`, `metric`, `interpolate` and `morph`. In an operation that branches on a rounded value (`adapt_volume`, `optimize_volume`, `reconstruct_pivot`, `mesh_cad_surface_quads`, `tetrahedralize_native`) one such unit can change the connectivity, so those outputs are reproducible per platform and not across platforms. An x86-64 CPU without FMA counts as another platform here: glibc picks its `sin`, `exp`, `pow` and the like by CPU when the program starts, and the two variants do not agree on every argument.

The comparison found one difference that was a defect: `wrap(local=True)` numbered new points in the order a call evaluated its arguments, which GCC and Clang choose differently per target. `mesh_boolean` had the same construct. Both now fix the order.

The `architecture-digests` and `architecture-parity` jobs of `weekly_quality.yml` repeat the x86-64 and aarch64 comparison on native runners, and `platform-digests` and `platform-differences` report the same for macOS and Windows, which have not been measured yet.

### Instruction-count gate

Roadmap 5.1.1. Timings never fail a build ([benchmark trends](./benchmark_trends.md): a hosted runner is noisy), but an instruction count is stable where a wall time is not, so the `instructions` job in `ci.yml` gates every pull request on one. `meshioplusplus_bench_ops --instructions` runs a row's untimed warmup, which builds its inputs, then one run between Cachegrind's start and stop client requests (`<valgrind/cachegrind.h>`, valgrind 3.22 or later); `tools/bench_instructions.py` runs each tier S row in its own process under `valgrind --tool=cachegrind --instr-at-start=no` on a SEQ build at one thread, so each count is that one run of the operation and nothing else, and compares the counts with the committed `benchmark/instructions_S.csv`:

```sh
python3 tools/bench_instructions.py --check benchmark/instructions_S.csv   # builds build/bench-instructions
python3 tools/bench_instructions.py --record benchmark/instructions_S.csv  # after a change that moves a count on purpose
```

A row more than 1% above its baseline fails, and so does a baseline row the run no longer has; a row more than 1% below, or a new row, is reported and passes, and the baseline should then be re-recorded so the gain is kept. The baseline was recorded twice from the same build: across its 130 rows the two runs differ by at most 6 parts per million (`read_obj`), and the whole sweep takes about four minutes on two jobs, `optimize_volume` (25.7 G instructions) and `boundary_layer` (19.4 G) the longest, so every row is gated. A count depends on the compiler, its flags and the C++ library, so the file names its toolchain (GCC 13.3 on Ubuntu 24.04, the `ubuntu-24.04` runner's): a run with another prints the comparison and fails nothing, and the baseline is re-recorded with the new toolchain in its own change. The job writes the rows outside the tolerance to the run's summary and uploads the run's counts.

The gate sees instructions, not time: a change that trades instructions for memory traffic or parallelism (a parallel path is not taken on one thread) is judged by the timed rows above, and a count that falls is not proof the operation got faster.

**Octree rows re-recorded.** `octree_mesh_tet` (6,450,216,461 → 5,485,381,386) and `tetrahedralize_octree` (4,632,251,773 → 4,057,175,908) fell with the optimizer computing each dihedral angle once ([profiling octree_mesh_tet](#profiling-octree_mesh_tet)).

**Faster rows re-recorded.** `boundary_layer` (19,409,351,277 → 1,125,739,898), `hull`, `silhouette`, `clip`, `delaunay_2d`, `mesh_cad_surface_lop_corners` and `mesh_cad_surface_reparam` fell with the stack expansions of the exact predicates and the box test of `boundary_layer`'s front check ([profiling boundary_layer](#profiling-boundary_layer)).

**Added rows.** The 46 rows of [rows for every operation](#rows-for-every-operation) were added to the baseline from the same toolchain, with every existing row left as recorded. That run found every existing row inside the tolerance except `read_op2`, 1.6% below its count, which this change does not touch.

**Re-recorded rows.** `octree_mesh_tet` (6,530,414,807 → 6,660,462,454, +2.0%) and `tetrahedralize_octree` (4,655,032,021 → 4,768,363,405, +2.4%) moved on purpose: the volume fix of `octree_mesh` ([octree_mesh](octree_mesh.md#the-tetrahedral-output)) is new work (collapse, cap, sliver and untangle passes, and a count of overlapping pairs) that every tetrahedral output now pays. The first version cost +6.5% and +7.8%; skipping the passes a mesh does not need, evaluating the optimiser's volume guard once per tetrahedron and sweep, and taking the longest edge from squared lengths brought it down without changing the output (the octree goldens pass unchanged). The rest is the passes' own scans and the sort behind the overlap count.

**Mesh generator rows.** `remesh_volume` (80,221,586 → 90,604,661 instructions, +13%, 194 → 198 allocation calls) moved on purpose: its report now measures the dihedral angles. Its mesh and digest are the ones it had. `remesh_volume_stuffing` (141,087,452 instructions, 1,055 allocation calls) is a new row for `method="stuffing"`, which cuts each edge against the surface's triangles. `resolve_self_intersections`, `diagnose`, `repair_ladder`, `hull`, `boundary_layer` and `wrap_local` fell by 1 to 4% with the shared exact predicates. The rows were measured with revision 24.04.2 of the same GCC 13.3.0, where the parent commit gives the committed count of every row but `repair` (1% below) within the tolerance, so the unchanged rows and the toolchain line stay as recorded. `optimize_volume` fell from 8,966,248,981 to 6,770,606,917 (-24%) with the same digest: its flips keep a table of the links between the tetrahedra around an edge or a face and drop the retriangulations that cannot win. The table raises its peak live memory by 332 KB (+8.8%).

**Hardening delta (`MESHIOPLUSPLUS_HARDENING=ON`, roadmap 3.17.4).** Measured on the CI toolchain (`c++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0`, `valgrind-3.22.0`, SEQ Release) across all 206 tier S rows against `benchmark/instructions_S.csv`: every row stays within the 1.0% gate (median `+0.00%`, range `-0.97%` to `+0.93%`). The largest increases are `partition_ragged` (80,027,162 → 80,769,065, `+0.93%`), `tetrahedralize_octree` (4,084,287,075 → 4,119,605,922, `+0.86%`) and `octree_mesh_tet` (4,753,088,973 → 4,790,418,251, `+0.79%`); code-layout shifts slightly reduce a few rows, led by `decimate_volume` (`-0.97%`) and `fit_cad_network` (`-0.96%`).

### Allocation and peak-memory gate {#allocation-gate}

Roadmap 5.28. `meshioplusplus_bench_ops_allocs` links a benchmark-only epoch-tagged `operator new`/`delete` counter (`src/cpp/benchmark/bench_allocs.{hpp,cpp}`, never linked into the library or into `meshioplusplus_bench_ops`, so `--instructions` carries zero overhead) and runs each tier S row on a SEQ build under `--allocs`, recording total heap allocation calls, total bytes allocated and peak live bytes per row. `tools/bench_allocs.py` records and checks `benchmark/allocs_S.csv`, failing a row whose peak live bytes rise by more than `max(16 KiB, 3%)` or whose allocation count rises by more than `max(32 calls, 2%)` (`--peak-slack`, `--peak-tolerance`, `--alloc-slack`, `--alloc-tolerance`; the counts are deterministic on SEQ, two full runs gave identical files, so the slacks only absorb library-initialisation jitter). CI runs it as a required step beside the instruction-count gate in the `instructions` job. A change that moves a row on purpose re-records `benchmark/allocs_S.csv` on CI's `ubuntu-24.04` toolchain and says why in the commit; `--advisory` reports without failing:

```sh
python3 tools/bench_allocs.py --check benchmark/allocs_S.csv
python3 tools/bench_allocs.py --record benchmark/allocs_S.csv
```

### Performance-tier pass (roadmap 5.23 to 5.28)

Measured on the CI toolchain (`c++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0`, `valgrind-3.22.0`, `-O3 -DNDEBUG -ffp-contract=off`, 2 vCPUs). All changes live in `.cpp` bodies and core-private `src/cpp/src/detail/` headers (`field_recovery.hpp`, `sparse_solve.{hpp,cpp}`, `face_mesh.cpp`, `data_ops.cpp`), so no installed header changed and C++ ABI 47 is unchanged.

- **`smooth_volume` tet fast path (5.23):** `SmoothMeasure::Tet` in `smooth.cpp` dispatches `CellType::Tetra` to `detail::tet_volume6` instead of the 12-sub-tet face-centroid fan; digests stay bit-identical.
- **Sparse linear solvers (5.24):** `detail/sparse_solve.{hpp,cpp}` adds `CsrPcgWorkspace`, multi-RHS `csr_pcg_block`, deterministic zero-fill `CsrIc0` (`csr_ic0_pcg`, `csr_ic0_pcg_block`) and a zero-dependency BFS-level-set Nested-Dissection direct `CsrLdlt` (`Factor`, `Solve`, 4-wide bit-identical `SolveBlock`). `eigenmodes` factors `(K + s M)` once with `CsrLdlt` (falling back to `CsrIc0` if fill exceeds budget) and eliminates `lap_mdot` chunk allocations; `param_lscm` solves directly with `CsrLdlt` (IC(0)-PCG fallback); `morph` uses `csr_ic0_pcg_block` and skips assembly on zero right-hand sides; `geodesic`, `smooth_field`, `cross_field`, `patch_network` and `hole_fill` reuse `CsrIc0`/`CsrPcgWorkspace`. `SparseSolve.LdltScalesTo100kSurfaceGrid` factors and solves a 320×320 (102,400-unknown) 2-D Laplacian in 0.56 s under 4 M nonzeros.
- **`check_conformity` and `face_mesh` (5.25):** `check_conformity.cpp` moves `cc_triangle_overlap` and small rings onto fixed stack arrays, adds a 2-D `(u, v)` AABB reject and shared-edge opposite-side triangle reject, skips `diameter()` on zero overlap, reuses `box_lo`/`box_hi` and thread-local scratch, and extracts boundary facets for tabulated 3-D cells in O(F) by minimum vertex bucket; `detail/face_mesh.cpp` fast-paths tabulated 3-D blocks without per-cell `cell_rings`/`orient_rings`, also speeding up `feature_edges`, `agglomerate` and `tet_to_poly`. All digests stay bit-identical.
- **`untangle` (5.26):** flat CSR `node_cells`/`node_corners` (active hex corners only, 4 of 8), hoisted `cell_faces`/`Int64View`/`DoubleView`, closed-form Escobar–Knupp analytic gradient using cofactors of `S`, inline full-precision Halley cube root for positive doubles, early-out line search with warm-started step length and deterministic greedy-coloured `parallel_for` sweeps.
- **`estimate_error` and `cell_measure` (5.27):** core-private `detail/field_recovery.hpp` (`gradient_array`, `cell_to_point_array`, `point_to_cell_array`) fuses Zienkiewicz–Zhu recovery to one mesh clone and one cell-measure pass; `detail::cell_measure` reuses `thread_local` scratch and skips redundant `orient_rings` on tabulated cells, also accelerating `data_integrate`, `data_average` and `metric`. All digests stay bit-identical.

| Row | Tier S instructions (before → after) | Ratio | Tier S wall SEQ (before → after) | Tier M wall SEQ (before → after) | Tier M wall OMP-2 | Tier S allocs (before → after) | Digest vs baseline |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `smooth_volume` | 942,181,221 → 176,103,884 | 0.1869 (5.35×) | 162.7 → 27.9 ms | 4.711 → 0.440 s | 0.228 s | 174 → 174 | identical |
| `pipeline_smooth_surface` | 964,954,879 → 198,876,535 | 0.2061 (4.85×) | 163.9 → 30.5 ms | 5.039 → 0.532 s | 0.329 s | 251 → 251 | identical |
| `eigenmodes` | 1,431,458,201 → 366,698,945 | 0.2562 (3.90×) | 419.0 → 58.9 ms | 3.538 → 0.362 s | 0.317 s | 15,303 → 745 | updated (direct LDLᵀ) |
| `check_conformity` | 973,419,962 → 140,665,934 | 0.1445 (6.92×) | 444.3 → 43.3 ms | 2.510 → 0.478 s | 0.450 s | 506,589 → 142 | identical |
| `untangle` | 703,808,369 → 217,744,230 | 0.3094 (3.23×) | 277.1 → 51.9 ms | 4.033 → 0.846 s | 0.547 s | 12,161 → 50 | updated (analytic + colour) |
| `estimate_error` | 260,680,414 → 83,815,965 | 0.3215 (3.11×) | 47.2 → 15.0 ms | 0.773 → 0.255 s | 0.163 s | 248,963 → 62 | identical |
| `morph` | 118,526,943 → 65,539,839 | 0.5530 (1.81×) | 34.7 → 17.6 ms | 0.624 → 0.253 s | 0.293 s | 180 → 159 | identical |
| `parameterize` | 143,726,250 → 118,599,945 | 0.8252 (1.21×) | 27.3 → 24.8 ms | 0.382 → 0.188 s | 0.198 s | 34,022 → 35,264 | updated (direct LDLᵀ) |
| `geodesic` | 29,627,149 → 27,610,797 | 0.9319 (1.07×) | 8.4 → 4.3 ms | 0.102 → 0.038 s | 0.038 s | 56 → 62 | updated (IC(0)-PCG) |
| `fit_cad_network` | ~267 M → 267,280,874 | 1.00× | 94.2 → 51.7 ms | 1.536 → 1.093 s | 1.067 s | 46,247 → 46,325 | updated (IC(0)-PCG) |
| `data_integrate` (bonus) | 100,045,914 → 27,003,738 | 0.2699 (3.70×) | — → 5.0 ms | — → 0.079 s | 0.040 s | — → 14 | identical |
| `feature_edges` (bonus) | 91,373,581 → 24,890,123 | 0.2724 (3.67×) | — | — | — | — → 69 | identical |
| `data_average` (bonus) | 3,758,590 → 1,840,761 | 0.4897 (2.04×) | 0.58 → 0.25 ms | 9.0 → 5.5 ms | 5.3 ms | 16 → 16 | identical |
| `agglomerate` (bonus) | 137,661,102 → 71,640,012 | 0.5204 (1.92×) | — → 12.6 ms | — → 0.236 s | 0.218 s | — | identical |
| `metric` (bonus) | 158,216,341 → 85,173,286 | 0.5383 (1.86×) | — | — | — | — → 39 | identical |
| `tet_to_poly` (bonus) | 254,695,402 → 188,404,686 | 0.7397 (1.35×) | — → 37.0 ms | — → 0.575 s | 0.625 s | — | identical |

Determinism check: every row above (36 tier S and M pairs) produced identical digests across SEQ-1, OpenMP-1, OpenMP-2 and OpenMP-4. The full 189-row `tools/bench_instructions.py --check` reported zero regressions above 1% and 24 faster rows, which are re-recorded in `benchmark/instructions_S.csv` beside the new `benchmark/allocs_S.csv`.

### CSR staging in `clean` and `merge`

Roadmap 5.18's first slice. `clean` staged a polyhedron block as a vector per face inside a vector per cell plus a key vector per cell, and a polygon block as a vector per row; `merge` did the same for its output blocks. Both now count in parallel, take a prefix sum, and fill one flat node buffer with offsets (`CleanStaged` in `clean.cpp`, `BuiltBlock::pflat`/`prow`/`pcell`/`pnode` in `merge.cpp`), and `clean_later_duplicates` takes the keys as one buffer with starts and lengths. The blocks reach the mesh through the CSR `AddPolygonBlock` and `AddPolyhedronBlock`.

Measured (SEQ, NATIVE mesh backend, callgrind over the whole process, so the harness setup and the warmup run are included and only the differences compare): `clean_ragged` 481 M to 364 M, `merge_ragged` 213 M to 111 M, with `clean` (97.7 M to 97.9 M) and `merge` (58.8 M to 58.1 M) unchanged. At tier M, `clean_ragged` takes 0.25 s where it took 0.51 s (one run). The digests of `clean`, `clean_weld`, `merge`, `clean_ragged` and `merge_ragged` at tiers S and M equal those of the code before. `benchmark/instructions_S.csv` is not re-recorded here: it is recorded on CI's toolchain, and the two ragged rows only fall below it.

### Text readers still on `operator>>`

Roadmap 5.21's audit. Almost every `>>` left under `src/cpp/src/formats/` extracts from `detail::TextStream` (`detail/text_cursor.hpp`), which is the cursor's own parser behind a stream interface: the same values and fail state as `std::istringstream` in the classic locale, with no stream and no locale. Those sites are already on the cursor and were left as they are. What was left to find was a real `std::istream`, or a string, stream and vector built per row.

| Site | Kind | Outcome |
| --- | --- | --- |
| `gmsh.cpp`, `gmsh_add_ghost_cells` (`$GhostElements` body) | per-entry loop, one entry per ghost element, on a copied string and a `std::istringstream` | left: moving it to `detail::TextStream`, or to the cursor's `IntPrefix`, made `read_gmsh22_ascii` 10% slower (36.4 M to 40.0 M instructions at tier S). Both call `std::from_chars` for integers, and a second caller of that template in `gmsh.cpp` stopped GCC inlining it into `read_elements`, where it had been the only caller (the profile shows the template out of line, 6.4 M, and `read_elements` falling from 13.0 M to 10.2 M); marking the ghost function non-inlinable changed nothing. A ghost list is rare and the section is read once, so it stays on `std::istringstream` |
| `gmsh.cpp`, MSH 2.2 ASCII elements, sequential fallback | a string, a `TextStream` and a vector per element | left: `gmsh22_parallel_elements` takes every input worth chunking, so the loop only runs below `chunked_parse_worthwhile` or on a line the parallel parse rejects, where the per-line work is its error path |
| `gmsh.cpp` lines 369, 1979, 2048, 3401; `off.cpp` counts line; `ply.cpp` header | header | left |
| `off.cpp`, `obj.cpp`, `ply.cpp`, `vtk_read.cpp`, `ip.cpp`, `xdmf.cpp`, `ensight.cpp`, `openfoam.cpp` value and index loops | `TextStream` | already on the cursor's parsers |
| `openfoam.cpp` `foam_field_class_from` | `std::istream` over the first 4 KiB | header |
| `ensight.cpp` scratch case file in the series writer | `std::ifstream` over a few lines the writer just wrote | header |

No reader changed. The instruction-count gate caught the one change tried (the ghost list), which is why the table records it as left: the gate, not the reading of the code, found that sharing a `from_chars` instantiation with the hot element loop costs more than the stream saves.

### Edge uses as sorted runs

Roadmap 5.20. The operations that count an undirected edge's uses (`boundary_layer`, `tetrahedralize`, `remesh`, `render`, `fit_cad` and the feature-fit helpers) already do so through `detail::EdgeUseTable`, a sorted flat table with no node per edge. The one site left on a `std::map` keyed by a vertex pair for this purpose was the boundary-edge count of `thicken` and `hollow` (`offset_surface.cpp`), now on the table. Output is unchanged (digests of the `thicken` row equal at tiers S and M) and the row is flat: 79.67 M to 79.51 M instructions at tier S (SEQ, callgrind over the whole process), so the map was not what that row spends its time in. The other pair-keyed maps (`segment`, `refine_patches`, `quad_layout`, `mesh_cad`) are not edge-use counts and belong to the container profile of roadmap 5.19.

### Profiling the CAD mesher's containers

Roadmap 5.19's profile: callgrind at tier S (SEQ, NATIVE mesh backend, one run, whole process), summing the functions of each kind.

| Row | Instructions | `std::_Rb_tree` | `std::function` calls | allocator (`malloc`, `free`) | largest functions |
| --- | --- | --- | --- | --- | --- |
| `mesh_cad_surface_quads` | 682.6 M | 2.5% | 0.8% | 15.3% | `iga_eval_point` 12.3%, `max_weight_matching` 10.2%, `atan2` 5.5%, `memset` 5.5%, `iga_basis_ders` 5.3% |
| `mesh_cad_surface_untangle` | 576.2 M | 0.2% | 1.9% | 7.1% | |
| `fit_cad_network` | 599.4 M | 0.5% | 1.7% | 4.4% | |

The maps are not what these rows spend their time in, so none of them changed and no output moved. The allocator's share is spread over vectors (the callers resolve to the PLT and are not attributed): the rows are dominated by the B-spline evaluation and the matching, which are arithmetic. 5.19 is closed into the [non-goals](./roadmap.md#non-goals-and-decisions-taken) with these numbers; a row where a map shows above 5% reopens it.

### `split_interface` on flat tables

Roadmap 5.18's remainder. The row `split_interface` (the upper half's facets on the planar interface of `with_halves`, split with cohesive cells and then plainly; tier S: 10,368 tetrahedra) was added to `bench_ops.cpp`. Before the change, callgrind (SEQ, one run, whole process) read 829 M instructions: `split_interface` 89% inclusive, `if_split_facets` 31%, the allocator about 40%. The per-cell vector copy the item had named was under 0.5% of it; the cost was a `std::map` from each facet's sorted corners to a vector of owners, each owner with its own node vector, a `std::map` of `std::set`s per point for the dual graph, and two more maps per point for the component and the duplicate of each cell.

Now `if_split_facets` fills one key buffer, one node buffer and one owner array, sorts the records by key (the order the map iterated in) and then by cell and facet, and keeps one owner per cell per key; `Find` is a binary search over the groups. The dual graph is a union-find over the cells around each point (a CSR built once, ascending, a cell once per point), the components are numbered by their smallest cell, and the keeper and the duplicates are chosen in the order they were. A point with no duplicate returns at once from `remap_node`.

Tier S: 829 M to 333 M instructions (−60%); wall time 0.042 s to 0.015 s at tier S and 1.1 s to 0.37 s at tier M (SEQ, one run). The digests (the cohesive and the plain split) are unchanged at both tiers (`ee930186094bf29b`, `380fc09595077539`), and `SplitInterface.SeparatesAFanThatTouchesOnlyAtAPoint` pins the case the benchmark does not reach (cells that meet only at a point are split even when no selected facet touches them) on the old and the new code alike. `benchmark/instructions_S.csv` has no row for it yet: it is recorded on CI's toolchain.

### Octree cut points on the skin

Roadmap 5.17.2. The `StuffCut` callback of `octree_mesh_stuffed_lattice` (`octree_mesh_tetra.cpp`) takes the first skin crossing from the inside end that brings the winding number to the threshold, and bisects on the winding number (40 `fast_winding` evaluations) when none does. Counted at tier S on `octree_mesh_tet` (one run, warmup included): 6,346 calls, 126 reaching the bisection (2%), 112 of them with no crossing at all; `tetrahedralize_octree` never reaches it in 11,260 calls. The 112 are lattice edges of one twelfth of the box's side lying inside a face of the box, between two vertices that were snapped onto the skin but kept winding numbers of about 1 and 0: the edge is coplanar with the skin's triangles, which `tri_bvh_segment_hits` skips (`det` under 1e-300), and the bisection chases the noise of the winding number on the plane. Every point of such an edge is on the skin, so the callback now takes its middle when it has no crossing and both ends are within the on-skin distance of the skin (two closest-point queries in place of up to 40 winding numbers).

`octree_mesh_tet` falls from 11.04 G to 9.52 G instructions at tier S (−13.8%, whole process) with the digest unchanged (`a68e84c5009cd938`); at tier M the digests of `octree_mesh_tet`, `octree_mesh_hex`, `octree_mesh_hex_graded` and `octree_mesh_castellated` are unchanged and the wall time is within the noise of one run (4.08 s against 3.93 s), so the gain is where the skin is a larger share of the cells. `tetrahedralize_octree` (8.19 G) and the octree goldens do not move.

What is left is 14 calls of 6,346 (7 distinct edges, the warmup repeating each): every one has a single crossing at `t` of zero, the start vertex itself on the skin, and a stored winding number there that is not an integer (1.5002 and 1.249, where a vertex on a crease takes a fraction of a turn). It is neither a pair of crossings cancelled by the merge of `tri_bvh_segment_hits` nor a rounding of the threshold, the two things the probe was written to tell apart: the winding number along such an edge varies continuously from a fraction to zero, which is what the bisection solves. They are about 2% of the row (the in-skin edges were 89% of the 16% share), so the bisection stays and roadmap 5.17.2 is closed.

### Containers: a study

Roadmap 5.22.1. `src/cpp/benchmark/bench_containers.cpp` (built with `-DMESHIOPLUSPLUS_BUILD_BENCHMARKS=ON` as `meshioplusplus_bench_containers`; `tools/bench_containers.sh BINARY [OUT.csv]` runs each workload and container in a process of its own) times the core's workloads on the standard container and on the candidates, with a checksum the containers of a workload must share: the script fails on a mismatch. GCC 13.3, `-O3`, Release, a 2.1 GHz Xeon, 4 cores, one thread, a warmup and the median of five runs. The resident-set column is the process's peak, which includes the workload's input (about 5 MB at n = 10,000, 21 to 23 MB at 160,000 and 62 to 76 MB at 750,000 before any container), so only the differences between rows of one workload mean something. Clang is installed here but MSVC and Emscripten are not, so those columns of 5.22.1 were not run, and `ankerl::unordered_dense` is not measured (no vendored copy, and no download was assumed): `flat_map` is the weld's open-addressing table made generic (linear probing, one array, a load factor of at most one half), `id_index_map` a vector indexed by `id - min` when the ids are dense and that table otherwise.

**`edge_count`** — uses counted per undirected edge of a triangulated grid of n points. Median milliseconds (peak resident MB) at n = 10,000 / 160,000 / 750,000.

| Container | 10,000 | 160,000 | 750,000 |
| --- | --- | --- | --- |
| `edge_use_table` | 1.45 (7) | 52.73 (67) | 612.84 (293) |
| `flat_map_packed` | 0.90 (7) | 42.39 (55) | 213.97 (166) |
| `std_map_pair` | 2.89 (6) | 94.18 (40) | 580.01 (176) |
| `std_unordered_map_packed` | 2.42 (5) | 48.37 (34) | 374.27 (129) |

**`flags`** — a flag per entry, a random half set, all tested. Median milliseconds (peak resident MB) at n = 10,000 / 160,000 / 750,000.

| Container | 10,000 | 160,000 | 750,000 |
| --- | --- | --- | --- |
| `vector_bool` | 0.02 (5) | 0.37 (23) | 1.61 (62) |
| `vector_uint8` | 0.01 (5) | 0.15 (23) | 0.79 (62) |

**`idmap_dense`** — a reader's id to index, ids 1..n in file order, build then 8n lookups. Median milliseconds (peak resident MB) at n = 10,000 / 160,000 / 750,000.

| Container | 10,000 | 160,000 | 750,000 |
| --- | --- | --- | --- |
| `flat_map` | 0.53 (5) | 13.36 (27) | 113.74 (103) |
| `id_index_map` | 0.19 (5) | 6.62 (28) | 49.34 (109) |
| `std_map` | 11.43 (5) | 711.40 (24) | 5880.23 (101) |
| `std_unordered_map` | 0.85 (5) | 23.53 (21) | 129.85 (94) |
| `std_unordered_map_reserved` | 0.80 (5) | 23.68 (21) | 102.39 (84) |

**`idmap_sparse`** — the same with ids `7i + 3` shuffled. Median milliseconds (peak resident MB) at n = 10,000 / 160,000 / 750,000.

| Container | 10,000 | 160,000 | 750,000 |
| --- | --- | --- | --- |
| `flat_map` | 0.55 (5) | 14.74 (27) | 109.63 (121) |
| `id_index_map` | 0.66 (5) | 14.63 (27) | 116.83 (121) |
| `std_map` | 13.24 (5) | 489.95 (25) | 6836.55 (101) |
| `std_unordered_map` | 0.97 (5) | 21.07 (21) | 179.61 (94) |
| `std_unordered_map_reserved` | 0.53 (5) | 14.99 (21) | 99.89 (84) |

**`ordered_iteration`** — n unique keys inserted in random order, then walked in key order. Median milliseconds (peak resident MB) at n = 10,000 / 160,000 / 750,000.

| Container | 10,000 | 160,000 | 750,000 |
| --- | --- | --- | --- |
| `sorted_vector` | 0.64 (5) | 11.50 (23) | 60.88 (62) |
| `std_map` | 2.31 (5) | 85.59 (24) | 741.21 (80) |

**`point_key`** — the weld's 3-integer grid cell, first-seen numbering. Median milliseconds (peak resident MB) at n = 10,000 / 160,000 / 750,000.

| Container | 10,000 | 160,000 | 750,000 |
| --- | --- | --- | --- |
| `flat_map` | 0.34 (5) | 8.97 (36) | 87.06 (108) |
| `std_unordered_map` | 0.66 (5) | 19.92 (23) | 181.75 (77) |

**`string_key`** — the twelve cell-type names, n lookups. Median milliseconds (peak resident MB) at n = 10,000 / 160,000 / 750,000.

| Container | 10,000 | 160,000 | 750,000 |
| --- | --- | --- | --- |
| `sorted_array` | 0.36 (5) | 5.56 (23) | 28.34 (76) |
| `std_map` | 0.48 (5) | 7.48 (23) | 33.91 (76) |
| `std_unordered_map` | 0.20 (5) | 3.73 (23) | 17.73 (76) |

What it says (the decision taken from it, and from the rows below, is in the [non-goals](./roadmap.md#non-goals-and-decisions-taken)):

- **Id maps.** `std::map` is 15 to 60 times slower than the hash tables at 750,000 ids (5.9 s against 0.1 s), so any reader that keeps one is the first thing to move. For dense ids the dense `id_index_map` is 2.6 times faster than `std::unordered_map` at 750,000 (49 ms against 130 ms) and the flat table 1.1 times; for sparse shuffled ids the flat table and `std::unordered_map` with `reserve` are the same (110 ms and 100 ms) against 180 ms without it, so the reservation is most of the gain there and costs a line.
- **Edge-pair counts.** The flat table with a packed key is the fastest at 750,000 (214 ms against 374 for `std::unordered_map` and 580 for `std::map`), and `EdgeUseTable`, a sort of every use, is the slowest (613 ms, 293 MB): it pays for keeping the uses of an edge in insertion order, which a count does not need.
- **Point keys** (the weld's table): the flat table is twice as fast as `std::unordered_map` (87 ms against 182).
- **Build once, then iterate in order:** a sorted vector is 12 times faster than `std::map` (61 ms against 741) and uses 18 MB less.
- **`std::vector<bool>`** is twice as slow as `std::vector<std::uint8_t>` to set and test, and takes the same space at these sizes (the 62 MB is the input).
- **Small string tables** (twelve entries): `std::unordered_map` is the fastest, ahead of the sorted array, so the cell-type tables are left alone.

The reader rows that decide whether any of this matters for the readers' id maps are in [reader rows with sparse, shuffled ids](#reader-rows-with-sparse-shuffled-ids): they take 1 to 2% of those rows.

### Reader rows with sparse, shuffled ids

Roadmap 5.22.2. The harness's writers number points and elements 1..n in file order, so the readers' maps from a file id to an index never left their easy case. `read_gmsh22_sparse`, `read_abaqus_sparse` and `read_nastran_sparse` (`bench_ops.cpp`) write the same file as `read_gmsh22_ascii`, `read_abaqus` and `read_nastran` and rewrite it before the timed read: every point and element id `i` becomes `7 i + 3` and the point lines and element lines are permuted (a seeded Fisher-Yates, so the file is the same on every standard library; Nastran's `GRID*` line and its continuation move together and its 8- and 16-character fields keep their width). The setup reads both files and fails the row unless they have the same point and cell counts. The digests differ from the dense rows' because the point order differs, and are stable between invocations.

Tier S, instructions of the row alone (Cachegrind with the row's run bracketed, as the gate does): `read_gmsh22_ascii` 40.0 M and `read_gmsh22_sparse` 41.1 M (+2.5%), `read_abaqus` 44.1 M and `read_abaqus_sparse` 45.1 M (+2.1%), `read_nastran` 145.6 M and `read_nastran_sparse` 144.6 M (−0.7%). Tier M, wall time, median of three runs, SEQ: 63 ms and 60 ms (Gmsh), 77 ms and 71 ms (Abaqus), 278 ms and 281 ms (Nastran). A hash table (`_Hashtable`) takes 0.9% of the Gmsh process, 2.4% of the Abaqus and 1.3% of the Nastran one (callgrind over the whole process, setup included), a `std::map` 0% to 1.2%, and the allocator 16% to 23%, behind the parse and the vectors rather than the maps.

So the id map is not what these readers spend their time on, dense or sparse: a container that is 2 to 3 times faster on the microbenchmark above can recover at most the 1 to 2% the map takes. The new rows are not in `benchmark/instructions_S.csv` (the gate reports them as new rows; they are recorded on CI's toolchain).

### Volume meshing and adaptation, December 2026 (roadmap 5.35, 5.39, 5.43 to 5.55) {#volume-pass}

A pass over the heaviest rows, each change checked against the digests of the commit before it: 228 rows at tier S on SEQ, and on OPENMP, THREADS and TBB at one and four threads, and 227 at tier M on SEQ and on OPENMP at four. All are unchanged but `decimate_volume`'s, which changed by decision ([below](#volume-decisions)). "Before" is the tree before the roadmap's audit of the same month (instructions, allocations and peak live bytes at tier S, SEQ):

| Row | Instructions | Allocations | Peak live bytes |
| --- | ---: | ---: | ---: |
| `adapt_volume` | 19.39 G -> 7.45 G (-62%) | 254,348 -> 32,179 | 11.78 M -> 10.04 M |
| `optimize_volume` | 9.20 G -> 5.79 G (-37%) | 2,704 -> 1,977 | 4.08 M -> 2.20 M |
| `octree_mesh_tet` | 4.73 G -> 3.72 G (-21%) | 227,260 -> 4,425 | 19.4 M -> 15.1 M |
| `tetrahedralize_octree` | 4.00 G -> 3.06 G (-24%) | 326,891 -> 7,399 | 34.5 M -> 20.9 M |
| `octree_mesh_hex` | 785 M -> 457 M (-42%) | 101,494 -> 17,740 | 6.82 M -> 4.36 M |
| `octree_mesh_hex_graded` | 749 M -> 482 M (-36%) | 193,206 -> 15,525 | 4.73 M -> 3.85 M |
| `octree_mesh_castellated` | 749 M -> 699 M (-7%) | 27,123 -> 2,178 | |
| `octree` | 287 M -> 256 M (-11%) | 54,688 -> 801 | |
| `boundary_layer` | 1,081 M -> 770 M (-29%) | 25,565 -> 4,973 | 5.26 M -> 5.16 M |
| `mesh_cad_surface_quads` | 287 M -> 263 M (-9%) | 100,939 -> 14,522 | 1.40 M -> 1.47 M |
| `mesh_cad_surface_untangle` | 245 M -> 239 M (-3%) | 21,642 -> 5,512 | 0.36 M -> 0.36 M |
| `mesh_cad_surface_trimmed` | 14.05 M -> 13.63 M (-3%) | 2,189 -> 759 | 0.12 M -> 0.12 M |
| `render_streamlines_320x192` | 727 M -> 513 M (-29%) | 9,520 -> 792 | 12.0 M -> 12.0 M |

At tier L (750,000 tetrahedra), one thread, against the parent commit, which already had the audit's gains: the peak live bytes of `optimize_volume` go from 284 to 205 MB (-28%), of `tetrahedralize_octree` from 568 to 335 MB (-41%) and of `adapt_volume` from 60.0 to 60.4 MB. The peak resident memory of the whole process, its input included, goes from 642 to 528 MB, from 929 to 730 MB and from 563 to 467 MB, and the time from 58.8 to 45.1 s, from 13.3 to 10.3 s and from 11.1 to 8.0 s.

#### Where the time of `adapt_volume` and `optimize_volume` goes on threads {#volume-threads}

What was serial at four threads (stage timers, tier L) was the ODT rollback of `optimize_volume` and the collapse queue and boundary smoothing of `adapt_volume`. All three now run in parallel with the serial result:

- The rollback and the boundary smoothing are wavefronts (`detail/visit_levels.hpp`): a vertex waits for the earlier vertices whose points it reads, so the levels in order give the serial sweep. The rollback also stopped recomputing qualities nobody asks for.
- The collapse queue still commits one edge after another, shortest first. The next 128 candidates are judged together, since nine in ten are refused, and a verdict is judged again when a collapse made since touched a vertex it read.

- The queues start from edges read off the vertices' stars in ascending order, in parallel, where a list of six edges per tetrahedron was sorted twice an iteration; the flip passes gather their records by block, and the multi-face pass looks for joined apexes in parallel.

Seconds, OPENMP on a 4-core container, "before" being the parent commit:

| Row | Tier | Before ×1 | Before ×4 | After ×1 | After ×4 | Scaling |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `optimize_volume` | M | 11.68 | 6.11 | 9.07 | 2.68 | 3.4 |
| `optimize_volume` | L | | | 47.8 | 15.6 | 3.1 |
| `adapt_volume` | M | 8.05 | 6.12 | 5.88 | 2.22 | 2.6 |
| `adapt_volume` | L | | 7.49 | 7.67 | 2.93 | 2.6 |

The container is shared, and a repeated round differs by up to 20%.

**Eight threads, simulated.** No 8-core machine was at hand. Instead a build of the harness ran every `parallel_for` on one thread, timed each chunk of OpenMP's dynamic schedule and gave it to the first free of P workers; the time on P threads is then the serial part plus the longest worker of every loop. What the model leaves out is the start of a loop (1.2 µs measured on four threads, 12,000 to 26,000 loops a row, so under 0.1 s) and the memory bandwidth the threads share. On four threads it can be checked against the clock:

| Row | Tier | Serial part | Model ×4 | Measured ×4 | Model ×8 | Scaling ×8 (model) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `optimize_volume` | M | 0.65 | 2.87 | 2.68 | 1.79 | 5.1 |
| `optimize_volume` | L | 4.2 | 15.6 | 15.6 | 9.8 | 4.8 |
| `adapt_volume` | M | 0.80 | 2.22 | 2.22 | 1.60 | 3.8 |
| `adapt_volume` | L | 0.82 | 2.98 | 2.93 | 1.85 | 4.2 |

The model puts both rows above 3.5 times one thread on eight; it is not a measurement, which the [roadmap](./roadmap.md#perf-parallel-tet-sweeps) keeps. The digests of both rows at tiers M and L, and of every row at tier S, are the same with 1, 4 and 8 threads on OPENMP, THREADS and TBB (eight threads on the four cores). Still serial: the commits, the split queue, the levels of the wavefronts and the vertex to tetrahedron tables.

The envelope test of `adapt_volume` (roadmap 5.51) went from 12.6 G instructions, 33% of the row, to 2.0 G, 14% of a much smaller one: it stops at the first triangle inside the bound and asks each repeated sample once.

#### Octree meshing {#octree-prepare}

- **Prepare and flood** (roadmap 5.47). A leaf whose key and level did not change keeps its candidate triangles, a blocked leaf is marked once per triangle by descent instead of once per fine row, and balancing and dilation compact in parallel. The flood times are [above](#flooded-inside-test-in-octree_mesh).
- **Repair passes** (roadmap 5.49). Two rows were added because the cube exercises none of them: a plate with a pyramid on each cell of its top, so hundreds of creases, and boxes turned off the lattice axes, whose edges leave gaps in the feature chains. The passes themselves cost 1.6 to 3.4 times fewer instructions (volume fix 657 M to 242 M, feature snap 594 M to 343 M and 426 M to 267 M, chain gaps 163 M to 48 M), but they were never more than a tenth of a row, so the rows are 1.35 times (`octree_mesh_tet_creased`, 0.730 to 0.541 s) and 1.41 times (`octree_mesh_tet_gaps`, 0.816 to 0.577 s) faster, most of it from the optimizer. The roadmap's target of twice as fast is not reached and is not reachable from these passes.
- **Hexahedra** (roadmap 5.50). The manifold repair looks again only at the nodes whose star changed, and the dual construction uses flat tables.

#### Streamlines in a frame {#streamline-stages}

`render_streamlines_320x192` in stages (roadmap 5.45.1), 10,368 tetrahedra, one thread, median of nine, before and after: preparing the scene without streamlines 3.0 and 2.2 ms, with 100, 200 and 400 seeds 31, 62 and 159 ms before and 15, 45 and 109 ms after; drawing it 6.2 and 5.6 ms at supersampling 2, 14.1 and 11.8 ms at 4. Tracing is the row, and `SlField::Locate` was most of the tracing: its test of a tetrahedron now stops at the first barycentric coordinate that is out, which most of a bucket's tetrahedra fail, the field sampled at the end of a step is kept for the start of the next, and a worker reuses its line buffers. At tier M (162,000 tetrahedra) the row goes from 0.166 to 0.140 s and `streamlines` from 60 to 43 ms, the medians of three alternating rounds; there most of the time is the skin and the point locator, not the tracing.

#### What the gates recorded {#volume-gates}

`benchmark/instructions_S.csv` and `benchmark/allocs_S.csv` were recorded again after this pass, with revision 24.04.2 of the same GCC 13.3.0, where the parent commit gives the counts it had committed. `octree_mesh_tet_creased`, `octree_mesh_tet_gaps` and `read_ensight_ascii` are new rows. Most rows fell; the ones that rose, on purpose:

- **Instructions:** `find_intersections` (6.51 M to 6.68 M, +2.6%) tests for a plane normal to an axis before the exact predicate, which is what makes `tetrahedralize_native` 20% cheaper; `read_ragged_ensight` (12.02 M to 12.29 M, +2.3%) checks its ids in one pass and shifts them in another, both parallel.
- **Peak live bytes:** the `mesh_cad_surface` rows allocate from an arena, whose chunks are rounded up (`lop_corners` 421 to 479 KB, `quads_greedy` 1.17 to 1.25 MB, `quads` 1.40 to 1.47 MB, with 3 to 6 times fewer calls); `read_obj` keeps a record per chunk of lines (464 to 508 KB).

The harness gave `read_tecplot` and `read_ragged_tecplot` one scratch directory, and the gate runs rows side by side, so either could lose its file; each row now has its own.

#### Decisions that change output {#volume-decisions}

Roadmap 5.55 listed five ideas that would change results. Each was measured first; one was taken.

- **Taken: the exact sign in `decimate_volume`'s inversion guard.** The guard compared rounded volumes, 22% of the row. The sign of `orient3d`, exact and cheaper, costs 15% fewer instructions, and it refuses the exactly flat tetrahedra the rounded volume let through: on a cube at ratio 0.5 and 0.25 and the same cube jittered, 2, 0, 4 and 6 flat tetrahedra before and none after, with mean least dihedral angles of 36.7 to 36.3, 32.2 to 31.4, 28.61 to 28.64 and 27.7 to 28.0 degrees and at most six tetrahedra fewer.
- **Not taken: an earlier stop for `optimize_volume`.** No sweep is idle. At tier S the flips per sweep are 1265, 581, 303, 215, 147, 134, 108, 93, 69 and 80, the worst-cell moves stay near 1,290 in every sweep and the least angle still rises in the fifth (13.1, 14.9, 17.0 degrees); no displacement falls under 0.0067 of the edge length.
- **Not taken: a stall rule for `adapt_volume`.** The 1% rule stops tier S after ten iterations (25.7% changed in the first, 2.7% in the last) while the least angle rises from 24.9 to 30.2 degrees.
- **Not taken: remembering rejected collapses, and a schedule of dirty regions on top of it** (also roadmap 5.51.5). Of 52,330 rejections at tier S, 46,262 repeat an edge seen before, but smoothing moves the stars between iterations and only 2,575 (4.5% of the attempts) meet the same coordinates again; 4.8% at tier M.
- **Not taken: a Hilbert order first.** `optimize_volume` at tier M takes 9.22 s as it is and 9.84 s reordered, `adapt_volume` 6.39 and 6.64 s, with angles that differ either way. **Nor a stored `log h` per vertex:** the logarithms are 0.13% of `adapt_volume`.

### Extra memory at XL (roadmap 5.30 and 5.32) {#xl-memory}

The XL cube (10,368,000 tetrahedra), SEQ, one run each on a 4-core, 15 GB container, seconds and peak resident memory of the process, input included, with equal digests:

| Row | Before | After |
| --- | ---: | ---: |
| `extract_surface` | 2.44 s, 7.35 GB | 2.23 s, 5.85 GB |
| `feature_edges` | 3.72 s, 8.23 GB | 1.45 s, 5.85 GB |
| `agglomerate` | 8.04 s, 8.57 GB | 4.60 s, 6.07 GB |
| `region_adjacency` | 10.84 s, 10.36 GB | 4.15 s, 7.35 GB |
| `interpolate_cells` | 18.6 s, 9.22 GB | 19.1 s, 7.72 GB |

`feature_edges`, `agglomerate` and `region_adjacency` took 56.9, 51.7 and 39.3 s and up to 11.3 GB in the [XL study](./spikes.md), and `interpolate_cells` 268 s. The facets of tetrahedra are grouped by hashing 32-bit corners (`detail/tet_facets.hpp`, `detail/slot_runs.hpp`) instead of sorting records of the whole mesh. `interpolate` needs 13.3 GB beside the system and was killed on this machine before and after, so its XL row is not recorded; at tier L it takes 0.70 s and 1.21 GB before and 0.74 s and 1.21 GB after.

### OBJ, Tecplot and EnSight text in chunks (roadmap 5.38) {#ascii-readers-three}

The remaining large ASCII readers, tier L, OPENMP, seconds at four threads before and after: `read_obj` 0.0078 to 0.0026 (3.0×), `read_tecplot` 0.117 to 0.054 (2.2×), `read_ensight_ascii` 0.0485 to 0.0221 (2.2×). `read_ragged_tecplot`, whose cells are lines of varying length, goes from 0.755 to 0.565 (1.3×), and the shared parser also takes `read_medit` from 0.026 to 0.018, `read_vtk_ascii` from 0.037 to 0.029 and `read_vtu_ascii` from 0.085 to 0.071. OBJ's `v` lines are parsed by chunks of lines rather than of numbers, so its peak live bytes rise by 44 KB (9.5%) at tier S.

### One mesh written in slices

`BlockWriter` ([streaming writer](./streaming_writer.md), roadmap 5.16) writing a lattice of 100,663,296 tetrahedra (17 million points) generated a million rows at a time and never held whole (`meshioplusplus_bench_block_writer`, 4-core container, peak resident memory of the whole process):

| Format | Time | Peak memory | File |
| --- | ---: | ---: | ---: |
| `vtu`, raw appended | 3.00 s | 71 MB | 5.90 GB |
| `vtkhdf` | 2.70 s | 84 MB | 5.22 GB |
| `xdmf` with HDF5 | 2.03 s | 75 MB | 4.36 GB |
| `exodus` | 2.54 s | 86 MB | 4.36 GB |
| `vtu`, zlib | 36.8 s | 83 MB | |
| `vtkhdf`, DEFLATE 4 | 19.7 s | 76 MB | |

At 750,000 tetrahedra the same program with the whole-mesh writers peaks at 104 MB (`vtu`) and 144 MB (`vtkhdf`), against 54 and 51 MB in slices. The files are byte for byte those of the whole-mesh writers at 162,000 and 750,000 tetrahedra (`vtu`, `vtkhdf` and `xdmf`; [what is the same](./streaming_writer.md)).

### Four writers on the HDF5 library lock {#library-lock-profile}

Roadmap 5.8.2 asked whether writers should give the [library lock](#compression-outside-the-library-lock) up while they prepare their arrays. Four threads each writing one uncompressed file of the same mesh to memory, against one thread writing one (median of nine):

| Mesh | `vtkhdf` one / four | `xdmf` one / four |
| --- | ---: | ---: |
| 8,000 hexahedra, 60 point arrays | 8.5 / 38.2 ms | 3.7 / 15.3 ms |
| 8,000 hexahedra, 300 point arrays | 36.8 / 154 ms | 18.0 / 69.4 ms |
| 125,000 hexahedra, 20 point arrays | 75.6 / 197 ms | 12.5 / 53.0 ms |
| 512,000 hexahedra, 3 point arrays | 127 / 331 ms | 24.1 / 93.6 ms |

The small meshes are fully serial, and it is the library that is: in the first row the calls into HDF5 are over 90% of the instructions of both writers (closing the chunked datasets 59% of `write_vtkhdf`, creating them 43% of `write_xdmf`), `vtkhdf_collect` is 3.6% and XDMF's light data under 8%. Preparing outside the lock could save that much and no more, so the item closed as a [non-goal](./roadmap_details/non_goals.md).

## Where the compile time goes {#compile-time}

A Clang build with `-ftime-trace` records what each translation unit spent its time on, and `tools/time_trace_report.py` sums the traces of a tree: the slowest units, and the headers and template families that cost the most over all of them.

```bash
CC=clang CXX=clang++ CXXFLAGS=-ftime-trace cmake -S . -B /tmp/trace -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build /tmp/trace
python3 tools/time_trace_report.py /tmp/trace
```

December 2026, Clang 18, `-O3`, the core and the Python bindings with HDF5, netCDF and zlib: 511 units, 6,758 s of compiler time. The seconds are inflated because the machine was shared with another build, so compare rows, not the totals with another machine's. A header's time includes the headers it pulls in and a template's the ones it instantiates: rows overlap and do not add up.

| Unit | Seconds | | Header | Seconds | Units | | Template family | Seconds | Uses |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `formats/exodus.cpp` | 118 | | `backends/meshio_mesh.hpp` | 419 | 408 | | `std::vformat_to` | 84 | 384 |
| `detail/step_brep.cpp` | 68 | | `ndarray.hpp` | 218 | 461 | | `std::vector` | 57 | 11,164 |
| `_core_formats_a.cpp` | 59 | | `<algorithm>` | 173 | 482 | | `pybind11::cpp_function` | 57 | 710 |
| `_core_formats_b.cpp` | 59 | | `<cmath>` | 151 | 489 | | `std::unordered_map::operator[]` | 54 | 1,506 |
| `detail/quad_layout.cpp` | 55 | | `<memory>` | 142 | 417 | | `std::vector::_M_realloc_insert` | 50 | 6,475 |
| `formats/cgns.cpp` | 54 | | `detail/geometry.hpp` | 99 | 272 | | `std::formatter::format` | 45 | 4,307 |

There is no hot spot to remove. The mesh header is 6% of the time over the 408 units that need it, about one second each, and most of that is the standard library; `log.hpp`'s formatting is about 1%. What the trace build did find was elsewhere:

- CMake scanned every source for C++ modules, which none has: 490 of 1,032 build steps. `CMAKE_CXX_SCAN_FOR_MODULES` is now off.
- Twelve files did not compile with Clang and OpenMP together, because a lambda captured a structured binding.

Splitting the Python bindings (`_core.cpp`, 14,018 lines) into thirteen units of at most 1,700 lines changed this, with GCC 13 at `-O3 -flto` on an idle four-core machine:

| | before | after |
| --- | --- | --- |
| recompiling after a change to one binding | 49 s | 7 to 13 s |
| peak memory of the compiler | 3.3 GB | 1.0 GB |
| all binding units, four at a time | 49 s | 35 s |
| all binding units, one at a time | 49 s | 125 s |

The last row is the price: each unit reads pybind11 and the core's headers again, so a machine with one core builds the bindings more slowly than before.

## Landing a performance change

A performance change starts from a measured or code-verified slowdown in a path a user hits, with the shape of the fix named, and shows its before and after on the harness: `benchmark/bench.py` for I/O, `tools/bench_ops.sh` for operations, `benchmark/viewer_surface.mjs` for the browser viewer's render path. The [Clang-Tidy performance audit](#clang-tidy-performance-audit) finds candidates; its findings are advisory and must pass the same gates. The roadmap's performance section closed in October 2026; what was measured and not taken is recorded with its [non-goals](./roadmap.md#non-goals-and-decisions-taken).

Two findings frame every change. First, **the serial phases in the operations are deliberate**: each is documented in the code as a determinism pin, not an oversight — output is byte-identical across parallel backends and thread counts, which repeated-run tests and the C++-versus-numpy byte comparisons enforce — so every fix must keep that guarantee and prove it with a SEQ-versus-OpenMP diff, not assert it. Second, **every parallel item is conditional on the backend**: a SEQ build (and the `stl` fallback without TBB) runs `parallel_for` sequentially, so each change must also show that SEQ does not get slower — a parallel sort is O(n log n) where the hash map it replaces is O(n). SEQ is not a corner case: the native CLI release binaries are built SEQ, and WASM ships a SEQ build beside the threaded one, so an algorithmic win reaches every user while a parallel one reaches source, conda, Linux-wheel (THREADS, since v19.1) and threaded-WASM builds.

Every change:

1. Record the before on SEQ, OpenMP and TBB at 1, 4 and 8 threads: `tools/bench_ops.sh before.csv "SEQ OPENMP TBB" "1 4 8" -- --hash --ops <op> --tier M --tier L`, or `benchmark/bench.py --sizes M,L --formats <format>`.
2. Show the output is byte-identical across backends and thread counts, and to the digests before the change: `meshioplusplus_bench_ops --hash`, with `BASELINE=before.csv` for the second sweep ([determinism check](#determinism-check)). The rows each item needs exist since v16.15.0; an item whose operation has none adds one first.
3. Show SEQ is not slower.
4. Classify the change by the [ABI policy](./abi.md): the body of an exported, non-inline function is free; an inline or template body in an installed header is Tier B; a new function in an installed header is additive and goes in the [ABI review](./abi_reviews.md); a changed signature, or the layout of an installed type, is Tier A. Regenerate the single header.
5. Correct every code comment that describes the old algorithm (the items name the stale ones), and update the numbers on this page.

## Clang-Tidy performance audit

`tools/performance-tidy.sh` runs the installed Clang-Tidy's built-in [`performance-*` checks](https://clang.llvm.org/extra/clang-tidy/checks/list.html) as an advisory audit, independently of `.clang-tidy`'s include-hygiene gate. It never applies fixes. Findings are candidates, not measured speedups: a cheap `CellView` value is intentional, clones must retain their ownership semantics, and changing a public enum's width, signature or installed inline body needs the [ABI policy](./abi.md), even when the tool offers a replacement.

```sh
# Configure a separate Clang/SEQ tree, then audit its core, C API and native CLI.
tools/performance-tidy.sh --jobs 4
tools/performance-tidy.sh --mesh-backend NATIVE --jobs 4
tools/performance-tidy.sh --mesh-backend KRATOS --jobs 4

# Reuse a configured tree (including Python or optional libraries when enabled).
tools/performance-tidy.sh --build-dir build/performance-tidy-meshio --out build/performance-tidy-meshio/before.json

# A selected-TU scan is explicitly marked as selected, not whole-tree coverage.
tools/performance-tidy.sh --build-dir build/performance-tidy-meshio --file src/cpp/src/formats/ansys.cpp
```

The default build tree is `build/performance-tidy-<mesh-backend>`; CMake module scanning is disabled so GCC-only dependency-scanner flags cannot contaminate Clang-Tidy's command line. Set `CLANG_TIDY`, `CC`, `CXX` or `PYTHON` to choose executables. To cover Python, OpenMP/TBB, WASM or optional dependencies, configure their real compilation databases separately with `-DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DCMAKE_CXX_SCAN_FOR_MODULES=OFF`, and pass `--build-dir`; the default configuration does not enable Python, WASM or opt-in libraries. Check the report's actual `compile_defines`, not just `WITH_*=ON` requests, to see which conditional paths were included.

The JSON report records the tool version, enabled checks, explicit Clang-Tidy profile, database hash, CMake settings, actual compile definitions for the scanned commands, scanned translation units and deduplicated source-location/check findings, with the TUs that reported each one. Installed-header findings are labelled for ABI review rather than automatically rejected or accepted. Each TU also has a raw log beside the report. A non-zero tool exit or parsing error makes the scan fail and marks its report incomplete; a new scan invalidates an earlier successful report before configuration or tool startup. A database containing no first-party sources, a stale command or a requested source without a compile command is an error, never an invitation to guess flags. Third-party and generated single-header sources are excluded.

For clangd's editing feedback, opt in locally through a matching fragment in your user `clangd/config.yaml` (for example, `~/.config/clangd/config.yaml` on Linux), substituting your checkout and build paths. This does not change the repository's include-only `.clang-tidy`; clangd's default fast-check filter may skip expensive checks, so use the standalone runner for the exhaustive inventory.

```yaml
If:
  PathMatch: '/path/to/meshioplusplus/(src/cpp|bindings)/.*'
CompileFlags:
  CompilationDatabase: /path/to/meshioplusplus/build/performance-tidy-meshio
Diagnostics:
  ClangTidy:
    Add: 'performance-*'
```

The initial audit (2026-10-03, Clang-Tidy 23.1.1, 22 checks, SEQ, HDF5/netCDF/zlib enabled) completed without parsing failures:

| Mesh backend | First-party TUs | Unique findings | Additional boundary coverage |
| --- | ---: | ---: | --- |
| MESHIO | 189 | 522 | C API, native CLI, Python/pybind11 |
| NATIVE | 188 | 285 | C API, native CLI |
| KRATOS | 188 | 286 | C API, native CLI |

The MESHIO inventory groups as follows; a location can have more than one check, so these are diagnostic counts rather than distinct edits:

| Candidate class | Diagnostics | Triage |
| --- | ---: | --- |
| Value parameters, copied initializations and moves | 287 | Review ownership first; many are pybind11 refcount suggestions, small metadata copies or necessary owned clones. |
| Vector capacity planning | 59 | Closed: the Fluent writer's two mesh-sized lists first, then the operations ([agglomerate and interfaces](#reserved-output-in-agglomerate-and-interfaces)) and the [formats](#reserved-output-in-the-formats); header counts reserve only through a bound the input enforces. |
| String concatenation, find/character overloads and view conversion | 91 | Many are error paths or header parsing; no reader throughput win established yet. |
| Enum width | 85 | Installed enum widths are ABI-sensitive; private enums still need evidence before narrowing. |

These counts are a baseline for triage, not a zero-warning target. Public enum-width and nested-vector ingestion-signature suggestions require a separate ABI decision; pybind11 value-parameter suggestions require lifetime/refcount review. Many remaining reservations concern small metadata vectors or untrusted reader counts, and many string-concatenation suggestions are error paths. Prioritize measured hot paths and do not reserve directly from an unchecked file count. Optional CGNS MLL, ADIOS2, TecIO, KaHIP, bzip2, zstd/lz4 and viewer paths, other parallel configurations and WASM remain separate coverage work. For each accepted implementation-only batch, preserve the before report, record timing/allocation evidence, run native and Python parity tests, and apply the [determinism check](#determinism-check) to operation changes. The include-hygiene CI policy remains unchanged.

### First batch: Fluent cell-zone list capacity

`write_ansys` now reserves the mesh-derived size of its cell-type list and, for a mixed-type cell zone, the outer row list. This removes repeated capacity growth without changing ingestion, traversal order or serial/parallel work. The two `performance-inefficient-vector-operation` findings disappear on every mesh backend; complete post-change SEQ scans report 520/283/284 findings for MESHIO/NATIVE/KRATOS, with no new diagnostics. This is an exported non-inline function-body change, with no installed declaration, inline body, signature or layout changes: C++ ABI 22 is unchanged, and the single header is regenerated.

On an AMD Ryzen 7 255 (16 logical CPUs), Clang 23.1.1 Release/SEQ, `benchmark/bench.py --sizes M,L --formats ansys --repeats 7` gives the following binary-writer medians. These differences are small enough that the change is treated as an allocation reduction, not an established throughput speedup; no material SEQ slowdown was observed.

| Input | Cells | Before | After |
| --- | ---: | ---: | ---: |
| M tetrahedral grid | 257,250 | 288.8 ms | 288.6 ms |
| L tetrahedral grid | 998,250 | 1123.0 ms | 1104.1 ms |

Counting ordinary global `operator new` requests around a warmed-up direct native write, with the same output pathname before and after, gives the following reductions on SEQ/libstdc++; ASCII and binary have identical reductions. These are cumulative allocation requests saved per write, **not peak RSS measurements**. The mixed inputs split alternate squares of 420×420 and 816×816 grids into triangles, keep the other squares as quads, and join both types into zone 7.

| Input | Cells | Allocation calls eliminated | Requested bytes eliminated |
| --- | ---: | ---: | ---: |
| M uniform zone | 257,250 | 18 | 1,068,148 (1.02 MiB) |
| L uniform zone | 998,250 | 20 | 4,395,604 (4.19 MiB) |
| M mixed zone | 264,600 | 38 | 21,951,300 (20.93 MiB) |
| L mixed zone | 998,784 | 40 | 30,754,276 (29.33 MiB) |

The [raw auxiliary sweep](https://github.com/loumalouomega/meshioplusplus/blob/master/benchmark/performance_tidy_fluent.csv) preserves 112 before/after rows: both M/L inputs, both zone shapes, ASCII/binary, SEQ at 1 thread, and OpenMP/TBB at 1/4/8 threads. Every SHA-256 agrees across backends, thread counts, repeats and the pre-change baseline (`5726a4a2`). SEQ/TBB use Clang 23.1.1, OpenMP uses GCC 16.2.1; TBB is capped with `tbb::global_control`, not merely `OMP_NUM_THREADS`. Its three-repeat writer timings had background build/test activity and the allocation interposer loaded (counting disabled during timing), so they are retained for transparency, not used to claim a speedup; the seven-repeat uninstrumented harness timings above are the primary SEQ comparison.

Native C++ tests cover ASCII/binary output and an explicit triangle/quad zone on MESHIO, NATIVE and KRATOS; Python tests compare that mixed zone byte-for-byte with the reference writer and retain the existing I/O byte baselines. The new test joins cell blocks using `ansys:zone`, because default block-per-zone inputs do not exercise the mixed-type row list. Run backend CTest suites serially or give them separate temporary directories: `mt::temp_path` is process-local, so concurrent suites sharing one `TMPDIR` can overwrite each other's fixtures.

## In CI

The weekly `benchmark` workflow (also runnable by hand) runs both: every format at size M, and the operations for SEQ, OpenMP and TBB at 1, 2 and 4 threads, with `--hash`. It uploads the CSVs as artifacts and prints them in the job summary. Successful default-branch runs also publish immutable records with commit, run/attempt, machine, compiler, dependencies and benchmark parameters to `benchmark-data`; the [benchmark trends page](./benchmark_trends.md) plots that history through the existing Pages deployment. Its timings never fail a build — a hosted runner is noisy, so they are for trends across runs, not for gating one change — but a digest that differs between backends does. Every performance change is expected to show its before and after with these tools ([landing a performance change](#landing-a-performance-change)).

## CAD corpus

The clean fixtures say little about real CAD models, whose tolerances, tiny edges, sliver faces and gaps are where meshers lose most of their failures ([roadmap 6.5](./roadmap.md)). The weekly `cad_corpus` workflow (also runnable by hand, for a subset of models) meshes a corpus of public STEP files with [`mesh_cad_surface`](./mesh_cad.md) and measures each one. `tools/cad_corpus/manifest.json` names every model by source (a git repository at a pinned commit, or an https URL), path, licence and SHA-256; the files are fetched where the job runs and never stored in this repository. `tools/cad_corpus.py` holds the steps:

```sh
python tools/cad_corpus.py fetch --dest corpus --record hashes.json   # check, or record, the hashes
python tools/cad_corpus.py run --dest corpus --out cad-corpus.json    # one process per model, under a time limit
python tools/cad_corpus.py compare cad-corpus.json                    # fail when a model stops meshing
python tools/cad_corpus.py baseline cad-corpus.json                   # its stable part as the next baseline
python tools/cad_corpus.py table                                      # regenerate the table below (--check)
```

Per model a run records the faces meshed and failed by status and by class, the open, non-manifold and misoriented edges, `max_edge_gap`, the extreme angles and [`compute_quality`](./mesh_quality.md)'s triangle metrics, the Hausdorff distance to the read's own `BRepMesh` triangulation (both lie on the surfaces, so it is at most their two chordal errors) and their area ratio, points, time and peak memory. A model reads, meshes and is measured in its own process, so a crash or a hang is recorded with the model's id instead of ending the run. The failure classes are those of roadmap 6.5.6, from each face's status and reason: `gap_beyond_tolerance` (an edge's trims further apart than the tolerance), `trim_outside_patch`, `self_intersecting_loop`, `open_loop`, `degenerate_patch`, `budget` and `other`. On a model that is not a closed solid (an assembly of unsewn faces) the open edges are its boundary's segments, so their count grows as the mesh refines; on a closed solid any open edge is a defect.

The job fails when a model that meshed in `tools/cad_corpus/baseline.json` no longer does, naming it, so a regression cannot hide in an average; a source that cannot be downloaded is reported and does not fail it. A change to the mesher that lowers the share of faces meshed or raises a class says why in its `CHANGELOG.md` entry and commits the new baseline, as for [a performance change](#landing-a-performance-change).

The sources so far are the STEP samples of OpenCASCADE's repository (`data/step` at `V7_8_1`) and of `pythonocc-demos`, whose licence is not stated and which are therefore only downloaded, never redistributed. NIST's MBE PMI test models (a US-government work) are next: the manifest takes them as an `https` source once a run that can reach nist.gov has recorded their URLs and hashes (`fetch --record`; [roadmap 3.3](./roadmap.md#quality-of-implementation)). ABC's terms permit the measurement (the dataset is MIT and its models stay their creators' under Onshape's terms for public documents), and it waits on a 7-Zip extractor; the Fusion 360 Gallery's do not (non-commercial research only, with an indemnity), so it stays out ([decisions](./roadmap.md#non-goals-and-decisions-taken)).

The v17.18.0 baseline's two largest classes, 95 faces whose parameters lay outside the exact predicates' range and 118 whose every triangle collapsed, were measured from the faces `run` failed and fixed in v17.19.0; as1-oc-214 and as1-pe-203 now mesh every face. `run --virtual-edges` and `run --metric varying` measure the two opt-in options of [`mesh_cad_surface`](./mesh_cad.md) against the same models (a run's `settings` record them). At v17.19.0, virtual edges form 67 chains, mesh one more face and close the Ventilator's 73 open edges, but leave 24 more faces under the bound; the varying metric leaves 59 fewer faces under the bound and lifts linkrods, screw and splinecage to 25 degrees, but 6 fewer faces mesh, their folds outlasting the 16 boundary rounds on the RC buggy's suspension. Both stay off in the baseline. At v17.20.0, `run --reparam 4 --virtual-faces --model-tolerances` meshes 16,155 of the 16,503 faces (97.9%) where the defaults mesh 16,104, leaves 45 fewer faces under the bound and 812 fewer open edges: the declared tolerances clear the 60 closed edges whose uses start apart (54 faces mesh, 6 now fail as trims leaving their patch, on the RC buggy), 10 faces are flattened (the screw and splinecage then meet 25 degrees) and 15 declined, and 37 of the 15,305 faces narrower than `h` with no interior point are merged into a neighbour (most have none that is not itself one). Three faces mesh with the defaults and fail with the options: a KR600 face whose trim leaves its patch at a split a flattened neighbour asked for, and two Ventilator faces that fold beside merged slivers. The three stay off in the baseline, which the default run reproduces face for face. Measured again unreleased, after 17.22.0, each opt-in flag on its own against the defaults (16,104 faces): `--model-tolerances` meshes 16,158 (the RC buggy 53 more, KR600 one), 952 fewer open edges, 10 more faces under the bound, no face lost; `--virtual-faces` meshes 16,105 (the Ventilator's last face, its 73 open edges closed), 59 fewer faces under the bound, 46 faces merged, no face lost; both together 16,159 (97.9%), 49 fewer under the bound and 1,025 fewer open edges, no face lost. `--reparam 4` flattens 10 faces (the screw and splinecage then meet 25 degrees) and declines 15, but loses KR600's face 1821; `--lop-corners` meshes 415 fewer faces (814 faces fail on the RC buggy and KR600 where 398 did) and leaves 4,090 more under the bound; `--order 2` changes no face and straightens 5,236 elements, 3,886 of them on KR600 and the RC buggy, and `--order 2 --untangle` untangles 4,032 (the RC buggy's straightened fall from 2,239 to 464, KR600's from 1,647 to 928, the Ventilator's from 58 to 0) but straightens 2,309 on 11752 where plain curving straightens 1,290, loses 14 faces on KR600 and the RC buggy (and gains 3), and takes 2.2 times as long. The two that lose no face, `--model-tolerances` and `--virtual-faces`, are the defaults since v19.0.0 (`tools/cad_corpus.py run` turns them off with `--no-model-tolerances` and `--no-virtual-faces`); the others stay opt-in ([measured and parked](./mesh_cad.md#measured-and-parked)). Measured again unreleased (roadmap 16.1.3), an element now valid only when its Jacobian is positive against its own normal as well as the surface's: `--order 2` straightens 5,708 elements, and `--order 2 --untangle` 896, 84% fewer (11752 1,345 to 59, KR600 1,854 to 710, the RC buggy 2,447 to 127, the Ventilator 60 to 0, as1-pe-203 2 to 0). `check_curved_jacobian` proves every element of all ten models valid, with and without untangling. Untangling meshes 16,242 faces against 16,159 and loses none of a model's count; meshing takes 5 to 20 times as long on the three models with many folded elements (11752 5 s to 104 s, KR600 33 s to 250 s, the RC buggy 134 s to 606 s, on a loaded machine). The latest baseline, measured before v19.0.0 and so with both off:

<!-- cad-corpus:begin (tools/cad_corpus.py table) -->

Measured with meshio++ 17.22.0: `mesh_cad_surface` at a target size of the model's diagonal over 40, refined to 25 degrees, each model in its own process under 900 s. **7 of 10 models** mesh every face; **16104 of 16503 faces** (97.6%) mesh.

| model | faces | meshed | failures by class | open edges | below bound | min angle | Hausdorff / diagonal |
|---|---:|---:|---|---:|---:|---:|---:|
| `occt-samples/linkrods` | 37 | 37 | – | 0 | 1 | 0.96 | 0.0066 |
| `occt-samples/screw` | 10 | 10 | – | 0 | 2 | 8.83 | 0.00097 |
| `pythonocc-demos/11752` | 1018 | 1018 | – | 0 | 115 | 0.612 | 0.024 |
| `pythonocc-demos/as1-oc-214` | 160 | 160 | – | 0 | 0 | 25 | 0.005 |
| `pythonocc-demos/as1-pe-203` | 160 | 160 | – | 0 | 0 | 25.1 | 0.013 |
| `pythonocc-demos/face-recognition-sample-part` | 23 | 23 | – | 0 | 0 | 25 | 0.0036 |
| `pythonocc-demos/kr600-r2830-4` | 4123 | 3970 | degenerate_patch 139, other 1, trim_outside_patch 13 | 8623 | 1885 | 1.86e-09 | 0.011 |
| `pythonocc-demos/rc-buggy-2-front-suspension` | 10663 | 10418 | degenerate_patch 130, other 59, trim_outside_patch 56 | 14291 | 4796 | 0.0582 | 0.036 |
| `pythonocc-demos/splinecage` | 4 | 4 | – | 216 | 1 | 4.93 | 0.0019 |
| `pythonocc-demos/ventilator` | 305 | 304 | degenerate_patch 1 | 73 | 67 | 0.0555 | 0.0035 |

Failures by class: trim_outside_patch 69, degenerate_patch 270, other 60.

<!-- cad-corpus:end -->

Gmsh is the corpus's oracle. `run --gmsh [EXE]` (default: `gmsh` on the `PATH`; the run stops with exit code 2 when it does not start) also meshes every model with Gmsh's own executable, `gmsh <model> -2 -clmax <size> -format msh41`, at the same target size and under the same time limit, and records under each model's `gmsh` key its triangles, area, volume (when its mesh is closed), smallest angle and time, beside the Hausdorff distance between its mesh and ours over the diagonal; `summary` divides our area and volume by its own. Gmsh is GPL, so it is run in a process of its own through files and never linked or imported; a Gmsh failure is recorded, not fatal, and the `gmsh` key stays out of the baseline, so a Gmsh upgrade cannot fail `compare`. The weekly job installs Ubuntu's package and passes `--gmsh`, and `summary` prints a table against it. Measured on all ten models (unreleased, after 17.22.0) against Gmsh 4.12.1, the two meshes agree on the geometry: the area ratios lie within 0.5% except 11752 (0.959, not yet explained) and KR600 (0.978, where the 153 faces ours fails leave their area out), the closed solids' volumes within 0.15%, and the Hausdorff distance between the meshes under 1.5% of the diagonal. Gmsh, unrefined, makes fewer triangles on five of the nine it meshes and reaches larger smallest angles on all but 11752, where both stay under a degree; ours meet 25 degrees where Gmsh is between 25.8 and 26.7 (the two as1 assemblies and the face-recognition part), and the gap on linkrods, screw and splinecage is the faces our report already names as under the bound. Gmsh fails on the RC buggy's suspension (four errors in 97 s, no mesh written), which ours meshes but for 245 of its 10,663 faces.

| model | triangles (ours / Gmsh) | area ratio | volume ratio | Hausdorff / diagonal | min angle (ours / Gmsh) |
|---|---:|---:|---:|---:|---:|
| `occt-samples/linkrods` | 7034 / 4602 | 0.9994 | 0.9986 | 0.0066 | 0.96 / 7.61 |
| `occt-samples/screw` | 4042 / 3022 | 1.0003 | 1.0009 | 0.00099 | 8.83 / 26.7 |
| `pythonocc-demos/11752` | 50586 / 28618 | 0.9589 | – | 0.015 | 0.612 / 0.19 |
| `pythonocc-demos/as1-oc-214` | 8750 / 11396 | 0.9979 | 1.0005 | 0.0039 | 25 / 25.8 |
| `pythonocc-demos/as1-pe-203` | 8750 / 11364 | 0.9958 | 1.0001 | 0.011 | 25.1 / 25.8 |
| `pythonocc-demos/face-recognition-sample-part` | 5948 / 6704 | 0.9998 | 1.0000 | 0.0037 | 25 / 26.6 |
| `pythonocc-demos/kr600-r2830-4` | 105713 / 109452 | 0.9779 | – | 0.0098 | 1.86e-09 / 2.94e-05 |
| `pythonocc-demos/rc-buggy-2-front-suspension` | – / failed | – | – | – | 0.0582 / – |
| `pythonocc-demos/splinecage` | 1312 / 728 | 0.9997 | – | 0.0016 | 4.93 / 36.9 |
| `pythonocc-demos/ventilator` | 40103 / 10084 | 0.9993 | – | 0.0034 | 0.0555 / 0.146 |

## Mesh-backend benchmarks

The C++ core's [mesh backend](cpp_backends.md) (MESHIO / NATIVE / KRATOS) is an exclusive compile-time choice, so `benchmark/bench_backends.sh` builds one benchmark binary per backend (`src/cpp/benchmark/bench_backends.cpp`, enabled with `-DMESHIOPLUSPLUS_BUILD_BENCHMARKS=ON`) and collates a CSV (`benchmark/results_backends.csv`). Method mirrors the Python harness: warmup + median of 5 (`std::chrono`), a synthetic structured tet cube (default 6·35³ = 257k tets over 46k shared points), and four kinds of rows:

- **ingest** — building the mesh through the uniform ingestion API (the reader side's cost);
- **traverse** — a full writer-side accessor sweep;
- **to_modelpart** (KRATOS only) — the one-time `GetModelPart()` materialization: Nodes, Elements/Conditions, variables, and the automatic tag SubModelParts;
- **write/read** per format — full file round-trips (gmsh 4.1 binary, vtu binary+zlib, vtk binary, medit ASCII, su2).

Representative single-machine numbers (257k tets):

| op | meshio | native | kratos |
| -- | ------ | ------ | ------ |
| ingest | 0.7 ms | 1.0 ms | 0.8 ms |
| traverse | 0.6 ms | 0.7 ms | 0.8 ms |
| to_modelpart | — | — | 65 ms |
| gmsh 4.1 binary write / read | 17 / 3.6 ms | 17 / 8.4 ms | 18 / 2.8 ms |
| vtu (binary+zlib) write / read | 28 / 19 ms | 19 / 38 ms | 25 / 16 ms |
| medit ASCII write / read | 79 / 59 ms | 70 / 63 ms | 89 / 63 ms |

The takeaway: because ingestion is move-based for canonical (Float64/Int64) arrays and the KRATOS backend materializes its ModelPart lazily, **format I/O costs the same under every backend** (differences above are run-to-run noise on parse-bound paths); the only real extra is the explicit, one-time `to_modelpart` conversion — the O(n) entity-creation pass any Kratos exchange has to pay. Reproduce with:

```sh
./benchmark/bench_backends.sh          # optional: grid size, e.g. `... 50`
```
