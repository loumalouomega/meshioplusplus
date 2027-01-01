# Claims and outline

What the paper says, with the evidence, before the prose. Each claim is made in one section, where a comment `% claim: C1` marks the sentence; `tools/check_paper.py` compares the marks with this table. A claim that no longer holds at the described version leaves both.

## Claims

| Id | Claim | Evidence | To reproduce it | Its limit | Section |
| --- | --- | --- | --- | --- | --- |
| C1 | Most formats have a C++ and a Python implementation that are compared with each other. | `tests/python/` per format; the list of those with one engine is in [the formats table](../doc/formats.md) | `MESHIOPLUSPLUS_STRICT_CORE=1 pytest tests/python` | Not every format has both: some are core only or Python only. "Most", not "all". | `03_design` |
| C2 | One registry of formats serves every interface, without code for each format in an interface. | `src/cpp/src/registry.cpp`; `tests/python/test_binding_parity.py` | read `registry_rows()`; run the test | Python also has the registrations of its own engine. | `03_design` |
| C3 | What each writable format keeps is declared and compared with what it does keep, in both directions. | [conformance](../doc/conformance.md), `tests/python/conformance_spec.py` | `pytest tests/python/test_conformance.py` | On one small mesh with every linear cell type. | `04_formats` |
| C4 | Every public operation declares how its result follows a motion or a scaling of its input, or why it has no such relation. | `tests/python/metamorphic_spec.py` | `pytest tests/python/test_metamorphic_ops.py` | Some are held to a narrower relation, with the reason. | `07_verification` |
| C5 | Operations give the same bytes with any number of threads and each parallel runtime. | [determinism check](../doc/benchmarks.md#determinism-check); the digests of `experiments/results/*/scaling.csv` | `tools/bench_ops.sh … -- --hash`; `benchmark/compare.py scaling` | For the operations of `meshioplusplus_bench_ops`; optional meshers are outside it. On one compiler and processor family. | `07_verification` |
| C6 | Every native reader is fuzzed, and the inputs that broke it are replayed on every change. | [fuzzing](../doc/fuzzing.md), `tests/fuzz/regressions/` | `build/configure.sh --fuzzers`; `ctest -R Fuzz` | A file that crashes HDF5 itself is outside the guarantee. | `07_verification` |
| C7 | The interface of each language wraps the whole C interface, or says what it leaves out. | `tests/python/test_binding_parity.py`, `binding_parity_exemptions.json` | run the test | | `06_languages` |
| C8 | Reading and writing are faster than in meshio by the stated factors. | `experiments/results/`, `tables/io_read.tex`, `tables/io_write.tex` | `experiments/run_all.sh` | One machine; slower for some formats, which the table shows. | `08_performance` |
| C9 | The stated share of this package comes from meshio. | [INHERITED.md](INHERITED.md) | `tools/measure_inheritance.py` | Counted by equal lines; a C++ reader written from a Python one is not counted. | `01_introduction` |

No claim says "first" or "only": that would need a literature search recorded here.

Not claimed, though proposed in the roadmap: a policy for the binary interface with layout tests (true, [ABI](../doc/abi.md), and of little interest to a reader), and the range of viewers and plugins (section 6 mentions them without a claim).

## Outline

| Section | Written from | Pages in the draft's plan | Claims |
| --- | --- | ---: | --- |
| 1 Introduction | [index](../doc/index.md), INHERITED.md | 1.5 | C9 |
| 2 Related work | `tools.csv`, `references.bib` | 1.5 | |
| 3 Design | [architecture](../doc/architecture.md), [mesh data model](../doc/mesh_data_model.md), [regions](../doc/regions.md), [backends](../doc/cpp_backends.md) | 3 | C1, C2 |
| 4 Formats | [formats](../doc/formats.md), [conformance](../doc/conformance.md), [vendor routes](../doc/vendor_routes.md) | 2 | C3 |
| 5 Operations | [architecture](../doc/architecture.md#the-operations-layer) | 2 | |
| 6 Language interfaces | [C API](../doc/c_api.md), the page of each language, [MCP](../doc/mcp.md) | 1.5 | C7 |
| 7 Verification | [fuzzing](../doc/fuzzing.md), [benchmarks](../doc/benchmarks.md), the specs above | 1.5 | C4, C5, C6 |
| 8 Performance | `experiments/results/` | 2 | C8 |
| 9 Applications | [pipelines](../doc/pipeline.md), [learning](../doc/ml.md) | 1 | |
| 10 Limitations | [non-goals](../doc/roadmap.md#non-goals-and-decisions-taken) | 0.5 | |
| 11 Availability | `README.md`, `CITATION.cff` | 0.5 | |

The draft has less than the plan in sections 3 and 5: the authors may want to show two or three operations in depth there ([meshing a CAD surface](../doc/mesh_cad.md), [fitting a CAD model](../doc/fit_cad.md), [octree meshing](../doc/architecture.md)).

## Titles

1. meshio++: one core for reading, writing and processing scientific meshes (the draft's)
2. meshio++: a mesh input, output and processing library with checked conversions
3. From meshio to meshio++: reproducible mesh conversion and processing in many languages

Keywords: mesh file formats, mesh processing, mesh generation, scientific software, reproducibility. ACM concepts: *Mathematics of computing, Mathematical software*; *Computing methodologies, Mesh geometry models*. MSC: 65N50, 65Y15, 68U05. The names of the concepts and classes were not checked against the ACM and MSC pages, which could not be opened from the environment this was written in.

The abstract is `abstract.tex`; `tools/check_paper.py` holds it to arXiv's 1,920 characters.
