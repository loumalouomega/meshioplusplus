<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 1. Correctness debts {#correctness-debts}

*Admission: behaviour that loses data, mis-orients cells, does not terminate on valid input or fails silently ([how this file works](#how-this-file-works)). Reopened in November 2026 by the pass that put code anchors on every item, which found the first item below while checking what was then 1.1.2.*

### 1.1 Ansys `.rst` records flagged both bit-sparse and windowed-sparse are refused, not yet decoded

Three files of Ansys' DPF example data hold records with both flags set; their layout is neither form's. Both engines refuse such a record by name (`ReadError` naming the record pointer and the flags; [Ansys `.rst`](../formats/ansys_rst.md#not-read)); decoding it is what remains. **M**

- **State today.** `src/cpp/src/formats/ansys_rst.cpp` defines `kRstBsparse = 0x08` and `kRstWsparse = 0x10` (lines 67–68), and `RstFile::Record` (lines 118–120) throws `ReadError` when `(flags & kRstBsparse) && (flags & kRstWsparse)` right after the zlib check (`kRstZlib = 0x20`); `src/python/meshioplusplus/ansys_rst/_ansys_rst.py` (`_Reader.record`) mirrors the refusal. `test_both_sparse_flags_refused` and `TEST(AnsysRst, RefusesBothSparseFlags)` pin it, with a fuzz seed in `tests/fuzz/regressions/ansys_rst/both-sparse-flags`. `pymapdl-reader` misreads these records too because it branches `if bsparse ... else if wsparse` without checking for the conjunction.
- **Blocker.** Decoding requires a licensed Ansys DPF Server (2021 R1+ or standalone DPF Server 2024 R2+, matching 2.2.3) to download the three `ansys-dpf-core` example `.rst` files and dump ground-truth dense values beside the raw compressed record bytes; without DPF ground truth, choosing between the two candidate layouts would be guesswork and could silently corrupt values.
- **Steps.**
  - **1.1.2 Decode it.** Add a reproducible probe helper `contrib/ansys_dpf/dump_sparse_records.py` (run once on the licensed DPF host from 2.2.3): iterate `ansys.dpf.core.examples`, scan every `.rst` file's 64-bit record headers for `(flags & 0x18) == 0x18`, record the file SHA-256, record word offset, uncompressed payload length `n_total`, raw payload words (after optional `kRstZlib` inflation), and the dense nodal/elemental vector returned by `ansys.dpf.core.Model(path).results` for the corresponding result pointer. Test the two candidate binary layouts against all three files: (a) outer `(start, count)` window headers (`kRstWsparse`) whose interior payload is bitmask-packed (`kRstBsparse`, 32/64-bit mask words followed by non-zero values), versus (b) outer bitmask words over fixed-size blocks/windows where each set bit introduces a `(start, count)` run. Verify word-width sensitivity (`kRstShort` 16-bit / int32 / float64 records) and trailing zero-fill up to `n_total`, check bounds with `detail/parse_guard.hpp` so truncated masks or window counts throw `ReadError`, implement the verified decoder in `RstFile::Record` and `_Reader.record`, and synthesize a clean-room fixture generated from scratch by an unencumbered binary writer test helper (never committing Ansys' example `.rst` bytes).
- **Done when.** Both engines decode the synthesized clean-room fixture and all three DPF example files to bit-exact parity (`max |Δ| == 0`) with DPF's dense arrays; `MESHIOPLUSPLUS_STRICT_CORE=1 pytest tests/python/test_ansys_rst.py -k both_sparse`, `ctest -R AnsysRst`, and the `both-sparse-flags` fuzz regression target assert decoded values on valid records and `ReadError` on truncated ones.

### 1.2 Polyhedral VTK output: an option to share faces {#vtk-shared-polyhedron-faces}

Since VTK XML 2.3 and VTKHDF 2.9 a face of two polyhedra can be stored once. meshio++ reads both layouts in both engines ([VTU](../formats/vtu.md), [VTKHDF](../formats/vtkhdf.md)) and writes one copy of a face per cell. **S**

- **State today.** No writer option shares faces.
- **Reuse.** The face decoding of `vtkhdf.cpp` and `_vtkhdf.py`, and `detail/parse_guard.hpp` for the ids and offsets.
- **Steps.**
  - **1.2.4 Writers.** Keep the `faces`/`faceoffsets` stream and one copy of a face per cell as the default, which older readers understand. Sharing faces is an optional compact mode through `WriteOptions`.
- **Done when.** A mesh of two cells sharing a face writes it once when the option is set, reads back to the same volumes in both engines and in VTK, and the default output is unchanged.

---

---

[← Back to Roadmap overview](../roadmap.md)
