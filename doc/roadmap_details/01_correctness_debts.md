<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 1. Correctness debts {#correctness-debts}

*Admission: behaviour that loses data, mis-orients cells, does not terminate on valid input or fails silently ([how this file works](./guide_and_checklists.md)). Reopened in November 2026 by the pass that put code anchors on every item, which found the first item below while checking what was then 1.1.2; 1.4 was added in January 2027.*

### 1.1 Ansys `.rst` records flagged both bit-sparse and windowed-sparse are refused, not yet decoded {#ansys-rst-both-sparse}

Three files of Ansys' DPF example data hold records with both flags set; their layout is neither form's. Both engines refuse such a record by name (`ReadError` naming the record pointer and the flags; [Ansys `.rst`](../formats/ansys_rst.md#not-read)); decoding it is what remains. **M**

- **State today.** `src/cpp/src/formats/ansys_rst.cpp` defines `kRstBsparse = 0x08` and `kRstWsparse = 0x10` (lines 67–68), and `RstFile::Record` (lines 118–120) throws `ReadError` when `(flags & kRstBsparse) && (flags & kRstWsparse)` right after the zlib check (`kRstZlib = 0x20`); `src/python/meshioplusplus/ansys_rst/_ansys_rst.py` (`_Reader.record`) mirrors the refusal. `test_both_sparse_flags_refused` and `TEST(AnsysRst, RefusesBothSparseFlags)` pin it, with a fuzz seed in `tests/fuzz/regressions/ansys_rst/both-sparse-flags`. `pymapdl-reader` misreads these records too because it branches `if bsparse ... else if wsparse` without checking for the conjunction.
- **Blocker.** Decoding requires a licensed Ansys DPF Server (2021 R1+ or standalone DPF Server 2024 R2+, matching 2.2.3) to download the three `ansys-dpf-core` example `.rst` files and dump ground-truth dense values beside the raw compressed record bytes; without DPF ground truth, choosing between the two candidate layouts would be guesswork and could silently corrupt values.
- **Steps.**
  - **1.1.2 Decode it.** Add a reproducible probe helper `contrib/ansys_dpf/dump_sparse_records.py` (run once on the licensed DPF host from 2.2.3): iterate `ansys.dpf.core.examples`, scan every `.rst` file's 64-bit record headers for `(flags & 0x18) == 0x18`, record the file SHA-256, record word offset, uncompressed payload length `n_total`, raw payload words (after optional `kRstZlib` inflation), and the dense nodal/elemental vector returned by `ansys.dpf.core.Model(path).results` for the corresponding result pointer. Test the two candidate binary layouts against all three files: (a) outer `(start, count)` window headers (`kRstWsparse`) whose interior payload is bitmask-packed (`kRstBsparse`, 32/64-bit mask words followed by non-zero values), versus (b) outer bitmask words over fixed-size blocks/windows where each set bit introduces a `(start, count)` run. Verify word-width sensitivity (`kRstShort` 16-bit / int32 / float64 records) and trailing zero-fill up to `n_total`, check bounds with `detail/parse_guard.hpp` so truncated masks or window counts throw `ReadError`, implement the verified decoder in `RstFile::Record` and `_Reader.record`, and synthesize a clean-room fixture generated from scratch by an unencumbered binary writer test helper (never committing Ansys' example `.rst` bytes).
- **Done when.** Both engines decode the synthesized clean-room fixture and all three DPF example files to bit-exact parity (`max |Δ| == 0`) with DPF's dense arrays; `MESHIOPLUSPLUS_STRICT_CORE=1 pytest tests/python/test_ansys_rst.py -k both_sparse`, `ctest -R AnsysRst`, and the `both-sparse-flags` fuzz regression target assert decoded values on valid records and `ReadError` on truncated ones.

### 1.4 Desktop GUI controls that do nothing or fail {#gui-controls-that-fail}

Five places where the [desktop GUI](../gui.md) offers something that does not happen, and says nothing or the wrong thing. Found in January 2027 by reading the package (`packages/python/meshioplusplus-gui/src/meshioplusplus_gui/`, `gui/` below); the missing features found in the same reading are [§24](./24_desktop_gui.md). **S**

- **State today.**
  - **The Pipeline Graph offers 5 of 141 steps.** `load_pipeline_step_catalogue` (`gui/ui/pipeline_graph_dock.py`) keeps the entries of `pipeline_steps.json` that have a `"name"`, and the 141 steps are keyed `"op"`: it finds none and shows its five fallback names. *Apply Graph* also calls `session.apply` on the interface thread, outside the logged worker its comment claims. Its only test (`tests/python/test_gui_phase4_workflows.py`) does not count the steps.
  - **JSON pipeline macros and Netgen layers start a Python that the installers do not have.** `_run_pipeline_file` (`gui/session.py`) runs `[sys.executable, "-c", …]` and `gui/netgen_layers.py` runs `[sys.executable, "_netgen_worker.py", …]`. In a PyInstaller program `sys.executable` is the program itself, whose parser (`gui/app.py`) knows no `-c` and would take the script for a mesh to open. From `pip` both work. Not run in an installed package: **verify first**.
  - **Display groups are stored and never drawn.** `add_display_group`, `set_group_visibility` and `solo_group` (`gui/session.py`) change the session and the project file; neither `gui/render.py` nor any widget reads them.
  - **Old revisions are written to disk and stay in memory.** `DocumentHistory._enforce_memory_budget` (`gui/history.py`) writes a mesh to a `miogui_hist_*` directory to free it, while `Document.undo` holds the same last eight meshes; and nothing deletes the directories, so each session leaves copies of its meshes in the temporary folder.
  - **The documentation says what the docks do not do.** [The GUI page](../gui.md) states that dock actions are logged; about a dozen docks call the session directly. The statement is corrected here, the docks in 24.1.
- **Steps.**
  - **1.4.1 The step list.** Read `"op"`; a test that the combo box holds every step of the specification that takes one mesh; apply through the logged worker. **XS**
  - **1.4.2 Programs without a Python.** Give the packaged program a hidden mode that runs `meshioplusplus._cli.main` or the Netgen worker and exits, used by both calls when `sys.frozen` is set; run one JSON macro in the `verify-gui` job of `.github/workflows/cli.yml`. **S**
  - **1.4.3 Display groups.** Draw them in `Scene._update` from `layers.visible_cell_indices`, which exists; the widgets are 24.8. **S**
  - **1.4.4 The history's memory.** One owner for the old meshes (`DocumentHistory`), `Document.undo` keeping only their identifiers; delete the directory on exit, and at the start those whose process is gone. **S**
  - **1.4.5 The page.** Say which docks are logged until 24.1 closes. **XS**
- **Done when.** Each step has a test that fails on today's code, and the packaged program runs a JSON macro in CI.

---

[← Back to Roadmap overview](../roadmap.md)
