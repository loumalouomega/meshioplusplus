<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 25. Mesh workflows {#mesh-workflows}

*Admission: a new way of working with meshes that what exists already makes cheap. Each item starts with the smallest version someone could use. The section opened in January 2027.*

### 25.1 A pipeline that repeats only what changed **S–M** {#pipeline-step-cache}

Build systems skip what is up to date; mesh pipelines run from the start each time. They need not: an operation's output is the same for every parallel backend and thread count ([determinism](../benchmarks.md#determinism-check)), so a result can be found again by what produced it.

- **State today.** [Pipelines](../pipeline.md) run every step in both engines (`src/python/meshioplusplus/_pipeline.py`, `src/cpp/src/operations/pipeline.cpp`) and keep nothing between runs. `read(url, cache=…)` keeps downloads under their SHA-256. The GUI has a `workflow_cache.py` that nothing uses and that hashes a Python object's text, which does not identify a mesh.
- **Steps.**
  - **25.1.1 The key.** SHA-256 over the digest of the input mesh (points, blocks, data, regions, metadata), the step's name, its options after the defaults of `pipeline_steps.json` are filled in, and the library version. Steps that call outside code (Netgen, MMG, OpenCASCADE, a user's Python) add that code's version or are never cached. The first step's key uses the file's content, never its date. **S**
  - **25.1.2 The store.** A directory of meshes in one lossless format that both engines write, each with its key and its report, written to a temporary name and then renamed so that two runs can share it; a size limit that drops the least recently used; `meshioplusplus cache info` and `clear`. **S**
  - **25.1.3 The switch.** `--cache DIR` on both command lines and `cache=` in Python, off by default; the run's report says for each step *cached* or why it ran (input, options or version changed). **S**
  - **25.1.4 Prove it.** For every step of `tests/python/test_pipeline_every_step.py`, a cached run gives the digest of an uncached one, and an entry damaged on disk is detected and computed again. **S**
- **Verify first.** That reading a cached mesh costs less than computing it: time it for the cheap steps and leave out those where it does not.
- **Done when.** Changing step 4 of a pipeline of 6 runs steps 4 to 6 only, with the same output as a full run, from Python and from the native program on one shared cache. 24.3 uses it.

### 25.2 A language server for solver decks **S for the spike, then M** {#deck-language-server}

Abaqus, Nastran and LS-DYNA decks are written by hand in text editors that know nothing about them. An undefined set or a material without density shows when the solver stops, minutes or a licence queue later.

- **State today.** `deck_inspect.py` and `deck_audit.py` of the GUI parse keyword decks with the line of each record, follow `*INCLUDE`, list undefined references and compare two decks by meaning; they import no Qt. The readers know far more keywords but stop at the first error instead of listing all. No language server exists for these decks in this repository; whether one exists elsewhere was not searched: **verify first**.
- **Steps.**
  - **25.2.1 Spike.** A server over stdio for Abaqus `.inp` alone: errors for undefined sets, materials and includes, *go to definition* for a set or material, hover with the number of nodes or elements of a set. Time it on a deck of 200 MB, where the mesh is 99% of the text: if it cannot skip the data lines fast enough, that is the finding. Record it in [spikes](../spikes.md) with a decision. **S**
  - **25.2.2 If it goes ahead.** Move the parser out of the GUI into `meshioplusplus`, add Nastran and LS-DYNA cards, completion of keywords and parameters, and the outline of parts and steps; one package with the server and a thin VS Code extension; Neovim and Emacs need only the command. **M**
  - **25.2.3 The mesh beside the text.** A command that draws the deck's mesh, with the set under the cursor highlighted, through the existing [browser viewer](../viewer.md). **S**
- **Decisions to take.** Python (the parser exists) or the C++ core compiled to WebAssembly (starts in a browser editor, larger work): the spike decides. Keyword help texts must be written here, never copied from the vendors' manuals.
- **Done when.** The spike's measurements and its decision are in [spikes](../spikes.md); if it is *go*, opening a deck with a misspelt set name underlines it in VS Code.

### 25.3 Meshes in Git **S** {#meshes-in-git}

Git says `Binary files differ`, and a text mesh gives thousands of changed lines after a renumbering. Neither tells a reviewer what happened to the mesh.

- **State today.** `meshioplusplus diff` ([diff](../diff.md)) compares two meshes, and `meshioplusplus check` ([command line](../cli.md)) fails on a threshold, both with `--json` and an exit code. No Git driver, no `.pre-commit-hooks.yaml` and no `action.yml` exist in the repository.
- **Steps.**
  - **25.3.1 `git diff`.** `meshioplusplus git-diff` in the form `git` calls an external diff driver with, and a text summary for `textconv` (cells by type, box, regions, fields with their ranges, quality, all in a stable order); the three lines of configuration and the `.gitattributes` patterns in the documentation. It must work on a Git LFS pointer by saying so. **S**
  - **25.3.2 pre-commit.** `.pre-commit-hooks.yaml` with `check` on the changed meshes and its thresholds as arguments. **XS**
  - **25.3.3 A GitHub Action.** `action.yml` that installs the released program, checks the meshes a pull request changes and writes a table in the job's summary: before, after, which limit broke; with a picture from `snapshot` where the runner can draw one. **S**
- **Done when.** In a repository with the three lines, `git diff` on a refined `.vtu` names the cells added and the change of the worst quality; and a pull request that inverts an element fails with that element's number.

---

[← Back to Roadmap overview](../roadmap.md)
