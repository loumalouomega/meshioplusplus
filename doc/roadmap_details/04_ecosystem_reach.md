<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 4. Ecosystem reach {#ecosystem-reach}

*Admission: getting what exists to the people who would use it.*

### 4.1 Registration and distribution

Mostly logistics, and all blocking real adoption; the effort is small per target but the calendar time is set by each registry's review, so start early. Two rows are not logistics, and say so. **S each, calendar-bound**, except 4.1.2 and 4.1.3.

| Item | Target | Status today |
| --- | --- | --- |
| 4.1.1 | conda-forge | The recipe is in the tree and built by CI; not submitted. |
| 4.1.2 | CRAN | Not submittable as it stands: the package needs a C library CRAN's builders do not have. **M** |
| 4.1.3 | Julia General, with a JLL | Not registered; no binary package, so `Pkg.add` would give a package that cannot load its library. **M** |
| 4.1.4 | Blender Extensions Platform | Zips built and attached to every release; only the listing remains. |
| 4.1.5 | ConanCenter, the vcpkg registry | The files for both are written for each release; not submitted. |
| 4.1.6 | A ParaView plugin index | Bundles ship on every release and load in Kitware's binaries; only a listing remains. |
| 4.1.7 | Homebrew, nixpkgs, winget, Scoop | A flake is in the tree and the other three's files are written for each release; no tap or bucket exists and nothing is submitted. |
| 4.1.9 | Octave Packages index, MATLAB File Exchange | Releases carry the package file and the index's entry; not listed yet. |
| 4.1.10 | MCP registries and hosted directories (Glama, the official MCP Registry, Smithery, Docker) | Prepared; [4.18](#hosted-mcp). |

Spack is upstream already (`meshioplusplus` and `py-meshioplusplus` in `spack/spack-packages`), and its bump is part of the release checklist in `AGENTS.md`.

- **4.1.1 conda-forge.** `packages/conda/recipe.yaml` (outputs `libmeshioplusplus` and `meshioplusplus`, MIT, without OpenCASCADE), filled in with the version and the checksum in [the release's manifests](../packaging.md#registry-manifests). Left: the `staged-recipes` pull request, in which every person named under `recipe-maintainers` has to agree, and its macOS and Windows builds, which have never run; then decide whether the add-ons follow as outputs of the feedstock (`meshioplusplus-occt` and the others, as on PyPI).
- **4.1.2 CRAN.** `bindings/r/meshioplusplus/DESCRIPTION` says `SystemRequirements: meshio++ C library (libmeshioplusplus), C99`, and `configure` finds an installed library (`MESHIOPLUSPLUS_CFLAGS`/`LIBS`, `MESHIOPLUSPLUS_HOME`, then `pkg-config`) or exits; `R CMD check --as-cran` passes in CI only because the `r` job builds the C API first (`ci.yml` lines 2640–2663). CRAN's machines have no `libmeshioplusplus`, so the package would fail there. Options, to decide first: (a) vendor the core's sources into the package tarball (a `tools/make_cran_tarball.sh` copying `src/cpp/include`, `src/cpp/src` and `bindings/c` under `src/`, a `Makevars` that compiles them with `CXX_STD = CXX20`, HDF5 and netCDF off unless found), within CRAN's 5 MB tarball limit and its compile-time limit, which the core's size may exceed: measure both before anything else; (b) a `configure` that downloads a prebuilt static library per platform from the GitHub release, which CRAN tolerates for Windows and macOS binaries but not as the only path on Linux; (c) R-universe instead of CRAN, which builds from the repository with system requirements installable, and needs only a `packages.json`. Recommended: (c) now, (a) if the measurements allow. Also missing: `cran-comments.md`, a `cleanup` script, `inst/COPYRIGHTS` for vendored code. Probe: `R CMD check --as-cran` in a container with no meshio++ installed.
- **4.1.3 Julia.** `bindings/julia/MeshioPlusPlus/Project.toml` has `[compat] julia = "1.9"` only, and `src/libmio.jl` loads `ENV["MESHIOPLUSPLUS_LIB"]` or whatever `Libdl.find_library` finds (lines 35–53); [Julia](../julia.md) says "deliberately no JLL". Steps: (1) a `build_tarballs.jl` for Yggdrasil building the C library (`-DMESHIOPLUSPLUS_BUILD_C_API=ON`, Python off, HDF5 and netCDF from `HDF5_jll` and `NetCDF_jll`) for the platforms BinaryBuilder supports with C++20, giving `meshioplusplus_jll`; (2) `libmio.jl` prefers the JLL's `libmeshioplusplus` and keeps the environment override, with `meshioplusplus_jll` in `[deps]` and `[compat]`; (3) register through Registrator with `subdir=bindings/julia/MeshioPlusPlus` and TagBot for tags. The binding is GPL-3.0 (`bindings/julia/LICENSE`) while the library is MIT: confirm that is intended before the registration makes it permanent. Probe: `Pkg.add("MeshioPlusPlus"); using MeshioPlusPlus; MeshioPlusPlus.version()` in a clean depot.
- **4.1.4 Blender.** `src/blender/blender_manifest.toml.in` (`id meshioplusplus`, `license ["SPDX:MIT"]`, `blender_version_min 4.2.0`), built per platform by `wheels.yml`'s `blender_extension` job with `cp311` wheels. Submit at extensions.blender.org; the review asks for the bundled wheels' licences (the base wheel is MIT with static permissive libraries: point to `LICENSE-BINARIES.md`). Add the listing to [Blender](../blender.md).
- **4.1.5 ConanCenter and vcpkg.** Both are in [the release's manifests](../packaging.md#registry-manifests), derived from `conanfile.py` and `packages/vcpkg/meshioplusplus/` without the options whose library the registry lacks. Left: the two pull requests; the vcpkg port built once with the registry's own `libaec` (this repository's overlay replaces it) and its `versions/` entry (`vcpkg x-add-version`); ConanCenter's review may ask for a static library, which the C API does not build today.
- **4.1.6 ParaView.** `tools/paraview-meshioplusplus-plugin.py` with the bundles of `src/paraview/build_bundle.py`. There is no central index; the listing is a page on the ParaView Discourse "Plugins" category and an entry in Kitware's community-plugin list, with the install lines of [ParaView plugin](../paraview_plugin.md#installation).
- **4.1.7 Homebrew, nixpkgs, winget, Scoop.** The formula, the Scoop and the winget manifests are in [the release's manifests](../packaging.md#registry-manifests); none has been tried with its own tool (`brew audit --new` and `brew install`, `winget validate`, `scoop install`). Left: create the tap (`loumalouomega/homebrew-meshioplusplus`) and the Scoop bucket, a `winget-pkgs` pull request, homebrew-core once it has users, and nixpkgs from `packages/nix/`.
- **4.1.9 Octave and MATLAB.** Each release carries `meshioplusplus-octave-<version>.tar.gz` for `pkg install` (`cli.yml`, from the first tag after v23.1.1). Left: a pull request to `gnu-octave/packages` with the YAML of [the release's manifests](../packaging.md#registry-manifests), and MATLAB itself, which has never been run in CI: add a `matlab-actions/setup-matlab` leg to the `octave` job running the same test directory before listing on File Exchange.

### 4.7 Split Python packages: Windows

The provider registry, the add-on wheels and [provider plugins](../c_plugins.md) exist on every platform ([plan](../python_packages_plan.md)); what is left is the permissive libraries in the Windows wheel. **M**

- **State today.** On Windows `build/build-permissive-libs.sh` refuses MSYS and Cygwin (its `uname` case) and the Windows wheel builds with `WITH_HDF5=OFF WITH_NETCDF=OFF`. Plugins of the C contract load there ([design](../c_abi_plugins_plan.md)); `cli.yml`'s Windows leg checks one.
- **4.7.1 The permissive libraries on Windows.** `build/build-permissive-libs.sh` has an MSVC branch (run from Git Bash; zlib and bzip2 included, KaHIP left out because it is POSIX code), and the weekly `windows-native-libs` job builds a wheel with it, runs `tests/wheel_base_smoke.py` with the native libraries required and the HDF5 and netCDF tests under `MESHIOPLUSPLUS_STRICT_CORE=1`. Neither has run yet: it was written without a Windows machine. Left: make that job green; then give `CIBW_ENVIRONMENT_WINDOWS` in `wheels.yml` the job's options, cache the prefix in the Windows leg as the other two do, and drop the `MIO_WHEEL_NATIVE_LIBS` condition from the smoke test.
- **Done when.** The Windows wheel imports `meshioplusplus` with `__has_hdf5__` true and reads and writes `.h5` and `.nc` through the core (the existing HDF5 and netCDF round-trip tests under `MESHIOPLUSPLUS_STRICT_CORE=1` on `windows-latest`).

### 4.18 Hosted MCP: registries, a container and a public endpoint {#hosted-mcp}

The [MCP server](../mcp.md) runs from an install, from `uvx`, from a container or from a desktop extension, each of them local to the user. What remains is the release that publishes the last three, the directories that list them, and running the hosted server publicly. **S each, calendar-bound for the listings**

- **State today.** The server's container (`Dockerfile`, target `mcp`), the registry entry (`server.json`), the desktop extension (`packages/mcp/bundle/`), `glama.json` and the `uvx` command are in the tree; `ci.yml`'s `mcp` job probes the image and `uvx` over stdio (`tests/mcp_stdio_probe.py`), and `wheels.yml` publishes them on a release tag, which has not happened yet ([MCP](../mcp.md#in-a-container)).
- **4.18.1 The first published image.** On the first tag after v23.1.1, check that `container_images` and `container_manifest` of `wheels.yml` pushed `ghcr.io/loumalouomega/meshioplusplus-mcp` and `ghcr.io/loumalouomega/meshioplusplus`, and make both packages public once in GitHub's package settings: a new one is private, and the registry (4.18.3) reads it anonymously. **Done when** `docker run -i ghcr.io/loumalouomega/meshioplusplus-mcp:<version>` answers a scripted session from a machine with no login. **S**
- **4.18.2 Glama.** [glama.ai/mcp/servers](https://glama.ai/mcp/servers) indexes GitHub repositories, builds the repository's `Dockerfile` (whose default target is the server) and introspects it. `glama.json` names the maintainer; claim the listing, check that the build passes and put the badge in `README.md` and [MCP](../mcp.md). **Done when** the Glama page lists the tools and shows a successful build. **S**
- **4.18.3 The first registry entry.** The `mcp_registry` job of `wheels.yml` publishes `server.json` after the image; it fails until 4.18.1's image is public, and can be run again then. A `remotes` entry joins `server.json` with 4.18.7. **Done when** `registry.modelcontextprotocol.io` returns the entry for the released version. **S**
- **4.18.4 Directories fed by the above or by a form.** One row each, status "not started":
  - Smithery: a `smithery.yaml` for the container (stdio, or the HTTP form of `--hosted`); the single static token does not fit its per-user configuration.
  - PulseMCP and mcp.so: both ingest from the official registry and GitHub; submit by form if the entry has not appeared a week after 4.18.3.
  - Docker MCP Catalog: a pull request to `docker/mcp-registry` with a `server.yaml`, from 4.18.1's image.
  - Cursor's directory and VS Code's MCP gallery: install deep links (the `.vscode/mcp.json` example is in [MCP](../mcp.md)).
  - Anthropic's connectors directory: needs a remote endpoint, a privacy policy, an icon and a stable URL, so after 4.18.7.
- **4.18.7 A hosted, public endpoint.** The server is in the tree: `meshioplusplus-mcp --http --hosted` ([how to run it](../mcp.md#serving-strangers-hosted), [design](../mcp_hosting_plan.md)). Left, for the maintainers: choose the platform and the size, which fixes the monthly cost ([what it needs](../mcp_hosting_plan.md#where-it-can-run)); a domain with TLS, a privacy notice and a contact; whether it is open to anyone or behind a token; then a deploy workflow and the `remotes` entry of 4.18.3. OAuth 2.1 when a directory that asks for it is chosen. **Done when** an agent with no local install fetches a mesh by URL from the public endpoint, calls `quality`, converts it and downloads the result. **S after the decisions**

### 4.25 IDE JSON Schema integration for pipeline files **S** {#ide-pipeline-schema}

The declarative pipeline runner ([pipeline](../pipeline.md)) already publishes a draft 2020-12 JSON Schema generated from `tools/pipeline_steps.json`, but users still have to wire `$schema` by hand in every pipeline file to get editor autocompletion, hover docs, and inline validation.

- **State today.** `tools/gen_pipeline_table.py` generates `doc/public/pipeline.schema.json` from `tools/pipeline_steps.json` with inline `description` and `examples` metadata on every step and parameter, and `tests/python/test_pipeline_spec.py` validates it in CI. The schema is hosted with the VitePress site, but is not registered in SchemaStore.
- **Key files.** `tools/pipeline_steps.json`, `tools/gen_pipeline_table.py`, `doc/public/pipeline.schema.json`, `tests/python/test_pipeline_spec.py`, `doc/pipeline.md`.
- **Steps.**
  - **4.25.1 SchemaStore submission.** Open a PR to `SchemaStore/schemastore` registering `https://loumalouomega.github.io/meshioplusplus/pipeline.schema.json` (and/or `https://meshioplusplus.org/pipeline.schema.json`) for `*.meshioplusplus.json` and `*.pipeline.json` file globs, with positive and negative test fixtures from `tests/python/test_pipeline_spec.py`.
- **Done when.** Opening a `*.pipeline.json` file in VS Code or JetBrains automatically fetches the schema from SchemaStore, autocompletes step names and parameters with hover descriptions, and flags unknown keys or wrong types inline.

---

[← Back to Roadmap overview](../roadmap.md)
