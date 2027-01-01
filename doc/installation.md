# Installation

## Basic install

```
pip install meshioplusplus
```

The base install requires NumPy and Rich (the CLI's output library). Most text-based formats work without any additional dependencies.

## Supported Python versions

The wheels cover Linux with glibc 2.34 or later (`manylinux_2_34`) and, for the base package, Linux with musl such as Alpine 3.13 or later (`musllinux_1_2`), both on x86-64 and arm64; macOS 13.3 or later; and Windows on x86-64. The musl wheel has the same formats and operations as the glibc one, but the add-ons (`[occt]`, `[netgen]`, `[mmg]`, `[manifold]`) have no musl wheels and must be built from source there.

A Python version is supported until its CPython end of life ([PEP 602](https://peps.python.org/pep-0602/): five years after its first release), and the first release after that date drops it. The minimum is Python 3.11 (`requires-python = ">=3.11"`) since v24.0.0, with wheels built for 3.11 through 3.15. On Python 3.10, `pip install meshioplusplus` gives v23.1.1, the last release that supports it.

Free-threaded CPython wheels (`cp314t`, `cp315t`) declare that they do not need the GIL, so importing `meshioplusplus` or an add-on leaves `sys._is_gil_enabled() == False` under `PYTHON_GIL=0`. Importing any third-party extension that does not declare free-threading support (including `h5py` or `netCDF4` wheels without free-threaded builds) turns the GIL back on for the entire process. Every wheel runs `tests/wheel_threads_smoke.py` before it is published: eight threads read, write and operate at once, must agree with a serial run bit for bit, and must leave the GIL off on a free-threaded build.

## The `[all]` extra

```
pip install meshioplusplus[all]
```

This pulls in:

| Package | Required for |
|---------|-------------|
| `h5py` | CGNS, H5M, HMF, MED, XDMF (HDF data format) |
| `netCDF4` | Exodus |
| `polyscope` | the desktop viewer backend of `view()` and `screenshot()` |
| `anywidget` | the [Jupyter widget](viewer.md#jupyter-widget) (`pip install meshioplusplus[widget]`) |

The Linux and macOS wheels carry native HDF5 and netCDF, and need these two extras only where a file goes to the Python reference reader or writer. The Windows wheels are built without either library, so the two extras are how the HDF5 and netCDF formats work there; features that only the native HDF5 build has, such as polyhedral CGNS sections, need a source build with HDF5 on Windows (see [CGNS](formats/cgns.md)).

## What the PyPI wheels contain

The base wheel, `meshioplusplus`, is MIT and carries no copyleft code. The core is a shared library installed beside `_core` (`meshioplusplus/lib`, with the headers and the CMake package), and these libraries are linked statically into it:

| Component | Licence |
|---|---|
| zlib 1.3.1 (vendored; VTU compression and the GiD writer) | Zlib |
| gidpost 2.14 (vendored; the GiD writer) | BSD-2-Clause-Views |
| pugixml 1.14 (vendored; XML parsing) | MIT |
| HDF5 1.14.6, netCDF-C 4.9.3, cgnslib 4.5.2 (Linux and macOS; the native HDF5, netCDF and CGNS formats) | BSD-3-Clause, BSD-3-Clause, Zlib |
| zstd 1.5.7, LZ4 1.10.0, bzip2 1.0.8 (Linux and macOS; the VTK XML codecs and libMesh `.bz2`) | BSD-3-Clause, BSD-2-Clause, BSD-style |
| meshoptimizer 1.3, Draco 1.5.9 (Linux and macOS; [compressed glTF](formats/gltf.md#compression)) | MIT, Apache-2.0 |
| KaHIP 3.25 (Linux and macOS; the `kahip` partition method) | MIT |
| CutCells 0.5.0 (Linux, macOS and Windows; `cut_level_set` and `cut_quadrature`) | MIT |
| Eigen (Linux and macOS; header-only, MED) | MPL-2.0 |

On Linux and macOS (v18.0.0) the libraries above are static archives with hidden symbols, so the formats they serve run natively in the wheel; h5py and netCDF4 still work beside them, because none of the wheel's HDF5 symbols are exported and each package keeps its own copy. The Windows wheels keep HDF5, netCDF and the codecs on h5py, netCDF4 and the standard library until the static build has an MSVC recipe. The three copyleft backends are separate wheels, each pinned to the base wheel's exact version, shipping its library as shared objects beside its own extension, and registering a provider with the base core when `meshioplusplus` first needs one (`MESHIOPLUSPLUS_NO_PLUGINS=1` skips the discovery):

| Extra | Wheel | Gives | Licence |
|---|---|---|---|
| `[occt]` | `meshioplusplus-occt` | STEP and IGES reading, `fit_cad`'s OpenCASCADE backend | MIT AND LGPL-2.1-only WITH OCCT-exception-1.0 |
| `[netgen]` | `meshioplusplus-netgen` | `tetrahedralize`'s Netgen backend (the native octree backend is the fallback) | MIT AND LGPL-2.1-only |
| `[mmg]` | `meshioplusplus-mmg` | `adapt`, `discretize_levelset`, `mesh_domain` (built without ELAS, so `move` raises naming it) | MIT AND LGPL-3.0-or-later |

A fourth add-on, `[manifold]` (`meshioplusplus-manifold`, Apache-2.0), is the exact provider of `mesh_boolean`. `[addons]` installs all four at once. (Up to v23.1.1 `[addons]` also asked for `meshioplusplus-openvdb`, which is not on PyPI, so the whole install failed; name the add-ons one by one there. `[openvdb]` (`meshioplusplus-openvdb`, `MIT AND Apache-2.0` with Blosc, LZ4, zstd and zlib linked in) reads and writes `.vdb`; the release after v23.1.1 is the first to build its wheels, and `[addons]` will include it once they are on PyPI.) They are not part of `[all]`, which stays h5py, netCDF4 and polyscope: the add-ons are pinned to the exact release, so `pip install -e ".[all]"` from a source checkout could not resolve them until they are on PyPI at that version, and `[all]` would otherwise add LGPL code to an everything-install. Without an add-on, each operation raises `NotImplementedError` naming it (or, for `fit_cad` and `tetrahedralize`, uses its native backend). Upgrading `meshioplusplus` alone leaves an older add-on behind; the version check refuses it by name, and `pip install -U "meshioplusplus[addons]"` upgrades them together. v18.0.0 breaks pip installs that used these backends without installing the extras.

Linux wheels are built with the THREADS parallel backend, a pool of `std::thread` workers inside the core that needs no runtime library (gcc-toolset's libgomp cannot be linked statically, which kept them SEQ before), and so are the macOS wheels from v24.0.0. The macOS wheels up to then were meant to use Homebrew's libomp, but their listing shows none and no call into it: CMake does not find the keg-only library, so they were built SEQ. Windows wheels use MSVC's OpenMP. Each wheel's test asserts the backend it was built with. `MESHIOPLUSPLUS_NUM_THREADS` (else `OMP_NUM_THREADS`) sets the THREADS pool's size.

The base wheel is licensed `MIT AND MPL-2.0` (Eigen); the add-on wheels are as the table says, as [`LICENSE-BINARIES.md`](https://github.com/loumalouomega/meshioplusplus/blob/master/LICENSE-BINARIES.md) states. Each wheel ships `LICENSE`, `LICENSE-BINARIES.md` and `THIRD_PARTY_NOTICES.md` in its `.dist-info/licenses` directory, and the add-on adds the OpenCASCADE licence texts. Because each add-on keeps its LGPL library as shared objects, a recipient can replace the library without rebuilding anything.

`meshioplusplus.get_cmake_dir()` returns the directory of the CMake package the base wheel ships, so an extension built against it finds the shared core with `find_package(meshioplusplus CONFIG)`; that is how the add-on is built.

### Verifying release provenance and SBOMs

Release wheels, sdists, CLI archives and WebAssembly tarballs publish GitHub build-provenance attestations (`actions/attest-build-provenance`) and CycloneDX 1.5 SBOMs (`tools/gen_sbom.py`, checked against the CycloneDX schema). From v24.0.0 `SHA256SUMS.txt`, itself attested, lists the digest of every command-line, desktop and Octave package of a release: `sha256sum --check --ignore-missing SHA256SUMS.txt`. Verify any downloaded artifact with the GitHub CLI:

```
gh attestation verify <downloaded-artifact> --repo loumalouomega/meshioplusplus
```

The wheels and the sdist on PyPI also carry [PEP 740](https://peps.python.org/pep-0740/) attestations, which PyPI makes and serves for every file published through Trusted Publishing. [`pypi-attestations`](https://pypi.org/project/pypi-attestations/) checks that a file came from this repository's release workflow:

```
pip install pypi-attestations
pypi-attestations verify pypi --repository https://github.com/loumalouomega/meshioplusplus \
    pypi:meshioplusplus-<version>.tar.gz
```

Name any file of the release after `pypi:`, as PyPI lists it, or give its full `https://files.pythonhosted.org/...` address. The tool's authors do not promise a stable command line, so check `pypi-attestations verify pypi --help` if the command is refused.

## Container images

From v24.0.0 each release publishes two images to the GitHub container registry, for x86-64 and arm64, with build provenance attested:

| Image | Holds |
|---|---|
| `ghcr.io/loumalouomega/meshioplusplus` | the command line and the Python package with `[all]` and the four add-ons, for pipelines and clusters |
| `ghcr.io/loumalouomega/meshioplusplus-mcp` | the [MCP server](./mcp.md#in-a-container) |

```bash
docker run --rm -v "$PWD:/data" ghcr.io/loumalouomega/meshioplusplus:latest convert part.msh part.vtu
apptainer run docker://ghcr.io/loumalouomega/meshioplusplus:latest info part.vtu
```

The working directory is `/data` and the user is unprivileged (uid 1000); add `--user "$(id -u):$(id -g)"` so that what it writes is yours. `--entrypoint python` gives the interpreter. The first image contains the LGPL libraries of the add-ons, under the terms their wheels state. Both are targets of one [`Dockerfile`](https://github.com/loumalouomega/meshioplusplus/blob/master/Dockerfile), which also builds them from wheels of your own.

## Spack

meshio++ is also packaged for [Spack](https://spack.io), upstream in [`spack/spack-packages`](https://github.com/spack/spack-packages) ([PR #5624](https://github.com/spack/spack-packages/pull/5624)) — no local checkout of this repo needed:

```
spack install py-meshioplusplus +hdf5 +netcdf +zlib
```

This is `py-meshioplusplus` (a `PythonPackage`), the Python bindings — the Spack counterpart of `pip install meshioplusplus[all]`, built via scikit-build-core against a Spack-provided `hdf5`/`netcdf-c`/`zlib-api`, with the matching `py-h5py`/`py-netcdf4`/`py-zstandard`/`py-lz4` fallbacks pulled in per variant. A separate `meshioplusplus` package (`CMakePackage`) builds the standalone C API / Fortran module instead, for HPC codes with no Python involved — see [C API → Package managers](c_api.md#package-managers-conan-vcpkg-spack). Both take the same `+hdf5`/`+netcdf`/`+zlib`/`+zstd`/`+lz4`/`+bzip2`/`+kahip`/`+cgnslib`/`+adios2` variants (all named identically to the Conan options / vcpkg features), and both `conflicts` below GCC 10 (meshio++ needs a C++20 toolchain). The recipes live upstream rather than in this repo, so a new meshio++ release is spack-installable only once someone bumps them: that bump is part of the release checklist in [AGENTS.md](https://github.com/loumalouomega/meshioplusplus/blob/master/AGENTS.md#version-bumps) (after the tag, `spack checksum` and one `version(...)` line per recipe). Until it lands, pin the last version the recipes carry — they trail the tags by design, not by accident.

## Nix

```
nix run github:loumalouomega/meshioplusplus -- info mesh.vtu
```

The flake's two packages and the development shell are described in [Packaging](./packaging.md#nix), with the files written for the other package managers.

## Development install

```
git clone https://github.com/loumalouomega/meshioplusplus.git
cd meshioplusplus
pip install -e ".[all]"
```

Run the test suite with:

```
pytest tests/python/
```

or via tox (tests against Python 3.11 and 3.15):

```
tox
```

## Building from source (C++ core)

meshio++'s core is C++20 (minimum tested compilers: **GCC 11+**, **Clang 16+**, **Apple Clang 15+**, and **MSVC 2022+**; enforced by the `compiler-matrix` CI job), built through scikit-build-core + CMake when you `pip install` from source. The optional native paths (HDF5, netCDF, and zlib, which the wheels vendor instead) are auto-detected; the CMake options can be passed through `CMAKE_ARGS`:

```
CMAKE_ARGS="-DMESHIOPLUSPLUS_WITH_HDF5=ON -DMESHIOPLUSPLUS_WITH_NETCDF=ON -DMESHIOPLUSPLUS_WITH_ZLIB=ON" \
  pip install --no-build-isolation -e .
```

`-DMESHIOPLUSPLUS_ENABLE_LTO=ON` builds every target with link-time optimisation: the native CLI is about a third smaller, the output is unchanged, and the speed moves both ways by operation ([benchmarks](./benchmarks.md#link-time-optimisation)), so it is off by default.

`-DMESHIOPLUSPLUS_PGO=GENERATE` builds an instrumented tree (GCC or Clang); run a training workload (`meshioplusplus_bench_ops --tier M` is the one measured), then reconfigure the **same build directory** with `-DMESHIOPLUSPLUS_PGO=USE` and build again (with Clang, merge the raw profiles first: `llvm-profdata merge -o <dir>/merged.profdata <dir>/*.profraw`; `MESHIOPLUSPLUS_PGO_DIR` sets the directory). The output is unchanged, but the speed does not improve where time is spent ([benchmarks](./benchmarks.md#profile-guided-optimisation)), so it is off by default and the release builds do not use it.

Off by default and never auto-enabled: `-DMESHIOPLUSPLUS_WITH_ZSTD=ON` / `_LZ4=ON` add the VTK XML codecs of [compression codecs](codecs.md), and `-DMESHIOPLUSPLUS_WITH_BZIP2=ON` (v16.12.0; libbz2 through CMake's `FindBZip2`) lets the core read and write [libMesh](formats/libmesh.md)'s `.bz2` meshes, which otherwise go through Python's `bz2` (`_core.__has_bzip2__` reports it; Conan `with_bzip2`, vcpkg feature `bzip2`).

Two read-only formats need a library meshio++ never builds by default (v16.13.0). `-DMESHIOPLUSPLUS_WITH_ADIOS2=ON` links ADIOS2 (its own CMake config, `adios2::cxx` — `adios2::cxx11` before ADIOS2 2.9; set `ADIOS2_DIR` if it is not found) so the core reads [DOLFINx VTX](formats/vtx.md) `.bp` directories; without it they go through the `adios2` Python package (`pip install meshioplusplus[adios2]`); `_core.__has_adios2__` reports it (Conan `with_adios2`, bring-your-own; vcpkg feature `adios2`). `-DMESHIOPLUSPLUS_WITH_TECIO=ON -DTECIO_ROOT=<dir>` links a TecIO you already have (`<dir>` holding `TECIO.h` and `libtecio`) so the core reads [Tecplot SZL](formats/szplt.md) `.szplt` files; without it they go through a shared TecIO named by `MESHIOPLUSPLUS_TECIO_LIBRARY`; `_core.__has_tecio__` reports it (Conan `with_tecio`, bring-your-own). `build/configure.sh` takes `--with-adios2`, `--with-tecio <dir>` and `--with-bzip2`. The release wheels carry neither library.

OpenCASCADE is on by default (`MESHIOPLUSPLUS_WITH_OCCT=ON`, auto-detected like HDF5): a build links an OpenCASCADE 7.6 or later it finds through its own CMake config (`OpenCASCADE_ROOT`, `OpenCASCADE_DIR`), so [`fit_cad`](fit_cad.md) builds trimmed, sewn and checked CAD faces and STEP/IGES read. On Ubuntu `apt-get install libocct-foundation-dev libocct-modeling-data-dev libocct-modeling-algorithms-dev libocct-data-exchange-dev libtbb-dev` gives a shared one; `build/build-occt.sh PREFIX` builds the pinned 7.6.3 static, as the PyPI wheels and the release CLI binaries link it. `-DMESHIOPLUSPLUS_REQUIRE_OCCT=ON` makes a missing kernel a configure error, and `--without-occt` (`-DMESHIOPLUSPLUS_WITH_OCCT=OFF`) leaves it out; without it `fit_cad` falls back to its kernel-free native backend with a warning and STEP/IGES reading raises naming the flag. OpenCASCADE is LGPL-2.1 with the OCCT exception: the published binaries carry it statically under [`THIRD_PARTY_NOTICES.md`](https://github.com/loumalouomega/meshioplusplus/blob/master/THIRD_PARTY_NOTICES.md). `_core.__has_occt__` reports it (Conan `with_occt`, on by default and auto-detected; vcpkg feature `occt`, a default feature).


The [MMG backend](mmg.md) is off by default in a source build and is the `meshioplusplus-mmg` wheel on PyPI (without ELAS): `-DMESHIOPLUSPLUS_WITH_MMG=ON -Dmmg_DIR=<prefix>/lib/cmake/mmg` (`build/configure.sh --with-mmg --mmg-root <prefix>`) links a shared MMG install, which `build/build-mmg.sh <prefix>` builds (MMG 5.8.0; `--with-elas` adds ELAS for `move`, which makes the build GPL-3.0). MMG is LGPL-3.0; see its [licence section](mmg.md#licence). Put `<prefix>/lib` on `LD_LIBRARY_PATH` when importing a Python build, whose RPATH scikit-build-core strips.
For development, `-DMESHIOPLUSPLUS_SANITIZE="address;undefined"` (`build/configure.sh --sanitize address,undefined`, GCC or Clang) builds the core, the C API and the tests with the sanitizers, and `-DMESHIOPLUSPLUS_BUILD_FUZZERS=ON` (`--fuzzers`, Clang) the libFuzzer reader target; both refuse the Python extension and configure a separate `-san` tree ([fuzzing and sanitizers](fuzzing.md)).

### Standalone C++ build

For using the C++ library directly (without Python), two configure scripts live in `build/`:

```
./build/configure.sh --backend OPENMP --tests --build     # Linux/macOS
build\configure.bat --backend STL --tests --build         # Windows
```

They create a CMake tree under `build/cpp-<build-type>` and print the follow-up build/ctest commands.

`CMakePresets.json` names the usual configurations, and the CI jobs use the same ones: `cmake --list-presets` lists them, `cmake --preset tests-seq && cmake --build --preset tests-seq` builds one, and `./build/configure.sh --preset NAME` does the same. `tests-minimal` is the build with no optional library, `sanitize`, `tsan` and `msan` the checked ones, and `kahip`, `providers`, `mmg`, `occt` and the like add one library each. A library outside the system prefix still needs its path, e.g. `cmake --preset kahip -DKAHIP_ROOT=<prefix>`.

### Mesh backends

Standalone C++ builds can swap the in-memory mesh structure itself with `--mesh-backend` (CMake: `MESHIOPLUSPLUS_MESH_BACKEND`):

```
./build/configure.sh --mesh-backend NATIVE --tests --build   # fastest pure-C++ structure
./build/configure.sh --mesh-backend KRATOS --tests --build   # Kratos-style ModelPart
```

- `MESHIO` (default) — mirrors the Python `meshio.Mesh`; **required** when the pybind11 extension is built (PyPI wheels always use it).
- `NATIVE` — canonical Float64/Int64 storage, `CellType` enum, CSR ragged blocks; the WebAssembly build uses it.
- `KRATOS` — a Kratos-Multiphysics-style `ModelPart` behind the same API, with a header-only bridge to the real `Kratos::ModelPart`.

All formats work identically under every backend. See [C++ mesh backends](cpp_backends.md) for the full story.

### Parallelism

The C++ core parallelizes its hot loops through a compile-time-selected backend (`meshioplusplus::parallel_for`):

```
-DMESHIOPLUSPLUS_PARALLEL_BACKEND=AUTO     # default: OpenMP, else STL(+TBB), else SEQ
-DMESHIOPLUSPLUS_PARALLEL_BACKEND=STL      # C++17 parallel algorithms
-DMESHIOPLUSPLUS_PARALLEL_BACKEND=OPENMP
-DMESHIOPLUSPLUS_PARALLEL_BACKEND=TBB
-DMESHIOPLUSPLUS_PARALLEL_BACKEND=KOKKOS   # Kokkos host execution space (bring-your-own)
-DMESHIOPLUSPLUS_PARALLEL_BACKEND=THREADS  # a std::thread pool in the core (what the Linux and macOS wheels build)
-DMESHIOPLUSPLUS_PARALLEL_BACKEND=SEQ      # sequential
```

Notes:

- `AUTO` (the default) prefers OpenMP because it is the portable choice — libgomp on manylinux (the Linux and macOS wheels are built THREADS instead), built into MSVC, libomp on macOS when CMake finds it (Homebrew's is keg-only: pass `-DOpenMP_ROOT=$(brew --prefix libomp)`) — and needs no TBB. It falls back to the STL backend, then to sequential.
- With GCC/libstdc++ the STL backend requires TBB (`apt install libtbb-dev`); when TBB is unusable, CMake warns and falls back to the sequential backend. This is why `AUTO` does not pick STL first: without TBB it runs sequentially.
- `_core.__parallel_backend__` reports the backend actually compiled in.
- MSVC's STL backend needs nothing extra; Apple's libc++ has no parallel STL (use `THREADS`, or OpenMP via `brew install libomp`).
- `KOKKOS` is bring-your-own, like KaHIP: it is never picked by `AUTO`, and CMake locates an installed [Kokkos](https://kokkos.org) via `find_package(Kokkos CONFIG)` — point `Kokkos_DIR` (or `CMAKE_PREFIX_PATH`) at the install prefix. It runs on Kokkos's **host** execution space deliberately: meshio++'s loop bodies work on host memory, so device (CUDA/HIP/SYCL) dispatch is not meaningful here — GPU data movement is what the [DLPack/CuPy handoff](gpu.md) is for. meshio++ initializes Kokkos lazily only if the embedding application hasn't already done so (apps wanting full lifecycle control should call `Kokkos::initialize()` before their first meshio++ call). Not available under Emscripten.
- `THREADS` is a pool of `std::thread` workers inside the core library (`src/cpp/src/parallel_threads.cpp`): it needs nothing beyond the C++ standard library, so it links statically where libgomp cannot, which is why the Linux and macOS wheels build it. It is never picked by `AUTO`. The pool is created on first use and sized from `MESHIOPLUSPLUS_NUM_THREADS`, else `OMP_NUM_THREADS`, else the hardware; a loop run inside a parallel loop, or from a second thread while the pool is busy, runs on its calling thread; the child of a `fork()` builds its own pool. Results are the same at every thread count, as on every backend. Not available under Emscripten.
- The design is open to new backends (HPX, …): one CMake branch plus one `#elif` block in `src/cpp/include/meshioplusplus/parallel.hpp`.

### Logging

The C++ core logs through `std::format`-based helpers with source locations. Control verbosity with the `MESHIOPLUSPLUS_LOG_LEVEL` environment variable: `debug`, `info`, `warn` (default), `error`, or `off`.

The Python layer logs through the standard `logging` module under the logger name `meshioplusplus`. It never prints to stdout, so a CLI pipeline's output stays clean. At `DEBUG` it reports every ambiguous-extension candidate that declined a file and every C++ fast path that fell back to its Python twin; at `WARNING` it reports a fast path that failed unexpectedly. Set `MESHIOPLUSPLUS_STRICT_CORE=1` to turn every such fallback into an error instead; see [when the native path declines](./formats.md#when-the-native-path-declines).

### JavaScript / WebAssembly

The same C++ core also compiles to WebAssembly for use in the browser or Node.js, published as [`@meshioplusplus/wasm`](https://www.npmjs.com/package/@meshioplusplus/wasm) (`npm install @meshioplusplus/wasm`). Building it from source needs the [Emscripten SDK](https://emscripten.org/docs/getting_started/downloads.html) instead of a native compiler:

```sh
./build/configure-wasm.sh --build
node tests/wasm/smoke.mjs
```

See [WebAssembly / JavaScript](./wasm.md) for the full usage guide, the supported-format list (the HDF5- and netCDF-backed formats included since v8.0.0), and known limitations.

## Plugins for the native CLI and the C API

The release CLI binaries, the C API library and Python can load the same providers as shared libraries, on every platform. Each release has Netgen, MMG and the Polyscope viewer ready for the CLI in `meshioplusplus-cli-plugins-<version>-<platform>` ([provider plugins](./cli.md#provider-plugins)), and `-DMESHIOPLUSPLUS_BUILD_PLUGINS=ON` builds `meshioplusplus_plugin_<name>` for each of OpenCASCADE, Netgen, MMG, METIS, Scotch, PROJ, Manifold, OpenVDB and Polyscope that is found. `MESHIOPLUSPLUS_PLUGIN_PATH` (libraries and directories, separated by `:`, or `;` on Windows) names where a run loads them from; it is read once, when the first backend is asked for, and `mio_load_plugins` loads explicitly. A plugin never replaces a backend the build already has. All but OpenCASCADE's speak a [C contract](./c_plugins.md), so they work with a host of any compiler and release; that one must match its host's. `meshioplusplus --version` lists which backends the run has.
