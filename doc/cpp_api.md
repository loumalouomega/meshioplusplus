# C++ API

The full C++ core — `Mesh`, the [format registry](/formats), all [mesh operations](/architecture#the-operations-layer) and [data operations](/data_operations), and the header-only [Kratos bridge](/cpp_backends#kratos) — installs as a normal CMake package with exported targets. It is the right entry point for a C++ consumer that wants more than the flat [C API](/c_api) can express: real `Mesh` objects, the operations layer, and `meshioplusplus::ModelPart`, none of which cross a C ABI.

::: tip Which API do I want?
Use the [C API](/c_api) if you are writing C or Fortran, want a stable ABI, or want the smallest possible dependency surface. Use this one if you are writing C++ and want the library's real types and operations.
:::

## Building and installing

Off by default, so `pip install .` and the wheels pay nothing for it. From the repo, the configure helper is the short spelling:

```sh
build/configure.sh --install-cpp --c-api --build    # --c-api optional: both APIs in one prefix
cmake --install build/cpp-release --prefix /opt/meshioplusplus
```

(`--cpp-backends MESHIO,KRATOS` trims the backend set; `configure.bat` takes the same flags on Windows, with a multi-entry list quoted). Or drive CMake directly:

```sh
cmake -S . -B build \
  -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF \
  -DMESHIOPLUSPLUS_INSTALL_CPP=ON \
  -DMESHIOPLUSPLUS_BUILD_C_API=ON      # optional: both APIs in one prefix
cmake --build build
cmake --install build --prefix /opt/meshioplusplus
```

which lays out:

```
include/meshioplusplus/           # the whole public header tree
  mesh.hpp  registry.hpp  kratos_bridge.hpp  export.hpp  ...
  backends/  detail/  formats/  operations/
  meshioplusplus.h                # the C header, when BUILD_C_API=ON
lib/libmeshioplusplus_core_meshio.{a,so}
lib/libmeshioplusplus_core_native.{a,so}
lib/libmeshioplusplus_core_kratos.{a,so}
lib/libmeshioplusplus.so          # the C API, when BUILD_C_API=ON
lib/cmake/meshioplusplus/         # find_package(meshioplusplus)
lib/pkgconfig/meshioplusplus-cxx.pc
bin/meshioplusplus                # the CLI, when BUILD_CLI=ON
```

`detail/` is installed on purpose: the public headers include it transitively, so an install without it does not compile.

## Consuming it

```cmake
find_package(meshioplusplus 16.0 CONFIG REQUIRED COMPONENTS CXX)
target_link_libraries(my_solver PRIVATE meshioplusplus::core)
```

```cpp
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/operations/partition.hpp"

auto mesh  = meshioplusplus::registry_read("bracket.msh", "", {});
auto parts = meshioplusplus::partition(mesh, {.mNParts = 8});
```

The two components are independent, and one `find_package` serves both:

| Component | Targets | Needs |
| --- | --- | --- |
| `CXX` | `meshioplusplus::core`, `::core_meshio`, `::core_native`, `::core_kratos` | `MESHIOPLUSPLUS_INSTALL_CPP=ON` |
| `C` | `meshioplusplus::meshioplusplus` | `MESHIOPLUSPLUS_BUILD_C_API=ON` |
| `Fortran` | `meshioplusplus::meshioplusplus_fortran` | `MESHIOPLUSPLUS_BUILD_FORTRAN=ON` |

Asking for a component the install does not carry fails at `find_package` time rather than at the link, so a misconfigured prefix is caught immediately.

`meshioplusplus/meshioplusplus_all.hpp` includes every public header at once, for a quick program.

## `import meshioplusplus;`

Since v24.0.0 the package can carry a C++20 named module beside the headers:

```sh
cmake -G Ninja -S . -B build -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF \
  -DMESHIOPLUSPLUS_INSTALL_CPP=ON -DMESHIOPLUSPLUS_BUILD_MODULE=ON
cmake --build build && cmake --install build --prefix /opt/meshioplusplus
```

```cpp
#include <string>   // the standard library's headers first
import meshioplusplus;

int main() {
    namespace mio = meshioplusplus;
    const mio::Mesh mesh = mio::registry_read("bracket.vtu", "", {});
    mio::registry_write_ex("bracket.msh", mio::clean(mesh).mMesh, "gmsh", {});
}
```

Nothing changes in the consumer's `CMakeLists.txt` but `cmake_minimum_required(VERSION 3.28)` and the dialect (below): linking `meshioplusplus::core` brings the module, and the package says `MESHIOPLUSPLUS_WITH_MODULE`. The preset `cpp-module` configures such a build.

* **It needs** CMake 3.28, Ninja 1.11, and a compiler that scans for modules: GCC 14, Clang 16 (with `clang-scan-deps`, which Debian and Ubuntu put in `clang-tools-<N>`) or MSVC 19.34. Visual Studio's own generator cannot build the module of an installed package, so use Ninja there too.
* **It is the same library.** The module wraps the headers: their declarations stay in the global module and are exported by name, so the symbols and the [ABI](/abi) are the headers', one translation unit can import what another includes, and the library needs no separate build. Your build compiles the interface, `include/meshioplusplus/modules/meshioplusplus.cppm`, with your compiler and flags; it need not be the compiler that built the library, as long as both use the same standard library.
* **What it exports:** every public name outside `detail::`. Macros do not cross an import, so include `version.hpp` or `abi_version.hpp` for theirs, and a name of `detail::` needs its header. `tools/gen_cpp_module.py` writes the module and `meshioplusplus_all.hpp` from the headers, and CI fails when either is out of date.
* **What it gains:** every public name for the price of a few headers. Compiling the [example consumer](https://github.com/loumalouomega/meshioplusplus/tree/master/tests/consumer_module) without optimization took 1.2 s with GCC 14 and 0.7 s with Clang 18 with the import, 2.5 s with either with `meshioplusplus_all.hpp`, and 1.0 to 1.1 s with only the five headers it needs; the interface itself is compiled once per build tree, in 4.7 s and 3.1 s. A unit that includes only what it uses gains little with GCC.
* **The same dialect on both sides.** The interface is compiled as standard C++20, so set `CMAKE_CXX_EXTENSIONS OFF` (and `CMAKE_CXX_STANDARD 20`): CMake's default, `gnu++20`, cannot import it, and the compilers say so in terms of the standard library (`conflicting global module declaration`) or of a precompiled file.

## Errors as values

`meshioplusplus/result.hpp` adds non-throwing twins of the registry's entry points, for a caller who branches on failure (above all on "this file is not this format") and would otherwise catch an exception per probe. The throwing functions are unchanged.

```cpp
#include "meshioplusplus/result.hpp"

meshioplusplus::Result<meshioplusplus::Mesh> r = meshioplusplus::try_read("part.vtu");
if (!r) {
    const meshioplusplus::Error& e = r.error();
    std::cerr << e.mFormat << ": " << e.Message() << "\n";  // e.mCode, e.mLine
    return;
}
meshioplusplus::Mesh mesh = std::move(r).value();
```

| Function | Twin of | Failure codes |
| --- | --- | --- |
| `try_read(path, options = {})` | `registry_read` with the format from the extension, then from the content (as `mio_read`) | `Read` (an unknown extension included), `InvalidArgument` (an empty path), `Unsupported`, `Cancelled`, `Internal` |
| `try_read_as(path, format, options = {})` | `registry_read(path, format, options)`; an empty format resolves as `try_read` | as above; an unknown or compiled-out format is `Read`, naming the library |
| `try_write(path, mesh, format = "", options = {})` | `registry_write_ex` | `Write`, `NotFound` (no writer for the format), `Unsupported`, `Cancelled`, `Internal` |
| `try_sniff(path)` | `sniff_format` | `NotFound` when no signature matches |

All four are `noexcept`. `Result<T>` is the project's own type, not `std::expected` (the library's floor is C++20), with `std::expected`'s spelling: `has_value()`, `explicit operator bool`, `value()`, `error()`, `value_or()`, `operator*` and `operator->`; `Result<void>` is what `try_write` returns. `value()` on an error throws the exception the error stands for (`throw_error`: `ReadError` for `Read`, `WriteError` for `Write`, `Unsupported`, `CancelledError`, otherwise `std::runtime_error`), so the throwing behaviour is one call away. `Error` holds `mCode` (an `ErrorCode` whose values are the C API's `mio_status` codes, one to one), `mFormat` (the format the call resolved to, empty when it failed before one was known), `mMessage` and `mLine`: the 1-based line the message names (`line <n>`, as the line-oriented readers write it) or -1, since readers do not report positions structurally. `error_from_exception(std::current_exception(), format)` converts any in-flight exception the same way, and the C API's exception guard is built on it, so the codes cannot drift between the two. `tests/cpp/test_result.cpp` feeds 64 random bytes to every registered reader through `try_read_as`: no exception escapes, and no reader makes a mesh of them. Most refuse with an `Error` naming their format; the keyword-driven text formats that skip records they do not know (Abaqus, FLAC3D, LS-DYNA, MFF, OBJ, PERMAS, Radioss, SU2, UNV) return an empty mesh instead, as they do for any file with no record they recognise. The CI sanitizer job runs it under ASan and UBSan.

## Views and user meshes

`meshioplusplus/mesh_view.hpp` is header-only. `MeshView(mesh)` reads a mesh through the uniform API without copying: `Points()` is a `Strided2D<double>` over the mesh's own point array (`Rows()`, `Cols()`, `operator()(i, j)`, `Row(i)` as a `std::span`, `Flat()`, and `AsMdspan()` where the standard library has `std::mdspan`), `Block(i)` or `Blocks()` give one `CellBlockView` per block (`Type()`, `TypeId()`, `NumCells()`, `NodesPerCell()`, `Conn<std::int64_t>()` as a `Strided2D`, and `Row(c)`/`NumFaces(c)`/`Face(c, f)` for ragged polygons and polyhedra), and `PointData(name)`, `CellData(name, block)` and `FieldData(name)` return an `ArrayView` (`Dtype()`, `Shape()`, `Is<T>()`, `As<T>()`). Asking for another element type than the array holds (`PointsAs<float>()` on a Float64 array) throws `Unsupported` naming both. A view is valid until the mesh is mutated, the rule of the C API's borrowed getters.

```cpp
#include "meshioplusplus/mesh_view.hpp"

const meshioplusplus::MeshView view(mesh);
const auto xyz = view.Points();                  // no copy
for (const auto block : view.Blocks()) {
    const auto conn = block.Conn<std::int64_t>();
    for (std::size_t c = 0; c < conn.Rows(); ++c)
        for (std::int64_t node : conn.Row(c))
            assemble(xyz(node, 0), xyz(node, 1), xyz(node, 2));
}
```

`MeshLike` is the concept an application's own mesh class meets to be written without being converted to a `Mesh` first: `NumPoints()`, `PointDim()`, `PointsData()` (a row-major `const double*`), `NumCellBlocks()`, and per block `CellBlockType(i)` (a meshio cell type name), `NumCells(i)`, `NodesPerCell(i)` and `ConnectivityData(i)` (a row-major `const std::int64_t*`). `meshioplusplus::write(path, userMesh, format = "", options = {})` then writes it through `registry_write_ex`, so no format code knows about the type; `MeshView` is `MeshLike` too, and `mesh_from_mesh_like(userMesh)` gives the `Mesh` the write uses. On the MESHIO backend that mesh's arrays are views of the user's buffers, so nothing is copied; NATIVE and KRATOS canonicalize their storage and copy once. A `Mesh` itself is deliberately not `MeshLike`: it is written with `registry_write_ex`. Fixed-size cells only: ragged blocks need a `Mesh`.

`meshioplusplus/conduit_blueprint.hpp`, also header-only, is built on these views: `to_blueprint(mesh, node)` and `from_blueprint(node)` convert to and from a Conduit Mesh Blueprint `conduit::Node` for an application that links Conduit itself (see [interop](/interop#in-c)).

`meshioplusplus/arrow_c_data.hpp` exports points, connectivity and data arrays through the [Arrow C Data Interface](/interop#arrow-c-data) without linking Arrow. The `ArrowOwner` given to an export, a `std::shared_ptr<const void>`, keeps the buffers alive until the consumer releases the array: `export_ndarray_to_arrow(p_mesh->Points(), p_mesh, &schema, &array)` for a mesh held by a `std::shared_ptr`.

## Mesh backends in one prefix

`meshioplusplus::Mesh` is [selected at compile time](/cpp_backends), so a library built for one backend cannot be linked by a translation unit compiled for another — the two disagree about the layout of nearly every argument. Rather than force each consumer to build its own private install, one prefix ships **all three backends side by side**:

```cmake
target_link_libraries(my_solver PRIVATE meshioplusplus::core_kratos)   # Kratos-shaped ModelPart
target_link_libraries(my_tool   PRIVATE meshioplusplus::core_native)   # fastest pure-C++ storage
```

`meshioplusplus::core` is an alias for whichever backend the build treated as its default (`MESHIOPLUSPLUS_MESH_BACKEND`, `MESHIO` unless set). Trim the set to save build time — each backend is a full, independent compile of the core:

```sh
cmake -S . -B build -DMESHIOPLUSPLUS_INSTALL_CPP=ON \
  -DMESHIOPLUSPLUS_INSTALL_CPP_BACKENDS="MESHIO;KRATOS"
```

Each variant carries its own `MESHIOPLUSPLUS_MESH_BACKEND_*` macro in `INTERFACE_COMPILE_DEFINITIONS`, so linking `meshioplusplus::core_kratos` compiles *your* sources with `MESHIOPLUSPLUS_MESH_BACKEND_KRATOS` whether you ask for it or not. You cannot get this wrong through CMake.

Two guards catch the cases CMake cannot:

* defining more than one backend macro is a **compile** error (`mesh.hpp`);
* defining none — so `mesh.hpp` silently assumes `MESHIO` — while linking a `NATIVE`/`KRATOS` build is a **link** error naming the backend it expected (`detail/mesh_backend_check.hpp`). This is what protects a pkg-config or hand-written-makefile consumer, which gets the include path but not the definitions. Define `MESHIOPLUSPLUS_NO_BACKEND_LINK_CHECK` to opt out.

On GNU/Clang this is an undefined reference to `mesh_backend_is_<backend>`; on MSVC it is a `/FAILIFMISMATCH` error naming both values. **MSVC plus a *shared* meshio++ is a documented gap** — the mismatch records are not reliably carried through a DLL's import library, so the check is absent there. Static MSVC builds and every GNU/Clang configuration are covered, and CI proves it by compiling a TU without the definitions and requiring the link to fail (`tests/consumer/no_backend_macro.cpp`).

This guard was **inert before v9.2.0**: it relies on an `inline` variable that nothing reads, and such a variable is emitted lazily, so no reference ever reached the object file. If you are on v9.1.0 or earlier, do not rely on it.

## The Kratos bridge

`kratos_bridge.hpp` is header-only and has **no Kratos dependency at all** — it is templated on the consumer's own model-part type via a `bridge_traits` customization point, defaulting to meshio++'s own `meshioplusplus::ModelPart`. It is unreachable through the C ABI (which cannot hand out a `ModelPart`), which is a large part of why this install exists.

```cpp
#include "meshioplusplus/kratos_bridge.hpp"

Kratos::ModelPart& dest = model.CreateModelPart("Imported");
meshioplusplus::to_model_part(source, dest, [&](std::size_t id) -> auto& {
    return dest.GetProperties(id);
});
```

See [mesh backends](/cpp_backends) for `KratosMesh` and the `ModelPart` materialization rules.

## Static, shared and symbol visibility

`BUILD_SHARED_LIBS` picks the library kind, as usual. The C++ libraries are built `-fvisibility=hidden` (`VISIBILITY_INLINES_HIDDEN` too) and the public surface is annotated with `MESHIOPLUSPLUS_API` (`export.hpp`), which also drives `__declspec(dllexport/dllimport)` on Windows — so a shared build exports its documented API and nothing else, on every platform.

`SOVERSION` tracks [`MESHIOPLUSPLUS_ABI_VERSION`](/abi) (21), so the SONAME becomes `libmeshioplusplus_core_<backend>.so.21` and the dynamic linker refuses an incompatible library on its own. This is unlike the C API, whose `libmeshioplusplus` keeps a flat `SOVERSION 0` — its contract is append-only option structs and pin-the-major instead, since no C consumer compiles a header that defines a layout. Pin the ABI version (or the exact release) for `COMPONENTS CXX` as below.

## Dependencies

Unlike the C API — whose HDF5/netCDF/zlib are private to its shared object and resolved by the dynamic linker — the C++ targets propagate their dependencies, because you compile the real headers and, in a static build, link the real dependency graph. The generated config issues the matching `find_dependency()` calls (`ZLIB`, `zstd`, `lz4`, `LibLZMA`, `BZip2`, `ADIOS2`, `Threads` (with TecIO), `OpenCASCADE`, `KaHIP`, `HDF5` and `MPI` (both need C enabled), `netCDF`, and `OpenMP`, `TBB` or `Kokkos` for the parallel backend, each only when its option is on) and installs `FindKaHIP.cmake` beside itself so a KaHIP build resolves for a consumer with no copy of its own.

HDF5 and MPI reach you as the imported targets `HDF5::HDF5` / `MPI::MPI_C`, so no absolute library path is baked into `meshioplusplusTargets.cmake` and the prefix can be moved to a machine whose HDF5 lives somewhere else. The price is that both Find modules need the **C language enabled**, which a C++-only project otherwise has no reason to do:

```cmake
project(my_solver LANGUAGES CXX C)   # or enable_language(C) before find_package
```

An HDF5-enabled install says exactly that, by name, if you forget.

The config also exports what the build actually compiled in, for consumers that want to branch:

```cmake
if(MESHIOPLUSPLUS_WITH_HDF5)  # ...also _NETCDF, _ZLIB, _ZSTD, _LZ4, _KAHIP, _EIGEN
  # XDMF/MED/CGNS are available
endif()
message(STATUS "backends: ${MESHIOPLUSPLUS_MESH_BACKENDS}")
```

## pkg-config

For build systems that do not use CMake:

```sh
g++ my_solver.cpp $(pkg-config --cflags --libs meshioplusplus-cxx) -o my_solver
```

`meshioplusplus-cxx.pc` is deliberately **separate** from the C API's `meshioplusplus.pc`, whose `Cflags` must stay valid for a plain-C compile and so can never carry `-std=c++20` or the backend macro. It covers the default backend only; an install with several exposes the others through CMake alone.

## Package managers

Both self-hosted packaging paths expose the option:

```sh
conan create . -o meshioplusplus/*:with_cxx_api=True \
               -o meshioplusplus/*:cxx_api_backends="MESHIO,KRATOS"

vcpkg install "meshioplusplus[cxx-api,cxx-api-kratos]" \
  --overlay-ports=packages/vcpkg
```

See the [C API's package-manager notes](/c_api#package-managers-conan-vcpkg-spack) for the caveats that apply to both (the `libaec` overlay, and neither package being on ConanCenter or the vcpkg registry yet).

## Providers and plugins

The copyleft backends (OpenCASCADE for STEP, IGES and `fit_cad`; Netgen for `tetrahedralize`; MMG for `adapt`, `discretize_levelset`, `mesh_domain` and `move`) are reached through a run-time registry, `meshioplusplus/providers.hpp`, not a compile-time switch. `CadKernelProvider`, `TetMesherProvider` and `RemesherProvider` each hold a name, a version and `std::function`s; `register_cad_kernel`, `register_tet_mesher` and `register_remesher` install one (replacing any earlier), `cad_kernel()`, `tet_mesher()` and `remesher()` return it (null when none, valid for as long as the caller holds it) and `unregister_*` removes it. A source build compiles its libraries' providers into the core, from `src/cpp/providers/{occt,netgen,mmg}`, and registers them the first time any is asked for; the capability queries (`cad_read_has_occt`, `fit_cad_has_occt`, `tetrahedralize_has_netgen`, `mmg_available`, `mmg_has_elas`, `mmg_index_bits`) ask the registry, and an operation without its provider throws `Unsupported` naming the add-on to install. The Python add-on wheels register theirs on import; a provider and the core must come from the same release. Tetrahedral meshers are also registered by name besides the default (`add_tet_mesher`, `tet_mesher(name)`, `tet_mesher_names()`) and chosen with `TetrahedralizeBackend::Named` and `TetrahedralizeOptions::mProvider`; every native build adds `tetgen`, `gmsh` and `ftetwild` when those programs are installed, run as separate processes (`ftetwild` with `mKeepsBoundary` false: it fits its boundary instead of keeping it) ([external meshers](tetrahedralize.md#external-meshers)). Viewers (`ViewerProvider`: `add_viewer`, `viewer(name)`, `viewer_names()`) are what the native CLI's `view` and `screenshot` draw with; the core has none. Quad remeshers (`QuadRemesherProvider`) are registered by name only (`add_quad_remesher`, `quad_remesher(name)`, `quad_remesher_names()`), `quadriflow` and `instant_meshes` when installed, for [`remesh_quads`](remesh_quads.md).

A host can load providers from shared libraries instead, of two kinds. `load_plugin(path, &error)` loads one library and `load_plugins("a:b")` a `:`-separated (`;` on Windows) list of libraries and directories, which it searches for `meshioplusplus_plugin_*` files; the environment variable `MESHIOPLUSPLUS_PLUGIN_PATH` names the same list and is read once, when the first provider is asked for. A library that cannot be opened or reports an error is skipped with a warning, and one never replaces a provider that is already registered. `-DMESHIOPLUSPLUS_BUILD_PLUGINS=ON` builds a plugin for each library that is found.

- **The C contract** ([`plugin_api.h`](./c_plugins.md)), for every provider but the CAD kernel, on every platform. The plugin exports `mio_plugin_init_v1` and registers structs of C functions; it links nothing of meshio++ and shares no C++ type, exception or runtime with its host, so it also works with a statically linked CLI, another compiler and later releases. This is the one to write a plugin for, and what the Netgen, MMG, METIS, Scotch, PROJ, Manifold, OpenVDB and Polyscope plugins use.
- **The C++ contract**, for the CAD kernel (`meshioplusplus_plugin_occt`), on Linux and macOS. The plugin exports `extern "C" int meshioplusplus_plugin_abi_version(void)`, which must return `MESHIOPLUSPLUS_ABI_VERSION`, and `extern "C" void meshioplusplus_register_plugin(void)`, which calls the `register_*` functions above. It is built without linking the core: its calls resolve from the host, so the native CLI is linked `-rdynamic` and the C API library promotes its symbols to global scope when it loads one. It therefore needs the host's compiler, C++ runtime and release; another ABI version is refused. The release CLI for Linux, whose C++ runtime is static, exports nothing and takes plugins of the C contract only (it has OpenCASCADE built in).

## Embedded MCP server

`meshioplusplus/mcp.hpp` declares `McpServer`, which offers the mesh operations, and functions of your own, as tools an AI agent calls. `HandleMessage` takes one JSON-RPC message and returns the reply, so the transport is yours. See [embedding the server](mcp.md#embedding-the-server).

## Limitations

* The C++ **ABI is unstable**, and moves on its own counter: the variants install as `libmeshioplusplus_core_<backend>.so.<abi>`. Rebuild consumers when [`MESHIOPLUSPLUS_ABI_VERSION`](/abi) changes — not necessarily on every release.
* Building several backends multiplies compile time — each is a full, independent compile of the core. Trim `MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS` to the ones you need.
* An HDF5-enabled install requires **`C` among your project's languages** (above).
* Names under `detail/` are installed (the public headers need them) but are **not** a stable API.
* `KratosMesh::InvalidateBlocks()`'s rebuild cannot recover a SubModelPart's *nesting* (regions are flat) or a region's `mDim`/`mTag`, which a SubModelPart has nowhere to store — see [mesh backends](/cpp_backends).

## Which version am I compiled against?

`<meshioplusplus/version.hpp>` carries the **release** version as preprocessor macros, so you can feature-detect without running CMake:

```cpp
#include <meshioplusplus/version.hpp>

#if MESHIOPLUSPLUS_VERSION_AT_LEAST(9, 5, 0)
    options.mCells = {12, 13};   // selective refinement, new in 9.5.0
#endif
```

`MESHIOPLUSPLUS_VERSION` is the same thing as one ordered integer (`major * 10000 + minor * 100 + patch`), for comparisons the macro cannot express, and `MESHIOPLUSPLUS_VERSION_STRING` is the `"9.6.0"` literal.

Three questions, three mechanisms — they are not interchangeable:

| question | mechanism |
|---|---|
| what did I **compile** against? | `MESHIOPLUSPLUS_VERSION_*` (C: `MIO_VERSION_*`) |
| what am I **running** against? | `mio_version()`, a call into the linked library |
| are my headers **binary-compatible** with it? | `MESHIOPLUSPLUS_ABI_VERSION` + the link-time sentinel |

With a shared library the first two genuinely can differ, which is why both exist: compile against the macros, report `mio_version()`.

## Versioning: what to pin

The two installed components make **different** compatibility promises, and the CMake package's `SameMajorVersion` mode describes only the first.

### `COMPONENTS C` — pin the major

`libmeshioplusplus`, the flat C ABI: `SOVERSION 0`, and the option structs (`mio_read_opts`, `mio_write_opts`, `mio_xdmf_series_opts`) grow only into their `reserved` tails, so a binary compiled against 16.0 headers keeps running against a 16.1 `.so`.

```cmake
find_package(meshioplusplus 16 CONFIG REQUIRED COMPONENTS C)
```

Nothing in the rest of this section applies to it: a C consumer compiles no meshio++ header that defines a type, so header layout cannot reach it.

### `COMPONENTS CXX` — pin the ABI version, or the exact release

`Mesh`, `ModelPart`, `GeometricalEntity` and every `operations/*` options struct are **header-defined**: the consumer compiles them, so the consumer and the library must agree on them exactly. What that does *not* mean is that every release breaks — v9.3.0's entire installed-header delta was one new `inline constexpr` string, which cannot affect anything already compiled.

[**`MESHIOPLUSPLUS_ABI_VERSION`**](/abi) is the thing that actually constrains you. It moves only when a change would break an already-compiled consumer; [`doc/abi.md`](/abi) states the criterion (layout changes and inline-body/ODR changes bump it; purely additive changes do not) and records the history.

```cmake
find_package(meshioplusplus CONFIG REQUIRED COMPONENTS CXX)
if(NOT MESHIOPLUSPLUS_ABI_VERSION EQUAL 26)
  message(FATAL_ERROR
    "this project needs meshio++ ABI 26, found ${MESHIOPLUSPLUS_ABI_VERSION}")
endif()
```

The conservative pin is still fully supported, and is the right choice if you would rather not reason about any of this:

```cmake
find_package(meshioplusplus 23.1.1 EXACT CONFIG REQUIRED COMPONENTS CXX)
```

**All three components are required.** Under `SameMajorVersion`, `EXACT` is a full *string* comparison against the package version, so `9.4 EXACT` does not match an installed `9.5.0` — it fails with "no configuration file … exactly matches requested version". (Through v9.1.0 this page printed the two-component form, which could never succeed.)

For distribution packaging, `EXACT` means an exact `= <full three-component version>` dependency, re-pinned on every release including patch releases — not a range, and not `= 9.4.x`, which `EXACT` cannot express. Depending on the ABI version instead is what lets a package skip the releases that provably cannot affect it.

### If you get it wrong, the build tells you

Both knobs above are advisory — a consumer can ignore them, and a distro can rebuild a library in place under an unchanged version. Two things make a mismatch fail loudly instead of corrupting memory:

- **`SOVERSION` tracks the ABI version.** The C++ variants install as `libmeshioplusplus_core_<backend>.so.<abi>`, so the dynamic linker itself refuses to load an incompatible library into an already-linked binary. (This changed in v9.4.0; it used to be a flat `SOVERSION 0`, which promised nothing and said so.)
- **Every translation unit carries a link-time sentinel.** A TU compiled against headers declaring a different ABI version fails to link with `undefined reference to meshioplusplus::detail::abi_version_is_<N>()` naming the version it expected. `MESHIOPLUSPLUS_NO_ABI_VERSION_CHECK` opts out; MSVC + a shared build is a documented gap, exactly as for the backend guard.

Neither replaces the version pin — they catch the mistake at build time rather than preventing it — and neither can detect a consumer built with a different compiler or standard library, which is equally fatal and outside any library's reach. See [ABI compatibility](/abi) for the whole contract.

The mesh-backend macro rides in `INTERFACE_COMPILE_DEFINITIONS`, so a CMake consumer cannot disagree about the backend by accident; a non-CMake consumer that defines none gets an undefined `mesh_backend_is_<backend>` at link time instead — on MSVC, a `/FAILIFMISMATCH` error naming both backends, except with a shared build, where the check is absent (see the gap noted above). `MESHIOPLUSPLUS_NO_BACKEND_LINK_CHECK` opts out.

## `MESHIOPLUSPLUS_NO_STD_SPAN`

Boost's uBLAS and MSVC's `<span>` both use an internal macro named `_BACKUP_ITERATOR_DEBUG_LEVEL`, so any MSVC translation unit including both fails inside `<span>` itself ([boostorg/ublas#77](https://github.com/boostorg/ublas/issues/77)). Kratos uses uBLAS, so this is a real collision. Three facts about the escape hatch, all of which CI now gates:

- It guards **only** the `<span>` include and the inline `NativeMesh::ConnSpan()` accessor. No member variable is involved, so it is **ABI-neutral**.
- The guard is `#ifndef`, so **a consumer can define it themselves** — `target_compile_definitions(app PRIVATE MESHIOPLUSPLUS_NO_STD_SPAN)` — against *any* prefix, including a distro or Conan build that left the CMake option off. A private meshio++ build is not required.
- A build that sets the CMake option exports it (through `INTERFACE_COMPILE_DEFINITIONS` and `meshioplusplus-cxx.pc`), so consumers of such a prefix inherit the same choice by default.

## Parallelism: meshio++ is serial

There is **no MPI in the library**: no distributed reader or writer, no communicator anywhere in the API, and none planned. `FindMPI` appearing in the generated package config is HDF5's transitive requirement (a parallel HDF5 needs `mpi.h` even for purely serial use of its API), not meshio++'s.

The intended distributed workflow is to decompose and then let each rank handle its own piece: `partition(mesh, {nparts, ghost_layers})` produces exactly the shared-node halo an MPI assembly needs when `mGhostLayers > 0`. All parallelism inside meshio++ is intra-process (`MESHIOPLUSPLUS_PARALLEL_BACKEND`).
