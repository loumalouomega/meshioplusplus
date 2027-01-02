cmake_minimum_required(VERSION 3.15...3.30)

# VERSION must track pyproject.toml's `version`, conanfile.py's `version`,
# packages/vcpkg/meshioplusplus/vcpkg.json's `version`, src/wasm/package.json's
# `version`, the "../wasm" entry in src/viewer/package-lock.json,
# bindings/julia/MeshioPlusPlus/Project.toml's `version` and
# bindings/r/meshioplusplus/DESCRIPTION's `Version:` (bump all eight together
# on a release) -- it feeds mio_version(), the shared-library VERSION
# properties, and the find_package/pkg-config metadata of the C API.
project(
  meshioplusplus_core
  VERSION 23.1.1
  LANGUAGES C CXX
  DESCRIPTION "C++ core for the meshio++ mesh I/O library")

# A split-build add-on (packages/python/meshioplusplus-<name>) builds only its
# provider against the installed base wheel's shared core: see
# cmake/addon_occt.cmake and doc/python_packages_plan.md.
set(MESHIOPLUSPLUS_ADDON "" CACHE STRING "Build only this add-on wheel's extension (occt, netgen, mmg, manifold, openvdb)")
if(MESHIOPLUSPLUS_ADDON)
  if(NOT MESHIOPLUSPLUS_ADDON MATCHES "^(occt|netgen|mmg|manifold|openvdb)$")
    message(FATAL_ERROR "meshio++: unknown MESHIOPLUSPLUS_ADDON '${MESHIOPLUSPLUS_ADDON}' (occt, netgen, mmg, manifold, openvdb)")
  endif()
  include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/addon_${MESHIOPLUSPLUS_ADDON}.cmake)
  return()
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_EXTENSIONS OFF)
# No source here is a C++20 module; CMake would run a dependency scan per source
# with Clang and MSVC all the same (half of the build's steps).
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ---------------------------------------------------------------------------
# The C++ ABI version, PARSED OUT OF THE HEADER rather than duplicated here.
#
# src/cpp/include/meshioplusplus/abi_version.hpp is the single source of truth
# (a header, so a consumer who never runs CMake can read it too), and this is
# the only reader. Keeping a second copy in this file is precisely the drift
# this arrangement exists to prevent: the number is baked into every compiled
# TU by detail/abi_version_check.hpp, so a CMake copy that disagreed would put
# a wrong SOVERSION on a library whose symbols say otherwise.
#
# Unlike PROJECT_VERSION this moves only when the installed headers stop being
# binary-compatible -- see doc/abi.md for the criterion.
# ---------------------------------------------------------------------------
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/include/meshioplusplus/abi_version.hpp"
     _mio_abi_version_line REGEX "^#define[ \t]+MESHIOPLUSPLUS_ABI_VERSION[ \t]+[0-9]+")
if(NOT _mio_abi_version_line MATCHES "MESHIOPLUSPLUS_ABI_VERSION[ \t]+([0-9]+)")
  message(FATAL_ERROR
    "meshio++: could not parse MESHIOPLUSPLUS_ABI_VERSION out of "
    "src/cpp/include/meshioplusplus/abi_version.hpp")
endif()
set(MESHIOPLUSPLUS_ABI_VERSION ${CMAKE_MATCH_1})
unset(_mio_abi_version_line)
message(STATUS "meshio++: C++ ABI version: ${MESHIOPLUSPLUS_ABI_VERSION} "
               "(release ${PROJECT_VERSION})")

# ---------------------------------------------------------------------------
# The RELEASE version is repeated as preprocessor macros in two installed
# headers, so a consumer can feature-detect without running CMake (the
# single-header amalgamation, pkg-config, a hand-written makefile). They are
# hand-written for exactly the reason abi_version.hpp is, and verified here so
# the duplication cannot silently drift: a bump that misses one is a
# configure-time error rather than a wrong answer at run time. The C header's
# MIO_VERSION_* twins are pinned to the C++ ones by a static_assert in
# bindings/c/c_api.cpp.
# ---------------------------------------------------------------------------
function(_mio_check_version_header path prefix)
  foreach(_part MAJOR MINOR PATCH)
    file(STRINGS "${path}" _line REGEX "^#define[ \t]+${prefix}_VERSION_${_part}[ \t]+[0-9]+")
    if(NOT _line MATCHES "${prefix}_VERSION_${_part}[ \t]+([0-9]+)")
      message(FATAL_ERROR "meshio++: could not parse ${prefix}_VERSION_${_part} out of ${path}")
    endif()
    set(_got_${_part} ${CMAKE_MATCH_1})
  endforeach()
  set(_got "${_got_MAJOR}.${_got_MINOR}.${_got_PATCH}")
  if(NOT _got VERSION_EQUAL PROJECT_VERSION)
    message(FATAL_ERROR
      "meshio++: ${path} says ${prefix} version ${_got}, but project() says "
      "${PROJECT_VERSION}. Bump every version file together -- see the "
      "\"Version bumps\" section of AGENTS.md.")
  endif()
endfunction()

_mio_check_version_header(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/include/meshioplusplus/version.hpp" MESHIOPLUSPLUS)
_mio_check_version_header(
  "${CMAKE_CURRENT_SOURCE_DIR}/bindings/c/include/meshioplusplus/meshioplusplus.h" MIO)

# Hoisted to the top (it used to be included inside the C API block): the C++
# core's usage requirements are collected with an $<INSTALL_INTERFACE:> pointing
# at CMAKE_INSTALL_INCLUDEDIR long before that block is reached. Idempotent.
include(GNUInstallDirs)

# The Python wheel's shared core (roadmap 4.7, MESHIOPLUSPLUS_PYTHON_SHARED_CORE
# below) installs under the package directory, relative to the wheel's platlib.
# Set here, straight after GNUInstallDirs, because the usage requirements and the
# install rules read these long before that option's own section.
option(MESHIOPLUSPLUS_PYTHON_SHARED_CORE
       "Link the Python extension against a shared, installed core (the split wheels)" OFF)
if(MESHIOPLUSPLUS_PYTHON_SHARED_CORE)
  set(CMAKE_INSTALL_LIBDIR meshioplusplus/lib)
  set(CMAKE_INSTALL_BINDIR meshioplusplus/lib)
  set(CMAKE_INSTALL_INCLUDEDIR meshioplusplus/include)
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Off by default: only portable release artifacts (manylinux wheel builds --
# paired with a newer-than-image GCC, e.g. gcc-toolset-13 on manylinux_2_28 --
# and the standalone CLI binary, see cli.yml) need this, to keep the binary's
# GLIBCXX/CXXABI symbol requirements within the target policy's floor (Linux)
# or avoid a vcredist dependency (MSVC static CRT). Applied below to whichever
# of _core / meshioplusplus_cli is actually being built.
option(MESHIOPLUSPLUS_STATIC_RUNTIME
  "Statically link the C++ runtime (libgcc/libstdc++ on GNU, static CRT on MSVC)" OFF)

# Threaded WebAssembly variant. Only meaningful under Emscripten: it turns on
# Wasm threads (pthreads = Web Workers + SharedArrayBuffer) so the OpenMP
# parallel backend actually runs multi-threaded in the browser/Node, and names
# the artifact meshioplusplus_wasm_mt to sit beside the sequential one. It is
# consumed only when the serving document is cross-origin isolated (COOP/COEP);
# the loader (src/wasm/src/index.mjs) auto-selects it, else falls back to the
# sequential build -- so the two artifacts ship together. build/configure-wasm.sh
# pairs it with -DMESHIOPLUSPLUS_PARALLEL_BACKEND=OPENMP in its own build tree.
option(MESHIOPLUSPLUS_WASM_THREADS
  "Emscripten only: build the threaded (pthreads/OpenMP) wasm variant" OFF)

# The full WebAssembly artifact (roadmap 6.2): the same core and JS API as the
# lean one, linked with every optional library the Emscripten toolchain
# cross-compiles -- OpenCASCADE, zstd, lz4, Netgen and the bzip2 port -- and named
# meshioplusplus_wasm_full[_mt]. Only under it are those libraries probed for
# a wasm target, and only in the prefix build/build-wasm-deps.sh --full built
# (on CMAKE_FIND_ROOT_PATH); the lean build never picks them up. KaHIP is in
# the full artifact only; ADIOS2 and TecIO stay out of both
# (doc/wasm.md#what-stays-out).
option(MESHIOPLUSPLUS_WASM_FULL
  "Emscripten only: build the full wasm artifact (OpenCASCADE, zstd, lz4, bzip2, Netgen)" OFF)
if(MESHIOPLUSPLUS_WASM_FULL AND NOT EMSCRIPTEN)
  message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_WASM_FULL needs the Emscripten toolchain "
                      "(build/configure-wasm.sh --full).")
endif()
# Whether the optional libraries that have no lean wasm build may be probed:
# always natively, and under Emscripten only for the full artifact.
set(_mio_probe_optional ON)
if(EMSCRIPTEN AND NOT MESHIOPLUSPLUS_WASM_FULL)
  set(_mio_probe_optional OFF)
endif()

# Link-time optimisation for every target of the tree (roadmap 5.12.3). Off by
# default: the measured trial in doc/benchmarks.md ("Link-time optimisation")
# records what it gains and costs, and a gate that pins instruction counts
# must be re-recorded under the same setting it checks.
option(MESHIOPLUSPLUS_ENABLE_LTO "Build with link-time optimisation (INTERPROCEDURAL_OPTIMIZATION)" OFF)
if(MESHIOPLUSPLUS_ENABLE_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT _mio_ipo_ok OUTPUT _mio_ipo_msg LANGUAGES CXX)
  if(_mio_ipo_ok)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    message(STATUS "meshio++: link-time optimisation enabled")
  else()
    message(WARNING "meshio++: MESHIOPLUSPLUS_ENABLE_LTO is set, but this toolchain has no IPO support: ${_mio_ipo_msg}")
  endif()
endif()

# The pybind11 extension is the default consumer of meshioplusplus_core_obj,
# but non-Python consumers (the GoogleTest suite, the Emscripten/WASM target
# below) must be configurable without ever locating a Python interpreter or
# pybind11 -- e.g. under emcmake, where neither exists for the wasm32 target.
option(MESHIOPLUSPLUS_BUILD_PYTHON "Build the pybind11 _core extension" ON)
if(MESHIOPLUSPLUS_BUILD_PYTHON)
  # scikit-build-core provides the right Python; locate the module-only component.
  find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
  find_package(pybind11 CONFIG REQUIRED)
endif()

# ZLIB is optional too: without it the VTU zlib compression path falls back to
# Python (whose zlib is always available in the stdlib). This keeps Windows CI
# and wheels buildable with no system libraries.
option(MESHIOPLUSPLUS_WITH_ZLIB "Build the C++ VTU zlib compression path" ON)

# OFF by default: an ordinary find_package(ZLIB) links whatever the system
# provides, which is normally the *shared* libz -- fine for a regular install,
# but wrong for the one dependency-free portable artifact this project ships
# (cli.yml's statically-linked release CLI binaries, wheels.yml's wheels),
# where a dynamic libz dependency defeats the entire premise. When ON, a
# pinned, SHA256-checked zlib release is fetched and built as a static lib
# instead, mirroring the MESHIOPLUSPLUS_BUILD_TESTS GoogleTest FetchContent
# below (and build-wasm-deps.sh's pin discipline for HDF5/netCDF/cgnslib).
option(MESHIOPLUSPLUS_ZLIB_STATIC
  "Vendor and statically link a pinned zlib instead of find_package(ZLIB) (for a dependency-free portable artifact: cli.yml/wheels.yml)"
  OFF)

if(MESHIOPLUSPLUS_WITH_ZLIB AND NOT EMSCRIPTEN)
  if(MESHIOPLUSPLUS_ZLIB_STATIC)
    include(FetchContent)
    # Two URLs for one checksummed tarball, tried in order: GitHub's release
    # storage has gone down on its own (504s for hours, November 2026), and
    # zlib.net's archive keeps every release.
    FetchContent_Declare(
      meshioplusplus_zlib
      URL https://github.com/madler/zlib/releases/download/v1.3.1/zlib-1.3.1.tar.gz
          https://zlib.net/fossils/zlib-1.3.1.tar.gz
      URL_HASH SHA256=9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23)
    # zlib's own CMakeLists.txt always defines both `zlib` (shared) and
    # `zlibstatic` (static) with no option to skip the shared one -- only
    # zlibstatic is linked below. SKIP_INSTALL_ALL keeps its own
    # headers/lib/pkgconfig out of `cmake --install` (relevant for the wheel
    # build, which installs the whole tree); ZLIB_BUILD_EXAMPLES=OFF skips its
    # example/minigzip binaries; CMAKE_POSITION_INDEPENDENT_CODE matches the
    # PIE default most modern toolchains link executables with.
    set(SKIP_INSTALL_ALL ON CACHE BOOL "" FORCE)
    set(ZLIB_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(CMAKE_POSITION_INDEPENDENT_CODE ON)
    FetchContent_MakeAvailable(meshioplusplus_zlib)
    add_library(ZLIB::ZLIB ALIAS zlibstatic)
    set(ZLIB_FOUND TRUE)
    # Same /MT-vs-/MD rule the comment near meshioplusplus_core_obj's own
    # MSVC_RUNTIME_LIBRARY property documents: every object feeding a
    # static-runtime final link must be compiled with the same CRT setting,
    # or the link fails with unresolved __imp_-prefixed CRT externals (here,
    # zlib's gzlib.c/gzread.c/gzwrite.c POSIX-name wrappers). zlib's own
    # CMakeLists.txt never sets this, so without it zlibstatic stays on the
    # MSVC default (/MD) even when MESHIOPLUSPLUS_STATIC_RUNTIME switches
    # every other target to /MT -- exactly what broke the static-runtime CLI
    # link (cli.yml's Windows leg).
    if(MESHIOPLUSPLUS_STATIC_RUNTIME AND MSVC)
      foreach(_zlib_target zlib zlibstatic)
        if(TARGET ${_zlib_target})
          set_property(TARGET ${_zlib_target} PROPERTY
            MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
        endif()
      endforeach()
    endif()
  else()
    find_package(ZLIB QUIET)
  endif()
endif()
# Under Emscripten there is no system zlib to find_package() -- the bundled
# port (-sUSE_ZLIB=1) supplies both <zlib.h> and the implementation, but only
# once that flag reaches the *compiler* invocation (not just the linker), so
# it's applied directly to meshioplusplus_core_obj below instead of via
# find_package/ZLIB::ZLIB.

# Additional VTK XML block-compression codecs. Both default OFF: zlib is the
# only codec a portable build can assume, and it stays the write default, so a
# pure build reads and writes exactly what it always did. Under Emscripten they
# are probed only for the full artifact (MESHIOPLUSPLUS_WASM_FULL), from the
# static wasm32 builds build-wasm-deps.sh --full installs: there is no
# -sUSE_ZSTD/-sUSE_LZ4 port, and a host library must never be picked up.
# The PyPI wheels link HDF5, netCDF, CGNS, zstd, lz4, bzip2 and KaHIP from static
# archives (build/build-permissive-libs.sh) so the wheel needs no copy of them
# beside it: with this on, each is looked up static first, and a shared
# install is only the fallback. Under MESHIOPLUSPLUS_PYTHON_SHARED_CORE the
# archives' symbols are also kept out of the shared core's export table on
# Linux (MESHIOPLUSPLUS_HIDDEN_ARCHIVES), because h5py and netCDF4 bring their
# own HDF5 into the same process and an exported H5* would interpose on it.
option(MESHIOPLUSPLUS_PREFER_STATIC_DEPS
       "Prefer static archives for HDF5, netCDF, CGNS, zstd, lz4, bzip2 and KaHIP" OFF)
set(MESHIOPLUSPLUS_HIDDEN_ARCHIVES
    "libhdf5.a;libhdf5_hl.a;libnetcdf.a;libcgns.a;libzstd.a;liblz4.a;libbz2.a;libkahip_static.a;libkahip.a;libcutcells.a;libz.a"
    CACHE STRING "Static archives whose symbols the shared core must not export (GNU ld)")
option(MESHIOPLUSPLUS_WITH_ZSTD "Build the VTK XML zstd compression path" OFF)
option(MESHIOPLUSPLUS_WITH_LZ4 "Build the VTK XML lz4 compression path" OFF)
# liblzma (xz-utils, public domain): vtkLZMADataCompressor. Found through CMake's
# own FindLibLZMA module; not available under Emscripten (no port, no full-artifact
# build of it), where lzma files stay on the Python path.
option(MESHIOPLUSPLUS_WITH_LZMA "Build the VTK XML lzma compression path" OFF)
if(MESHIOPLUSPLUS_WITH_LZMA AND NOT EMSCRIPTEN)
  find_package(LibLZMA QUIET)
endif()
# glTF mesh compression decoders (roadmap 2.3.9.8): Draco
# (KHR_draco_mesh_compression, Apache-2.0) and meshoptimizer
# (EXT_meshopt_compression, MIT). Both default OFF; without them the reader
# refuses such files by name, as it always did. Each ships its own CMake package.
option(MESHIOPLUSPLUS_WITH_DRACO "Read Draco-compressed glTF (KHR_draco_mesh_compression)" OFF)
option(MESHIOPLUSPLUS_WITH_MESHOPT "Read and write meshopt-compressed glTF (EXT/KHR_meshopt_compression)" OFF)
option(MESHIOPLUSPLUS_WITH_LAZ "Read and write LAZ-compressed LAS point clouds via lazperf" OFF)
option(MESHIOPLUSPLUS_WITH_E57 "Read and write E57 terrestrial LiDAR point clouds via libE57Format" OFF)
if(MESHIOPLUSPLUS_WITH_DRACO AND _mio_probe_optional)
  find_package(draco CONFIG QUIET)
endif()
if(MESHIOPLUSPLUS_WITH_MESHOPT AND _mio_probe_optional)
  find_package(meshoptimizer CONFIG QUIET)
endif()
if(MESHIOPLUSPLUS_WITH_LAZ AND NOT EMSCRIPTEN)
  find_package(lazperf CONFIG QUIET)
  # lazperf's own install exports a target without an include directory (or
  # none under the names below), so the header is always looked up as well.
  find_path(LAZPERF_INCLUDE_DIR lazperf/readers.hpp)
  if(NOT TARGET lazperf::lazperf AND NOT TARGET lazperf)
    find_library(LAZPERF_LIBRARY NAMES lazperf liblazperf)
  endif()
endif()
if(MESHIOPLUSPLUS_WITH_E57 AND NOT EMSCRIPTEN)
  find_package(E57Format CONFIG QUIET)
  if(NOT E57Format_FOUND)
    find_path(E57FORMAT_INCLUDE_DIR E57SimpleReader.h)
    find_library(E57FORMAT_LIBRARY NAMES E57Format libE57Format)
  endif()
endif()
if(MESHIOPLUSPLUS_WITH_ZSTD AND _mio_probe_optional)
  find_package(zstd QUIET)
  if(NOT zstd_FOUND)
    find_path(ZSTD_INCLUDE_DIR zstd.h)
    find_library(ZSTD_LIBRARY NAMES zstd libzstd)
  endif()
endif()
# bzip2 (v16.12.0): libMesh's `.xda.bz2`/`.xdr.bz2`, read and written natively.
# OFF by default like the codecs above; without it those files go through
# Python's bz2. FindBZip2 is CMake's own module (BZip2::BZip2). The full wasm
# artifact uses Emscripten's own bzip2 port instead (-sUSE_BZIP2=1, below).
option(MESHIOPLUSPLUS_WITH_BZIP2 "Build the native bzip2 path (libMesh .bz2 meshes)" OFF)
if(MESHIOPLUSPLUS_WITH_BZIP2 AND NOT EMSCRIPTEN)
  if(MESHIOPLUSPLUS_PREFER_STATIC_DEPS AND UNIX)
    # FindBZip2 looks libraries up by name: put the archive suffix first, then
    # try again with the default order if there is no archive.
    set(_mio_saved_suffixes "${CMAKE_FIND_LIBRARY_SUFFIXES}")
    set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
    find_package(BZip2 QUIET)
    set(CMAKE_FIND_LIBRARY_SUFFIXES "${_mio_saved_suffixes}")
    if(NOT BZIP2_FOUND)
      unset(BZIP2_LIBRARIES CACHE)
      unset(BZIP2_LIBRARY_RELEASE CACHE)
      find_package(BZip2 QUIET)
    endif()
  else()
    find_package(BZip2 QUIET)
  endif()
endif()
if(MESHIOPLUSPLUS_WITH_LZ4 AND _mio_probe_optional)
  find_package(lz4 QUIET)
  if(NOT lz4_FOUND)
    find_path(LZ4_INCLUDE_DIR lz4.h)
    find_library(LZ4_LIBRARY NAMES lz4 liblz4)
  endif()
endif()

# KaHIP (MIT), the optional quality backend of the partition operation. OFF by
# default so the default build stays dependency-free; the SFC method is the
# always-available fallback. Bring-your-own install located via the in-repo
# cmake/FindKaHIP.cmake (KAHIP_ROOT prefix / pkg-config) -- never vendored,
# never auto-downloaded. Only the serial kaffpa interface is linked (no ParHIP,
# hence no MPI). Under Emscripten the option only takes effect with an explicit
# KAHIP_ROOT (the wasm full prefix, built by build-wasm-deps.sh --full): a host
# library must not be picked up for a wasm target, and the Emscripten toolchain
# re-roots every other lookup at the sysroot anyway.
option(MESHIOPLUSPLUS_WITH_KAHIP "Build the KaHIP partition backend" OFF)
if(MESHIOPLUSPLUS_WITH_KAHIP AND (NOT EMSCRIPTEN OR KAHIP_ROOT OR DEFINED ENV{KAHIP_ROOT}))
  list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
  find_package(KaHIP QUIET)
endif()

# Provider plugins for the native CLI, the C API and Python: shared libraries a host
# loads through MESHIOPLUSPLUS_PLUGIN_PATH (cmake/plugins.cmake). A provider below is
# looked for when its own option is on, which compiles it into the core, or when the
# plugins are built, which does not.
option(MESHIOPLUSPLUS_BUILD_PLUGINS
       "Build the providers that are found as loadable plugins (doc/c_plugins.md)" OFF)

option(MESHIOPLUSPLUS_WITH_METIS "Build the METIS graph partitioner provider (Apache-2.0)" OFF)
if((MESHIOPLUSPLUS_WITH_METIS OR MESHIOPLUSPLUS_BUILD_PLUGINS) AND NOT EMSCRIPTEN)
  find_path(METIS_INCLUDE_DIR metis.h HINTS ${METIS_ROOT}/include $ENV{METIS_ROOT}/include)
  find_library(METIS_LIBRARY metis HINTS ${METIS_ROOT}/lib $ENV{METIS_ROOT}/lib)
endif()

option(MESHIOPLUSPLUS_WITH_SCOTCH "Build the Scotch graph partitioner provider (CeCILL-C)" OFF)
if((MESHIOPLUSPLUS_WITH_SCOTCH OR MESHIOPLUSPLUS_BUILD_PLUGINS) AND NOT EMSCRIPTEN)
  find_path(SCOTCH_INCLUDE_DIR scotch.h HINTS ${SCOTCH_ROOT}/include $ENV{SCOTCH_ROOT}/include
            PATH_SUFFIXES scotch)
  find_library(SCOTCH_LIBRARY scotch HINTS ${SCOTCH_ROOT}/lib $ENV{SCOTCH_ROOT}/lib)
  find_library(SCOTCHERR_LIBRARY scotcherr HINTS ${SCOTCH_ROOT}/lib $ENV{SCOTCH_ROOT}/lib)
endif()

# PROJ (MIT), the coordinate reference system provider behind
# convert_coordinates(system="crs") (roadmap 9.10.2). OFF by default and
# bring-your-own: the system package (libproj-dev) or PROJ_ROOT.
option(MESHIOPLUSPLUS_WITH_PROJ "Build the PROJ coordinate reference system provider (MIT)" OFF)
if((MESHIOPLUSPLUS_WITH_PROJ OR MESHIOPLUSPLUS_BUILD_PLUGINS) AND NOT EMSCRIPTEN)
  find_package(PROJ CONFIG QUIET HINTS ${PROJ_ROOT} $ENV{PROJ_ROOT})
  if(NOT TARGET PROJ::proj)
    find_path(PROJ_INCLUDE_DIR proj.h HINTS ${PROJ_ROOT}/include $ENV{PROJ_ROOT}/include)
    find_library(PROJ_LIBRARY proj HINTS ${PROJ_ROOT}/lib $ENV{PROJ_ROOT}/lib)
  endif()
endif()

option(MESHIOPLUSPLUS_WITH_MANIFOLD "Build the Manifold surface boolean provider (Apache-2.0)" OFF)
if((MESHIOPLUSPLUS_WITH_MANIFOLD OR MESHIOPLUSPLUS_BUILD_PLUGINS) AND NOT EMSCRIPTEN)
  find_package(manifold CONFIG QUIET HINTS ${MANIFOLD_ROOT} $ENV{MANIFOLD_ROOT})
endif()

option(MESHIOPLUSPLUS_WITH_OPENVDB "Build the OpenVDB (.vdb) sparse-volume provider (Apache-2.0 >= 12.0)" OFF)
if((MESHIOPLUSPLUS_WITH_OPENVDB OR MESHIOPLUSPLUS_BUILD_PLUGINS) AND NOT EMSCRIPTEN)
  include(cmake/MioFindOpenVDB.cmake)
endif()

# CutCells (MIT), the backend of the level-set cutting operations cut_level_set
# and cut_quadrature (doc/cut.md): cut cells of every type by one or several
# level sets into the pieces either side and the interface, and cut-cell
# quadrature. OFF by default and bring-your-own, as KaHIP is: CutCells ships its
# own CMake package (CUTCELLS::cutcells); point CUTCELLS_ROOT (or
# CMAKE_PREFIX_PATH) at an install, or build the pinned one with
# build/build-cutcells.sh. Never vendored, never auto-downloaded.
option(MESHIOPLUSPLUS_WITH_CUTCELLS "Build the CutCells level-set cutting backend" OFF)
if(MESHIOPLUSPLUS_WITH_CUTCELLS AND (NOT EMSCRIPTEN OR CUTCELLS_ROOT OR DEFINED ENV{CUTCELLS_ROOT}))
  set(_mio_cutcells_hints)
  if(CUTCELLS_ROOT)
    list(APPEND _mio_cutcells_hints "${CUTCELLS_ROOT}")
  elseif(DEFINED ENV{CUTCELLS_ROOT})
    list(APPEND _mio_cutcells_hints "$ENV{CUTCELLS_ROOT}")
  endif()
  find_package(CutCells CONFIG QUIET HINTS ${_mio_cutcells_hints})
endif()

# Netgen (LGPL-2.1), the backend of the tetrahedralize operation (roadmap
# 6.7): a closed triangle surface meshed into tetrahedra that keep its
# triangles. OFF by default and bring-your-own, as KaHIP is: located via the
# in-repo cmake/FindNetgen.cmake (NETGEN_ROOT or the system's libnglib-dev),
# never vendored, and natively linked dynamically. Under Emscripten only the
# full artifact probes it, for the static wasm32 nglib and ngcore
# build-wasm-deps.sh --full builds; the lean one raises by name.
set(MESHIOPLUSPLUS_NETGEN_VERSION "unknown" CACHE STRING
    "The Netgen version reported by the tetrahedral mesher provider (nglib.h carries none)")
option(MESHIOPLUSPLUS_WITH_NETGEN "Build the Netgen tetrahedralize backend" OFF)
if(MESHIOPLUSPLUS_WITH_NETGEN AND _mio_probe_optional)
  list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
  find_package(Netgen QUIET)
endif()

# MMG (LGPL-3.0), the backend of adapt, discretize_levelset, mesh_domain and
# move (roadmap 3.2): mmg2d, mmgs and mmg3d adapt a simplicial mesh to a size
# or a metric, embed a level set, mesh a planar domain and move a mesh. OFF by
# default and bring-your-own, as Netgen is: found through the CMake package MMG
# installs (mmg_DIR or CMAKE_PREFIX_PATH; build/build-mmg.sh makes one), never
# vendored, never downloaded, linked dynamically only (the shared
# Mmg::libmmg_so; a static-only install is refused), and absent from the
# release wheels and CLI binaries. The one exception is the full WebAssembly
# artifact, which links the static Mmg::libmmg_a build/build-wasm-deps.sh
# --full makes (without ELAS, so `move` raises there); the lean one has none.
option(MESHIOPLUSPLUS_WITH_MMG
       "Build the MMG backend (adapt, discretize_levelset, mesh_domain, move)" OFF)
if(MESHIOPLUSPLUS_WITH_MMG AND (NOT EMSCRIPTEN OR MESHIOPLUSPLUS_WASM_FULL))
  find_package(mmg CONFIG QUIET)
endif()

# The official CGNS library (cgnslib / the CGNS Mid-Level Library). OFF by
# default and bring-your-own, exactly like KaHIP: never vendored, never
# downloaded. meshio++ reads and writes CGNS over HDF5 itself; what the library
# adds is reading files in the older ADF container, which its low-level layer
# copies into an HDF5 file for that reader (src/cpp/src/detail/cgns_adf.cpp).
# Point CGNS_ROOT at an install; cgnslib ships its own CMake config
# (targets CGNS::cgns_shared / CGNS::cgns_static), so no Find module is needed
# and the exported package stays relocatable.
option(MESHIOPLUSPLUS_WITH_CGNSLIB
       "Use the official CGNS library to read CGNS files in the ADF container" OFF)
if(MESHIOPLUSPLUS_WITH_CGNSLIB)
  find_package(CGNS CONFIG QUIET)
  if(NOT TARGET CGNS::cgns_shared AND NOT TARGET CGNS::cgns_static AND CGNS_ROOT)
    # Some installs predate the config package; fall back to a plain probe.
    find_path(CGNS_INCLUDE_DIR cgnslib.h HINTS "${CGNS_ROOT}/include")
    find_library(CGNS_LIBRARY NAMES cgns HINTS "${CGNS_ROOT}/lib")
  endif()
endif()

# ADIOS2 (v16.13.0): DOLFINx's VTXWriter output, a `.bp` directory read as a
# time sequence (the `vtx` format). OFF by default and bring-your-own like
# cgnslib: ADIOS2 is a heavy dependency for one consumer, so it is never a
# default and never in the release wheels. ADIOS2 ships its own CMake config;
# point ADIOS2_DIR or CMAKE_PREFIX_PATH at an install. A serial or an MPI build
# both work: the reader opens files with a serial adios2::ADIOS.
#
# No language component is requested: ADIOS2 renamed its C++ component and
# target in 2.9 (CXX11/adios2::cxx11 -> CXX/adios2::cxx, the old target kept
# as a deprecated alias), and asking for either name fails on the other side
# of that rename - fatally so for a consumer whose find_package(meshioplusplus)
# is REQUIRED, since find_dependency forwards REQUIRED to the components. With
# none named, ADIOS2's config defaults to the enabled languages, which include
# CXX here; the target is then picked by what exists.
option(MESHIOPLUSPLUS_WITH_ADIOS2 "Build the ADIOS2-backed DOLFINx VTX (.bp) reader" OFF)
if(MESHIOPLUSPLUS_WITH_ADIOS2 AND NOT EMSCRIPTEN)
  find_package(ADIOS2 CONFIG QUIET)
endif()
if(TARGET adios2::cxx)
  set(_mio_adios2_target adios2::cxx)
  set(_mio_adios2_pc_lib adios2_cxx)
elseif(TARGET adios2::cxx11)
  set(_mio_adios2_target adios2::cxx11)
  set(_mio_adios2_pc_lib adios2_cxx11)
endif()

# OpenCASCADE Technology (LGPL-2.1 with the OCCT exception), the CAD kernel of
# the fit_cad operation (analytic, freeform, fillet and thread faces trimmed,
# sewn into a solid, checked and written as STEP) and of STEP/IGES reading.
# ON by default and found through OCCT's own CMake config (OpenCASCADE_DIR,
# CMAKE_PREFIX_PATH) -- never auto-downloaded: a system install (7.6 or later)
# links dynamically, and the static one build/build-occt.sh makes is linked
# into the PyPI wheels and the release CLI binaries (THIRD_PARTY_NOTICES.md).
# Where none is found, fit_cad falls back to its kernel-free native backend
# and STEP/IGES reading throws Unsupported naming this flag;
# MESHIOPLUSPLUS_REQUIRE_OCCT turns that into a configure error for the
# artifacts that must carry the kernel. The lean WASM build never probes; the
# full one links the wasm32 build of build-wasm-deps.sh --full (roadmap 6.2.1).
# 7.6 is the floor (Ubuntu 24.04's packages); 7.8 renamed the STEP toolkits
# into TKDESTEP, so the target list is picked by what exists.
option(MESHIOPLUSPLUS_WITH_OCCT "Build the OpenCASCADE-backed fit_cad operation and STEP/IGES reading" ON)
option(MESHIOPLUSPLUS_REQUIRE_OCCT "Fail the configure when OpenCASCADE is not found" OFF)
if(MESHIOPLUSPLUS_WITH_OCCT AND _mio_probe_optional)
  find_package(OpenCASCADE CONFIG QUIET)
  if(OpenCASCADE_FOUND AND OpenCASCADE_VERSION VERSION_LESS 7.6)
    message(STATUS "meshio++: OpenCASCADE ${OpenCASCADE_VERSION} is older than 7.6 - ignored")
    set(OpenCASCADE_FOUND FALSE)
  endif()
endif()
set(_mio_occt_libs "")
if(MESHIOPLUSPLUS_WITH_OCCT AND OpenCASCADE_FOUND)
  # Every toolkit is named, dependencies included: a static install (the wasm32
  # one of build/build-wasm-deps.sh --full) records none on its targets, and
  # IGES reading needs TKBool's BRepFill.
  set(_mio_occt_libs TKernel TKMath TKG2d TKG3d TKBRep TKGeomBase TKGeomAlgo TKTopAlgo
                     TKShHealing TKBO TKBool TKMesh TKPrim TKFillet TKOffset)
  if(TARGET TKDESTEP)
    list(APPEND _mio_occt_libs TKDESTEP TKXSBase)
  else()
    list(APPEND _mio_occt_libs TKSTEP TKSTEPBase TKSTEPAttr TKSTEP209 TKXSBase)
  endif()
  # IGES reading (roadmap 6.2.1); 7.8 renamed TKIGES into TKDEIGES as well.
  if(TARGET TKDEIGES)
    list(APPEND _mio_occt_libs TKDEIGES)
  else()
    list(APPEND _mio_occt_libs TKIGES)
  endif()
  foreach(_t IN LISTS _mio_occt_libs)
    if(NOT TARGET ${_t})
      message(STATUS "meshio++: OpenCASCADE toolkit ${_t} not found - backend disabled")
      set(_mio_occt_libs "")
      break()
    endif()
  endforeach()
endif()
# A static install (build/build-occt.sh, the wheels and CLI binaries) records
# no dependencies on its targets: the toolkits reference one another in both
# directions, which GNU ld resolves only inside a link group, and the system
# libraries TKernel uses are named here. On Windows its headers must also be
# told not to expect DLL imports.
set(_mio_occt_link ${_mio_occt_libs})
set(_mio_occt_defs "")
if(_mio_occt_libs)
  get_target_property(_mio_occt_type TKernel TYPE)
  if(_mio_occt_type STREQUAL "STATIC_LIBRARY" AND NOT EMSCRIPTEN)
    if(WIN32)
      list(APPEND _mio_occt_link advapi32 gdi32 user32 wsock32 psapi)
      set(_mio_occt_defs OCCT_STATIC_BUILD)
    else()
      if(NOT APPLE)
        set(_mio_occt_link "-Wl,--start-group" ${_mio_occt_libs} "-Wl,--end-group")
      endif()
      find_package(Threads REQUIRED)
      list(APPEND _mio_occt_link Threads::Threads ${CMAKE_DL_LIBS})
      if(NOT APPLE)
        list(APPEND _mio_occt_link m)
      endif()
    endif()
  endif()
endif()

# TecIO (v16.13.0): Tecplot's own library, the only reader of `.szplt` (SZL)
# files (the `szplt` format). OFF by default and bring-your-own: meshio++ never
# redistributes vendor libraries. TecIO has no CMake config; point TECIO_ROOT at
# a directory holding TECIO.h and libtecio (a Tecplot 360 install, or a build of
# the TecIO source Tecplot distributes). A static libtecio needs pthread.
option(MESHIOPLUSPLUS_WITH_TECIO "Build the TecIO-backed Tecplot .szplt reader" OFF)
if(MESHIOPLUSPLUS_WITH_TECIO AND NOT EMSCRIPTEN)
  find_path(TECIO_INCLUDE_DIR TECIO.h HINTS "${TECIO_ROOT}" "${TECIO_ROOT}/include"
            PATH_SUFFIXES tecio)
  find_library(TECIO_LIBRARY NAMES tecio libtecio
               HINTS "${TECIO_ROOT}" "${TECIO_ROOT}/lib" "${TECIO_ROOT}/bin")
  find_package(Threads QUIET)
endif()

# Optional heavy dependencies. When absent, the corresponding format sources
# compile to empty translation units (#ifdef-guarded) and the Python
# implementations serve as the runtime fallback.
option(MESHIOPLUSPLUS_WITH_HDF5 "Build the HDF5-backed formats (CGNS, HMF, H5M, MED, XDMF-HDF)" ON)
option(MESHIOPLUSPLUS_WITH_NETCDF "Build the netCDF-backed formats (Exodus)" ON)

if(MESHIOPLUSPLUS_WITH_HDF5)
  if(EMSCRIPTEN)
    # There is only ever one HDF5 for this target: the static wasm32 build
    # produced by build/build-wasm-deps.sh, which build/configure-wasm.sh puts
    # on CMAKE_FIND_ROOT_PATH. It is serial by construction, so the
    # MPI-flavour retry below has nothing to find and the MPI probe nothing to
    # guard against -- both are skipped rather than left to mis-fire. Module
    # mode is kept (not the installed hdf5-config.cmake) so the
    # HDF5_INCLUDE_DIRS/HDF5_C_LIBRARIES plumbing further down stays identical
    # for every platform.
    set(HDF5_USE_STATIC_LIBRARIES ON)
    find_package(HDF5 QUIET COMPONENTS C)
  else()
    if(MESHIOPLUSPLUS_PREFER_STATIC_DEPS)
      # FindHDF5 then looks for libhdf5.a; a shared-only install is found by the
      # retry below, which clears the request.
      set(HDF5_USE_STATIC_LIBRARIES ON)
    endif()
    find_package(HDF5 QUIET COMPONENTS C)
    if(NOT HDF5_FOUND AND MESHIOPLUSPLUS_PREFER_STATIC_DEPS)
      unset(HDF5_USE_STATIC_LIBRARIES)
      find_package(HDF5 QUIET COMPONENTS C)
    endif()
    if(NOT HDF5_FOUND)
      # Some distros ship only an MPI-flavoured HDF5 (e.g. Debian's
      # libhdf5-openmpi-dev); FindHDF5 prefers serial by default, so retry.
      set(HDF5_PREFER_PARALLEL ON)
      find_package(HDF5 QUIET COMPONENTS C)
    endif()
    # A parallel HDF5 needs mpi.h even for serial use of the API.
    if(HDF5_FOUND AND HDF5_IS_PARALLEL)
      find_package(MPI QUIET COMPONENTS C)
      if(NOT MPI_C_FOUND)
        set(HDF5_FOUND FALSE)  # unusable without MPI headers -> Python fallback
      endif()
    endif()
  endif()
endif()

# gidpost's OPTIONAL HDF5 flavour needs the HDF5 *high-level* library
# (H5LTset_attribute_string and friends, in libhdf5_hl) in addition to the
# core C API every other HDF5-backed format here already links -- and unlike
# those formats, gidpost's own hdf5c.c calls H5LT* directly. This is
# deliberately a SEPARATE, best-effort probe rather than widening the
# find_package(HDF5 COMPONENTS C) call above to add HL: requesting an
# unavailable component there can flip the whole-package HDF5_FOUND false,
# which would silently disable CGNS/HMF/H5M/MED/XDMF-HDF for every user on a
# system that has hdf5_hl missing -- a blast radius far beyond gidpost's own
# HDF5 flavour, which is what MESHIOPLUSPLUS_HAS_GIDPOST_HDF5 exists to gate
# instead (Block A, below, auto-disables just that one flavour when this
# probe comes up empty).
if(HDF5_FOUND AND NOT EMSCRIPTEN)
  set(_mio_hdf5_hl_hints "${HDF5_LIBRARY_DIRS}")
  if(HDF5_C_LIBRARIES)
    list(GET HDF5_C_LIBRARIES 0 _mio_hdf5_first_lib)
    get_filename_component(_mio_hdf5_lib_dir "${_mio_hdf5_first_lib}" DIRECTORY)
    list(APPEND _mio_hdf5_hl_hints "${_mio_hdf5_lib_dir}")
  endif()
  # No preceding set(MESHIOPLUSPLUS_HDF5_HL_LIBRARY ...): a plain set() of the
  # SAME name as a find_library() cache variable shadows the cache entry for
  # every later read in this directory scope, even though find_library()
  # still (successfully) populates the cache -- reproduced in isolation, not
  # a theoretical concern. NOTFOUND (find_library's own default when nothing
  # is set yet) is what makes the plain `if(... AND MESHIOPLUSPLUS_HDF5_HL_LIBRARY)`
  # checks below work correctly with no separate not-found variable needed.
  # libhdf5_hl: how HDF5 names its static library under MSVC.
  find_library(MESHIOPLUSPLUS_HDF5_HL_LIBRARY NAMES hdf5_hl libhdf5_hl HINTS ${_mio_hdf5_hl_hints})
endif()
if(MESHIOPLUSPLUS_WITH_NETCDF)
  # Also look in ~/.local for a user-built netcdf-c (no-sudo installs).
  find_package(netCDF CONFIG QUIET HINTS $ENV{HOME}/.local/lib/cmake/netCDF)
  if(NOT netCDF_FOUND)
    find_library(NETCDF_LIBRARY netcdf PATHS $ENV{HOME}/.local/lib)
    find_path(NETCDF_INCLUDE_DIR netcdf.h PATHS $ENV{HOME}/.local/include)
  endif()
endif()

# Polyscope (MIT), the native viewer behind the CLI's `view`/`screenshot`
# verbs. OFF by default and, unlike every other optional dependency here,
# attached to the **CLI target** or to its own plugin (MESHIOPLUSPLUS_BUILD_PLUGINS,
# cmake/plugins.cmake) -- never to meshioplusplus_core_obj. The core, the C API, the
# Fortran module and the wasm build therefore cannot see it at all, which is what
# keeps "the core is dependency-free" literally true rather than true-by-default:
# Polyscope pulls in OpenGL, GLFW and X11.
#
# Vendored as a git submodule at src/cpp/third_party/polyscope (it is in no package
# manager and its own docs offer only add_subdirectory/FetchContent). It has
# nested submodules, so `git submodule update --init --recursive` is required;
# with a plain --init the EXISTS guard of cmake/polyscope.cmake leaves the viewer out.
option(MESHIOPLUSPLUS_WITH_POLYSCOPE
       "Build the CLI's native viewer (needs OpenGL/GLFW; see src/cpp/third_party/polyscope)"
       OFF)

# --------------------------------------------------------------------------
# MESHIOPLUSPLUS_WITH_GIDPOST: the GiD postprocess writer, on a hardcopy of
# CIMNE's gidpost 2.14 (src/cpp/third_party/gidpost, BSD-2-Clause-Views).
#
# Hard-gated on zlib, not by preference: gidpostInt.h includes <zlib.h>
# UNCONDITIONALLY and the binary flavour is always deflated, so zlib is a
# build prerequisite for the whole library, not for one of its three modes.
#
# NOT a FATAL_ERROR when zlib is missing, deliberately. Several existing CI
# legs build with -DMESHIOPLUSPLUS_WITH_ZLIB=OFF on purpose (the statically-
# linked release CLI binaries and the Windows wheels), and a configure-time
# hard error would break all of them. This repo reserves FATAL_ERROR for a
# contradiction the *user authored* (MESHIOPLUSPLUS_WITH_CGNSLIB without
# MESHIOPLUSPLUS_WITH_HDF5, below); a default-ON option meeting an absent
# optional dependency is the KaHIP/cgnslib "requested but not found -- will
# raise by name" family instead. The no-silent-downgrade contract is kept at
# RUN time: write_gid() always exists and throws naming both flags (the
# partition_kahip_parts contract), and `gid` stays registered in
# registry_writers()/registry_extension_defaults() so `.post.msh` can never
# quietly resolve to gmsh. The *explicit* contradiction is caught earlier, in
# build/configure.sh and build/configure-wasm.sh, where --with-gidpost is a
# flag the user actually typed.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_WITH_GIDPOST
       "Build the GiD postprocess writer (vendored gidpost; requires zlib)" ON)

set(_mio_gidpost_dir "${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/third_party/gidpost/source")
set(_mio_gidpost_enabled OFF)
set(_mio_gidpost_hdf5 OFF)
set(_mio_gidpost_sources "")

if(MESHIOPLUSPLUS_WITH_GIDPOST)
  if(NOT EXISTS "${_mio_gidpost_dir}/gidpost.c")
    message(STATUS "meshio++: gidpost sources not present - the 'gid' writer will raise")
  elseif(NOT MESHIOPLUSPLUS_WITH_ZLIB)
    message(STATUS "meshio++: gidpost needs zlib (MESHIOPLUSPLUS_WITH_ZLIB=OFF) - "
                   "the 'gid' writer will raise by name")
  elseif(NOT (EMSCRIPTEN OR ZLIB_FOUND))
    message(STATUS "meshio++: gidpost needs zlib (not found) - "
                   "the 'gid' writer will raise by name")
  else()
    set(_mio_gidpost_enabled ON)
    set(_mio_gidpost_sources
        "${_mio_gidpost_dir}/gidpost.c"
        "${_mio_gidpost_dir}/gidpostFILES.c"
        "${_mio_gidpost_dir}/gidpostHash.c"
        "${_mio_gidpost_dir}/gidpostInt.c"
        "${_mio_gidpost_dir}/hashtab.c"
        "${_mio_gidpost_dir}/lookupa.c"
        "${_mio_gidpost_dir}/recycle.c")

    # The HDF5 flavour rides MESHIOPLUSPLUS_WITH_HDF5, but ALSO needs the HDF5
    # high-level library specifically (gidpost's hdf5c.c calls H5LT* directly,
    # unlike every other HDF5-backed format here) -- see the
    # MESHIOPLUSPLUS_HDF5_HL_LIBRARY probe above. Two files are added AND a
    # macro is defined -- both are required: gidpostHDF5.c does not self-gate
    # (its own `#ifdef ENABLE_HDF5` is commented out) while the header it
    # implements IS gated, so compiling it without ENABLE_HDF5 fails. Upstream
    # source/CMakeLists.txt makes the same file list conditional.
    if(MESHIOPLUSPLUS_WITH_HDF5 AND HDF5_FOUND AND MESHIOPLUSPLUS_HDF5_HL_LIBRARY)
      set(_mio_gidpost_hdf5 ON)
      list(APPEND _mio_gidpost_sources
           "${_mio_gidpost_dir}/gidpostHDF5.c"
           "${_mio_gidpost_dir}/hdf5c.c")
    elseif(MESHIOPLUSPLUS_WITH_HDF5 AND HDF5_FOUND)
      message(STATUS "meshio++: gidpost's HDF5 flavour needs libhdf5_hl (not found) - "
                     "the 'gid' writer will still build, minus GidMode::Hdf5")
    endif()

    # NDEBUG unconditionally, in every configuration:
    #  * GiD_PostInit() printf()s "Debug version: ..." to stdout when NDEBUG is
    #    absent (gidpost.c), which would corrupt CLI stdout in a Debug build;
    #  * gidpost validates its own state machine with assert() throughout
    #    (gidpostFILES.c, gidpostInt.c). An abort() inside a Python extension
    #    or the WASM module kills the host instead of raising, which
    #    contradicts this project's errors-are-exceptions contract. We
    #    validate every argument before the call and check every return code,
    #    so the asserts buy us nothing and cost us the process.
    # ENABLE_HDF5 is set per-source, never target-wide: it is a foreign macro
    # name and _mio_core_defs is applied PUBLIC.
    set(_mio_gidpost_src_defs NDEBUG)
    if(_mio_gidpost_hdf5)
      list(APPEND _mio_gidpost_src_defs ENABLE_HDF5)
    endif()
    set_source_files_properties(${_mio_gidpost_sources}
      PROPERTIES COMPILE_DEFINITIONS "${_mio_gidpost_src_defs}")

    message(STATUS "meshio++: GiD postprocess writer enabled "
                   "(gidpost 2.14, HDF5 flavour: ${_mio_gidpost_hdf5})")
  endif()
endif()

# --------------------------------------------------------------------------
# meshioplusplus_core_obj: the pybind11-free C++ core (format readers/writers + pugixml).
# It is compiled once and shared by the Python extension (`_core`) and, when
# MESHIOPLUSPLUS_BUILD_TESTS is on, the standalone GoogleTest binary. All include
# dirs / feature flags / optional-library links are attached PUBLIC here so
# both consumers inherit them.
# --------------------------------------------------------------------------
file(GLOB_RECURSE MESHIOPLUSPLUS_CORE_SOURCES
    src/cpp/src/*.cpp
    src/cpp/third_party/pugixml/pugixml.cpp)

# Vendored gidpost's C sources join the core source list rather than a target
# of their own: that is what makes them inherit Emscripten's -sUSE_ZLIB=1 from
# _mio_core_copts (without it there is no <zlib.h> at all on the wasm leg), and
# it sidesteps install(EXPORT)'s refusal to export a target whose PRIVATE
# static-library dependency is unexported (see meshioplusplus_add_core_variant
# below).
list(APPEND MESHIOPLUSPLUS_CORE_SOURCES ${_mio_gidpost_sources})

add_library(meshioplusplus_core_obj OBJECT ${MESHIOPLUSPLUS_CORE_SOURCES})
set_target_properties(meshioplusplus_core_obj PROPERTIES POSITION_INDEPENDENT_CODE ON)

# --------------------------------------------------------------------------
# Usage-requirement accumulators for the C++ core.
#
# Every optional-dependency probe below appends here instead of calling
# target_*(meshioplusplus_core_obj PUBLIC ...) directly, so the identical set can
# be applied to more than one target by meshioplusplus_configure_core_target():
# the in-tree meshioplusplus_core_obj (Python `_core`, WASM, CLI, gtest -- exactly
# as before) and, when MESHIOPLUSPLUS_INSTALL_CPP=ON, one installable
# meshioplusplus_core_<backend> library per mesh backend.
#
# This indirection is what makes the C++ install work at all. The C API
# deliberately keeps the core's usage requirements OUT of its exported interface
# (its installed surface is the C header alone -- see the PRIVATE link comment
# further down), but a find_package(... COMPONENTS CXX) consumer compiles against
# the real headers and therefore needs the include dirs, the backend/parallel
# macros and the HDF5/netCDF/... link deps to reach it. Re-declaring them on the
# exported library is the only way to get them there: install(EXPORT) refuses a
# target whose INTERFACE_LINK_LIBRARIES names an unexported target, so the object
# library can be neither exported nor PUBLIC-linked.
#
# _mio_core_priv_incs is the exception that must NEVER reach an exported target:
# the vendored pugixml/Eigen include dirs are build-only (no installed header
# includes either) and Eigen's is a git-submodule path that does not exist on a
# consumer's machine at all.
# --------------------------------------------------------------------------
set(_mio_core_defs "")
set(_mio_core_incs "")
set(_mio_core_priv_incs "")
set(_mio_core_sys_incs "")
set(_mio_core_libs "")
set(_mio_core_copts "")
set(_mio_core_lopts "")

# Several operations (interpolate's barycentric weighted sum, merge/partition's
# weighted accumulations, ...) are pinned byte-identical against a pure-Python/
# numpy twin, which never fuses a multiply-add into one rounding step. x86_64
# has no FMA instruction unless a target flag (-mfma/-march=...) opts in, so
# this was silently never an issue on the Linux/Windows CI legs -- but AArch64
# (e.g. GitHub's arm64 macos-latest runners) has FMA in baseline hardware, and
# Clang's default -ffp-contract=on permits fusing `acc = acc + w * v` within a
# single expression, changing the rounding by up to 1 ulp relative to numpy's
# separately-rounded multiply and add (this is exactly what broke
# tests/python/test_interpolate.py::test_cpp_matches_python on macOS). Disable
# contraction outright so this class of expression rounds identically on every
# target; there is no MSVC equivalent needed since /fp:precise (the default)
# never contracts.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  list(APPEND _mio_core_copts -ffp-contract=off)
elseif(MSVC)
  list(APPEND _mio_core_copts /fp:precise)
endif()

# Profile-guided optimisation (roadmap 5.12). Two stages in ONE build directory:
# configure with -DMESHIOPLUSPLUS_PGO=GENERATE, build, run a training workload
# (meshioplusplus_bench_ops --tier M, benchmark/bench.py), then reconfigure the
# same directory with -DMESHIOPLUSPLUS_PGO=USE and rebuild. The directory has
# to be the same because GCC names a profile after the object's path. Off by
# default; doc/benchmarks.md ("Profile-guided optimisation") records what it
# gains and whether the release builds use it. Clang needs the raw profiles
# merged first (llvm-profdata merge -o <dir>/merged.profdata <dir>/*.profraw).
# MSVC is not wired (/GENPROFILE and /USEPROFILE are untested here).
set(MESHIOPLUSPLUS_PGO "OFF" CACHE STRING "Profile-guided optimisation stage: OFF, GENERATE or USE")
set_property(CACHE MESHIOPLUSPLUS_PGO PROPERTY STRINGS OFF GENERATE USE)
set(MESHIOPLUSPLUS_PGO_DIR "${CMAKE_BINARY_DIR}/pgo" CACHE PATH "Where the PGO profiles are written and read")
if(NOT MESHIOPLUSPLUS_PGO STREQUAL "OFF")
  if(NOT MESHIOPLUSPLUS_PGO STREQUAL "GENERATE" AND NOT MESHIOPLUSPLUS_PGO STREQUAL "USE")
    message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_PGO must be OFF, GENERATE or USE, not '${MESHIOPLUSPLUS_PGO}'")
  endif()
  file(MAKE_DIRECTORY "${MESHIOPLUSPLUS_PGO_DIR}")
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    if(MESHIOPLUSPLUS_PGO STREQUAL "GENERATE")
      list(APPEND _mio_core_copts -fprofile-generate -fprofile-update=atomic
           "-fprofile-dir=${MESHIOPLUSPLUS_PGO_DIR}")
      list(APPEND _mio_core_lopts -fprofile-generate)
    else()
      list(APPEND _mio_core_copts -fprofile-use -fprofile-correction -Wno-missing-profile
           "-fprofile-dir=${MESHIOPLUSPLUS_PGO_DIR}")
      list(APPEND _mio_core_lopts -fprofile-use)
    endif()
  elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    if(MESHIOPLUSPLUS_PGO STREQUAL "GENERATE")
      list(APPEND _mio_core_copts "-fprofile-instr-generate=${MESHIOPLUSPLUS_PGO_DIR}/%p.profraw")
      list(APPEND _mio_core_lopts "-fprofile-instr-generate=${MESHIOPLUSPLUS_PGO_DIR}/%p.profraw")
    else()
      list(APPEND _mio_core_copts "-fprofile-instr-use=${MESHIOPLUSPLUS_PGO_DIR}/merged.profdata")
    endif()
  else()
    message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_PGO is wired for GCC and Clang only (not ${CMAKE_CXX_COMPILER_ID})")
  endif()
  message(STATUS "meshio++: profile-guided optimisation: ${MESHIOPLUSPLUS_PGO} (${MESHIOPLUSPLUS_PGO_DIR})")
endif()

# On MSVC, /MT vs /MD is a *compile*-time flag baked into each .obj (unlike
# GNU's -static-libgcc/-static-libstdc++, which is link-only) -- every object
# library feeding a static-runtime final link must be compiled with the same
# setting, or the link fails with unresolved __imp_-prefixed CRT externals
# (nearbyint/isnan/ecvt_s/... -- the dynamic-CRT objects expect an import lib
# that a static-CRT link doesn't provide). Never applied when building the
# Python extension: pybind11 modules must always match the interpreter's own
# (dynamic) CRT, and Windows wheels never set MESHIOPLUSPLUS_STATIC_RUNTIME.
if(MESHIOPLUSPLUS_STATIC_RUNTIME AND MSVC AND NOT MESHIOPLUSPLUS_BUILD_PYTHON)
  set_property(TARGET meshioplusplus_core_obj PROPERTY
    MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
endif()
list(APPEND _mio_core_incs
     $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/include>
     $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

# pugixml is vendored and reached by four format .cpp files only -- no installed
# header names a pugi:: type (`grep -r 'pugi::' src/cpp/include` is empty), so
# this is PRIVATE. A PUBLIC entry would put the vendored copy on every consumer's
# include path once the C++ API is installed, colliding with a consumer that
# vendors its own pugixml (Kratos does).
list(APPEND _mio_core_sys_incs
     ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/third_party/pugixml)

if(EMSCRIPTEN)
  # Emscripten disables JS-catchable C++ exceptions by default (an uncaught
  # exception calls abort() instead of unwinding into a JS Error) -- readers/
  # writers here throw ReadError/WriteError routinely (e.g. on an unsupported
  # construct), and bindings/wasm/js_bindings.cpp relies on those surfacing as
  # normal catchable JS exceptions. -fwasm-exceptions enables the native Wasm
  # exception-handling proposal (supported by all current browsers/Node),
  # which is faster than the legacy JS-longjmp emulation and needs no
  # separate -sDISABLE_EXCEPTION_CATCHING= linker flag. Applied PUBLIC so both
  # the compile step (here) and whatever links these objects inherit it.
  list(APPEND _mio_core_copts "-fwasm-exceptions")
  list(APPEND _mio_core_lopts "-fwasm-exceptions")
endif()

# --------------------------------------------------------------------------
# gcov/lcov instrumentation for the coverage CI job. OFF by default, so a
# normal `pip install` never pays for it. Applied PUBLIC so every consumer of
# these objects (_core, meshioplusplus_tests) is instrumented and emits into
# the same .gcno/.gcda set -- that is what lets one lcov capture cover the C++
# core as exercised by BOTH the GoogleTest binary and the pytest suite.
# -fprofile-update=atomic is required: meshioplusplus::parallel_for runs the
# instrumented loops on several threads, and the default non-atomic counter
# updates race and silently under-count.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_COVERAGE "Instrument the C++ core for gcov/lcov coverage" OFF)
if(MESHIOPLUSPLUS_COVERAGE)
  if(NOT (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang"))
    message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_COVERAGE needs GCC or Clang, got ${CMAKE_CXX_COMPILER_ID}")
  endif()
  message(STATUS "meshio++: coverage instrumentation ON (--coverage, -O0)")
  list(APPEND _mio_core_copts --coverage -O0 -g -fprofile-update=atomic)
  list(APPEND _mio_core_lopts --coverage)
endif()

# --------------------------------------------------------------------------
# Compiler warnings for meshio++'s own sources (roadmap 3.6). Off by default.
# The flags are applied PRIVATE, per target, at the end of this file: unlike
# the coverage and sanitizer flags above they must never reach the exported
# INTERFACE_COMPILE_OPTIONS of the installed targets, or they would turn on in
# every consumer's build. Vendored code (pugixml, gidpost) is compiled with
# -w, and the third-party include directories are SYSTEM ones.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_WARNINGS "Compile meshio++'s own sources with -Wall -Wextra (/W4 on MSVC)" OFF)
option(MESHIOPLUSPLUS_WARNINGS_AS_ERRORS "Make those warnings errors (needs MESHIOPLUSPLUS_WARNINGS)" OFF)
if(MESHIOPLUSPLUS_WARNINGS_AS_ERRORS AND NOT MESHIOPLUSPLUS_WARNINGS)
  message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_WARNINGS_AS_ERRORS needs MESHIOPLUSPLUS_WARNINGS=ON")
endif()

# CORE as the second argument adds the parsing-code set of roadmap 3.6.4 on top: the
# library's own sources (not the tests, the benchmarks or the Python bindings).
function(meshioplusplus_target_warnings target)
  if(NOT MESHIOPLUSPLUS_WARNINGS OR NOT TARGET ${target})
    return()
  endif()
  get_target_property(_type ${target} TYPE)
  if(_type STREQUAL "INTERFACE_LIBRARY")
    return()
  endif()
  set(_cxx_only_flags "")
  if(MSVC)
    set(_flags /W4)
    if(MESHIOPLUSPLUS_WARNINGS_AS_ERRORS)
      list(APPEND _flags /WX)
    endif()
    target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
  else()
    set(_flags -Wall -Wextra)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
      list(APPEND _flags -Wthread-safety)
    endif()
    # GCC 13's -Wdangling-reference flags a call that returns a reference derived
    # from one argument while another argument is a temporary (a `"x" + s` message
    # beside a `const JsonValue&` parameter); GCC 14 narrowed the heuristic.
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 14)
      list(APPEND _cxx_only_flags -Wno-dangling-reference)
      # GCC < 14 also reports -Warray-bounds inside libstdc++'s sort and heap headers
      # for small std::array keys, and -Wfree-nonheap-object on a std::vector's
      # reallocation (GCC bugs 105329, 108861 and their duplicates).
      list(APPEND _cxx_only_flags -Wno-array-bounds -Wno-free-nonheap-object)
    endif()
    if("CORE" IN_LIST ARGN)
      # -Wformat=2 minus -Wformat-nonliteral: the ten snprintf_c calls with a runtime
      # format (a user-chosen precision) are by design. -Wnull-dereference is left out:
      # it needs the optimiser and reports libstdc++ internals on GCC 13.
      list(APPEND _cxx_only_flags -Wshadow -Wold-style-cast -Wformat -Wformat-security
                                  -Wimplicit-fallthrough -Wconversion -Wsign-conversion)
    endif()
    # A designated initializer that leaves members at their defaults (`{.mDensity = 2.0}`)
    # is how the option structs are built; GCC < 14 and Clang both report the skipped
    # members under -Wextra.
    list(APPEND _cxx_only_flags -Wno-missing-field-initializers)
    if(MESHIOPLUSPLUS_WARNINGS_AS_ERRORS)
      list(APPEND _flags -Werror)
    endif()
  endif()
  # Only C and C++ sources: the Fortran module has its own compiler flags.
  target_compile_options(${target} PRIVATE
    "$<$<COMPILE_LANGUAGE:CXX>:${_flags};${_cxx_only_flags}>"
    "$<$<COMPILE_LANGUAGE:C>:${_flags}>")
endfunction()

# --------------------------------------------------------------------------
# Hardened standard library (roadmap 3.9.3): turns an out-of-range operator[],
# front() of an empty container and the like into an abort. libstdc++ takes
# _GLIBCXX_ASSERTIONS; libc++ takes the extensive hardening mode. PRIVATE and
# per target, like the warnings above: a consumer's own standard-library
# configuration is not ours to change (and a mismatch of these macros between
# translation units is an ODR hazard for the inline code in installed headers).
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_HARDENED_STL "Build meshio++'s own sources with standard-library assertions" OFF)

function(meshioplusplus_target_hardened_stl target)
  if(NOT MESHIOPLUSPLUS_HARDENED_STL OR NOT TARGET ${target})
    return()
  endif()
  get_target_property(_type ${target} TYPE)
  if(_type STREQUAL "INTERFACE_LIBRARY")
    return()
  endif()
  if(MSVC)
    return()  # MSVC's checked iterators are a Debug-configuration default
  endif()
  # The library is chosen by the compiler's -stdlib, so both macros are defined:
  # each standard library ignores the other's.
  target_compile_definitions(${target} PRIVATE
    "$<$<COMPILE_LANGUAGE:CXX>:_GLIBCXX_ASSERTIONS>"
    "$<$<COMPILE_LANGUAGE:CXX>:_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_EXTENSIVE>")
endfunction()

# --------------------------------------------------------------------------
# Release binary hardening (roadmap 3.17.4): opt-in PRIVATE compile/link
# hardening for released CLI binaries and wheels. Never exported to consumers.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_HARDENING
       "Build meshio++'s own targets with release binary hardening flags (PRIVATE)" OFF)

function(meshioplusplus_target_hardening target)
  if(NOT MESHIOPLUSPLUS_HARDENING OR NOT TARGET ${target} OR EMSCRIPTEN)
    return()
  endif()
  get_target_property(_type ${target} TYPE)
  if(_type STREQUAL "INTERFACE_LIBRARY")
    return()
  endif()
  if(MSVC)
    target_compile_options(${target} PRIVATE
      "$<$<COMPILE_LANGUAGE:CXX>:/guard:cf;/Qspectre>"
      "$<$<COMPILE_LANGUAGE:C>:/guard:cf;/Qspectre>")
    if(NOT _type STREQUAL "OBJECT_LIBRARY" AND NOT _type STREQUAL "STATIC_LIBRARY")
      target_link_options(${target} PRIVATE /GUARD:CF)
    endif()
  elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set(_h_copts -fstack-protector-strong)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
      list(APPEND _h_copts -fcf-protection=full)
    elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)$" AND NOT APPLE)
      # Apple clang rejects -mbranch-protection= for arm64-apple-darwin (it uses
      # arm64e pointer authentication instead), which failed the macOS wheel build.
      list(APPEND _h_copts -mbranch-protection=standard)
    endif()
    # _FORTIFY_SOURCE requires optimization; skip on Debug / -O0 builds.
    target_compile_options(${target} PRIVATE
      "$<$<COMPILE_LANGUAGE:CXX>:${_h_copts}>"
      "$<$<COMPILE_LANGUAGE:C>:${_h_copts}>"
      "$<$<AND:$<NOT:$<CONFIG:Debug>>,$<OR:$<COMPILE_LANGUAGE:CXX>,$<COMPILE_LANGUAGE:C>>>:-U_FORTIFY_SOURCE;-D_FORTIFY_SOURCE=3>")
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT _type STREQUAL "OBJECT_LIBRARY"
       AND NOT _type STREQUAL "STATIC_LIBRARY")
      target_link_options(${target} PRIVATE -Wl,-z,relro,-z,now)
    endif()
  endif()
endfunction()

# --------------------------------------------------------------------------
# Sanitizers for the cpp-sanitize CI job and local triage (doc/fuzzing.md).
# A ;-list such as "address;undefined". Applied PUBLIC like the coverage
# flags, so the GoogleTest binary, the C API objects and the fuzz/replay
# drivers are all instrumented. UBSan is made fatal (-fno-sanitize-recover):
# a report that only prints would pass ctest. Python is refused by default
# unless MESHIOPLUSPLUS_SANITIZE_PYTHON=ON is explicitly set (a sanitized
# _core needs the sanitizer runtime LD_PRELOADed into the interpreter).
#
# MESHIOPLUSPLUS_BUILD_FUZZERS (Clang) builds the libFuzzer reader target
# (tests/fuzz/). It needs the *core* compiled with -fsanitize=fuzzer-no-link
# -- coverage feedback from the harness alone would be blind to the parsers --
# and defaults the sanitizers to address;undefined when none are named.
# --------------------------------------------------------------------------
set(MESHIOPLUSPLUS_SANITIZE "" CACHE STRING
    "Sanitizers for the core, tests and C API, e.g. address;undefined (GCC/Clang)")
option(MESHIOPLUSPLUS_SANITIZE_PYTHON
       "Allow MESHIOPLUSPLUS_SANITIZE with MESHIOPLUSPLUS_BUILD_PYTHON (requires LD_PRELOAD)" OFF)
option(MESHIOPLUSPLUS_BUILD_FUZZERS "Build the libFuzzer reader targets (Clang)" OFF)
set(MESHIOPLUSPLUS_FUZZING_ENGINE "" CACHE STRING
    "External fuzzing engine link arguments (OSS-Fuzz's LIB_FUZZING_ENGINE)")
set(_mio_sanitize_list "${MESHIOPLUSPLUS_SANITIZE}")
if(MESHIOPLUSPLUS_BUILD_FUZZERS)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_BUILD_FUZZERS needs Clang (libFuzzer), "
                        "got ${CMAKE_CXX_COMPILER_ID}; configure with CXX=clang++")
  endif()
  if(NOT _mio_sanitize_list AND NOT MESHIOPLUSPLUS_FUZZING_ENGINE)
    set(_mio_sanitize_list "address;undefined")
  endif()
  if(NOT MESHIOPLUSPLUS_FUZZING_ENGINE)
    # tests/fuzz/coverage_ignorelist.txt names the numeric kernels whose loops
    # coverage would only slow down (the sanitizers still instrument them).
    list(APPEND _mio_core_copts -fsanitize=fuzzer-no-link
         "-fsanitize-coverage-ignorelist=${CMAKE_CURRENT_SOURCE_DIR}/tests/fuzz/coverage_ignorelist.txt")
  endif()
endif()
if(_mio_sanitize_list)
  if(NOT (CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang"))
    message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_SANITIZE needs GCC or Clang, got ${CMAKE_CXX_COMPILER_ID}")
  endif()
  if(EMSCRIPTEN)
    message(FATAL_ERROR "meshio++: sanitizers and fuzzers are not supported with Emscripten")
  endif()
  if(MESHIOPLUSPLUS_BUILD_PYTHON AND NOT MESHIOPLUSPLUS_SANITIZE_PYTHON)
    message(FATAL_ERROR "meshio++: sanitizers with Python require -DMESHIOPLUSPLUS_SANITIZE_PYTHON=ON "
                        "(and LD_PRELOAD of the sanitizer runtime), or -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF")
  endif()
  string(REPLACE ";" "," _mio_sanitize "${_mio_sanitize_list}")
  message(STATUS "meshio++: sanitizers ON (-fsanitize=${_mio_sanitize})")
  list(APPEND _mio_core_copts -fsanitize=${_mio_sanitize} -fno-omit-frame-pointer -g)
  list(APPEND _mio_core_lopts -fsanitize=${_mio_sanitize})
  if(_mio_sanitize_list MATCHES "undefined")
    list(APPEND _mio_core_copts -fno-sanitize-recover=undefined)
  endif()
  if(_mio_sanitize_list MATCHES "memory")
    list(APPEND _mio_core_copts -fsanitize-memory-track-origins=2)
  endif()
endif()

if(MESHIOPLUSPLUS_WITH_ZLIB AND EMSCRIPTEN)
  message(STATUS "meshio++: VTU zlib compression enabled (Emscripten -sUSE_ZLIB=1 port)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_ZLIB)
  list(APPEND _mio_core_copts "-sUSE_ZLIB=1")
  list(APPEND _mio_core_lopts "-sUSE_ZLIB=1")
elseif(MESHIOPLUSPLUS_WITH_ZLIB AND ZLIB_FOUND)
  message(STATUS "meshio++: VTU zlib compression enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_ZLIB)
  list(APPEND _mio_core_libs ZLIB::ZLIB)
else()
  message(STATUS "meshio++: zlib not found/disabled - VTU zlib falls back to Python")
endif()

if(MESHIOPLUSPLUS_WITH_ZSTD AND (zstd_FOUND OR ZSTD_LIBRARY))
  message(STATUS "meshio++: VTK XML zstd compression enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_ZSTD)
  # A static-only install (the full wasm prefix) exports no shared target.
  if(TARGET zstd::libzstd_static AND MESHIOPLUSPLUS_PREFER_STATIC_DEPS)
    list(APPEND _mio_core_libs zstd::libzstd_static)
  elseif(TARGET zstd::libzstd_shared)
    list(APPEND _mio_core_libs zstd::libzstd_shared)
  elseif(TARGET zstd::libzstd_static)
    list(APPEND _mio_core_libs zstd::libzstd_static)
  elseif(TARGET zstd::libzstd)
    list(APPEND _mio_core_libs zstd::libzstd)
  else()
    list(APPEND _mio_core_incs ${ZSTD_INCLUDE_DIR})
    list(APPEND _mio_core_libs ${ZSTD_LIBRARY})
  endif()
elseif(MESHIOPLUSPLUS_WITH_ZSTD)
  message(STATUS "meshio++: zstd requested but not found - zstd files fall back to Python")
endif()

if(MESHIOPLUSPLUS_WITH_LZ4 AND (lz4_FOUND OR LZ4_LIBRARY))
  message(STATUS "meshio++: VTK XML lz4 compression enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_LZ4)
  if(TARGET LZ4::lz4_static AND MESHIOPLUSPLUS_PREFER_STATIC_DEPS)
    list(APPEND _mio_core_libs LZ4::lz4_static)
  elseif(TARGET LZ4::lz4_shared)
    list(APPEND _mio_core_libs LZ4::lz4_shared)
  elseif(TARGET LZ4::lz4_static)
    list(APPEND _mio_core_libs LZ4::lz4_static)
  elseif(TARGET LZ4::lz4)
    list(APPEND _mio_core_libs LZ4::lz4)
  else()
    list(APPEND _mio_core_incs ${LZ4_INCLUDE_DIR})
    list(APPEND _mio_core_libs ${LZ4_LIBRARY})
  endif()
elseif(MESHIOPLUSPLUS_WITH_LZ4)
  message(STATUS "meshio++: lz4 requested but not found - lz4 files fall back to Python")
endif()

if(MESHIOPLUSPLUS_WITH_DRACO AND draco_FOUND)
  message(STATUS "meshio++: Draco glTF decoding enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_DRACO)
  if(TARGET draco::draco_static AND MESHIOPLUSPLUS_PREFER_STATIC_DEPS)
    list(APPEND _mio_core_libs draco::draco_static)
  elseif(TARGET draco::draco)
    list(APPEND _mio_core_libs draco::draco)
  else()
    list(APPEND _mio_core_libs draco::draco_static)
  endif()
elseif(MESHIOPLUSPLUS_WITH_DRACO)
  message(STATUS "meshio++: Draco requested but not found - Draco glTF stays refused")
endif()
if(MESHIOPLUSPLUS_WITH_MESHOPT AND meshoptimizer_FOUND)
  message(STATUS "meshio++: meshopt glTF compression enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_MESHOPT)
  list(APPEND _mio_core_libs meshoptimizer::meshoptimizer)
elseif(MESHIOPLUSPLUS_WITH_MESHOPT)
  message(STATUS "meshio++: meshoptimizer requested but not found - meshopt glTF stays refused")
endif()
if(MESHIOPLUSPLUS_WITH_LAZ AND NOT EMSCRIPTEN AND (TARGET lazperf::lazperf OR TARGET lazperf OR (LAZPERF_INCLUDE_DIR AND LAZPERF_LIBRARY)))
  message(STATUS "meshio++: LAZ point-cloud codec enabled (lazperf)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_LAZ)
  if(TARGET lazperf::lazperf)
    list(APPEND _mio_core_libs lazperf::lazperf)
  elseif(TARGET lazperf)
    list(APPEND _mio_core_libs lazperf)
  else()
    list(APPEND _mio_core_libs ${LAZPERF_LIBRARY})
  endif()
  if(LAZPERF_INCLUDE_DIR)
    list(APPEND _mio_core_sys_incs ${LAZPERF_INCLUDE_DIR})
  endif()
elseif(MESHIOPLUSPLUS_WITH_LAZ)
  message(STATUS "meshio++: lazperf requested but not found - LAZ stays refused in core")
endif()
if(MESHIOPLUSPLUS_WITH_E57 AND NOT EMSCRIPTEN AND (E57Format_FOUND OR (E57FORMAT_INCLUDE_DIR AND E57FORMAT_LIBRARY)))
  message(STATUS "meshio++: E57 point-cloud format enabled (libE57Format)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_E57)
  if(TARGET E57Format)
    list(APPEND _mio_core_libs E57Format)
  else()
    list(APPEND _mio_core_sys_incs ${E57FORMAT_INCLUDE_DIR})
    list(APPEND _mio_core_libs ${E57FORMAT_LIBRARY})
  endif()
elseif(MESHIOPLUSPLUS_WITH_E57)
  message(STATUS "meshio++: libE57Format requested but not found - E57 stays refused in core")
endif()

if(MESHIOPLUSPLUS_WITH_LZMA AND LIBLZMA_FOUND AND NOT EMSCRIPTEN)
  message(STATUS "meshio++: VTK XML lzma compression enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_LZMA)
  list(APPEND _mio_core_libs LibLZMA::LibLZMA)
elseif(MESHIOPLUSPLUS_WITH_LZMA)
  message(STATUS "meshio++: lzma requested but not found - lzma files fall back to Python")
endif()

if(MESHIOPLUSPLUS_WITH_BZIP2 AND EMSCRIPTEN AND MESHIOPLUSPLUS_WASM_FULL)
  message(STATUS "meshio++: bzip2 enabled (libMesh .bz2 meshes, Emscripten -sUSE_BZIP2=1 port)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_BZIP2)
  list(APPEND _mio_core_copts "-sUSE_BZIP2=1")
  list(APPEND _mio_core_lopts "-sUSE_BZIP2=1")
elseif(MESHIOPLUSPLUS_WITH_BZIP2 AND BZIP2_FOUND)
  message(STATUS "meshio++: bzip2 enabled (libMesh .bz2 meshes)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_BZIP2)
  list(APPEND _mio_core_libs BZip2::BZip2)
elseif(MESHIOPLUSPLUS_WITH_BZIP2)
  message(STATUS "meshio++: bzip2 requested but not found - .bz2 files fall back to Python")
endif()

if(MESHIOPLUSPLUS_WITH_ADIOS2 AND _mio_adios2_target)
  message(STATUS "meshio++: ADIOS2 enabled (DOLFINx VTX .bp, ADIOS2 ${ADIOS2_VERSION})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_ADIOS2)
  list(APPEND _mio_core_libs ${_mio_adios2_target})
elseif(MESHIOPLUSPLUS_WITH_ADIOS2)
  message(STATUS "meshio++: ADIOS2 requested but not found (set ADIOS2_DIR) - "
                 ".bp directories fall back to Python's adios2 package")
endif()

if(MESHIOPLUSPLUS_WITH_TECIO AND TECIO_INCLUDE_DIR AND TECIO_LIBRARY)
  message(STATUS "meshio++: TecIO enabled (Tecplot .szplt, ${TECIO_LIBRARY})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_TECIO)
  list(APPEND _mio_core_incs ${TECIO_INCLUDE_DIR})
  list(APPEND _mio_core_libs ${TECIO_LIBRARY})
  if(TARGET Threads::Threads)
    list(APPEND _mio_core_libs Threads::Threads)
  endif()
elseif(MESHIOPLUSPLUS_WITH_TECIO)
  message(STATUS "meshio++: TecIO requested but not found (set TECIO_ROOT) - "
                 ".szplt files fall back to Python's ctypes path")
endif()

if(MESHIOPLUSPLUS_WITH_KAHIP AND KAHIP_FOUND)
  message(STATUS "meshio++: KaHIP partition backend enabled (${KAHIP_LIBRARIES})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_KAHIP)
  list(APPEND _mio_core_libs kahip::kahip)
elseif(MESHIOPLUSPLUS_WITH_KAHIP)
  message(STATUS "meshio++: KaHIP requested but not found (set KAHIP_ROOT) - "
                 "partition method 'kahip' will raise")
endif()

if(MESHIOPLUSPLUS_WITH_CUTCELLS AND TARGET CUTCELLS::cutcells)
  message(STATUS "meshio++: CutCells cutting backend enabled (${CutCells_VERSION})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_CUTCELLS)
  list(APPEND _mio_core_libs CUTCELLS::cutcells)
elseif(MESHIOPLUSPLUS_WITH_CUTCELLS)
  message(STATUS "meshio++: CutCells requested but not found (set CUTCELLS_ROOT) - "
                 "cut_level_set and cut_quadrature will raise")
endif()

# A provider (providers.hpp) compiled into the core: its sources join the core's,
# and reach the private headers (detail/...) from src/cpp/src. A split build
# leaves the option off and builds the same sources into the add-on instead
# (cmake/addon_<name>.cmake).
macro(meshioplusplus_add_provider_sources name)
  file(GLOB _mio_provider_sources src/cpp/providers/${name}/*.cpp)
  list(APPEND MESHIOPLUSPLUS_CORE_SOURCES ${_mio_provider_sources})
  target_sources(meshioplusplus_core_obj PRIVATE ${_mio_provider_sources})
  list(APPEND _mio_core_priv_incs ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/src)
endmacro()

if(MESHIOPLUSPLUS_WITH_METIS AND METIS_INCLUDE_DIR AND METIS_LIBRARY)
  message(STATUS "meshio++: METIS graph partitioner provider enabled (${METIS_LIBRARY})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_METIS)
  list(APPEND _mio_core_priv_incs ${METIS_INCLUDE_DIR})
  list(APPEND _mio_core_libs ${METIS_LIBRARY})
  meshioplusplus_add_provider_sources(metis)
elseif(MESHIOPLUSPLUS_WITH_METIS)
  message(STATUS "meshio++: METIS requested but not found (set METIS_ROOT) - "
                 "partition method 'metis' will raise")
endif()

if(MESHIOPLUSPLUS_WITH_SCOTCH AND SCOTCH_INCLUDE_DIR AND SCOTCH_LIBRARY)
  message(STATUS "meshio++: Scotch graph partitioner provider enabled (${SCOTCH_LIBRARY})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_SCOTCH)
  list(APPEND _mio_core_priv_incs ${SCOTCH_INCLUDE_DIR})
  list(APPEND _mio_core_libs ${SCOTCH_LIBRARY})
  if(SCOTCHERR_LIBRARY)
    list(APPEND _mio_core_libs ${SCOTCHERR_LIBRARY})
  endif()
  meshioplusplus_add_provider_sources(scotch)
elseif(MESHIOPLUSPLUS_WITH_SCOTCH)
  message(STATUS "meshio++: Scotch requested but not found (set SCOTCH_ROOT) - "
                 "partition method 'scotch' will raise")
endif()

if(MESHIOPLUSPLUS_WITH_PROJ AND (TARGET PROJ::proj OR (PROJ_INCLUDE_DIR AND PROJ_LIBRARY)))
  message(STATUS "meshio++: PROJ coordinate reference system provider enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_PROJ)
  if(TARGET PROJ::proj)
    list(APPEND _mio_core_libs PROJ::proj)
  else()
    list(APPEND _mio_core_priv_incs ${PROJ_INCLUDE_DIR})
    list(APPEND _mio_core_libs ${PROJ_LIBRARY})
  endif()
  meshioplusplus_add_provider_sources(proj)
elseif(MESHIOPLUSPLUS_WITH_PROJ)
  message(STATUS "meshio++: PROJ requested but not found (set PROJ_ROOT) - "
                 "convert_coordinates(system='crs') will decline to the Python twin")
endif()

if(MESHIOPLUSPLUS_WITH_MANIFOLD AND TARGET manifold::manifold)
  message(STATUS "meshio++: Manifold boolean provider enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_MANIFOLD)
  list(APPEND _mio_core_libs manifold::manifold)
  meshioplusplus_add_provider_sources(manifold)
elseif(MESHIOPLUSPLUS_WITH_MANIFOLD)
  message(STATUS "meshio++: Manifold requested but not found (set MANIFOLD_ROOT) - "
                 "mesh_boolean will raise unless a provider is registered")
endif()

if(MESHIOPLUSPLUS_WITH_OPENVDB AND TARGET OpenVDB::openvdb)
  message(STATUS "meshio++: OpenVDB (.vdb) sparse-volume provider enabled (${OpenVDB_VERSION})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_OPENVDB)
  list(APPEND _mio_core_libs OpenVDB::openvdb)
  meshioplusplus_add_provider_sources(openvdb)
elseif(MESHIOPLUSPLUS_WITH_OPENVDB)
  message(STATUS "meshio++: OpenVDB requested but not found (set OPENVDB_ROOT) - "
                 "read_openvdb/write_openvdb will raise unless a provider is registered")
endif()

if(MESHIOPLUSPLUS_WITH_NETGEN AND NETGEN_FOUND)
  message(STATUS "meshio++: Netgen tetrahedralize backend enabled (${NETGEN_LIBRARIES})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_NETGEN
       MESHIOPLUSPLUS_NETGEN_VERSION="${MESHIOPLUSPLUS_NETGEN_VERSION}")
  list(APPEND _mio_core_libs netgen::nglib)
  meshioplusplus_add_provider_sources(netgen)
elseif(MESHIOPLUSPLUS_WITH_NETGEN)
  message(STATUS "meshio++: Netgen requested but not found (set NETGEN_ROOT) - "
                 "tetrahedralize will raise")
endif()

# The MMG library linked: the shared one, or under Emscripten for the full
# artifact the static one (a wasm module has no shared libraries to load).
set(_mio_mmg_target "")
if(MESHIOPLUSPLUS_WITH_MMG AND TARGET Mmg::libmmg_so AND NOT EMSCRIPTEN)
  set(_mio_mmg_target Mmg::libmmg_so)
elseif(MESHIOPLUSPLUS_WITH_MMG AND TARGET Mmg::libmmg_a AND EMSCRIPTEN
       AND MESHIOPLUSPLUS_WASM_FULL)
  set(_mio_mmg_target Mmg::libmmg_a)
endif()
if(_mio_mmg_target)
  include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/MmgProbe.cmake)
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_MMG
       MESHIOPLUSPLUS_MMG_VERSION="${_mio_mmg_version}")
  list(APPEND _mio_core_libs ${_mio_mmg_target})
  meshioplusplus_add_provider_sources(mmg)
  if(_mio_mmg_int64)
    list(APPEND _mio_core_defs MESHIOPLUSPLUS_MMG_INT64)
  endif()
  if(_mio_mmg_elas)
    list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_MMG_ELAS)
    # libmmg needs libElas (and its libCommons) but records no RPATH to them:
    # link them by path, so every target resolves...
    list(APPEND _mio_core_libs ${_mio_mmg_elas_libs})
    # ...and let a target that reaches libmmg only through a shared library
    # (the Fortran test, a consumer's executable) find them at link time.
    if(UNIX AND NOT APPLE)
      add_link_options("LINKER:-rpath-link,${_mio_mmg_libdir}")
    endif()
    set(_mio_mmg_with "with ELAS")
  else()
    set(_mio_mmg_with "without ELAS: move will raise")
  endif()
  message(STATUS "meshio++: MMG backend enabled (${_mio_mmg_lib}, ${_mio_mmg_with})")
elseif(MESHIOPLUSPLUS_WITH_MMG AND TARGET Mmg::libmmg_a)
  message(STATUS "meshio++: MMG found as a static library only - it is linked "
                 "dynamically or not at all (rebuild it with BUILD_SHARED_LIBS=ON); "
                 "adapt, discretize_levelset, mesh_domain and move will raise")
elseif(MESHIOPLUSPLUS_WITH_MMG)
  message(STATUS "meshio++: MMG requested but not found (set mmg_DIR) - "
                 "adapt, discretize_levelset, mesh_domain and move will raise")
endif()

if(MESHIOPLUSPLUS_WITH_OCCT AND _mio_occt_libs)
  message(STATUS "meshio++: OpenCASCADE ${OpenCASCADE_VERSION} enabled (fit_cad, STEP/IGES reading)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_OCCT)
  # Only providers/occt/ includes OCCT headers, and some packagings (Debian's)
  # export toolkit targets without include directories: add them privately,
  # as system headers so their deprecation warnings stay theirs.
  list(APPEND _mio_core_sys_incs ${OpenCASCADE_INCLUDE_DIR})
  list(APPEND _mio_core_defs ${_mio_occt_defs})
  list(APPEND _mio_core_libs ${_mio_occt_link})
  meshioplusplus_add_provider_sources(occt)
elseif(MESHIOPLUSPLUS_REQUIRE_OCCT)
  message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_REQUIRE_OCCT is set but OpenCASCADE 7.6 or later "
                      "was not found (build one with build/build-occt.sh and set OpenCASCADE_DIR)")
elseif(MESHIOPLUSPLUS_WITH_OCCT AND _mio_probe_optional)
  message(STATUS "meshio++: OpenCASCADE not found (set OpenCASCADE_DIR) - fit_cad falls back to "
                 "its kernel-free native backend and STEP/IGES reading will raise")
endif()

# The full wasm artifact never drops a library it was asked for: a name in
# its availableFormats()/has*() reporters that is not linked would be a lie.
# configure-wasm.sh --without-occt leaves OpenCASCADE unrequested instead.
if(MESHIOPLUSPLUS_WASM_FULL)
  foreach(_mio_full_lib OCCT ZSTD LZ4 MESHOPT DRACO BZIP2 NETGEN MMG KAHIP)
    if(MESHIOPLUSPLUS_WITH_${_mio_full_lib} AND NOT "MESHIOPLUSPLUS_HAS_${_mio_full_lib}" IN_LIST _mio_core_defs)
      message(FATAL_ERROR
              "meshio++: the full wasm artifact asks for ${_mio_full_lib} but its wasm32 build was "
              "not found on CMAKE_FIND_ROOT_PATH (run build/build-wasm-deps.sh --full)")
    endif()
  endforeach()
endif()

if(MESHIOPLUSPLUS_WITH_CGNSLIB AND NOT MESHIOPLUSPLUS_WITH_HDF5)
  message(FATAL_ERROR
          "meshio++: MESHIOPLUSPLUS_WITH_CGNSLIB needs MESHIOPLUSPLUS_WITH_HDF5=ON - "
          "the cgnslib backend augments the HDF5-backed CGNS format, it does not replace it.")
endif()
# A cgnslib built against an HDF5 that FindHDF5 found (Ubuntu's, which ships no
# CMake config) exports its HDF5 dependency as the bare names `hdf5-shared` /
# `hdf5-static` without declaring them, so the link asks for `-lhdf5-shared`.
# Stand them in for the HDF5 found above (roadmap 7.1.4: the cgnslib CI leg).
if(MESHIOPLUSPLUS_WITH_CGNSLIB AND HDF5_FOUND)
  foreach(_mio_cgns_hdf5 hdf5-shared hdf5-static)
    if(NOT TARGET ${_mio_cgns_hdf5})
      add_library(${_mio_cgns_hdf5} INTERFACE IMPORTED)
      target_link_libraries(${_mio_cgns_hdf5} INTERFACE ${HDF5_C_LIBRARIES})
    endif()
  endforeach()
endif()
if(MESHIOPLUSPLUS_WITH_CGNSLIB AND MESHIOPLUSPLUS_PREFER_STATIC_DEPS AND TARGET CGNS::cgns_static)
  message(STATUS "meshio++: cgnslib CGNS backend enabled (static)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_CGNSLIB)
  list(APPEND _mio_core_libs CGNS::cgns_static)
elseif(MESHIOPLUSPLUS_WITH_CGNSLIB AND TARGET CGNS::cgns_shared)
  message(STATUS "meshio++: cgnslib CGNS backend enabled (shared)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_CGNSLIB)
  list(APPEND _mio_core_libs CGNS::cgns_shared)
elseif(MESHIOPLUSPLUS_WITH_CGNSLIB AND TARGET CGNS::cgns_static)
  message(STATUS "meshio++: cgnslib CGNS backend enabled (static)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_CGNSLIB)
  list(APPEND _mio_core_libs CGNS::cgns_static)
elseif(MESHIOPLUSPLUS_WITH_CGNSLIB AND CGNS_LIBRARY AND CGNS_INCLUDE_DIR)
  message(STATUS "meshio++: cgnslib CGNS backend enabled (${CGNS_LIBRARY})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_CGNSLIB)
  list(APPEND _mio_core_incs ${CGNS_INCLUDE_DIR})
  list(APPEND _mio_core_libs ${CGNS_LIBRARY})
elseif(MESHIOPLUSPLUS_WITH_CGNSLIB)
  message(STATUS "meshio++: cgnslib requested but not found (set CGNS_ROOT) - "
                 "CGNS files in the ADF container will raise by name")
endif()

if(MESHIOPLUSPLUS_WITH_HDF5 AND HDF5_FOUND)
  message(STATUS "meshio++: HDF5 formats enabled (HDF5 ${HDF5_VERSION})")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_HDF5)
  # Prefer the imported target: it makes the exported package RELOCATABLE.
  # Linking ${HDF5_C_LIBRARIES} writes absolute library paths straight into
  # meshioplusplusTargets.cmake, which then only resolves on a machine whose
  # HDF5 sits exactly where this build's did. HDF5::HDF5 instead records a
  # dependency the consumer re-finds locally (see the find_dependency in
  # meshioplusplusConfig.cmake.in). FindHDF5 has provided it since CMake 3.19;
  # older CMake falls back to the historical raw-path behaviour.
  if(TARGET HDF5::HDF5)
    list(APPEND _mio_core_libs HDF5::HDF5)
    set(_mio_hdf5_imported TRUE)
  else()
    list(APPEND _mio_core_incs ${HDF5_INCLUDE_DIRS})
    list(APPEND _mio_core_libs ${HDF5_C_LIBRARIES})
  endif()
  if(HDF5_IS_PARALLEL AND MPI_C_FOUND)
    list(APPEND _mio_core_incs ${MPI_C_INCLUDE_DIRS})
    list(APPEND _mio_core_libs MPI::MPI_C)
    set(_mio_hdf5_needs_mpi TRUE)
  endif()
else()
  message(STATUS "meshio++: HDF5 not found/disabled - HDF5 formats fall back to Python")
endif()

if(MESHIOPLUSPLUS_WITH_NETCDF AND (netCDF_FOUND OR NETCDF_LIBRARY))
  message(STATUS "meshio++: netCDF formats enabled")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_NETCDF)
  if(netCDF_FOUND)
    list(APPEND _mio_core_libs netCDF::netcdf)
  else()
    list(APPEND _mio_core_incs ${NETCDF_INCLUDE_DIR})
    list(APPEND _mio_core_libs ${NETCDF_LIBRARY})
  endif()
else()
  message(STATUS "meshio++: netCDF not found/disabled - Exodus falls back to Python")
endif()

# Eigen (header-only, vendored as a git submodule at src/cpp/third_party/eigen):
# used for the MED Fortran<->C transpose. Optional -- when the submodule is not
# checked out (e.g. an sdist without submodules) the code falls back to the
# hand-written transpose loop. Run `git submodule update --init` to enable it.
option(MESHIOPLUSPLUS_WITH_EIGEN "Use vendored Eigen for the MED transpose" ON)
if(MESHIOPLUSPLUS_WITH_EIGEN AND
   EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/third_party/eigen/Eigen/Dense")
  message(STATUS "meshio++: Eigen enabled (MED transpose)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_EIGEN)
  # PRIVATE, like pugixml: Eigen is reached only by src/cpp/src/formats/med.cpp
  # and no installed header names an Eigen type. It matters more here than for
  # pugixml -- this is a git-submodule path inside the source tree, so exporting
  # it would bake a directory that simply does not exist on a consumer's machine
  # into meshioplusplusTargets.cmake and break find_package() outright.
  list(APPEND _mio_core_sys_incs
       ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/third_party/eigen)
else()
  message(STATUS "meshio++: Eigen not found/disabled - MED transpose uses the plain loop")
endif()

# gidpost's include dir is PRIVATE for pugixml's exact reason above: only
# src/cpp/src/formats/gid.cpp names a GiD_ type, no installed header does, and
# a PUBLIC entry would put the vendored copy on the include path of a
# consumer that vendors its own gidpost -- Kratos does, at
# external_libraries/gidpost. The MACRO is PUBLIC, as with HAS_EIGEN.
if(_mio_gidpost_enabled)
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_GIDPOST)
  if(_mio_gidpost_hdf5)
    list(APPEND _mio_core_defs MESHIOPLUSPLUS_HAS_GIDPOST_HDF5)
    # hdf5c.c calls H5LT* directly (see the MESHIOPLUSPLUS_HDF5_HL_LIBRARY
    # probe above) -- the core C API alone (HDF5::HDF5 / HDF5_C_LIBRARIES,
    # linked below for the other HDF5-backed formats) does not export those
    # symbols.
    list(APPEND _mio_core_libs "${MESHIOPLUSPLUS_HDF5_HL_LIBRARY}")
  endif()
  list(APPEND _mio_core_sys_incs "${_mio_gidpost_dir}")
endif()

# --------------------------------------------------------------------------
# Parallel backend for meshioplusplus::parallel_for (src/cpp/include/meshioplusplus/parallel.hpp).
# Selected at configure time; exactly one MESHIOPLUSPLUS_PARALLEL_* macro is defined:
#   AUTO   - (default) OpenMP if available, else STL, else SEQ. Prefers OpenMP
#            because it is portable and needs no TBB; STL without TBB would
#            silently run sequentially.
#   SEQ    - sequential (always available)
#   STL    - C++17 std::execution::par. Built into MSVC's STL; on
#            libstdc++ it requires TBB - probed below, with an automatic
#            fallback to SEQ (warning) when unusable (e.g. Apple libc++).
#   OPENMP - #pragma omp parallel for (hard error if OpenMP is missing)
#   TBB    - tbb::parallel_for        (hard error if TBB is missing)
#   KOKKOS - Kokkos::parallel_for on the HOST execution space (hard error if
#            Kokkos is missing). Bring-your-own like KaHIP: never picked by
#            AUTO, located via find_package(Kokkos CONFIG) — point Kokkos_DIR
#            or CMAKE_PREFIX_PATH at an installed Kokkos. Host-space only:
#            loop bodies capture host pointers, so device execution is served
#            by the DLPack/CuPy handoff (doc/gpu.md), not by this backend.
#   THREADS - a pool of std::thread workers inside the core library
#            (src/cpp/src/parallel_threads.cpp): no runtime beyond the C++
#            standard library, so it links statically where libgomp cannot
#            (the Linux wheels). Never picked by AUTO; not under Emscripten.
# Adding a new backend (HPX, ...) = a branch here + one #elif block in
# src/cpp/include/meshioplusplus/parallel.hpp.
# --------------------------------------------------------------------------
set(MESHIOPLUSPLUS_PARALLEL_BACKEND "AUTO" CACHE STRING
    "Parallel backend for meshioplusplus::parallel_for: AUTO, SEQ, STL, OPENMP, TBB, KOKKOS or THREADS")
set_property(CACHE MESHIOPLUSPLUS_PARALLEL_BACKEND PROPERTY STRINGS AUTO SEQ STL OPENMP TBB KOKKOS THREADS)
string(TOUPPER "${MESHIOPLUSPLUS_PARALLEL_BACKEND}" _meshioplusplus_parallel)

# AUTO: prefer OpenMP (portable: libgomp on manylinux, MSVC built-in, libomp on
# macOS; needs no TBB), then the STL(+TBB) path, else the sequential backend.
if(_meshioplusplus_parallel STREQUAL "AUTO")
  find_package(OpenMP QUIET COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    set(_meshioplusplus_parallel "OPENMP")
  else()
    set(_meshioplusplus_parallel "STL")
  endif()
endif()

if(_meshioplusplus_parallel STREQUAL "STL")
  if(MSVC)
    list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_STL)
  else()
    find_package(TBB CONFIG QUIET)
    include(CheckCXXSourceCompiles)
    if(TBB_FOUND)
      set(CMAKE_REQUIRED_LIBRARIES TBB::tbb)
    endif()
    check_cxx_source_compiles(
      "
      #include <algorithm>
      #include <execution>
      #include <vector>
      int main() {
        std::vector<int> v(4);
        std::for_each(std::execution::par, v.begin(), v.end(), [](int& x) { x = 1; });
        return v[0] - 1;
      }"
      MESHIOPLUSPLUS_HAS_PSTL)
    unset(CMAKE_REQUIRED_LIBRARIES)
    if(MESHIOPLUSPLUS_HAS_PSTL)
      list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_STL)
      if(TBB_FOUND)
        list(APPEND _mio_core_libs TBB::tbb)
        set(_mio_parallel_needs_tbb TRUE)
      endif()
    else()
      message(WARNING
        "meshio++: the STL parallel backend is unusable on this toolchain "
        "(libstdc++ needs TBB installed; Apple libc++ has no parallel STL) - "
        "falling back to the sequential backend. Install TBB or configure with "
        "-DMESHIOPLUSPLUS_PARALLEL_BACKEND=OPENMP.")
      set(_meshioplusplus_parallel "SEQ")
      list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_SEQ)
    endif()
  endif()
elseif(_meshioplusplus_parallel STREQUAL "OPENMP")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_OPENMP)
  if(EMSCRIPTEN)
    # The Emscripten toolchain ships no OpenMP CMake package to find_package();
    # its OpenMP is enabled by -fopenmp on top of Wasm threads, which -pthread
    # turns on (Web Workers + SharedArrayBuffer + a shared-memory build). Both
    # flags are whole-translation-unit properties, so they go PUBLIC on the core
    # object library (every format/operation TU) and on whatever links it (the
    # wasm binding). This branch is only reached in the dedicated threaded wasm
    # tree (MESHIOPLUSPLUS_WASM_THREADS=ON); the Python/gtest/C-API trees
    # configure with SEQ or a native backend, so -pthread never leaks into them.
    if(NOT MESHIOPLUSPLUS_WASM_THREADS)
      message(FATAL_ERROR
        "meshio++: the OPENMP parallel backend under Emscripten requires "
        "-DMESHIOPLUSPLUS_WASM_THREADS=ON (it needs Wasm threads/pthreads).")
    endif()
    list(APPEND _mio_core_copts "-fopenmp" "-pthread")
    list(APPEND _mio_core_lopts "-fopenmp" "-pthread")
  else()
    find_package(OpenMP REQUIRED COMPONENTS CXX)
    list(APPEND _mio_core_libs OpenMP::OpenMP_CXX)
  endif()
elseif(_meshioplusplus_parallel STREQUAL "TBB")
  find_package(TBB CONFIG REQUIRED)
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_TBB)
  list(APPEND _mio_core_libs TBB::tbb)
  set(_mio_parallel_needs_tbb TRUE)
elseif(_meshioplusplus_parallel STREQUAL "KOKKOS")
  if(EMSCRIPTEN)
    message(FATAL_ERROR
      "meshio++: the KOKKOS parallel backend is not supported under Emscripten (use SEQ)")
  endif()
  find_package(Kokkos REQUIRED CONFIG)
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_KOKKOS)
  list(APPEND _mio_core_libs Kokkos::kokkos)
elseif(_meshioplusplus_parallel STREQUAL "THREADS")
  if(EMSCRIPTEN)
    message(FATAL_ERROR
      "meshio++: the THREADS parallel backend is not supported under Emscripten "
      "(use SEQ, or OPENMP with -DMESHIOPLUSPLUS_WASM_THREADS=ON)")
  endif()
  set(THREADS_PREFER_PTHREAD_FLAG ON)
  find_package(Threads REQUIRED)
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_THREADS)
  list(APPEND _mio_core_libs Threads::Threads)
elseif(_meshioplusplus_parallel STREQUAL "SEQ")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_PARALLEL_SEQ)
else()
  message(FATAL_ERROR
    "meshio++: unknown MESHIOPLUSPLUS_PARALLEL_BACKEND '${MESHIOPLUSPLUS_PARALLEL_BACKEND}' "
    "(use SEQ, STL, OPENMP, TBB, KOKKOS or THREADS)")
endif()
message(STATUS "meshio++: parallel backend: ${_meshioplusplus_parallel}")

# ---------------------------------------------------------------------------
# In-memory mesh backend (src/cpp/include/meshioplusplus/mesh.hpp). Exactly one
# MESHIOPLUSPLUS_MESH_BACKEND_* macro is defined; all format code is written
# against the uniform mesh API (mesh_api.hpp) so any backend compiles:
#   MESHIO - (default) the meshio-mirroring Mesh/CellBlock over dtype-erased
#            NDArrays. REQUIRED when MESHIOPLUSPLUS_BUILD_PYTHON=ON (the
#            zero-copy numpy boundary in bindings/python/np_conversions.hpp is
#            written against it).
#   NATIVE - canonical statically-typed storage (Float64 points, Int64
#            connectivity, CellType enum, CSR ragged blocks). The fastest
#            pure-C++ consumer surface; the WebAssembly build uses it.
#   KRATOS - a Kratos-Multiphysics-style ModelPart (Nodes/Elements/
#            Conditions/SubModelParts) behind the same API, for near-costless
#            exchange with Kratos (see kratos_bridge.hpp).
# ---------------------------------------------------------------------------
set(MESHIOPLUSPLUS_MESH_BACKEND "MESHIO" CACHE STRING
    "In-memory mesh backend: MESHIO, NATIVE or KRATOS")
set_property(CACHE MESHIOPLUSPLUS_MESH_BACKEND PROPERTY STRINGS MESHIO NATIVE KRATOS)
string(TOUPPER "${MESHIOPLUSPLUS_MESH_BACKEND}" _meshioplusplus_mesh_backend)

if(MESHIOPLUSPLUS_BUILD_PYTHON AND NOT _meshioplusplus_mesh_backend STREQUAL "MESHIO")
  message(FATAL_ERROR
    "meshio++: the pybind11 extension (MESHIOPLUSPLUS_BUILD_PYTHON=ON) requires "
    "MESHIOPLUSPLUS_MESH_BACKEND=MESHIO (got '${MESHIOPLUSPLUS_MESH_BACKEND}'). "
    "Configure with -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF to use the NATIVE/KRATOS backends.")
endif()

if(NOT _meshioplusplus_mesh_backend MATCHES "^(MESHIO|NATIVE|KRATOS)$")
  message(FATAL_ERROR
    "meshio++: unknown MESHIOPLUSPLUS_MESH_BACKEND '${MESHIOPLUSPLUS_MESH_BACKEND}' "
    "(use MESHIO, NATIVE or KRATOS)")
endif()
message(STATUS "meshio++: mesh backend: ${_meshioplusplus_mesh_backend}")

# Deliberately NOT in _mio_core_defs: the backend macro is the one usage
# requirement that differs per target. meshioplusplus_core_obj gets the single
# backend this configure selected (as it always has); each installable
# meshioplusplus_core_<backend> variant gets its own.
option(MESHIOPLUSPLUS_NO_STD_SPAN
       "Omit NativeMesh::ConnSpan()/<span> (set when the consumer's Boost uBLAS \
collides with <span>, e.g. Kratos)" OFF)
if(MESHIOPLUSPLUS_NO_STD_SPAN)
  message(STATUS "meshio++: <span>/ConnSpan() omitted (MESHIOPLUSPLUS_NO_STD_SPAN)")
  list(APPEND _mio_core_defs MESHIOPLUSPLUS_NO_STD_SPAN)
endif()

# --------------------------------------------------------------------------
# Applies the accumulated usage requirements above to one or more targets.
# ARGV0 is the mesh backend (MESHIO|NATIVE|KRATOS) to bake in; the remaining
# arguments are target names. Everything is attached PUBLIC, which for the
# installable variants is what lands it in INTERFACE_* and therefore in
# meshioplusplusTargets.cmake -- a consumer then compiles its own translation
# units with the same backend/parallel macros and the same include dirs the
# library was built with, which is what makes the ABI agree by construction.
# --------------------------------------------------------------------------
function(meshioplusplus_configure_core_target backend)
  foreach(_t IN LISTS ARGN)
    target_compile_features(${_t} PUBLIC cxx_std_20)
    target_compile_definitions(${_t} PUBLIC
                               MESHIOPLUSPLUS_MESH_BACKEND_${backend} ${_mio_core_defs})
    if(_mio_core_incs)
      target_include_directories(${_t} PUBLIC ${_mio_core_incs})
    endif()
    if(_mio_core_priv_incs)
      target_include_directories(${_t} PRIVATE ${_mio_core_priv_incs})
    endif()
    if(_mio_core_sys_incs)
      target_include_directories(${_t} SYSTEM PRIVATE ${_mio_core_sys_incs})
    endif()
    if(_mio_core_libs)
      get_target_property(_t_type ${_t} TYPE)
      if(_t_type STREQUAL "SHARED_LIBRARY")
        # A shared core carries its dependencies inside: they stay PRIVATE, or
        # install(EXPORT) would name the vendored static zlib (in no export set)
        # and the statically built archives (imported targets a consumer's
        # find_package could not resolve). The runtime stays PUBLIC so a
        # consumer links the same OpenMP/TBB/threads the core uses.
        set(_pub_libs ${_mio_core_libs})
        list(FILTER _pub_libs INCLUDE REGEX "^(OpenMP::|TBB::|Threads::|Kokkos::)")
        set(_priv_libs ${_mio_core_libs})
        if(_pub_libs)
          list(REMOVE_ITEM _priv_libs ${_pub_libs})
          target_link_libraries(${_t} PUBLIC ${_pub_libs})
        endif()
        if(_priv_libs)
          target_link_libraries(${_t} PRIVATE ${_priv_libs})
        endif()
      else()
        target_link_libraries(${_t} PUBLIC ${_mio_core_libs})
      endif()
    endif()
    if(_mio_core_copts)
      target_compile_options(${_t} PUBLIC ${_mio_core_copts})
    endif()
    if(_mio_core_lopts)
      target_link_options(${_t} PUBLIC ${_mio_core_lopts})
    endif()
  endforeach()
endfunction()

# The in-tree core, unchanged in behaviour: same single backend, same PUBLIC
# usage requirements every existing consumer (_core, wasm, CLI, gtest) inherits.
meshioplusplus_configure_core_target(${_meshioplusplus_mesh_backend} meshioplusplus_core_obj)

# ---------------------------------------------------------------------------
# MESHIOPLUSPLUS_INSTALL_CPP: the installable, find_package()-able C++ API.
#
# OFF by default, so `pip install .`, cibuildwheel and every existing CI leg pay
# nothing for it. When ON, one library per entry of
# MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS is built and installed side by side:
#
#     meshioplusplus::core_meshio   meshioplusplus::core_native   meshioplusplus::core_kratos
#
# plus `meshioplusplus::core`, an alias for whichever one matches
# MESHIOPLUSPLUS_MESH_BACKEND. Building all three from a single prefix is what
# lets one installed meshio++ serve consumers that disagree about the backend --
# a Kratos application wants core_kratos, a plain C++ tool wants core_native --
# instead of forcing each of them to build and install their own copy.
#
# The headers are backend-agnostic source (the backend is a compile-time macro),
# so they install exactly once no matter how many variants are built. The cost is
# compile time: each variant is a full, independent compile of the core.
#
# meshioplusplus_core_obj -- what the Python extension, the wasm module, the CLI,
# the gtest binary and the C API all link -- is deliberately NOT one of these. It
# keeps its single backend and its default visibility, so none of those consumers
# are perturbed by this option at all.
# ---------------------------------------------------------------------------
option(MESHIOPLUSPLUS_INSTALL_CPP
       "Install the full C++ API (meshioplusplus::core*) for find_package(... COMPONENTS CXX)"
       OFF)
# The Python wheel's shared core (roadmap 4.7): `_core` links a shared
# libmeshioplusplus_core_meshio installed beside it, with the headers and the
# CMake package, so the add-on wheels (meshioplusplus-occt, ...) link the same
# core instead of carrying a copy. Everything is exported (default visibility,
# every symbol on Windows): an add-on reaches core-private helpers, valid only
# within one release, which the add-on's exact version pin guarantees.
if(MESHIOPLUSPLUS_PYTHON_SHARED_CORE)
  if(NOT MESHIOPLUSPLUS_BUILD_PYTHON OR NOT _meshioplusplus_mesh_backend STREQUAL "MESHIO")
    message(FATAL_ERROR "meshio++: MESHIOPLUSPLUS_PYTHON_SHARED_CORE needs the Python build "
                        "on the MESHIO mesh backend")
  endif()
  if(MESHIOPLUSPLUS_STATIC_RUNTIME AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND NOT APPLE)
    message(FATAL_ERROR
      "meshio++: MESHIOPLUSPLUS_STATIC_RUNTIME cannot be combined with "
      "MESHIOPLUSPLUS_PYTHON_SHARED_CORE on GNU/Linux: exporting static "
      "libstdc++ symbols lets STB_GNU_UNIQUE locale facet IDs bind to system "
      "libstdc++.so.6 (loaded by NumPy) while std::locale::_S_classic stays in "
      "the static copy (segfaulting on newer distros, #306), whereas hiding "
      "them breaks cross-DSO exceptions. Link libstdc++.so.6 dynamically "
      "instead (gcc-toolset-13 on manylinux_2_34 pairs it with "
      "libstdc++_nonshared.a within GLIBCXX_3.4.29).")
  endif()
  set(MESHIOPLUSPLUS_INSTALL_CPP ON CACHE BOOL "" FORCE)
  set(MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS "MESHIO" CACHE STRING "" FORCE)
  # Only the shared library is compiled.
  set_target_properties(meshioplusplus_core_obj PROPERTIES EXCLUDE_FROM_ALL ON)
endif()
set(MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS "MESHIO;NATIVE;KRATOS" CACHE STRING
    "Mesh backends built+installed as meshioplusplus::core_<backend> when MESHIOPLUSPLUS_INSTALL_CPP=ON")

function(meshioplusplus_add_core_variant backend)
  string(TOLOWER "${backend}" _lc)
  set(_lib meshioplusplus_core_${_lc})

  # Sources compiled straight into the library rather than through an OBJECT
  # library. The core OBJECT library exists so the Python extension and the gtest
  # binary can share one compile; a variant has exactly one consumer, so there is
  # nothing to share -- and a STATIC library records even PRIVATE dependencies in
  # INTERFACE_LINK_LIBRARIES as $<LINK_ONLY:...> (a static archive does not link
  # them itself), which would drag the object library into the export set and
  # make install(EXPORT) fail.
  #
  # STATIC or SHARED per BUILD_SHARED_LIBS.
  if(MESHIOPLUSPLUS_PYTHON_SHARED_CORE)
    add_library(${_lib} SHARED ${MESHIOPLUSPLUS_CORE_SOURCES})
  else()
    add_library(${_lib} ${MESHIOPLUSPLUS_CORE_SOURCES})
  endif()
  meshioplusplus_configure_core_target(${backend} ${_lib})
  set_target_properties(${_lib} PROPERTIES
    VERSION ${PROJECT_VERSION}
    # Tracks the ABI counter, NOT the release version and no longer a flat 0.
    # This is what makes the number enforced rather than advisory: the SONAME
    # becomes libmeshioplusplus_core_<backend>.so.<abi>, so the dynamic linker
    # itself refuses to load an incompatible library into a binary built against
    # an older one -- no cooperation from the consumer's build system required.
    # A flat 0 said "this filename promises nothing", which was true but useless.
    #
    # The C API's libmeshioplusplus deliberately does NOT follow: its contract is
    # SOVERSION 0 + append-only option structs + pin-the-major, and it is
    # unaffected by header layout changes because no C consumer compiles them.
    SOVERSION ${MESHIOPLUSPLUS_ABI_VERSION}
    POSITION_INDEPENDENT_CODE ON
    # Hidden by default: MESHIOPLUSPLUS_API (export.hpp) is what opts a symbol
    # back in, and a missing annotation then fails a shared consumer's link
    # loudly rather than silently exporting the entire core.
    CXX_VISIBILITY_PRESET hidden
    # Same reason, for the vendored gidpost C sources: without this, a shared
    # core_kratos exports every GiD_* symbol and collides with the consumer's
    # own vendored gidpost (Kratos vendors one at external_libraries/gidpost).
    C_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
    EXPORT_NAME core_${_lc})
  if(MESHIOPLUSPLUS_STATIC_RUNTIME AND MSVC)
    set_property(TARGET ${_lib} PROPERTY
                 MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  endif()

  if(MESHIOPLUSPLUS_PYTHON_SHARED_CORE AND MESHIOPLUSPLUS_PREFER_STATIC_DEPS AND
     CMAKE_SYSTEM_NAME STREQUAL "Linux")
    # The static dependencies' own symbols stay local to the core. Only those
    # archives are hidden (never ALL, which could hide compiler-runtime helper
    # archives such as libstdc++_nonshared.a or libgcc.a).
    # macOS needs nothing: its two-level namespace binds each symbol to the
    # image that defines it, so h5py's HDF5 and ours cannot interpose; Windows
    # DLLs export only what they list.
    # Colon-separated: gcc splits -Wl,... on commas, so a comma list would hand
    # every archive after the first to the linker as an input file.
    string(REPLACE ";" ":" _mio_hidden_archives "${MESHIOPLUSPLUS_HIDDEN_ARCHIVES}")
    target_link_options(${_lib} PRIVATE "LINKER:--exclude-libs,${_mio_hidden_archives}")
  endif()
  if(MESHIOPLUSPLUS_PYTHON_SHARED_CORE)
    # One unversioned file. A wheel is a zip that stores no symbolic links, so
    # the .so, .so.<abi> and .so.<version> of a versioned library each become a
    # full copy: 40 MB of every Linux wheel up to v23.1.1. The ABI stays
    # enforced without the SONAME, by the abi_version_is_<N> symbol every
    # consumer refers to (detail/abi_version_check.hpp) and by the add-ons' pin.
    set_property(TARGET ${_lib} PROPERTY VERSION)
    set_property(TARGET ${_lib} PROPERTY SOVERSION)
    set_target_properties(${_lib} PROPERTIES
      CXX_VISIBILITY_PRESET default C_VISIBILITY_PRESET default
      VISIBILITY_INLINES_HIDDEN OFF
      INSTALL_RPATH "$<IF:$<BOOL:${APPLE}>,@loader_path,$ORIGIN>")
    if(WIN32 AND MSVC)
      # Exporting every symbol overflows the 65,535-export limit, so the table
      # is the core's own namespace, written from the compiled objects just
      # before the link (cmake/gen_core_def.py). The annotated MESHIOPLUSPLUS_API
      # entities are exported by their dllexport as well.
      get_filename_component(_mio_link_dir "${CMAKE_LINKER}" DIRECTORY)
      find_program(MESHIOPLUSPLUS_DUMPBIN dumpbin HINTS "${_mio_link_dir}" REQUIRED)
      find_package(Python REQUIRED COMPONENTS Interpreter)
      set(_mio_core_def "${CMAKE_CURRENT_BINARY_DIR}/${_lib}.def")
      add_custom_command(TARGET ${_lib} PRE_LINK
        COMMAND "${Python_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/cmake/gen_core_def.py"
                --dumpbin "${MESHIOPLUSPLUS_DUMPBIN}" --out "${_mio_core_def}"
                "${CMAKE_CURRENT_BINARY_DIR}/${_lib}.dir"
                "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/${_lib}.dir"
        COMMENT "meshio++: writing the core's export table"
        VERBATIM)
      target_link_options(${_lib} PRIVATE "/DEF:${_mio_core_def}")
    endif()
  endif()

  get_target_property(_type ${_lib} TYPE)
  if(_type STREQUAL "SHARED_LIBRARY")
    # PUBLIC so the library's own TUs see it (dllexport, together with the
    # PRIVATE _BUILDING below) and consumers see it too (dllimport).
    target_compile_definitions(${_lib} PUBLIC MESHIOPLUSPLUS_CORE_SHARED)
    target_compile_definitions(${_lib} PRIVATE MESHIOPLUSPLUS_CORE_BUILDING)
  endif()

  set(_module_install "")
  if(MESHIOPLUSPLUS_BUILD_MODULE)
    # The C++20 module, generated by tools/gen_cpp_module.py. Only the interface's
    # initialiser is compiled into the library: a consumer's build compiles the
    # interface itself, with its own compiler, from the installed source.
    target_sources(${_lib} PUBLIC FILE_SET CXX_MODULES
                   BASE_DIRS src/cpp/modules
                   FILES src/cpp/modules/meshioplusplus.cppm)
    set(_module_install FILE_SET CXX_MODULES
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/meshioplusplus/modules)
  endif()

  add_library(meshioplusplus::core_${_lc} ALIAS ${_lib})
  install(TARGETS ${_lib} EXPORT meshioplusplusTargets
          LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
          ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
          RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
          ${_module_install})
endfunction()

option(MESHIOPLUSPLUS_BUILD_MODULE
       "Add the C++20 named module (import meshioplusplus;) to the installable C++ API" OFF)
if(MESHIOPLUSPLUS_BUILD_MODULE)
  if(NOT MESHIOPLUSPLUS_INSTALL_CPP)
    message(FATAL_ERROR
      "meshio++: MESHIOPLUSPLUS_BUILD_MODULE needs MESHIOPLUSPLUS_INSTALL_CPP=ON")
  endif()
  if(CMAKE_VERSION VERSION_LESS 3.28)
    message(FATAL_ERROR
      "meshio++: MESHIOPLUSPLUS_BUILD_MODULE needs CMake 3.28 or newer (this is "
      "${CMAKE_VERSION}), a compiler that scans for modules (GCC 14, Clang 16, "
      "MSVC 19.34) and the Ninja or Visual Studio 2022 generator")
  endif()
endif()

if(MESHIOPLUSPLUS_INSTALL_CPP)
  include(CMakePackageConfigHelpers)

  # Every installed header, subdirectory structure preserved. detail/ is included
  # deliberately: the public headers include it transitively, so an install
  # without it does not compile.
  install(DIRECTORY src/cpp/include/meshioplusplus/
          DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/meshioplusplus
          FILES_MATCHING PATTERN "*.hpp" PATTERN "plugin_api.h")

  foreach(_backend IN LISTS MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS)
    string(TOUPPER "${_backend}" _backend)
    if(NOT _backend MATCHES "^(MESHIO|NATIVE|KRATOS)$")
      message(FATAL_ERROR
        "meshio++: unknown backend '${_backend}' in MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS "
        "(use MESHIO, NATIVE and/or KRATOS)")
    endif()
    meshioplusplus_add_core_variant(${_backend})
  endforeach()

  # meshioplusplus::core is "the default backend's variant". The installed
  # config re-creates it the same way (an INTERFACE target forwarding to the
  # variant), so `find_package(... COMPONENTS CXX)` + link meshioplusplus::core
  # means the same thing in-tree and out.
  string(TOLOWER "${_meshioplusplus_mesh_backend}" _mio_default_backend_lc)
  if(_meshioplusplus_mesh_backend IN_LIST MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS)
    add_library(meshioplusplus::core ALIAS meshioplusplus_core_${_mio_default_backend_lc})
  else()
    message(WARNING
      "meshio++: MESHIOPLUSPLUS_MESH_BACKEND=${_meshioplusplus_mesh_backend} is not in "
      "MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS=${MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS}; "
      "meshioplusplus::core will not be defined -- link an explicit "
      "meshioplusplus::core_<backend> target instead.")
    set(_mio_default_backend_lc "")
  endif()

  # Shipped so a consumer with no FindKaHIP.cmake of its own can still resolve
  # the find_dependency(KaHIP) the generated config emits for a KaHIP build.
  install(FILES cmake/FindKaHIP.cmake cmake/FindNetgen.cmake
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/meshioplusplus)
  message(STATUS
    "meshio++: installing the C++ API (backends: ${MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS})")
endif()

# ---------------------------------------------------------------------------
# Packaging metadata shared by both installable surfaces (the C API and the C++
# API). Derived from _mio_core_defs rather than from the raw *_FOUND variables so
# it reports what the build actually compiled in: `-DMESHIOPLUSPLUS_WITH_HDF5=OFF`
# on a machine that happens to have HDF5 now correctly reports "no HDF5".
# ---------------------------------------------------------------------------
foreach(_f ZLIB ZSTD LZ4 LZMA BZIP2 DRACO MESHOPT KAHIP CUTCELLS HDF5 NETCDF EIGEN CGNSLIB ADIOS2 TECIO OCCT NETGEN MMG)
  if("MESHIOPLUSPLUS_HAS_${_f}" IN_LIST _mio_core_defs)
    set(_mio_has_${_f} TRUE)
  else()
    set(_mio_has_${_f} FALSE)
  endif()
endforeach()

# Normalized to literal TRUE/FALSE because these are substituted into if()
# conditions in the generated config: an unset variable would expand to nothing
# and make `if(X AND )` a hard CMake error at the consumer's find_package().
set(_mio_build_module ${MESHIOPLUSPLUS_BUILD_MODULE})
foreach(_v _mio_hdf5_needs_mpi _mio_parallel_needs_tbb _mio_hdf5_imported _mio_build_module)
  if(${_v})
    set(${_v} TRUE)
  else()
    set(${_v} FALSE)
  endif()
endforeach()
# Which discovery mode each dep was found through -- the generated config must
# only find_dependency() a package that genuinely has a config/module to find
# (the manual find_library() fallbacks below have none).
foreach(_pair "zstd_FOUND:_mio_zstd_config" "lz4_FOUND:_mio_lz4_config"
              "netCDF_FOUND:_mio_netcdf_config" "HDF5_IS_PARALLEL:_mio_hdf5_parallel")
  string(REPLACE ":" ";" _pair "${_pair}")
  list(GET _pair 0 _src)
  list(GET _pair 1 _dst)
  if(${_src})
    set(${_dst} TRUE)
  else()
    set(${_dst} FALSE)
  endif()
endforeach()

# The directories of both .pc files: relative to the file, so that the prefix can
# move, unless the packager gives absolute ones (Nix, whose headers and libraries
# are in different prefixes).
set(MIO_PC_LIBDIR "\${pcfiledir}/..")
set(MIO_PC_INCLUDEDIR "\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}")
if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
  set(MIO_PC_LIBDIR "${CMAKE_INSTALL_LIBDIR}")
endif()
if(IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
  set(MIO_PC_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}")
endif()

# Libs.private for both .pc files: whatever optional deps this configure linked
# (a static-link aid -- `pkg-config --static --libs`).
set(MIO_PC_LIBS_PRIVATE "")
if(MESHIOPLUSPLUS_HAS_CGNSLIB IN_LIST _mio_core_defs)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lcgns")
endif()
if(_mio_has_HDF5)
  # gidpost calls the high-level library, which a linker must see first
  if(_mio_gidpost_hdf5)
    string(APPEND MIO_PC_LIBS_PRIVATE " -lhdf5_hl")
  endif()
  string(APPEND MIO_PC_LIBS_PRIVATE " -lhdf5")
endif()
if(_mio_has_NETCDF)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lnetcdf")
endif()
if(_mio_has_ZLIB)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lz")
endif()
if(_mio_has_ZSTD)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lzstd")
endif()
if(_mio_has_LZMA)
  string(APPEND MIO_PC_LIBS_PRIVATE " -llzma")
endif()
if(_mio_has_LZ4)
  string(APPEND MIO_PC_LIBS_PRIVATE " -llz4")
endif()
if(_mio_has_BZIP2)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lbz2")
endif()
if(_mio_has_DRACO)
  string(APPEND MIO_PC_LIBS_PRIVATE " -ldraco")
endif()
if(_mio_has_MESHOPT)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lmeshoptimizer")
endif()
if(_mio_has_KAHIP)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lkahip")
endif()
if(_mio_has_CUTCELLS)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lcutcells")
endif()
if(_mio_has_NETGEN)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lnglib -lngcore")
endif()
if(_mio_has_MMG)
  string(APPEND MIO_PC_LIBS_PRIVATE " -lmmg")
endif()
if(_mio_has_ADIOS2)
  string(APPEND MIO_PC_LIBS_PRIVATE " -l${_mio_adios2_pc_lib} -ladios2_core")
endif()
if(_mio_has_TECIO)
  string(APPEND MIO_PC_LIBS_PRIVATE " -ltecio")
endif()
if(_mio_has_OCCT)
  foreach(_t IN LISTS _mio_occt_libs)
    string(APPEND MIO_PC_LIBS_PRIVATE " -l${_t}")
  endforeach()
endif()
# The runtime the parallel backend's templates and the core's objects call.
if(_meshioplusplus_parallel STREQUAL "OPENMP")
  foreach(_f IN LISTS OpenMP_CXX_FLAGS)
    string(APPEND MIO_PC_LIBS_PRIVATE " ${_f}")
  endforeach()
elseif(_mio_parallel_needs_tbb)
  string(APPEND MIO_PC_LIBS_PRIVATE " -ltbb")
endif()
if(UNIX AND NOT EMSCRIPTEN)
  string(APPEND MIO_PC_LIBS_PRIVATE " -pthread")
  foreach(_f IN LISTS CMAKE_DL_LIBS)
    string(APPEND MIO_PC_LIBS_PRIVATE " -l${_f}")
  endforeach()
endif()
# A library outside the linker's own directories needs its -L as well: Ubuntu
# keeps libhdf5 under hdf5/serial, a cluster keeps each package in its prefix.
set(_mio_pc_dirs "")
foreach(_lib IN LISTS _mio_core_libs HDF5_C_LIBRARIES)
  set(_path "")
  if(TARGET "${_lib}")
    foreach(_prop IMPORTED_LOCATION IMPORTED_LOCATION_RELEASE IMPORTED_LOCATION_NOCONFIG
                  IMPORTED_LOCATION_RELWITHDEBINFO)
      get_target_property(_at "${_lib}" ${_prop})
      if(_at AND NOT _path)
        set(_path "${_at}")
      endif()
    endforeach()
  elseif(IS_ABSOLUTE "${_lib}")
    set(_path "${_lib}")
  endif()
  if(_path)
    get_filename_component(_dir "${_path}" DIRECTORY)
    if(NOT _dir IN_LIST CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES AND NOT _dir IN_LIST _mio_pc_dirs)
      list(APPEND _mio_pc_dirs "${_dir}")
    endif()
  endif()
endforeach()
foreach(_dir IN LISTS _mio_pc_dirs)
  string(PREPEND MIO_PC_LIBS_PRIVATE " -L${_dir}")
endforeach()

if(MESHIOPLUSPLUS_BUILD_PYTHON)
  # The pybind11 extension: bindings + the shared core object library.
  file(GLOB MESHIOPLUSPLUS_BINDING_SOURCES bindings/python/*.cpp)
  pybind11_add_module(_core ${MESHIOPLUSPLUS_BINDING_SOURCES})
  target_include_directories(_core PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/bindings/python)
  # The interactive viewer's loop is CLI-layer code (the library never touches a
  # tty); the binding compiles the same sources the native `tui` verb does.
  target_sources(_core PRIVATE src/cpp/cli/terminal.cpp src/cpp/cli/render_args.cpp
                               src/cpp/cli/tui/input.cpp
                               src/cpp/cli/tui/loop.cpp src/cpp/cli/tui/probe.cpp src/cpp/cli/tui/session_file.cpp src/cpp/cli/tui/series.cpp
      src/cpp/cli/tui/music.cpp)
  if(MESHIOPLUSPLUS_PYTHON_SHARED_CORE)
    target_link_libraries(_core PRIVATE meshioplusplus_core_meshio)
    set_target_properties(_core PROPERTIES
      INSTALL_RPATH "$<IF:$<BOOL:${APPLE}>,@loader_path/lib,$ORIGIN/lib>"
      BUILD_WITH_INSTALL_RPATH OFF)
  else()
    target_link_libraries(_core PRIVATE meshioplusplus_core_obj)
  endif()

  # LDFLAGS env-var seeding of CMAKE_MODULE_LINKER_FLAGS was tried first and
  # silently didn't apply to this MODULE target, hence targeting it directly.
  # --exclude-libs keeps the static archives' symbols (libstdc++'s, and the
  # static OpenCASCADE's of the monolithic wheels) out of the extension's
  # dynamic symbol table: Python has often loaded the system libstdc++.so
  # already (numpy links it), and exported copies of std::cout or the
  # STB_GNU_UNIQUE locale facet ids would be interposed by it, mixing two
  # runtimes. With a shared core, static runtime on GNU/Linux is rejected at
  # configure time above so the core, _core, add-ons and NumPy share system
  # libstdc++.so.6.
  if(MESHIOPLUSPLUS_STATIC_RUNTIME AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND
     NOT MESHIOPLUSPLUS_PYTHON_SHARED_CORE)
    target_link_options(_core PRIVATE -static-libgcc -static-libstdc++)
    if(NOT APPLE)
      target_link_options(_core PRIVATE -Wl,--exclude-libs,ALL)
    endif()
  endif()

  # Land the extension next to the pure-Python package inside the wheel. The
  # destination is relative to the wheel's platlib, so it only makes sense when
  # scikit-build-core is driving the install (it defines SKBUILD); on a plain
  # `cmake --install` -- normal since MESHIOPLUSPLUS_INSTALL_CPP made installing
  # a Python-enabled tree a reasonable thing to do -- the unguarded rule dumped
  # a stray <prefix>/meshioplusplus/_core*.so at the prefix root.
  if(DEFINED SKBUILD)
    install(TARGETS _core DESTINATION meshioplusplus)
    # The ParaView plugin, as wheel data: it lands in
    # <prefix>/share/meshioplusplus/paraview/, one path per environment and no
    # ParaView version in it (doc/paraview_plugin.md). It imports ParaView, so
    # it is not a package module.
    install(FILES tools/paraview-meshioplusplus-plugin.py
            DESTINATION ${SKBUILD_DATA_DIR}/share/meshioplusplus/paraview)
  endif()
endif()

# Provider plugins (the option is declared with the providers it looks for).
if(MESHIOPLUSPLUS_BUILD_PLUGINS)
  include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/plugins.cmake)
endif()

# --------------------------------------------------------------------------
# WebAssembly build (Emscripten + embind), producing the @meshioplusplus/wasm
# npm package's native artifact. EMSCRIPTEN is set automatically by CMake when
# configured through emcmake; MESHIOPLUSPLUS_BUILD_WASM is the explicit,
# documented opt-in on top of that (see build/configure-wasm.sh). This is
# entirely independent of MESHIOPLUSPLUS_BUILD_PYTHON -- a wasm configure runs
# with -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF since no Python/pybind11 exists for
# the wasm32 target, and links the same meshioplusplus_core_obj the Python
# extension and GoogleTest suite already share.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_BUILD_WASM "Build the Emscripten/embind JS bindings" ${EMSCRIPTEN})
if(MESHIOPLUSPLUS_BUILD_WASM)
  if(NOT EMSCRIPTEN)
    message(FATAL_ERROR
      "meshio++: MESHIOPLUSPLUS_BUILD_WASM requires the Emscripten toolchain "
      "(configure with emcmake, e.g. via build/configure-wasm.sh).")
  endif()
  file(GLOB MESHIOPLUSPLUS_JS_BINDING_SOURCES bindings/wasm/*.cpp)
  add_executable(meshioplusplus_wasm ${MESHIOPLUSPLUS_JS_BINDING_SOURCES})
  target_include_directories(meshioplusplus_wasm PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/bindings/wasm)
  target_link_libraries(meshioplusplus_wasm PRIVATE meshioplusplus_core_obj)
  # -sUSE_ZLIB=1 is not repeated here: meshioplusplus_core_obj already applies
  # it PUBLIC (both compile and link) when MESHIOPLUSPLUS_WITH_ZLIB is on, and
  # this target inherits it transitively via target_link_libraries above.
  # MAXIMUM_MEMORY: the heap grows on demand, but only up to this. Emscripten's
  # default stops at 2 GB, where the core ran out at about 16 million
  # tetrahedra (`std::bad_alloc` in readMesh, tests/wasm/bench.mjs; roadmap
  # 5.13.1). 4 GB is the most a wasm32 memory can address. Raising it costs
  # nothing until the heap grows past 2 GB, and a runtime that cannot give that
  # much (some browsers cap lower) fails the same way it did, with bad_alloc.
  # STACK_SIZE: Emscripten's default wasm stack is 64 KiB, which HDF5 and
  # netCDF-4 overrun -- their call chains are deep and their frames large (name
  # buffers, B-tree nodes, dataspace scratch). The overrun is SILENT: the stack
  # grows downward into the static data segment, so the first symptom is
  # unrelated global state going bad. Concretely, writing one Exodus file
  # clobbered libc++'s locale facets, and every subsequent `istream >> number`
  # in the module -- i.e. every ASCII reader, gmsh/obj/off/vtk included --
  # trapped with "null function or function signature mismatch". 4 MiB is
  # comfortably above what the deepest observed path needs (the minimum that
  # survived a netCDF-4 write was 128 KiB) and is only an address-space
  # reservation inside the growable heap.
  #
  # STACK_OVERFLOW_CHECK turns a future recurrence back into a loud abort
  # rather than silent corruption of whatever happens to sit below the stack.
  # It costs a canary check on stack allocation, which is the right trade for a
  # library whose whole job is not corrupting the user's data.
  # A 64-bit tree (`-m64`, configure-wasm.sh --memory64) gets the 16 GB that
  # V8 and SpiderMonkey allow one 64-bit memory.
  set(_mio_wasm_heap "4GB")
  if(CMAKE_SIZEOF_VOID_P EQUAL 8)
    set(_mio_wasm_heap "16GB")
  endif()
  target_link_options(
    meshioplusplus_wasm PRIVATE
    "--bind"
    "-sMODULARIZE=1"
    "-sEXPORT_ES6=1"
    "-sALLOW_MEMORY_GROWTH=1"
    "-sMAXIMUM_MEMORY=${_mio_wasm_heap}"
    "-sSTACK_SIZE=4MB"
    "-sSTACK_OVERFLOW_CHECK=1"
    "-sFORCE_FILESYSTEM=1"
    "-sEXPORTED_RUNTIME_METHODS=['FS']")
  # Threaded variant: a distinct artifact (meshioplusplus_wasm_mt) built in its
  # own tree with the OpenMP backend (which added -pthread PUBLIC on the core
  # object library above). A pool of one worker per logical core is pre-spawned
  # so an `omp parallel` region on the module's main thread has threads ready
  # (pthread_create cannot synchronously spin up a worker on the browser main
  # thread); POOL_SIZE_STRICT=0 still lets the pool grow on demand for deeper
  # nesting. The pool size is a runtime JS expression: `navigator` exists in
  # browsers and Web Workers but only in Node >= 21, and this package supports
  # Node >= 18 -- so guard with globalThis.navigator (undefined -> falsy ->
  # fall back to 8; Node then grows the pool on demand anyway because STRICT=0).
  # Written without spaces/quotes so it survives CMake -> Ninja -> em++ as one
  # argument. Consumed only when the page is cross-origin isolated; the JS
  # loader auto-falls-back to the sequential build otherwise.
  set(_mio_wasm_name "meshioplusplus_wasm")
  # The full artifact (MESHIOPLUSPLUS_WASM_FULL): meshioplusplus_wasm_full[_mt].
  # The define lets buildFlavour() report which one a loader instantiated.
  if(MESHIOPLUSPLUS_WASM_FULL)
    string(APPEND _mio_wasm_name "_full")
    target_compile_definitions(meshioplusplus_wasm PRIVATE MESHIOPLUSPLUS_WASM_FULL)
  endif()
  if(MESHIOPLUSPLUS_WASM_THREADS)
    target_link_options(
      meshioplusplus_wasm PRIVATE
      "-pthread"
      "-sPTHREAD_POOL_SIZE=globalThis.navigator?navigator.hardwareConcurrency:8"
      "-sPTHREAD_POOL_SIZE_STRICT=0")
    string(APPEND _mio_wasm_name "_mt")
  endif()
  if(CMAKE_SIZEOF_VOID_P EQUAL 8)
    string(APPEND _mio_wasm_name "_64")
  endif()
  set_target_properties(meshioplusplus_wasm PROPERTIES OUTPUT_NAME "${_mio_wasm_name}"
                                                        SUFFIX ".mjs")
endif()

# --------------------------------------------------------------------------
# C API (bindings/c/): the installable `libmeshioplusplus` shared library +
# the pure-C header, the third flat binding over the same core (alongside
# WASM). Written against the uniform mesh API only, so it builds under every
# MESHIOPLUSPLUS_MESH_BACKEND. The object-library split lets the GoogleTest
# binary link the C API's objects directly (no RPATH/shared-lib coupling in
# the per-backend test legs); the shared lib is what gets installed/exported.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_BUILD_C_API "Build the installable libmeshioplusplus C API" OFF)
option(MESHIOPLUSPLUS_BUILD_FORTRAN "Build the Fortran module (implies MESHIOPLUSPLUS_BUILD_C_API)" OFF)
if(MESHIOPLUSPLUS_BUILD_FORTRAN AND NOT MESHIOPLUSPLUS_BUILD_C_API)
  message(STATUS "meshio++: MESHIOPLUSPLUS_BUILD_FORTRAN=ON force-enables MESHIOPLUSPLUS_BUILD_C_API")
  set(MESHIOPLUSPLUS_BUILD_C_API ON)
endif()

if(MESHIOPLUSPLUS_BUILD_C_API)
  include(GNUInstallDirs)  # before any use of CMAKE_INSTALL_*DIR below
  include(CMakePackageConfigHelpers)

  add_library(meshioplusplus_c_obj OBJECT
    bindings/c/c_api_core.cpp
    bindings/c/c_api_mesh.cpp
    bindings/c/c_api_ops_surface.cpp
    bindings/c/c_api_ops_cad.cpp
    bindings/c/c_api_ops_graph.cpp
    bindings/c/c_api_arrow.cpp
    bindings/c/c_api_mcp.cpp
    bindings/c/c_api_ops_field.cpp
    bindings/c/c_api_io.cpp
    bindings/c/c_api_ops_geo.cpp
    bindings/c/c_api_ops_curved.cpp
    bindings/c/c_api_ops_math.cpp
    bindings/c/c_api_ops_mesh.cpp
    bindings/c/c_api_ops_render.cpp
    bindings/c/c_api_ops_repair.cpp)
  set_target_properties(meshioplusplus_c_obj PROPERTIES POSITION_INDEPENDENT_CODE ON)
  # As for meshioplusplus_core_obj above: /MT is chosen per object file.
  if(MESHIOPLUSPLUS_STATIC_RUNTIME AND MSVC AND NOT MESHIOPLUSPLUS_BUILD_PYTHON)
    set_property(TARGET meshioplusplus_c_obj PROPERTY
      MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  endif()
  target_include_directories(meshioplusplus_c_obj
    PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/bindings/c/include>)
  # MIO_SHARED/MIO_BUILDING drive the MIO_API dllexport/dllimport macro on
  # Windows; consumers of the installed library get MIO_SHARED from the
  # INTERFACE definition on the shared lib below.
  target_compile_definitions(meshioplusplus_c_obj
    PRIVATE MIO_BUILDING MIO_SHARED MIO_VERSION_STRING="${PROJECT_VERSION}")
  target_link_libraries(meshioplusplus_c_obj PUBLIC meshioplusplus_core_obj)

  # PRIVATE link: the object files are embedded, but the C++ core's usage
  # requirements (in-tree include dirs, backend macros, HDF5/... link deps)
  # stay out of the exported interface -- the installed surface is the C
  # header alone. Both object libraries must be linked DIRECTLY: CMake embeds
  # only directly-linked OBJECT libraries' objects (a transitive one, like
  # core_obj via c_obj, would contribute usage requirements but no objects,
  # leaving the .so with undefined registry/format symbols).
  add_library(meshioplusplus SHARED)
  target_link_libraries(meshioplusplus PRIVATE meshioplusplus_c_obj meshioplusplus_core_obj)
  target_include_directories(meshioplusplus
    INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/bindings/c/include>
              $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
  target_compile_definitions(meshioplusplus INTERFACE MIO_SHARED)
  set_target_properties(meshioplusplus PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION 0)  # C ABI declared unstable pre-1.0 of the C API
  if(MESHIOPLUSPLUS_STATIC_RUNTIME AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_link_options(meshioplusplus PRIVATE -static-libgcc -static-libstdc++)
    if(NOT APPLE)
      # Exporting the static libstdc++ would mix it with the system's one that R or
      # Julia has loaded (the #306 crash above), so only the C interface is exported.
      set(_mio_exports_map ${CMAKE_CURRENT_SOURCE_DIR}/bindings/c/exports.map)
      target_link_options(meshioplusplus PRIVATE "LINKER:--version-script=${_mio_exports_map}")
      set_target_properties(meshioplusplus PROPERTIES LINK_DEPENDS ${_mio_exports_map})
    endif()
  elseif(MESHIOPLUSPLUS_STATIC_RUNTIME AND MSVC)
    set_property(TARGET meshioplusplus PROPERTY
      MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  endif()

  # With Ninja `meshioplusplus` names the CLI's file when the tree builds that too.
  add_custom_target(meshioplusplus_c_library DEPENDS meshioplusplus)

  # The component `c` is what tools/build_c_library.sh installs out of a tree that
  # holds the CLI as well.
  install(TARGETS meshioplusplus EXPORT meshioplusplusTargets
          LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT c
          ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT c
          RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT c)
  install(FILES bindings/c/include/meshioplusplus/meshioplusplus.h
                src/cpp/include/meshioplusplus/plugin_api.h
          DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/meshioplusplus COMPONENT c)
  # NOTE: the export set, the package config and the version file are written
  # once, after this block, because MESHIOPLUSPLUS_INSTALL_CPP feeds the same
  # meshioplusplusTargets export -- either option alone must still produce a
  # complete, usable find_package().

  # pkg-config, the lingua franca of HPC build systems. MIO_PC_LIBS_PRIVATE is
  # computed once above and shared with the C++ .pc file.
  configure_file(cmake/meshioplusplus.pc.in
                 ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplus.pc @ONLY)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplus.pc
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig COMPONENT c)
endif()

# ---------------------------------------------------------------------------
# The export set + package config, written once for whichever of the two
# installable surfaces was enabled. Both feed the same `meshioplusplusTargets`
# export, so one find_package(meshioplusplus) serves both APIs and
# `COMPONENTS C` / `COMPONENTS CXX` select between them.
# ---------------------------------------------------------------------------
if(MESHIOPLUSPLUS_BUILD_C_API OR MESHIOPLUSPLUS_INSTALL_CPP)
  include(CMakePackageConfigHelpers)

  set(_mio_export_modules "")
  if(MESHIOPLUSPLUS_BUILD_MODULE)
    set(_mio_export_modules CXX_MODULES_DIRECTORY modules)
  endif()
  install(EXPORT meshioplusplusTargets NAMESPACE meshioplusplus::
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/meshioplusplus
          ${_mio_export_modules} COMPONENT c)
  configure_package_config_file(cmake/meshioplusplusConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplusConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/meshioplusplus)
  write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplusConfigVersion.cmake
    COMPATIBILITY SameMajorVersion)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplusConfig.cmake
                ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplusConfigVersion.cmake
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/meshioplusplus COMPONENT c)
endif()

# A second pkg-config file for the C++ API, deliberately NOT an extension of the
# C one: `pkg-config --cflags meshioplusplus` must keep working for a plain-C
# consumer compiling with -std=c99 (doc/examples/c_api_example.c does exactly
# that in CI), so it can never grow -std=c++20 or the backend macro.
if(MESHIOPLUSPLUS_INSTALL_CPP AND _mio_default_backend_lc)
  set(MIO_CXX_PC_BACKEND "${_meshioplusplus_mesh_backend}")
  set(MIO_CXX_PC_LIB "meshioplusplus_core_${_mio_default_backend_lc}")
  set(MIO_CXX_PC_CFLAGS_EXTRA "")
  if(MESHIOPLUSPLUS_NO_STD_SPAN)
    string(APPEND MIO_CXX_PC_CFLAGS_EXTRA " -DMESHIOPLUSPLUS_NO_STD_SPAN")
  endif()
  # The .pc file's prefix is two directories above it: in a wheel that is the
  # package directory, which CMAKE_INSTALL_INCLUDEDIR names once more.
  set(MIO_CXX_PC_INCLUDEDIR "${MIO_PC_INCLUDEDIR}")
  if(MESHIOPLUSPLUS_PYTHON_SHARED_CORE)
    set(MIO_CXX_PC_INCLUDEDIR "\${prefix}/include")
  endif()
  configure_file(cmake/meshioplusplus-cxx.pc.in
                 ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplus-cxx.pc @ONLY)
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/meshioplusplus-cxx.pc
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
endif()

# --------------------------------------------------------------------------
# Fortran module (bindings/fortran/): a modern OO Fortran 2008 interface
# (`type(mio_mesh)` with type-bound procedures) layered on the C API via
# ISO_C_BINDING. The .f90 source is installed alongside the compiled .mod
# because .mod files are compiler-(major-version-)specific -- consumers on a
# different compiler recompile the module from source (the HDF5 approach).
# --------------------------------------------------------------------------
if(MESHIOPLUSPLUS_BUILD_FORTRAN)
  enable_language(Fortran)
  add_library(meshioplusplus_fortran SHARED bindings/fortran/meshioplusplus.f90)
  target_link_libraries(meshioplusplus_fortran PUBLIC meshioplusplus)
  set_target_properties(meshioplusplus_fortran PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION 0
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fortran_modules)
  target_include_directories(meshioplusplus_fortran INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/fortran_modules>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/meshioplusplus/fortran>)

  install(TARGETS meshioplusplus_fortran EXPORT meshioplusplusTargets
          LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
          ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
          RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/fortran_modules/meshioplusplus.mod
                bindings/fortran/meshioplusplus.f90
          DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/meshioplusplus/fortran)
endif()

# --------------------------------------------------------------------------
# Optional standalone C++ tests (GoogleTest via CTest). OFF by default so that
# `pip install .` / cibuildwheel never build them. Enable with
# `-DMESHIO_BUILD_TESTS=ON` for a direct CMake configure.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_BUILD_TESTS "Build the C++ GoogleTest suite" OFF)
if(MESHIOPLUSPLUS_BUILD_TESTS)
  include(CTest)
  include(FetchContent)
  include("${CMAKE_CURRENT_SOURCE_DIR}/cmake/MioGithubArchive.cmake")
  set(_mio_gtest_sha256 7b42b4d6ed48810c5362c265a17faebe90dc2373c885e5216439d37927f02926)
  mio_github_archive(_mio_gtest_archive REPO google/googletest TAG v1.15.2
                     PREFIX googletest-1.15.2/ SHA256 ${_mio_gtest_sha256})
  FetchContent_Declare(
    googletest
    URL "${_mio_gtest_archive}"
    URL_HASH SHA256=${_mio_gtest_sha256})
  set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
  # Keep `cmake --install` of a tests-enabled tree from installing gtest
  # next to the C API (relevant since MESHIOPLUSPLUS_BUILD_C_API).
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)

  file(GLOB MESHIOPLUSPLUS_TEST_SOURCES tests/cpp/*.cpp)
  if(NOT MESHIOPLUSPLUS_BUILD_C_API)
    list(REMOVE_ITEM MESHIOPLUSPLUS_TEST_SOURCES
         ${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/test_c_api.cpp
         ${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp/test_quick_offset_decimate.cpp)
  endif()
  # The header-only Conduit Blueprint adapter (roadmap 10.1) is tested against
  # LLNL Conduit when CMake finds it (Conduit_DIR or CMAKE_PREFIX_PATH); its
  # test lives in tests/cpp/conduit/, outside the glob above.
  find_package(Conduit CONFIG QUIET)
  if(TARGET conduit::conduit AND TARGET conduit_blueprint)
    add_executable(meshioplusplus_conduit_tests tests/cpp/conduit/test_conduit_blueprint.cpp)
    target_link_libraries(meshioplusplus_conduit_tests
                          PRIVATE meshioplusplus_core_obj GTest::gtest_main conduit::conduit
                                  conduit_blueprint)
    add_test(NAME meshioplusplus_conduit_tests COMMAND meshioplusplus_conduit_tests)
    message(STATUS "meshio++: Conduit ${Conduit_VERSION} found; building the Blueprint adapter test")
  endif()
  add_executable(meshioplusplus_tests ${MESHIOPLUSPLUS_TEST_SOURCES})
  target_include_directories(meshioplusplus_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp)
  # The Polyscope payload builder is CLI-side but deliberately Polyscope-free,
  # so its invariants are tested here in the default build -- no OpenGL needed.
  target_sources(meshioplusplus_tests
                 PRIVATE src/cpp/cli/view_payload.cpp src/cpp/cli/viewers.cpp src/cpp/cli/terminal.cpp
                         src/cpp/cli/render_args.cpp src/cpp/cli/tui/input.cpp
                         src/cpp/cli/tui/loop.cpp src/cpp/cli/tui/probe.cpp src/cpp/cli/tui/session_file.cpp src/cpp/cli/tui/series.cpp
      src/cpp/cli/tui/music.cpp)
  target_link_libraries(meshioplusplus_tests PRIVATE meshioplusplus_core_obj GTest::gtest_main)
  option(MESHIOPLUSPLUS_USE_PCH "Use precompiled headers for meshioplusplus_tests (roadmap 3.17.3)" OFF)
  if(MESHIOPLUSPLUS_USE_PCH)
    target_precompile_headers(meshioplusplus_tests PRIVATE
      <gtest/gtest.h>
      <meshioplusplus/mesh.hpp>
      <meshioplusplus/mesh_api.hpp>
      <algorithm>
      <cmath>
      <cstdint>
      <string>
      <vector>)
  endif()
  if(MESHIOPLUSPLUS_BUILD_C_API)
    # Link the C API's objects directly (not the shared lib): the gtest binary
    # then needs no install RPATH and the per-backend CI legs stay one-target.
    target_link_libraries(meshioplusplus_tests PRIVATE meshioplusplus_c_obj)
  endif()

  # Plugins of the C contract (plugin_api.h): pure C99, one header, nothing linked.
  # On MSVC the plugin takes the other C runtime than the tests' (/MT against /MD).
  foreach(_flavour c99 c99refuses)
    add_library(meshioplusplus_plugin_${_flavour} MODULE tests/cpp/plugin/fake_c_plugin.c)
    set_target_properties(meshioplusplus_plugin_${_flavour} PROPERTIES
      PREFIX "" OUTPUT_NAME meshioplusplus_plugin_${_flavour} C_STANDARD 99 C_EXTENSIONS OFF
      MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>"
      LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/test_plugins/${_flavour}")
    target_include_directories(meshioplusplus_plugin_${_flavour} PRIVATE
      ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/include)
    add_dependencies(meshioplusplus_tests meshioplusplus_plugin_${_flavour})
  endforeach()
  target_compile_definitions(meshioplusplus_plugin_c99refuses PRIVATE FAKE_C_PLUGIN_REFUSES)
  target_compile_definitions(meshioplusplus_tests PRIVATE
    MESHIOPLUSPLUS_TEST_C_PLUGIN="$<TARGET_FILE:meshioplusplus_plugin_c99>"
    MESHIOPLUSPLUS_TEST_C_PLUGIN_REFUSES="$<TARGET_FILE:meshioplusplus_plugin_c99refuses>")

  if(NOT WIN32)
    # Plugin tests: the executable exports the core's functions (-rdynamic) and
    # two fake plugins resolve them from it, as the CLI's plugins do.
    set_target_properties(meshioplusplus_tests PROPERTIES ENABLE_EXPORTS ON)
    foreach(_flavour fake fakebad)
      add_library(meshioplusplus_plugin_${_flavour} MODULE tests/cpp/plugin/fake_plugin.cpp)
      set_target_properties(meshioplusplus_plugin_${_flavour} PROPERTIES
        PREFIX "" OUTPUT_NAME meshioplusplus_plugin_${_flavour} CXX_STANDARD 20
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/test_plugins/${_flavour}")
      target_compile_definitions(meshioplusplus_plugin_${_flavour} PRIVATE
        MESHIOPLUSPLUS_MESH_BACKEND_${_meshioplusplus_mesh_backend})
      target_include_directories(meshioplusplus_plugin_${_flavour} PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/include)
      if(APPLE)
        target_link_options(meshioplusplus_plugin_${_flavour} PRIVATE -undefined dynamic_lookup)
      endif()
      add_dependencies(meshioplusplus_tests meshioplusplus_plugin_${_flavour})
    endforeach()
    # The one built for another ABI version.
    target_compile_definitions(meshioplusplus_plugin_fakebad PRIVATE FAKE_PLUGIN_ABI=1)
    target_compile_definitions(meshioplusplus_tests PRIVATE
      MESHIOPLUSPLUS_TEST_PLUGIN="$<TARGET_FILE:meshioplusplus_plugin_fake>"
      MESHIOPLUSPLUS_TEST_PLUGIN_BAD_ABI="$<TARGET_FILE:meshioplusplus_plugin_fakebad>"
      MESHIOPLUSPLUS_TEST_PLUGIN_DIR="$<TARGET_FILE_DIR:meshioplusplus_plugin_fake>")
  endif()

  include(GoogleTest)
  gtest_discover_tests(meshioplusplus_tests)
  # The surface-boolean spike's measurement harness (roadmap 7.8,
  # doc/spikes.md; tools/boolean_corpus.py runs it on Thingi10K pairs).
  add_executable(meshioplusplus_boolean_spike src/cpp/benchmark/boolean_spike.cpp)
  target_link_libraries(meshioplusplus_boolean_spike PRIVATE meshioplusplus_core_obj)
  # fit_cad's KPI harness (doc/fit_cad_freeform_plan.md; tools/fit_cad_kpi.py
  # runs it). It builds the tests' generated fixtures, which include gtest.
  add_executable(meshioplusplus_fit_cad_kpi src/cpp/benchmark/fit_cad_kpi.cpp)
  target_include_directories(meshioplusplus_fit_cad_kpi PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests/cpp)
  target_link_libraries(meshioplusplus_fit_cad_kpi PRIVATE meshioplusplus_core_obj GTest::gtest)

  if(MESHIOPLUSPLUS_BUILD_FORTRAN)
    # Plain Fortran program, nonzero exit on any failed check; argv[1] is a
    # path prefix for the files it writes.
    add_executable(meshioplusplus_fortran_test tests/fortran/test_fortran_api.f90)
    target_link_libraries(meshioplusplus_fortran_test PRIVATE meshioplusplus_fortran)
    add_test(NAME fortran_api
             COMMAND meshioplusplus_fortran_test ${CMAKE_CURRENT_BINARY_DIR}/fortran_test_out)
  endif()

  if(MESHIOPLUSPLUS_BUILD_PYTHON)
    # Fold `pytest tests/python/` into the same `ctest` run as the GoogleTest
    # suite above, so one command exercises both. This CMake tree doesn't
    # itself install the wheel, so it only wires the test up when the package
    # (and pytest) are already importable by Python_EXECUTABLE -- i.e. the
    # environment has been `pip install -e .`'d per the README's Testing
    # section -- and otherwise leaves ctest to the C++ suite with a note here.
    execute_process(
      COMMAND ${Python_EXECUTABLE} -c "import pytest, meshioplusplus"
      RESULT_VARIABLE MESHIOPLUSPLUS_PYTEST_IMPORT_RESULT
      OUTPUT_QUIET ERROR_QUIET)
    if(MESHIOPLUSPLUS_PYTEST_IMPORT_RESULT EQUAL 0)
      add_test(NAME python_suite
               COMMAND ${Python_EXECUTABLE} -m pytest tests/python
               WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    else()
      message(STATUS "meshio++: skipping ctest's python_suite test -- "
                      "`import pytest, meshioplusplus` failed for "
                      "${Python_EXECUTABLE} (run `pip install -e .` and "
                      "`pip install pytest` first)")
    endif()
  endif()
endif()

# --------------------------------------------------------------------------
# Reader fuzzing (tests/fuzz/, doc/fuzzing.md). One harness serves every
# registry reader; the format comes from MIO_FUZZ_FORMAT, -format=<name> or
# the binary's name (meshioplusplus_fuzz_read_<format>, for OSS-Fuzz-style
# per-format copies). The replay driver is the same harness with a main() that
# feeds files, so any compiler runs the committed regression inputs in ctest.
# The operation targets (tests/fuzz/fuzz_mesh_cad.cpp: mesh_cad_surface and
# triangulate_polygon_2d, roadmap 6.1.5) take the target from the binary's
# name the same way, and replay through meshioplusplus_fuzz_ops_replay; those over a
# mesh (tests/fuzz/fuzz_ops_mesh.cpp) replay through meshioplusplus_fuzz_op_mesh_replay.
# --------------------------------------------------------------------------
set(_mio_fuzz_mesh_ops clean repair convert_cells decimate diagnose extract_surface
                       tetrahedralize split_non_manifold fill_holes fix_cell_orientation
                       stitch remove_degenerate_faces repair_ladder wrap)
if(MESHIOPLUSPLUS_BUILD_FUZZERS)
  add_executable(meshioplusplus_fuzz_read tests/fuzz/fuzz_read.cpp)
  target_link_libraries(meshioplusplus_fuzz_read PRIVATE meshioplusplus_core_obj)
  if(MESHIOPLUSPLUS_FUZZING_ENGINE)
    # Keep usage requirements on the CMake target: hand-linking object globs
    # loses feature macros, transitive libraries and newly nested sources.
    separate_arguments(_mio_fuzz_engine NATIVE_COMMAND "${MESHIOPLUSPLUS_FUZZING_ENGINE}")
    target_link_libraries(meshioplusplus_fuzz_read PRIVATE ${_mio_fuzz_engine})
  else()
    target_compile_options(meshioplusplus_fuzz_read PRIVATE -fsanitize=fuzzer)
    target_link_options(meshioplusplus_fuzz_read PRIVATE -fsanitize=fuzzer)
  endif()
  foreach(_op IN ITEMS mesh_cad_surface triangulate_polygon_2d adapt_volume)
    add_executable(meshioplusplus_fuzz_${_op} tests/fuzz/fuzz_mesh_cad.cpp)
    target_link_libraries(meshioplusplus_fuzz_${_op} PRIVATE meshioplusplus_core_obj)
    if(MESHIOPLUSPLUS_FUZZING_ENGINE)
      target_link_libraries(meshioplusplus_fuzz_${_op} PRIVATE ${_mio_fuzz_engine})
    else()
      target_compile_options(meshioplusplus_fuzz_${_op} PRIVATE -fsanitize=fuzzer)
      target_link_options(meshioplusplus_fuzz_${_op} PRIVATE -fsanitize=fuzzer)
    endif()
  endforeach()
  # Round-trip, untrusted-mesh operation, parser and C API fuzz targets (roadmap 3.12).
  add_executable(meshioplusplus_fuzz_roundtrip tests/fuzz/fuzz_roundtrip.cpp)
  target_link_libraries(meshioplusplus_fuzz_roundtrip PRIVATE meshioplusplus_core_obj)
  add_executable(meshioplusplus_fuzz_pipeline_json tests/fuzz/fuzz_parsers.cpp)
  target_link_libraries(meshioplusplus_fuzz_pipeline_json PRIVATE meshioplusplus_core_obj)
  add_executable(meshioplusplus_fuzz_mcp tests/fuzz/fuzz_mcp.cpp)
  target_link_libraries(meshioplusplus_fuzz_mcp PRIVATE meshioplusplus_core_obj)
  target_include_directories(meshioplusplus_fuzz_mcp PRIVATE src/cpp/src)
  set(_mio_extra_fuzzers meshioplusplus_fuzz_roundtrip meshioplusplus_fuzz_pipeline_json
      meshioplusplus_fuzz_mcp)
  foreach(_op IN LISTS _mio_fuzz_mesh_ops)
    add_executable(meshioplusplus_fuzz_op_${_op} tests/fuzz/fuzz_ops_mesh.cpp)
    target_link_libraries(meshioplusplus_fuzz_op_${_op} PRIVATE meshioplusplus_core_obj)
    list(APPEND _mio_extra_fuzzers meshioplusplus_fuzz_op_${_op})
  endforeach()
  if(TARGET meshioplusplus)
    add_executable(meshioplusplus_fuzz_c_api tests/fuzz/fuzz_c_api.cpp)
    target_link_libraries(meshioplusplus_fuzz_c_api PRIVATE meshioplusplus)
    list(APPEND _mio_extra_fuzzers meshioplusplus_fuzz_c_api)
  endif()
  foreach(_ft IN LISTS _mio_extra_fuzzers)
    if(MESHIOPLUSPLUS_FUZZING_ENGINE)
      target_link_libraries(${_ft} PRIVATE ${_mio_fuzz_engine})
    else()
      target_compile_options(${_ft} PRIVATE -fsanitize=fuzzer)
      target_link_options(${_ft} PRIVATE -fsanitize=fuzzer)
    endif()
  endforeach()
  if(MESHIOPLUSPLUS_WITH_HDF5 AND HDF5_FOUND)
    add_executable(meshioplusplus_fuzz_hdf5 tests/fuzz/fuzz_read.cpp tests/fuzz/hdf5_mutator.cpp)
    target_link_libraries(meshioplusplus_fuzz_hdf5 PRIVATE meshioplusplus_core_obj)
    if(MESHIOPLUSPLUS_FUZZING_ENGINE)
      target_link_libraries(meshioplusplus_fuzz_hdf5 PRIVATE ${_mio_fuzz_engine})
    else()
      target_compile_options(meshioplusplus_fuzz_hdf5 PRIVATE -fsanitize=fuzzer)
      target_link_options(meshioplusplus_fuzz_hdf5 PRIVATE -fsanitize=fuzzer)
      # Fault-inject into the real mutator under libFuzzer's signal/death
      # handlers, independently of reader defects or library versions.
      add_executable(meshioplusplus_fuzz_mutator_probe
        tests/fuzz/mutator_isolation_probe.cpp tests/fuzz/hdf5_mutator.cpp)
      target_link_libraries(meshioplusplus_fuzz_mutator_probe PRIVATE meshioplusplus_core_obj)
      target_compile_options(meshioplusplus_fuzz_mutator_probe PRIVATE -fsanitize=fuzzer)
      target_link_options(meshioplusplus_fuzz_mutator_probe PRIVATE -fsanitize=fuzzer)
    endif()
  endif()
endif()
if(MESHIOPLUSPLUS_BUILD_TESTS OR MESHIOPLUSPLUS_BUILD_FUZZERS)
  add_executable(meshioplusplus_fuzz_replay tests/fuzz/fuzz_read.cpp tests/fuzz/replay_main.cpp)
  target_link_libraries(meshioplusplus_fuzz_replay PRIVATE meshioplusplus_core_obj)
  add_executable(meshioplusplus_fuzz_ops_replay tests/fuzz/fuzz_mesh_cad.cpp
                 tests/fuzz/replay_main.cpp)
  target_link_libraries(meshioplusplus_fuzz_ops_replay PRIVATE meshioplusplus_core_obj)
  add_executable(meshioplusplus_fuzz_op_mesh_replay tests/fuzz/fuzz_ops_mesh.cpp
                 tests/fuzz/replay_main.cpp)
  target_link_libraries(meshioplusplus_fuzz_op_mesh_replay PRIVATE meshioplusplus_core_obj)
  add_executable(meshioplusplus_fuzz_seeds tests/fuzz/seed_main.cpp)
  target_link_libraries(meshioplusplus_fuzz_seeds PRIVATE meshioplusplus_core_obj)
endif()
if(MESHIOPLUSPLUS_BUILD_TESTS)
  # One ctest per format directory of minimized crash inputs. A format this
  # build compiled out is skipped by the driver (exit 0 with a note). An
  # op_<name> directory holds inputs of an operation target instead.
  file(GLOB _mio_fuzz_regression_dirs LIST_DIRECTORIES true
       ${CMAKE_CURRENT_SOURCE_DIR}/tests/fuzz/regressions/*)
  foreach(_d IN LISTS _mio_fuzz_regression_dirs)
    if(IS_DIRECTORY ${_d})
      get_filename_component(_fmt ${_d} NAME)
      string(REGEX REPLACE "^op_" "" _op ${_fmt})
      if(_fmt MATCHES "^op_" AND _op IN_LIST _mio_fuzz_mesh_ops)
        add_test(NAME fuzz_regression_${_fmt}
                 COMMAND meshioplusplus_fuzz_op_mesh_replay -format=${_fmt} ${_d})
      elseif(_fmt MATCHES "^op_")
        add_test(NAME fuzz_regression_${_fmt}
                 COMMAND meshioplusplus_fuzz_ops_replay -format=${_fmt} ${_d})
      else()
        add_test(NAME fuzz_regression_${_fmt}
                 COMMAND meshioplusplus_fuzz_replay -format=${_fmt} ${_d})
      endif()
      # An h5m and a fluent_h5 input make HDF5 ask for a huge metadata
      # allocation, which it reports as an error only when null allocations are
      # allowed, as the HDF5 campaigns run (fuzz.yml). Keep the sanitizer policy
      # of the leg and allow null allocations for these replays.
      if(_fmt STREQUAL "h5m" OR _fmt STREQUAL "fluent_h5")
        set_tests_properties(fuzz_regression_${_fmt} PROPERTIES
          ENVIRONMENT "ASAN_OPTIONS=detect_leaks=1:abort_on_error=1:strict_string_checks=1:allocator_may_return_null=1")
      endif()
    endif()
  endforeach()
endif()

# --------------------------------------------------------------------------
# C++ backend benchmark (src/cpp/benchmark/bench_backends.cpp): one binary per
# mesh backend (the backend is a compile-time choice); benchmark/
# bench_backends.sh builds all three variants and collates the CSV output.
# No external benchmark framework -- std::chrono, warmup + median-of-N.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_BUILD_BENCHMARKS "Build the C++ mesh-backend benchmark binary" OFF)
if(MESHIOPLUSPLUS_BUILD_BENCHMARKS)
  add_executable(meshioplusplus_bench src/cpp/benchmark/bench_backends.cpp)
  target_link_libraries(meshioplusplus_bench PRIVATE meshioplusplus_core_obj)
  # Operations over a size sweep (bench_ops.cpp; tools/bench_ops.sh sweeps the
  # parallel backends and thread counts).
  add_executable(meshioplusplus_bench_ops src/cpp/benchmark/bench_ops.cpp)
  target_link_libraries(meshioplusplus_bench_ops PRIVATE meshioplusplus_core_obj)
  # Allocation-counting twin of bench_ops (roadmap 5.28.1): links an opt-in
  # global operator new/delete counter into this binary only, never the library
  # or the default bench_ops binary.
  add_executable(meshioplusplus_bench_ops_allocs
                 src/cpp/benchmark/bench_ops.cpp
                 src/cpp/benchmark/bench_allocs.cpp)
  target_link_libraries(meshioplusplus_bench_ops_allocs PRIVATE meshioplusplus_core_obj)
  target_compile_definitions(meshioplusplus_bench_ops_allocs PRIVATE MESHIOPLUSPLUS_BENCH_ALLOCS=1)
  # The core's maps and sets against the candidates that could replace them
  # (bench_containers.cpp; roadmap 5.22).
  add_executable(meshioplusplus_bench_containers src/cpp/benchmark/bench_containers.cpp)
  target_link_libraries(meshioplusplus_bench_containers PRIVATE meshioplusplus_core_obj)
  # One large mesh written a slice at a time, with its peak memory
  # (bench_block_writer.cpp; roadmap 5.16).
  add_executable(meshioplusplus_bench_block_writer src/cpp/benchmark/bench_block_writer.cpp)
  target_link_libraries(meshioplusplus_bench_block_writer PRIVATE meshioplusplus_core_obj)
endif()

# --------------------------------------------------------------------------
# Native command-line binary (src/cpp/cli/main.cpp): a Python-free CLI over
# meshioplusplus_core_obj, mirroring the Python console script's verbs
# (convert/info/ascii/binary/compress/decompress/quality/extract-surface/
# reorder/diff). Installed executable name is `meshioplusplus`. Opt-in like the
# other executables; works under any mesh/parallel backend and optional-dep set.
# --------------------------------------------------------------------------
option(MESHIOPLUSPLUS_BUILD_CLI "Build the native command-line binary" OFF)
if(MESHIOPLUSPLUS_BUILD_CLI)
  add_executable(meshioplusplus_cli
    src/cpp/cli/main.cpp
    src/cpp/cli/cli_common.cpp
    src/cpp/cli/cli_io.cpp
    src/cpp/cli/cli_ops_cad.cpp
    src/cpp/cli/cli_ops_curved.cpp
    src/cpp/cli/cli_ops_math.cpp
    src/cpp/cli/cli_ops_geo.cpp
    src/cpp/cli/cli_ops_mesh.cpp
    src/cpp/cli/cli_ops_remesh.cpp
    src/cpp/cli/cli_data.cpp)
  target_sources(meshioplusplus_cli PRIVATE src/cpp/cli/view_payload.cpp src/cpp/cli/viewers.cpp src/cpp/cli/terminal.cpp
                                           src/cpp/cli/render_args.cpp src/cpp/cli/tui/input.cpp
                                           src/cpp/cli/tui/loop.cpp src/cpp/cli/tui/probe.cpp src/cpp/cli/tui/session_file.cpp src/cpp/cli/tui/series.cpp
      src/cpp/cli/tui/music.cpp)
  target_link_libraries(meshioplusplus_cli PRIVATE meshioplusplus_core_obj)
  if(NOT WIN32 AND NOT (MESHIOPLUSPLUS_STATIC_RUNTIME AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU"))
    # A plugin of the C++ contract resolves the core's functions from the CLI. Not with
    # a static libstdc++: exporting that would mix it with the system's, which the
    # libraries of the other plugins load (the #306 crash above). Such a CLI takes the
    # plugins of the C contract, which need nothing of it.
    set_target_properties(meshioplusplus_cli PROPERTIES ENABLE_EXPORTS ON)
  endif()
  target_compile_definitions(meshioplusplus_cli
    PRIVATE MESHIOPLUSPLUS_CLI_VERSION="${PROJECT_VERSION}")

  # The viewer. PRIVATE on purpose -- nothing else in the project may acquire an
  # OpenGL dependency through it.
  if(MESHIOPLUSPLUS_WITH_POLYSCOPE AND NOT EMSCRIPTEN)
    include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/polyscope.cmake)
    if(TARGET polyscope)
      message(STATUS "meshio++: Polyscope viewer enabled (CLI only)")
      target_sources(meshioplusplus_cli PRIVATE src/cpp/providers/polyscope/polyscope_provider.cpp)
      target_link_libraries(meshioplusplus_cli PRIVATE polyscope)
      target_compile_definitions(meshioplusplus_cli PRIVATE MESHIOPLUSPLUS_HAS_POLYSCOPE)
    else()
      message(STATUS
        "meshio++: Polyscope requested but src/cpp/third_party/polyscope is empty - "
        "run `git submodule update --init --recursive`; view/screenshot will raise")
    endif()
  endif()
  set_target_properties(meshioplusplus_cli PROPERTIES OUTPUT_NAME meshioplusplus)
  if(MESHIOPLUSPLUS_STATIC_RUNTIME)
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      target_link_options(meshioplusplus_cli PRIVATE -static-libgcc -static-libstdc++)
    elseif(MSVC)
      # CMP0091 (NEW via the top-of-file cmake_minimum_required range) makes this
      # property authoritative regardless of when the target was created: static
      # CRT (/MT, /MTd for Debug) so the binary needs no vcredist at runtime.
      set_property(TARGET meshioplusplus_cli PROPERTY
        MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
    endif()
  endif()
  include(GNUInstallDirs)
  install(TARGETS meshioplusplus_cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endif()

# --------------------------------------------------------------------------
# Warnings (MESHIOPLUSPLUS_WARNINGS): every first-party target that exists, with
# the vendored sources exempted. Last in the file so every target is defined.
# --------------------------------------------------------------------------
if(MESHIOPLUSPLUS_WARNINGS)
  set(_mio_vendored_sources ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/third_party/pugixml/pugixml.cpp
                            ${_mio_gidpost_sources})
  if(_mio_vendored_sources AND NOT MSVC)
    set_source_files_properties(${_mio_vendored_sources} PROPERTIES COMPILE_OPTIONS -w)
  elseif(_mio_vendored_sources)
    set_source_files_properties(${_mio_vendored_sources} PROPERTIES COMPILE_OPTIONS /w)
  endif()
  foreach(_mio_t
      meshioplusplus_core_obj meshioplusplus_core_meshio meshioplusplus_core_native
      meshioplusplus_core_kratos _core meshioplusplus_c_obj meshioplusplus
      meshioplusplus_cli meshioplusplus_tests meshioplusplus_bench
      meshioplusplus_bench_ops meshioplusplus_bench_ops_allocs meshioplusplus_bench_containers
      meshioplusplus_bench_block_writer)
    meshioplusplus_target_warnings(${_mio_t})
  endforeach()
  foreach(_mio_t
      meshioplusplus_core_obj meshioplusplus_core_meshio meshioplusplus_core_native
      meshioplusplus_core_kratos meshioplusplus_c_obj meshioplusplus meshioplusplus_cli)
    meshioplusplus_target_warnings(${_mio_t} CORE)
  endforeach()
endif()

# Hardened standard library (MESHIOPLUSPLUS_HARDENED_STL), on the same targets.
if(MESHIOPLUSPLUS_HARDENED_STL)
  foreach(_mio_t
      meshioplusplus_core_obj meshioplusplus_core_meshio meshioplusplus_core_native
      meshioplusplus_core_kratos _core meshioplusplus_c_obj meshioplusplus
      meshioplusplus_cli meshioplusplus_tests meshioplusplus_bench
      meshioplusplus_bench_ops meshioplusplus_bench_ops_allocs meshioplusplus_bench_containers
      meshioplusplus_bench_block_writer)
    meshioplusplus_target_hardened_stl(${_mio_t})
  endforeach()
endif()

# Release binary hardening (MESHIOPLUSPLUS_HARDENING), PRIVATE on the same targets.
if(MESHIOPLUSPLUS_HARDENING)
  foreach(_mio_t
      meshioplusplus_core_obj meshioplusplus_core_meshio meshioplusplus_core_native
      meshioplusplus_core_kratos _core meshioplusplus_c_obj meshioplusplus
      meshioplusplus_cli meshioplusplus_tests meshioplusplus_bench
      meshioplusplus_bench_ops meshioplusplus_bench_ops_allocs meshioplusplus_bench_containers
      meshioplusplus_bench_block_writer)
    meshioplusplus_target_hardening(${_mio_t})
  endforeach()
endif()
