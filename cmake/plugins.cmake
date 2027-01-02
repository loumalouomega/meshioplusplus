# Provider plugins for the native CLI, the C API and Python (roadmap 4.7.3, 4.19),
# built with -DMESHIOPLUSPLUS_BUILD_PLUGINS=ON: one shared library per provider that
# is found.
#
#   MESHIOPLUSPLUS_PLUGIN_PATH=<dir>:<dir>/meshioplusplus_plugin_mmg.so meshioplusplus adapt ...
#
# All but OpenCASCADE's speak the C contract of plugin_api.h (doc/c_plugins.md): the
# plugin carries what it needs of the core, hidden, so it works with a host of another
# compiler, C++ runtime or release, a statically linked CLI and Windows included.
#
# The OpenCASCADE plugin exports the two C++ entry points providers.hpp describes. It
# is built WITHOUT linking the core: the host (a CLI linked -rdynamic, or the C API
# library, promoted to global scope when it loads one) supplies the core's functions,
# so it needs the host's compiler, C++ runtime and release, which the ABI-version
# check makes explicit, and it does not exist on Windows.
set(MESHIOPLUSPLUS_PLUGIN_DIR "${CMAKE_BINARY_DIR}/plugins" CACHE PATH
    "Where the plugin libraries are built")

# What every plugin target shares: its name, hidden symbols, the core's macros and
# include directories, and where it goes.
function(_meshioplusplus_plugin_target name)
  add_library(meshioplusplus_plugin_${name} MODULE ${ARGN})
  set_target_properties(meshioplusplus_plugin_${name} PROPERTIES
    PREFIX "" OUTPUT_NAME meshioplusplus_plugin_${name} CXX_STANDARD 20
    CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON
    LIBRARY_OUTPUT_DIRECTORY "${MESHIOPLUSPLUS_PLUGIN_DIR}")
  if(APPLE)
    # detail/dynlib.cpp looks for .dylib; a MODULE is a .so by default there.
    set_target_properties(meshioplusplus_plugin_${name} PROPERTIES SUFFIX ".dylib")
  endif()
  target_compile_definitions(meshioplusplus_plugin_${name} PRIVATE
    MESHIOPLUSPLUS_MESH_BACKEND_${_meshioplusplus_mesh_backend} ${_mio_core_defs})
  target_include_directories(meshioplusplus_plugin_${name} PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/include ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/src)
  install(TARGETS meshioplusplus_plugin_${name}
          LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}/meshioplusplus/plugins)
endfunction()

# The C++ contract: the host supplies the core.
function(meshioplusplus_add_plugin name)
  file(GLOB _sources src/cpp/providers/${name}/*.cpp src/cpp/providers/${name}/plugin/*.cpp)
  _meshioplusplus_plugin_target(${name} ${_sources})
  if(APPLE)
    # The core's functions are the host's, resolved at load.
    target_link_options(meshioplusplus_plugin_${name} PRIVATE -undefined dynamic_lookup)
  endif()
endfunction()

# The core as an archive, of which a plugin takes the members it uses.
add_library(meshioplusplus_plugin_core STATIC EXCLUDE_FROM_ALL
            $<TARGET_OBJECTS:meshioplusplus_core_obj>)
# What the core links (a threading runtime, zlib); --as-needed keeps the used ones.
target_link_libraries(meshioplusplus_plugin_core INTERFACE
  $<TARGET_PROPERTY:meshioplusplus_core_obj,INTERFACE_LINK_LIBRARIES>)

set(_mio_plugin_symbols "${CMAKE_CURRENT_BINARY_DIR}/plugin_symbols.map")
file(WRITE "${_mio_plugin_symbols}" "{ global: mio_plugin_init_v1; local: *; };\n")

# The C contract: the plugin brings its own copy of the core.
function(meshioplusplus_add_c_plugin name)
  file(GLOB _sources src/cpp/providers/${name}/*.cpp src/cpp/providers/${name}/plugin/*.cpp)
  _meshioplusplus_plugin_target(${name} ${_sources} src/cpp/providers/c_plugin.cpp)
  string(TOUPPER ${name} _upper)
  target_compile_definitions(meshioplusplus_plugin_${name} PRIVATE MESHIOPLUSPLUS_HAS_${_upper})
  target_link_libraries(meshioplusplus_plugin_${name} PRIVATE meshioplusplus_plugin_core)
  if(APPLE)
    target_link_options(meshioplusplus_plugin_${name} PRIVATE
      -Wl,-dead_strip -Wl,-exported_symbol,_mio_plugin_init_v1)
  elseif(NOT MSVC)
    # Only the entry point leaves the plugin, not the core and not the C++ library's
    # templates either: the host's, of another version, would replace those.
    target_link_options(meshioplusplus_plugin_${name} PRIVATE
      -Wl,--as-needed -Wl,--gc-sections -Wl,--no-undefined
      "-Wl,--version-script=${_mio_plugin_symbols}")
  endif()
  if(MESHIOPLUSPLUS_STATIC_RUNTIME)
    if(MSVC)
      set_property(TARGET meshioplusplus_plugin_${name} PROPERTY
        MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
    elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      target_link_options(meshioplusplus_plugin_${name} PRIVATE -static-libgcc -static-libstdc++)
    endif()
  endif()
  message(STATUS "meshio++: plugin meshioplusplus_plugin_${name}")
endfunction()

# -- OpenCASCADE ---------------------------------------------------------------
if(NOT WIN32)
  find_package(OpenCASCADE CONFIG QUIET)
endif()
if(OpenCASCADE_FOUND AND NOT OpenCASCADE_VERSION VERSION_LESS 7.6)
  include(${CMAKE_CURRENT_LIST_DIR}/OcctToolkits.cmake)
  meshioplusplus_add_plugin(occt)
  target_compile_definitions(meshioplusplus_plugin_occt PRIVATE MESHIOPLUSPLUS_HAS_OCCT)
  target_include_directories(meshioplusplus_plugin_occt SYSTEM PRIVATE ${OpenCASCADE_INCLUDE_DIR})
  target_link_libraries(meshioplusplus_plugin_occt PRIVATE ${_mio_occt_libs})
  message(STATUS "meshio++: plugin meshioplusplus_plugin_occt (OpenCASCADE ${OpenCASCADE_VERSION})")
else()
  message(STATUS "meshio++: no OpenCASCADE 7.6 or later (or Windows): no OpenCASCADE plugin")
endif()

# -- Netgen --------------------------------------------------------------------
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_LIST_DIR})
find_package(Netgen QUIET)
if(NETGEN_FOUND)
  meshioplusplus_add_c_plugin(netgen)
  target_compile_definitions(meshioplusplus_plugin_netgen PRIVATE
    MESHIOPLUSPLUS_NETGEN_VERSION="${MESHIOPLUSPLUS_NETGEN_VERSION}")
  target_link_libraries(meshioplusplus_plugin_netgen PRIVATE netgen::nglib)
else()
  message(STATUS "meshio++: no Netgen: no Netgen plugin")
endif()

# -- MMG (dynamic only) --------------------------------------------------------
find_package(mmg CONFIG QUIET)
if(TARGET Mmg::libmmg_so)
  include(${CMAKE_CURRENT_LIST_DIR}/MmgProbe.cmake)
  meshioplusplus_add_c_plugin(mmg)
  target_compile_definitions(meshioplusplus_plugin_mmg PRIVATE
    MESHIOPLUSPLUS_MMG_VERSION="${_mio_mmg_version}")
  if(_mio_mmg_int64)
    target_compile_definitions(meshioplusplus_plugin_mmg PRIVATE MESHIOPLUSPLUS_MMG_INT64)
  endif()
  if(_mio_mmg_elas)
    target_compile_definitions(meshioplusplus_plugin_mmg PRIVATE MESHIOPLUSPLUS_HAS_MMG_ELAS)
  endif()
  target_link_libraries(meshioplusplus_plugin_mmg PRIVATE Mmg::libmmg_so ${_mio_mmg_elas_libs})
else()
  message(STATUS "meshio++: no shared MMG: no MMG plugin")
endif()

# -- METIS, Scotch, PROJ, Manifold, OpenVDB (looked for in CMakeLists.txt) ------
if(METIS_INCLUDE_DIR AND METIS_LIBRARY)
  meshioplusplus_add_c_plugin(metis)
  target_include_directories(meshioplusplus_plugin_metis PRIVATE ${METIS_INCLUDE_DIR})
  target_link_libraries(meshioplusplus_plugin_metis PRIVATE ${METIS_LIBRARY})
endif()
if(SCOTCH_INCLUDE_DIR AND SCOTCH_LIBRARY)
  meshioplusplus_add_c_plugin(scotch)
  target_include_directories(meshioplusplus_plugin_scotch PRIVATE ${SCOTCH_INCLUDE_DIR})
  target_link_libraries(meshioplusplus_plugin_scotch PRIVATE ${SCOTCH_LIBRARY})
  if(SCOTCHERR_LIBRARY)
    target_link_libraries(meshioplusplus_plugin_scotch PRIVATE ${SCOTCHERR_LIBRARY})
  endif()
endif()
if(TARGET PROJ::proj OR (PROJ_INCLUDE_DIR AND PROJ_LIBRARY))
  meshioplusplus_add_c_plugin(proj)
  if(TARGET PROJ::proj)
    target_link_libraries(meshioplusplus_plugin_proj PRIVATE PROJ::proj)
  else()
    target_include_directories(meshioplusplus_plugin_proj PRIVATE ${PROJ_INCLUDE_DIR})
    target_link_libraries(meshioplusplus_plugin_proj PRIVATE ${PROJ_LIBRARY})
  endif()
endif()
if(TARGET manifold::manifold)
  meshioplusplus_add_c_plugin(manifold)
  target_link_libraries(meshioplusplus_plugin_manifold PRIVATE manifold::manifold)
endif()
if(TARGET OpenVDB::openvdb)
  meshioplusplus_add_c_plugin(openvdb)
  target_link_libraries(meshioplusplus_plugin_openvdb PRIVATE OpenVDB::openvdb)
endif()

# -- Polyscope, the viewer of the CLI (the submodule) ---------------------------
# GLFW needs the X11 headers on Linux, and stops the whole configuration without them.
set(_mio_has_window_headers TRUE)
if(UNIX AND NOT APPLE)
  find_package(X11 QUIET)
  foreach(_header Xrandr Xinerama Xkb Xcursor Xi Xshape)
    if(NOT X11_${_header}_INCLUDE_PATH)
      set(_mio_has_window_headers FALSE)
    endif()
  endforeach()
endif()
if(MESHIOPLUSPLUS_WITH_POLYSCOPE OR _mio_has_window_headers)
  include(${CMAKE_CURRENT_LIST_DIR}/polyscope.cmake)
endif()
if(TARGET polyscope)
  meshioplusplus_add_c_plugin(polyscope)
  target_sources(meshioplusplus_plugin_polyscope PRIVATE src/cpp/cli/view_payload.cpp)
  target_link_libraries(meshioplusplus_plugin_polyscope PRIVATE polyscope)
else()
  message(STATUS "meshio++: no Polyscope submodule or X11 headers: no Polyscope plugin")
endif()
