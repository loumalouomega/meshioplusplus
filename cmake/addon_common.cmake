# The preamble every add-on wheel's build shares (cmake/addon_<name>.cmake):
# Python, and the installed base wheel's CMake package, which the
# extension links instead of compiling the core again. See
# doc/python_packages_plan.md.
find_package(Python REQUIRED COMPONENTS Interpreter Development.Module ${SKBUILD_SABI_COMPONENT})

if(NOT meshioplusplus_DIR)
  execute_process(COMMAND "${Python_EXECUTABLE}" -c
                  "import meshioplusplus; print(meshioplusplus.get_cmake_dir())"
                  OUTPUT_VARIABLE meshioplusplus_DIR OUTPUT_STRIP_TRAILING_WHITESPACE
                  RESULT_VARIABLE _mio_rc)
  if(NOT _mio_rc EQUAL 0)
    message(FATAL_ERROR "meshio++: the base meshioplusplus wheel is not installed in the "
                        "build environment (pip install meshioplusplus==${PROJECT_VERSION})")
  endif()
endif()
find_package(meshioplusplus ${PROJECT_VERSION} EXACT CONFIG REQUIRED COMPONENTS CXX)

# Split wheels on GNU/Linux must share the dynamic libstdc++.so.6 (via
# gcc-toolset-13's libstdc++.so.6 + libstdc++_nonshared.a on manylinux_2_34) so
# STB_GNU_UNIQUE locale facet IDs never mix a static libstdc++ copy with the
# system libstdc++.so.6 loaded by NumPy (issue #306).
option(MESHIOPLUSPLUS_STATIC_RUNTIME "Link libgcc and libstdc++ statically (unsupported for GNU/Linux add-ons)" OFF)

# Adds an add-on's extension `_<name>`, installed into the `meshioplusplus_<name>`
# package: C++20, hidden symbols, and an RPATH to the base wheel's core beside the
# add-on's own libraries. scikit-build-core sets SKBUILD_SABI_VERSION (3.11, from
# wheel.py-api), which makes it an abi3 module; a free-threaded Python before 3.15
# has no stable ABI, and the version stays empty there.
function(meshioplusplus_add_addon target)
  if(MESHIOPLUSPLUS_STATIC_RUNTIME AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND NOT APPLE)
    message(FATAL_ERROR
      "meshio++: MESHIOPLUSPLUS_STATIC_RUNTIME is not supported for GNU/Linux "
      "add-on wheels (link libstdc++.so.6 dynamically so the base core, _core, "
      "add-ons and NumPy share one C++ runtime; see issue #306).")
  endif()
  set(_mio_sabi "")
  if(SKBUILD_SABI_VERSION)
    set(_mio_sabi USE_SABI ${SKBUILD_SABI_VERSION})
  endif()
  python_add_library(${target} MODULE ${_mio_sabi} WITH_SOABI ${ARGN})
  set_target_properties(${target} PROPERTIES
    CXX_STANDARD 20
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
    INSTALL_RPATH "$<IF:$<BOOL:${APPLE}>,@loader_path/../meshioplusplus/lib;@loader_path,$ORIGIN/../meshioplusplus/lib:$ORIGIN>")
  include(CheckIPOSupported)
  check_ipo_supported(RESULT _mio_ipo OUTPUT _mio_ipo_log LANGUAGES CXX)
  if(_mio_ipo)
    set_target_properties(${target} PROPERTIES INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
  endif()
  if(MSVC)
    target_compile_options(${target} PRIVATE /bigobj)
  endif()
  install(TARGETS ${target} DESTINATION meshioplusplus${target})
endfunction()
