# The Polyscope submodule as the target `polyscope`, for the native CLI and for the
# viewer plugin; neither when it is not checked out (it needs `--recursive`).
# Everything is static and position-independent, so that a plugin can hold it: on Linux
# it opens X11, OpenGL and EGL at run time and links none of them.
if(NOT TARGET polyscope AND
   EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/src/cpp/third_party/polyscope/CMakeLists.txt")
  # A function: what it sets stays out of the rest of the project.
  function(_meshioplusplus_add_polyscope)
    set(BUILD_SHARED_LIBS OFF)
    set(CMAKE_POSITION_INDEPENDENT_CODE ON)
    if(MSVC AND MESHIOPLUSPLUS_STATIC_RUNTIME)
      set(CMAKE_POLICY_DEFAULT_CMP0091 NEW)
      set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
      set(USE_MSVC_RUNTIME_LIBRARY_DLL OFF)
    endif()
    # EXCLUDE_FROM_ALL keeps its own examples and tests out of the build.
    add_subdirectory(src/cpp/third_party/polyscope EXCLUDE_FROM_ALL)
  endfunction()
  _meshioplusplus_add_polyscope()
  get_target_property(_ps_incs polyscope INTERFACE_INCLUDE_DIRECTORIES)
  if(_ps_incs)
    set_target_properties(polyscope PROPERTIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES "${_ps_incs}")
  endif()
endif()
