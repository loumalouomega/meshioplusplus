# The C99 plugin of the tests by itself, as someone without meshio++'s build would
# make it: one header on the include path, nothing linked, the compiler's default
# runtime (/MD with MSVC, where the CLI has /MT). Run by tests/cli_c_plugin_smoke.sh.
cmake_minimum_required(VERSION 3.20)
project(meshioplusplus_c_plugin C)
add_library(meshioplusplus_plugin_c99 MODULE fake_c_plugin.c)
set_target_properties(meshioplusplus_plugin_c99 PROPERTIES
  PREFIX "" C_STANDARD 99 C_EXTENSIONS OFF
  LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/plugins$<0:>")
if(APPLE)
  set_target_properties(meshioplusplus_plugin_c99 PROPERTIES SUFFIX ".dylib")
endif()
target_include_directories(meshioplusplus_plugin_c99 PRIVATE ../../../src/cpp/include)
