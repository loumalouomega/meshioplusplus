# Standalone consumer of the C++20 module of an INSTALLED meshio++, configured with
# MESHIOPLUSPLUS_BUILD_MODULE=ON. As tests/consumer/, it is a project of its own, built
# with the source tree out of reach.
#
#   cmake -G Ninja -S tests/consumer_module -B build-consumer-module \
#         -Dmeshioplusplus_DIR=<prefix>/lib/cmake/meshioplusplus
#   cmake --build build-consumer-module && ./build-consumer-module/consumer_module
#
# MESHIOPLUSPLUS_CONSUMER_BACKEND picks the backend variant, as in tests/consumer/.
cmake_minimum_required(VERSION 3.28)
project(meshioplusplus_consumer_module LANGUAGES CXX C)

# The module is compiled as the library is, in standard C++; a file in another dialect
# (`gnu++20`, CMake's own default) cannot import it.
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(meshioplusplus CONFIG REQUIRED COMPONENTS CXX)
if(NOT MESHIOPLUSPLUS_WITH_MODULE)
  message(FATAL_ERROR "this meshio++ was installed without MESHIOPLUSPLUS_BUILD_MODULE")
endif()

set(MESHIOPLUSPLUS_CONSUMER_BACKEND "" CACHE STRING
    "Backend variant to link: meshio, native, kratos, or empty for meshioplusplus::core")
set(_core_target meshioplusplus::core)
if(MESHIOPLUSPLUS_CONSUMER_BACKEND)
  set(_core_target meshioplusplus::core_${MESHIOPLUSPLUS_CONSUMER_BACKEND})
endif()

# A second translation unit includes the headers: both ways in one program name the same
# types and the same library.
add_executable(consumer_module main.cpp with_headers.cpp)
target_link_libraries(consumer_module PRIVATE ${_core_target})

enable_testing()
add_test(NAME consumer_module COMMAND consumer_module)
