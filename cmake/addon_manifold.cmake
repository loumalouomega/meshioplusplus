# The meshioplusplus-manifold add-on's extension (MESHIOPLUSPLUS_ADDON=manifold).
#
# Built by packages/python/meshioplusplus-manifold against the installed base
# wheel, like cmake/addon_mmg.cmake. Manifold (Apache-2.0) is linked statically
# from build/build-manifold.sh's install (MANIFOLD_ROOT or CMAKE_PREFIX_PATH).
# The provider source is the one a monolithic build compiles into the core.
include(${CMAKE_CURRENT_LIST_DIR}/addon_common.cmake)

find_package(manifold CONFIG REQUIRED HINTS ${MANIFOLD_ROOT} $ENV{MANIFOLD_ROOT})

pybind11_add_module(_manifold src/cpp/providers/manifold/manifold_provider.cpp
                    src/cpp/providers/manifold/addon/module_manifold.cpp)
target_compile_definitions(_manifold PRIVATE MESHIOPLUSPLUS_HAS_MANIFOLD
  MESHIOPLUSPLUS_MANIFOLD_VERSION="${manifold_VERSION}")
target_link_libraries(_manifold PRIVATE meshioplusplus::core_meshio manifold::manifold)
meshioplusplus_finish_addon(_manifold meshioplusplus_manifold)
