# The meshioplusplus-openvdb add-on's extension (MESHIOPLUSPLUS_ADDON=openvdb).
#
# Built by packages/python/meshioplusplus-openvdb against the installed base
# wheel, like cmake/addon_manifold.cmake. OpenVDB (>= 12.0.0, Apache-2.0) is
# found by cmake/MioFindOpenVDB.cmake and, from build/build-openvdb.sh, linked
# statically with what it needs.
include(${CMAKE_CURRENT_LIST_DIR}/addon_common.cmake)

include(${CMAKE_CURRENT_LIST_DIR}/MioFindOpenVDB.cmake)
if(NOT TARGET OpenVDB::openvdb)
  message(FATAL_ERROR "meshio++: OpenVDB not found (build/build-openvdb.sh, then OPENVDB_ROOT)")
endif()

pybind11_add_module(_openvdb src/cpp/providers/openvdb/openvdb_provider.cpp
                    src/cpp/providers/openvdb/addon/module_openvdb.cpp)
target_compile_definitions(_openvdb PRIVATE MESHIOPLUSPLUS_HAS_OPENVDB
  MESHIOPLUSPLUS_OPENVDB_VERSION="${OpenVDB_VERSION}")
target_link_libraries(_openvdb PRIVATE meshioplusplus::core_meshio OpenVDB::openvdb)
meshioplusplus_finish_addon(_openvdb meshioplusplus_openvdb)
