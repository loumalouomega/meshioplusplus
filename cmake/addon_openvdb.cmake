# The meshioplusplus-openvdb add-on's extension (MESHIOPLUSPLUS_ADDON=openvdb).
#
# Built by packages/python/meshioplusplus-openvdb against the installed base
# wheel, like cmake/addon_manifold.cmake. OpenVDB (>= 12.0.0, Apache-2.0) is
# found via OPENVDB_ROOT / CMAKE_PREFIX_PATH / FindOpenVDB.cmake.
include(${CMAKE_CURRENT_LIST_DIR}/addon_common.cmake)

if(DEFINED OPENVDB_ROOT)
  list(APPEND CMAKE_MODULE_PATH "${OPENVDB_ROOT}/lib/cmake/OpenVDB"
                                "${OPENVDB_ROOT}/lib64/cmake/OpenVDB")
elseif(DEFINED ENV{OPENVDB_ROOT})
  list(APPEND CMAKE_MODULE_PATH "$ENV{OPENVDB_ROOT}/lib/cmake/OpenVDB"
                                "$ENV{OPENVDB_ROOT}/lib64/cmake/OpenVDB")
endif()
list(APPEND CMAKE_MODULE_PATH "/usr/lib/x86_64-linux-gnu/cmake/OpenVDB"
                              "/usr/local/lib/cmake/OpenVDB")

find_package(OpenVDB REQUIRED)

pybind11_add_module(_openvdb src/cpp/providers/openvdb/openvdb_provider.cpp
                    src/cpp/providers/openvdb/addon/module_openvdb.cpp)
target_compile_definitions(_openvdb PRIVATE MESHIOPLUSPLUS_HAS_OPENVDB
  MESHIOPLUSPLUS_OPENVDB_VERSION="${OpenVDB_VERSION}")
target_link_libraries(_openvdb PRIVATE meshioplusplus::core_meshio OpenVDB::openvdb)
meshioplusplus_finish_addon(_openvdb meshioplusplus_openvdb)
