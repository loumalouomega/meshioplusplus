# Finds OpenVDB for the .vdb provider, in a monolithic build and in the add-on
# (cmake/addon_openvdb.cmake): the target OpenVDB::openvdb, or nothing, and
# OpenVDB_VERSION.
#
# OPENVDB_ROOT (a variable or the environment) is an install of OpenVDB, whose
# package is a find module, not a config. The one build/build-openvdb.sh makes
# holds only static libraries, its dependencies' too, and the module looks for
# shared ones unless told. A function, so that the search paths and the static
# switches stay out of the project's other searches.
function(_mio_find_openvdb)
  if(NOT DEFINED OPENVDB_ROOT AND DEFINED ENV{OPENVDB_ROOT})
    file(TO_CMAKE_PATH "$ENV{OPENVDB_ROOT}" OPENVDB_ROOT)
  endif()
  if(DEFINED OPENVDB_ROOT)
    list(APPEND CMAKE_MODULE_PATH "${OPENVDB_ROOT}/lib/cmake/OpenVDB"
                                  "${OPENVDB_ROOT}/lib64/cmake/OpenVDB")
    list(PREPEND CMAKE_PREFIX_PATH "${OPENVDB_ROOT}")
    if(EXISTS "${OPENVDB_ROOT}/lib/libopenvdb.a" OR EXISTS "${OPENVDB_ROOT}/lib/libopenvdb.lib")
      set(OPENVDB_USE_STATIC_LIBS ON)
      set(TBB_USE_STATIC_LIBS ON)
      set(BLOSC_USE_STATIC_LIBS ON)
      set(ZLIB_USE_STATIC_LIBS ON)
    endif()
  endif()
  list(APPEND CMAKE_MODULE_PATH "/usr/lib/x86_64-linux-gnu/cmake/OpenVDB"
                                "/usr/local/lib/cmake/OpenVDB")
  find_package(OpenVDB QUIET)
  # The module finds a static OpenVDB's Blosc and zlib but leaves linking them to
  # whoever links it. On Windows oneTBB's headers would name an import library.
  if(OPENVDB_USE_STATIC_LIBS AND TARGET OpenVDB::openvdb)
    set_property(TARGET OpenVDB::openvdb APPEND PROPERTY
                 INTERFACE_COMPILE_DEFINITIONS __TBB_NO_IMPLICIT_LINKAGE=1)
    foreach(_dep Blosc::blosc ZLIB::ZLIB)
      if(TARGET ${_dep})
        set_property(TARGET OpenVDB::openvdb APPEND PROPERTY INTERFACE_LINK_LIBRARIES ${_dep})
      endif()
    endforeach()
  endif()
  set(OpenVDB_VERSION "${OpenVDB_VERSION}" PARENT_SCOPE)
endfunction()
_mio_find_openvdb()
