#!/usr/bin/env bash
# Build pinned OpenVDB (v12.0.1, Apache-2.0) into <prefix> for meshioplusplus-openvdb.
# Usage: build/build-openvdb.sh <prefix>
set -euo pipefail

PREFIX="${1:?usage: build/build-openvdb.sh <prefix>}"
OPENVDB_VERSION="${OPENVDB_VERSION:-12.0.1}"
WORK="${TMPDIR:-/tmp}/mio-openvdb-${OPENVDB_VERSION}"
mkdir -p "${WORK}"

if [ ! -d "${WORK}/openvdb-${OPENVDB_VERSION}" ]; then
    curl -fsSL "https://github.com/AcademySoftwareFoundation/openvdb/archive/refs/tags/v${OPENVDB_VERSION}.tar.gz" \
        -o "${WORK}/openvdb.tar.gz"
    tar -xzf "${WORK}/openvdb.tar.gz" -C "${WORK}"
fi

cmake -S "${WORK}/openvdb-${OPENVDB_VERSION}" -B "${WORK}/build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DOPENVDB_BUILD_CORE=ON \
    -DOPENVDB_CORE_SHARED=OFF \
    -DOPENVDB_CORE_STATIC=ON \
    -DOPENVDB_BUILD_BINARIES=OFF \
    -DOPENVDB_BUILD_PYTHON_MODULE=OFF \
    -DOPENVDB_BUILD_UNITTESTS=OFF \
    -DOPENVDB_BUILD_DOCS=OFF \
    -DUSE_BLOSC=ON \
    -DUSE_ZLIB=ON

cmake --build "${WORK}/build" --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-4}"
cmake --install "${WORK}/build"
