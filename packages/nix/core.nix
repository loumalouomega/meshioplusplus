# The native CLI, libmeshioplusplus (C API) and the C++ API of meshio++.
{
  lib,
  stdenv,
  cmake,
  ninja,
  pkg-config,
  bzip2,
  hdf5,
  lz4,
  netcdf,
  opencascade-occt,
  xz,
  zlib,
  zstd,
  version,
  src,
  # OpenCASCADE's fit_cad backend and STEP/IGES reading (LGPL-2.1).
  withOcct ? false,
}:

stdenv.mkDerivation {
  pname = "meshioplusplus";
  inherit version src;

  outputs = [
    "out"
    "dev"
  ];

  nativeBuildInputs = [
    cmake
    ninja
    pkg-config
  ];

  buildInputs = [
    bzip2
    hdf5
    lz4
    netcdf
    xz
    zlib
    zstd
  ]
  ++ lib.optional withOcct opencascade-occt;

  cmakeFlags = [
    (lib.cmakeBool "MESHIOPLUSPLUS_BUILD_PYTHON" false)
    (lib.cmakeBool "MESHIOPLUSPLUS_BUILD_CLI" true)
    (lib.cmakeBool "MESHIOPLUSPLUS_BUILD_C_API" true)
    (lib.cmakeBool "MESHIOPLUSPLUS_INSTALL_CPP" true)
    (lib.cmakeFeature "MESHIOPLUSPLUS_INSTALL_CPP_BACKENDS" "MESHIO")
    (lib.cmakeBool "MESHIOPLUSPLUS_WITH_ZSTD" true)
    (lib.cmakeBool "MESHIOPLUSPLUS_WITH_LZ4" true)
    (lib.cmakeBool "MESHIOPLUSPLUS_WITH_LZMA" true)
    (lib.cmakeBool "MESHIOPLUSPLUS_WITH_BZIP2" true)
    # A flake's source has no submodules, and the library has its own transpose.
    (lib.cmakeBool "MESHIOPLUSPLUS_WITH_EIGEN" false)
    (lib.cmakeBool "MESHIOPLUSPLUS_WITH_OCCT" withOcct)
    (lib.cmakeBool "MESHIOPLUSPLUS_REQUIRE_OCCT" withOcct)
  ];

  doInstallCheck = true;
  installCheckPhase = ''
    runHook preInstallCheck
    printf 'solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid t\n' > t.stl
    $out/bin/meshioplusplus convert t.stl t.xdmf
    $out/bin/meshioplusplus info t.xdmf
    # The headers and the library are in different prefixes.
    pc=$dev/lib/pkgconfig/meshioplusplus.pc
    test -f "$(sed -n 's/^includedir=//p' $pc)/meshioplusplus/meshioplusplus.h"
    test -e "$(sed -n 's/^libdir=//p' $pc)/libmeshioplusplus${stdenv.hostPlatform.extensions.sharedLibrary}"
    runHook postInstallCheck
  '';

  meta = {
    description = "Read, write and operate on scientific meshes: the native command line and C/C++ libraries";
    homepage = "https://loumalouomega.github.io/meshioplusplus/";
    license = [ lib.licenses.mit ] ++ lib.optional withOcct lib.licenses.lgpl21Only;
    mainProgram = "meshioplusplus";
    platforms = lib.platforms.unix;
  };
}
