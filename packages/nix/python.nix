# The Python package of meshio++, with its compiled core.
{
  lib,
  buildPythonPackage,
  cmake,
  ninja,
  pkg-config,
  pybind11,
  scikit-build-core,
  numpy,
  rich,
  h5py,
  netcdf4,
  bzip2,
  hdf5,
  lz4,
  netcdf,
  xz,
  zlib,
  zstd,
  version,
  src,
}:

buildPythonPackage {
  pname = "meshioplusplus";
  inherit version src;
  pyproject = true;

  build-system = [
    pybind11
    scikit-build-core
  ];
  nativeBuildInputs = [
    cmake
    ninja
    pkg-config
  ];
  dontUseCmakeConfigure = true;

  buildInputs = [
    bzip2
    hdf5
    lz4
    netcdf
    xz
    zlib
    zstd
  ];
  dependencies = [
    numpy
    rich
  ];
  optional-dependencies.all = [
    h5py
    netcdf4
  ];

  env.CMAKE_ARGS = lib.concatStringsSep " " [
    "-DMESHIOPLUSPLUS_WITH_HDF5=ON"
    "-DMESHIOPLUSPLUS_WITH_NETCDF=ON"
    "-DMESHIOPLUSPLUS_WITH_ZSTD=ON"
    "-DMESHIOPLUSPLUS_WITH_LZ4=ON"
    "-DMESHIOPLUSPLUS_WITH_LZMA=ON"
    "-DMESHIOPLUSPLUS_WITH_BZIP2=ON"
    "-DMESHIOPLUSPLUS_WITH_EIGEN=OFF"
    "-DMESHIOPLUSPLUS_WITH_OCCT=OFF"
  ];

  pythonImportsCheck = [
    "meshioplusplus"
    "meshioplusplus._core"
  ];

  meta = {
    description = "Read, write and operate on scientific meshes";
    homepage = "https://loumalouomega.github.io/meshioplusplus/";
    license = lib.licenses.mit;
    mainProgram = "meshioplusplus";
  };
}
