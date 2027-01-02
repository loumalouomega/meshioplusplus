# Kept in meshio++'s repository and written out for a tap by
# tools/gen_registry_manifests.py, which fills the version and the checksum in.

class Meshioplusplus < Formula
  desc "Read, write and operate on scientific meshes"
  homepage "https://loumalouomega.github.io/meshioplusplus/"
  url "https://files.pythonhosted.org/packages/source/m/meshioplusplus/meshioplusplus-@VERSION@.tar.gz"
  sha256 "@SHA256@"
  license "MIT"
  head "https://github.com/loumalouomega/meshioplusplus.git", branch: "master"

  depends_on "cmake" => :build
  depends_on "ninja" => :build
  depends_on "hdf5"
  depends_on "lz4"
  depends_on macos: :ventura
  depends_on "netcdf"
  depends_on "xz"
  depends_on "zstd"

  uses_from_macos "bzip2"
  uses_from_macos "zlib"

  def install
    args = %w[
      -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF
      -DMESHIOPLUSPLUS_BUILD_CLI=ON
      -DMESHIOPLUSPLUS_BUILD_C_API=ON
      -DMESHIOPLUSPLUS_INSTALL_CPP=ON
      -DMESHIOPLUSPLUS_INSTALL_CPP_BACKENDS=MESHIO
      -DMESHIOPLUSPLUS_PREFER_STATIC_DEPS=OFF
      -DMESHIOPLUSPLUS_WITH_EIGEN=OFF
      -DMESHIOPLUSPLUS_WITH_OCCT=OFF
      -DMESHIOPLUSPLUS_WITH_ZSTD=ON
      -DMESHIOPLUSPLUS_WITH_LZ4=ON
      -DMESHIOPLUSPLUS_WITH_LZMA=ON
      -DMESHIOPLUSPLUS_WITH_BZIP2=ON
    ]
    system "cmake", "-S", ".", "-B", "build", "-G", "Ninja", *args, *std_cmake_args
    system "cmake", "--build", "build"
    system "cmake", "--install", "build"
  end

  test do
    (testpath/"cube.obj").write <<~OBJ
      v 0 0 0
      v 1 0 0
      v 0 1 0
      f 1 2 3
    OBJ
    system bin/"meshioplusplus", "convert", "cube.obj", "cube.xdmf"
    assert_match "triangle", shell_output("#{bin}/meshioplusplus info cube.xdmf")
    (testpath/"test.c").write <<~C
      #include <meshioplusplus/meshioplusplus.h>
      #include <stdio.h>
      int main(void) { return puts(mio_version()) < 0; }
    C
    system ENV.cc, "test.c", "-I#{include}", "-L#{lib}", "-lmeshioplusplus", "-o", "test"
    assert_match version.to_s, shell_output("./test")
  end
end
