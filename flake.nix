{
  description = "meshio++: read, write and operate on scientific meshes";

  inputs.nixpkgs.url = "https://channels.nixos.org/nixos-26.11/nixexprs.tar.xz";

  outputs =
    { self, nixpkgs }:
    let
      inherit (nixpkgs) lib;
      systems = [
        "x86_64-linux"
        "aarch64-linux"
        "x86_64-darwin"
        "aarch64-darwin"
      ];
      eachSystem = f: lib.genAttrs systems (system: f nixpkgs.legacyPackages.${system});
      inherit ((lib.importTOML ./pyproject.toml).project) version;
      # What the builds read, so that a change to the docs rebuilds nothing.
      src = lib.fileset.toSource {
        root = ./.;
        fileset = lib.fileset.unions [
          ./CMakeLists.txt
          ./CMakePresets.json
          ./LICENSE
          ./LICENSE-BINARIES.md
          ./README.md
          ./THIRD_PARTY_NOTICES.md
          ./bindings
          ./cmake
          ./pyproject.toml
          ./src/cpp
          ./src/python
          ./tools
        ];
      };
    in
    {
      packages = eachSystem (pkgs: rec {
        default = meshioplusplus;
        meshioplusplus = pkgs.callPackage ./packages/nix/core.nix { inherit src version; };
        python3-meshioplusplus = pkgs.python3Packages.callPackage ./packages/nix/python.nix {
          inherit (pkgs)
            bzip2
            cmake
            hdf5
            lz4
            netcdf
            ninja
            pkg-config
            xz
            zlib
            zstd
            ;
          inherit src version;
        };
      });

      checks = self.packages;

      devShells = eachSystem (pkgs: {
        default = pkgs.mkShell {
          inputsFrom = [ self.packages.${pkgs.stdenv.hostPlatform.system}.meshioplusplus ];
          packages = [
            pkgs.gtest
            (pkgs.python3.withPackages (ps: [
              ps.numpy
              ps.pybind11
              ps.pytest
              ps.rich
              ps.scikit-build-core
            ]))
          ];
        };
      });
    };
}
