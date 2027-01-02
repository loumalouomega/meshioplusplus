# Packaging

What this repository provides for the package managers, and how a release reaches their registries. Installing is described in [Installation](./installation.md), [C API](./c_api.md#package-managers-conan-vcpkg-spack) and [C++ API](./cpp_api.md).

| Package manager | In the repository | Registry |
| --- | --- | --- |
| pip | `pyproject.toml`, `packages/python/` | PyPI, published by `wheels.yml` on a tag |
| npm | `src/wasm/` | npm, published on a tag |
| Spack | none: the recipes are upstream | `spack/spack-packages` |
| Nix | [`flake.nix`](https://github.com/loumalouomega/meshioplusplus/blob/master/flake.nix), `packages/nix/` | not in nixpkgs |
| Conan | `conanfile.py`, `packages/conan/` | not on ConanCenter |
| vcpkg | `packages/vcpkg/` (an overlay port) | not in the registry |
| conda | `packages/conda/` | not on conda-forge |
| Homebrew | `packages/homebrew/` | no tap yet |
| Yggdrasil (Julia's binary packages) | `packages/julia/` | not submitted yet |
| Scoop, winget | written for a release | not submitted |
| Octave packages | `bindings/octave/` | not listed |

## Nix {#nix}

The flake at the repository root builds two packages for Linux and macOS on x86-64 and aarch64: `meshioplusplus` (the native command line and the C and C++ libraries, the default) and `python3-meshioplusplus`. Both link HDF5, netCDF, zlib, Zstandard, LZ4, LZMA and bzip2 from nixpkgs; neither has OpenCASCADE.

```
nix run github:loumalouomega/meshioplusplus -- info mesh.vtu
nix build github:loumalouomega/meshioplusplus#python3-meshioplusplus
nix develop          # in a checkout: a shell with the compiler, CMake and the libraries
nix flake check      # builds both packages with their checks
```

The version comes from `pyproject.toml`, so a release does not touch these files. `flake.lock` pins nixpkgs; `nix flake update` moves it.

## The registries' files {#registry-manifests}

Each registry wants a file with the release's version and the checksum of what it downloads, which exist only once the release does. [`tools/gen_registry_manifests.py`](https://github.com/loumalouomega/meshioplusplus/blob/master/tools/gen_registry_manifests.py) writes them all from the files of the repository:

```
python tools/gen_registry_manifests.py --out registry --assets release-files
```

`--assets` is a directory with the release's files under the names they are published by. A manifest whose file is missing is left out, and the tool says which.

| Written to | For | Downloads |
| --- | --- | --- |
| `conan-center-index/recipes/meshioplusplus/` | ConanCenter | the source distribution on PyPI |
| `vcpkg/ports/meshioplusplus/` | the vcpkg registry | GitHub's archive of the tag |
| `conda-forge/recipes/meshioplusplus/` | conda-forge | the source distribution on PyPI |
| `homebrew/Formula/meshioplusplus.rb` | a Homebrew tap | the source distribution on PyPI |
| `yggdrasil/M/meshioplusplus/build_tarballs.jl` | Yggdrasil, whose `meshioplusplus_jll` the Julia package needs | the source distribution on PyPI |
| `scoop/bucket/meshioplusplus.json` | a Scoop bucket | the release's Windows command line |
| `winget/manifests/…/<version>/` | winget | the release's Windows command line |
| `octave/packages/meshioplusplus.yaml` | the Octave Packages index | the release's Octave package |

The ConanCenter recipe and the vcpkg port are derived from the ones in the repository, without the options whose library the registry does not have (a Conan option needs a recipe to require, a vcpkg feature a port to depend on). The conda recipe the Homebrew formula and the BinaryBuilder recipe are the files of `packages/conda/`, `packages/homebrew/` and `packages/julia/` with the version and the checksum filled in. The conda recipe has two outputs, `libmeshioplusplus` (the C and C++ libraries) and `meshioplusplus` (the Python package, whose `meshioplusplus` command is the Python one).

The `cli` and `wheels` workflows call the `registry-manifests` workflow, which runs the tool, when each has published a tag, and attaches `meshioplusplus-registry-manifests-<version>.zip` to the release; it can be started by hand with a tag. The `packages` workflow builds the ConanCenter and conda recipes from the commit's own source distribution, and the flake.

## Submitting a release {#submitting}

Nothing is sent to a registry automatically. Each takes a pull request from a person, whose review takes days to weeks the first time and is mostly automatic for later versions.

1. Download the zip from the release and unpack it.
2. Copy the registry's directory into a fork of its repository: `conan-io/conan-center-index`, `microsoft/vcpkg`, `conda-forge/staged-recipes` (the first time; then the feedstock's bot follows PyPI), `microsoft/winget-pkgs`, `gnu-octave/packages`, `JuliaPackaging/Yggdrasil`. A Homebrew tap and a Scoop bucket are repositories of one's own, which need no review.
3. Run the registry's own check where it has one: `conan create` with the recipe, `vcpkg install meshioplusplus --overlay-ports=…` and then `vcpkg x-add-version meshioplusplus` (which writes the `versions/` files the port needs), `brew audit --new --formula meshioplusplus`, `winget validate <directory>`, `julia --project=.ci M/meshioplusplus/build_tarballs.jl --verbose` in the Yggdrasil checkout.
4. Open the pull request.

conda-forge asks for the maintainers' GitHub names under `extra.recipe-maintainers`, and every person named there has to agree in the pull request.
