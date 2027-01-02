//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//
/**
 * @file tests/consumer_module/main.cpp
 * @brief Reads, cleans and writes a mesh of an installed meshio++ through its module.
 */
// Before the import: GCC and MSVC want the standard library's headers first.
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>

import meshioplusplus;

// Of with_headers.cpp, which includes the headers instead.
std::size_t count_cells(const meshioplusplus::Mesh& rMesh);

int main() {
    namespace mio = meshioplusplus;
    const std::filesystem::path dir =
        std::filesystem::temp_directory_path() / "meshioplusplus_consumer_module";
    std::filesystem::create_directories(dir);
    const std::string vtu = (dir / "ball.vtu").string();
    const std::string msh = (dir / "ball.msh").string();

    mio::registry_write_ex(vtu, mio::icosa_sphere(1.0, 2), "vtu", {});
    const mio::Mesh mesh = mio::registry_read(vtu, "vtu", {});
    const mio::CleanResult cleaned = mio::clean(mesh, mio::CleanOptions{});
    mio::registry_write_ex(msh, cleaned.mMesh, "gmsh", {});
    const mio::Mesh back = mio::registry_read(msh, "gmsh", {});

    std::size_t cells = 0;
    for (const auto block : back.CellRange())
        cells += block.NumCells();
    std::printf("import meshioplusplus: %zu points, %zu cells\n", back.NumPoints(), cells);
    const bool ok = back.NumPoints() == 162 && cells == 320 && count_cells(back) == cells;

    // An error of the library is caught as its own type.
    try {
        mio::registry_read((dir / "missing.vtu").string(), "vtu", {});
        return EXIT_FAILURE;
    } catch (const mio::ReadError& rError) {
        std::printf("caught: %s\n", rError.what());
    }
    std::filesystem::remove_all(dir);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
