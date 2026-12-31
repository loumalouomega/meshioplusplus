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
//
// Eclipse corner-point grids (roadmap 2.4.11): a faulted grid through both files.

#include <cstdio>
#include <fstream>
#include <string>

#include <gtest/gtest.h>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/eclipse.hpp"

namespace {

/// Two cells side by side, the second 1 deeper; vertical pillars, a unit apart.
std::string ecl_deck(const std::string& rMore = "") {
    std::string out = "SPECGRID\n2 1 1 1 F /\nCOORD\n";
    for (int j = 0; j < 2; ++j)
        for (int i = 0; i < 3; ++i) {
            const std::string xy = std::to_string(i) + " " + std::to_string(j) + " ";
            out += xy + "0 " + xy + "10\n";
        }
    return out + "/\nZCORN\n1 1 2 2 1 1 2 2 -- the tops\n2 2 3 3 2 2 3 3 /\n" + rMore;
}

std::string ecl_file(const char* pName, const std::string& rText) {
    const std::string path = mt::temp_path(pName);
    std::ofstream(path, std::ios::binary) << rText;
    return path;
}

}  // namespace

TEST(Eclipse, AFaultSplitsItsPillars) {
    const std::string p =
        ecl_file("_a.grdecl", ecl_deck("PORO\n2*0.25 /\nSATNUM\n3 4 /\nACTNUM\n1 0 /\n"
                                       "NNC\n1 1 1 2 1 1 5.5 /\n/\n"));
    const auto mesh = meshioplusplus::read_grdecl(p);
    ASSERT_EQ(mesh.NumCellBlocks(), 1u);
    EXPECT_EQ(mesh.Cells(0).NumCells(), 2u);
    // Pillars 0 and 2 have two depths, pillar 1 has 1, 2 and 3.
    EXPECT_EQ(mesh.NumPoints(), 14u);
    EXPECT_EQ(meshioplusplus::detail::read_int(mesh.CellData("SATNUM", 0), 1), 4);
    EXPECT_EQ(meshioplusplus::detail::read_int(mesh.CellData("eclipse:actnum", 0), 1), 0);

    const std::string q = mt::temp_path("_b.egrid");
    const std::string init = q.substr(0, q.size() - 6) + ".init";
    meshioplusplus::write_egrid(q, mesh);
    const auto back = meshioplusplus::read_egrid(q);
    EXPECT_EQ(back.NumPoints(), 14u);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(back.CellData("PORO", 0), 0), 0.25);
    EXPECT_DOUBLE_EQ(meshioplusplus::detail::read_double(back.FieldData("eclipse:nnc_trans"), 0),
                     5.5);
    EXPECT_TRUE(meshioplusplus::read_egrid_metadata(q, {}).mTimeValues.empty());

    meshioplusplus::EclipseReadOptions options;
    options.mDropInactive = true;
    const auto active = meshioplusplus::read_egrid(q, options);
    EXPECT_EQ(active.Cells(0).NumCells(), 1u);
    EXPECT_EQ(active.NumPoints(), 8u);
    EXPECT_THROW(meshioplusplus::write_grdecl(p, active), meshioplusplus::WriteError);
    options.mDropInactive = false;
    options.mPinchTolerance = 1.0;
    EXPECT_EQ(meshioplusplus::read_grdecl(p, options).NumPoints(), 8u);
    std::remove(p.c_str());
    std::remove(q.c_str());
    std::remove(init.c_str());
}

TEST(Eclipse, OnlyALatticeOnStraightPillarsIsWritten) {
    const std::string p = mt::temp_path("_c.grdecl");
    EXPECT_THROW(meshioplusplus::write_grdecl(p, mt::tet_mesh()), meshioplusplus::WriteError);
    const auto hex = mt::hex_mesh();
    EXPECT_THROW(meshioplusplus::write_grdecl(p, hex), meshioplusplus::WriteError);
    meshioplusplus::write_grdecl(p, hex, {{1, 1, 1}});
    EXPECT_EQ(meshioplusplus::read_grdecl(p).NumPoints(), 8u);
    EXPECT_THROW(meshioplusplus::write_grdecl(p, hex, {{2, 1, 1}}), meshioplusplus::WriteError);
    std::remove(p.c_str());
}

TEST(Eclipse, DamagedFilesAreReadErrors) {
    for (const std::string& more :
         {std::string("PORO\n9999999999999*1 /\n"), std::string("BOX\n1 9 1 1 1 1 /\n"),
          std::string("INCLUDE\n'none.inc' /\n"), std::string("PORO\n'open\n")}) {
        const std::string p = ecl_file("_bad.grdecl", ecl_deck(more));
        EXPECT_THROW(meshioplusplus::read_grdecl(p), meshioplusplus::ReadError) << more;
        std::remove(p.c_str());
    }
    const std::string p = ecl_file("_bad.egrid", std::string(64, '\0'));
    EXPECT_THROW(meshioplusplus::read_egrid(p), meshioplusplus::ReadError);
    std::remove(p.c_str());
}
