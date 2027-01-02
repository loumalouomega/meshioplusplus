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
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <string>
#include <vector>

#include "mesh_fixtures.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/abaqus.hpp"
#include "meshioplusplus/mesh.hpp"

using namespace meshioplusplus;

namespace {

// Roadmap 8.5: a part placed twice, the second instance translated and turned 90 degrees
// about the z axis through (2, 0, 0); an assembly set reaching both instances.
const char* const kAbqAssemblyDeck = R"(*Heading
*Part, name=Plate
*Node
1, 0., 0., 0.
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
*Element, type=CPS4, elset=Body
1, 1, 2, 3, 4
*Nset, nset=Corner
1,
*Elset, elset=_Edge_S1, internal
1,
*Surface, type=ELEMENT, name=Edge
_Edge_S1, S1
*End Part
*Assembly, name=Model
*Instance, name=Plate-A, part=Plate
*End Instance
*Instance, name=Plate-B, part=PLATE
2., 0., 0.
2., 0., 0., 2., 0., 1., 90.
*End Instance
*Nset, nset=Corners
Plate-A.Corner, Plate-B.2
*Nset, nset=Fixed, instance=Plate-B
3, 4
*End Assembly
)";

std::filesystem::path abq_assembly_write(const std::string& rName, const std::string& rText) {
    // Unique, since ctest runs the tests side by side.
    const std::filesystem::path path = mt::temp_path("_" + rName);
    std::ofstream(path) << rText;
    return path;
}

const Region* abq_assembly_region(const Mesh& rMesh, const std::string& rName) {
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r)
        if (rMesh.Region(r).mName == rName)
            return &rMesh.Region(r);
    return nullptr;
}

}  // namespace

TEST(Abaqus, SparseDuplicateNodeIdsUseTheLastDefinition) {
    const auto path = abq_assembly_write("mio_abq_duplicate_node.inp", R"(*Node
90, 8., 8.
10, 0., 0.
90, 1., 0.
40, 1., 1.
20, 0., 1.
*Element, type=CPS4
1, 10, 90, 40, 20
)");
    const Mesh mesh = read_abaqus(path.string());
    std::filesystem::remove(path);
    ASSERT_EQ(mesh.NumCellBlocks(), 1u);
    EXPECT_EQ(meshioplusplus::detail::read_int(mesh.Cells(0).Conn(), 1), 2);
}

namespace {

Mesh abq_deck(const std::string& rText) {
    const auto path = abq_assembly_write("mio_abq_flat_deck.inp", rText);
    try {
        Mesh mesh = read_abaqus(path.string());
        std::filesystem::remove(path);
        return mesh;
    } catch (...) {
        std::filesystem::remove(path);
        throw;
    }
}

const char* const kAbqFlat = R"(*Node, nset=All
1, 0., 0., 0.
** a comment between the rows
2, 1., 0., 0.
3, 1., 1., 0.
4, 0., 1., 0.
5, 2., 0., 0.
*Element, type=S3
1, 1, 2, 3
2, 1, 3, 4
*Element, type=S3, elset=Right
10, 2, 5, 3
)";

std::vector<std::int64_t> abq_region(const Mesh& rMesh, const std::string& rName) {
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i)
        if (rMesh.Region(i).mName == rName)
            return {rMesh.Region(i).Entries(),
                    rMesh.Region(i).Entries() + rMesh.Region(i).NumEntries()};
    ADD_FAILURE() << "no region " << rName;
    return {};
}

}  // namespace

TEST(AbaqusDeck, RepeatedSetsAddUpAndReferencesResolveInAnyOrder) {
    using V = std::vector<std::int64_t>;
    const Mesh mesh = abq_deck(std::string(kAbqFlat) + R"(*Elset, elset=Mixed
Later, 1
*Elset, elset=Later
2
*Elset, elset=RIGHT
1
*Nset, nset=OfRight, elset=right
*Surface, name=Skin
Later, S1
10, S2
)");
    EXPECT_EQ(mesh.NumPoints(), 5u);
    EXPECT_EQ(abq_region(mesh, "All"), (V{0, 1, 2, 3, 4}));
    V right = abq_region(mesh, "Right");
    std::sort(right.begin(), right.end());
    EXPECT_EQ(right, (V{0, 2}));
    V mixed = abq_region(mesh, "Mixed");
    std::sort(mixed.begin(), mixed.end());
    EXPECT_EQ(mixed, (V{0, 1}));
    V nodes = abq_region(mesh, "OfRight");
    std::sort(nodes.begin(), nodes.end());
    EXPECT_EQ(nodes, (V{0, 1, 2, 4}));
    EXPECT_EQ(abq_region(mesh, "Skin").size(), 2u);
}

TEST(AbaqusDeck, CylindricalNodesAndRefusals) {
    const Mesh mesh = abq_deck("*Node, system=C\n1, 10., 20., 5\n2, 1., 90., 0.\n");
    EXPECT_NEAR(meshioplusplus::detail::read_double(mesh.Points(), 0),
                10.0 * std::cos(20.0 * std::numbers::pi / 180.0), 1e-14);
    EXPECT_NEAR(meshioplusplus::detail::read_double(mesh.Points(), 4), 1.0, 1e-15);
    EXPECT_THROW(abq_deck("*Node, system=S\n1, 10., 20., 5\n"), ReadError);
    EXPECT_THROW(abq_deck("*System\n1., 0., 0.\n" + std::string(kAbqFlat)), ReadError);
    EXPECT_THROW(abq_deck(std::string(kAbqFlat) + "*Nset, nset=a\nb\n*Nset, nset=b\na\n"),
                 ReadError);
}

TEST(AbaqusAssembly, InstancesPlaceTheirPartsUnderAssemblyPaths) {
    const auto path = abq_assembly_write("mio_abq_assembly.inp", kAbqAssemblyDeck);
    const Mesh mesh = read_abaqus(path.string());
    std::filesystem::remove(path);
    ASSERT_EQ(mesh.NumPoints(), 8u);
    ASSERT_EQ(mesh.NumCellBlocks(), 2u);
    const double* p = mesh.Points().As<double>();
    // Plate-B's node 2, (1, 0, 0): (x, y, z) -> (2 - y, x, z) = (2, 1, 0).
    EXPECT_NEAR(p[5 * 3 + 0], 2.0, 1e-15);
    EXPECT_NEAR(p[5 * 3 + 1], 1.0, 1e-15);
    EXPECT_EQ(p[5 * 3 + 2], 0.0);

    const Region* inst = abq_assembly_region(mesh, "Model/Plate-B");
    ASSERT_NE(inst, nullptr);
    EXPECT_EQ(inst->mKind, RegionKind::Cell);
    ASSERT_EQ(inst->NumEntries(), 1u);
    EXPECT_EQ(inst->Entries()[0], 1);
    const Region* corners = abq_assembly_region(mesh, "Model/Corners");
    ASSERT_NE(corners, nullptr);
    ASSERT_EQ(corners->NumEntries(), 2u);
    EXPECT_EQ(corners->Entries()[0], 0);
    EXPECT_EQ(corners->Entries()[1], 5);
    const Region* fixed = abq_assembly_region(mesh, "Model/Fixed");
    ASSERT_NE(fixed, nullptr);
    EXPECT_EQ(fixed->Entries()[0], 6);
    const Region* edge = abq_assembly_region(mesh, "Model/Plate-A/Edge");
    ASSERT_NE(edge, nullptr);
    EXPECT_EQ(edge->mKind, RegionKind::Side);
    ASSERT_NE(abq_assembly_region(mesh, "Model/Plate-B/Body"), nullptr);

    const NDArray& t = mesh.FieldData("abaqus:transform:Model/Plate-B");
    ASSERT_EQ(t.Size(), 16u);
    EXPECT_NEAR(t.As<double>()[1], -1.0, 1e-15);
    EXPECT_NEAR(t.As<double>()[3], 2.0, 1e-15);
    EXPECT_EQ(t.As<double>()[15], 1.0);
    const NDArray& part = mesh.FieldData("abaqus:part:Model/Plate-B");
    // Read element by element: the NATIVE backend canonicalizes the uint8 to a wider type.
    std::string part_name;
    for (std::size_t i = 0; i < part.Size(); ++i)
        part_name.push_back(static_cast<char>(meshioplusplus::detail::read_int(part, i)));
    EXPECT_EQ(part_name, "PLATE");
}

TEST(AbaqusAssembly, MalformedDecksAreRefusedByName) {
    std::string deck = kAbqAssemblyDeck;
    deck.replace(deck.find("part=PLATE"), 10, "part=Beam");
    const auto path = abq_assembly_write("mio_abq_assembly_bad.inp", deck);
    try {
        (void)read_abaqus(path.string());
        ADD_FAILURE() << "an unknown part was accepted";
    } catch (const ReadError& e) {
        EXPECT_NE(std::string(e.what()).find("unknown part 'Beam'"), std::string::npos);
    }
    std::filesystem::remove(path);
}
