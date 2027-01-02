// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <cstdint>
#include <string>

namespace mt {

// The first `Width` bytes an integer of that size has (a double has 8), in this machine's
// order or, for a file written on a machine of the other one, reversed.
template <class T>
void gmsh_put(std::string& rBytes, T Value, std::size_t Width, bool Foreign) {
    std::string raw;
    if (sizeof(T) == 8 && Width == 4) {
        const auto narrow = static_cast<std::uint32_t>(Value);
        raw.assign(reinterpret_cast<const char*>(&narrow), 4);
    } else {
        raw.assign(reinterpret_cast<const char*>(&Value), sizeof(T));
    }
    if (Foreign)
        std::reverse(raw.begin(), raw.end());
    rBytes += raw;
}

/// A hand-written 4.2 file: embedded entities, polygons (two with a subdivision) and a
/// polyhedron, a data section covering part of the mesh per kind, sparse tags that are not in
/// the file's element order.
inline std::string gmsh42_fixture() {
    return R"($MeshFormat
4.2 0 8
$EndMeshFormat
$PhysicalNames
2
2 7 "left"
3 9 "solid"
$EndPhysicalNames
$Entities
1 1 3 1
5 0 0 0 0
4 0 0 0 1 0 0 0 1 5 1 0 5
1 0 0 0 2 1 0 1 7 1 4 2 0 5 1 4
2 0 0 0 2 1 0 0 0 0
3 0 0 0 2 1 0 0 0 0
1 0 0 0 1 1 1 1 9 2 1 -2 0
$EndEntities
$Nodes
2 9 1 30
2 1 0 6
1
2
3
4
5
6
0 0 0
1 0 0
2 0 0
0 1 0
1 1 0
2 1 0
3 1 0 3
10
20
30
0 0 1
1 0 1
0 1 1
$EndNodes
$Elements
2 3 4 12
2 3 2 2
12 1 2 5
4 1 5 4
1 4 1 1
7 1 2
$EndElements
$Edges
1
1 1 2
$EndEdges
$Polytopes
3 4 20 40
2 1 34 2
0 10 20
20 4 1 2 5 4 1 1 2 5
21 4 2 3 6 5 1 2 3 6
2 2 34 1
0 6
30 3 1 2 4 0
3 1 35 1
0 26
40 5 3 1 4 2 3 10 20 30 4 1 2 20 10 4 2 4 30 20 4 4 1 10 30 0
$EndPolytopes
$NodeData
1
"z"
1
0
3
0
1
2
2 2 1 30
1
1
0.5
1
30
7
$EndNodeData
$ElementData
1
"id"
1
0
3
0
1
5
1 5 4 40
5
4
12
20
21
40
4
12
20
21
40
$EndElementData
$ElementNodeData
1
"en"
1
0
3
0
1
2
2 2 4 20
2 3 1
4
4.1 4.2 4.3
34 4 1
20
20.1 20.2 20.3 20.4
$EndElementNodeData
)";
}

// Hand-built 4.0 records, independent of any writer. Sparse/out-of-order
// node tags, distinct same-type blocks, physical names and a point entity
// (4.0 stores six bounding-box doubles even for points).
inline std::string gmsh40_fixture(bool Binary, int CountBytes = 8, bool Foreign = false) {
    if (!Binary)
        return R"($MeshFormat
4.0 0 8
$EndMeshFormat
$PhysicalNames
2
1 8 "edge"
2 7 "plate"
$EndPhysicalNames
$Entities
1 2 1 0
5 0 0 0 0 0 0 0
11 0 0 0 1 0 0 1 8 2 5 -6
33 0 0 0 0 1 0 1 8 0
22 0 0 0 1 1 0 1 7 2 11 -33
$EndEntities
$Nodes
2 4
11 1 0 2
30 1 0 0
10 0 0 0
22 2 0 2
40 1 1 0
20 0 1 0
$EndNodes
$Elements
3 4
11 1 1 1
90 10 30
22 2 2 2
80 10 30 40
60 10 40 20
33 1 1 1
50 20 10
$EndElements
)";

    std::string bytes = "$MeshFormat\n4.0 1 8\n";
    auto put_i = [&](std::int32_t V) { gmsh_put(bytes, V, 4, Foreign); };
    auto put_count = [&](std::uint64_t V) { gmsh_put(bytes, V, CountBytes, Foreign); };
    auto put_d = [&](double V) { gmsh_put(bytes, V, 8, Foreign); };
    put_i(1);
    bytes +=
        "\n$EndMeshFormat\n$PhysicalNames\n2\n1 8 \"edge\"\n2 7 \"plate\"\n$EndPhysicalNames\n";
    bytes += "$Entities\n";
    for (int v : {1, 2, 1, 0})
        put_count(v);
    for (int tag : {5, 11, 33, 22}) {
        put_i(tag);
        for (int c = 0; c < 6; ++c)
            put_d(0.0);
        put_count(tag == 5 ? 0 : 1);
        if (tag != 5)
            put_i(tag == 22 ? 7 : 8);
        if (tag != 5) {
            put_count(tag == 33 ? 0 : 2);
            if (tag != 33) {
                put_i(tag == 11 ? 5 : 11);
                put_i(tag == 11 ? -6 : -33);
            }
        }
    }
    bytes += "\n$EndEntities\n$Nodes\n";
    put_count(2);
    put_count(4);
    const int tags[4] = {30, 10, 40, 20};
    const double points[4][3] = {{1, 0, 0}, {0, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    for (int block = 0; block < 2; ++block) {
        put_i(block == 0 ? 11 : 22);
        put_i(block + 1);
        put_i(0);
        put_count(2);
        for (int i = block * 2; i < block * 2 + 2; ++i) {
            put_i(tags[i]);
            for (double v : points[i])
                put_d(v);
        }
    }
    bytes += "\n$EndNodes\n$Elements\n";
    put_count(3);
    put_count(4);
    const int headers[3][4] = {{11, 1, 1, 1}, {22, 2, 2, 2}, {33, 1, 1, 1}};
    const int rows[4][4] = {{90, 10, 30, 0}, {80, 10, 30, 40}, {60, 10, 40, 20}, {50, 20, 10, 0}};
    int row = 0;
    for (const auto& header : headers) {
        for (int c = 0; c < 3; ++c)
            put_i(header[c]);
        put_count(header[3]);
        for (int e = 0; e < header[3]; ++e, ++row)
            for (int c = 0; c < (header[2] == 1 ? 3 : 4); ++c)
                put_i(rows[row][c]);
    }
    bytes += "\n$EndElements\n";
    return bytes;
}

// Two links: absent affine/empty pairs, then translation and ordered duplicate
// pairs. File node tags (30,10,40,20) map to rows (0,1,2,3).
inline std::string gmsh_periodic_section(int Version, bool Binary, int Width = 8,
                                         bool Foreign = false) {
    std::string bytes = "$Periodic\n";
    const bool text = !Binary || Version == 22;
    auto put_i = [&](std::int32_t v) {
        if (text)
            bytes += std::to_string(v) + " ";
        else
            gmsh_put(bytes, v, 4, Foreign);
    };
    auto put_size = [&](std::uint64_t v) {
        if (text)
            bytes += std::to_string(v) + "\n";
        else
            gmsh_put(bytes, v, Width, Foreign);
    };
    auto put_double = [&](double v) {
        if (text)
            bytes += std::to_string(v) + " ";
        else
            gmsh_put(bytes, v, 8, Foreign);
    };
    if (Version == 41)
        put_size(2);
    else {
        put_i(2);
        if (text)
            bytes += "\n";
    }
    for (int i = 0; i < 2; ++i) {
        for (int tag : {1, 11 + i, 33})
            put_i(tag);
        if (text)
            bytes += "\n";
        if (Version == 41)
            put_size(i ? 16 : 0);
        else if (i) {
            if (text)
                bytes += "Affine ";
            else
                put_size(UINT64_MAX);
        }
        if (i) {
            for (int c = 0; c < 16; ++c)
                put_double(c % 5 == 0 || c == 3 ? 1.0 : 0.0);
            if (text)
                bytes += "\n";
        }
        put_size(i ? 3 : 0);
        if (i)
            for (int tag : {30, 10, 40, 20, 30, 10}) {
                if (Version == 41)
                    put_size(tag);
                else
                    put_i(tag);
            }
        if (text)
            bytes += "\n";
    }
    bytes += "\n$EndPeriodic\n";
    return bytes;
}

inline std::string gmsh_periodic_fixture(int Version, bool Binary, int Width = 8,
                                         bool Foreign = false) {
    if (Version == 40) {
        auto base = gmsh40_fixture(Binary, Width, Foreign);
        // The 4.1 writer cannot synthesize one shared physical entity from
        // multiple 4.0 curve blocks. Keep raw physical tags but no named regions
        // here; the separate 4.0 fixture tests their membership.
        const auto start = base.find("$PhysicalNames");
        const auto end = base.find("$EndPhysicalNames\n") + 18;
        base.erase(start, end - start);
        return base + gmsh_periodic_section(40, Binary, Width, Foreign);
    }
    std::string bytes = "$MeshFormat\n" + std::string(Version == 22 ? "2.2" : "4.1") + " " +
                        (Binary ? "1" : "0") + " " + std::to_string(Width) + "\n";
    auto put_i = [&](std::int32_t v) { gmsh_put(bytes, v, 4, Foreign); };
    auto put_size = [&](std::uint64_t v) { gmsh_put(bytes, v, Width, Foreign); };
    auto put_double = [&](double v) { gmsh_put(bytes, v, 8, Foreign); };
    if (Binary) {
        put_i(1);
        bytes += "\n";
    }
    bytes += "$EndMeshFormat\n$Nodes\n";
    if (!Binary) {
        if (Version == 22)
            bytes += "4\n30 1 0 0\n10 0 0 0\n40 1 1 0\n20 0 1 0\n";
        else
            bytes += "1 4 10 40\n2 22 0 4\n30 10 40 20\n1 0 0\n0 0 0\n1 1 0\n0 1 0\n";
    } else {
        if (Version == 22)
            bytes += "4\n";
        else {
            for (int v : {1, 4, 10, 40})
                put_size(v);
            for (int v : {2, 22, 0})
                put_i(v);
            put_size(4);
            for (int v : {30, 10, 40, 20})
                put_size(v);
        }
        const int tags[4] = {30, 10, 40, 20};
        const double points[4][3] = {{1, 0, 0}, {0, 0, 0}, {1, 1, 0}, {0, 1, 0}};
        for (int i = 0; i < 4; ++i) {
            if (Version == 22)
                put_i(tags[i]);
            for (double v : points[i])
                put_double(v);
        }
        bytes += "\n";
    }
    bytes += "$EndNodes\n$Elements\n";
    if (!Binary)
        bytes +=
            Version == 22 ? "1\n1 3 2 7 22 10 30 40 20\n" : "1 1 1 1\n2 22 3 1\n1 10 30 40 20\n";
    else {
        if (Version == 22) {
            bytes += "1\n";
            for (int v : {3, 1, 2, 1, 7, 22, 10, 30, 40, 20})
                put_i(v);
        } else {
            for (int v : {1, 1, 1, 1})
                put_size(v);
            for (int v : {2, 22, 3})
                put_i(v);
            put_size(1);
            for (int v : {1, 10, 30, 40, 20})
                put_size(v);
        }
        bytes += "\n";
    }
    bytes += "$EndElements\n";
    return bytes + gmsh_periodic_section(Version, Binary, Width, Foreign);
}

}  // namespace mt
