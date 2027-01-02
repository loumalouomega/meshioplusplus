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
// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <initializer_list>
#include <ios>
#include <iterator>
#include <limits>
#include <optional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/mfem.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/open_source.hpp"
#include "../detail/text_cursor.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/ghost_names.hpp"
#include "../detail/hash_utils.hpp"
#include "meshioplusplus/detail/geometry.hpp"

#include "mfem_internal.hpp"

namespace meshioplusplus::detail::mfem_detail {

// ---------------------------------------------------------------------------
// Geometry tables. MFEM's local edge and face lists (fem/geom.cpp and
// Mesh::GetElementToFaceTable) in MFEM's vertex order; they decide the order
// in which edges and faces are first met, hence the degree-of-freedom numbering.
// ---------------------------------------------------------------------------

const std::vector<MfGeom>& mf_geoms() {
    static const std::vector<MfGeom> g = {
        {"vertex", "vertex", 0, 1, {}, {}, false},
        {"line", "line3", 1, 2, {}, {}, true},
        {"triangle", "triangle6", 2, 3, {{0, 1}, {1, 2}, {2, 0}}, {}, false},
        {"quad", "quad9", 2, 4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, {}, true},
        {"tetra",
         "tetra10",
         3,
         4,
         {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}},
         {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}},
         false},
        {"hexahedron",
         "hexahedron27",
         3,
         8,
         {{0, 1},
          {1, 2},
          {3, 2},
          {0, 3},
          {4, 5},
          {5, 6},
          {7, 6},
          {4, 7},
          {0, 4},
          {1, 5},
          {2, 6},
          {3, 7}},
         {{3, 2, 1, 0}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}, {4, 5, 6, 7}},
         true},
        {"wedge",
         "wedge18",
         3,
         6,
         {{0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3}, {1, 4}, {2, 5}},
         {{0, 2, 1}, {3, 4, 5}, {0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}},
         false},
        {"pyramid",
         nullptr,
         3,
         5,
         {{0, 1}, {1, 2}, {3, 2}, {0, 3}, {0, 4}, {1, 4}, {2, 4}, {3, 4}},
         {{3, 2, 1, 0}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}},
         false},
    };
    return g;
}

// The MFEM vertex that meshio++ corner `K` of a `Geom` cell comes from: always
// `K`. MFEM's reference cells are meshio++'s, the prism included (its base
// triangle turns towards the top face, as gmsh's does); MFEM's own VTK export
// reverses its prisms (mesh/vtk.cpp's PrismMap) only because classic VTK winds
// the wedge the other way round.
std::size_t mf_vtk_corner(int /*Geom*/, std::size_t K) {
    return K;
}

// The non-corner nodes of each order-2 meshio++ type, by the corners (meshio++
// local indices) they sit between: 2 = an edge, 4 = a quad face, all corners =
// the cell centre.
const std::vector<std::vector<int>>& mf_slots(std::string_view Type) {
    static const std::map<std::string_view, std::vector<std::vector<int>>> slots = {
        {"vertex", {}},
        {"line3", {{0, 1}}},
        {"triangle6", {{0, 1}, {1, 2}, {2, 0}}},
        {"quad9", {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 1, 2, 3}}},
        {"tetra10", {{0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}}},
        {"wedge18",
         {{0, 1},
          {1, 2},
          {2, 0},
          {3, 4},
          {4, 5},
          {5, 3},
          {0, 3},
          {1, 4},
          {2, 5},
          {0, 1, 4, 3},
          {1, 2, 5, 4},
          {2, 0, 3, 5}}},
        {"hexahedron27",
         {{0, 1},
          {1, 2},
          {2, 3},
          {3, 0},
          {4, 5},
          {5, 6},
          {6, 7},
          {7, 4},
          {0, 4},
          {1, 5},
          {2, 6},
          {3, 7},
          {0, 4, 7, 3},
          {1, 2, 6, 5},
          {0, 1, 5, 4},
          {3, 2, 6, 7},
          {0, 1, 2, 3},
          {4, 5, 6, 7},
          {0, 1, 2, 3, 4, 5, 6, 7}}},
    };
    static const std::vector<std::vector<int>> none;
    const auto it = slots.find(Type);
    return it == slots.end() ? none : it->second;
}

int mf_geom_of_type(std::string_view Type) {
    // VTK Lagrange cells of any order: written as order-p H1 nodes.
    static const std::pair<std::string_view, int> lagrange_types[] = {
        {"VTK_LAGRANGE_CURVE", 1},         {"VTK_LAGRANGE_TRIANGLE", 2},
        {"VTK_LAGRANGE_QUADRILATERAL", 3}, {"VTK_LAGRANGE_TETRAHEDRON", 4},
        {"VTK_LAGRANGE_HEXAHEDRON", 5},    {"VTK_LAGRANGE_WEDGE", 6}};
    for (const auto& [name, geom] : lagrange_types)
        if (Type == name)
            return geom;
    // Serendipity and quadratic pyramids: written by completing them (or as
    // their corners); never read.
    if (Type == "quad8")
        return 3;
    if (Type == "hexahedron20")
        return 5;
    if (Type == "wedge15")
        return 6;
    if (Type == "pyramid13" || Type == "pyramid14")
        return 7;
    const auto& g = mf_geoms();
    for (std::size_t k = 0; k < g.size(); ++k)
        if (Type == g[k].mLinear || (g[k].mQuadratic && Type == g[k].mQuadratic))
            return static_cast<int>(k);
    return -1;
}

MfKey mf_key(std::vector<std::int64_t> v) {
    std::sort(v.begin(), v.end());
    return v;
}

// MFEM's order-2 H1 numbering for a set of elements: vertices, edges and (3-D)
// faces in order of first appearance, then element interiors.

MfNumbering mf_number(const std::vector<MfElement>& rElements, int Dim, std::size_t NumVertices) {
    const auto& geoms = mf_geoms();
    MfNumbering n;
    n.mNumVertices = NumVertices;
    for (std::size_t v = 0; v < NumVertices; ++v)
        n.mNodeKeys.push_back({static_cast<std::int64_t>(v)});
    if (Dim >= 2) {
        for (const MfElement& el : rElements)
            for (const auto& e : geoms[static_cast<std::size_t>(el.mGeom)].mEdges) {
                MfKey key = mf_key({el.mVertices[static_cast<std::size_t>(e[0])],
                                    el.mVertices[static_cast<std::size_t>(e[1])]});
                if (n.mEdges.emplace(key, n.mNodeKeys.size()).second)
                    n.mNodeKeys.push_back(std::move(key));
            }
    }
    if (Dim == 3) {
        // Faces are numbered over every face; only the quad ones carry a dof.
        std::unordered_map<MfKey, bool, MfKeyHash> seen;
        std::vector<MfKey> quads;
        for (const MfElement& el : rElements)
            for (const auto& f : geoms[static_cast<std::size_t>(el.mGeom)].mFaces) {
                std::vector<std::int64_t> v;
                v.reserve(f.size());
                for (int k : f)
                    v.push_back(el.mVertices[static_cast<std::size_t>(k)]);
                MfKey key = mf_key(std::move(v));
                if (seen.emplace(key, true).second && key.size() == 4)
                    quads.push_back(std::move(key));
            }
        for (MfKey& key : quads) {
            n.mFaces.emplace(key, n.mNodeKeys.size());
            n.mNodeKeys.push_back(std::move(key));
        }
    }
    for (const MfElement& el : rElements) {
        const MfGeom& g = geoms[static_cast<std::size_t>(el.mGeom)];
        if (g.mInterior && g.mDim == Dim) {
            n.mInterior.push_back(static_cast<std::int64_t>(n.mNodeKeys.size()));
            n.mNodeKeys.push_back(mf_key(el.mVertices));
        } else {
            n.mInterior.push_back(-1);
        }
    }
    return n;
}

// The dof of one non-corner node of a cell: `rSlotVertices` are the global
// vertices it sits between; `Element` is the element index when the cell is an
// element (for its interior), else -1. Returns -1 when the entity is unknown.
std::int64_t mf_slot_dof(const MfNumbering& rN, int Dim, const std::vector<std::int64_t>& rSlot,
                         std::size_t NumCorners, std::int64_t Element) {
    if (rSlot.size() == NumCorners && Element >= 0 && (Dim != 3 || rSlot.size() != 4) &&
        (Dim != 2 || rSlot.size() != 2)) {
        return rN.mInterior[static_cast<std::size_t>(Element)];
    }
    const MfKey key = mf_key(rSlot);
    if (key.size() == 2 && Dim >= 2) {
        const auto it = rN.mEdges.find(key);
        return it == rN.mEdges.end() ? -1 : static_cast<std::int64_t>(it->second);
    }
    if (key.size() == 4 && Dim == 3) {
        const auto it = rN.mFaces.find(key);
        return it == rN.mFaces.end() ? -1 : static_cast<std::int64_t>(it->second);
    }
    if (Element >= 0)
        return rN.mInterior[static_cast<std::size_t>(Element)];
    return -1;
}

// ---------------------------------------------------------------------------
// Tokenizer: whitespace-separated tokens; a line whose first non-blank
// character is `#` is a comment; `"..."` (with backslash escapes) is one token.
// ---------------------------------------------------------------------------

std::string mf_read_text(const std::string& rPath, const char* pWhat) {
    return std::string(
        detail::open_source(rPath, std::string(pWhat) + ": cannot open " + rPath).View());
}

// A finite element space, as a `FiniteElementSpace` header names it.

// `H1_2D_P2`, `H1@GL_3D_P1`, `Linear`, `Quadratic`, `L2_T1_2D_P1`, `L2_3D_P0`...
MfSpace mf_classify(const std::string& rName) {
    MfSpace s;
    s.mCollection = rName;
    auto order_after_p = [&]() {
        const std::size_t p = rName.rfind("_P");
        std::int64_t v = -1;
        if (p != std::string::npos && detail::parse_int64_strict(rName.substr(p + 2), v))
            return static_cast<int>(v);
        return -1;
    };
    if (rName == "Linear") {
        s.mKind = MfSpace::H1;
        s.mOrder = 1;
    } else if (rName == "Quadratic") {
        s.mKind = MfSpace::H1;
        s.mOrder = 2;
    } else if (rName == "Cubic") {
        s.mKind = MfSpace::H1;
        s.mOrder = 3;
        s.mPoints = MfSpace::Cubic;
    } else if (rName == "QuadraticPos") {
        s.mKind = MfSpace::H1Other;
        s.mOrder = 2;
    } else if (rName.starts_with("H1_") || rName.starts_with("H1@")) {
        s.mOrder = order_after_p();
        // Gauss-Lobatto (the default) and equispaced (`H1@U`) points are read at
        // any order; they coincide up to order 2, where any closed basis is.
        const char basis = rName[2] == '@' && rName.size() > 3 ? rName[3] : 'G';
        s.mPoints = basis == 'U' ? MfSpace::Uniform : MfSpace::Gll;
        const bool nodal = basis == 'G' || basis == 'U' || s.mOrder <= 2;
        s.mKind = s.mOrder >= 1 && nodal ? MfSpace::H1 : MfSpace::H1Other;
    } else if (rName.starts_with("H1Pos_") || rName.starts_with("H1Ser_")) {
        s.mOrder = order_after_p();
        s.mKind = s.mOrder >= 1 ? MfSpace::H1 : MfSpace::H1Other;
        if (s.mOrder >= 2)
            s.mPoints = rName[2] == 'P' ? MfSpace::Bernstein : MfSpace::Serendipity;
    } else if (rName.starts_with("NURBS")) {
        // NURBS<p>, or NURBS alone for the orders of the mesh's knot vectors
        std::int64_t v = -1;
        if (rName.size() == 5 || detail::parse_int64_strict(rName.substr(5), v)) {
            s.mKind = MfSpace::Nurbs;
            s.mOrder = static_cast<int>(v);
        }
    } else if (rName.starts_with("L2_T1_")) {
        s.mOrder = order_after_p();
        s.mKind = MfSpace::L2T1;
    } else if (rName.starts_with("L2_")) {
        s.mOrder = order_after_p();
        s.mKind = MfSpace::L2;
    }
    return s;
}

// The collection, VDim and Ordering lines of a FiniteElementSpace header.
MfSpace mf_read_space_body(MfLexer& rLex, std::size_t Line);

MfSpace mf_read_space(MfLexer& rLex) {
    const MfToken& fes = rLex.Next("FiniteElementSpace");
    if (fes.mText != "FiniteElementSpace")
        rLex.Fail("expected FiniteElementSpace, found '" + fes.mText +
                      "' (NURBS and variable-order spaces are not supported)",
                  fes.mLine);
    return mf_read_space_body(rLex, fes.mLine);
}

// The `End: MFEM FiniteElementSpace v1.0` closing the versioned header MFEM
// writes for NURBS spaces (its variable-order element lists are not read).
void mf_read_space_end(MfLexer& rLex) {
    const MfToken& end = rLex.Next("'End:'");
    if (end.mText != "End:")
        rLex.Fail("'" + end.mText + "' in a versioned FiniteElementSpace (not supported)",
                  end.mLine);
    for (const char* word : {"MFEM", "FiniteElementSpace", "v1.0"}) {
        const MfToken& t = rLex.Next(word);
        if (t.mText != word)
            rLex.Fail(std::string("expected '") + word + "', found '" + t.mText + "'", t.mLine);
    }
}

MfSpace mf_read_space_body(MfLexer& rLex, std::size_t Line) {
    MfSpace s;
    bool have_fec = false;
    while (!rLex.AtEnd()) {
        const std::string& key = rLex.Peek().mText;
        if (key == "FiniteElementCollection:") {
            rLex.Next("a collection");
            const std::string name = rLex.Next("a collection name").mText;
            const int vdim = s.mVDim, ordering = s.mOrdering;
            s = mf_classify(name);
            s.mVDim = vdim;
            s.mOrdering = ordering;
            have_fec = true;
        } else if (key == "VDim:") {
            rLex.Next("VDim");
            std::int64_t v = 0;
            const MfToken& t = rLex.Next("a VDim");
            if (!detail::parse_int64_strict(t.mText, v) || v < 1)
                rLex.Fail("bad VDim '" + t.mText + "'", t.mLine);
            s.mVDim = static_cast<int>(v);
        } else if (key == "Ordering:") {
            rLex.Next("Ordering");
            std::int64_t v = 0;
            const MfToken& t = rLex.Next("an Ordering");
            if (!detail::parse_int64_strict(t.mText, v) || (v != 0 && v != 1))
                rLex.Fail("bad Ordering '" + t.mText + "'", t.mLine);
            s.mOrdering = static_cast<int>(v);
        } else {
            break;
        }
    }
    if (!have_fec)
        rLex.Fail("a FiniteElementSpace without a FiniteElementCollection", Line);
    return s;
}

// Value `Component` of dof `Dof` in a grid function vector.
double mf_value(const std::vector<double>& rValues, const MfSpace& rSpace, std::size_t NumDofs,
                std::size_t Dof, std::size_t Component) {
    const std::size_t vdim = static_cast<std::size_t>(rSpace.mVDim);
    // Dof and Component come from a numbering built from the file: a corrupt
    // one must fail as a ReadError, not index past (or before) the values.
    if (Dof >= NumDofs || Component >= vdim)
        throw ReadError("MFEM mesh: dof " + std::to_string(Dof) + ", component " +
                        std::to_string(Component) + " is outside " + std::to_string(NumDofs) +
                        " dofs of " + std::to_string(vdim) + " components");
    const std::size_t index =
        rSpace.mOrdering == 0 ? Component * NumDofs + Dof : Dof * vdim + Component;
    if (index >= rValues.size())
        throw ReadError("MFEM mesh: value index " + std::to_string(index) + " is outside " +
                        std::to_string(rValues.size()) + " values");
    return rValues[index];
}

std::vector<MfElement> mf_read_elements(MfLexer& rLex, const char* pWhat) {
    const std::int64_t n = rLex.Int("an element count");
    if (n < 0)
        rLex.Fail(std::string("negative ") + pWhat + " count", rLex.Line());
    // No reserve: n comes from the file, and the lexer fails at its end long
    // before a corrupt count is reached.
    std::vector<MfElement> out;
    for (std::int64_t k = 0; k < n; ++k) {
        const std::size_t line = rLex.Line();
        MfElement el;
        el.mAttribute = rLex.Int("an attribute");
        const std::int64_t geom = rLex.Int("a geometry type");
        if (geom < 0 || geom > 7)
            rLex.Fail("unknown geometry type " + std::to_string(geom), line);
        el.mGeom = static_cast<int>(geom);
        el.mLine = line;
        const std::size_t nv = mf_geoms()[static_cast<std::size_t>(geom)].mNumVertices;
        for (std::size_t j = 0; j < nv; ++j) {
            const std::int64_t v = rLex.Int("a vertex index");
            if (v < 0)
                rLex.Fail("negative vertex index", line);
            el.mVertices.push_back(v);
        }
        out.push_back(std::move(el));
    }
    return out;
}

std::vector<MfAttributeSet> mf_read_sets(MfLexer& rLex) {
    const std::int64_t n = rLex.Int("an attribute set count");
    std::vector<MfAttributeSet> out;
    for (std::int64_t k = 0; k < n; ++k) {
        MfAttributeSet s;
        s.mName = rLex.Next("an attribute set name").mText;
        const std::int64_t size = rLex.Int("an attribute set size");
        for (std::int64_t j = 0; j < size; ++j)
            s.mAttributes.push_back(rLex.Int("an attribute"));
        std::sort(s.mAttributes.begin(), s.mAttributes.end());
        s.mAttributes.erase(std::unique(s.mAttributes.begin(), s.mAttributes.end()),
                            s.mAttributes.end());
        out.push_back(std::move(s));
    }
    return out;
}

// An `MFEM NC mesh` (ncmesh.cpp's NCMesh::Print): the refinement tree, read as
// its leaf elements. Rows are `rank attribute geometry ref_type` then the
// vertices (a leaf) or the children (refined); `-1` after the attribute marks an
// unused slot. Top-level vertices are the `coordinates`; every other vertex is
// placed between its two `vertex_parents` (at the v1.1 scale, else halfway).
// Only the leaves of the file's own rank are kept.
// MFEM's Hilbert-curve child orders and states (mesh/ncmesh_tables.hpp).
constexpr int kMfQuadHilbertOrder[8][4] = {{0, 1, 2, 3}, {0, 3, 2, 1}, {1, 2, 3, 0}, {1, 0, 3, 2},
                                           {2, 3, 0, 1}, {2, 1, 0, 3}, {3, 0, 1, 2}, {3, 2, 1, 0}};
constexpr int kMfQuadHilbertState[8][4] = {{1, 0, 0, 5}, {0, 1, 1, 4}, {3, 2, 2, 7}, {2, 3, 3, 6},
                                           {5, 4, 4, 1}, {4, 5, 5, 0}, {7, 6, 6, 3}, {6, 7, 7, 2}};
constexpr int kMfHexHilbertOrder[24][8] = {
    {0, 1, 2, 3, 7, 6, 5, 4}, {0, 3, 7, 4, 5, 6, 2, 1}, {0, 4, 5, 1, 2, 6, 7, 3},
    {1, 0, 3, 2, 6, 7, 4, 5}, {1, 2, 6, 5, 4, 7, 3, 0}, {1, 5, 4, 0, 3, 7, 6, 2},
    {2, 1, 5, 6, 7, 4, 0, 3}, {2, 3, 0, 1, 5, 4, 7, 6}, {2, 6, 7, 3, 0, 4, 5, 1},
    {3, 0, 4, 7, 6, 5, 1, 2}, {3, 2, 1, 0, 4, 5, 6, 7}, {3, 7, 6, 2, 1, 5, 4, 0},
    {4, 0, 1, 5, 6, 2, 3, 7}, {4, 5, 6, 7, 3, 2, 1, 0}, {4, 7, 3, 0, 1, 2, 6, 5},
    {5, 1, 0, 4, 7, 3, 2, 6}, {5, 4, 7, 6, 2, 3, 0, 1}, {5, 6, 2, 1, 0, 3, 7, 4},
    {6, 2, 3, 7, 4, 0, 1, 5}, {6, 5, 1, 2, 3, 0, 4, 7}, {6, 7, 4, 5, 1, 0, 3, 2},
    {7, 3, 2, 6, 5, 1, 0, 4}, {7, 4, 0, 3, 2, 1, 5, 6}, {7, 6, 5, 4, 0, 1, 2, 3}};
constexpr int kMfHexHilbertState[24][8] = {
    {1, 2, 2, 7, 7, 21, 21, 17},     {2, 0, 0, 22, 22, 16, 16, 8},
    {0, 1, 1, 15, 15, 6, 6, 23},     {4, 5, 5, 10, 10, 18, 18, 14},
    {5, 3, 3, 19, 19, 13, 13, 11},   {3, 4, 4, 12, 12, 9, 9, 20},
    {8, 7, 7, 17, 17, 23, 23, 2},    {6, 8, 8, 0, 0, 15, 15, 22},
    {7, 6, 6, 21, 21, 1, 1, 16},     {11, 10, 10, 14, 14, 20, 20, 5},
    {9, 11, 11, 3, 3, 12, 12, 19},   {10, 9, 9, 18, 18, 4, 4, 13},
    {13, 14, 14, 5, 5, 19, 19, 10},  {14, 12, 12, 20, 20, 11, 11, 4},
    {12, 13, 13, 9, 9, 3, 3, 18},    {16, 17, 17, 2, 2, 22, 22, 7},
    {17, 15, 15, 23, 23, 8, 8, 1},   {15, 16, 16, 6, 6, 0, 0, 21},
    {20, 19, 19, 11, 11, 14, 14, 3}, {18, 20, 20, 4, 4, 10, 10, 12},
    {19, 18, 18, 13, 13, 5, 5, 9},   {23, 22, 22, 8, 8, 17, 17, 0},
    {21, 23, 23, 1, 1, 7, 7, 15},    {22, 21, 21, 16, 16, 2, 2, 6}};

MfFile mf_parse_nc(MfLexer& rLex, const std::string& rPath, bool Scaled) {
    const auto& geoms = mf_geoms();
    MfFile f;
    f.mNonConforming = true;
    struct NcElement {
        std::int64_t mRank = 0, mAttribute = 0;
        int mGeom = -1, mRefType = 0;
        std::vector<std::int64_t> mIds;
        std::size_t mLine = 0;
    };
    std::vector<NcElement> elements;
    std::vector<int> root_states;
    std::map<std::int64_t, std::pair<std::pair<std::int64_t, std::int64_t>, double>> parents;
    std::vector<double> top;  // top-level coordinates, 3 per node
    std::size_t top_count = 0;
    std::int64_t my_rank = 0;
    int sdim = 0;
    bool have_coordinates = false;
    while (!rLex.AtEnd()) {
        const MfToken& t = rLex.Next("a section");
        if (t.mText == "dimension") {
            const std::int64_t d = rLex.Int("a dimension");
            if (d < 1 || d > 3)
                rLex.Fail("dimension " + std::to_string(d) + " (1, 2 or 3)", t.mLine);
            f.mDim = static_cast<int>(d);
        } else if (t.mText == "rank") {
            my_rank = rLex.Int("a rank");
        } else if (t.mText == "sfc_version") {
            rLex.Int("an SFC version");
        } else if (t.mText == "elements") {
            const std::int64_t n = rLex.Int("an element count");
            if (n < 0)
                rLex.Fail("negative element count", t.mLine);
            if (static_cast<std::uint64_t>(n) > rLex.Remaining() / 3)
                rLex.Fail("element count " + std::to_string(n) + " exceeds the file", t.mLine);
            elements.resize(static_cast<std::size_t>(n));
            for (NcElement& el : elements) {
                el.mLine = rLex.Line();
                el.mRank = rLex.Int("a rank");
                el.mAttribute = rLex.Int("an attribute");
                const std::int64_t geom = rLex.Int("a geometry type");
                if (geom == -1)
                    continue;  // an unused slot
                if (geom < 1 || geom > 7)
                    rLex.Fail("unknown geometry type " + std::to_string(geom), el.mLine);
                el.mGeom = static_cast<int>(geom);
                el.mRefType = static_cast<int>(rLex.Int("a refinement type"));
                // The rest of the row: the vertices, or as many children as it lists.
                while (!rLex.AtEnd() && rLex.Peek().mLine == el.mLine)
                    el.mIds.push_back(rLex.Int("a node or child"));
                if (el.mRefType == 0 &&
                    el.mIds.size() != geoms[static_cast<std::size_t>(geom)].mNumVertices)
                    rLex.Fail(
                        "a leaf element lists " + std::to_string(el.mIds.size()) + " vertices",
                        el.mLine);
            }
        } else if (t.mText == "boundary") {
            f.mBoundary = mf_read_elements(rLex, "boundary element");
        } else if (t.mText == "vertex_parents") {
            const std::int64_t n = rLex.Int("a vertex count");
            for (std::int64_t k = 0; k < n; ++k) {
                const std::int64_t id = rLex.Int("a vertex");
                const std::int64_t p1 = rLex.Int("a parent");
                const std::int64_t p2 = rLex.Int("a parent");
                const double scale = Scaled ? rLex.Real("a scale") : 0.5;
                parents[id] = {{p1, p2}, scale};
            }
        } else if (t.mText == "root_state") {
            const std::int64_t n = rLex.Int("a root count");
            for (std::int64_t k = 0; k < n; ++k)
                root_states.push_back(static_cast<int>(rLex.Int("a root state")));
        } else if (t.mText == "coordinates") {
            const std::int64_t n = rLex.Int("a vertex count");
            if (n < 0)
                rLex.Fail("negative vertex count", t.mLine);
            top_count = static_cast<std::size_t>(n);
            if (n > 0) {
                const std::int64_t sd = rLex.Int("a space dimension");
                if (sd < 1 || sd > 3)
                    rLex.Fail("space dimension " + std::to_string(sd) + " (1, 2 or 3)", t.mLine);
                sdim = static_cast<int>(sd);
                if (top_count > rLex.Remaining() / static_cast<std::size_t>(sdim))
                    rLex.Fail("vertex count " + std::to_string(n) + " exceeds the file", t.mLine);
                top.assign(top_count * 3, 0.0);
                for (std::size_t k = 0; k < top_count; ++k)
                    for (int c = 0; c < sdim; ++c)
                        top[3 * k + static_cast<std::size_t>(c)] = rLex.Real("a coordinate");
            }
            have_coordinates = true;
        } else if (t.mText == "nodes") {
            rLex.Fail("curved non-conforming meshes (a 'nodes' section) are not supported",
                      t.mLine);
        } else if (t.mText == "mfem_mesh_end" || t.mText == "mfem_serial_mesh_end") {
            break;
        } else {
            rLex.Fail("unexpected '" + t.mText + "'", t.mLine);
        }
    }
    if (f.mDim < 0)
        throw ReadError("MFEM mesh: no dimension section in " + rPath);
    if (!have_coordinates)
        throw ReadError("MFEM mesh: the non-conforming mesh " + rPath +
                        " has no top-level coordinates");

    // Leaves, depth first from the roots (elements no other one lists as a child).
    std::vector<bool> is_child(elements.size(), false);
    for (const NcElement& el : elements)
        if (el.mGeom > 0 && el.mRefType != 0)
            for (std::int64_t c : el.mIds) {
                if (c < 0 || static_cast<std::size_t>(c) >= elements.size())
                    throw ReadError("MFEM mesh: child element " + std::to_string(c) +
                                    " out of range (line " + std::to_string(el.mLine) + ")");
                is_child[static_cast<std::size_t>(c)] = true;
            }
    // MFEM's leaf order (NCMesh::CollectLeafElements): the roots in order,
    // children along its Hilbert curve for quadrilaterals refined in both
    // directions and hexahedra in all three, else in child order; a file's
    // roots start in their root_state (0 by default).
    std::vector<std::size_t> ordered;
    std::vector<std::pair<std::size_t, int>> stack;
    {
        std::vector<std::size_t> roots;
        for (std::size_t r = 0; r < elements.size(); ++r)
            if (elements[r].mGeom > 0 && !is_child[r])
                roots.push_back(r);
        for (std::size_t k = roots.size(); k-- > 0;)
            stack.emplace_back(roots[k], k < root_states.size() ? root_states[k] : 0);
    }
    std::vector<bool> seen(elements.size(), false);
    while (!stack.empty()) {
        const auto [e, state] = stack.back();
        stack.pop_back();
        if (seen[e])
            throw ReadError("MFEM mesh: element " + std::to_string(e) +
                            " is reached twice in the refinement tree");
        seen[e] = true;
        const NcElement& el = elements[e];
        if (el.mRefType == 0) {
            if (el.mRank >= 0)
                ordered.push_back(e);
            continue;
        }
        std::vector<std::pair<std::size_t, int>> kids;
        const auto child = [&el, element = e](std::size_t I) {
            if (I >= el.mIds.size())
                throw ReadError("MFEM mesh: element " + std::to_string(element) +
                                " lacks a child (line " + std::to_string(el.mLine) + ")");
            return static_cast<std::size_t>(el.mIds[I]);
        };
        if (el.mGeom == 3 && el.mRefType == 3 && state >= 0 && state < 8) {
            for (std::size_t i = 0; i < 4; ++i)
                kids.emplace_back(child(static_cast<std::size_t>(kMfQuadHilbertOrder[state][i])),
                                  kMfQuadHilbertState[state][i]);
        } else if (el.mGeom == 5 && el.mRefType == 7 && state >= 0 && state < 24) {
            for (std::size_t i = 0; i < 8; ++i)
                kids.emplace_back(child(static_cast<std::size_t>(kMfHexHilbertOrder[state][i])),
                                  kMfHexHilbertState[state][i]);
        } else {
            for (std::int64_t c : el.mIds)
                kids.emplace_back(static_cast<std::size_t>(c), state);
        }
        for (std::size_t k = kids.size(); k-- > 0;)
            stack.push_back(kids[k]);
    }
    std::vector<std::size_t> leaves;
    for (std::size_t e : ordered)
        if (elements[e].mRank == my_rank)
            leaves.push_back(e);
    const std::size_t ghosts = ordered.size() - leaves.size();
    if (ghosts) {
        log::warn("MFEM mesh: {} ghost element(s) of other ranks in {} dropped", ghosts, rPath);
        // a rank of a parallel mesh: only the boundary of its own leaves
        std::set<std::vector<std::int64_t>> faces;
        for (std::size_t e : leaves) {
            const NcElement& el = elements[e];
            const MfGeom& g = geoms[static_cast<std::size_t>(el.mGeom)];
            std::vector<std::vector<int>> facets;
            if (el.mGeom == 1)
                facets = {{0}, {1}};
            else if (g.mDim == 2)
                for (const auto& ed : g.mEdges)
                    facets.push_back({ed[0], ed[1]});
            else
                facets = g.mFaces;
            for (const auto& fv : facets) {
                std::vector<std::int64_t> key;
                key.reserve(fv.size());
                for (int k : fv)
                    key.push_back(el.mIds[static_cast<std::size_t>(k)]);
                std::sort(key.begin(), key.end());
                faces.insert(std::move(key));
            }
        }
        std::vector<MfElement> kept;
        for (MfElement& b : f.mBoundary) {
            std::vector<std::int64_t> key = b.mVertices;
            std::sort(key.begin(), key.end());
            if (faces.count(key))
                kept.push_back(std::move(b));
        }
        f.mBoundary = std::move(kept);
    }

    // MFEM's vertex numbers (NCMesh::UpdateVertices): the top-level vertices of
    // the rank's leaves by node id, then the others as the leaves (ghosts
    // included) meet them.
    std::map<std::int64_t, bool> local;  // node -> top-level
    for (std::size_t e : leaves)
        for (std::int64_t id : elements[e].mIds) {
            const bool top_level = parents.find(id) == parents.end();
            local[id] = local[id] || top_level;
        }
    std::vector<std::int64_t> order;
    for (const auto& [id, top_level] : local)
        if (top_level)
            order.push_back(id);
    std::map<std::int64_t, std::int64_t> index;
    for (std::int64_t id : order)
        index.emplace(id, static_cast<std::int64_t>(index.size()));
    const auto number = [&](std::int64_t Id) {
        if (index.emplace(Id, static_cast<std::int64_t>(index.size())).second)
            order.push_back(Id);
    };
    for (std::size_t e : ordered)
        for (std::int64_t id : elements[e].mIds)
            if (local.count(id))
                number(id);
    for (const MfElement& b : f.mBoundary)
        for (std::int64_t id : b.mVertices)
            number(id);
    f.mRank = my_rank;
    for (std::size_t e : ordered)
        if (elements[e].mRank != my_rank)
            for (std::int64_t id : elements[e].mIds)
                if (local.count(id))
                    f.mInterface.push_back(index.at(id));
    std::sort(f.mInterface.begin(), f.mInterface.end());
    f.mInterface.erase(std::unique(f.mInterface.begin(), f.mInterface.end()), f.mInterface.end());
    std::map<std::int64_t, std::array<double, 3>> pos;
    std::set<std::int64_t> visiting;
    std::function<std::array<double, 3>(std::int64_t)> position = [&](std::int64_t Id) {
        const auto found = pos.find(Id);
        if (found != pos.end())
            return found->second;
        std::array<double, 3> x = {0, 0, 0};
        const auto par = parents.find(Id);
        if (par == parents.end()) {
            if (Id < 0 || static_cast<std::size_t>(Id) >= top_count)
                throw ReadError("MFEM mesh: vertex " + std::to_string(Id) +
                                " has neither coordinates nor parents");
            for (std::size_t c = 0; c < 3; ++c)
                x[c] = top[3 * static_cast<std::size_t>(Id) + c];
        } else {
            if (!visiting.insert(Id).second)
                throw ReadError("MFEM mesh: cyclic vertex parents at vertex " + std::to_string(Id));
            const auto a = position(par->second.first.first);
            const auto b = position(par->second.first.second);
            const double s = par->second.second;
            for (std::size_t c = 0; c < 3; ++c)
                x[c] = (1.0 - s) * a[c] + s * b[c];
        }
        pos.emplace(Id, x);
        return x;
    };
    f.mSpaceDim = sdim > 0 ? sdim : f.mDim;
    f.mNumVertices = index.size();
    for (std::int64_t id : order) {
        const auto x = position(id);
        for (int c = 0; c < f.mSpaceDim; ++c)
            f.mCoords.push_back(x[static_cast<std::size_t>(c)]);
    }
    for (std::size_t e : leaves) {
        const NcElement& el = elements[e];
        MfElement out{el.mAttribute, el.mGeom, {}, el.mLine};
        for (std::int64_t id : el.mIds)
            out.mVertices.push_back(index.at(id));
        f.mElements.push_back(std::move(out));
    }
    for (MfElement& b : f.mBoundary)
        for (std::int64_t& v : b.mVertices)
            v = index.at(v);
    log::warn(
        "MFEM mesh: the non-conforming mesh {} is read as its {} leaf element(s); hanging "
        "nodes are left unconstrained",
        rPath, leaves.size());
    return f;
}

// A parallel mesh's `communication_groups` (GroupTopology::Save) and shared
// entities (ParMesh::ParPrint), after `mfem_serial_mesh_end`. Only the shared
// vertices matter: shared edges and faces follow from them.
void mf_read_groups(MfLexer& rLex, MfFile& rF) {
    rF.mParallel = true;
    const MfToken& head = rLex.Next("communication_groups");
    if (head.mText != "communication_groups")
        rLex.Fail("expected communication_groups, found '" + head.mText + "'", head.mLine);
    if (rLex.Next("number_of_groups").mText != "number_of_groups")
        rLex.Fail("expected number_of_groups", head.mLine);
    const std::int64_t ngroups = rLex.Int("a group count");
    if (ngroups < 1)
        rLex.Fail("a parallel mesh needs at least one communication group", head.mLine);
    for (std::int64_t g = 0; g < ngroups; ++g) {
        const std::int64_t size = rLex.Int("a group size");
        if (size < 1)
            rLex.Fail("an empty communication group", rLex.Line());
        std::vector<std::int64_t> ranks;
        ranks.reserve(std::min<std::size_t>(static_cast<std::size_t>(size), rLex.Remaining()));
        for (std::int64_t k = 0; k < size; ++k)
            ranks.push_back(rLex.Int("a rank"));
        std::sort(ranks.begin(), ranks.end());
        rF.mGroups.push_back(std::move(ranks));
    }
    if (rF.mGroups[0].size() != 1)
        rLex.Fail("communication group 0 must hold this rank alone", head.mLine);
    rF.mRank = rF.mGroups[0][0];
    rF.mGroupVertices.assign(static_cast<std::size_t>(ngroups), {});
    std::int64_t group = 0;
    while (!rLex.AtEnd()) {
        const MfToken& t = rLex.Next("a shared-entity section");
        if (t.mText == "mfem_mesh_end")
            break;
        if (t.mText == "total_shared_vertices" || t.mText == "total_shared_edges" ||
            t.mText == "total_shared_faces") {
            rLex.Int("a count");
        } else if (t.mText == "shared_vertices") {
            if (++group >= ngroups)
                rLex.Fail("more shared-vertex groups than communication groups", t.mLine);
            const std::int64_t n = rLex.Int("a vertex count");
            for (std::int64_t k = 0; k < n; ++k)
                rF.mGroupVertices[static_cast<std::size_t>(group)].push_back(
                    rLex.Int("a shared vertex"));
        } else if (t.mText == "shared_edges") {
            const std::int64_t n = rLex.Int("an edge count");
            for (std::int64_t k = 0; k < 2 * n; ++k)
                rLex.Int("an edge vertex");
        } else if (t.mText == "shared_faces") {
            const std::int64_t n = rLex.Int("a face count");
            for (std::int64_t k = 0; k < n; ++k) {
                const std::int64_t geom = rLex.Int("a face geometry");
                for (int v = 0; v < (geom == 3 ? 4 : 3); ++v)
                    rLex.Int("a face vertex");
            }
        } else {
            rLex.Fail("unexpected '" + t.mText + "' in the communication groups", t.mLine);
        }
    }
}

}  // namespace meshioplusplus::detail::mfem_detail
