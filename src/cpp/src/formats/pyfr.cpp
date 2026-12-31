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

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// External includes
#include <hdf5.h>

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/pyfr.hpp"
#include "meshioplusplus/cell_type.hpp"
#include "meshioplusplus/detail/facet_index.hpp"
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"
#include "../detail/drawing.hpp"
#include "../detail/library_lock.hpp"
#include "../detail/png_write.hpp"
#include "../detail/reference_element.hpp"
#include "../detail/typed_view.hpp"
#include "../detail/utf8.hpp"

// Twin of `src/python/meshioplusplus/pyfr/_pyfr.py`.

namespace meshioplusplus {

namespace {

constexpr int kPyfrMaxOrder = 10;
/// The PyFR release whose layout the writer follows.
constexpr const char* kPyfrCreator = "pyfr 3.1";
/// The boundary given to the sides no region names: PyFR runs no mesh with an
/// unnamed one.
constexpr const char* kPyfrUnnamed = "boundary";

using PyfrNode = std::array<int, 3>;
using PyfrPoint = std::array<double, 3>;
using PyfrSide = std::pair<std::int64_t, std::int64_t>;

[[noreturn]] void pyfr_fail(const std::string& rWhat) {
    throw ReadError("meshio++: pyfr: " + detail::drawing_safe(rWhat));
}

// --- the elements ---------------------------------------------------------------------

enum PyfrEtype { kTri, kQuad, kTet, kPyr, kPri, kHex };
constexpr std::size_t kPyfrNumEtypes = 6;

struct PyfrElement {
    const char* mName;
    const char* mLinear;
    const char* mQuadratic;
    const char* mLagrange;  // empty for a pyramid: there is none
    lagrange::Shape mShape;
    int mDim;
    std::size_t mNumSides;
    /// The side of this library each PyFR face is (`doc/regions.md`).
    std::array<int, 6> mSides;
};

constexpr std::array<PyfrElement, kPyfrNumEtypes> kPyfrElements{{
    {"tri",
     "triangle",
     "triangle6",
     "VTK_LAGRANGE_TRIANGLE",
     lagrange::Shape::Triangle,
     2,
     3,
     {0, 1, 2, -1, -1, -1}},
    {"quad",
     "quad",
     "quad9",
     "VTK_LAGRANGE_QUADRILATERAL",
     lagrange::Shape::Quad,
     2,
     4,
     {0, 1, 2, 3, -1, -1}},
    {"tet",
     "tetra",
     "tetra10",
     "VTK_LAGRANGE_TETRAHEDRON",
     lagrange::Shape::Tetra,
     3,
     4,
     {3, 0, 2, 1, -1, -1}},
    {"pyr", "pyramid", "pyramid14", "", lagrange::Shape::Line, 3, 5, {0, 1, 2, 3, 4, -1}},
    {"pri",
     "wedge",
     "wedge18",
     "VTK_LAGRANGE_WEDGE",
     lagrange::Shape::Wedge,
     3,
     5,
     {0, 1, 2, 3, 4, -1}},
    {"hex",
     "hexahedron",
     "hexahedron27",
     "VTK_LAGRANGE_HEXAHEDRON",
     lagrange::Shape::Hexahedron,
     3,
     6,
     {4, 2, 1, 3, 0, 5}},
}};

const PyfrElement& pyfr_element(int Etype) {
    return kPyfrElements[static_cast<std::size_t>(Etype)];
}

/// The element of a PyFR name, or -1.
int pyfr_etype(std::string_view Name) {
    for (std::size_t t = 0; t < kPyfrNumEtypes; ++t)
        if (Name == kPyfrElements[t].mName)
            return static_cast<int>(t);
    return -1;
}

std::size_t pyfr_num_nodes(int Etype, int P) {
    if (Etype == kPyr)
        return static_cast<std::size_t>((P + 1) * (P + 2) * (2 * P + 3) / 6);
    return lagrange::num_nodes(pyfr_element(Etype).mShape, P);
}

/// The order of an element of `N` nodes, or 0.
int pyfr_order(int Etype, std::size_t N) {
    for (int p = 1; p <= kPyfrMaxOrder; ++p)
        if (pyfr_num_nodes(Etype, p) == N)
            return p;
    return 0;
}

/// The nodes of an element in PyFR's order: x fastest, then y, then z. Each is
/// `(i, j, k)` with `x = i / P`, but a pyramid's, whose layer `k` starts `k`
/// half steps in: `x = i / 2P`.
std::vector<PyfrNode> pyfr_std_lattice(int Etype, int P) {
    std::vector<PyfrNode> out;
    out.reserve(pyfr_num_nodes(Etype, P));
    const int layers = pyfr_element(Etype).mDim == 2 ? 0 : P;
    for (int k = 0; k <= layers; ++k) {
        const int m = Etype == kTet || Etype == kPyr ? P - k : P;
        for (int j = 0; j <= m; ++j) {
            const bool slanted = Etype == kTri || Etype == kTet || Etype == kPri;
            for (int i = 0; i <= (slanted ? m - j : m); ++i) {
                if (Etype == kPyr)
                    out.push_back({k + 2 * i, k + 2 * j, k});
                else
                    out.push_back({i, j, k});
            }
        }
    }
    return out;
}

/// The nodes of a `pyramid` or a `pyramid14` as `pyfr_std_lattice` has them.
std::vector<PyfrNode> pyfr_pyramid_lattice(int P) {
    std::vector<PyfrNode> out{
        {0, 0, 0}, {2 * P, 0, 0}, {2 * P, 2 * P, 0}, {0, 2 * P, 0}, {P, P, P}};
    if (P == 1)
        return out;
    constexpr std::array<std::array<std::size_t, 2>, 8> edges{
        {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {1, 4}, {2, 4}, {3, 4}}};
    for (const auto& [a, b] : edges)
        out.push_back({(out[a][0] + out[b][0]) / 2, (out[a][1] + out[b][1]) / 2,
                       (out[a][2] + out[b][2]) / 2});
    out.push_back({2, 2, 0});
    return out;
}

/// The nodes of the cell `pyfr_cell_type` names, in its own order.
std::vector<PyfrNode> pyfr_cell_lattice(int Etype, int P) {
    if (Etype == kPyr)
        return pyfr_pyramid_lattice(P);
    return lagrange::vtk_lattice(pyfr_element(Etype).mShape, P);
}

std::string pyfr_cell_type(int Etype, int P) {
    const PyfrElement& e = pyfr_element(Etype);
    return P == 1 ? e.mLinear : P == 2 ? e.mQuadratic : e.mLagrange;
}

/// Where each node of `rWanted` is in `rIn`.
std::vector<std::size_t> pyfr_find_nodes(const std::vector<PyfrNode>& rIn,
                                         const std::vector<PyfrNode>& rWanted) {
    std::vector<std::size_t> out;
    out.reserve(rWanted.size());
    for (const PyfrNode& n : rWanted)
        out.push_back(static_cast<std::size_t>(std::find(rIn.begin(), rIn.end(), n) - rIn.begin()));
    return out;
}

/// PyFR's corners of an order `P` element, among its nodes.
std::vector<std::size_t> pyfr_std_corners(int Etype, int P) {
    std::vector<PyfrNode> corners = pyfr_std_lattice(Etype, 1);
    for (PyfrNode& c : corners)
        for (int& v : c)
            v *= P;
    return pyfr_find_nodes(pyfr_std_lattice(Etype, P), corners);
}

/// A cell as it is read: node `j` is PyFR's node `mPerm[j]`.
struct PyfrCellOrder {
    std::string mType;
    int mOrder = 1;
    std::vector<std::size_t> mPerm;
};

/// There is no type for a pyramid beyond the second order: its corners are read.
PyfrCellOrder pyfr_cell_order(int Etype, int P) {
    if (Etype == kPyr && P > 2) {
        const auto corners = pyfr_std_corners(Etype, P);
        return {"pyramid", 1, {corners[0], corners[1], corners[3], corners[2], corners[4]}};
    }
    return {pyfr_cell_type(Etype, P), P,
            pyfr_find_nodes(pyfr_std_lattice(Etype, P), pyfr_cell_lattice(Etype, P))};
}

/// The PyFR element of one of this library's cells; `mEtype` is -1 when there is none.
struct PyfrFromCell {
    int mEtype = -1;
    int mOrder = 0;
    std::vector<PyfrNode> mLattice;
};

PyfrFromCell pyfr_from_cell(const std::string& rType, std::size_t N) {
    for (std::size_t t = 0; t < kPyfrNumEtypes; ++t) {
        const int etype = static_cast<int>(t);
        const PyfrElement& e = kPyfrElements[t];
        if (rType == e.mLinear)
            return {etype, 1, pyfr_cell_lattice(etype, 1)};
        if (rType == e.mQuadratic)
            return {etype, 2, pyfr_cell_lattice(etype, 2)};
        if (etype == kPyr)
            continue;
        const int p = pyfr_order(etype, N);
        if (rType == e.mLagrange) {
            if (p == 0)
                throw WriteError("meshio++: pyfr: a " + rType + " of " + std::to_string(N) +
                                 " nodes has no order PyFR reads");
            return {etype, p, pyfr_cell_lattice(etype, p)};
        }
        const std::string_view linear = e.mLinear;
        if (rType.size() > linear.size() && rType.starts_with(linear) &&
            rType.find_first_not_of("0123456789", linear.size()) == std::string::npos && p >= 3)
            return {etype, p, lagrange::gmsh_lattice(e.mShape, p)};
    }
    return {};
}

// --- the polynomials ------------------------------------------------------------------

/// An orthogonal basis of the element's order `P` space, its first member 1, at a
/// point of PyFR's reference element.
std::vector<double> pyfr_basis(int Etype, int P, const PyfrPoint& rX) {
    if (Etype != kPyr)
        return lagrange::basis(pyfr_element(Etype).mShape, P,
                               {(rX[0] + 1.0) / 2.0, (rX[1] + 1.0) / 2.0, (rX[2] + 1.0) / 2.0});
    const double r = rX[2];
    const bool apex = std::fabs(1.0 - r) <= 1e-14;
    const auto pa = lagrange::jacobi(P, 0.0, apex ? 0.0 : 2.0 * rX[0] / (1.0 - r));
    const auto pb = lagrange::jacobi(P, 0.0, apex ? 0.0 : 2.0 * rX[1] / (1.0 - r));
    std::vector<double> out;
    for (int i = 0; i <= P; ++i)
        for (int j = 0; j <= P; ++j) {
            const double f = std::pow((1.0 - r) / 2.0, i + j);
            for (const double c : lagrange::jacobi(P - std::max(i, j), 2.0 * (i + j + 1), r))
                out.push_back(pa[static_cast<std::size_t>(i)] * pb[static_cast<std::size_t>(j)] *
                              f * c);
        }
    return out;
}

/// Lattice nodes as points of PyFR's reference element.
std::vector<PyfrPoint> pyfr_reference(int Etype, int P, const std::vector<PyfrNode>& rLattice) {
    std::vector<PyfrPoint> out;
    out.reserve(rLattice.size());
    const double xy = Etype == kPyr ? 1.0 : 2.0;
    for (const PyfrNode& n : rLattice)
        out.push_back({n[0] * xy / P - 1.0, n[1] * xy / P - 1.0, n[2] * 2.0 / P - 1.0});
    return out;
}

/// What the value at each of `rNodes` counts for in each column of `B`: `(basis, targets)`.
std::vector<double> pyfr_solve(int Etype, int P, const std::vector<PyfrPoint>& rNodes,
                               std::vector<double> B, std::size_t NumTargets) {
    const std::size_t n = rNodes.size();
    std::vector<double> a(n * n);
    for (std::size_t m = 0; m < n; ++m) {
        const auto v = pyfr_basis(Etype, P, rNodes[m]);
        for (std::size_t b = 0; b < n; ++b)
            a[b * n + m] = v[b];
    }
    try {
        return lagrange::interpolation_solve(std::move(a), std::move(B), n, NumTargets);
    } catch (const std::runtime_error&) {
        pyfr_fail(std::string("the '") + pyfr_element(Etype).mName +
                  "' points do not determine a polynomial");
    }
}

/// `(targets, nodes)`: values at `rNodes` to the polynomial's at `rTargets`.
std::vector<double> pyfr_interpolation(int Etype, int P, const std::vector<PyfrPoint>& rNodes,
                                       const std::vector<PyfrPoint>& rTargets) {
    const std::size_t n = rNodes.size();
    std::vector<double> b(n * rTargets.size());
    for (std::size_t t = 0; t < rTargets.size(); ++t) {
        const auto v = pyfr_basis(Etype, P, rTargets[t]);
        for (std::size_t k = 0; k < n; ++k)
            b[k * rTargets.size() + t] = v[k];
    }
    return pyfr_solve(Etype, P, rNodes, std::move(b), rTargets.size());
}

/// The weights of the values at `rNodes` in their polynomial's mean over the
/// reference element: the basis is orthogonal and starts with 1.
std::vector<double> pyfr_mean_weights(int Etype, int P, const std::vector<PyfrPoint>& rNodes) {
    std::vector<double> b(rNodes.size(), 0.0);
    b[0] = 1.0;
    return pyfr_solve(Etype, P, rNodes, std::move(b), 1);
}

/// A name from the file: as it is when that is printable UTF-8.
std::string pyfr_name(std::string_view Text) {
    const bool plain = std::none_of(Text.begin(), Text.end(), [](char c) {
        return static_cast<unsigned char>(c) < 0x20 || c == 0x7f;
    });
    if (plain && detail::utf8_invalid_at(Text) == std::string_view::npos)
        return std::string(Text);
    return detail::drawing_safe(Text);
}

// --- HDF5 -----------------------------------------------------------------------------

/// The text of a scalar string dataset, or nothing.
std::string pyfr_text(hid_t File, const std::string& rName) {
    if (!h5::exists(File, rName))
        return {};
    h5::Hid dset(H5Dopen2(File, rName.c_str(), H5P_DEFAULT), H5Dclose);
    if (!dset.Valid())
        return {};
    h5::Hid dtype(H5Dget_type(dset), H5Tclose);
    h5::Hid space(H5Dget_space(dset), H5Sclose);
    if (!dtype.Valid() || H5Tget_class(dtype) != H5T_STRING ||
        H5Sget_simple_extent_npoints(space) != 1)
        return {};
    h5::verify_chunks(dset, rName);
    std::string out;
    if (H5Tis_variable_str(dtype) > 0) {
        h5::Hid mem(H5Tcopy(H5T_C_S1), H5Tclose);
        H5Tset_size(mem, H5T_VARIABLE);
        H5Tset_cset(mem, H5Tget_cset(dtype));
        char* raw = nullptr;
        if (H5Dread(dset, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, static_cast<void*>(&raw)) < 0 || !raw)
            return {};
        out = raw;
        H5free_memory(raw);
    } else {
        out.assign(H5Tget_size(dtype), '\0');
        if (H5Dread(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()) < 0)
            return {};
        out.resize(std::min(out.find('\0'), out.size()));
    }
    return out;
}

/// A list of fixed-length strings.
std::vector<std::string> pyfr_text_list(hid_t File, const std::string& rName) {
    std::vector<std::string> out;
    if (!h5::exists(File, rName))
        return out;
    h5::Hid dset(H5Dopen2(File, rName.c_str(), H5P_DEFAULT), H5Dclose);
    if (!dset.Valid())
        return out;
    h5::Hid dtype(H5Dget_type(dset), H5Tclose);
    h5::Hid space(H5Dget_space(dset), H5Sclose);
    if (H5Tget_class(dtype) != H5T_STRING || H5Tis_variable_str(dtype) > 0)
        return out;
    const hssize_t n = H5Sget_simple_extent_npoints(space);
    const std::size_t size = H5Tget_size(dtype);
    if (n <= 0 || size == 0)
        return out;
    h5::verify_chunks(dset, rName);
    std::vector<char> raw(static_cast<std::size_t>(n) * size);
    if (H5Dread(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, raw.data()) < 0)
        pyfr_fail("cannot read '" + rName + "'");
    for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i) {
        std::string_view text(raw.data() + i * size, size);
        out.push_back(pyfr_name(text.substr(0, text.find('\0'))));
    }
    return out;
}

/// Whether the members of a compound lie inside it without overlapping, at any
/// depth: HDF5's conversion reads out of bounds on a damaged file's that do not.
bool pyfr_sound_type(hid_t Type) {
    const H5T_class_t kind = H5Tget_class(Type);
    if (kind == H5T_ARRAY) {
        h5::Hid base(H5Tget_super(Type), H5Tclose);
        return base.Valid() && pyfr_sound_type(base);
    }
    if (kind != H5T_COMPOUND)
        return kind == H5T_INTEGER || kind == H5T_FLOAT || kind == H5T_ENUM || kind == H5T_STRING;
    std::vector<std::pair<std::size_t, std::size_t>> spans;
    for (int k = 0; k < H5Tget_nmembers(Type); ++k) {
        const auto index = static_cast<unsigned>(k);
        h5::Hid member(H5Tget_member_type(Type, index), H5Tclose);
        if (!member.Valid() || !pyfr_sound_type(member))
            return false;
        const std::size_t at = H5Tget_member_offset(Type, index);
        spans.emplace_back(at, at + H5Tget_size(member));
    }
    std::sort(spans.begin(), spans.end());
    std::size_t end = 0;
    for (const auto& [a, b] : spans) {
        if (a < end)
            return false;
        end = b;
    }
    return end <= H5Tget_size(Type);
}

/// The type of a compound's member of a class, or an invalid one.
h5::Hid pyfr_member(hid_t Type, const char* pName, H5T_class_t Class) {
    if (H5Tget_class(Type) != H5T_COMPOUND)
        return {};
    const int index = H5Tget_member_index(Type, pName);
    if (index < 0)
        return {};
    h5::Hid member(H5Tget_member_type(Type, static_cast<unsigned>(index)), H5Tclose);
    return H5Tget_class(member) == Class ? std::move(member) : h5::Hid();
}

/// The open dataset `rName`, its type and extent, checked before a raw read.
struct PyfrDataset {
    h5::Hid mSet;
    h5::Hid mType;
    std::vector<hsize_t> mDims;

    PyfrDataset(hid_t Loc, const std::string& rName)
        : mSet(H5Dopen2(Loc, rName.c_str(), H5P_DEFAULT), H5Dclose) {
        if (!mSet.Valid())
            pyfr_fail("cannot open '" + rName + "': it is damaged, or of a newer HDF5 than " +
                      std::to_string(H5_VERS_MAJOR) + "." + std::to_string(H5_VERS_MINOR));
        mType = h5::Hid(H5Dget_type(mSet), H5Tclose);
        if (!mType.Valid() || !pyfr_sound_type(mType))
            pyfr_fail("'" + rName + "' has a damaged type");
        h5::Hid space(H5Dget_space(mSet), H5Sclose);
        const int rank = H5Sget_simple_extent_ndims(space);
        mDims.resize(rank > 0 ? static_cast<std::size_t>(rank) : 0);
        if (rank > 0)
            H5Sget_simple_extent_dims(space, mDims.data(), nullptr);
        h5::verify_chunks(mSet, rName);
    }

    void Read(hid_t MemType, void* pOut, const std::string& rName) const {
        if (H5Dread(mSet, MemType, H5S_ALL, H5S_ALL, H5P_DEFAULT, pOut) < 0)
            pyfr_fail("cannot read '" + rName + "'");
    }
};

/// A compound of `int64` members packed in the order given.
h5::Hid pyfr_int_compound(const std::vector<const char*>& rNames) {
    h5::Hid out(H5Tcreate(H5T_COMPOUND, 8 * rNames.size()), H5Tclose);
    for (std::size_t k = 0; k < rNames.size(); ++k)
        H5Tinsert(out, rNames[k], 8 * k, H5T_NATIVE_INT64);
    return out;
}

/// Whether `Type` is PyFR's `(codec index, element)` pair.
bool pyfr_is_face(hid_t Type) {
    return pyfr_member(Type, "cidx", H5T_INTEGER).Valid() &&
           pyfr_member(Type, "off", H5T_INTEGER).Valid();
}

// --- reading --------------------------------------------------------------------------

/// The elements of one kind: node ids into the points, in PyFR's order.
struct PyfrBlock {
    int mEtype = 0;
    int mPart = 0;
    int mOrder = 1;
    std::size_t mCount = 0;
    std::size_t mNumNodes = 0;
    std::size_t mFirst = 0;
    std::vector<std::int64_t> mNodes;

    PyfrBlock(int Etype, int Part, std::size_t Count, std::size_t NumNodes,
              std::vector<std::int64_t> Nodes)
        : mEtype(Etype),
          mPart(Part),
          mOrder(pyfr_order(Etype, NumNodes)),
          mCount(Count),
          mNumNodes(NumNodes),
          mNodes(std::move(Nodes)) {
        if (mOrder == 0)
            pyfr_fail(std::string("unsupported element '") + pyfr_element(Etype).mName + "' with " +
                      std::to_string(NumNodes) + " nodes");
    }

    std::size_t NumSides() const { return pyfr_element(mEtype).mNumSides; }

    /// The side of an element a PyFR face is, added when the element has it.
    void AddSide(std::int64_t Element, std::int64_t Face, std::vector<std::int64_t>& rOut) const {
        if (Element < 0 || static_cast<std::size_t>(Element) >= mCount || Face < 0 ||
            static_cast<std::size_t>(Face) >= NumSides())
            return;
        rOut.push_back(static_cast<std::int64_t>(mFirst) + Element);
        rOut.push_back(pyfr_element(mEtype).mSides[static_cast<std::size_t>(Face)]);
    }
};

struct PyfrMesh {
    std::vector<double> mPoints;
    std::vector<PyfrBlock> mBlocks;
    std::map<std::string, std::vector<std::int64_t>> mSides;

    void Place() {
        std::size_t first = 0;
        for (PyfrBlock& b : mBlocks) {
            b.mFirst = first;
            first += b.mCount;
        }
    }
};

/// The nodes of the elements `rName`.
PyfrBlock pyfr_read_elements(hid_t File, const std::string& rName, int Etype,
                             std::size_t NumPoints) {
    const PyfrDataset dset(File, rName);
    const h5::Hid array = pyfr_member(dset.mType, "nodes", H5T_ARRAY);
    if (dset.mDims.size() != 1 || !array.Valid() || H5Tget_array_ndims(array) != 1)
        pyfr_fail("'" + rName + "' has no node numbers");
    const auto count = static_cast<std::size_t>(dset.mDims[0]);
    const DType as = DType::Int64;
    const NDArray raw = h5::read_compound_member(File, rName, "nodes", 0, count, &as);
    const std::int64_t* p = raw.As<std::int64_t>();
    std::vector<std::int64_t> nodes(p, p + raw.Size());
    for (const std::int64_t v : nodes)
        if (v < 0 || static_cast<std::size_t>(v) >= NumPoints)
            pyfr_fail("'" + rName + "' names a node past the last one");
    return {Etype, 0, count, raw.Shape()[1], std::move(nodes)};
}

/// The codec index of every face of the elements `rName`.
std::vector<std::int64_t> pyfr_read_faces(hid_t File, const std::string& rName, int Etype) {
    const PyfrDataset dset(File, rName);
    const h5::Hid array = pyfr_member(dset.mType, "faces", H5T_ARRAY);
    const hsize_t sides = pyfr_element(Etype).mNumSides;
    hsize_t extent = 0;
    if (array.Valid() && H5Tget_array_ndims(array) == 1)
        H5Tget_array_dims2(array, &extent);
    h5::Hid face;
    if (extent == sides)
        face = h5::Hid(H5Tget_super(array), H5Tclose);
    if (dset.mDims.size() != 1 || !face.Valid() || !pyfr_is_face(face))
        pyfr_fail("'" + rName + "' does not have its element's faces");
    const h5::Hid inner = pyfr_int_compound({"cidx"});
    const h5::Hid row(H5Tarray_create2(inner, 1, &sides), H5Tclose);
    const h5::Hid mem(H5Tcreate(H5T_COMPOUND, H5Tget_size(row)), H5Tclose);
    H5Tinsert(mem, "faces", 0, row);
    std::vector<std::int64_t> out(static_cast<std::size_t>(dset.mDims[0] * sides));
    if (!out.empty())
        dset.Read(mem, out.data(), rName);
    return out;
}

/// The layout of PyFR 3: nodes, and per element its nodes and neighbours.
PyfrMesh pyfr_read_v3(hid_t File, const std::string& rPath) {
    PyfrMesh out;
    {
        const PyfrDataset dset(File, "nodes");
        const h5::Hid array = pyfr_member(dset.mType, "location", H5T_ARRAY);
        hsize_t ndim = 0;
        if (array.Valid() && H5Tget_array_ndims(array) == 1)
            H5Tget_array_dims2(array, &ndim);
        const h5::Hid base = array.Valid() ? h5::Hid(H5Tget_super(array), H5Tclose) : h5::Hid();
        if (dset.mDims.size() != 1 || (ndim != 2 && ndim != 3) || !base.Valid() ||
            H5Tget_class(base) != H5T_FLOAT)
            pyfr_fail("'nodes' must hold 2 or 3 coordinates");
        const auto n = static_cast<std::size_t>(dset.mDims[0]);
        const auto dim = static_cast<std::size_t>(ndim);
        const DType as = DType::Float64;
        const NDArray raw = h5::read_compound_member(File, "nodes", "location", 0, n, &as);
        const double* x = raw.As<double>();
        out.mPoints.assign(3 * n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            std::copy_n(x + i * dim, dim, out.mPoints.data() + 3 * i);
    }
    const std::vector<std::string> codec = pyfr_text_list(File, "codec");
    if (codec.empty())
        pyfr_fail("no 'codec' in '" + rPath + "'");

    std::vector<std::vector<std::int64_t>> faces;
    for (const std::string& name : codec) {
        const int etype = name.starts_with("eles/") ? pyfr_etype(name.substr(5)) : -1;
        const bool seen = std::any_of(out.mBlocks.begin(), out.mBlocks.end(),
                                      [&](const PyfrBlock& b) { return b.mEtype == etype; });
        if (etype < 0 || seen || !h5::exists(File, name))
            continue;
        out.mBlocks.push_back(pyfr_read_elements(File, name, etype, out.mPoints.size() / 3));
        faces.push_back(pyfr_read_faces(File, name, etype));
    }
    if (out.mBlocks.empty())
        pyfr_fail("no elements in '" + rPath + "'");
    out.Place();

    for (const std::string& name : codec)
        if (name.starts_with("bc/"))
            out.mSides[name.substr(3)];
    for (std::size_t b = 0; b < out.mBlocks.size(); ++b) {
        const PyfrBlock& block = out.mBlocks[b];
        const std::size_t ns = block.NumSides();
        for (std::size_t i = 0; i < faces[b].size(); ++i) {
            const std::int64_t c = faces[b][i];
            if (c < 0 || static_cast<std::size_t>(c) >= codec.size())
                pyfr_fail(std::string("a face of '") + pyfr_element(block.mEtype).mName +
                          "' is not in the codec");
            const std::string& name = codec[static_cast<std::size_t>(c)];
            if (name.starts_with("bc/"))
                block.AddSide(static_cast<std::int64_t>(i / ns), static_cast<std::int64_t>(i % ns),
                              out.mSides[name.substr(3)]);
        }
    }
    if (!h5::exists(File, "periodic"))
        return out;
    const h5::Hid group = h5::open_group(File, "periodic");
    for (const std::string& link : h5::link_names(group)) {
        const std::string name = "periodic/" + link;
        const PyfrDataset dset(group, link);
        if (dset.mDims.size() != 2 || dset.mDims[1] != 2 || !pyfr_is_face(dset.mType))
            pyfr_fail("'" + name + "' is not pairs of faces");
        std::vector<std::int64_t> rows(static_cast<std::size_t>(dset.mDims[0]) * 4);
        if (!rows.empty())
            dset.Read(pyfr_int_compound({"cidx", "off"}), rows.data(), name);
        for (std::size_t end = 0; end < 2; ++end) {
            auto& sides = out.mSides["periodic_" + pyfr_name(link) + (end == 0 ? "_l" : "_r")];
            for (std::size_t i = end; i < rows.size() / 2; i += 2) {
                const std::int64_t c = rows[2 * i];
                if (c < 0 || static_cast<std::size_t>(c) >= codec.size())
                    continue;
                for (const PyfrBlock& b : out.mBlocks)
                    for (std::size_t f = 0; f < b.NumSides(); ++f)
                        if (codec[static_cast<std::size_t>(c)] == std::string("eles/") +
                                                                      pyfr_element(b.mEtype).mName +
                                                                      "/" + std::to_string(f))
                            b.AddSide(rows[2 * i + 1], static_cast<std::int64_t>(f), sides);
            }
        }
    }
    return out;
}

/// `<Prefix><name>_p<n>`, split.
bool pyfr_part_name(const std::string& rLink, std::string_view Prefix, std::string& rName,
                    int& rPart) {
    const std::size_t at = rLink.rfind("_p");
    if (!rLink.starts_with(Prefix) || at == std::string::npos || at <= Prefix.size())
        return false;
    const std::string digits = rLink.substr(at + 2);
    if (digits.empty() || digits.size() > 9 ||
        digits.find_first_not_of("0123456789") != std::string::npos)
        return false;
    rName = rLink.substr(Prefix.size(), at - Prefix.size());
    rPart = std::stoi(digits);
    return true;
}

struct PyfrBconRow {
    std::array<char, 16> mEtype;
    std::int64_t mElement;
    std::int64_t mFace;
};

/// The rows of a boundary of PyFR 1 and 2: element kind, element and face, by position.
std::vector<PyfrBconRow> pyfr_read_bcon(hid_t File, const std::string& rName) {
    const PyfrDataset dset(File, rName);
    if (dset.mDims.size() != 1 || H5Tget_class(dset.mType) != H5T_COMPOUND ||
        H5Tget_nmembers(dset.mType) < 3)
        return {};
    std::vector<PyfrBconRow> rows(static_cast<std::size_t>(dset.mDims[0]));
    const h5::Hid text(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(text, sizeof(PyfrBconRow::mEtype));
    const h5::Hid mem(H5Tcreate(H5T_COMPOUND, sizeof(PyfrBconRow)), H5Tclose);
    const std::array<std::size_t, 3> offsets{offsetof(PyfrBconRow, mEtype),
                                             offsetof(PyfrBconRow, mElement),
                                             offsetof(PyfrBconRow, mFace)};
    for (unsigned k = 0; k < 3; ++k) {
        const h5::Hid member(H5Tget_member_type(dset.mType, k), H5Tclose);
        if (H5Tget_class(member) != (k == 0 ? H5T_STRING : H5T_INTEGER) ||
            H5Tis_variable_str(member) > 0)
            return {};
        char* name = H5Tget_member_name(dset.mType, k);
        const herr_t ok = H5Tinsert(mem, name, offsets[k], k == 0 ? hid_t(text) : H5T_NATIVE_INT64);
        H5free_memory(name);
        if (ok < 0)
            return {};
    }
    if (!rows.empty())
        dset.Read(mem, rows.data(), rName);
    return rows;
}

/// The layout of PyFR 1 and 2: the coordinates of every element's nodes.
PyfrMesh pyfr_read_v1(hid_t File, const std::string& rPath) {
    std::vector<std::tuple<int, int, std::string>> shapes;
    std::vector<std::tuple<std::string, int, std::string>> bcons;
    bool periodic = false;
    for (const std::string& link : h5::link_names(File)) {
        std::string name;
        int part = 0;
        if (pyfr_part_name(link, "spt_", name, part) && pyfr_etype(name) >= 0) {
            shapes.emplace_back(pyfr_etype(name), part, link);
        } else if (pyfr_part_name(link, "bcon_", name, part)) {
            bcons.emplace_back(name, part, link);
        } else if (link.starts_with("con_p")) {
            const h5::Hid dset(H5Dopen2(File, link.c_str(), H5P_DEFAULT), H5Dclose);
            H5O_info_t info;
#if H5_VERSION_GE(1, 12, 0)
            periodic |= dset.Valid() && H5Oget_info3(dset, &info, H5O_INFO_NUM_ATTRS) >= 0 &&
                        info.num_attrs > 0;
#else
            periodic |= dset.Valid() && H5Oget_info(dset, &info) >= 0 && info.num_attrs > 0;
#endif
        }
    }
    if (shapes.empty())
        pyfr_fail("neither 'eles' nor 'spt_<type>_p<n>' in '" + rPath + "'");
    std::sort(shapes.begin(), shapes.end());
    std::sort(bcons.begin(), bcons.end());

    PyfrMesh out;
    struct Hash {
        std::size_t operator()(const PyfrPoint& rP) const noexcept {
            std::size_t h = 0;
            for (const double v : rP)
                h ^= std::hash<double>{}(v) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
            return h;
        }
    };
    std::unordered_map<PyfrPoint, std::int64_t, Hash> ids;
    for (const auto& [etype, part, name] : shapes) {
        const std::vector<std::size_t> shape = h5::dataset_shape(File, name);
        if (shape.size() != 3 || (shape[2] != 2 && shape[2] != 3))
            pyfr_fail("dataset '" + name + "' must have shape (n_spts, n_elems, 2|3)");
        const NDArray raw = h5::read_dataset(File, name);
        if (raw.Dtype() != DType::Float64 && raw.Dtype() != DType::Float32)
            pyfr_fail("dataset '" + name + "' must have shape (n_spts, n_elems, 2|3)");
        const detail::DoubleView x(raw);
        const std::size_t nn = shape[0], ne = shape[1], dim = shape[2];
        std::vector<std::int64_t> nodes(nn * ne);
        for (std::size_t e = 0; e < ne; ++e)
            for (std::size_t s = 0; s < nn; ++s) {
                PyfrPoint p{};
                for (std::size_t c = 0; c < dim; ++c)
                    p[c] = x[(s * ne + e) * dim + c] + 0.0;  // -0.0 is 0.0
                const auto [it, added] =
                    ids.try_emplace(p, static_cast<std::int64_t>(out.mPoints.size() / 3));
                if (added)
                    out.mPoints.insert(out.mPoints.end(), p.begin(), p.end());
                nodes[e * nn + s] = it->second;
            }
        out.mBlocks.emplace_back(etype, part, ne, nn, std::move(nodes));
    }
    out.Place();
    for (const auto& [bc, part, name] : bcons) {
        auto& sides = out.mSides[pyfr_name(bc)];
        for (const PyfrBconRow& row : pyfr_read_bcon(File, name)) {
            const std::string_view text(row.mEtype.data(), row.mEtype.size());
            const int etype = pyfr_etype(text.substr(0, text.find('\0')));
            for (const PyfrBlock& b : out.mBlocks)
                if (b.mEtype == etype && b.mPart == part)
                    b.AddSide(row.mElement, row.mFace, sides);
        }
    }
    if (periodic)
        log::warn("pyfr: the periodic faces of a PyFR 1 or 2 mesh are not read");
    return out;
}

/// The values of one block: `(elements, variables, points)`, the points on PyFR's
/// reference element (PyFR 1 and 2 do not say) and the order of their polynomial.
struct PyfrValues {
    std::vector<double> mValues;
    std::size_t mNumVars = 0;
    std::size_t mNumPoints = 0;
    int mOrder = 0;
    std::vector<PyfrPoint> mPoints;

    bool Any() const { return mNumPoints != 0; }
    const double* Row(std::size_t Element, std::size_t Var) const {
        return mValues.data() + (Element * mNumVars + Var) * mNumPoints;
    }
};

struct PyfrSolution {
    std::vector<std::string> mNames;
    std::vector<double> mTime;
    std::vector<PyfrValues> mBlocks;
};

/// The `rName` floating point dataset of three dimensions, or a failure `rWhy`.
NDArray pyfr_read_values(hid_t Loc, const std::string& rName, const std::string& rWhy) {
    const PyfrDataset dset(Loc, rName);
    if (dset.mDims.size() != 3 || H5Tget_class(dset.mType) != H5T_FLOAT)
        pyfr_fail(rWhy);
    return h5::read_dataset(Loc, rName);
}

PyfrValues pyfr_read_v1_values(hid_t File, const std::string& rPrefix, const PyfrBlock& rBlock) {
    const std::string name =
        rPrefix + "_" + pyfr_element(rBlock.mEtype).mName + "_p" + std::to_string(rBlock.mPart);
    if (!h5::exists(File, name))
        return {};
    const std::string why =
        "solution dataset '" + name + "' shape does not match mesh element count";
    const NDArray raw = pyfr_read_values(File, name, why);
    if (raw.Shape()[2] != rBlock.mCount)
        pyfr_fail(why);
    const std::size_t np = raw.Shape()[0], nv = raw.Shape()[1], ne = raw.Shape()[2];
    const detail::DoubleView x(raw);
    PyfrValues out;
    out.mNumVars = nv;
    out.mNumPoints = np;
    out.mValues.resize(np * nv * ne);
    for (std::size_t p = 0; p < np; ++p)
        for (std::size_t v = 0; v < nv; ++v)
            for (std::size_t e = 0; e < ne; ++e)
                out.mValues[(e * nv + v) * np + p] = x[(p * nv + v) * ne + e];
    return out;
}

/// The `pts` attribute of a solution, `N` points of `Dim` coordinates; empty if it is not.
std::vector<PyfrPoint> pyfr_read_solution_points(hid_t Dset, std::size_t N, std::size_t Dim) {
    if (H5Aexists(Dset, "pts") <= 0)
        return {};
    const h5::Hid attr(H5Aopen(Dset, "pts", H5P_DEFAULT), H5Aclose);
    if (!attr.Valid())
        return {};
    const h5::Hid type(H5Aget_type(attr), H5Tclose);
    const h5::Hid space(H5Aget_space(attr), H5Sclose);
    std::array<hsize_t, 2> dims{};
    if (H5Tget_class(type) != H5T_FLOAT || H5Sget_simple_extent_ndims(space) != 2 ||
        H5Sget_simple_extent_dims(space, dims.data(), nullptr) < 0 || dims[0] != N ||
        dims[1] != Dim)
        return {};
    std::vector<double> raw(N * Dim);
    if (H5Aread(attr, H5T_NATIVE_DOUBLE, raw.data()) < 0)
        return {};
    // Written so that NaN fails.
    if (!std::all_of(raw.begin(), raw.end(), [](double x) { return std::fabs(x) <= 1.0 + 1e-9; }))
        return {};
    std::vector<PyfrPoint> out(N, PyfrPoint{-1.0, -1.0, -1.0});
    for (std::size_t i = 0; i < N; ++i)
        std::copy_n(raw.data() + i * Dim, Dim, out[i].data());
    return out;
}

PyfrValues pyfr_read_v3_values(hid_t File, const std::string& rPrefix, const PyfrBlock& rBlock) {
    if (!h5::exists(File, rPrefix))
        return {};
    const h5::Hid group = h5::open_group(File, rPrefix);
    const PyfrElement& element = pyfr_element(rBlock.mEtype);
    for (int p = kPyfrMaxOrder; p > 0; --p) {
        const std::string name = "p" + std::to_string(p) + "-" + element.mName;
        if (!h5::exists(group, name))
            continue;
        const std::string path = "'" + rPrefix + "/" + name;
        const std::size_t n = pyfr_num_nodes(rBlock.mEtype, p);
        const std::string why =
            path + "' must have shape (n_elems, n_vars, " + std::to_string(n) + ")";
        const NDArray raw = pyfr_read_values(group, name, why);
        if (raw.Shape()[2] != n)
            pyfr_fail(why);
        PyfrValues out;
        out.mNumVars = raw.Shape()[1];
        out.mNumPoints = n;
        out.mOrder = p;
        const h5::Hid dset(H5Dopen2(group, name.c_str(), H5P_DEFAULT), H5Dclose);
        out.mPoints = pyfr_read_solution_points(dset, n, static_cast<std::size_t>(element.mDim));
        if (out.mPoints.empty())
            pyfr_fail(path + "' has no solution points");
        const detail::DoubleView x(raw);
        const std::size_t ne = raw.Shape()[0], stride = out.mNumVars * n;
        std::vector<std::int64_t> where(ne);
        std::iota(where.begin(), where.end(), std::int64_t{0});
        const std::string subset = name + "-idxs";
        if (h5::exists(group, subset)) {  // the elements of a region
            const PyfrDataset ids(group, subset);
            if (ids.mDims.size() != 1 || ids.mDims[0] != ne ||
                H5Tget_class(ids.mType) != H5T_INTEGER)
                pyfr_fail(path + "-idxs' is not its elements");
            if (ne > 0)
                ids.Read(H5T_NATIVE_INT64, where.data(), subset);
            for (const std::int64_t e : where)
                if (e < 0 || static_cast<std::size_t>(e) >= rBlock.mCount)
                    pyfr_fail(path + "-idxs' is not its elements");
        } else if (ne != rBlock.mCount) {
            pyfr_fail(path + "' does not have the mesh's elements");
        }
        out.mValues.assign(rBlock.mCount * stride, std::numeric_limits<double>::quiet_NaN());
        for (std::size_t e = 0; e < ne; ++e)
            for (std::size_t k = 0; k < stride; ++k)
                out.mValues[static_cast<std::size_t>(where[e]) * stride + k] = x[e * stride + k];
        return out;
    }
    return {};
}

std::string pyfr_trim(const std::string& rText) {
    const char* blank = " \t\r\v\f";
    const std::size_t a = rText.find_first_not_of(blank);
    return a == std::string::npos ? "" : rText.substr(a, rText.find_last_not_of(blank) - a + 1);
}

/// The entries of the `stats` of a solution, an INI file.
std::map<std::string, std::string> pyfr_parse_stats(const std::string& rText) {
    std::map<std::string, std::string> out;
    for (std::size_t at = 0; at < rText.size();) {
        const std::size_t end = std::min(rText.find('\n', at), rText.size());
        const std::string line = rText.substr(at, end - at);
        const std::size_t eq = line.find('=');
        if (eq != std::string::npos)
            out.emplace(pyfr_trim(line.substr(0, eq)), pyfr_trim(line.substr(eq + 1)));
        at = end + 1;
    }
    return out;
}

/// The identifier of a mesh, or the one a solution was computed on.
std::string pyfr_uuid(hid_t File) {
    const std::string uuid = pyfr_text(File, "mesh-uuid");
    return uuid.empty() ? pyfr_text(File, "mesh_uuid") : uuid;
}

PyfrSolution pyfr_read_solution(const std::string& rPath, const std::string& rMeshUuid,
                                const std::vector<PyfrBlock>& rBlocks) {
    const h5::Hid file = h5::open_file_read(rPath);
    const std::string uuid = pyfr_uuid(file);
    if (!uuid.empty() && !rMeshUuid.empty() && uuid != rMeshUuid)
        pyfr_fail("'" + rPath + "' is the solution of another mesh");
    PyfrSolution out;
    auto stats = pyfr_parse_stats(pyfr_text(file, "stats"));
    const std::string& fields = stats["fields"];
    for (std::size_t at = 0; at < fields.size();) {
        const std::size_t end = std::min(fields.find(',', at), fields.size());
        std::string name = pyfr_name(pyfr_trim(fields.substr(at, end - at)));
        if (!name.empty())
            out.mNames.push_back(std::move(name));
        at = end + 1;
    }
    const std::string& tcurr = stats["tcurr"];
    const char* last = nullptr;
    const double time = detail::parse_double(tcurr.c_str(), last);
    if (!tcurr.empty() && last == tcurr.c_str() + tcurr.size())
        out.mTime.push_back(time);
    const std::string prefix = stats["prefix"].empty() ? "soln" : stats["prefix"];
    const auto links = h5::link_names(file);
    const bool old = std::any_of(links.begin(), links.end(), [&](const std::string& rLink) {
        return rLink.starts_with(prefix + "_");
    });
    std::size_t num_vars = 0;
    bool any = false;
    for (const PyfrBlock& b : rBlocks) {
        out.mBlocks.push_back(old ? pyfr_read_v1_values(file, prefix, b)
                                  : pyfr_read_v3_values(file, prefix, b));
        num_vars = std::max(num_vars, out.mBlocks.back().mNumVars);
        any = any || out.mBlocks.back().Any();
    }
    if (!any)
        pyfr_fail("no values of this mesh's elements in '" + rPath + "'");
    if (out.mNames.empty())
        for (std::size_t v = 0; v < num_vars; ++v)
            out.mNames.push_back("field_" + std::to_string(v));
    return out;
}

/// The cells on the mesh's own points, and a mean per cell and variable.
void pyfr_add_cells(const PyfrMesh& rIn, const PyfrSolution& rSolution, const ReadOptions& rOptions,
                    Mesh& rMesh) {
    const std::size_t nb = rIn.mBlocks.size();
    std::vector<std::vector<double>> weights(nb);
    for (std::size_t b = 0; b < nb; ++b) {
        const PyfrBlock& block = rIn.mBlocks[b];
        const PyfrCellOrder cell = pyfr_cell_order(block.mEtype, block.mOrder);
        NDArray conn(DType::Int64, {block.mCount, cell.mPerm.size()});
        std::int64_t* p = conn.As<std::int64_t>();
        for (std::size_t e = 0; e < block.mCount; ++e)
            for (const std::size_t n : cell.mPerm)
                *p++ = block.mNodes[e * block.mNumNodes + n];
        rMesh.AddCellBlock(cell.mType, std::move(conn));
        if (rSolution.mBlocks.empty() || !rSolution.mBlocks[b].Any())
            continue;
        const PyfrValues& s = rSolution.mBlocks[b];
        weights[b] = s.mPoints.empty() ? std::vector<double>(
                                             s.mNumPoints, 1.0 / static_cast<double>(s.mNumPoints))
                                       : pyfr_mean_weights(block.mEtype, s.mOrder, s.mPoints);
    }
    for (std::size_t v = 0; v < rSolution.mNames.size(); ++v) {
        if (!rOptions.WantsArray(rSolution.mNames[v]))
            continue;
        std::vector<NDArray> data;
        for (std::size_t b = 0; b < nb; ++b) {
            const PyfrValues& s = rSolution.mBlocks[b];
            NDArray values(DType::Float64, {rIn.mBlocks[b].mCount});
            double* p = values.As<double>();
            for (std::size_t e = 0; e < rIn.mBlocks[b].mCount; ++e)
                p[e] =
                    v < s.mNumVars && s.Any()
                        ? std::inner_product(weights[b].begin(), weights[b].end(), s.Row(e, v), 0.0)
                        : std::numeric_limits<double>::quiet_NaN();
            data.push_back(std::move(values));
        }
        rMesh.AddCellData(rSolution.mNames[v], std::move(data));
    }
}

/// Each element with nodes of its own, enough of them for its solution.
void pyfr_add_split_cells(const PyfrMesh& rIn, const PyfrSolution& rSolution,
                          const ReadOptions& rOptions, Mesh& rMesh) {
    const std::size_t nb = rIn.mBlocks.size();
    std::vector<double> points;
    std::vector<std::pair<std::string, NDArray>> cells;
    std::vector<std::vector<double>> fields(rSolution.mNames.size());
    std::int64_t next = 0;
    for (std::size_t b = 0; b < nb; ++b) {
        const PyfrBlock& block = rIn.mBlocks[b];
        const PyfrValues none;
        const PyfrValues& s = rSolution.mBlocks.empty() ? none : rSolution.mBlocks[b];
        if (s.Any() && s.mPoints.empty())
            pyfr_fail(
                "a solution of PyFR 1 or 2 does not say where its values are, which "
                "discontinuous=True needs");
        int q = std::max({block.mOrder, s.mOrder, 1});
        if (block.mEtype == kPyr)
            q = std::min(q, 2);
        const auto nodes = pyfr_reference(block.mEtype, q, pyfr_cell_lattice(block.mEtype, q));
        const auto shape = pyfr_reference(block.mEtype, block.mOrder,
                                          pyfr_std_lattice(block.mEtype, block.mOrder));
        const auto place = pyfr_interpolation(block.mEtype, block.mOrder, shape, nodes);
        const auto value = s.Any() ? pyfr_interpolation(block.mEtype, s.mOrder, s.mPoints, nodes)
                                   : std::vector<double>();
        NDArray conn(DType::Int64, {block.mCount, nodes.size()});
        std::iota(conn.As<std::int64_t>(), conn.As<std::int64_t>() + conn.Size(), next);
        next += static_cast<std::int64_t>(conn.Size());
        cells.emplace_back(pyfr_cell_type(block.mEtype, q), std::move(conn));
        for (std::size_t e = 0; e < block.mCount; ++e)
            for (std::size_t n = 0; n < nodes.size(); ++n) {
                PyfrPoint x{};
                for (std::size_t m = 0; m < block.mNumNodes; ++m) {
                    const auto id = static_cast<std::size_t>(block.mNodes[e * block.mNumNodes + m]);
                    for (std::size_t c = 0; c < 3; ++c)
                        x[c] += place[n * block.mNumNodes + m] * rIn.mPoints[3 * id + c];
                }
                points.insert(points.end(), x.begin(), x.end());
                for (std::size_t v = 0; v < fields.size(); ++v)
                    fields[v].push_back(
                        v < s.mNumVars && s.Any()
                            ? std::inner_product(s.Row(e, v), s.Row(e, v) + s.mNumPoints,
                                                 value.data() + n * s.mNumPoints, 0.0)
                            : std::numeric_limits<double>::quiet_NaN());
            }
    }
    const auto array = [](const std::vector<double>& rFrom, std::vector<std::size_t> Shape) {
        NDArray out(DType::Float64, std::move(Shape));
        std::copy(rFrom.begin(), rFrom.end(), out.As<double>());
        return out;
    };
    rMesh.AssignPoints(array(points, {points.size() / 3, 3}));
    for (auto& [type, conn] : cells)
        rMesh.AddCellBlock(type, std::move(conn));
    for (std::size_t v = 0; v < fields.size(); ++v)
        if (rOptions.WantsArray(rSolution.mNames[v]))
            rMesh.AddPointData(rSolution.mNames[v], array(fields[v], {fields[v].size()}));
}

}  // namespace

Mesh read_pyfr(const std::string& rPath, const PyfrReadOptions& rPyfrOptions,
               const ReadOptions& rOptions) {
    detail::LibraryLock lock;
    h5::SilenceErrors silence;
    const h5::Hid file = h5::open_file_read(rPath);
    const bool current = h5::exists(file, "eles") && h5::exists(file, "nodes");
    const PyfrMesh in = current ? pyfr_read_v3(file, rPath) : pyfr_read_v1(file, rPath);
    PyfrSolution solution;
    if (!rPyfrOptions.mSolution.empty() && rOptions.WantsAnyData())
        solution = pyfr_read_solution(rPyfrOptions.mSolution, pyfr_uuid(file), in.mBlocks);
    for (const PyfrBlock& b : in.mBlocks)
        if (b.mEtype == kPyr && b.mOrder > 2)
            log::warn("pyfr: pyramids of order {} are read as the straight ones of their corners",
                      b.mOrder);

    Mesh mesh;
    if (rPyfrOptions.mDiscontinuous) {
        pyfr_add_split_cells(in, solution, rOptions, mesh);
    } else {
        NDArray points(DType::Float64, {in.mPoints.size() / 3, 3});
        std::copy(in.mPoints.begin(), in.mPoints.end(), points.As<double>());
        mesh.AssignPoints(std::move(points));
        pyfr_add_cells(in, solution, rOptions, mesh);
    }
    if (!solution.mTime.empty()) {
        NDArray time(DType::Float64, {1});
        time.As<double>()[0] = solution.mTime[0];
        mesh.AddFieldData("meshio:time", std::move(time));
    }
    for (const auto& [name, sides] : in.mSides) {
        NDArray entries(DType::Int64, {sides.size() / 2, 2});
        std::copy(sides.begin(), sides.end(), entries.As<std::int64_t>());
        mesh.AddRegion(Region(name, RegionKind::Side, std::move(entries)));
    }
    return mesh;
}

// --- writing --------------------------------------------------------------------------

namespace {

/// The elements of one kind as they are written, their nodes in PyFR's order.
struct PyfrEles {
    int mEtype = 0;
    int mOrder = 1;
    std::size_t mNumNodes = 0;
    std::size_t mFirst = 0;
    std::vector<std::int64_t> mNodes;

    std::size_t Count() const { return mNodes.size() / mNumNodes; }
};

/// What is written, and where each cell of the mesh went: -1 for those of a
/// lower dimension.
struct PyfrOut {
    std::vector<PyfrEles> mEles;
    std::vector<std::int64_t> mWhere;
    bool mSolid = false;
};

PyfrOut pyfr_collect(const Mesh& rMesh) {
    PyfrOut out;
    std::vector<PyfrFromCell> known;
    bool any = false;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const std::string type(cells.Type());
        known.push_back(pyfr_from_cell(type, cells.IsRagged() ? 0 : cells.NodesPerCell()));
        const int etype = known.back().mEtype;
        if (etype < 0 && type != "vertex" && !type.starts_with("line"))
            throw WriteError("meshio++: pyfr: unsupported cell type '" + type +
                             "' (PyFR has complete triangles, quads, tetrahedra, pyramids, wedges "
                             "and hexahedra)");
        any = any || etype >= 0;
        out.mSolid = out.mSolid || (etype >= 0 && pyfr_element(etype).mDim == 3);
    }
    if (!any)
        throw WriteError("meshio++: pyfr: the mesh has no cells PyFR can hold");
    // Element of the kind, then its place among them; the kinds are placed after.
    std::vector<std::pair<std::size_t, std::int64_t>> at;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cells = rMesh.Cells(b);
        const PyfrFromCell& from = known[b];
        if (from.mEtype < 0 || out.mSolid != (pyfr_element(from.mEtype).mDim == 3)) {
            at.resize(at.size() + cells.NumCells(), {0, -1});
            continue;
        }
        auto e = std::find_if(out.mEles.begin(), out.mEles.end(),
                              [&](const PyfrEles& rE) { return rE.mEtype == from.mEtype; });
        if (e == out.mEles.end())
            e = out.mEles.insert(e,
                                 PyfrEles{from.mEtype, from.mOrder, from.mLattice.size(), 0, {}});
        if (e->mOrder != from.mOrder)
            throw WriteError(std::string("meshio++: pyfr: the ") +
                             pyfr_element(from.mEtype).mLinear + " cells have orders " +
                             std::to_string(e->mOrder) + " and " + std::to_string(from.mOrder) +
                             ", and PyFR's all have one");
        const auto perm =
            pyfr_find_nodes(from.mLattice, pyfr_std_lattice(from.mEtype, from.mOrder));
        const detail::Int64View conn(cells.Conn());
        const std::size_t nn = cells.NodesPerCell();
        for (std::size_t c = 0; c < cells.NumCells(); ++c) {
            at.emplace_back(static_cast<std::size_t>(e - out.mEles.begin()),
                            static_cast<std::int64_t>(e->Count()));
            for (const std::size_t n : perm)
                e->mNodes.push_back(conn[c * nn + n]);
        }
    }
    std::size_t first = 0;
    for (PyfrEles& e : out.mEles) {
        e.mFirst = first;
        first += e.Count();
    }
    out.mWhere.reserve(at.size());
    for (const auto& [e, i] : at)
        out.mWhere.push_back(i < 0 ? -1 : static_cast<std::int64_t>(out.mEles[e].mFirst) + i);
    return out;
}

/// Whether each element is the one of its corners.
std::vector<char> pyfr_straight(const PyfrEles& rE, const std::vector<double>& rXyz) {
    std::vector<char> out(rE.Count(), 1);
    if (rE.mOrder == 1)
        return out;
    const auto corners = pyfr_std_corners(rE.mEtype, rE.mOrder);
    const auto shape = pyfr_reference(rE.mEtype, 1, pyfr_std_lattice(rE.mEtype, 1));
    const auto nodes = pyfr_reference(rE.mEtype, rE.mOrder, pyfr_std_lattice(rE.mEtype, rE.mOrder));
    const auto m = pyfr_interpolation(rE.mEtype, 1, shape, nodes);
    const std::size_t nc = corners.size();
    for (std::size_t e = 0; e < out.size(); ++e) {
        const std::int64_t* ids = rE.mNodes.data() + e * rE.mNumNodes;
        double off = 0.0, size = 0.0;
        for (std::size_t c = 0; c < 3; ++c) {
            double low = std::numeric_limits<double>::infinity(), high = -low;
            for (std::size_t n = 0; n < rE.mNumNodes; ++n) {
                const double x = rXyz[3 * static_cast<std::size_t>(ids[n]) + c];
                double straight = 0.0;
                for (std::size_t k = 0; k < nc; ++k)
                    straight +=
                        m[n * nc + k] * rXyz[3 * static_cast<std::size_t>(ids[corners[k]]) + c];
                off = std::max(off, std::fabs(straight - x));
                low = std::min(low, x);
                high = std::max(high, x);
            }
            size = std::max(size, high - low);
        }
        out[e] = off <= 1e-10 * size ? 1 : 0;
    }
    return out;
}

/// Sort `[Begin, End)` of `rIds` by the coordinates of `rX`, those within `Tol` being equal.
void pyfr_fuzzy_sort(const std::vector<PyfrPoint>& rX, double Tol, std::vector<std::size_t>& rIds,
                     std::size_t Begin, std::size_t End, std::size_t Dim) {
    const auto first = rIds.begin() + static_cast<std::ptrdiff_t>(Begin);
    std::stable_sort(first, rIds.begin() + static_cast<std::ptrdiff_t>(End),
                     [&](std::size_t A, std::size_t B) { return rX[A][Dim] < rX[B][Dim]; });
    if (Dim == 2)
        return;
    for (std::size_t a = Begin; a < End;) {
        std::size_t b = a + 1;
        while (b < End && rX[rIds[b]][Dim] - rX[rIds[b - 1]][Dim] <= Tol)
            ++b;
        pyfr_fuzzy_sort(rX, Tol, rIds, a, b, Dim + 1);
        a = b;
    }
}

/// The member of `Right` that is each of `Left`'s moved by one translation, or nothing.
std::vector<std::size_t> pyfr_pair(std::vector<PyfrPoint> Left,
                                   const std::vector<PyfrPoint>& rRight) {
    const std::size_t n = Left.size();
    if (n != rRight.size() || n == 0)
        return {};
    PyfrPoint shift{};
    double size = 0.0;
    for (std::size_t c = 0; c < 3; ++c) {
        double low = Left[0][c], high = low;
        for (std::size_t i = 0; i < n; ++i) {
            shift[c] += (rRight[i][c] - Left[i][c]) / static_cast<double>(n);
            low = std::min({low, Left[i][c], rRight[i][c]});
            high = std::max({high, Left[i][c], rRight[i][c]});
        }
        size = std::max(size, high - low);
    }
    const double tol = 1e-6 * size;
    for (PyfrPoint& p : Left)
        for (std::size_t c = 0; c < 3; ++c)
            p[c] += shift[c];
    std::vector<std::size_t> a(n), b(n), out(n);
    std::iota(a.begin(), a.end(), std::size_t{0});
    std::iota(b.begin(), b.end(), std::size_t{0});
    pyfr_fuzzy_sort(Left, tol, a, 0, n, 0);
    pyfr_fuzzy_sort(rRight, tol, b, 0, n, 0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t c = 0; c < 3; ++c)
            if (!(std::fabs(Left[a[i]][c] - rRight[b[i]][c]) <= tol))
                return {};
        out[a[i]] = b[i];
    }
    return out;
}

/// The boundaries of the mesh by name, in the order they are named.
struct PyfrBoundaries {
    std::vector<std::pair<std::string, std::vector<PyfrSide>>> mNamed;
    std::map<PyfrSide, std::size_t> mClaims;
    std::size_t mTwice = 0;

    std::size_t Find(const std::string& rName) const {
        return static_cast<std::size_t>(
            std::find_if(mNamed.begin(), mNamed.end(),
                         [&](const auto& rN) { return rN.first == rName; }) -
            mNamed.begin());
    }
    std::size_t Name(const std::string& rName) {
        const std::size_t at = Find(rName);
        if (at == mNamed.size())
            mNamed.emplace_back(rName, std::vector<PyfrSide>());
        return at;
    }
    void Claim(const std::string& rName, const PyfrSide& rSide) {
        const std::size_t at = Name(rName);
        const auto [it, added] = mClaims.try_emplace(rSide, at);
        if (added)
            mNamed[at].second.push_back(rSide);
        else if (it->second != at)
            ++mTwice;
    }
};

/// The number of corners of a cell that can be a side of the ones written, or 0.
std::size_t pyfr_side_corners(const std::string& rType, bool Solid) {
    if (!Solid)
        return rType.starts_with("line") || rType == "VTK_LAGRANGE_CURVE" ? 2 : 0;
    if (rType.starts_with("triangle") || rType == "VTK_LAGRANGE_TRIANGLE")
        return 3;
    return rType.starts_with("quad") || rType == "VTK_LAGRANGE_QUADRILATERAL" ? 4 : 0;
}

/// Name the sides of the written elements by the mesh's regions: those of sides, and
/// those of cells of a lower dimension that lie on them.
PyfrBoundaries pyfr_name_sides(const Mesh& rMesh, const PyfrOut& rOut,
                               const detail::FacetIndex& rIndex,
                               const std::map<PyfrSide, char>& rOuter) {
    PyfrBoundaries out;
    std::size_t ignored = 0;
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& region = rMesh.Region(r);
        if (region.mKind != RegionKind::Side)
            continue;
        out.Name(region.mName);
        const std::int64_t* p = region.mEntries.As<std::int64_t>();
        for (std::size_t i = 0; i + 1 < region.mEntries.Size(); i += 2) {
            const bool cell = p[i] >= 0 && static_cast<std::size_t>(p[i]) < rOut.mWhere.size();
            const PyfrSide side{cell ? rOut.mWhere[static_cast<std::size_t>(p[i])] : -1, p[i + 1]};
            if (rOuter.count(side) != 0)
                out.Claim(region.mName, side);
            else
                ++ignored;
        }
    }
    // Where each block starts, for the cells of a lower dimension.
    std::vector<std::size_t> starts{0};
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b)
        starts.push_back(starts.back() + rMesh.Cells(b).NumCells());
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& region = rMesh.Region(r);
        if (region.mKind != RegionKind::Cell)
            continue;
        const std::int64_t* p = region.mEntries.As<std::int64_t>();
        for (std::size_t i = 0; i < region.mEntries.Size(); ++i) {
            if (p[i] < 0 || static_cast<std::size_t>(p[i]) >= rOut.mWhere.size() ||
                rOut.mWhere[static_cast<std::size_t>(p[i])] >= 0)
                continue;
            const auto cell = static_cast<std::size_t>(p[i]);
            const std::size_t b = static_cast<std::size_t>(
                std::upper_bound(starts.begin(), starts.end(), cell) - starts.begin() - 1);
            const auto cells = rMesh.Cells(b);
            const std::size_t n = pyfr_side_corners(std::string(cells.Type()), rOut.mSolid);
            std::array<std::int64_t, 4> corners{};
            if (n != 0) {
                const detail::Int64View conn(cells.Conn());
                const std::size_t row = (cell - starts[b]) * cells.NodesPerCell();
                for (std::size_t k = 0; k < n; ++k)
                    corners[k] = conn[row + k];
            }
            const detail::FacetHit* hit = n == 0 ? nullptr : rIndex.Find(corners.data(), n);
            if (hit != nullptr && hit->mCount == 1)
                out.Claim(region.mName, {hit->mFirst.mCell, hit->mFirst.mFacet});
        }
    }
    if (ignored != 0)
        log::warn("pyfr: {} region sides are not on the boundary", ignored);
    if (out.mTwice != 0)
        log::warn("pyfr: {} sides are in two regions, and stay in the first", out.mTwice);
    std::vector<PyfrSide> unnamed;
    for (const auto& [side, one] : rOuter)
        if (out.mClaims.count(side) == 0)
            unnamed.push_back(side);
    if (!unnamed.empty()) {
        log::warn("pyfr: {} boundary sides are in no region: they are the boundary '{}'",
                  unnamed.size(), kPyfrUnnamed);
        for (const PyfrSide& side : unnamed)
            out.Claim(kPyfrUnnamed, side);
    }
    return out;
}

/// A packed record as numpy lays it out, and as the file holds it.
void pyfr_put(std::vector<unsigned char>& rOut, const void* pValue, std::size_t Size) {
    const auto* p = static_cast<const unsigned char*>(pValue);
    rOut.insert(rOut.end(), p, p + Size);
}

void pyfr_write_raw(hid_t Loc, const std::string& rName, hid_t Type,
                    const std::vector<hsize_t>& rDims, const void* pData) {
    const h5::Hid space(
        rDims.empty() ? H5Screate(H5S_SCALAR)
                      : H5Screate_simple(static_cast<int>(rDims.size()), rDims.data(), nullptr),
        H5Sclose);
    const h5::Hid dset(
        H5Dcreate2(Loc, rName.c_str(), Type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
        H5Dclose);
    if (!dset.Valid() || H5Dwrite(dset, Type, H5S_ALL, H5S_ALL, H5P_DEFAULT, pData) < 0)
        throw WriteError("meshio++: pyfr: cannot write '" + rName + "'");
}

void pyfr_write_attribute(hid_t Loc, const std::string& rDataset, const char* pName, hid_t Type,
                          const std::array<hsize_t, 2>& rDims, const void* pData) {
    const h5::Hid dset(H5Dopen2(Loc, rDataset.c_str(), H5P_DEFAULT), H5Dclose);
    const h5::Hid space(H5Screate_simple(2, rDims.data(), nullptr), H5Sclose);
    const h5::Hid attr(H5Acreate2(dset, pName, Type, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    if (!attr.Valid() || H5Awrite(attr, Type, pData) < 0)
        throw WriteError("meshio++: pyfr: cannot write '" + rDataset + "'");
}

/// Fixed-length strings, or one of them.
void pyfr_write_text(hid_t Loc, const std::string& rName, const std::vector<std::string>& rText,
                     bool Scalar) {
    std::size_t size = 1;
    for (const std::string& t : rText)
        size = std::max(size, t.size());
    std::string raw;
    for (const std::string& t : rText)
        raw += t + std::string(size - t.size(), '\0');
    const h5::Hid type(H5Tcopy(H5T_C_S1), H5Tclose);
    H5Tset_size(type, size);
    H5Tset_strpad(type, H5T_STR_NULLPAD);
    pyfr_write_raw(Loc, rName, type,
                   Scalar ? std::vector<hsize_t>() : std::vector<hsize_t>{rText.size()},
                   raw.data());
}

h5::Hid pyfr_face_type() {
    h5::Hid out(H5Tcreate(H5T_COMPOUND, 10), H5Tclose);
    H5Tinsert(out, "cidx", 0, H5T_STD_I16LE);
    H5Tinsert(out, "off", 2, H5T_STD_I64LE);
    return out;
}

/// The type h5py gives numpy's booleans.
h5::Hid pyfr_bool_type() {
    h5::Hid out(H5Tenum_create(H5T_STD_I8LE), H5Tclose);
    for (const auto& [name, value] : {std::pair{"FALSE", 0}, std::pair{"TRUE", 1}}) {
        const auto v = static_cast<std::int8_t>(value);
        H5Tenum_insert(out, name, &v);
    }
    return out;
}

std::uint32_t pyfr_crc(const void* pData, std::size_t Size, std::uint32_t Crc = 0) {
    return detail::png_crc32(Crc, static_cast<const unsigned char*>(pData), Size);
}

/// A mesh's own identifier, which PyFR copies into its solutions.
std::string pyfr_make_uuid(const std::vector<double>& rLocation,
                           const std::vector<std::vector<unsigned char>>& rTables,
                           const std::vector<std::string>& rCodec) {
    std::array<std::uint32_t, 4> crc{};
    crc[0] = pyfr_crc(rLocation.data(), rLocation.size() * sizeof(double));
    for (const auto& table : rTables)
        crc[1] = pyfr_crc(table.data(), table.size(), crc[1]);
    std::string names;
    for (const std::string& c : rCodec)
        names += (names.empty() ? "" : "\n") + c;
    crc[2] = pyfr_crc(names.data(), names.size());
    crc[3] = pyfr_crc(crc.data(), 3 * sizeof(std::uint32_t));
    std::string out;
    for (const std::uint32_t c : crc)
        for (int shift = 28; shift >= 0; shift -= 4) {
            if (out.size() == 8 || out.size() == 13 || out.size() == 18 || out.size() == 23)
                out += '-';
            out += "0123456789abcdef"[(c >> shift) & 0xFU];
        }
    return out;
}

}  // namespace

void write_pyfr(const std::string& rPath, const Mesh& rMesh) {
    detail::LibraryLock lock;
    const PyfrOut out = pyfr_collect(rMesh);
    const std::size_t ndim = out.mSolid ? 3 : 2;
    const std::size_t np = rMesh.NumPoints(), pdim = rMesh.PointDim();
    if (pdim < ndim)
        throw WriteError("meshio++: pyfr: solid cells need three coordinates");
    std::vector<double> xyz(3 * np, 0.0), location(ndim * np);
    {
        const detail::DoubleView x(rMesh.Points());
        for (std::size_t i = 0; i < np; ++i) {
            if (ndim == 2 && pdim > 2 && x[i * pdim + 2] != 0.0)
                throw WriteError("meshio++: pyfr: a 2-D mesh must lie in the plane z = 0");
            for (std::size_t c = 0; c < ndim; ++c)
                xyz[3 * i + c] = location[ndim * i + c] = x[i * pdim + c];
        }
    }

    // The elements by their corners, which is all their faces need.
    Mesh skeleton;
    {
        NDArray points(DType::Float64, {np, 3});
        std::copy(xyz.begin(), xyz.end(), points.As<double>());
        skeleton.AssignPoints(std::move(points));
    }
    std::vector<std::string> codec;
    std::vector<std::size_t> base;
    for (const PyfrEles& e : out.mEles) {
        const PyfrElement& element = pyfr_element(e.mEtype);
        const auto corners = pyfr_std_corners(e.mEtype, e.mOrder);
        const auto perm = pyfr_cell_order(e.mEtype, 1).mPerm;
        NDArray conn(DType::Int64, {e.Count(), corners.size()});
        std::int64_t* p = conn.As<std::int64_t>();
        for (std::size_t i = 0; i < e.Count(); ++i)
            for (const std::size_t c : perm)
                *p++ = e.mNodes[i * e.mNumNodes + corners[c]];
        skeleton.AddCellBlock(element.mLinear, std::move(conn));
        const std::string name = std::string("eles/") + element.mName;
        codec.push_back(name);
        base.push_back(codec.size());
        for (std::size_t k = 0; k < element.mNumSides; ++k)
            codec.push_back(name + "/" + std::to_string(k));
    }

    // The side each one meets, and those that meet none.
    const detail::FacetIndex index(skeleton);
    std::map<PyfrSide, PyfrSide> inner;
    std::map<PyfrSide, char> outer;
    const auto centre = [&](const PyfrSide& rSide) {
        CellType type{};
        std::vector<std::int64_t> nodes;
        detail::facet_nodes(skeleton, rSide.first, rSide.second, type, nodes);
        PyfrPoint x{};
        for (const std::int64_t n : nodes)
            for (std::size_t c = 0; c < 3; ++c)
                x[c] +=
                    xyz[3 * static_cast<std::size_t>(n) + c] / static_cast<double>(nodes.size());
        return x;
    };
    for (const PyfrEles& e : out.mEles)
        for (std::size_t i = 0; i < e.Count(); ++i)
            for (std::size_t k = 0; k < pyfr_element(e.mEtype).mNumSides; ++k) {
                const PyfrSide side{static_cast<std::int64_t>(e.mFirst + i),
                                    static_cast<std::int64_t>(k)};
                CellType type{};
                std::vector<std::int64_t> nodes;
                detail::facet_nodes(skeleton, side.first, side.second, type, nodes);
                const detail::FacetHit* hit = index.Find(nodes.data(), nodes.size());
                if (hit == nullptr || hit->mCount > 2)
                    throw WriteError("meshio++: pyfr: more than two cells share a side");
                const PyfrSide a{hit->mFirst.mCell, hit->mFirst.mFacet};
                if (hit->mCount == 1)
                    outer.emplace(side, 1);
                else
                    inner.emplace(
                        side, a == side ? PyfrSide{hit->mSecond.mCell, hit->mSecond.mFacet} : a);
            }
    PyfrBoundaries bounds = pyfr_name_sides(rMesh, out, index, outer);

    std::vector<std::pair<std::string, std::vector<std::pair<PyfrSide, PyfrSide>>>> periodic;
    std::vector<char> is_periodic(bounds.mNamed.size(), 0);
    for (std::size_t l = 0; l < bounds.mNamed.size(); ++l) {
        const std::string& name = bounds.mNamed[l].first;
        if (name.size() < 12 || !name.starts_with("periodic_") || !name.ends_with("_l"))
            continue;
        const std::string other = name.substr(0, name.size() - 1) + "r";
        const std::size_t r = bounds.Find(other);
        if (r == bounds.mNamed.size())
            continue;
        const auto& left = bounds.mNamed[l].second;
        const auto& right = bounds.mNamed[r].second;
        std::vector<PyfrPoint> a, b;
        std::transform(left.begin(), left.end(), std::back_inserter(a), centre);
        std::transform(right.begin(), right.end(), std::back_inserter(b), centre);
        const auto pairs = pyfr_pair(std::move(a), b);
        if (pairs.empty()) {
            log::warn("pyfr: '{}' and '{}' are not one side moved: they are written as boundaries",
                      name, other);
            continue;
        }
        is_periodic[l] = is_periodic[r] = 1;
        periodic.emplace_back(name.substr(9, name.size() - 11),
                              std::vector<std::pair<PyfrSide, PyfrSide>>());
        for (std::size_t i = 0; i < left.size(); ++i) {
            periodic.back().second.emplace_back(left[i], right[pairs[i]]);
            inner[left[i]] = right[pairs[i]];
            inner[right[pairs[i]]] = left[i];
        }
    }
    std::vector<std::size_t> boundary(bounds.mNamed.size(), 0);
    for (std::size_t n = 0; n < bounds.mNamed.size(); ++n) {
        if (is_periodic[n] != 0)
            continue;
        boundary[n] = codec.size();
        codec.push_back("bc/" + bounds.mNamed[n].first);
    }
    if (codec.size() > static_cast<std::size_t>(std::numeric_limits<std::int16_t>::max()))
        throw WriteError("meshio++: pyfr: too many boundaries");

    const auto put_face = [&](std::vector<unsigned char>& rOut, std::size_t Codec,
                              std::int64_t Offset) {
        const auto c = static_cast<std::int16_t>(Codec);
        pyfr_put(rOut, &c, sizeof(c));
        pyfr_put(rOut, &Offset, sizeof(Offset));
    };
    const auto put_side = [&](std::vector<unsigned char>& rOut, const PyfrSide& rSide) {
        std::size_t e = out.mEles.size() - 1;
        while (static_cast<std::size_t>(rSide.first) < out.mEles[e].mFirst)
            --e;
        const auto& sides = pyfr_element(out.mEles[e].mEtype).mSides;
        const auto face = std::find(sides.begin(), sides.end(), static_cast<int>(rSide.second));
        put_face(rOut, base[e] + static_cast<std::size_t>(face - sides.begin()),
                 rSide.first - static_cast<std::int64_t>(out.mEles[e].mFirst));
    };
    std::vector<std::vector<unsigned char>> tables;
    std::vector<std::vector<char>> straight;
    std::vector<std::uint16_t> valency(np, 0);
    for (const PyfrEles& e : out.mEles) {
        const PyfrElement& element = pyfr_element(e.mEtype);
        straight.push_back(pyfr_straight(e, xyz));
        std::vector<unsigned char> table;
        for (std::size_t i = 0; i < e.Count(); ++i) {
            pyfr_put(table, e.mNodes.data() + i * e.mNumNodes, 8 * e.mNumNodes);
            table.push_back(straight.back()[i] != 0 ? 0 : 1);
            for (std::size_t k = 0; k < element.mNumSides; ++k) {
                const PyfrSide side{static_cast<std::int64_t>(e.mFirst + i), element.mSides[k]};
                const auto it = inner.find(side);
                if (it != inner.end())
                    put_side(table, it->second);
                else
                    put_face(table, boundary[bounds.mClaims.at(side)], -1);
            }
        }
        tables.push_back(std::move(table));
        for (const std::int64_t n : e.mNodes)
            ++valency[static_cast<std::size_t>(n)];
    }

    h5::Hid file = h5::create_file(rPath);
    pyfr_write_text(file, "codec", codec, false);
    pyfr_write_text(file, "creator", {kPyfrCreator}, true);
    pyfr_write_text(file, "mesh-uuid", {pyfr_make_uuid(location, tables, codec)}, true);
    const std::int64_t version = 1;
    pyfr_write_raw(file, "version", H5T_STD_I64LE, {}, &version);
    {
        const hsize_t dim = ndim;
        const h5::Hid array(H5Tarray_create2(H5T_IEEE_F64LE, 1, &dim), H5Tclose);
        const h5::Hid type(H5Tcreate(H5T_COMPOUND, 8 * ndim + 2), H5Tclose);
        H5Tinsert(type, "location", 0, array);
        H5Tinsert(type, "valency", 8 * ndim, H5T_STD_U16LE);
        std::vector<unsigned char> rows;
        rows.reserve(np * (8 * ndim + 2));
        for (std::size_t i = 0; i < np; ++i) {
            pyfr_put(rows, location.data() + i * ndim, 8 * ndim);
            pyfr_put(rows, &valency[i], 2);
        }
        pyfr_write_raw(file, "nodes", type, {np}, rows.data());
    }
    const h5::Hid face = pyfr_face_type();
    const h5::Hid flag = pyfr_bool_type();
    const h5::Hid eles = h5::create_group(file, "eles");
    // PyFR's partitions list the kinds by name, the curved elements of each first.
    std::map<std::string, std::size_t> by_name;
    for (std::size_t k = 0; k < out.mEles.size(); ++k)
        by_name[pyfr_element(out.mEles[k].mEtype).mName] = k;
    std::vector<std::int64_t> parts, regions{0};
    for (const auto& [name, k] : by_name) {
        const PyfrEles& e = out.mEles[k];
        const PyfrElement& element = pyfr_element(e.mEtype);
        const hsize_t nn = e.mNumNodes, ns = element.mNumSides;
        const h5::Hid nodes(H5Tarray_create2(H5T_STD_I64LE, 1, &nn), H5Tclose);
        const h5::Hid faces(H5Tarray_create2(face, 1, &ns), H5Tclose);
        const h5::Hid type(H5Tcreate(H5T_COMPOUND, 8 * e.mNumNodes + 1 + 10 * element.mNumSides),
                           H5Tclose);
        H5Tinsert(type, "nodes", 0, nodes);
        H5Tinsert(type, "curved", 8 * e.mNumNodes, flag);
        H5Tinsert(type, "faces", 8 * e.mNumNodes + 1, faces);
        pyfr_write_raw(eles, name, type, {e.Count()}, tables[k].data());
        const auto dim = static_cast<std::size_t>(element.mDim);
        std::vector<double> points;
        for (const PyfrPoint& x :
             pyfr_reference(e.mEtype, e.mOrder, pyfr_std_lattice(e.mEtype, e.mOrder)))
            points.insert(points.end(), x.begin(), x.begin() + static_cast<std::ptrdiff_t>(dim));
        pyfr_write_attribute(eles, name, "pts", H5T_IEEE_F64LE, {nn, dim}, points.data());
        for (const char want : {0, 1})
            for (std::size_t i = 0; i < e.Count(); ++i)
                if (straight[k][i] == want)
                    parts.push_back(static_cast<std::int64_t>(i));
        regions.push_back(static_cast<std::int64_t>(parts.size()));
    }
    if (!periodic.empty()) {
        const h5::Hid group = h5::create_group(file, "periodic");
        for (const auto& [name, pairs] : periodic) {
            std::vector<unsigned char> rows;
            for (const auto& [a, b] : pairs) {
                put_side(rows, a);
                put_side(rows, b);
            }
            pyfr_write_raw(group, name, face, {pairs.size(), 2}, rows.data());
        }
    }
    const h5::Hid partitionings = h5::create_group(file, "partitionings");
    const h5::Hid one = h5::create_group(partitionings, "1");
    pyfr_write_raw(one, "eles", H5T_STD_I64LE, {parts.size()}, parts.data());
    pyfr_write_attribute(one, "eles", "regions", H5T_STD_I64LE, {1, regions.size()},
                         regions.data());
    h5::flush_file(file);
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
