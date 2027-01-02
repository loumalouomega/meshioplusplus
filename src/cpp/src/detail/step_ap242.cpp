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

// The kernel-free reader of tessellated STEP files: see detail/step_ap242.hpp.

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/length_unit.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "exact_weld.hpp"
#include "math_utils.hpp"
#include "read_limits.hpp"
#include "step_ap242.hpp"
#include "surface_outward.hpp"
#include "union_find.hpp"

namespace meshioplusplus::detail {

namespace {

[[noreturn]] void ap242_fail(const std::string& rWhat) {
    throw ReadError("meshio++: step: " + rWhat);
}

std::string ap242_ref(std::int64_t Id) {
    return "#" + std::to_string(Id);
}

/// How deep items, units and assemblies may nest.
constexpr int kAp242MaxDepth = 256;

/// A kind of triangulated face: its keyword, and what its parameters are.
struct Ap242FaceKind {
    std::string_view mKeyword;
    bool mLink;    ///< it names the B-rep face it lies on
    bool mStrips;  ///< strips and fans instead of triangles
};

constexpr std::array<Ap242FaceKind, 4> kAp242Faces{{
    {"TRIANGULATED_FACE", true, false},
    {"COMPLEX_TRIANGULATED_FACE", true, true},
    {"TRIANGULATED_SURFACE_SET", false, false},
    {"COMPLEX_TRIANGULATED_SURFACE_SET", false, true},
}};

const Ap242FaceKind* ap242_face_kind(std::string_view Keyword) {
    for (const auto& r_kind : kAp242Faces)
        if (r_kind.mKeyword == Keyword)
            return &r_kind;
    return nullptr;
}

/// A rigid placement: `p -> R p + t`, the rotation row by row.
struct Ap242Frame {
    std::array<double, 9> mR{1, 0, 0, 0, 1, 0, 0, 0, 1};
    std::array<double, 3> mT{0, 0, 0};

    std::array<double, 3> Apply(const double* pP) const {
        std::array<double, 3> out{};
        for (std::size_t i = 0; i < 3; ++i)
            out[i] = mR[3 * i] * pP[0] + mR[3 * i + 1] * pP[1] + mR[3 * i + 2] * pP[2] + mT[i];
        return out;
    }
    /// This placement after @p rInner.
    Ap242Frame After(const Ap242Frame& rInner) const {
        Ap242Frame out;
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                out.mR[3 * i + j] = mR[3 * i] * rInner.mR[j] + mR[3 * i + 1] * rInner.mR[3 + j] +
                                    mR[3 * i + 2] * rInner.mR[6 + j];
        out.mT = Apply(rInner.mT.data());
        return out;
    }
    Ap242Frame Inverse() const {
        Ap242Frame out;
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j)
                out.mR[3 * i + j] = mR[3 * j + i];
        out.mT = {0, 0, 0};
        const std::array<double, 3> t = out.Apply(mT.data());
        out.mT = {-t[0], -t[1], -t[2]};
        return out;
    }
};

/// The triangles of one item, in millimetres of its own coordinates.
struct Ap242Body {
    std::string mName;
    std::vector<double> mXyz;
    std::vector<std::int64_t> mTriangles;  ///< three points each
    std::vector<std::int64_t> mFaceOf;     ///< per triangle: a position in mFaces
    std::vector<std::int64_t> mFaces;      ///< per face: its `step:face`
};

/// A representation of a shape: its items and its context.
struct Ap242Rep {
    std::vector<std::int64_t> mItems;
    double mScale = 1.0;  ///< its length unit, in millimetres
};

/// One placement of a group of representations in another.
struct Ap242Child {
    std::size_t mGroup = 0;
    Ap242Frame mFrame;
};

/// A relationship between two representations, by position.
struct Ap242Link {
    std::int64_t mId = 0;
    std::size_t mFirst = 0;
    std::size_t mSecond = 0;
};

class Ap242Reader {
public:
    explicit Ap242Reader(const StepFile& rFile) : mrFile(rFile) {}
    Mesh Read();

private:
    void CollectReps();
    void CollectRelations();
    void Place(const Ap242Link& rLink, std::int64_t Component);
    const std::vector<double>& Coordinates(std::int64_t Id);
    std::size_t RepIndex(std::int64_t Id) const;
    std::size_t Group(std::size_t Rep) { return UnionFind<std::size_t>::FindIn(mGroupOf, Rep); }
    std::optional<Ap242Frame> Placement(std::int64_t Id, double Scale) const;
    bool Direction(std::int64_t Id, double* pOut) const;
    std::int64_t ProductOf(std::int64_t Shape) const;
    std::string ProductName(std::int64_t Definition) const;

    void EmitGroup(std::size_t GroupId, const Ap242Frame& rFrame, bool OnlyNew, int Depth);
    void EmitItem(std::int64_t Item, double Scale, const Ap242Frame& rFrame,
                  const std::string& rProduct, bool OnlyNew, int Depth);
    void EmitBody(const Ap242Body& rBody, const Ap242Frame& rFrame, const std::string& rProduct);
    Ap242Body ReadBody(std::int64_t Item, double Scale);
    void ReadFaces(std::int64_t Item, double Scale, Ap242Body& rBody, int Depth);
    void ReadFace(const StepFile::Instance& rFace, const Ap242FaceKind& rKind, double Scale,
                  Ap242Body& rBody);
    void Orient(Ap242Body& rBody);
    void Weld(Ap242Body& rBody);
    void Skipped(const std::string& rWhat) {
        if (mSkipped.insert(rWhat).second)
            log::warn("step: {}", rWhat);
    }

    const StepFile& mrFile;
    std::vector<Ap242Rep> mReps;
    std::unordered_map<std::int64_t, std::size_t> mRepOf;  // instance -> index
    std::vector<std::size_t> mGroupOf;                     // union-find over mReps
    std::vector<std::vector<std::size_t>> mMembers;        // per group: its representations
    std::vector<std::int64_t> mProductOf;  // per rep and group: a PRODUCT_DEFINITION, or 0
    std::map<std::size_t, std::vector<Ap242Child>> mChildren;  // per group
    std::set<std::size_t> mPlaced;                             // groups that are children
    std::vector<std::uint8_t> mActive;                         // per group: being emitted
    std::map<std::pair<std::int64_t, double>, Ap242Body> mBodies;
    std::set<std::int64_t> mEmitted;  // items emitted so far
    std::set<std::string> mSkipped;
    std::int64_t mCoordinatesId = -1;
    std::vector<double> mCoordinates;
    std::size_t mNumTurned = 0;  // triangles turned to agree with their neighbours

    // The mesh.
    std::vector<double> mXyz;
    std::vector<std::int64_t> mTriangles;
    std::vector<std::int64_t> mFaceOf;  // per triangle, over the whole mesh
    std::vector<std::int64_t> mStepFace;
    std::vector<std::int64_t> mBodyOf;
    std::vector<std::string> mBodyNames;
    std::set<std::string> mNamesUsed;
    std::int64_t mNumFaces = 0;
    std::size_t mNumVisits = 0;
};

std::size_t Ap242Reader::RepIndex(std::int64_t Id) const {
    const auto it = mRepOf.find(Id);
    return it == mRepOf.end() ? mReps.size() : it->second;
}

/// Every `*SHAPE_REPRESENTATION*(name, (items), context)`.
void Ap242Reader::CollectReps() {
    for (const auto& r_instance : mrFile.Instances()) {
        const bool complex = r_instance.mKeyword.empty();
        bool shape = false;
        for (const std::string_view name : StepFile::Keywords(r_instance))
            shape = shape || (name.find("SHAPE_REPRESENTATION") != std::string_view::npos &&
                              name.find("RELATIONSHIP") == std::string_view::npos &&
                              name != "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION");
        if (!shape)
            continue;
        auto args = StepFile::Args(
            r_instance, complex ? std::string_view("REPRESENTATION") : r_instance.mKeyword);
        if (!args || !args->SkipItems(1) || !args->Item())
            continue;
        Ap242Rep rep;
        rep.mItems = args->Refs();
        std::int64_t context = 0;
        if (args->Item() && args->Ref(context)) {
            if (auto units = mrFile.Args(context, "GLOBAL_UNIT_ASSIGNED_CONTEXT");
                units && units->Item())
                for (const std::int64_t unit : units->Refs())
                    if (mrFile.Is(unit, "LENGTH_UNIT"))
                        if (const double f = step_unit_factor(mrFile, unit); f > 0.0)
                            rep.mScale = f;
        }
        if (mRepOf.emplace(r_instance.mId, mReps.size()).second)
            mReps.push_back(std::move(rep));
    }
    mGroupOf.resize(mReps.size());
    for (std::size_t i = 0; i < mGroupOf.size(); ++i)
        mGroupOf[i] = i;
    mProductOf.assign(mReps.size(), 0);
}

/// The PRODUCT_DEFINITION a PRODUCT_DEFINITION_SHAPE is of, or 0.
std::int64_t Ap242Reader::ProductOf(std::int64_t Shape) const {
    auto args = mrFile.Args(Shape, "PRODUCT_DEFINITION_SHAPE");
    std::int64_t definition = 0;
    if (args && args->SkipItems(2) && args->Item())
        args->Ref(definition);
    return definition;
}

std::string Ap242Reader::ProductName(std::int64_t Definition) const {
    std::int64_t id = 0;
    std::string name;
    auto args = mrFile.Args(Definition, "PRODUCT_DEFINITION");
    if (!args)
        args = mrFile.Args(Definition, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS");
    if (!args || !args->SkipItems(2) || !args->Item() || !args->Ref(id))
        return name;
    const StepFile::Instance* p_formation = mrFile.Find(id);
    if (!p_formation || p_formation->mKeyword.empty())
        return name;
    args = StepFile::Args(*p_formation, p_formation->mKeyword);
    if (!args->SkipItems(2) || !args->Item() || !args->Ref(id))
        return name;
    args = mrFile.Args(id, "PRODUCT");
    if (args && args->Item()) {
        std::string label;
        args->String(label);
        if (args->Item())
            args->String(name);
        if (name.empty())
            name = label;
    }
    return name;
}

bool Ap242Reader::Direction(std::int64_t Id, double* pOut) const {
    auto args = mrFile.Args(Id, "DIRECTION");
    if (!args || !args->SkipItems(1) || !args->Item() || !args->Open())
        return false;
    for (int k = 0; k < 3; ++k)
        if (!args->Item() || !args->Real(pOut[k]))
            return false;
    return true;
}

std::optional<Ap242Frame> Ap242Reader::Placement(std::int64_t Id, double Scale) const {
    auto args = mrFile.Args(Id, "AXIS2_PLACEMENT_3D");
    std::int64_t point = 0;
    if (!args || !args->SkipItems(1) || !args->Item() || !args->Ref(point))
        return std::nullopt;
    auto coords = mrFile.Args(point, "CARTESIAN_POINT");
    if (!coords || !coords->SkipItems(1) || !coords->Item() || !coords->Open())
        return std::nullopt;
    Ap242Frame out;
    for (double& r_t : out.mT) {
        if (!coords->Item() || !coords->Real(r_t))
            return std::nullopt;
        r_t *= Scale;
    }
    double z[3] = {0, 0, 1}, x[3] = {1, 0, 0};
    std::int64_t direction = 0;
    if (args->Item()) {
        if (args->Ref(direction) && !Direction(direction, z))
            return std::nullopt;
        args->Skip();
        if (args->Item() && args->Ref(direction) && !Direction(direction, x))
            return std::nullopt;
    }
    const double nz = std::sqrt(MathUtils::Dot(z, z));
    if (!(nz > 0.0))
        return std::nullopt;
    for (double& r_v : z)
        r_v /= nz;
    // The reference direction made perpendicular to the axis; one along the
    // axis gives way to a coordinate direction (ISO 10303-42, first_proj_axis).
    for (int attempt = 0; attempt < 2; ++attempt) {
        const double h = MathUtils::Dot(x, z);
        double p[3] = {x[0] - h * z[0], x[1] - h * z[1], x[2] - h * z[2]};
        const double np = std::sqrt(MathUtils::Dot(p, p));
        const double nx = std::sqrt(MathUtils::Dot(x, x));
        if (np > 1e-9 * nx) {
            for (std::size_t k = 0; k < 3; ++k)
                x[k] = p[k] / np;
            break;
        }
        const bool along_x = std::fabs(z[0]) > 0.9;
        x[0] = along_x ? 0.0 : 1.0;
        x[1] = along_x ? 1.0 : 0.0;
        x[2] = 0.0;
    }
    const double y[3] = {z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2],
                         z[0] * x[1] - z[1] * x[0]};
    out.mR = {x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]};
    return out;
}

/// One component in its assembly: @p rLink's two representations are related
/// by a transformation from the first one's coordinates to the second's.
void Ap242Reader::Place(const Ap242Link& rLink, std::int64_t Component) {
    std::int64_t transform = 0, from = 0, to = 0;
    std::optional<Ap242Frame> first, second;
    auto with = mrFile.Args(rLink.mId, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
    // An id written twice is found at its first instance, which need not be this link.
    if (with && with->Item() && with->Ref(transform)) {
        auto items = mrFile.Args(transform, "ITEM_DEFINED_TRANSFORMATION");
        if (items && items->SkipItems(2) && items->Item() && items->Ref(from) && items->Item() &&
            items->Ref(to)) {
            first = Placement(from, mReps[rLink.mFirst].mScale);
            second = Placement(to, mReps[rLink.mSecond].mScale);
        }
    }
    // The first is the component, unless the occurrence names the second's product.
    std::size_t child = Group(rLink.mFirst), parent = Group(rLink.mSecond);
    if (Component != 0 && mProductOf[parent] == Component && mProductOf[child] != Component) {
        std::swap(child, parent);
        std::swap(first, second);
    }
    mPlaced.insert(child);
    if (!first || !second) {
        Skipped("a component is left out: its placement is not a pair of AXIS2_PLACEMENT_3D");
        return;
    }
    mChildren[parent].push_back({child, second->After(first->Inverse())});
}

void Ap242Reader::CollectRelations() {
    std::unordered_map<std::int64_t, std::int64_t> component;  // relationship -> its product
    std::vector<Ap242Link> links;
    for (const auto& r_instance : mrFile.Instances()) {
        std::int64_t shape = 0, other = 0;
        if (auto args = StepFile::Args(r_instance, "SHAPE_DEFINITION_REPRESENTATION")) {
            if (args->Item() && args->Ref(shape) && args->Item() && args->Ref(other))
                if (const std::size_t rep = RepIndex(other); rep != mReps.size())
                    mProductOf[rep] = ProductOf(shape);
            continue;
        }
        if (auto args = StepFile::Args(r_instance, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")) {
            std::int64_t child = 0;
            if (args->Item() && args->Ref(other) && args->Item() && args->Ref(shape))
                if (auto usage = mrFile.Args(ProductOf(shape), "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
                    usage && usage->SkipItems(4) && usage->Item() && usage->Ref(child))
                    component[other] = child;
            continue;
        }
        auto args = StepFile::Args(r_instance, r_instance.mKeyword.empty()
                                                   ? "REPRESENTATION_RELATIONSHIP"
                                                   : "SHAPE_REPRESENTATION_RELATIONSHIP");
        if (!args || !args->SkipItems(2) || !args->Item() || !args->Ref(shape) || !args->Item() ||
            !args->Ref(other))
            continue;
        const Ap242Link link{r_instance.mId, RepIndex(shape), RepIndex(other)};
        if (link.mFirst == mReps.size() || link.mSecond == mReps.size())
            continue;
        if (StepFile::Is(r_instance, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")) {
            links.push_back(link);
        } else {  // two representations of one shape
            const std::size_t a = Group(link.mFirst), b = Group(link.mSecond);
            mGroupOf[std::max(a, b)] = std::min(a, b);
        }
    }
    for (std::size_t i = 0; i < mReps.size(); ++i)
        if (const std::size_t g = Group(i); mProductOf[g] == 0)
            mProductOf[g] = mProductOf[i];
    for (const Ap242Link& r_link : links) {
        const auto it = component.find(r_link.mId);
        Place(r_link, it == component.end() ? 0 : it->second);
    }
}

/// Reads the triangles of @p rFace into @p rBody, one point per corner.
void Ap242Reader::ReadFace(const StepFile::Instance& rFace, const Ap242FaceKind& rKind,
                           double Scale, Ap242Body& rBody) {
    const std::string what = std::string(rKind.mKeyword) + " " + ap242_ref(rFace.mId);
    StepCursor args = *StepFile::Args(rFace, rKind.mKeyword);
    std::int64_t coordinates = 0, link = rFace.mId;
    if (!args.SkipItems(1) || !args.Item() || !args.Ref(coordinates))
        ap242_fail(what + " names no coordinates");
    // Past the number of points and the normals.
    if (!args.SkipItems(2) || !args.Item())
        ap242_fail(what + " ends before its triangles");
    if (rKind.mLink) {
        if (!args.Ref(link))
            args.Skip();
        if (!args.Item())
            ap242_fail(what + " ends before its triangles");
    }
    std::vector<std::int64_t> index;
    if (args.Open()) {
        while (args.Item()) {
            std::int64_t i = 0;
            if (!args.Integer(i))
                ap242_fail(what + " holds a point index that is no integer");
            index.push_back(i);
        }
    } else {
        args.Skip();
    }

    const std::vector<double>& xyz = Coordinates(coordinates);
    const auto num_points = static_cast<std::int64_t>(xyz.size() / 3);
    const auto face = static_cast<std::int64_t>(rBody.mFaces.size());
    std::vector<std::int64_t> corners;
    auto corner = [&]() {
        std::int64_t i = 0;
        if (!args.Integer(i))
            ap242_fail(what + " holds a corner that is no integer");
        if (!index.empty()) {
            if (i < 1 || i > static_cast<std::int64_t>(index.size()))
                ap242_fail(what + " has a corner outside its point index");
            i = index[static_cast<std::size_t>(i - 1)];
        }
        if (i < 1 || i > num_points)
            ap242_fail(what + " has a corner outside its coordinates");
        return i - 1;
    };
    auto triangle = [&](std::int64_t A, std::int64_t B, std::int64_t C) {
        if (A == B || B == C || A == C)
            return;  // what joins two strips
        for (const std::int64_t p : {A, B, C}) {
            const double* p_point = &xyz[static_cast<std::size_t>(p) * 3];
            for (int k = 0; k < 3; ++k)
                rBody.mXyz.push_back(p_point[k] * Scale);
        }
        rBody.mFaceOf.push_back(face);
    };
    // The lists: triangles, or strips and then fans.
    for (int list = 0; list < (rKind.mStrips ? 2 : 1); ++list) {
        if (!args.Item())
            ap242_fail(what + " ends before its triangles");
        if (!args.Open()) {
            args.Skip();
            continue;
        }
        while (args.Item()) {
            if (!args.Open())
                ap242_fail(what + " has a triangle that is no list");
            corners.clear();
            while (args.Item())
                corners.push_back(corner());
            if (corners.size() < 3 || (!rKind.mStrips && corners.size() != 3))
                ap242_fail(what + " has a triangle without three corners");
            for (std::size_t k = 2; k < corners.size(); ++k) {
                if (list == 1)
                    triangle(corners[0], corners[k - 1], corners[k]);
                else if (k % 2 == 0)
                    triangle(corners[k - 2], corners[k - 1], corners[k]);
                else
                    triangle(corners[k - 1], corners[k - 2], corners[k]);
            }
        }
    }
    rBody.mFaces.push_back(link);
}

/// The points of a COORDINATES_LIST; the last one read is kept, for the faces
/// of a body that share it.
const std::vector<double>& Ap242Reader::Coordinates(std::int64_t Id) {
    if (mCoordinatesId == Id)
        return mCoordinates;
    mCoordinatesId = Id;
    mCoordinates.clear();
    auto args = mrFile.Args(Id, "COORDINATES_LIST");
    if (!args || !args->SkipItems(2) || !args->Item() || !args->Open())
        ap242_fail(ap242_ref(Id) + " is no COORDINATES_LIST");
    while (args->Item()) {
        if (!args->Open())
            ap242_fail(ap242_ref(Id) + " has a point that is no list");
        for (int k = 0; k < 3; ++k) {
            double v = 0.0;
            if (!args->Item() || !args->Real(v) || !std::isfinite(v))
                ap242_fail(ap242_ref(Id) + " has a point without three finite coordinates");
            mCoordinates.push_back(v);
        }
        if (args->Item())
            ap242_fail(ap242_ref(Id) + " has a point without three finite coordinates");
    }
    return mCoordinates;
}

void Ap242Reader::ReadFaces(std::int64_t Item, double Scale, Ap242Body& rBody, int Depth) {
    const StepFile::Instance* p_item = mrFile.Find(Item);
    if (!p_item || Depth > kAp242MaxDepth)
        return;
    if (const Ap242FaceKind* p_kind = ap242_face_kind(p_item->mKeyword)) {
        // An item listed again and again must not multiply a small file.
        check_expansion((rBody.mXyz.size() + mXyz.size()) * sizeof(double) + ++mNumVisits * 64,
                        mrFile.Size(), "a STEP tessellation");
        ReadFace(*p_item, *p_kind, Scale, rBody);
    } else if (p_item->mKeyword == "TESSELLATED_GEOMETRIC_SET" ||
               p_item->mKeyword == "TESSELLATED_SOLID" || p_item->mKeyword == "TESSELLATED_SHELL") {
        StepCursor args = *StepFile::Args(*p_item, p_item->mKeyword);
        if (args.SkipItems(1) && args.Item())
            for (const std::int64_t id : args.Refs())
                ReadFaces(id, Scale, rBody, Depth + 1);
    } else if (!p_item->mKeyword.empty()) {
        Skipped(std::string(p_item->mKeyword) + " is not read");
    } else {
        Skipped("a complex tessellated item is not read");
    }
}

Ap242Body Ap242Reader::ReadBody(std::int64_t Item, double Scale) {
    Ap242Body body;
    const StepFile::Instance* p_item = mrFile.Find(Item);
    if (auto args = StepFile::Args(*p_item, p_item->mKeyword); args && args->Item())
        args->String(body.mName);
    ReadFaces(Item, Scale, body, 0);
    Weld(body);
    Orient(body);
    return body;
}

/// One point per place, and no triangle left without area by that.
void Ap242Reader::Weld(Ap242Body& rBody) {
    const ExactWeld weld =
        exact_weld(rBody.mXyz.data(), rBody.mXyz.size() / 3, 3, ExactWeldMode::Values);
    std::vector<double> xyz(weld.NumIds() * 3);
    for (std::size_t i = 0; i < weld.NumIds(); ++i)
        for (std::size_t k = 0; k < 3; ++k)
            xyz[3 * i + k] = rBody.mXyz[3 * weld.mFirstRow[i] + k];
    rBody.mXyz = std::move(xyz);
    std::size_t kept = 0;
    for (std::size_t t = 0; t < rBody.mFaceOf.size(); ++t) {
        const std::int64_t* p = &weld.mIdOfRow[3 * t];
        if (p[0] == p[1] || p[1] == p[2] || p[0] == p[2])
            continue;
        rBody.mTriangles.insert(rBody.mTriangles.end(), p, p + 3);
        rBody.mFaceOf[kept++] = rBody.mFaceOf[t];
    }
    rBody.mFaceOf.resize(kept);
}

/// Turns the triangles that disagree with their neighbours, and a body that is
/// inside out. Writers leave the triangles of a reversed B-rep face as they are.
void Ap242Reader::Orient(Ap242Body& rBody) {
    const std::size_t nt = rBody.mFaceOf.size();
    if (nt == 0)
        return;
    Mesh mesh;
    NDArray points(DType::Float64, {rBody.mXyz.size() / 3, 3});
    std::copy(rBody.mXyz.begin(), rBody.mXyz.end(), points.As<double>());
    mesh.AssignPoints(std::move(points));
    NDArray cells(DType::Int64, {nt, 3});
    std::copy(rBody.mTriangles.begin(), rBody.mTriangles.end(), cells.As<std::int64_t>());
    mesh.AddCellBlock("triangle", std::move(cells));
    const RepairStepResult turned = orient_surface_cells(mesh, true);
    const auto turned_cells = turned.mMesh.Cells(0);
    const NDArray& r_conn = turned_cells.Conn();
    for (std::size_t t = 0; t < nt; ++t) {
        bool same = true;
        for (std::size_t k = 0; k < 3; ++k) {
            const std::int64_t p = read_int(r_conn, 3 * t + k);
            same = same && p == rBody.mTriangles[3 * t + k];
            rBody.mTriangles[3 * t + k] = p;
        }
        mNumTurned += same ? 0 : 1;
    }
}

void Ap242Reader::EmitBody(const Ap242Body& rBody, const Ap242Frame& rFrame,
                           const std::string& rProduct) {
    if (rBody.mFaceOf.empty())
        return;
    check_expansion(
        (mXyz.size() + rBody.mXyz.size() + mTriangles.size() + rBody.mTriangles.size()) *
            sizeof(double),
        mrFile.Size(), "a STEP assembly");
    const auto first = static_cast<std::int64_t>(mXyz.size() / 3);
    for (std::size_t i = 0; i < rBody.mXyz.size(); i += 3)
        for (const double v : rFrame.Apply(&rBody.mXyz[i]))
            mXyz.push_back(v);
    for (const std::int64_t p : rBody.mTriangles)
        mTriangles.push_back(first + p);
    const auto body = static_cast<std::int64_t>(mBodyNames.size());
    for (const std::int64_t f : rBody.mFaceOf) {
        mFaceOf.push_back(mNumFaces + f);
        mStepFace.push_back(rBody.mFaces[static_cast<std::size_t>(f)]);
        mBodyOf.push_back(body);
    }
    mNumFaces += static_cast<std::int64_t>(rBody.mFaces.size());
    std::string name = !rBody.mName.empty() ? rBody.mName : rProduct;
    if (name.empty())
        name = "body";
    std::string unique = name;
    for (std::size_t k = 2; !mNamesUsed.insert(unique).second; ++k)
        unique = name + "_" + std::to_string(k);
    mBodyNames.push_back(std::move(unique));
}

void Ap242Reader::EmitItem(std::int64_t Item, double Scale, const Ap242Frame& rFrame,
                           const std::string& rProduct, bool OnlyNew, int Depth) {
    const StepFile::Instance* p_item = mrFile.Find(Item);
    if (!p_item || Depth > kAp242MaxDepth)
        return;
    if (p_item->mKeyword == "MAPPED_ITEM") {
        // (name, #map, #target): the mapped representation, its origin on the target.
        StepCursor args = *StepFile::Args(*p_item, p_item->mKeyword);
        std::int64_t map = 0, target = 0, origin = 0, mapped = 0;
        if (!args.SkipItems(1) || !args.Item() || !args.Ref(map) || !args.Item() ||
            !args.Ref(target))
            return;
        auto source = mrFile.Args(map, "REPRESENTATION_MAP");
        if (!source || !source->Item() || !source->Ref(origin) || !source->Item() ||
            !source->Ref(mapped))
            return;
        const std::size_t rep = RepIndex(mapped);
        if (rep == mReps.size())
            return;
        const auto to = Placement(target, Scale), from = Placement(origin, mReps[rep].mScale);
        if (!to || !from) {
            Skipped("a mapped item is left out: its placement is not a pair of AXIS2_PLACEMENT_3D");
            return;
        }
        EmitGroup(Group(rep), rFrame.After(to->After(from->Inverse())), OnlyNew, Depth + 1);
        return;
    }
    if (!p_item->mKeyword.starts_with("TESSELLATED_") && !ap242_face_kind(p_item->mKeyword)) {
        if (p_item->mKeyword.empty() && StepFile::Is(*p_item, "TESSELLATED_ITEM"))
            Skipped("a repositioned tessellated item is not read");
        return;
    }
    if (OnlyNew && mEmitted.count(Item) != 0)
        return;
    mEmitted.insert(Item);
    const auto key = std::make_pair(Item, Scale);
    auto it = mBodies.find(key);
    if (it == mBodies.end())
        it = mBodies.emplace(key, ReadBody(Item, Scale)).first;
    EmitBody(it->second, rFrame, rProduct);
}

/// The items of every representation of one shape, then its components.
void Ap242Reader::EmitGroup(std::size_t GroupId, const Ap242Frame& rFrame, bool OnlyNew,
                            int Depth) {
    check_expansion(++mNumVisits * 64, mrFile.Size(), "a STEP assembly");
    if (mActive[GroupId] != 0 || Depth > kAp242MaxDepth) {
        Skipped("an assembly contains itself; the inner one is left out");
        return;
    }
    mActive[GroupId] = 1;
    const std::string product = ProductName(mProductOf[GroupId]);
    std::set<std::int64_t> seen;  // an item may be listed in two representations
    for (const std::size_t rep : mMembers[GroupId])
        for (const std::int64_t item : mReps[rep].mItems)
            if (seen.insert(item).second)
                EmitItem(item, mReps[rep].mScale, rFrame, product, OnlyNew, Depth);
    if (const auto it = mChildren.find(GroupId); it != mChildren.end())
        for (const Ap242Child& r_child : it->second)
            EmitGroup(r_child.mGroup, rFrame.After(r_child.mFrame), OnlyNew, Depth + 1);
    mActive[GroupId] = 0;
}

Mesh Ap242Reader::Read() {
    CollectReps();
    CollectRelations();
    mActive.assign(mReps.size(), 0);
    mMembers.resize(mReps.size());
    for (std::size_t i = 0; i < mReps.size(); ++i)
        mMembers[Group(i)].push_back(i);
    // The products nothing contains, then what no product reached: some writers
    // put the tessellation in a representation of its own.
    for (const bool product : {true, false})
        for (std::size_t g = 0; g < mReps.size(); ++g)
            if (!mMembers[g].empty() && mPlaced.count(g) == 0 && (mProductOf[g] != 0) == product)
                EmitGroup(g, Ap242Frame{}, !product, 0);
    if (mTriangles.empty())
        ap242_fail("the file holds no triangulated face a shape representation reaches");
    if (mNumTurned > 0)
        log::info("step: {} triangle(s) turned to agree with their neighbours", mNumTurned);

    Mesh mesh;
    NDArray points(DType::Float64, {mXyz.size() / 3, 3});
    std::copy(mXyz.begin(), mXyz.end(), points.As<double>());
    mesh.AssignPoints(std::move(points));
    const std::size_t nt = mTriangles.size() / 3;
    NDArray cells(DType::Int64, {nt, 3});
    std::copy(mTriangles.begin(), mTriangles.end(), cells.As<std::int64_t>());
    mesh.AddCellBlock("triangle", std::move(cells));
    auto column = [&mesh, nt](const char* pName, auto&& rValue) {
        NDArray a(DType::Int64, {nt});
        for (std::size_t t = 0; t < nt; ++t)
            a.As<std::int64_t>()[t] = rValue(t);
        std::vector<NDArray> blocks;
        blocks.push_back(std::move(a));
        mesh.AddCellData(pName, std::move(blocks));
    };
    column("cad:id", [&](std::size_t T) { return mFaceOf[T] + 1; });
    column("cad:index", [&](std::size_t T) { return mFaceOf[T]; });
    column("cad:kind", [](std::size_t) { return std::int64_t{0}; });
    column("step:body", [&](std::size_t T) { return mBodyOf[T]; });
    column("step:face", [&](std::size_t T) { return mStepFace[T]; });
    // One region per body; its triangles are contiguous.
    for (std::size_t b = 0, t = 0; b < mBodyNames.size(); ++b) {
        const std::size_t first = t;
        while (t < nt && mBodyOf[t] == static_cast<std::int64_t>(b))
            ++t;
        NDArray entries(DType::Int64, {t - first});
        for (std::size_t k = first; k < t; ++k)
            entries.As<std::int64_t>()[k - first] = static_cast<std::int64_t>(k);
        mesh.AddRegion(Region(mBodyNames[b], RegionKind::Cell, 2, static_cast<std::int64_t>(b),
                              std::move(entries)));
    }
    set_mesh_length_unit(mesh, 1e-3);
    return mesh;
}

double ap242_unit_factor(const StepFile& rFile, std::int64_t Unit, int Depth) {
    static constexpr std::array<std::pair<std::string_view, double>, 9> prefixes{{
        {"KILO", 1e6},
        {"HECTO", 1e5},
        {"DECA", 1e4},
        {"DECI", 100.0},
        {"CENTI", 10.0},
        {"MILLI", 1.0},
        {"MICRO", 1e-3},
        {"NANO", 1e-6},
        {"PICO", 1e-9},
    }};
    if (Depth > kAp242MaxDepth)
        return 0.0;
    if (auto si = rFile.Args(Unit, "SI_UNIT")) {
        std::string_view prefix, name;
        if (!si->Item())
            return 0.0;
        si->Enum(prefix);
        si->Skip();
        if (!si->Item() || !si->Enum(name))
            return 0.0;
        if (name == "RADIAN" && prefix.empty())
            return 1.0;
        if (name != "METRE")
            return 0.0;
        if (prefix.empty())
            return 1000.0;
        for (const auto& [text, factor] : prefixes)
            if (text == prefix)
                return factor;
        return 0.0;
    }
    std::int64_t measure = 0, base = 0;
    double value = 0.0;
    auto conversion = rFile.Args(Unit, "CONVERSION_BASED_UNIT");
    if (!conversion || !conversion->SkipItems(1) || !conversion->Item() ||
        !conversion->Ref(measure))
        return 0.0;
    for (const char* p_keyword :
         {"LENGTH_MEASURE_WITH_UNIT", "PLANE_ANGLE_MEASURE_WITH_UNIT", "MEASURE_WITH_UNIT"})
        if (auto args = rFile.Args(measure, p_keyword);
            args && args->Item() && args->Real(value) && args->Item() && args->Ref(base))
            return value * ap242_unit_factor(rFile, base, Depth + 1);
    return 0.0;
}

}  // namespace

StepContent step_content(const StepFile& rFile) {
    StepContent out;
    for (const auto& r_instance : rFile.Instances()) {
        const std::string_view k = r_instance.mKeyword;
        out.mTessellated = out.mTessellated || ap242_face_kind(k) != nullptr;
        out.mBrep = out.mBrep || k == "ADVANCED_FACE" || k == "FACE_SURFACE" ||
                    k == "FACETED_BREP" || k == "GEOMETRIC_CURVE_SET" || k == "GEOMETRIC_SET" ||
                    k == "EDGE_BASED_WIREFRAME_MODEL" || k == "SHELL_BASED_WIREFRAME_MODEL";
    }
    return out;
}

Mesh read_step_tessellation(const StepFile& rFile) {
    return Ap242Reader(rFile).Read();
}

std::int64_t step_linked_face(const StepFile& rFile, std::int64_t Id) {
    const StepFile::Instance* p_face = rFile.Find(Id);
    const Ap242FaceKind* p_kind = p_face ? ap242_face_kind(p_face->mKeyword) : nullptr;
    std::int64_t link = Id;
    if (p_kind && p_kind->mLink) {
        StepCursor args = *StepFile::Args(*p_face, p_kind->mKeyword);
        if (args.SkipItems(4) && args.Item())
            args.Ref(link);
    }
    return link;
}

double step_unit_factor(const StepFile& rFile, std::int64_t Unit) {
    return ap242_unit_factor(rFile, Unit, 0);
}

}  // namespace meshioplusplus::detail
