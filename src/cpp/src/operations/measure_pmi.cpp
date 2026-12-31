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

// `measure`'s "pmi" member: see detail/measure_pmi.hpp.

// System includes
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>

// Project includes
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/operations/measure.hpp"
#include "meshioplusplus/region.hpp"
#include "meshioplusplus/registry.hpp"

// Project includes (private, not installed)
#include "../detail/bounding_box_utils.hpp"
#include "../detail/math_utils.hpp"
#include "../detail/measure_pmi.hpp"
#include "../detail/step_pmi.hpp"
#include "../detail/surface_rings.hpp"

namespace meshioplusplus::detail {

namespace {

[[noreturn]] void mp_refuse(const std::string& rWhy) {
    throw std::invalid_argument("meshio++: measure: pmi: " + rWhy);
}

std::string mp_text(const JsonValue& rObject, const char* pKey) {
    const JsonValue* v = rObject.Find(pKey);
    return v && v->IsString() ? v->mString : std::string();
}

double mp_number(const JsonValue& rObject, const char* pKey, double Fallback) {
    const JsonValue* v = rObject.Find(pKey);
    if (!v)
        return Fallback;
    if (!v->IsNumber() || !(v->mNumber > 0.0))
        mp_refuse(std::string("'") + pKey + "' must be a positive number");
    return v->mNumber;
}

const std::vector<JsonValue>& mp_items(const JsonValue& rTable, const char* pKey) {
    static const std::vector<JsonValue> none;
    const JsonValue* v = rTable.Find(pKey);
    return v && v->IsArray() ? v->mItems : none;
}

JsonValue mp_table(const Mesh& rReference, const std::string& rWhat) {
    if (!rReference.HasFieldData(kStepPmiName))
        mp_refuse(rWhat + " carries no callouts (step:pmi)");
    const NDArray& bytes = rReference.FieldData(kStepPmiName);
    std::string text(bytes.Size(), '\0');
    for (std::size_t i = 0; i < bytes.Size(); ++i)
        text[i] = static_cast<char>(read_int(bytes, i));
    JsonValue table = parse_json(text, kStepPmiName);
    if (!table.IsObject())
        mp_refuse(rWhat + "'s step:pmi is not a table");
    return table;
}

/// 1% of the bounding box's diagonal: how far a scan strays from its reference
/// before it is another part.
double mp_reach(const Mesh& rScan) {
    const std::vector<double> xyz = surface_xyz(rScan);
    auto box = BoundingBoxUtils::EmptyFlat();
    for (std::size_t i = 0; i < xyz.size(); ++i)
        BoundingBoxUtils::ExpandAxis(box, i % 3, xyz[i]);
    double square = 0.0;
    for (std::size_t d = 0; d < 3 && !xyz.empty(); ++d)
        square += (box[3 + d] - box[d]) * (box[3 + d] - box[d]);
    return 0.01 * std::sqrt(square);
}

/// The scan with @p rReference's `pmi:` regions: a cell belongs to the face its
/// centre is nearest to, when that is near and faces the same way, or the
/// opposite one.
Mesh mp_label(const Mesh& rScan, const Mesh& rReference, double MaxDistance, double MaxAngleDeg) {
    const TriangleSoup soup = build_triangle_soup(rReference, "");
    const DistanceQuery query = build_distance_query(soup, SurfaceDistanceOptions{});
    std::map<std::int64_t, std::size_t> triangle_of;  // a reference cell's first triangle
    for (std::size_t t = 0; t < soup.NumTriangles(); ++t)
        triangle_of.emplace(soup.mSourceCell[t], t);
    std::size_t ncells = 0;
    for (const auto cb : rScan.CellRange())
        ncells += cb.NumCells();
    const SurfaceRings rings = surface_rings(rScan, std::vector<std::uint8_t>(ncells, 1),
                                             "meshio++: measure: pmi: ", VolumeBlocks::Skip);
    const std::vector<double> xyz = surface_xyz(rScan);
    std::vector<Vec3> centres(rings.NumFaces()), normals(rings.NumFaces());
    for (std::size_t f = 0; f < rings.NumFaces(); ++f) {
        const auto first = static_cast<std::size_t>(rings.mStart[f]);
        const auto last = static_cast<std::size_t>(rings.mStart[f + 1]);
        Vec3 sum{0.0, 0.0, 0.0}, normal{0.0, 0.0, 0.0};
        auto point = [&](std::size_t K) {
            const double* p = &xyz[static_cast<std::size_t>(rings.mNodes[K]) * 3];
            return Vec3{p[0], p[1], p[2]};
        };
        for (std::size_t k = first; k < last; ++k) {
            const Vec3 p = point(k), q = point(k + 1 < last ? k + 1 : first);
            const Vec3 c = MathUtils::Cross(MathUtils::Sub(p, point(first)),
                                            MathUtils::Sub(q, point(first)));
            for (std::size_t i = 0; i < 3; ++i) {
                sum[i] += p[i];
                normal[i] += c[i];
            }
        }
        for (double& r_v : sum)
            r_v /= static_cast<double>(last - first);
        centres[f] = sum;
        normals[f] = normal;
    }
    const std::vector<ClosestPointHit> hits = query_closest_points(query, centres);
    const double min_cos = std::cos(MaxAngleDeg * MathUtils::kPi / 180.0);
    std::map<std::int64_t, std::vector<std::int64_t>> scan_of;  // reference cell -> scan cells
    for (std::size_t f = 0; f < hits.size(); ++f) {
        if (!hits[f].mFound || !(hits[f].mDistance <= MaxDistance))
            continue;
        const Vec3& n = query.mFaceNormal[triangle_of.at(hits[f].mSourceCell)];
        const double scale = MathUtils::Norm(n) * MathUtils::Norm(normals[f]);
        if (std::fabs(MathUtils::Dot(n, normals[f])) >= min_cos * scale && scale > 0.0)
            scan_of[hits[f].mSourceCell].push_back(rings.mCell[f]);
    }
    Mesh out =
        clone_mesh(rScan, [](DataLocation, const std::string&, std::string&) { return true; });
    for (std::size_t r = out.NumRegions(); r-- > 0;)
        if (out.Region(r).mName.starts_with("pmi:"))
            out.RemoveRegion(r);
    for (std::size_t r = 0; r < rReference.NumRegions(); ++r) {
        const meshioplusplus::Region& r_region = rReference.Region(r);
        if (r_region.mKind != RegionKind::Cell || !r_region.mName.starts_with("pmi:"))
            continue;
        std::set<std::int64_t> cells;
        for (std::size_t i = 0; i < r_region.NumEntries(); ++i)
            if (const auto it = scan_of.find(r_region.Entries()[i]); it != scan_of.end())
                cells.insert(it->second.begin(), it->second.end());
        NDArray entries(DType::Int64, {cells.size()});
        std::copy(cells.begin(), cells.end(), entries.As<std::int64_t>());
        out.AddRegion(Region(r_region.mName, RegionKind::Cell, 2, -1, std::move(entries)));
    }
    return out;
}

/// Writes the callouts out as `measure`'s own checks.
class PmiPlanner {
public:
    /// @p FitTolerance is a length: how far a feature of the scan may stray from
    /// its fit and still be measured, which has to be further than a part that
    /// is to fail its check strays.
    PmiPlanner(const Mesh& rReference, JsonValue Table, double FitTolerance, PmiPlan& rPlan)
        : mrReference(rReference), mTable(std::move(Table)), mFitTolerance(FitTolerance),
          mrPlan(rPlan) {}

    void Run() {
        for (const JsonValue& r_d : mp_items(mTable, "dimensions"))
            Dimension(r_d);
        for (const JsonValue& r_t : mp_items(mTable, "tolerances"))
            Tolerance(r_t);
        // After the author's own elements and checks.
        Append("elements", std::move(mElements));
        Append("dimensions", std::move(mDimensions));
        Append("tolerances", std::move(mTolerances));
    }

private:
    void Append(const char* pKey, JsonValue Items) {
        for (JsonMember& r_member : mrPlan.mSpec.mMembers)
            if (r_member.mKey == pKey && r_member.mValue.IsArray()) {
                for (JsonValue& r_item : Items.mItems)
                    r_member.mValue.Push(std::move(r_item));
                return;
            }
        mrPlan.mSpec.Add(pKey, std::move(Items));
    }

    void Skip(const JsonValue& rCallout, const std::string& rWhy) {
        mrPlan.mSkipped.emplace_back(mp_text(rCallout, "name"), rWhy);
    }

    /// The nominal element of a region, fitted on the reference; null (and
    /// @p rCallout skipped) when nothing simple fits.
    const MeasureElement* Element(const std::string& rRegion, const JsonValue& rCallout) {
        if (rRegion.empty()) {
            Skip(rCallout, "it names no face of the reference");
            return nullptr;
        }
        const std::string name = rRegion.substr(rRegion.find(':') + 1);
        const auto it = mNominal.find(name);
        if (it != mNominal.end()) {
            if (it->second.mName.empty())
                Skip(rCallout, "its feature is no plane, cylinder, cone or sphere");
            return it->second.mName.empty() ? nullptr : &it->second;
        }
        JsonValue element = JsonValue::Object(), list = JsonValue::Array();
        element.Add("name", JsonValue::String(name));
        element.Add("fit", JsonValue::String("auto"));
        element.Add("region", JsonValue::String(rRegion));
        list.Push(element);
        JsonValue spec = JsonValue::Object();
        spec.Add("elements", std::move(list));
        MeasureElement nominal;
        try {
            nominal = measure(mrReference, write_json(spec, 0)).mElements.at(0);
        } catch (const std::invalid_argument&) {
            mNominal.emplace(name, MeasureElement{});
            Skip(rCallout, "its feature is no plane, cylinder, cone or sphere");
            return nullptr;
        }
        const char* p_kind = Kind(nominal);
        // The author's own element of that name stands for it.
        bool taken = false;
        for (const JsonValue& r_e : mp_items(mrPlan.mSpec, "elements"))
            taken = taken || mp_text(r_e, "name") == name;
        if (!taken) {
            element.mMembers[1].mValue = JsonValue::String(p_kind);
            element.Add("tolerance", JsonValue::Number(mFitTolerance));
            element.Add("absolute", JsonValue::Boolean(true));
            element.Add("optional", JsonValue::Boolean(true));
            mElements.Push(std::move(element));
        }
        return &mNominal.emplace(name, std::move(nominal)).first->second;
    }

    static const char* Kind(const MeasureElement& rElement) {
        return rElement.mKind == ElementKind::Plane      ? "plane"
               : rElement.mKind == ElementKind::Sphere   ? "sphere"
               : rElement.mKind == ElementKind::Cylinder ? "cylinder"
                                                         : "cone";
    }

    void Dimension(const JsonValue& rCallout) {
        const std::string type = mp_text(rCallout, "type");
        const bool size = type == "diameter" || type == "radius";
        if (!size && type != "distance" && type != "angle") {
            Skip(rCallout, "a dimension of type '" + type + "' is not measured");
            return;
        }
        const std::vector<JsonValue>& regions = mp_items(rCallout, "regions");
        if (regions.size() != (size ? 1u : 2u)) {
            Skip(rCallout, "a " + type + " takes " + (size ? "one feature" : "two features"));
            return;
        }
        const JsonValue* p_nominal = rCallout.Find("nominal");
        if (!p_nominal || !p_nominal->IsNumber()) {
            Skip(rCallout, "it states no value");
            return;
        }
        JsonValue between = JsonValue::Array();
        for (const JsonValue& r_region : regions) {
            const MeasureElement* p_element = Element(r_region.mString, rCallout);
            if (!p_element)
                return;
            if (size && p_element->mKind != ElementKind::Cylinder &&
                p_element->mKind != ElementKind::Sphere) {
                Skip(rCallout, "a " + type + " takes a cylinder or a sphere");
                return;
            }
            between.Push(JsonValue::String(p_element->mName));
        }
        JsonValue out = Check(rCallout, type);
        out.Add("between", std::move(between));
        out.Add("nominal", *p_nominal);
        const JsonValue *p_lower = rCallout.Find("lower"), *p_upper = rCallout.Find("upper");
        if (p_lower && p_lower->IsNumber() && p_upper && p_upper->IsNumber()) {
            JsonValue limits = JsonValue::Array();
            limits.Push(*p_lower);
            limits.Push(*p_upper);
            out.Add("tolerance", std::move(limits));
        }
        mDimensions.Push(std::move(out));
    }

    void Tolerance(const JsonValue& rCallout) {
        const std::string type = mp_text(rCallout, "type");
        const bool form = type == "flatness" || type == "cylindricity" || type == "circularity";
        const bool oriented =
            type == "parallelism" || type == "perpendicularity" || type == "angularity";
        const bool about = type == "coaxiality" || type == "concentricity";
        const bool nominal = type == "position" || type == "surface_profile";
        if (!form && !oriented && !about && !nominal) {
            Skip(rCallout, "a tolerance of type '" + type + "' is not measured");
            return;
        }
        const MeasureElement* p_feature = Element(mp_text(rCallout, "region"), rCallout);
        if (!p_feature)
            return;
        const ElementKind kind = p_feature->mKind;
        const std::string feature = p_feature->mName;
        if (form && kind != (type == "flatness" ? ElementKind::Plane : ElementKind::Cylinder)) {
            Skip(rCallout, "'" + type + "' is on a " + Kind(*p_feature));
            return;
        }
        if (nominal && kind == ElementKind::Cone) {
            Skip(rCallout, "'" + type + "' is on a cone");
            return;
        }
        JsonValue out = Check(rCallout, type);
        out.Add("feature", JsonValue::String(feature));
        if (const JsonValue* p_limit = rCallout.Find("limit"))
            out.Add("limit", *p_limit);
        if (nominal) {
            // The reference is the nominal geometry: its own feature is the
            // theoretically exact one.
            JsonValue exact = JsonValue::Object();
            exact.Add("kind", JsonValue::String(Kind(*p_feature)));
            exact.Add("point", Vector(p_feature->mPoint));
            exact.Add("dir", Vector(p_feature->mDir));
            exact.Add("radius", JsonValue::Number(p_feature->mRadius));
            out.Add("nominal", std::move(exact));
        }
        if (oriented || about) {
            const std::vector<JsonValue>& datums = mp_items(rCallout, "datums");
            std::string region;
            for (const JsonValue& r_d : mp_items(mTable, "datums"))
                if (!datums.empty() && mp_text(r_d, "name") == datums[0].mString)
                    region = mp_text(r_d, "region");
            const MeasureElement* p_datum = Element(region, rCallout);
            if (!p_datum)
                return;
            out.Add("datum", JsonValue::String(p_datum->mName));
            if (type == "angularity") {
                const MeasureElement& f = mNominal.at(feature);
                double angle =
                    std::acos(std::min(1.0, std::fabs(MathUtils::Dot(f.mDir, p_datum->mDir)))) *
                    180.0 / MathUtils::kPi;
                if ((f.mKind == ElementKind::Plane) != (p_datum->mKind == ElementKind::Plane))
                    angle = 90.0 - angle;
                out.Add("basic_angle", JsonValue::Number(angle));
            }
        }
        mTolerances.Push(std::move(out));
    }

    static JsonValue Vector(const Vec3& rV) {
        JsonValue out = JsonValue::Array();
        for (const double v : rV)
            out.Push(JsonValue::Number(v));
        return out;
    }

    static JsonValue Check(const JsonValue& rCallout, const std::string& rType) {
        JsonValue out = JsonValue::Object();
        out.Add("name", JsonValue::String(mp_text(rCallout, "name")));
        out.Add("type", JsonValue::String(rType));
        out.Add("optional", JsonValue::Boolean(true));
        return out;
    }

    const Mesh& mrReference;
    JsonValue mTable;
    double mFitTolerance;
    PmiPlan& mrPlan;
    std::map<std::string, MeasureElement> mNominal;  // by name; unnamed when nothing fits
    JsonValue mElements = JsonValue::Array();
    JsonValue mDimensions = JsonValue::Array();
    JsonValue mTolerances = JsonValue::Array();
};

}  // namespace

PmiPlan plan_pmi(const Mesh& rMesh, const JsonValue& rSpec) {
    PmiPlan plan;
    plan.mSpec = JsonValue::Object();
    const JsonValue* p_pmi = nullptr;
    for (const JsonMember& r_member : rSpec.mMembers) {
        if (r_member.mKey == "pmi")
            p_pmi = &r_member.mValue;
        else
            plan.mSpec.Add(r_member.mKey, r_member.mValue);
    }
    if (!p_pmi || (p_pmi->IsBool() && !p_pmi->mBool) || p_pmi->IsNull())
        return plan;
    static const JsonValue none = JsonValue::Object();
    const JsonValue& r_options = p_pmi->IsObject() ? *p_pmi : none;
    if (!p_pmi->IsObject() && !p_pmi->IsString() && !p_pmi->IsBool())
        mp_refuse("it is true, the path of a file, or an object with a 'reference'");
    for (const JsonMember& r_member : r_options.mMembers)
        if (r_member.mKey != "reference" && r_member.mKey != "max_distance" &&
            r_member.mKey != "max_angle" && r_member.mKey != "tolerance")
            mp_refuse("unknown key '" + r_member.mKey + "'");
    const std::string path =
        p_pmi->IsString() ? p_pmi->mString : mp_text(r_options, "reference");
    const double reach = mp_number(r_options, "max_distance", mp_reach(rMesh));
    const double fit = mp_number(r_options, "tolerance", reach);
    if (path.empty()) {
        PmiPlanner(rMesh, mp_table(rMesh, "the mesh"), fit, plan).Run();
        return plan;
    }
    const Mesh reference = registry_read(path, resolve_format(path, ""), ReadOptions{});
    JsonValue table = mp_table(reference, "'" + path + "'");
    plan.mMesh = mp_label(rMesh, reference, reach, mp_number(r_options, "max_angle", 45.0));
    PmiPlanner(reference, std::move(table), fit, plan).Run();
    return plan;
}

}  // namespace meshioplusplus::detail
