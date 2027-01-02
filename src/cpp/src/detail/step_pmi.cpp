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

// The callouts of a STEP file: see detail/step_pmi.hpp.

// System includes
#include <algorithm>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/log.hpp"
#include "meshioplusplus/region.hpp"

// Project includes (private, not installed)
#include "json_value.hpp"
#include "math_utils.hpp"
#include "step_ap242.hpp"
#include "step_pmi.hpp"

namespace meshioplusplus::detail {

namespace {

using PmiInstance = StepFile::Instance;

/// The keyword of each tolerance and the type `measure` and the drawing use.
constexpr std::pair<std::string_view, const char*> kPmiTolerances[] = {
    {"ANGULARITY_TOLERANCE", "angularity"},
    {"CIRCULAR_RUNOUT_TOLERANCE", "circular_runout"},
    {"COAXIALITY_TOLERANCE", "coaxiality"},
    {"CONCENTRICITY_TOLERANCE", "concentricity"},
    {"CYLINDRICITY_TOLERANCE", "cylindricity"},
    {"FLATNESS_TOLERANCE", "flatness"},
    {"LINE_PROFILE_TOLERANCE", "line_profile"},
    {"PARALLELISM_TOLERANCE", "parallelism"},
    {"PERPENDICULARITY_TOLERANCE", "perpendicularity"},
    {"POSITION_TOLERANCE", "position"},
    {"ROUNDNESS_TOLERANCE", "circularity"},
    {"STRAIGHTNESS_TOLERANCE", "straightness"},
    {"SURFACE_PROFILE_TOLERANCE", "surface_profile"},
    {"SYMMETRY_TOLERANCE", "symmetry"},
    {"TOTAL_RUNOUT_TOLERANCE", "total_runout"},
};

std::string pmi_lower(std::string_view Text) {
    std::string out(Text);
    for (char& r_c : out)
        if (r_c >= 'A' && r_c <= 'Z')
            r_c = static_cast<char>(r_c - 'A' + 'a');
    return out;
}

JsonValue pmi_names(const std::vector<std::string>& rNames) {
    JsonValue out = JsonValue::Array();
    for (const std::string& r_name : rNames)
        out.Push(JsonValue::String(r_name));
    return out;
}

/// Reads the callouts of one file into JSON and the regions of one mesh.
class PmiReader {
public:
    PmiReader(const StepFile& rFile, Mesh& rMesh) : mrFile(rFile), mrMesh(rMesh) {}
    void Read();

private:
    void Index();
    void Datums();
    void Tolerance(const PmiInstance& rInstance, const char* pType);
    void Dimension(const PmiInstance& rInstance, std::string_view Keyword);
    void Faces(std::int64_t Aspect, std::set<std::int64_t>& rOut, int Depth) const;
    /// The region of the faces @p Aspect stands for, named @p rName when it is
    /// new and that is given; empty when the mesh has none of them.
    std::string RegionOf(std::int64_t Aspect, const std::string& rName);
    std::optional<double> Measure(std::int64_t Id) const;
    std::string DatumText(std::int64_t Id, int Depth) const;
    std::string Unique(const std::string& rName, const char* pType);

    const StepFile& mrFile;
    Mesh& mrMesh;
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> mItemsOf;   // aspect -> items
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> mRelated;   // relating -> related
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> mRelating;  // related -> relating
    std::unordered_map<std::int64_t, std::vector<std::int64_t>>
        mDimValues;  // dimension -> measures
    std::unordered_map<std::int64_t, std::pair<std::int64_t, std::int64_t>> mDimLimits;
    std::unordered_map<std::int64_t, std::string> mZoneOf;                 // tolerance -> zone form
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> mCellsOf;  // face -> cells
    std::map<std::vector<std::int64_t>, std::string> mRegionOf;            // faces -> region
    std::set<std::string> mNames;
    std::size_t mNumUnplaced = 0;
    JsonValue mDatums = JsonValue::Array();
    JsonValue mTolerances = JsonValue::Array();
    JsonValue mDimensions = JsonValue::Array();
};

/// A value with its unit, in millimetres or degrees.
std::optional<double> PmiReader::Measure(std::int64_t Id) const {
    const PmiInstance* p_measure = mrFile.Find(Id);
    if (!p_measure)
        return std::nullopt;
    double value = 0.0;
    std::int64_t unit = 0;
    for (const std::string_view keyword : StepFile::Keywords(*p_measure)) {
        const bool item = keyword == "MEASURE_REPRESENTATION_ITEM";
        if (!item && !keyword.ends_with("MEASURE_WITH_UNIT"))
            continue;
        StepCursor args = StepFile::Args(*p_measure, keyword).value_or(StepCursor({}));
        // Alone, a representation item starts with its name.
        if (item && !args.SkipItems(1))
            continue;
        if (!args.Item() || !args.Real(value) || !args.Item() || !args.Ref(unit))
            continue;
        const double factor = step_unit_factor(mrFile, unit);
        if (!(factor > 0.0))
            return std::nullopt;
        return value *
               (mrFile.Is(unit, "PLANE_ANGLE_UNIT") ? factor * 180.0 / MathUtils::kPi : factor);
    }
    return std::nullopt;
}

void PmiReader::Index() {
    std::map<std::int64_t, std::size_t> body_of;  // a face's first body
    for (std::size_t b = 0, cell = 0; b < mrMesh.NumCellBlocks(); ++b) {
        const NDArray& r_faces = mrMesh.CellData("step:face", b);
        const bool bodies = mrMesh.HasCellData("step:body");
        for (std::size_t c = 0; c < r_faces.Size(); ++c, ++cell) {
            // A part placed several times has its callouts on the first.
            const std::int64_t face = read_int(r_faces, c);
            const auto body =
                static_cast<std::size_t>(bodies ? read_int(mrMesh.CellData("step:body", b), c) : 0);
            if (body_of.emplace(face, body).first->second == body)
                mCellsOf[face].push_back(static_cast<std::int64_t>(cell));
        }
    }
    for (const PmiInstance& r_instance : mrFile.Instances()) {
        const std::string_view keyword = r_instance.mKeyword;
        std::int64_t first = 0, second = 0;
        if (keyword == "GEOMETRIC_ITEM_SPECIFIC_USAGE" ||
            keyword == "ITEM_IDENTIFIED_REPRESENTATION_USAGE") {
            StepCursor args = StepFile::Args(r_instance, keyword).value_or(StepCursor({}));
            if (!args.SkipItems(2) || !args.Item() || !args.Ref(first) || !args.SkipItems(1) ||
                !args.Item())
                continue;
            std::vector<std::int64_t> items = args.Refs();
            if (items.empty() && args.Ref(second))
                items.push_back(second);
            auto& r_items = mItemsOf[first];
            r_items.insert(r_items.end(), items.begin(), items.end());
        } else if (keyword == "SHAPE_ASPECT_RELATIONSHIP" ||
                   keyword == "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP") {
            StepCursor args = StepFile::Args(r_instance, keyword).value_or(StepCursor({}));
            if (args.SkipItems(2) && args.Item() && args.Ref(first) && args.Item() &&
                args.Ref(second)) {
                mRelated[first].push_back(second);
                mRelating[second].push_back(first);
            }
        } else if (keyword == "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION") {
            StepCursor args = StepFile::Args(r_instance, keyword).value_or(StepCursor({}));
            if (!args.Item() || !args.Ref(first) || !args.Item() || !args.Ref(second))
                continue;
            if (auto values = mrFile.Args(second, "SHAPE_DIMENSION_REPRESENTATION");
                values && values->SkipItems(1) && values->Item())
                mDimValues[first] = values->Refs();
        } else if (keyword == "PLUS_MINUS_TOLERANCE") {
            StepCursor args = StepFile::Args(r_instance, keyword).value_or(StepCursor({}));
            if (!args.Item() || !args.Ref(first) || !args.Item() || !args.Ref(second))
                continue;
            std::int64_t lower = 0, upper = 0;
            if (auto range = mrFile.Args(first, "TOLERANCE_VALUE");
                range && range->Item() && range->Ref(lower) && range->Item() && range->Ref(upper))
                mDimLimits[second] = {lower, upper};
        } else if (keyword == "TOLERANCE_ZONE") {
            StepCursor args = StepFile::Args(r_instance, keyword).value_or(StepCursor({}));
            if (!args.SkipItems(4) || !args.Item())
                continue;
            const std::vector<std::int64_t> tolerances = args.Refs();
            std::string form;
            if (args.Item() && args.Ref(first))
                if (auto name = mrFile.Args(first, "TOLERANCE_ZONE_FORM"); name && name->Item())
                    name->String(form);
            for (const std::int64_t id : tolerances)
                mZoneOf[id] = form;
        }
    }
}

/// The faces @p Aspect is on: its own, else those of the aspects it is made of
/// or, for a datum, established by.
void PmiReader::Faces(std::int64_t Aspect, std::set<std::int64_t>& rOut, int Depth) const {
    if (Depth > 16)
        return;
    if (const auto it = mItemsOf.find(Aspect); it != mItemsOf.end()) {
        for (const std::int64_t item : it->second) {
            // A set of items is a list in one of its own.
            const PmiInstance* p_item = mrFile.Find(item);
            const bool set = p_item && (p_item->mKeyword == "SET_REPRESENTATION_ITEM" ||
                                        p_item->mKeyword == "COMPOUND_REPRESENTATION_ITEM");
            if (!set) {
                rOut.insert(step_linked_face(mrFile, item));
                continue;
            }
            StepCursor args = StepFile::Args(*p_item, p_item->mKeyword).value_or(StepCursor({}));
            if (args.SkipItems(1) && args.Item())
                for (const std::int64_t id : args.Refs())
                    rOut.insert(step_linked_face(mrFile, id));
        }
        return;
    }
    const auto& r_links = mrFile.Is(Aspect, "DATUM") ? mRelating : mRelated;
    if (const auto it = r_links.find(Aspect); it != r_links.end())
        for (const std::int64_t other : it->second)
            if (!mrFile.Is(other, "DATUM"))
                Faces(other, rOut, Depth + 1);
}

std::string PmiReader::RegionOf(std::int64_t Aspect, const std::string& rName) {
    std::set<std::int64_t> all;
    Faces(Aspect, all, 0);
    std::vector<std::int64_t> faces;
    for (const std::int64_t face : all)
        if (mCellsOf.count(face) != 0)
            faces.push_back(face);
    if (faces.empty())
        return {};
    if (const auto it = mRegionOf.find(faces); it != mRegionOf.end())
        return it->second;
    std::string name = "pmi:" + (rName.empty() ? "face" + std::to_string(faces[0]) : rName);
    if (rName.empty() && faces.size() > 1)
        name += "+" + std::to_string(faces.size() - 1);
    while (mrMesh.HasRegion(name, RegionKind::Cell))
        name += "_";
    std::vector<std::int64_t> cells;
    for (const std::int64_t face : faces) {
        const auto& r_cells = mCellsOf[face];
        cells.insert(cells.end(), r_cells.begin(), r_cells.end());
    }
    std::sort(cells.begin(), cells.end());
    NDArray entries(DType::Int64, {cells.size()});
    std::copy(cells.begin(), cells.end(), entries.As<std::int64_t>());
    mrMesh.AddRegion(Region(name, RegionKind::Cell, 2, faces[0], std::move(entries)));
    mRegionOf.emplace(std::move(faces), name);
    return name;
}

/// `rName`, or the type and a number; a name used before gets a number too.
std::string PmiReader::Unique(const std::string& rName, const char* pType) {
    std::string out = rName;
    for (std::size_t k = rName.empty() ? 1 : 2; out.empty() || mNames.count(out) != 0; ++k)
        out = (rName.empty() ? std::string(pType) : rName) + "_" + std::to_string(k);
    mNames.insert(out);
    return out;
}

/// The letter of a datum, or `A-B` for a common one.
std::string PmiReader::DatumText(std::int64_t Id, int Depth) const {
    const PmiInstance* p_instance = mrFile.Find(Id);
    std::string out;
    if (!p_instance || Depth > 8)
        return out;
    if (auto args = StepFile::Args(*p_instance, "DATUM")) {
        if (args->SkipItems(4) && args->Item())
            args->String(out);
        return out;
    }
    std::int64_t datum = 0;
    if (auto args = StepFile::Args(*p_instance, "DATUM_REFERENCE")) {  // (precedence, datum)
        if (args->SkipItems(1) && args->Item() && args->Ref(datum))
            out = DatumText(datum, Depth + 1);
        return out;
    }
    for (const char* p_keyword : {"DATUM_REFERENCE_COMPARTMENT", "DATUM_REFERENCE_ELEMENT"}) {
        auto args = StepFile::Args(*p_instance, p_keyword);
        if (!args || !args->SkipItems(4) || !args->Item())
            continue;
        if (args->Ref(datum))
            return DatumText(datum, Depth + 1);
        for (const std::int64_t id : args->Refs()) {  // COMMON_DATUM_LIST((...))
            const std::string text = DatumText(id, Depth + 1);
            out += (out.empty() || text.empty() ? "" : "-") + text;
        }
        return out;
    }
    return out;
}

void PmiReader::Datums() {
    std::map<std::string, std::int64_t> letters;  // sorted, the first of each
    for (const PmiInstance& r_instance : mrFile.Instances())
        if (StepFile::Is(r_instance, "DATUM"))
            if (const std::string letter = DatumText(r_instance.mId, 0); !letter.empty())
                letters.emplace(letter, r_instance.mId);
    for (const auto& [letter, id] : letters) {
        const std::string region = RegionOf(id, letter);
        mNumUnplaced += region.empty() ? 1U : 0U;
        JsonValue datum = JsonValue::Object();
        datum.Add("name", JsonValue::String(letter));
        datum.Add("region", JsonValue::String(region));
        mDatums.Push(std::move(datum));
    }
}

void PmiReader::Tolerance(const PmiInstance& rInstance, const char* pType) {
    // Alone, the tolerance holds the inherited parameters itself.
    const bool complex = rInstance.mKeyword.empty();
    auto args = StepFile::Args(
        rInstance, complex ? std::string_view("GEOMETRIC_TOLERANCE") : rInstance.mKeyword);
    std::int64_t magnitude = 0, aspect = 0;
    std::string name;
    if (!args || !args->Item())
        return;
    args->String(name);
    args->Skip();
    if (!args->SkipItems(1) || !args->Item() || !args->Ref(magnitude) || !args->Item())
        return;
    args->Ref(aspect);
    const std::optional<double> limit = Measure(magnitude);
    if (!limit)
        return;
    std::optional<StepCursor> with;
    if (complex)
        with = StepFile::Args(rInstance, "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE");
    else
        with = args;
    std::vector<std::string> datums, modifiers;
    if (with && with->Item())
        for (const std::int64_t id : with->Refs()) {
            std::vector<std::int64_t> compartments{id};
            if (auto system = mrFile.Args(id, "DATUM_SYSTEM"))
                compartments = system->SkipItems(4) && system->Item() ? system->Refs()
                                                                      : std::vector<std::int64_t>{};
            for (const std::int64_t compartment : compartments)
                if (std::string text = DatumText(compartment, 0); !text.empty())
                    datums.push_back(std::move(text));
        }
    if (auto list = StepFile::Args(rInstance, "GEOMETRIC_TOLERANCE_WITH_MODIFIERS");
        list && list->Item() && list->Open())
        while (list->Item()) {
            std::string_view modifier;
            if (list->Enum(modifier))
                modifiers.push_back(pmi_lower(modifier));
            list->Skip();
        }
    const std::string region = RegionOf(aspect, "");
    mNumUnplaced += region.empty() ? 1U : 0U;
    JsonValue out = JsonValue::Object();
    out.Add("name", JsonValue::String(Unique(name, pType)));
    out.Add("type", JsonValue::String(pType));
    out.Add("limit", JsonValue::Number(*limit));
    out.Add("region", JsonValue::String(region));
    out.Add("datums", pmi_names(datums));
    out.Add("modifiers", pmi_names(modifiers));
    const auto zone = mZoneOf.find(rInstance.mId);
    out.Add("zone", JsonValue::String(zone == mZoneOf.end() ? "" : zone->second));
    mTolerances.Push(std::move(out));
}

void PmiReader::Dimension(const PmiInstance& rInstance, std::string_view Keyword) {
    StepCursor args = StepFile::Args(rInstance, Keyword).value_or(StepCursor({}));
    const bool size = Keyword.ends_with("_SIZE");
    const bool angular = Keyword.starts_with("ANGULAR");
    std::string name;
    std::vector<std::int64_t> aspects;
    std::int64_t id = 0;
    if (size) {  // (aspect, name)
        if (args.Item() && args.Ref(id))
            aspects.push_back(id);
        if (args.Item())
            args.String(name);
    } else if (args.Item()) {  // (name, description, relating, related)
        args.String(name);
        args.Skip();
        if (args.SkipItems(1))
            while (aspects.size() < 2 && args.Item() && args.Ref(id))
                aspects.push_back(id);
    }
    const std::string label = pmi_lower(name);
    const std::string type = angular                                                ? "angle"
                             : label.find("diameter") != std::string::npos          ? "diameter"
                             : label.find("radius") != std::string::npos            ? "radius"
                             : !size || label.find("distance") != std::string::npos ? "distance"
                             : label.empty()                                        ? "size"
                                                                                    : label;
    // The nominal value and the limits, by the names of the measures.
    std::optional<double> nominal, lower, upper;
    for (const std::int64_t measure : mDimValues[rInstance.mId]) {
        const PmiInstance* p_measure = mrFile.Find(measure);
        std::string what;
        if (p_measure && p_measure->mKeyword.empty()) {
            if (auto item = StepFile::Args(*p_measure, "REPRESENTATION_ITEM"); item && item->Item())
                item->String(what);
        } else if (p_measure) {
            if (StepCursor item =
                    StepFile::Args(*p_measure, p_measure->mKeyword).value_or(StepCursor({}));
                item.Item())
                item.String(what);
        }
        const std::optional<double> value = Measure(measure);
        if (!value)
            continue;
        if (what == "upper limit")
            upper = value;
        else if (what == "lower limit")
            lower = value;
        else if (!nominal)
            nominal = value;
    }
    if (!nominal && lower && upper)
        nominal = 0.5 * (*lower + *upper);
    if (nominal) {
        lower = lower ? std::optional<double>(*lower - *nominal) : std::nullopt;
        upper = upper ? std::optional<double>(*upper - *nominal) : std::nullopt;
    }
    if (const auto it = mDimLimits.find(rInstance.mId); it != mDimLimits.end()) {
        lower = Measure(it->second.first);
        upper = Measure(it->second.second);
    }
    std::vector<std::string> regions;
    for (const std::int64_t aspect : aspects) {
        regions.push_back(RegionOf(aspect, ""));
        mNumUnplaced += regions.back().empty() ? 1U : 0U;
    }
    auto number = [](const std::optional<double>& rValue) {
        return rValue ? JsonValue::Number(*rValue) : JsonValue::Null();
    };
    JsonValue out = JsonValue::Object();
    out.Add("name", JsonValue::String(Unique("", type.c_str())));
    out.Add("type", JsonValue::String(type));
    out.Add("regions", pmi_names(regions));
    out.Add("nominal", number(nominal));
    out.Add("lower", number(lower));
    out.Add("upper", number(upper));
    mDimensions.Push(std::move(out));
}

void PmiReader::Read() {
    Index();
    Datums();
    for (const PmiInstance& r_instance : mrFile.Instances())
        for (const std::string_view keyword : StepFile::Keywords(r_instance)) {
            for (const auto& [name, p_type] : kPmiTolerances)
                if (keyword == name)
                    Tolerance(r_instance, p_type);
            if (keyword == "DIMENSIONAL_SIZE" || keyword == "ANGULAR_SIZE" ||
                keyword == "DIMENSIONAL_LOCATION" || keyword == "ANGULAR_LOCATION" ||
                keyword == "DIRECTED_DIMENSIONAL_LOCATION")
                Dimension(r_instance, keyword);
        }
    if (mDatums.mItems.empty() && mTolerances.mItems.empty() && mDimensions.mItems.empty())
        return;
    if (mNumUnplaced > 0)
        log::warn("step: {} callout reference(s) name no face of the mesh", mNumUnplaced);
    JsonValue table = JsonValue::Object();
    table.Add("datums", std::move(mDatums));
    table.Add("tolerances", std::move(mTolerances));
    table.Add("dimensions", std::move(mDimensions));
    const std::string text = write_json(table, 0);
    NDArray bytes(DType::UInt8, {text.size()});
    std::copy(text.begin(), text.end(), bytes.As<std::uint8_t>());
    mrMesh.AddFieldData(kStepPmiName, std::move(bytes));
}

}  // namespace

void attach_step_pmi(Mesh& rMesh, const StepFile& rFile) {
    if (rMesh.HasCellData("step:face"))
        PmiReader(rFile, rMesh).Read();
}

}  // namespace meshioplusplus::detail
