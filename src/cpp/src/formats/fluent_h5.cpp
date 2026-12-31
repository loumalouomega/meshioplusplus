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

// Ansys Fluent HDF5 case and data files. See formats/fluent_h5.hpp; twin of
// fluent_h5/_fluent_h5.py.

#ifdef MESHIOPLUSPLUS_HAS_HDF5

// External includes
#include <hdf5.h>

// System includes
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <filesystem>
#include <iterator>
#include <limits>
#include <map>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_set>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/formats/fluent_h5.hpp"
#include "meshioplusplus/detail/hdf5_util.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/log.hpp"
#include "../detail/fluent_case.hpp"
#include "../detail/library_lock.hpp"
#include "../detail/typed_view.hpp"

namespace meshioplusplus {

namespace {

// Names that are not the lower case of what follows "SV_": those of a legacy .dat.
const std::map<std::string, std::string>& flh5_names() {
    static const std::map<std::string, std::string> names = {
        {"BF_V", "body_forces"},
        {"D", "ted"},
        {"FLUX", "mass_flux"},
        {"H", "enthalpy"},
        {"HEAT_FLUX", "boundary_heat_flux"},
        {"K", "tke"},
        {"MU_T", "mu_turb"},
        {"O", "sdr"},
        {"P", "pressure"},
        {"RAD_HEAT_FLUX", "boundary_rad_heat_flux"},
        {"T", "temperature"},
        {"U", "x_velocity"},
        {"V", "y_velocity"},
        {"W", "z_velocity"},
        {"WALL_V", "wall_velocity"},
        {"WALL_YPLUS", "yplus"},
        {"WALL_YPLUS_UTAU", "yplus_utau"},
    };
    return names;
}

std::string flh5_lower(std::string Text) {
    std::transform(Text.begin(), Text.end(), Text.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return Text;
}

std::string flh5_field_name(const std::string& rName) {
    if (rName.rfind("SV_", 0) != 0)
        return rName;
    std::string base = rName.substr(3), suffix;
    for (const std::string s : {"_M1", "_M2", "_MEAN", "_RMS"})
        if (base.size() > s.size() && base.compare(base.size() - s.size(), s.size(), s) == 0) {
            base.resize(base.size() - s.size());
            suffix = flh5_lower(s);
            break;
        }
    const auto it = flh5_names().find(base);
    return (it != flh5_names().end() ? it->second : flh5_lower(base)) + suffix;
}

// An open object and its path, for messages.
struct Flh5Node {
    h5::Hid mId;
    std::string mPath;
};

[[noreturn]] void flh5_fail(const std::string& rWhat) {
    throw ReadError("Fluent HDF5: " + rWhat);
}

// Whether `rName` is a group or a dataset (`Kind`) under `Loc`.
bool flh5_has(hid_t Loc, const std::string& rName, H5O_type_t Kind) {
    for (std::size_t slash = rName.find('/'); slash != std::string::npos;
         slash = rName.find('/', slash + 1))
        if (!h5::exists(Loc, rName.substr(0, slash)))
            return false;
    if (!h5::exists(Loc, rName))
        return false;
    const h5::Hid object(H5Oopen(Loc, rName.c_str(), H5P_DEFAULT), H5Oclose);
    if (!object.Valid())
        return false;
    const H5I_type_t type = H5Iget_type(object);
    return Kind == H5O_TYPE_GROUP ? type == H5I_GROUP : type == H5I_DATASET;
}

Flh5Node flh5_group(const Flh5Node& rParent, const std::string& rName) {
    std::string path = rParent.mPath + "/" + rName;
    if (!flh5_has(rParent.mId, rName, H5O_TYPE_GROUP))
        flh5_fail("no group " + path);
    return {h5::open_group(rParent.mId, rName), std::move(path)};
}

NDArray flh5_read(const Flh5Node& rParent, const std::string& rName) {
    if (!flh5_has(rParent.mId, rName, H5O_TYPE_DATASET))
        flh5_fail("no dataset " + rParent.mPath + "/" + rName);
    return h5::read_dataset(rParent.mId, rName);
}

std::vector<std::int64_t> flh5_ints(const Flh5Node& rParent, const std::string& rName) {
    const NDArray a = flh5_read(rParent, rName);
    std::vector<std::int64_t> out(a.Size());
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = detail::read_int(a, i);
    return out;
}

std::int64_t flh5_attr(const Flh5Node& rNode, const std::string& rName) {
    if (!h5::has_attr(rNode.mId, rName))
        flh5_fail(rNode.mPath + " has no attribute " + rName);
    return h5::read_attr_int(rNode.mId, rName);
}

// The numbered children of a group, in number order.
std::vector<Flh5Node> flh5_sections(const Flh5Node& rGroup) {
    std::vector<std::pair<unsigned long, std::string>> names;
    for (const std::string& r : h5::group_links(rGroup.mId))
        if (r.size() < 10 &&
            std::all_of(r.begin(), r.end(), [](unsigned char c) { return std::isdigit(c) != 0; }))
            names.emplace_back(std::stoul(r), r);
    std::sort(names.begin(), names.end());
    std::vector<Flh5Node> out;
    for (const auto& [number, name] : names) {
        h5::Hid object(H5Oopen(rGroup.mId, name.c_str(), H5P_DEFAULT), H5Oclose);
        if (!object.Valid())
            flh5_fail("could not open " + rGroup.mPath + "/" + name);
        out.push_back({std::move(object), rGroup.mPath + "/" + name});
    }
    return out;
}

bool flh5_is_dataset(const Flh5Node& rNode) {
    return H5Iget_type(rNode.mId) == H5I_DATASET;
}

struct Flh5Range {
    std::int64_t mFirst, mLast;
    std::size_t Count() const { return static_cast<std::size_t>(mLast - mFirst + 1); }
};

// The 1-based id range of a section, checked against `Count` ids.
Flh5Range flh5_range(const Flh5Node& rNode, std::int64_t Count) {
    const Flh5Range r{flh5_attr(rNode, "minId"), flh5_attr(rNode, "maxId")};
    if (r.mFirst < 1 || r.mFirst > Count + 1 || r.mLast < r.mFirst - 1 || r.mLast > Count)
        flh5_fail(rNode.mPath + " has the ids " + std::to_string(r.mFirst) + " to " +
                  std::to_string(r.mLast) + " of " + std::to_string(Count));
    return r;
}

// The declared count of `rName`, which the sections of `rSections` must hold. `rHeld`
// is the number of rows of their datasets, so no count exceeds what the file stores.
std::int64_t flh5_count(const Flh5Node& rMesh, const std::string& rName, std::size_t Held) {
    const std::int64_t n = flh5_attr(rMesh, rName);
    if (n < 0 || static_cast<std::uint64_t>(n) > Held)
        flh5_fail(rMesh.mPath + " declares " + rName + " " + std::to_string(n) + ", and holds " +
                  std::to_string(Held));
    return n;
}

// The dataset of a section that is a dataset itself.
NDArray flh5_values(const Flh5Node& rNode) {
    if (!flh5_is_dataset(rNode))
        flh5_fail(rNode.mPath + " is not a dataset");
    return h5::read_dataset(rNode.mId, ".");
}

std::string flh5_string(const Flh5Node& rParent, const std::string& rName) {
    if (!flh5_has(rParent.mId, rName, H5O_TYPE_DATASET))
        return {};
    const h5::Hid dset(H5Dopen2(rParent.mId, rName.c_str(), H5P_DEFAULT), H5Dclose);
    const h5::Hid type(H5Dget_type(dset), H5Tclose);
    const h5::Hid space(H5Dget_space(dset), H5Sclose);
    if (H5Tget_class(type) != H5T_STRING || H5Tis_variable_str(type) > 0 ||
        H5Sget_simple_extent_npoints(space) != 1)
        return {};
    const std::size_t size = H5Tget_size(type);
    // The settings of a large case are a few megabytes.
    if (size == 0 || size > (std::size_t{1} << 28))
        return {};
    std::string text(size, '\0');
    if (H5Dread(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, text.data()) < 0)
        flh5_fail("could not read " + rParent.mPath + "/" + rName);
    text.resize(std::min(text.size(), text.find('\0')));
    return text;
}

// The rows of a `zoneTopology` group: id, first and last id, type (`Default` when the
// file leaves it out).
struct Flh5Zone {
    std::int64_t mId, mFirst, mLast, mType;
};

std::vector<Flh5Zone> flh5_zones(const Flh5Node& rTopology, std::int64_t Default) {
    const auto id = flh5_ints(rTopology, "id");
    const auto first = flh5_ints(rTopology, "minId");
    const auto last = flh5_ints(rTopology, "maxId");
    const auto type = flh5_has(rTopology.mId, "zoneType", H5O_TYPE_DATASET)
                          ? flh5_ints(rTopology, "zoneType")
                          : std::vector<std::int64_t>(id.size(), Default);
    if (first.size() != id.size() || last.size() != id.size() || type.size() != id.size())
        flh5_fail("the columns of " + rTopology.mPath + " differ in length");
    std::vector<Flh5Zone> out;
    for (std::size_t i = 0; i < id.size(); ++i)
        out.push_back({id[i], first[i], last[i], type[i]});
    return out;
}

// Zone names and types: of the "Thread Variables" settings, else the names the zone
// tables list.
void flh5_zone_names(const Flh5Node& rRoot, const Flh5Node& rCells, const Flh5Node& rFaces,
                     detail::FluentCase& rCase) {
    for (const Flh5Node* p : {&rCells, &rFaces}) {
        const std::string listed = flh5_string(*p, "name");
        if (listed.empty())
            continue;
        std::size_t at = 0;
        for (std::int64_t id : flh5_ints(*p, "id")) {
            if (at > listed.size())
                break;
            const std::size_t end = std::min(listed.find(';', at), listed.size());
            if (end > at)
                rCase.mNames[id] = listed.substr(at, end - at);
            at = end + 1;
        }
    }
    // (39 (id type name ...)( ... )) per zone.
    const std::string text = flh5_string(rRoot, "settings/Thread Variables");
    const std::string_view view = text;
    std::size_t p = 0;
    auto blanks = [&] {
        while (p < view.size() && std::isspace(static_cast<unsigned char>(view[p])))
            ++p;
    };
    auto token = [&] {
        blanks();
        const std::size_t start = p;
        while (p < view.size() && !std::isspace(static_cast<unsigned char>(view[p])) &&
               view[p] != '(' && view[p] != ')')
            ++p;
        return view.substr(start, p - start);
    };
    while ((p = view.find('(', p)) != std::string_view::npos) {
        const std::size_t open = ++p;
        const std::string_view index = token();
        blanks();
        if ((index != "39" && index != "45") || p >= view.size() || view[p] != '(') {
            p = open;
            continue;
        }
        ++p;
        const std::string_view id = token(), type = token(), name = token();
        if (id.empty() || id.size() > 18 || type.empty() || name.empty() ||
            !std::all_of(id.begin(), id.end(),
                         [](unsigned char c) { return std::isdigit(c) != 0; })) {
            p = open;
            continue;
        }
        rCase.mNames[std::stoll(std::string(id))] = std::string(name);
        rCase.mZoneTypes[std::string(name)] = std::string(type);
    }
}

// The cell on one side of every face, 0 where there is none.
std::vector<std::int64_t> flh5_owners(const Flh5Node& rFaces, const std::string& rName,
                                      std::int64_t Count) {
    std::vector<std::int64_t> out(static_cast<std::size_t>(Count), 0);
    if (!h5::exists(rFaces.mId, rName))
        return out;
    for (const Flh5Node& s : flh5_sections(flh5_group(rFaces, rName))) {
        const Flh5Range r = flh5_range(s, Count);
        const NDArray values = flh5_values(s);
        if (values.Size() != r.Count())
            flh5_fail(s.mPath + " does not match its id range");
        for (std::size_t i = 0; i < r.Count(); ++i)
            out[static_cast<std::size_t>(r.mFirst - 1) + i] = detail::read_int(values, i);
    }
    return out;
}

// Refined id -> the ids that replace it, of a `tree` group.
std::unordered_map<std::int64_t, std::vector<std::int64_t>> flh5_tree(const Flh5Node& rParent,
                                                                      std::int64_t Count) {
    std::unordered_map<std::int64_t, std::vector<std::int64_t>> out;
    if (!h5::exists(rParent.mId, "tree"))
        return out;
    for (const Flh5Node& s : flh5_sections(flh5_group(rParent, "tree"))) {
        const Flh5Range r = flh5_range(s, Count);
        const auto nkids = flh5_ints(s, "nkids");
        const auto kids = flh5_ints(s, "kids");
        if (nkids.size() != r.Count())
            flh5_fail(s.mPath + " does not match its id range");
        std::size_t at = 0;
        for (std::size_t i = 0; i < nkids.size(); ++i) {
            if (nkids[i] < 0 || static_cast<std::uint64_t>(nkids[i]) > kids.size() - at)
                flh5_fail(s.mPath + " names more children than it holds");
            const auto n = static_cast<std::size_t>(nkids[i]);
            const auto begin = kids.begin() + static_cast<std::ptrdiff_t>(at);
            out[r.mFirst + static_cast<std::int64_t>(i)].assign(
                begin, begin + static_cast<std::ptrdiff_t>(n));
            at += n;
        }
    }
    return out;
}

// The faces of a non-conformal interface: pieces of the two boundary zones that meet
// there, which the cells keep instead.
std::vector<bool> flh5_mapped(const Flh5Node& rFaces, std::int64_t Count) {
    std::vector<bool> out(static_cast<std::size_t>(Count) + 1, false);
    if (!flh5_has(rFaces.mId, "interface/nciTopology", H5O_TYPE_DATASET))
        return out;
    const NDArray rows = flh5_read(rFaces, "interface/nciTopology");
    if (rows.Shape().size() != 2 || rows.Shape()[1] < 3)
        flh5_fail("a malformed nciTopology");
    const std::size_t width = rows.Shape()[1];
    for (std::size_t r = 0; r < rows.Shape()[0]; ++r) {
        const std::int64_t first = std::max<std::int64_t>(detail::read_int(rows, r * width + 1), 0);
        const std::int64_t last = std::min(detail::read_int(rows, r * width + 2), Count);
        for (std::int64_t i = first; i <= last; ++i)
            out[static_cast<std::size_t>(i)] = true;
    }
    return out;
}

// The nodes of every face as one list and its offsets.
struct Flh5FaceNodes {
    std::vector<std::int64_t> mNodes;
    std::vector<std::size_t> mFirst;  // per face; a face with none has mCount 0
    std::vector<std::uint32_t> mCount;
};

Flh5FaceNodes flh5_face_nodes(const std::vector<Flh5Node>& rSections, std::int64_t NumFaces,
                              std::int64_t NumPoints) {
    Flh5FaceNodes out;
    out.mFirst.assign(static_cast<std::size_t>(NumFaces), 0);
    out.mCount.assign(static_cast<std::size_t>(NumFaces), 0);
    for (const Flh5Node& s : rSections) {
        const Flh5Range r = flh5_range(s, NumFaces);
        const auto nnodes = flh5_ints(s, "nnodes");
        const auto nodes = flh5_ints(s, "nodes");
        if (nnodes.size() != r.Count())
            flh5_fail(s.mPath + " does not match its id range");
        for (std::int64_t n : nodes)
            if (n < 1 || n > NumPoints)
                flh5_fail("a face names a node outside the mesh");
        const std::size_t base = out.mNodes.size();
        std::size_t at = 0;
        for (std::size_t i = 0; i < nnodes.size(); ++i) {
            if (nnodes[i] < 0 || static_cast<std::uint64_t>(nnodes[i]) > nodes.size() - at)
                flh5_fail(s.mPath + " names more nodes than it holds");
            const std::size_t face = static_cast<std::size_t>(r.mFirst - 1) + i;
            out.mFirst[face] = base + at;
            out.mCount[face] = static_cast<std::uint32_t>(nnodes[i]);
            at += static_cast<std::size_t>(nnodes[i]);
        }
        if (at != nodes.size())
            flh5_fail(s.mPath + " does not match its id range");
        out.mNodes.insert(out.mNodes.end(), nodes.begin(), nodes.end());
    }
    return out;
}

NDArray flh5_points(const Flh5Node& rMesh, std::int64_t Dim) {
    const auto sections = flh5_sections(flh5_group(rMesh, "nodes/coords"));
    std::size_t held = 0;
    for (const Flh5Node& s : sections)
        if (flh5_is_dataset(s))
            held += h5::dataset_shape(s.mId, ".")[0];
    const std::int64_t n = flh5_count(rMesh, "nodeCount", held);
    const auto dim = static_cast<std::size_t>(Dim);
    std::vector<NDArray> parts;
    for (const Flh5Node& s : sections) {
        parts.push_back(flh5_values(s));
        const Flh5Range r = flh5_range(s, n);
        const auto& shape = parts.back().Shape();
        if (shape.size() != 2 || shape[0] != r.Count() || shape[1] != dim)
            flh5_fail(s.mPath + " does not match its id range");
    }
    NDArray points(DType::Float64, {static_cast<std::size_t>(n), dim});
    double* p = points.As<double>();
    std::fill(p, p + points.Size(), 0.0);
    for (std::size_t k = 0; k < parts.size(); ++k) {
        const Flh5Range r = flh5_range(sections[k], n);
        double* row = p + static_cast<std::size_t>(r.mFirst - 1) * dim;
        for (std::size_t i = 0; i < parts[k].Size(); ++i)
            row[i] = detail::read_double(parts[k], i);
    }
    return points;
}

void flh5_cells(const Flh5Node& rMesh, std::int64_t NumFaces, detail::FluentCase& rCase) {
    const Flh5Node cells = flh5_group(rMesh, "cells");
    const auto zones = flh5_zones(flh5_group(cells, "zoneTopology"), 1);
    // A cell has at least three faces, and a face two cells.
    const std::int64_t n = flh5_attr(rMesh, "cellCount");
    if (n < 0 || n > NumFaces)
        flh5_fail("a mesh of " + std::to_string(NumFaces) + " faces declares " + std::to_string(n) +
                  " cells");
    for (const Flh5Zone& z : zones) {
        if (z.mFirst < 1 || z.mLast > n)
            flh5_fail("a cell zone outside the mesh");
        rCase.mCellZones.push_back({z.mId, z.mFirst, z.mLast, z.mType});
    }
    if (h5::exists(cells.mId, "ctype"))
        for (const Flh5Node& s : flh5_sections(flh5_group(cells, "ctype"))) {
            const Flh5Range r = flh5_range(s, n);
            constexpr std::int64_t kPolyhedron = 7;
            if (flh5_has(s.mId, "cell-types", H5O_TYPE_DATASET)) {
                const auto types = flh5_ints(s, "cell-types");
                if (types.size() != r.Count())
                    flh5_fail(s.mPath + " does not match its id range");
                for (std::size_t i = 0; i < types.size(); ++i)
                    if (types[i] == kPolyhedron)
                        rCase.mPolyhedra.insert(r.mFirst + static_cast<std::int64_t>(i));
            } else if (flh5_attr(s, "elementType") == kPolyhedron) {
                for (std::int64_t i = r.mFirst; i <= r.mLast; ++i)
                    rCase.mPolyhedra.insert(i);
            }
        }
    for (const auto& [parent, kids] : flh5_tree(cells, n))
        rCase.mParents.insert(parent);
}

detail::FluentCase flh5_case(const Flh5Node& rRoot) {
    const Flh5Node mesh = flh5_group(rRoot, "meshes/1");
    if (flh5_has(rRoot.mId, "special/Overset_DCI", H5O_TYPE_GROUP))
        log::warn(
            "Fluent HDF5: an overset case; the cells its overset connectivity cuts away or "
            "overlaps are all read");
    detail::FluentCase out;
    out.mBase = 1;
    out.mDim = flh5_attr(mesh, "dimension");
    if (out.mDim != 2 && out.mDim != 3)
        flh5_fail("a mesh of dimension " + std::to_string(out.mDim));
    out.mPoints = flh5_points(mesh, out.mDim);
    const auto npoints = static_cast<std::int64_t>(out.mPoints.Shape()[0]);

    const Flh5Node faces = flh5_group(mesh, "faces");
    const auto sections = flh5_sections(flh5_group(faces, "nodes"));
    std::size_t held = 0;
    for (const Flh5Node& s : sections)
        if (flh5_has(s.mId, "nnodes", H5O_TYPE_DATASET))
            held += h5::dataset_shape(s.mId, "nnodes")[0];
    const std::int64_t nfaces = flh5_count(mesh, "faceCount", held);
    const Flh5FaceNodes nodes = flh5_face_nodes(sections, nfaces, npoints);
    const auto c0 = flh5_owners(faces, "c0", nfaces);
    const auto c1 = flh5_owners(faces, "c1", nfaces);
    flh5_cells(mesh, nfaces, out);

    const std::vector<bool> mapped = flh5_mapped(faces, nfaces);
    const Flh5Node face_zones = flh5_group(faces, "zoneTopology");
    for (const Flh5Zone& z : flh5_zones(face_zones, 0)) {
        if (z.mFirst < 1 || z.mLast > nfaces)
            flh5_fail("a face zone outside the mesh");
        for (std::int64_t id = z.mFirst; id <= z.mLast; ++id) {
            const auto i = static_cast<std::size_t>(id - 1);
            if (nodes.mCount[i] == 0 || mapped[static_cast<std::size_t>(id)])
                continue;
            detail::FluentFace f{z.mId, z.mType, c0[i], c1[i], {}, id};
            const auto begin = nodes.mNodes.begin() + static_cast<std::ptrdiff_t>(nodes.mFirst[i]);
            f.mNodes.assign(begin, begin + static_cast<std::ptrdiff_t>(nodes.mCount[i]));
            out.mFaces.push_back(std::move(f));
        }
    }
    out.mTree = flh5_tree(faces, nfaces);
    flh5_zone_names(rRoot, flh5_group(mesh, "cells/zoneTopology"), face_zones, out);
    return out;
}

// One variable's sections, added to its field.
void flh5_add_field(const Flh5Node& rGroup, bool Cells, detail::FluentField& rField) {
    for (const Flh5Node& s : flh5_sections(rGroup)) {
        if (!flh5_is_dataset(s))
            continue;
        const auto shape = h5::dataset_shape(s.mId, ".");
        const h5::Hid type(H5Dget_type(s.mId), H5Tclose);
        const H5T_class_t cls = H5Tget_class(type);
        if (shape.size() > 2 || (cls != H5T_FLOAT && cls != H5T_INTEGER))
            continue;
        const std::int64_t first = flh5_attr(s, "minId"), last = flh5_attr(s, "maxId");
        if (first < 0 || last < first - 1 ||
            static_cast<std::uint64_t>(last - first + 1) != shape[0])
            flh5_fail(s.mPath + " does not match its id range");
        const std::size_t width = shape.size() == 1 ? 1 : shape[1];
        if (width == 0)
            continue;
        if (rField.mCell.empty() && rField.mFace.empty())
            rField.mWidth = width;
        else if (rField.mWidth != width)
            flh5_fail(s.mPath + " has " + std::to_string(width) +
                      " components, the rest of its field " + std::to_string(rField.mWidth));
        const NDArray values = h5::read_dataset(s.mId, ".");
        const std::size_t at = rField.mValues.size();
        rField.mValues.resize(at + values.Size());
        for (std::size_t i = 0; i < values.Size(); ++i)
            rField.mValues[at + i] = detail::read_double(values, i);
        (Cells ? rField.mCell : rField.mFace).push_back({first, last, at});
    }
}

std::map<std::string, detail::FluentField> flh5_data(const Flh5Node& rRoot) {
    std::map<std::string, detail::FluentField> fields;
    const Flh5Node results = flh5_group(rRoot, "results/1");
    for (const std::string& phase : h5::group_links(results.mId)) {
        if (phase.size() < 7 || phase.rfind("phase-", 0) != 0 ||
            !std::all_of(phase.begin() + 6, phase.end(),
                         [](unsigned char c) { return std::isdigit(c) != 0; }) ||
            !flh5_has(results.mId, phase, H5O_TYPE_GROUP))
            continue;
        const Flh5Node group = flh5_group(results, phase);
        for (const std::string side : {"cells", "faces"}) {
            if (!flh5_has(group.mId, side, H5O_TYPE_GROUP))
                continue;
            const Flh5Node values = flh5_group(group, side);
            for (const std::string& key : h5::group_links(values.mId)) {
                if (!flh5_has(values.mId, key, H5O_TYPE_GROUP))
                    continue;
                const std::string name =
                    (phase == "phase-1" ? std::string() : phase + ":") + flh5_field_name(key);
                detail::FluentField& field = fields[name];
                flh5_add_field(flh5_group(values, key), side == "cells", field);
                if (field.mCell.empty() && field.mFace.empty())
                    fields.erase(name);
            }
        }
    }
    return fields;
}

Flh5Node flh5_open(const std::string& rPath) {
    return {h5::open_file_read(rPath), ""};
}

// The `.dat.h5` beside a `.cas.h5`, or none.
std::string flh5_sibling(const std::string& rPath) {
    std::string data = detail::fluent_data_beside(rPath, ".h5");
    std::error_code ec;
    return std::filesystem::is_regular_file(data, ec) ? data : std::string();
}

// ---- writing ---------------------------------------------------------------------

// The dataset, or one of its phases, of an array: `SV_P` for `pressure`, the array's own
// name when the reader would not find it again in one of Fluent's. Empty when a dataset
// cannot have the name.
std::pair<std::string, std::string> flh5_dataset_name(const std::string& rName) {
    std::string phase = "phase-1", name = rName;
    const std::size_t colon = name.find(':');
    if (name.rfind("phase-", 0) == 0 && colon != std::string::npos && colon > 6 && colon < 12 &&
        name.find_first_not_of("0123456789", 6) == colon && name.compare(0, colon, phase) != 0) {
        phase = name.substr(0, colon);
        name = name.substr(colon + 1);
    }
    std::string upper = name;
    std::transform(upper.begin(), upper.end(), upper.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    std::string suffix;
    std::string base = upper;
    for (const std::string s : {"_M1", "_M2", "_MEAN", "_RMS"})
        if (base.size() > s.size() && base.compare(base.size() - s.size(), s.size(), s) == 0) {
            base.resize(base.size() - s.size());
            suffix = s;
            break;
        }
    for (const auto& [key, value] : flh5_names())
        if (value == flh5_lower(base))
            base = key;
    for (const std::string& r : {"SV_" + base + suffix, name})
        if (!r.empty() && r != "fields" && r != "." && r.find_first_of("/;") == std::string::npos &&
            flh5_field_name(r) == name)
            return {phase, r};
    return {phase, ""};
}

void flh5_check(herr_t Status, const std::string& rWhat) {
    if (Status < 0)
        throw WriteError("Fluent HDF5: could not write " + rWhat);
}

// An attribute of one value, as Fluent stores them: `(1,)`.
void flh5_put_attr(hid_t Loc, const char* pName, std::int64_t Value, hid_t Type) {
    const hsize_t one = 1;
    const h5::Hid space(H5Screate_simple(1, &one, nullptr), H5Sclose);
    const h5::Hid attr(H5Acreate2(Loc, pName, Type, space, H5P_DEFAULT, H5P_DEFAULT), H5Aclose);
    flh5_check(attr.Valid() ? H5Awrite(attr, H5T_NATIVE_INT64, &Value) : -1, pName);
}

void flh5_put_range(hid_t Loc, std::int64_t First, std::int64_t Last) {
    flh5_put_attr(Loc, "minId", First, H5T_STD_U64LE);
    flh5_put_attr(Loc, "maxId", Last, H5T_STD_U64LE);
}

// A dataset of one fixed-length string.
void flh5_put_string(hid_t Loc, const std::string& rName, const std::string& rText) {
    const hsize_t one = 1;
    const h5::Hid type(H5Tcopy(H5T_C_S1), H5Tclose);
    flh5_check(H5Tset_size(type, rText.size() + 1), rName);
    const h5::Hid space(H5Screate_simple(1, &one, nullptr), H5Sclose);
    const h5::Hid set(
        H5Dcreate2(Loc, rName.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
        H5Dclose);
    flh5_check(set.Valid() ? H5Dwrite(set, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, rText.c_str()) : -1,
               rName);
}

h5::Hid flh5_put_settings(hid_t File) {
    h5::Hid settings = h5::create_group(File, "settings");
    flh5_put_string(settings, "Origin", detail::provenance_lines(detail::SlotTier::SingleLine)[0]);
    flh5_put_string(settings, "Solver", "ANSYS_FLUENT");
    flh5_put_string(settings, "Version", "20.2");  // the layout is that version's
    return settings;
}

constexpr int kFlh5Gzip = 4;

// A dataset with its `chunkDim`, which Fluent stores beside each.
void flh5_put(hid_t Loc, const std::string& rName, const NDArray& rValues) {
    h5::write_dataset(Loc, rName, rValues, rValues.Size() == 0 ? -1 : kFlh5Gzip);
    const h5::Hid set(H5Dopen2(Loc, rName.c_str(), H5P_DEFAULT), H5Dclose);
    flh5_check(set, rName);
    flh5_put_attr(set, "chunkDim", static_cast<std::int64_t>(rValues.Shape()[0]), H5T_STD_U64LE);
}

template <class T>
void flh5_put_values(hid_t Loc, const std::string& rName, const std::vector<T>& rValues,
                     DType Type) {
    NDArray a = NDArray::Uninit(Type, {rValues.size()});
    std::copy(rValues.begin(), rValues.end(), a.As<T>());
    flh5_put(Loc, rName, a);
}

// The rows of a `zoneTopology`, one dataset per column.
void flh5_put_zones(hid_t Parent, const std::vector<detail::FluentOutZone>& rZones, int Dim,
                    const char* pTypeName, const std::vector<int>& rTypes) {
    const h5::Hid group = h5::create_group(Parent, "zoneTopology");
    std::vector<std::int32_t> id, type, element(rTypes.begin(), rTypes.end());
    const std::vector<std::int32_t> none(rZones.size(), 0);
    std::vector<std::uint64_t> first, last;
    std::string names;
    for (const detail::FluentOutZone& z : rZones) {
        if (z.mId > std::numeric_limits<std::int32_t>::max())
            throw WriteError("Fluent HDF5: a zone id does not fit 32 bits");
        id.push_back(static_cast<std::int32_t>(z.mId));
        type.push_back(static_cast<std::int32_t>(z.mCode));
        first.push_back(static_cast<std::uint64_t>(z.mFirst));
        last.push_back(static_cast<std::uint64_t>(z.mLast));
        names += (names.empty() ? "" : ";") + z.mName;
    }
    const bool faces = std::string_view(pTypeName) == "faceType";
    flh5_put_values(group, "id", id, DType::Int32);
    flh5_put_values(group, "dimension",
                    std::vector<std::uint64_t>(rZones.size(), static_cast<std::uint64_t>(Dim)),
                    DType::UInt64);
    flh5_put_values(group, "minId", first, DType::UInt64);
    flh5_put_values(group, "maxId", last, DType::UInt64);
    flh5_put_values(group, pTypeName, element, DType::Int32);
    flh5_put_values(group, "zoneType", type, DType::Int32);
    flh5_put_values(group, "childZoneId", none, DType::Int32);
    if (faces) {
        flh5_put_values(group, "shadowZoneId", none, DType::Int32);
        flh5_put_values(group, "flags", none, DType::Int32);
    }
    flh5_put_string(group, "fields",
                    faces ? "childZoneId;faceType;flags;shadowZoneId;zoneType;name"
                          : "cellType;childZoneId;zoneType;name");
    flh5_put_string(group, "name", names);
    flh5_put_attr(group, "nZones", static_cast<std::int64_t>(rZones.size()), H5T_STD_U64LE);
}

void flh5_put_nodes(hid_t MeshGroup, const Mesh& rMesh, int Dim) {
    const std::size_t n = rMesh.NumPoints(), pdim = rMesh.PointDim();
    const auto dim = static_cast<std::size_t>(Dim);
    const h5::Hid nodes = h5::create_group(MeshGroup, "nodes");
    const h5::Hid coords = h5::create_group(nodes, "coords");
    const detail::DoubleView from(rMesh.Points());
    NDArray to = NDArray::Uninit(DType::Float64, {n, dim});
    double* p = to.As<double>();
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t c = 0; c < dim; ++c)
            p[i * dim + c] = from[i * pdim + c];
    flh5_put(coords, "1", to);
    const h5::Hid set(H5Dopen2(coords, "1", H5P_DEFAULT), H5Dclose);
    flh5_put_range(set, 1, static_cast<std::int64_t>(n));
    const h5::Hid zones = h5::create_group(nodes, "zoneTopology");
    flh5_put_values(zones, "id", std::vector<std::int32_t>{1}, DType::Int32);
    flh5_put_values(zones, "dimension", std::vector<std::uint64_t>{dim}, DType::UInt64);
    flh5_put_values(zones, "minId", std::vector<std::uint64_t>{1}, DType::UInt64);
    flh5_put_values(zones, "maxId", std::vector<std::uint64_t>{n}, DType::UInt64);
    flh5_put_attr(zones, "nZones", 1, H5T_STD_U64LE);
}

void flh5_put_cells(hid_t MeshGroup, const detail::FluentOut& rOut) {
    const h5::Hid cells = h5::create_group(MeshGroup, "cells");
    const h5::Hid ctype = h5::create_group(cells, "ctype");
    std::vector<int> types;
    for (const detail::FluentOutZone& z : rOut.mCellZones) {
        types.push_back(rOut.ElementType(z));
        const h5::Hid section = h5::create_group(ctype, std::to_string(types.size()));
        flh5_put_attr(section, "elementType", types.back(), H5T_STD_I16LE);
        flh5_put_range(section, z.mFirst, z.mLast);
        if (types.back() == 0)
            flh5_put_values(section, "cell-types",
                            std::vector<std::int16_t>(rOut.mCellTypes.begin() + (z.mFirst - 1),
                                                      rOut.mCellTypes.begin() + z.mLast),
                            DType::Int16);
    }
    flh5_put_attr(ctype, "nSections", static_cast<std::int64_t>(types.size()), H5T_STD_U64LE);
    flh5_put_zones(cells, rOut.mCellZones, rOut.mDim, "cellType", types);
}

void flh5_put_faces(hid_t MeshGroup, const detail::FluentOut& rOut) {
    const h5::Hid faces = h5::create_group(MeshGroup, "faces");
    const auto count = static_cast<std::int64_t>(rOut.mFaces.size());
    std::vector<std::int16_t> nnodes;
    std::vector<std::uint32_t> nodes, c0;
    for (const detail::FluentOutFace& f : rOut.mFaces) {
        if (f.mNodes.size() > static_cast<std::size_t>(std::numeric_limits<std::int16_t>::max()))
            throw WriteError("Fluent HDF5: a face with more than 32,767 nodes");
        nnodes.push_back(static_cast<std::int16_t>(f.mNodes.size()));
        for (std::int64_t n : f.mNodes)
            nodes.push_back(static_cast<std::uint32_t>(n + 1));
        c0.push_back(static_cast<std::uint32_t>(f.mC0));
    }
    {
        const h5::Hid group = h5::create_group(faces, "nodes");
        const h5::Hid section = h5::create_group(group, "1");
        flh5_put_values(section, "nnodes", nnodes, DType::Int16);
        flh5_put_values(section, "nodes", nodes, DType::UInt32);
        flh5_put_range(section, 1, count);
        flh5_put_attr(group, "nSections", 1, H5T_STD_U64LE);
    }
    {
        const h5::Hid group = h5::create_group(faces, "c0");
        flh5_put_values(group, "1", c0, DType::UInt32);
        const h5::Hid set(H5Dopen2(group, "1", H5P_DEFAULT), H5Dclose);
        flh5_put_range(set, 1, count);
        flh5_put_attr(group, "nSections", 1, H5T_STD_U64LE);
    }
    // Only the interior faces have a cell on their other side.
    const h5::Hid group = h5::create_group(faces, "c1");
    std::int64_t sections = 0;
    for (const detail::FluentOutZone& z : rOut.mFaceZones) {
        if (z.mCode != detail::kFluentInterior)
            continue;
        std::vector<std::uint32_t> c1;
        for (std::int64_t f = z.mFirst; f <= z.mLast; ++f)
            c1.push_back(
                static_cast<std::uint32_t>(rOut.mFaces[static_cast<std::size_t>(f - 1)].mC1));
        const std::string name = std::to_string(++sections);
        flh5_put_values(group, name, c1, DType::UInt32);
        const h5::Hid set(H5Dopen2(group, name.c_str(), H5P_DEFAULT), H5Dclose);
        flh5_put_range(set, z.mFirst, z.mLast);
    }
    flh5_put_attr(group, "nSections", sections, H5T_STD_U64LE);
    std::vector<int> types;
    for (const detail::FluentOutZone& z : rOut.mFaceZones)
        types.push_back(rOut.FaceType(z));
    flh5_put_zones(faces, rOut.mFaceZones, rOut.mDim, "faceType", types);
}

// The values of one array on the zones that have any: a section for each run of zones
// whose ids follow one another.
void flh5_put_field(hid_t Side, const std::string& rName, const detail::FluentOutField& rField,
                    bool Cells, const std::vector<detail::FluentOutZone>& rZones) {
    const std::vector<double>& values = Cells ? rField.mCells : rField.mFaces;
    std::vector<std::pair<std::int64_t, std::int64_t>> runs;
    for (const detail::FluentOutZone& z : rZones) {
        if (!rField.Holds(values, z))
            continue;
        if (!runs.empty() && runs.back().second + 1 == z.mFirst)
            runs.back().second = z.mLast;
        else
            runs.emplace_back(z.mFirst, z.mLast);
    }
    if (runs.empty())
        return;
    const h5::Hid group = h5::create_group(Side, rName);
    std::int64_t sections = 0;
    for (const auto& [first, last] : runs) {
        const auto rows = static_cast<std::size_t>(last - first + 1);
        const std::size_t from = static_cast<std::size_t>(first - 1) * rField.mWidth;
        std::vector<std::size_t> shape = {rows};
        if (rField.mWidth > 1)
            shape.push_back(rField.mWidth);
        NDArray a = NDArray::Uninit(rField.mSingle ? DType::Float32 : DType::Float64, shape);
        for (std::size_t k = 0; k < rows * rField.mWidth; ++k) {
            if (rField.mSingle)
                a.As<float>()[k] = static_cast<float>(values[from + k]);
            else
                a.As<double>()[k] = values[from + k];
        }
        const std::string name = std::to_string(++sections);
        flh5_put(group, name, a);
        const h5::Hid set(H5Dopen2(group, name.c_str(), H5P_DEFAULT), H5Dclose);
        flh5_put_range(set, first, last);
    }
    flh5_put_attr(group, "nSections", sections, H5T_STD_U64LE);
}

// Phase, dataset and array of everything the data file holds.
using Flh5Names = std::map<std::string, std::map<std::string, std::string>>;

void flh5_put_data(const std::string& rPath, const std::string& rCase, const Mesh& rMesh,
                   const detail::FluentOut& rOut, const Flh5Names& rNames) {
    const h5::Hid file = h5::create_file(rPath);
    {
        const h5::Hid settings = flh5_put_settings(file);
        flh5_put_string(settings, "Case File", std::filesystem::path(rCase).filename().string());
        flh5_put_string(settings, "Data Variables", "(37 ())");
    }
    const h5::Hid results = h5::create_group(file, "results");
    flh5_put_attr(results, "version", 1, H5T_STD_I32LE);
    const h5::Hid run = h5::create_group(results, "1");
    flh5_put_attr(run, "version", 2, H5T_STD_I32LE);
    for (const auto& [phase, names] : rNames) {
        const h5::Hid group = h5::create_group(run, phase);
        flh5_put_attr(group, "phaseId", std::stoll(phase.substr(6)), H5T_STD_I16LE);
        const h5::Hid cells = h5::create_group(group, "cells");
        const h5::Hid faces = h5::create_group(group, "faces");
        for (const auto& [name, array] : names) {
            const detail::FluentOutField field = detail::fluent_out_field(rMesh, rOut, array);
            flh5_put_field(cells, name, field, true, rOut.mCellZones);
            flh5_put_field(faces, name, field, false, rOut.mFaceZones);
        }
        for (const h5::Hid* side : {&cells, &faces}) {
            std::string listed;
            for (const std::string& r : h5::group_links(*side))
                listed += r + ";";
            flh5_put_string(*side, "fields", listed);
            flh5_put_attr(*side, "version", 1, H5T_STD_I32LE);
        }
    }
}

}  // namespace

Mesh read_fluent_h5(const std::string& rPath, const AnsysReadOptions& rOptions) {
    detail::LibraryLock lock;
    const h5::SilenceErrors quiet;
    detail::FluentIds ids;
    Mesh mesh = detail::build_fluent_mesh(flh5_case(flh5_open(rPath)), ids);
    std::string data = rOptions.mData;
    if (data.empty() && rOptions.mSiblingData)
        data = flh5_sibling(rPath);
    if (!data.empty())
        detail::add_fluent_fields(mesh, ids, flh5_data(flh5_open(data)));
    return mesh;
}

void write_fluent_h5(const std::string& rPath, const Mesh& rMesh) {
    detail::LibraryLock lock;
    const h5::SilenceErrors quiet;
    const detail::FluentOut out = detail::fluent_case_of(rMesh);
    constexpr std::size_t limit = std::numeric_limits<std::uint32_t>::max();
    if (rMesh.NumPoints() >= limit || out.mCells.size() >= limit || out.mFaces.size() >= limit)
        throw WriteError("Fluent HDF5: an id does not fit 32 bits");

    // A case has its solution in the `.dat.h5` beside it, a `.msh.h5` none.
    std::string data = detail::fluent_data_beside(rPath, ".h5");
    Flh5Names names;
    std::vector<std::string> unknown;
    if (!data.empty())
        for (const std::string& array : detail::fluent_out_names(rMesh)) {
            const auto [phase, name] = flh5_dataset_name(array);
            if (name.empty() || !names[phase].emplace(name, array).second)
                unknown.push_back(array);
        }
    for (auto it = names.begin(); it != names.end();)
        it = it->second.empty() ? names.erase(it) : std::next(it);
    detail::fluent_out_report(rMesh, !data.empty(), unknown,
                              "a dataset cannot have the name of these arrays");
    if (names.empty()) {
        detail::fluent_out_stale(data);
        data.clear();
    }

    {
        const h5::Hid file = h5::create_file(rPath);
        const h5::Hid meshes = h5::create_group(file, "meshes");
        const h5::Hid mesh = h5::create_group(meshes, "1");
        flh5_put_attr(mesh, "dimension", out.mDim, H5T_STD_I32LE);
        flh5_put_attr(mesh, "version", 2, H5T_STD_I32LE);
        const std::pair<const char*, std::size_t> counts[] = {
            {"node", rMesh.NumPoints()}, {"face", out.mFaces.size()}, {"cell", out.mCells.size()}};
        for (const auto& [what, count] : counts) {
            flh5_put_attr(mesh, (std::string(what) + "Count").c_str(),
                          static_cast<std::int64_t>(count), H5T_STD_U64LE);
            flh5_put_attr(mesh, (std::string(what) + "Offset").c_str(), 0, H5T_STD_U64LE);
        }
        flh5_put_nodes(mesh, rMesh, out.mDim);
        flh5_put_faces(mesh, out);
        flh5_put_cells(mesh, out);
        const h5::Hid settings = flh5_put_settings(file);
        flh5_put_string(settings, "Cortex Variables", "(38 ())");
        flh5_put_string(settings, "Domain Variables", "(64 ())");
        flh5_put_string(settings, "Rampant Variables", "(37 ())");
        flh5_put_string(settings, "TGrid Variables", "(60 ())");
        std::string threads;
        for (const auto* zones : {&out.mCellZones, &out.mFaceZones})
            for (const detail::FluentOutZone& z : *zones)
                threads += (threads.empty() ? "(39 (" : "\n(39 (") + std::to_string(z.mId) + " " +
                           z.mType + " " + z.mName + " 1)(\n))";
        flh5_put_string(settings, "Thread Variables", threads);
    }
    if (!data.empty())
        flh5_put_data(data, rPath, rMesh, out, names);
}

}  // namespace meshioplusplus

#endif  // MESHIOPLUSPLUS_HAS_HDF5
