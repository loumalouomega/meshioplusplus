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
#include <map>
#include <stdexcept>
#include <utility>

// Project includes
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/value_io.hpp"

// Project includes (private, not installed)
#include "cell_classes.hpp"

namespace meshioplusplus::detail {

namespace {

/// The integer cell_data names read as materials when the caller names none.
constexpr const char* kCellcMaterials[] = {"octree_mesh:material", "medit:ref", "gmsh:physical",
                                           "gmsh:geometrical", "cell_tags"};

}  // namespace

CellClasses read_cell_classes(const Mesh& rMesh, const std::vector<std::string>& rMaterialArrays,
                              const std::string& rPrefix) {
    CellClasses out;
    const std::vector<std::int64_t> bases = block_bases(rMesh);
    const std::size_t total = static_cast<std::size_t>(total_cells(bases));

    const auto quoted = [&](const std::string& rName) {
        std::string text = rPrefix;
        text.append("material array '").append(rName).append("'");
        return text;
    };
    // Material arrays: the caller's, or the known names present.
    if (!rMaterialArrays.empty()) {
        for (const std::string& name : rMaterialArrays)
            if (!rMesh.HasCellData(name))
                throw std::invalid_argument(quoted(name) + " is not a cell_data array");
        out.mMaterialNames = rMaterialArrays;
    } else {
        for (const char* name : kCellcMaterials)
            if (rMesh.HasCellData(name))
                out.mMaterialNames.emplace_back(name);
    }
    for (const std::string& name : out.mMaterialNames) {
        if (rMesh.CellDataNumBlocks(name) != rMesh.NumCellBlocks())
            throw std::invalid_argument(quoted(name) + " does not have one entry per block");
        for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
            const NDArray& a = rMesh.CellData(name, b);
            if (is_float_dtype(a.Dtype()) || rows(a) != rMesh.Cells(b).NumCells() ||
                (a.Size() != rows(a)))
                throw std::invalid_argument(quoted(name) + " must be one integer per cell");
        }
    }

    // Cell-region memberships.
    std::vector<std::vector<std::int32_t>> regions_of(total);
    for (std::size_t r = 0; r < rMesh.NumRegions(); ++r) {
        const Region& reg = rMesh.Region(r);
        if (reg.mKind != RegionKind::Cell)
            continue;
        const std::int64_t* e = reg.Entries();
        for (std::size_t i = 0; i < reg.NumEntries(); ++i)
            if (e[i] >= 0 && static_cast<std::size_t>(e[i]) < total)
                regions_of[static_cast<std::size_t>(e[i])].push_back(static_cast<std::int32_t>(r));
    }

    out.mClassOfCell.assign(total, 0);
    std::map<std::vector<std::int64_t>, std::int32_t> ids;
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const std::size_t nc = rMesh.Cells(b).NumCells();
        std::vector<const NDArray*> mats;
        mats.reserve(out.mMaterialNames.size());
        for (const std::string& name : out.mMaterialNames)
            mats.push_back(&rMesh.CellData(name, b));
        for (std::size_t c = 0; c < nc; ++c) {
            const std::size_t g = static_cast<std::size_t>(bases[b]) + c;
            std::vector<std::int64_t> key{static_cast<std::int64_t>(b)};
            for (const std::int32_t r : regions_of[g])
                key.push_back(r);
            key.push_back(-1);
            std::vector<std::int64_t> values;
            values.reserve(mats.size());
            for (const NDArray* a : mats)
                values.push_back(read_int(*a, c));
            key.insert(key.end(), values.begin(), values.end());
            const auto it = ids.find(key);
            if (it != ids.end()) {
                out.mClassOfCell[g] = it->second;
                continue;
            }
            const std::int32_t id = static_cast<std::int32_t>(out.mClasses.size());
            ids.emplace(key, id);
            CellClass cls;
            cls.mBlock = b;
            cls.mRegions = regions_of[g];
            cls.mMaterials = values;
            cls.mRepresentative = static_cast<std::int64_t>(c);
            cls.mLabel = "block " + std::to_string(b);
            for (const std::int32_t r : cls.mRegions)
                cls.mLabel += " " + rMesh.Region(static_cast<std::size_t>(r)).mName;
            for (std::size_t m = 0; m < values.size(); ++m)
                cls.mLabel += " " + out.mMaterialNames[m] + "=" + std::to_string(values[m]);
            out.mClasses.push_back(std::move(cls));
            out.mClassOfCell[g] = id;
        }
    }
    return out;
}

}  // namespace meshioplusplus::detail
