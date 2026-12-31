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
// VTK XML PartitionedDataSetCollection (.vtpc). Reuses `pindex_common.hpp`
// (`pidx`). Anonymous-namespace helpers are prefixed `vtpc_`, for the
// amalgamation. The layout is the one vtkXMLPartitionedDataSetCollectionWriter
// (VTK 9.7) writes; the assembly is vtkDataAssembly's own XML, base64-encoded.

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes
#include "pugixml.hpp"

// Project includes
#include "meshioplusplus/formats/vtpc.hpp"
#include "pindex_common.hpp"
#include "../detail/text_utils.hpp"
#include "../detail/region_tree.hpp"
#include "meshioplusplus/detail/cell_index.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/subset.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/log.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;

/// vtkDataAssembly has no limit; a file nested deeper than this is refused rather
/// than recursed into.
constexpr std::size_t kVtpcMaxDepth = 256;

struct VtpcFile {
    fs::path mPath;
    std::int64_t mPartition = 0;
    std::size_t mDataset = 0;  ///< position in `VtpcIndex::mNames`
};

/// An assembly node that is a region.
struct VtpcNode {
    std::string mPath;
    int mDim = -1;
    std::int64_t mTag = -1;
    std::vector<std::size_t> mDatasets;  ///< positions, sorted
};

struct VtpcIndex {
    std::vector<std::string> mNames;  ///< each dataset's own, may be empty
    std::vector<VtpcFile> mFiles;     ///< in dataset, then partition order
    std::vector<VtpcNode> mNodes;
    std::vector<std::string> mEmptyNodes;
    bool mHasAssembly = false;
};

/// `rName` as vtkDataAssembly allows a node to be called
/// (`vtkDataAssembly::MakeValidNodeName`), and never the reserved `dataset`.
std::string vtpc_node_name(const std::string& rName) {
    const auto is_letter = [](char C) { return (C >= 'a' && C <= 'z') || (C >= 'A' && C <= 'Z'); };
    std::string out;
    for (const char c : rName)
        if (is_letter(c) || (c >= '0' && c <= '9') || c == '_' || c == '-' || c == '.')
            out += c;
    if (out.empty() || out == "dataset" || (!is_letter(out[0]) && out[0] != '_'))
        out.insert(out.begin(), '_');
    return out;
}

/// Read the node `rNode` and what is below it. Returns whether there is anything.
bool vtpc_walk_assembly(const pugi::xml_node& rNode, const std::string& rParent, bool IsRoot,
                        const std::map<std::int64_t, std::size_t>& rPositions, std::size_t Depth,
                        VtpcIndex& rIndex, std::set<std::string>& rCovered,
                        const std::string& rFile) {
    if (Depth > kVtpcMaxDepth)
        throw ReadError("meshio++: vtpc: the DataAssembly is nested deeper than " +
                        std::to_string(kVtpcMaxDepth) + " levels: " + rFile);
    VtpcNode node;
    const std::string label = rNode.attribute("label").as_string("");
    const std::string shown = label.empty() ? std::string(rNode.name()) : label;
    if (!IsRoot)
        node.mPath = rParent.empty() ? shown : rParent + "/" + shown;
    bool any_child = false;
    for (const pugi::xml_node child : rNode.children()) {
        if (child.type() != pugi::node_element)
            continue;
        if (std::string(child.name()) != "dataset")
            continue;
        const std::int64_t id = child.attribute("id").as_llong(-1);
        const auto it = rPositions.find(id);
        if (it == rPositions.end()) {
            log::warn(
                "meshio++: vtpc: assembly node '{}' lists dataset {}, which the file does not have",
                node.mPath, id);
            continue;
        }
        node.mDatasets.push_back(it->second);
        if (!IsRoot)
            for (const std::string& name : {shown, std::string(rNode.name())})
                rCovered.insert(std::to_string(it->second) + ":" + name);
    }
    std::sort(node.mDatasets.begin(), node.mDatasets.end());
    node.mDatasets.erase(std::unique(node.mDatasets.begin(), node.mDatasets.end()),
                         node.mDatasets.end());
    const bool is_region =
        !node.mDatasets.empty() || std::string(rNode.attribute("kind").as_string("")) == "cell";
    if (is_region && !IsRoot) {
        node.mDim = rNode.attribute("dim").as_int(-1);
        node.mTag = rNode.attribute("tag").as_llong(-1);
        rIndex.mNodes.push_back(node);
    }
    for (const pugi::xml_node child : rNode.children())
        if (child.type() == pugi::node_element && std::string(child.name()) != "dataset") {
            vtpc_walk_assembly(child, node.mPath, false, rPositions, Depth + 1, rIndex, rCovered,
                               rFile);
            any_child = true;
        }
    if (!is_region && !any_child && !IsRoot)
        rIndex.mEmptyNodes.push_back(node.mPath);
    return is_region || any_child;
}

VtpcIndex vtpc_parse_index(const std::string& rPath) {
    pugi::xml_document doc;
    const pugi::xml_parse_result parsed = doc.load_file(rPath.c_str());
    if (!parsed)
        throw ReadError("Could not parse .vtpc XML: " + rPath + ": " + parsed.description());
    const pugi::xml_node root = doc.child("VTKFile");
    if (!root)
        throw ReadError("Expected tag 'VTKFile': " + rPath);
    if (std::string(root.attribute("type").as_string()) != "vtkPartitionedDataSetCollection")
        throw ReadError("Expected type vtkPartitionedDataSetCollection: " + rPath);
    const pugi::xml_node pdc = root.child("vtkPartitionedDataSetCollection");
    if (!pdc)
        throw ReadError("Expected tag 'vtkPartitionedDataSetCollection': " + rPath);

    VtpcIndex out;
    std::map<std::int64_t, std::size_t> positions;
    for (const pugi::xml_node ds : pdc.children("Partitions")) {
        const std::size_t at = out.mNames.size();
        positions.emplace(ds.attribute("index").as_llong(static_cast<long long>(at)), at);
        out.mNames.emplace_back(ds.attribute("name").as_string(""));
        std::int64_t seq = 0;
        for (const pugi::xml_node file : ds.children("DataSet")) {
            VtpcFile f;
            f.mPath =
                pidx::resolve_path(rPath, file.attribute("file").as_string(""), "vtpc", "file");
            f.mPartition = file.attribute("index").as_llong(seq);
            f.mDataset = at;
            out.mFiles.push_back(std::move(f));
            ++seq;
        }
    }

    std::set<std::string> covered;
    if (const pugi::xml_node da = pdc.child("DataAssembly")) {
        // VTK encodes the tree's own document; one written in place is read too.
        pugi::xml_document tree;
        pugi::xml_node top;
        const std::string text = da.text().as_string("");
        if (std::string(da.attribute("encoding").as_string("")) == "base64" ||
            (!da.first_element_by_path("*") && text.find('<') == std::string::npos)) {
            const std::vector<unsigned char> bytes = detail::b64decode(text.data(), text.size());
            const pugi::xml_parse_result ok = tree.load_buffer(bytes.data(), bytes.size());
            if (!ok)
                throw ReadError("Could not parse the DataAssembly of " + rPath + ": " +
                                ok.description());
            top = tree.document_element();
        } else {
            for (const pugi::xml_node child : da.children())
                if (child.type() == pugi::node_element) {
                    top = child;
                    break;
                }
        }
        if (top) {
            out.mHasAssembly = true;
            vtpc_walk_assembly(top, "", true, positions, 0, out, covered, rPath);
        }
    }
    // A dataset's own name is a region where no node above it says the same.
    const bool several = out.mNames.size() > 1;
    for (std::size_t i = 0; i < out.mNames.size(); ++i) {
        VtpcNode own;
        own.mPath = out.mNames[i];
        own.mDatasets = {i};
        if (own.mPath.empty()) {
            if (out.mHasAssembly || !several)
                continue;
            own.mPath = "block_" + std::to_string(i);
        } else if (covered.count(std::to_string(i) + ":" + own.mPath) != 0 ||
                   covered.count(std::to_string(i) + ":" + vtpc_node_name(own.mPath)) != 0) {
            continue;
        }
        out.mNodes.push_back(std::move(own));
    }
    return out;
}

/// One partitioned dataset to write.
struct VtpcAtom {
    std::string mName;
    std::vector<std::int64_t> mCells;  ///< global, ascending
};

/// The assembly while it is built: VTK's node names need not be the labels.
struct VtpcOutNode {
    std::string mLabel;
    std::string mAttributes;
    std::vector<std::size_t> mDatasets;
    std::vector<VtpcOutNode> mChildren;
    bool mIsRegion = false;
};

VtpcOutNode& vtpc_out_node(VtpcOutNode& rRoot, const std::vector<std::string>& rSegments,
                           bool NewLeaf) {
    VtpcOutNode* cur = &rRoot;
    for (std::size_t d = 0; d < rSegments.size(); ++d) {
        const bool leaf = NewLeaf && d + 1 == rSegments.size();
        auto it =
            std::find_if(cur->mChildren.begin(), cur->mChildren.end(), [&](const VtpcOutNode& rN) {
                return rN.mLabel == rSegments[d] && !(leaf && rN.mIsRegion);
            });
        if (it == cur->mChildren.end()) {
            VtpcOutNode child;
            child.mLabel = rSegments[d];
            cur->mChildren.push_back(std::move(child));
            it = cur->mChildren.end() - 1;
        }
        cur = &*it;
    }
    return *cur;
}

void vtpc_render(const VtpcOutNode& rNode, const std::string& rName, std::size_t Depth,
                 int& rNextId, std::string& rOut) {
    const std::string pad(2 * Depth, ' ');
    rOut += pad + "<" + rName;
    if (Depth == 0)
        rOut += " type=\"vtkDataAssembly\" version=\"1.0\"";
    rOut += " id=\"" + std::to_string(rNextId++) + "\"";
    if (Depth > 0)
        rOut += " label=\"" + detail::TextUtils::XmlEscape(rNode.mLabel) + "\"" + rNode.mAttributes;
    if (rNode.mDatasets.empty() && rNode.mChildren.empty()) {
        rOut += "/>\n";
        return;
    }
    rOut += ">\n";
    for (const std::size_t id : rNode.mDatasets)
        rOut += pad + "  <dataset id=\"" + std::to_string(id) + "\"/>\n";
    std::set<std::string> used;
    for (const VtpcOutNode& child : rNode.mChildren) {
        const std::string base = vtpc_node_name(child.mLabel);
        std::string name = base;
        for (int k = 1; !used.insert(name).second; ++k)
            name = base + "_" + std::to_string(k);
        vtpc_render(child, name, Depth + 1, rNextId, rOut);
    }
    rOut += pad + "</" + rName + ">\n";
}

/// The cells by the set of cell regions they are in, in the order of each set's first
/// cell, and the assembly over them.
std::vector<VtpcAtom> vtpc_atoms(const Mesh& rMesh, VtpcOutNode& rAssembly) {
    const std::size_t total = static_cast<std::size_t>(detail::block_bases(rMesh).back());
    std::vector<const Region*> regions;
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i)
        if (rMesh.Region(i).mKind == RegionKind::Cell)
            regions.push_back(&rMesh.Region(i));

    // Partition refinement: a region moves its cells of each class to a new class.
    std::vector<std::size_t> label(total, 0), moved(total, 0);
    std::size_t next = 1;
    for (std::size_t r = 0; r < regions.size(); ++r) {
        std::unordered_map<std::size_t, std::size_t> to;
        const std::int64_t* e = regions[r]->Entries();
        for (std::size_t k = 0; k < regions[r]->NumEntries(); ++k) {
            if (e[k] < 0 || static_cast<std::size_t>(e[k]) >= total)
                throw WriteError("meshio++: vtpc: region '" + regions[r]->mName +
                                 "' names a cell the mesh does not have");
            const std::size_t c = static_cast<std::size_t>(e[k]);
            if (moved[c] == r + 1)
                continue;
            moved[c] = r + 1;
            const auto it = to.emplace(label[c], next);
            next += it.second ? 1 : 0;
            label[c] = it.first->second;
        }
    }
    std::vector<VtpcAtom> atoms;
    std::vector<std::size_t> number(next, 0);  // class -> atom + 1
    for (std::size_t c = 0; c < total; ++c) {
        std::size_t& n = number[label[c]];
        if (n == 0) {
            atoms.emplace_back();
            n = atoms.size();
        }
        atoms[n - 1].mCells.push_back(static_cast<std::int64_t>(c));
    }
    if (atoms.empty())
        atoms.emplace_back();

    std::vector<std::size_t> smallest(atoms.size(), 0);
    for (std::size_t r = 0; r < regions.size(); ++r) {
        const Region& reg = *regions[r];
        std::set<std::size_t> of;
        for (std::size_t k = 0; k < reg.NumEntries(); ++k)
            of.insert(number[label[static_cast<std::size_t>(reg.Entries()[k])]] - 1);
        std::vector<std::string> segments = detail::split_region_path(reg.mName);
        if (segments.empty())
            segments.push_back("region_" + std::to_string(r));
        VtpcOutNode& node = vtpc_out_node(rAssembly, segments, true);
        node.mIsRegion = true;
        node.mAttributes = " kind=\"cell\"";
        if (reg.mDim != -1)
            node.mAttributes += " dim=\"" + std::to_string(reg.mDim) + "\"";
        if (reg.mTag != -1)
            node.mAttributes += " tag=\"" + std::to_string(reg.mTag) + "\"";
        node.mDatasets.assign(of.begin(), of.end());
        // A dataset is called after the smallest region holding it.
        std::size_t size = 0;
        for (const std::size_t a : of)
            size += atoms[a].mCells.size();
        for (const std::size_t a : of)
            if (smallest[a] == 0 || size < smallest[a]) {
                smallest[a] = size;
                atoms[a].mName = segments.back();
            }
    }
    return atoms;
}

/// `rCells` by their `partition:part`, or all of them under 0.
std::map<std::int64_t, std::vector<std::int64_t>> vtpc_parts(
    const Mesh& rMesh, const std::vector<std::int64_t>& rBases, const VtpcAtom& rAtom) {
    std::map<std::int64_t, std::vector<std::int64_t>> parts;
    if (!rMesh.HasCellData(detail::kPartitionPart) || rAtom.mCells.empty()) {
        parts[0] = rAtom.mCells;
        return parts;
    }
    std::size_t b = 0;
    for (const std::int64_t g : rAtom.mCells) {
        while (g >= rBases[b + 1])
            ++b;
        parts[detail::read_int(rMesh.CellData(detail::kPartitionPart, b),
                               static_cast<std::size_t>(g - rBases[b]))]
            .push_back(g);
    }
    return parts;
}

/// The facets of @p rSide on the global cells @p rCells, which a piece numbers in order.
Region vtpc_piece_side(const Region& rSide, const std::vector<std::int64_t>& rCells) {
    std::vector<std::int64_t> kept;
    const std::int64_t* e = rSide.Entries();
    for (std::size_t k = 0; k < rSide.NumEntries(); ++k) {
        const auto it = std::lower_bound(rCells.begin(), rCells.end(), e[2 * k]);
        if (it == rCells.end() || *it != e[2 * k])
            continue;
        kept.push_back(it - rCells.begin());
        kept.push_back(e[2 * k + 1]);
    }
    NDArray entries(DType::Int64, {kept.size() / 2, 2});
    std::copy(kept.begin(), kept.end(), entries.As<std::int64_t>());
    return Region(rSide.mName, rSide.mKind, rSide.mDim, rSide.mTag, std::move(entries));
}

}  // namespace

void write_vtpc(const std::string& rPath, const Mesh& rMesh, bool binary, bool zlib) {
    write_vtpc_codec(rPath, rMesh, binary,
                     (binary && zlib) ? detail::VtkCodec::Zlib : detail::VtkCodec::None);
}

void write_vtpc_codec(const std::string& rPath, const Mesh& rMesh, bool binary,
                      detail::VtkCodec codec) {
    if (binary && codec != detail::VtkCodec::None)
        detail::vtk_codec_require_write(codec);
    const fs::path index_path(rPath);
    const std::string stem = index_path.stem().string();
    const fs::path parent = index_path.parent_path();
    std::error_code ec;
    fs::create_directories(parent / stem, ec);
    if (ec)
        throw WriteError("Could not create .vtpc piece directory: " + (parent / stem).string() +
                         ": " + ec.message());

    VtpcOutNode assembly;
    const std::vector<VtpcAtom> atoms = vtpc_atoms(rMesh, assembly);
    for (const std::string& path : detail::get_region_tree_nodes(rMesh))
        (void)vtpc_out_node(assembly, detail::split_region_path(path), false);

    // The assembly holds the cell regions and the tree, so the pieces do not.
    const std::string tree_key(detail::kRegionTreeKey);
    Mesh rest =
        detail::clone_mesh(rMesh, [&](DataLocation Where, const std::string& rName, std::string&) {
            return Where != DataLocation::Field ||
                   (rName != tree_key && rName != detail::string_offsets_key(tree_key));
        });
    for (std::size_t i = rest.NumRegions(); i-- > 0;)
        if (rest.Region(i).mKind == RegionKind::Cell)
            rest.RemoveRegion(i);

    // A side region is divided here: `build_cell_subset` would report the facets of
    // the other files as lost.
    std::vector<Region> sides;
    const auto take_sides = [&]() {
        for (std::size_t i = rest.NumRegions(); i-- > 0;)
            if (rest.Region(i).mKind == RegionKind::Side) {
                sides.push_back(rest.Region(i));
                rest.RemoveRegion(i);
            }
    };

    const std::vector<std::int64_t> bases = detail::block_bases(rMesh);
    std::string xml = "<?xml version=\"1.0\"?>\n<!-- " +
                      detail::provenance_lines(detail::SlotTier::Bounded)[0] +
                      " -->\n<VTKFile type=\"vtkPartitionedDataSetCollection\" version=\"1.0\" "
                      "byte_order=\"LittleEndian\">\n  <vtkPartitionedDataSetCollection>\n";
    for (std::size_t a = 0; a < atoms.size(); ++a) {
        xml += "    <Partitions index=\"" + std::to_string(a) + "\"";
        if (!atoms[a].mName.empty())
            xml += " name=\"" + detail::TextUtils::XmlEscape(atoms[a].mName) + "\"";
        xml += ">\n";
        const auto parts = vtpc_parts(rMesh, bases, atoms[a]);
        const bool whole = atoms.size() == 1 && parts.size() == 1;
        if (!whole)
            take_sides();
        std::size_t p = 0;
        for (const auto& [part, cells] : parts) {
            const std::string rel =
                stem + "/" + stem + "_" + std::to_string(a) + "_" + std::to_string(p) + ".vtu";
            const std::string file = (parent / rel).string();
            const detail::VtkCodec used = binary ? codec : detail::VtkCodec::None;
            if (whole) {
                write_vtu_codec(file, rest, binary, used);  // its loose points too
            } else {
                std::vector<std::vector<std::int64_t>> kept(rMesh.NumCellBlocks());
                std::size_t b = 0;
                for (const std::int64_t g : cells) {
                    while (g >= bases[b + 1])
                        ++b;
                    kept[b].push_back(g - bases[b]);
                }
                Mesh piece = detail::build_cell_subset(rest, kept, "", "",
                                                       /*drop_empty_blocks=*/true, "vtpc")
                                 .mMesh;
                for (const Region& side : sides)
                    piece.AddRegion(vtpc_piece_side(side, cells));
                write_vtu_codec(file, piece, binary, used);
            }
            xml += "      <DataSet index=\"" + std::to_string(p) + "\" file=\"" +
                   detail::TextUtils::XmlEscape(rel) + "\"/>\n";
            ++p;
        }
        xml += "    </Partitions>\n";
    }
    if (!assembly.mChildren.empty()) {
        std::string tree = "<?xml version=\"1.0\"?>\n";
        int id = 0;
        vtpc_render(assembly, "Regions", 0, id, tree);
        xml += "    <DataAssembly encoding=\"base64\">\n      " +
               detail::b64encode(reinterpret_cast<const unsigned char*>(tree.data()), tree.size()) +
               "\n    </DataAssembly>\n";
    }
    xml += "  </vtkPartitionedDataSetCollection>\n</VTKFile>\n";

    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open .vtpc file for writing: " + rPath);
    os.write(xml.data(), static_cast<std::streamsize>(xml.size()));
    if (!os)
        throw WriteError("Failed writing .vtpc file: " + rPath);
}

Mesh read_vtpc(const std::string& rPath, const ReadOptions& rOptions) {
    const VtpcIndex index = vtpc_parse_index(rPath);
    const ReadOptions child_opts = pidx::child_options(rOptions);
    if (rOptions.mPieceSet)
        return pidx::read_child(index.mFiles[rOptions.ResolvePiece(index.mFiles.size())].mPath,
                                child_opts, pidx::Children::Serial);

    std::vector<Mesh> pieces;
    pieces.reserve(index.mFiles.size());
    for (const VtpcFile& f : index.mFiles)
        pieces.push_back(pidx::read_child(f.mPath, child_opts, pidx::Children::Serial));

    MergeResult merged;
    if (pieces.empty()) {
        merged.mMesh = pidx::empty_mesh();
    } else {
        // VTK's own partition of a dataset, unless the files say something finer.
        std::vector<std::size_t> per_dataset(index.mNames.size(), 0);
        for (const VtpcFile& f : index.mFiles)
            ++per_dataset[f.mDataset];
        if (std::any_of(per_dataset.begin(), per_dataset.end(),
                        [](std::size_t n) { return n > 1; })) {
            std::vector<std::int64_t> parts;
            parts.reserve(index.mFiles.size());
            for (const VtpcFile& f : index.mFiles)
                parts.push_back(f.mPartition);
            pidx::tag_partitions(pieces, parts);
        }
        if (pieces.size() == 1) {  // as read
            const auto n = static_cast<std::size_t>(detail::block_bases(pieces[0]).back());
            merged.mCellMaps.emplace_back(DType::Int64, std::vector<std::size_t>{n});
            for (std::size_t c = 0; c < n; ++c)
                merged.mCellMaps[0].As<std::int64_t>()[c] = static_cast<std::int64_t>(c);
            merged.mMesh = std::move(pieces[0]);
        } else {
            std::vector<std::int64_t> datasets;  // whose blocks stay apart
            datasets.reserve(index.mFiles.size());
            for (const VtpcFile& f : index.mFiles)
                datasets.push_back(static_cast<std::int64_t>(f.mDataset));
            merged = pidx::merge_shared(std::move(pieces), std::move(datasets));
        }
    }

    for (const VtpcNode& node : index.mNodes) {
        std::vector<std::int64_t> cells;
        for (std::size_t i = 0; i < index.mFiles.size(); ++i) {
            if (!std::binary_search(node.mDatasets.begin(), node.mDatasets.end(),
                                    index.mFiles[i].mDataset))
                continue;
            const NDArray& map = merged.mCellMaps[i];
            const std::int64_t* p = map.As<std::int64_t>();
            cells.insert(cells.end(), p, p + map.Size());
        }
        std::sort(cells.begin(), cells.end());
        NDArray entries(DType::Int64, {cells.size()});
        std::copy(cells.begin(), cells.end(), entries.As<std::int64_t>());
        merged.mMesh.AddRegion(
            Region(node.mPath, RegionKind::Cell, node.mDim, node.mTag, std::move(entries)));
    }
    if (!index.mEmptyNodes.empty())
        detail::set_region_tree_nodes(merged.mMesh, index.mEmptyNodes);
    return std::move(merged.mMesh);
}

MeshMetadata read_vtpc_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    const VtpcIndex index = vtpc_parse_index(rPath);
    const ReadOptions child_opts = pidx::child_options(rOptions);
    std::vector<MeshMetadata> parts;
    parts.reserve(index.mFiles.size());
    std::vector<std::size_t> num_cells(index.mNames.size(), 0);
    for (const VtpcFile& f : index.mFiles) {
        parts.push_back(pidx::read_child_metadata(f.mPath, child_opts, pidx::Children::Serial));
        for (const CellBlockInfo& cb : parts.back().mCellBlocks)
            num_cells[f.mDataset] += cb.mNumCells;
    }
    MeshMetadata meta = pidx::aggregate_metadata(parts, "vtpc");
    for (const VtpcNode& node : index.mNodes) {
        RegionSummary r;
        r.mName = node.mPath;
        r.mKind = RegionKind::Cell;
        r.mDim = node.mDim;
        r.mTag = node.mTag;
        for (const std::size_t d : node.mDatasets)
            r.mNumEntries += num_cells[d];
        meta.mRegions.push_back(std::move(r));
    }
    return meta;
}

}  // namespace meshioplusplus
