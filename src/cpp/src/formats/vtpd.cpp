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
// VTK XML PartitionedDataSet (.vtpd). Reuses `pindex_common.hpp` (`pidx`).
// Anonymous-namespace helpers are prefixed `vtpd_` for amalgamation safety.

// System includes
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <set>
#include <string>
#include <vector>

// External includes
#include "pugixml.hpp"

// Project includes
#include "meshioplusplus/formats/vtpd.hpp"
#include "pindex_common.hpp"
#include "../detail/text_utils.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/detail/provenance.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/formats/vtu.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/crop.hpp"

namespace meshioplusplus {

namespace {

namespace fs = std::filesystem;

struct VtpdPieceRef {
    fs::path mPath;
    std::string mName;
    std::int64_t mIndex = 0;
};

std::vector<VtpdPieceRef> vtpd_parse_index(const std::string& rPath, pugi::xml_document& rDoc) {
    const pugi::xml_parse_result parsed = rDoc.load_file(rPath.c_str());
    if (!parsed)
        throw ReadError("Could not parse .vtpd XML: " + rPath + ": " + parsed.description());

    const pugi::xml_node root = rDoc.child("VTKFile");
    if (!root)
        throw ReadError("Expected tag 'VTKFile': " + rPath);
    if (std::string(root.attribute("type").as_string()) != "vtkPartitionedDataSet")
        throw ReadError("Expected type vtkPartitionedDataSet: " + rPath);
    const pugi::xml_node pds = root.child("vtkPartitionedDataSet");
    if (!pds)
        throw ReadError("Expected tag 'vtkPartitionedDataSet': " + rPath);

    std::vector<VtpdPieceRef> pieces;
    std::size_t seq = 0;
    for (pugi::xml_node ds : pds.children("DataSet")) {
        const std::string file = ds.attribute("file").as_string("");
        VtpdPieceRef ref;
        ref.mPath = pidx::resolve_path(rPath, file, "vtpd", "file");
        ref.mIndex = ds.attribute("index").as_llong(static_cast<long long>(seq));
        std::string name = ds.attribute("name").as_string("");
        if (name.empty())
            name = "part_" + std::to_string(ref.mIndex);
        ref.mName = std::move(name);
        pieces.push_back(std::move(ref));
        ++seq;
    }
    return pieces;
}

std::vector<std::pair<std::int64_t, Mesh>> vtpd_split_by_partition(const Mesh& rMesh) {
    // Meshes are moved in: a braced list would copy them, and a KRATOS mesh has no copy.
    std::vector<std::pair<std::int64_t, Mesh>> out;
    if (!rMesh.HasCellData("partition:part") || rMesh.NumCellBlocks() == 0) {
        out.emplace_back(0, detail::clone_mesh(rMesh));
        return out;
    }
    std::set<std::int64_t> part_ids;
    for (std::size_t bi = 0; bi < rMesh.NumCellBlocks(); ++bi) {
        const std::size_t n = rMesh.Cells(bi).NumCells();
        const NDArray& pdata = rMesh.CellData("partition:part", bi);
        for (std::size_t k = 0; k < n; ++k)
            part_ids.insert(detail::read_int(pdata, k));
    }
    if (part_ids.size() <= 1) {
        const std::int64_t pid = part_ids.empty() ? 0 : *part_ids.begin();
        out.emplace_back(pid, detail::clone_mesh(rMesh));
        return out;
    }
    out.reserve(part_ids.size());
    for (const std::int64_t pid : part_ids) {
        CropResult cr =
            crop_predicate(rMesh, "partition:part", RefineCompare::Equal, static_cast<double>(pid));
        out.emplace_back(pid, std::move(cr.mMesh));
    }
    return out;
}

}  // namespace

void write_vtpd(const std::string& rPath, const Mesh& rMesh, bool binary, bool zlib) {
    write_vtpd_codec(rPath, rMesh, binary,
                     (binary && zlib) ? detail::VtkCodec::Zlib : detail::VtkCodec::None);
}

void write_vtpd_codec(const std::string& rPath, const Mesh& rMesh, bool binary,
                      detail::VtkCodec codec) {
    const fs::path index_path(rPath);
    const std::string stem = index_path.stem().string();
    const fs::path piece_dir =
        index_path.parent_path().empty() ? fs::path(stem) : (index_path.parent_path() / stem);
    std::error_code ec;
    fs::create_directories(piece_dir, ec);
    if (ec)
        throw WriteError("Could not create .vtpd piece directory: " + piece_dir.string() + ": " +
                         ec.message());

    const auto pieces = vtpd_split_by_partition(rMesh);
    std::string xml;
    xml += "<?xml version=\"1.0\"?>\n";
    xml += "<!-- " + detail::provenance_lines(detail::SlotTier::Bounded)[0] + " -->\n";
    xml += "<VTKFile type=\"vtkPartitionedDataSet\" version=\"1.0\" byte_order=\"LittleEndian\">\n";
    xml += "  <vtkPartitionedDataSet>\n";
    for (const auto& [pid, piece] : pieces) {
        const std::string rel = stem + "/part_" + std::to_string(pid) + ".vtu";
        const fs::path abs_piece =
            index_path.parent_path().empty() ? fs::path(rel) : (index_path.parent_path() / rel);
        write_vtu_codec(abs_piece.string(), piece, binary, codec);
        xml += "    <DataSet index=\"" + std::to_string(pid) + "\" file=\"" +
               detail::TextUtils::XmlEscape(rel) + "\"/>\n";
    }
    xml += "  </vtkPartitionedDataSet>\n";
    xml += "</VTKFile>\n";

    auto os = detail::make_classic_ofstream(rPath, std::ios::binary);
    if (!os)
        throw WriteError("Could not open .vtpd file for writing: " + rPath);
    os.write(xml.data(), static_cast<std::streamsize>(xml.size()));
    if (!os)
        throw WriteError("Failed writing .vtpd file: " + rPath);
}

Mesh read_vtpd(const std::string& rPath, const ReadOptions& rOptions) {
    pugi::xml_document doc;
    const auto refs = vtpd_parse_index(rPath, doc);
    if (refs.empty())
        return pidx::empty_mesh();

    const ReadOptions child_opts = pidx::child_options(rOptions);
    if (rOptions.mPieceSet) {
        const std::size_t idx = rOptions.ResolvePiece(refs.size());
        return pidx::read_child(refs[idx].mPath, child_opts, pidx::Children::Serial);
    }

    std::vector<Mesh> pieces;
    std::vector<std::string> names;
    std::vector<std::int64_t> parts;
    pieces.reserve(refs.size());
    names.reserve(refs.size());
    for (const auto& ref : refs) {
        pieces.push_back(pidx::read_child(ref.mPath, child_opts, pidx::Children::Serial));
        names.push_back(ref.mName);
        parts.push_back(ref.mIndex);
    }
    pidx::tag_partitions(pieces, parts);
    return pidx::merge_pieces(std::move(pieces), names);
}

MeshMetadata read_vtpd_metadata(const std::string& rPath, const ReadOptions& rOptions) {
    pugi::xml_document doc;
    const auto refs = vtpd_parse_index(rPath, doc);
    if (refs.empty()) {
        MeshMetadata m;
        m.mFormat = "vtpd";
        return m;
    }
    const ReadOptions child_opts = pidx::child_options(rOptions);
    std::vector<MeshMetadata> parts;
    parts.reserve(refs.size());
    for (const auto& ref : refs)
        parts.push_back(pidx::read_child_metadata(ref.mPath, child_opts, pidx::Children::Serial));
    return pidx::aggregate_metadata(parts, "vtpd");
}

}  // namespace meshioplusplus
