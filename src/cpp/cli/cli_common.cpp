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
#include "cli_internal.hpp"

namespace meshioplusplus::cli_verbs {

// --------------------------------------------------------------------------
// Format dispatch (mirrors bindings/c / bindings/wasm)
// --------------------------------------------------------------------------

std::string compiled_out_hint(const std::string& rFormat) {
    const char* dep = meshioplusplus::registry_compiled_out(rFormat);
    if (dep)
        return " (format '" + rFormat + "' is not available in this build; requires " + dep + ")";
    return "";
}

Mesh read_mesh_cli(const std::string& rPath, const std::string& rFormat,
                   const meshioplusplus::ReadOptions& rOpts) {
    std::string fmt;
    try {
        fmt = meshioplusplus::resolve_format(rPath, rFormat);
    } catch (const ReadError&) {
        fmt = meshioplusplus::sniff_format(rPath);
        if (fmt.empty())
            throw;
    }
    if (!meshioplusplus::registry_readers().count(fmt) &&
        !meshioplusplus::registry_reader_supports_options(fmt))
        throw ReadError("no reader for format '" + fmt + "'" + compiled_out_hint(fmt));
    // registry_read honours the options where the format supports them and
    // falls back to a full read where it does not.
    return meshioplusplus::registry_read(rPath, fmt, rOpts);
}

void write_mesh_cli(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat) {
    std::string fmt = meshioplusplus::resolve_write_format(rPath, rFormat);
    const auto& writers = meshioplusplus::registry_writers();
    auto it = writers.find(fmt);
    if (it == writers.end())
        throw WriteError("no writer for format '" + fmt + "'" + compiled_out_hint(fmt));
    it->second(rPath, rMesh);
}

/// Write `rMesh` in the ASCII (`binary=false`) or binary (`binary=true`) variant
/// of `rFormat`, bypassing the registry's baked-in default. Returns false when
/// the format has no such variant (the caller reports the error).
bool write_binary_variant(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                          bool binary, const std::string& rFloatFmt) {
    meshioplusplus::WriteOptions opts;
    opts.mEncoding =
        binary ? meshioplusplus::WriteEncoding::Binary : meshioplusplus::WriteEncoding::Ascii;
    // Only pass the float format to a writer that takes one: `--float-format`
    // on a format without one has always been ignored rather than rejected,
    // and registry_write_supports() would now turn that into an error.
    std::string why;
    meshioplusplus::WriteOptions probe;
    probe.mFloatFormat = ".16e";
    if (!rFloatFmt.empty() && meshioplusplus::registry_write_supports(rFormat, probe, why))
        opts.mFloatFormat = rFloatFmt;

    if (!meshioplusplus::registry_write_supports(rFormat, opts, why))
        return false;
    meshioplusplus::registry_write_ex(rPath, rMesh, rFormat, opts);
    return true;
}

/// Rewrite a PCD file in place with the `data` encoding, at the mesh's own coordinate precision:
/// the in-place verbs (`ascii`, `binary`, `compress`, `decompress`) must not narrow a float64
/// cloud, unlike `convert`, whose default is PCL's float32.
void write_pcd_in_place(const std::string& rPath, const Mesh& rMesh, meshioplusplus::PcdData data) {
    meshioplusplus::write_pcd(rPath, rMesh, data,
                              rMesh.Points().Dtype() == meshioplusplus::DType::Float64);
}

/// The formats `--color-by` applies to. Everything else errors rather than
/// silently ignoring the flags.
bool cli_is_colorable_format(const std::string& rFormat) {
    return rFormat == "svg" || rFormat == "tikz" || rFormat == "gltf";
}

/// Write `rMesh` as a data-coloured SVG/TikZ figure, bypassing the registry
/// (whose `(path, mesh)` writer lambdas cannot carry parameters) exactly as
/// `write_binary_variant` above does for the ASCII/binary variants. Every
/// pre-camera and camera argument keeps the writer's own default.
/// Returns false when the format has no coloured variant.
bool write_colored_variant(const std::string& rPath, const Mesh& rMesh, const std::string& rFormat,
                           const std::string& rColorBy, const std::optional<int>& rComponent,
                           const std::string& rCmap, const std::optional<double>& rVMin,
                           const std::optional<double>& rVMax, const std::string& rNanColor,
                           bool colorbar) {
    if (rFormat == "svg") {
        meshioplusplus::SvgWriteOptions opts;
        opts.mColoring = {rColorBy, rComponent, rCmap,
                          rVMin,    rVMax,      rNanColor.empty() ? "#808080" : rNanColor,
                          colorbar};
        meshioplusplus::write_svg(rPath, rMesh, opts);
    } else if (rFormat == "tikz") {
        meshioplusplus::TikzWriteOptions opts;
        opts.mColoring = {rColorBy, rComponent, rCmap,
                          rVMin,    rVMax,      rNanColor.empty() ? "gray" : rNanColor,
                          colorbar};
        meshioplusplus::write_tikz(rPath, rMesh, opts);
    } else {
        return false;
    }
    return true;
}

// --------------------------------------------------------------------------
// Helpers
// --------------------------------------------------------------------------

std::string file_size_mb(const std::string& rPath) {
    std::error_code ec;
    auto n = std::filesystem::file_size(rPath, ec);
    double mb = ec ? 0.0 : static_cast<double>(n) / (1024.0 * 1024.0);
    char buf[64];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.2f MB", mb);
    return buf;
}

/// Invoke `f(v)` for every element of an integer connectivity array as int64.

std::string join(const std::vector<std::string>& rNames) {
    std::string out;
    for (std::size_t i = 0; i < rNames.size(); ++i) {
        if (i)
            out += ", ";
        out += rNames[i];
    }
    return out;
}

// --------------------------------------------------------------------------
// Verbs
// --------------------------------------------------------------------------

/// "a,b" -> {"a", "b"}, skipping empty entries.
std::vector<std::string> data_split_names(const std::string& rValue) {
    std::vector<std::string> out;
    std::size_t start = 0;
    while (start <= rValue.size()) {
        const std::size_t comma = rValue.find(',', start);
        const std::size_t end = comma == std::string::npos ? rValue.size() : comma;
        std::string part = rValue.substr(start, end - start);
        // trim
        const std::size_t b = part.find_first_not_of(" \t");
        const std::size_t e = part.find_last_not_of(" \t");
        if (b != std::string::npos)
            out.push_back(part.substr(b, e - b + 1));
        if (comma == std::string::npos)
            break;
        start = comma + 1;
    }
    return out;
}

// ---- JSON shapes shared with the Python CLI (tests/python/test_cli_json.py) --

void cli_regions_json(meshioplusplus::cli::JsonOut& rJson, const std::string& rName,
                      meshioplusplus::RegionKind Kind, int Dim, std::int64_t Tag,
                      std::size_t NumEntries) {
    rJson.BeginObject();
    rJson.Field("name", rName);
    rJson.Field("kind", meshioplusplus::region_kind_name(Kind));
    rJson.Field("dim", Dim);
    rJson.Field("tag", Tag);
    rJson.Field("num_entries", NumEntries);
    rJson.EndObject();
}

// Sets @p rOut from value-option @p pName when it was given, parsed the way
// the verb always parsed it (`stod_c`, `std::stoll`, `std::stoi`, or the text
// itself); an absent option leaves @p rOut as it was.

// One "<prefix><warning>" line per warning on @p rOs.
void cli_print_warnings(std::ostream& rOs, const char* pPrefix,
                        const std::vector<std::string>& rWarnings) {
    for (const std::string& w : rWarnings)
        rOs << pPrefix << w << "\n";
}

void cli_names_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                    const std::vector<std::string>& rNames) {
    rJson.Key(pKey);
    rJson.BeginArray();
    for (const std::string& n : rNames)
        rJson.String(n);
    rJson.EndArray();
}

// adapt_volume's report as JSON fields (every one but the timings, which
// differ from run to run), shared by adapt-volume and octree-mesh --post-adapt.
void cli_adapt_volume_json(meshioplusplus::cli::JsonOut& rJson,
                           const meshioplusplus::AdaptVolumeResult& rR) {
    rJson.Field("num_tets_before", rR.mNumTetsBefore);
    rJson.Field("num_tets_after", rR.mNumTetsAfter);
    rJson.Field("num_points_before", rR.mNumPointsBefore);
    rJson.Field("num_points_after", rR.mNumPointsAfter);
    rJson.Field("num_collapsed", rR.mNumCollapsed);
    rJson.Field("num_split", rR.mNumSplit);
    rJson.Field("num_swapped", rR.mNumSwapped);
    rJson.Field("num_smoothed", rR.mNumSmoothed);
    rJson.Field("num_rejected_by_link", rR.mNumRejectedByLink);
    rJson.Field("num_rejected_by_inversion", rR.mNumRejectedByInversion);
    rJson.Field("num_rejected_by_quality", rR.mNumRejectedByQuality);
    rJson.Field("num_rejected_by_length", rR.mNumRejectedByLength);
    rJson.Field("num_rejected_by_class", rR.mNumRejectedByClass);
    rJson.Field("num_rejected_by_hausdorff", rR.mNumRejectedByHausdorff);
    rJson.Field("num_rejected_by_normal", rR.mNumRejectedByNormal);
    rJson.Field("num_corners", rR.mNumCorners);
    rJson.Field("num_ridge_vertices", rR.mNumRidgeVertices);
    rJson.Field("num_chains", rR.mNumChains);
    rJson.Field("num_patches", rR.mNumPatches);
    rJson.Field("num_inserted", rR.mNumInserted);
    rJson.Field("num_reconnected", rR.mNumReconnected);
    rJson.Field("iterations", rR.mIterations);
    rJson.Field("min_dihedral_before", rR.mMinDihedralBefore);
    rJson.Field("min_dihedral_after", rR.mMinDihedralAfter);
    rJson.Field("max_dihedral_before", rR.mMaxDihedralBefore);
    rJson.Field("max_dihedral_after", rR.mMaxDihedralAfter);
    rJson.Field("mean_quality_before", rR.mMeanQualityBefore);
    rJson.Field("mean_quality_after", rR.mMeanQualityAfter);
    rJson.Field("max_boundary_deviation", rR.mMaxBoundaryDeviation);
    rJson.Field("hmin", rR.mHmin);
    rJson.Field("hmax", rR.mHmax);
    rJson.Field("hausd", rR.mHausd);
    rJson.Field("volume_before", rR.mVolumeBefore);
    rJson.Field("volume_after", rR.mVolumeAfter);
    rJson.Key("region_volume_change");
    rJson.BeginObject();
    for (const auto& [label, dv] : rR.mRegionVolumeChange)
        rJson.Field(label, dv);
    rJson.EndObject();
    cli_names_json(rJson, "warnings", rR.mWarnings);
}

/// A row-major 4x4 matrix as four rows of four numbers.
void cli_matrix_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                     const std::array<double, 16>& rM) {
    rJson.Key(pKey);
    rJson.BeginArray();
    for (int row = 0; row < 4; ++row) {
        rJson.BeginArray();
        for (int col = 0; col < 4; ++col)
            rJson.Number(rM[static_cast<std::size_t>(4 * row + col)]);
        rJson.EndArray();
    }
    rJson.EndArray();
}

/// A number list as a JSON array.
void cli_numbers_json(meshioplusplus::cli::JsonOut& rJson, const char* pKey,
                      const std::vector<double>& rV) {
    rJson.Key(pKey);
    rJson.BeginArray();
    for (const double v : rV)
        rJson.Number(v);
    rJson.EndArray();
}

/// `find_symmetry_plane`'s report, the keys of the Python CLI's.
void cli_symmetry_json(meshioplusplus::cli::JsonOut& rJson,
                       const meshioplusplus::SymmetryPlaneResult& rR) {
    rJson.BeginObject();
    rJson.Field("rms", rR.mRms);
    rJson.Field("share", rR.mShare);
    rJson.Field("tolerance", rR.mTolerance);
    cli_numbers_json(rJson, "origin", {rR.mOrigin.begin(), rR.mOrigin.end()});
    cli_numbers_json(rJson, "normal", {rR.mNormal.begin(), rR.mNormal.end()});
    cli_numbers_json(rJson, "candidate_rms", rR.mCandidateRms);
    rJson.Field("chosen_candidate", rR.mChosenCandidate);
    cli_names_json(rJson, "warnings", rR.mWarnings);
    rJson.EndObject();
}

// `info --fast --json`: the keys of the Python `read_metadata` dict.
void cli_metadata_json(meshioplusplus::cli::JsonOut& rJson,
                       const meshioplusplus::MeshMetadata& rMeta) {
    std::size_t ncells = 0;
    for (const auto& b : rMeta.mCellBlocks)
        ncells += b.mNumCells;
    rJson.BeginObject();
    rJson.Field("num_points", rMeta.mNumPoints);
    rJson.Field("point_dim", rMeta.mPointDim);
    rJson.Field("num_cells", ncells);
    rJson.Key("cell_blocks");
    rJson.BeginArray();
    for (const auto& b : rMeta.mCellBlocks) {
        rJson.BeginObject();
        rJson.Field("type", b.mType);
        rJson.Field("num_cells", b.mNumCells);
        rJson.Field("nodes_per_cell", b.mNodesPerCell);
        rJson.Field("ragged", b.mRagged);
        rJson.EndObject();
    }
    rJson.EndArray();
    cli_names_json(rJson, "point_data_names", rMeta.mPointDataNames);
    cli_names_json(rJson, "cell_data_names", rMeta.mCellDataNames);
    cli_names_json(rJson, "field_data_names", rMeta.mFieldDataNames);
    rJson.Field("fell_back_to_full_read", rMeta.mFellBackToFullRead);
    rJson.Field("format", rMeta.mFormat);
    rJson.Key("time_values");
    rJson.BeginArray();
    for (double t : rMeta.mTimeValues)
        rJson.Number(t);
    rJson.EndArray();
    cli_names_json(rJson, "provenance", rMeta.mProvenance);
    rJson.Field("provenance_recognised", rMeta.mProvenanceRecognised);
    if (rMeta.mHasBBox) {
        for (const auto& [key, v] :
             {std::pair<const char*, const double*>{"bbox_min", rMeta.mBBoxMin},
              {"bbox_max", rMeta.mBBoxMax}}) {
            rJson.Key(key);
            rJson.BeginArray();
            for (int k = 0; k < 3; ++k)
                rJson.Number(v[k]);
            rJson.EndArray();
        }
    }
    rJson.Key("regions");
    rJson.BeginArray();
    for (const auto& r : rMeta.mRegions)
        cli_regions_json(rJson, r.mName, r.mKind, r.mDim, r.mTag, r.mNumEntries);
    rJson.EndArray();
    rJson.EndObject();
}

// `info --json` after a full read: the Python CLI's `_mesh_summary`.
void cli_mesh_summary_json(meshioplusplus::cli::JsonOut& rJson, const Mesh& rMesh) {
    const std::int64_t n = static_cast<std::int64_t>(rMesh.NumPoints());
    std::size_t ncells = 0;
    bool consistent = true;
    std::vector<char> used(static_cast<std::size_t>(n), 0);
    for (const auto cb : rMesh.CellRange()) {
        ncells += cb.NumCells();
        each_block_index(cb, [&](std::int64_t v) {
            if (v > n)
                consistent = false;
            else if (v >= 0 && v < n)
                used[static_cast<std::size_t>(v)] = 1;
        });
    }
    rJson.BeginObject();
    rJson.Field("num_points", n);
    rJson.Field("point_dim", n ? rMesh.PointDim() : std::size_t{0});
    rJson.Field("num_cells", ncells);
    rJson.Key("cell_blocks");
    rJson.BeginArray();
    for (const auto cb : rMesh.CellRange()) {
        rJson.BeginObject();
        rJson.Field("type", std::string(cb.Type()));
        rJson.Field("num_cells", cb.NumCells());
        rJson.Field("nodes_per_cell", cb.IsRagged() ? std::size_t{0} : cb.NodesPerCell());
        rJson.Field("ragged", cb.IsRagged());
        rJson.EndObject();
    }
    rJson.EndArray();
    cli_names_json(rJson, "point_data_names", rMesh.PointDataNames());
    cli_names_json(rJson, "cell_data_names", rMesh.CellDataNames());
    cli_names_json(rJson, "field_data_names", rMesh.FieldDataNames());
    rJson.Key("regions");
    rJson.BeginArray();
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        cli_regions_json(rJson, r.mName, r.mKind, r.mDim, r.mTag, r.NumEntries());
    }
    rJson.EndArray();
    rJson.Field("consistent", consistent);
    rJson.Key("num_unused_points");
    if (consistent)
        rJson.Int(static_cast<std::int64_t>(std::count(used.begin(), used.end(), char{0})));
    else
        rJson.Null();
    rJson.EndObject();
}

/// The transient half of `convert`: fan-in, fan-out or N->N. Kept separate so
/// the single-file path above is physically untouched.
int convert_sequence(const CliParsed& rParsed, const std::string& rInfile,
                     const std::string& rOutfile, const std::string& rInFmt,
                     const std::string& rOutFmt, const meshioplusplus::ReadOptions& rOpts,
                     bool Ascii, bool Appended, const std::string& rFloatFmt,
                     const std::vector<std::string>& rExtraInputs) {
    meshioplusplus::SequenceInput in;
    // A pre-expanded argv (`--input a --input b`) and a quoted pattern
    // ('out_*.vtu') must reach exactly the same code.
    if (!rExtraInputs.empty()) {
        in.mPaths.push_back(rInfile);
        for (const std::string& extra : rExtraInputs)
            in.mPaths.push_back(extra);
    } else if (rInfile.find('*') != std::string::npos || rInfile.find('?') != std::string::npos) {
        in.mPattern = rInfile;
    } else {
        in.mPaths.push_back(rInfile);
    }
    in.mFormat = rInFmt;
    in.mOptions = rOpts;
    if (has_opt(rParsed, "times"))
        for (const std::string& t : data_split_names(opt_value(rParsed, "times")))
            in.mTimes.push_back(meshioplusplus::detail::stod_c(t));
    in.mTimeFrom = meshioplusplus::sequence_time_from_name(opt_value(rParsed, "time-from"));

    meshioplusplus::SequenceOutput out;
    out.mPath = rOutfile;
    out.mFormat = rOutFmt;
    if (Ascii)
        out.mOptions.mEncoding = meshioplusplus::WriteEncoding::Ascii;
    if (Appended)
        out.mOptions.mEncoding = meshioplusplus::WriteEncoding::RawAppended;
    out.mOptions.mFloatFormat = rFloatFmt;

    const std::vector<meshioplusplus::SequenceEntry> entries = meshioplusplus::sequence_expand(in);
    const meshioplusplus::SequenceMode mode =
        meshioplusplus::sequence_resolve_mode(entries, out, meshioplusplus::SequenceMode::Auto);
    if (mode == meshioplusplus::SequenceMode::FanIn) {
        meshioplusplus::sequence_to_timeseries(in, out);
        if (has_flag(rParsed, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            json.BeginObject();
            json.Field("mode", "fan-in");
            json.Field("num_steps", entries.size());
            json.Field("num_files", std::int64_t{1});
            json.EndObject();
        } else {
            std::cout << "fan-in: " << entries.size() << " step(s) -> 1 file\n";
        }
        return 0;
    }
    // Sequence / fan-out: one output file per entry, through the shared driver.
    meshioplusplus::SequencePipeline pipeline;
    pipeline.mInput = in;
    pipeline.mOutput = out;
    meshioplusplus::run_sequence_pipeline(pipeline);
    const char* what = mode == meshioplusplus::SequenceMode::FanOut ? "fan-out" : "sequence";
    if (has_flag(rParsed, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("mode", what);
        json.Field("num_steps", entries.size());
        json.Field("num_files", entries.size());
        json.EndObject();
    } else {
        std::cout << what << ": " << entries.size() << " step(s) -> " << entries.size()
                  << " file(s)\n";
    }
    return 0;
}

// --heal, --sew-tolerance and --cad-geometry: how a STEP or IGES input is read.
meshioplusplus::CadReadOptions cli_cad_read_options(const CliParsed& rP) {
    meshioplusplus::CadReadOptions cad;
    cad.mHeal = has_flag(rP, "heal");
    if (has_opt(rP, "sew-tolerance"))
        cad.mSewTolerance = meshioplusplus::detail::stod_c(opt_value(rP, "sew-tolerance"));
    if (has_opt(rP, "cad-geometry"))
        cad.mGeometry = meshioplusplus::cad_geometry_from_name(opt_value(rP, "cad-geometry"));
    return cad;
}

}  // namespace meshioplusplus::cli_verbs
