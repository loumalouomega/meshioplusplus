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
#include <numbers>

// Project includes
#include "cli_internal.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"

namespace meshioplusplus::cli_verbs {

int cmd_convert(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"float-format", {"-f"}, true},
                                          {"ascii", {"-a"}, false},
                                          {"appended", {}, false},
                                          {"share-faces", {}, false},
                                          {"compression", {}, true},
                                          {"sets-to-int-data", {"-s"}, false},
                                          {"int-data-to-sets", {"-d"}, false},
                                          {"points-only", {}, false},
                                          {"arrays", {}, true},
                                          {"time-step", {}, true},
                                          {"mesh-name", {}, true},
                                          {"cloud", {}, true},
                                          {"piece", {}, true},
                                          {"lenient", {}, false},
                                          {"drop-ghosts", {}, false}},
                                         color_flag_specs(),
                                         {{"split-angle", {}, true},
                                          {"up-axis", {}, true},
                                          {"input", {}, true},
                                          {"times", {}, true},
                                          {"time-from", {}, true},
                                          {"sequence", {}, false},
                                          {"no-sequence", {}, false},
                                          {"heal", {}, false},
                                          {"sew-tolerance", {}, true},
                                          {"cad-geometry", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("convert requires exactly INFILE and OUTFILE");

    const std::string& infile = p.positionals[0];
    const std::string& outfile = p.positionals[1];
    std::string in_fmt = opt_value(p, "input-format");
    std::string out_fmt = opt_value(p, "output-format");
    std::string float_fmt = opt_value(p, "float-format");
    bool ascii = has_flag(p, "ascii");
    const bool appended = has_flag(p, "appended");
    if (ascii && appended)
        throw std::runtime_error("--ascii and --appended are mutually exclusive");
    const bool share_faces = has_flag(p, "share-faces");
    if (share_faces && has_opt(p, "compression"))
        throw std::runtime_error("--share-faces and --compression are mutually exclusive");

    // Selective read: --points-only drops every data array, --arrays keeps only
    // the named ones. Connectivity is kept either way, so the output is still a
    // usable mesh -- only the data is narrowed.
    meshioplusplus::ReadOptions opts;
    opts.mPointsOnly = has_flag(p, "points-only");
    if ((opts.mPointsOnly || has_opt(p, "arrays")) &&
        (has_flag(p, "sets-to-int-data") || has_flag(p, "int-data-to-sets")))
        throw std::invalid_argument("--points-only/--arrays cannot be combined with -s/-d");
    if (has_opt(p, "arrays")) {
        if (opts.mPointsOnly)
            throw std::runtime_error("--points-only and --arrays are mutually exclusive");
        opts.mDataArrays = data_split_names(opt_value(p, "arrays"));
    }
    // --time-step is not a narrowing option: no post-filter can recover a step
    // that was never read, so it goes to the reader or nowhere.
    cli_opt_int(p, "time-step", opts.mTimeStep);
    // --piece keeps one partition / composite block of a partitioned file (VTKHDF, a CGNS base)
    // instead of the merged mesh. Like --time-step it cannot be emulated after the
    // fact, so it goes to the reader or fails there.
    if (has_opt(p, "piece")) {
        opts.mPiece = std::stoll(opt_value(p, "piece"));
        opts.mPieceSet = true;
    }
    // --lenient downgrades "this reader cannot represent construct X" to a
    // warning plus a skip. Not "ignore all errors": a malformed file still
    // fails. There is no Python fallback here, so this is what makes a
    // production .mdpa readable at all from the native CLI.
    opts.mLenient = has_flag(p, "lenient");
    // --drop-ghosts removes the ghost cells (halo) of a partitioned .pvtu/.pvtp/.pvd
    // and the points only they used; every other reader ignores it, like --lenient.
    if (has_flag(p, "drop-ghosts"))
        opts.mGhosts = meshioplusplus::GhostPolicy::Drop;

    // Transient sequences: a quoted glob, repeated --input, or a {step}/{index}
    // output. `--input` is read through the parser's `multi` map (added for the
    // `data` verbs) so a shell that already expanded a glob is served without
    // changing convert's two-positional shape.
    const std::vector<std::string>& extra_inputs = opt_values(p, "input");
    if (has_flag(p, "sequence") && has_flag(p, "no-sequence"))
        throw std::runtime_error("--sequence and --no-sequence are mutually exclusive");
    bool sequence = has_flag(p, "sequence");
    if (!has_flag(p, "no-sequence") && !sequence) {
        sequence = !extra_inputs.empty() || infile.find('*') != std::string::npos ||
                   infile.find('?') != std::string::npos ||
                   meshioplusplus::sequence_pattern_has_token(outfile);
        // A multi-step input aimed at a single-step output must not quietly
        // become step 0: route it here so the driver refuses by name. An
        // explicit --time-step IS a deliberate single-step selection.
        if (!sequence && !has_opt(p, "time-step") && !has_opt(p, "mesh-name") &&
            !has_opt(p, "cloud"))
            sequence = meshioplusplus::sequence_num_steps(infile, in_fmt) > 1;
    }
    if (sequence && (has_flag(p, "sets-to-int-data") || has_flag(p, "int-data-to-sets")))
        throw std::invalid_argument(
            "-s/-d are not available for a sequence; use the pipeline's Operations chain");
    if (has_opt(p, "mesh-name") && (sequence || opts.mPointsOnly || has_opt(p, "arrays")))
        throw std::invalid_argument(
            "--mesh-name cannot be combined with sequences or selective arrays");
    if (has_opt(p, "cloud") && (sequence || has_opt(p, "mesh-name")))
        throw std::invalid_argument("--cloud cannot be combined with sequences or --mesh-name");
    if (sequence && has_opt(p, "compression"))
        throw std::invalid_argument("--compression is not available for a sequence");
    if (sequence && share_faces)
        throw std::invalid_argument("--share-faces is not available for a sequence");
    if (sequence)
        return convert_sequence(p, infile, outfile, in_fmt, out_fmt, opts, ascii, appended,
                                float_fmt, extra_inputs);

    // Data-driven colouring (svg/tikz/gltf) and the glTF-only options. Validated
    // before the read so a bad flag combination fails immediately rather than
    // after loading a big mesh.
    const bool color = has_opt(p, "color-by");
    const bool meshopt = has_opt(p, "compression") && opt_value(p, "compression") == "meshopt";
    const bool gltf_flags = has_opt(p, "split-angle") || has_opt(p, "up-axis") || meshopt;
    std::string target_fmt;
    if (color || gltf_flags)
        target_fmt = meshioplusplus::resolve_write_format(outfile, out_fmt);
    if (gltf_flags && target_fmt != "gltf")
        throw std::runtime_error(
            std::string(meshopt ? "--compression meshopt" : "--split-angle/--up-axis") +
            (meshopt ? " only applies" : " only apply") + " to glTF output, not '" + target_fmt +
            "'");
    if (meshopt && (ascii || appended))
        throw std::runtime_error("--compression and --ascii/--appended are mutually exclusive");
    if (!color) {
        for (const char* flag : {"component", "cmap", "vmin", "vmax", "nan-color"})
            if (has_opt(p, flag))
                throw std::runtime_error(std::string("--") + flag + " requires --color-by");
        if (has_flag(p, "colorbar"))
            throw std::runtime_error("--colorbar requires --color-by");
    } else {
        if (!cli_is_colorable_format(target_fmt))
            throw std::runtime_error(
                "--color-by is only supported for svg/tikz/gltf output, not '" + target_fmt + "'");
        if (ascii || appended)
            throw std::runtime_error(std::string(ascii ? "--ascii" : "--appended") +
                                     " has no meaning for " + target_fmt + " output");
        if (share_faces)
            throw std::runtime_error("--share-faces has no meaning for " + target_fmt + " output");
        if (target_fmt == "gltf" && has_flag(p, "colorbar"))
            throw std::runtime_error("--colorbar has no meaning for gltf output (svg/tikz only)");
    }

    // A B-rep (CAD JSON, or STEP/IGES through OpenCASCADE) converted to CAD
    // JSON keeps its NURBS faces, loops and edges rather than its sampling.
    std::optional<meshioplusplus::BrepInfo> brep;
    Mesh mesh = [&]() -> Mesh {
        if (has_opt(p, "cloud")) {
            if (!in_fmt.empty() && in_fmt != "openfoam")
                throw std::invalid_argument("--cloud is only supported for OpenFOAM inputs");
            return meshioplusplus::read_openfoam_cloud(infile, opt_value(p, "cloud"), opts);
        }
        if (!has_opt(p, "mesh-name")) {
            std::string from, to;
            try {
                from = meshioplusplus::resolve_format(infile, in_fmt);
                to = meshioplusplus::resolve_write_format(outfile, out_fmt);
                // NOLINTNEXTLINE(bugprone-empty-catch): the formats are resolved below
            } catch (const std::exception&) {
            }
            meshioplusplus::CadReadOptions cad = cli_cad_read_options(p);
            const bool healing = cad.mHeal || cad.mSewTolerance > 0.0;
            const bool chosen = cad.mGeometry != meshioplusplus::CadGeometry::Auto;
            if (chosen && from != "step")
                throw std::invalid_argument("--cad-geometry applies to STEP inputs");
            if (healing && from != "step" && from != "iges" && from != "openscad")
                throw std::invalid_argument(
                    "--heal/--sew-tolerance apply to STEP, IGES and OpenSCAD inputs");
            if (to == "cad_json" &&
                (from == "cad_json" || from == "step" || from == "iges" || from == "openscad")) {
                brep.emplace();
                if (!chosen)  // CAD JSON holds a B-rep only
                    cad.mGeometry = meshioplusplus::CadGeometry::Brep;
                if (from == "cad_json")
                    return meshioplusplus::read_cad_json(infile, *brep);
                if (from == "step")
                    return meshioplusplus::read_step(infile, *brep, cad);
                if (from == "iges")
                    return meshioplusplus::read_iges(infile, *brep, cad);
                meshioplusplus::OpenScadReadOptions scad_opts;
                scad_opts.mCad = cad;
                return meshioplusplus::read_openscad(infile, *brep, scad_opts);
            }
            if (healing || chosen) {
                meshioplusplus::BrepInfo info;
                if (from == "step")
                    return meshioplusplus::read_step(infile, info, cad);
                if (from == "iges")
                    return meshioplusplus::read_iges(infile, info, cad);
                meshioplusplus::OpenScadReadOptions scad_opts;
                scad_opts.mCad = cad;
                return meshioplusplus::read_openscad(infile, info, scad_opts);
            }
            return read_mesh_cli(infile, in_fmt, opts);
        }
        if (meshioplusplus::resolve_format(infile, in_fmt) != "med")
            throw std::invalid_argument("--mesh-name is only supported for MED inputs");
#ifdef MESHIOPLUSPLUS_HAS_HDF5
        meshioplusplus::MedInfo info;
        return meshioplusplus::read_med_named(infile, opt_value(p, "mesh-name"), info, opts);
#else
        throw std::runtime_error("MED named reads require HDF5");
#endif
    }();
    if (has_flag(p, "sets-to-int-data")) {
        mesh = meshioplusplus::sets_to_data(mesh, meshioplusplus::DataLocation::Point);
        mesh = meshioplusplus::sets_to_data(mesh, meshioplusplus::DataLocation::Cell);
    }
    if (has_flag(p, "int-data-to-sets")) {
        const auto points = mesh.PointDataNames();
        const auto cells = mesh.CellDataNames();
        for (const auto& key : points)
            mesh = meshioplusplus::data_to_sets(mesh, meshioplusplus::DataLocation::Point, key);
        for (const auto& key : cells)
            mesh = meshioplusplus::data_to_sets(mesh, meshioplusplus::DataLocation::Cell, key);
    }

    std::optional<int> component;
    std::optional<double> vmin;
    std::optional<double> vmax;
    if (color)
        cli_color_values(p, component, vmin, vmax);
    const std::string cmap = has_opt(p, "cmap") ? opt_value(p, "cmap") : "viridis";

    if (target_fmt == "gltf" && (color || gltf_flags)) {
        meshioplusplus::GltfWriteOptions gltf;
        cli_opt_double(p, "split-angle", gltf.mSplitAngle);
        if (has_opt(p, "up-axis"))
            gltf.mUpAxis = meshioplusplus::gltf_up_axis_from_name(opt_value(p, "up-axis"));
        if (meshopt)
            gltf.mCompression = meshioplusplus::GltfCompression::Meshopt;
        if (color) {
            gltf.mColorBy = opt_value(p, "color-by");
            gltf.mComponent = component;
            gltf.mCmap = cmap;
            gltf.mVMin = vmin;
            gltf.mVMax = vmax;
            cli_opt_string(p, "nan-color", gltf.mNanColor);
        }
        meshioplusplus::write_gltf(outfile, mesh, gltf);
    } else if (color) {
        write_colored_variant(outfile, mesh, target_fmt, opt_value(p, "color-by"), component, cmap,
                              vmin, vmax, opt_value(p, "nan-color"), has_flag(p, "colorbar"));
    } else if (has_opt(p, "compression")) {
        // OpenFOAM's writeCompression: the registry's zlib codec gzips every
        // file of the case.
        const std::string fmt = meshioplusplus::resolve_format(outfile, out_fmt);
        if (opt_value(p, "compression") != "gzip")
            throw std::runtime_error("--compression: expected gzip or meshopt, got '" +
                                     opt_value(p, "compression") + "'");
        if (fmt != "openfoam")
            throw std::runtime_error("--compression: format '" + fmt +
                                     "' has no gzipped variant here (only openfoam does)");
        if (appended)
            throw std::runtime_error("--compression and --appended are mutually exclusive");
        meshioplusplus::WriteOptions wopts;
        wopts.mCodec = meshioplusplus::detail::VtkCodec::Zlib;
        wopts.mCodecSet = true;
        if (ascii)
            wopts.mEncoding = meshioplusplus::WriteEncoding::Ascii;
        meshioplusplus::registry_write_ex(outfile, mesh, fmt, wopts);
    } else if (share_faces) {
        const std::string fmt = meshioplusplus::resolve_write_format(outfile, out_fmt);
        meshioplusplus::WriteOptions wopts;
        wopts.mShareFaces = true;
        if (ascii || appended)
            wopts.mEncoding = ascii ? meshioplusplus::WriteEncoding::Ascii
                                    : meshioplusplus::WriteEncoding::RawAppended;
        std::string why;
        if (!meshioplusplus::registry_write_supports(fmt, wopts, why))
            throw std::runtime_error("--share-faces: " + why);
        meshioplusplus::registry_write_ex(outfile, mesh, fmt, wopts);
    } else if (ascii) {
        std::string fmt = meshioplusplus::resolve_write_format(outfile, out_fmt);
        if (!write_binary_variant(outfile, mesh, fmt, /*binary=*/false, float_fmt))
            throw std::runtime_error("format '" + fmt + "' has no ASCII variant");
    } else if (appended) {
        std::string fmt = meshioplusplus::resolve_format(outfile, out_fmt);
        meshioplusplus::WriteOptions wopts;
        wopts.mEncoding = meshioplusplus::WriteEncoding::RawAppended;
        std::string why;
        if (!meshioplusplus::registry_write_supports(fmt, wopts, why))
            throw std::runtime_error("--appended: " + why);
        if (!float_fmt.empty())
            std::cerr << "note: --float-format only affects ASCII output (--ascii)\n";
        meshioplusplus::registry_write_ex(outfile, mesh, fmt, wopts);
    } else if (brep.has_value()) {
        meshioplusplus::write_cad_json(
            outfile, mesh,
            brep.value());  // NOLINT(bugprone-unchecked-optional-access): checked above
    } else {
        if (!float_fmt.empty())
            std::cerr << "note: --float-format only affects ASCII output (--ascii)\n";
        write_mesh_cli(outfile, mesh, out_fmt);
    }
    if (has_flag(p, "json")) {
        // The Python CLI's convert summary.
        std::size_t ncells = 0;
        for (const auto cb : mesh.CellRange())
            ncells += cb.NumCells();
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("input", infile);
        json.Field("output", outfile);
        json.Field("num_points", mesh.NumPoints());
        json.Field("num_cells", ncells);
        json.Key("cell_blocks");
        json.BeginArray();
        for (const auto cb : mesh.CellRange()) {
            json.BeginObject();
            json.Field("type", std::string(cb.Type()));
            json.Field("num_cells", cb.NumCells());
            json.EndObject();
        }
        json.EndArray();
        cli_names_json(json, "point_data_names", mesh.PointDataNames());
        cli_names_json(json, "cell_data_names", mesh.CellDataNames());
        cli_names_json(json, "field_data_names", mesh.FieldDataNames());
        json.Field("num_regions", mesh.NumRegions());
        json.EndObject();
    }
    return 0;
}

/// Print the header-only summary behind `info --fast`.
void print_metadata_summary(const meshioplusplus::MeshMetadata& rMeta) {
    std::cout << "<meshio++ mesh summary>\n";
    std::cout << "  Format: " << (rMeta.mFormat.empty() ? "unknown" : rMeta.mFormat) << "\n";
    std::cout << "  Number of points: " << rMeta.mNumPoints << "\n";
    if (rMeta.mCellBlocks.empty()) {
        std::cout << "  No cells.\n";
    } else {
        std::cout << "  Number of cells:\n";
        for (const auto& block : rMeta.mCellBlocks)
            std::cout << "    " << block.mType << ": " << block.mNumCells << "\n";
    }
    const std::pair<const char*, const std::vector<std::string>*> sections[] = {
        {"Point data", &rMeta.mPointDataNames},
        {"Cell data", &rMeta.mCellDataNames},
        {"Field data", &rMeta.mFieldDataNames},
    };
    for (const auto& section : sections) {
        if (section.second->empty())
            continue;
        std::cout << "  " << section.first << ": ";
        for (std::size_t i = 0; i < section.second->size(); ++i)
            std::cout << (i ? ", " : "") << (*section.second)[i];
        std::cout << "\n";
    }
    // Only worth printing when there is a choice to make: a single-step file
    // gives a caller nothing to pass to --time-step.
    if (rMeta.mTimeValues.size() > 1) {
        std::cout << "  Time steps: " << rMeta.mTimeValues.size() << " [";
        const std::size_t shown = std::min<std::size_t>(rMeta.mTimeValues.size(), 8);
        for (std::size_t i = 0; i < shown; ++i)
            std::cout << (i ? ", " : "") << rMeta.mTimeValues[i];
        if (rMeta.mTimeValues.size() > shown)
            std::cout << ", ...";
        std::cout << "]\n";
    }
    if (!rMeta.mRegions.empty()) {
        std::cout << "  Regions (" << rMeta.mRegions.size() << "):\n";
        for (const auto& r : rMeta.mRegions) {
            std::cout << "    " << r.mName << " (" << meshioplusplus::region_kind_name(r.mKind)
                      << ", " << r.mNumEntries << " entries";
            if (r.mTag >= 0)
                std::cout << ", tag=" << r.mTag;
            std::cout << ")\n";
        }
    }
    if (!rMeta.mProvenance.empty()) {
        // Say whose block it is: a file can carry a comment that merely looks
        // like a header, and reporting that as meshio++'s would be a lie.
        std::cout << "  Provenance"
                  << (rMeta.mProvenanceRecognised ? "" : " (not written by meshio++)") << ":\n";
        for (const std::string& line : rMeta.mProvenance)
            std::cout << "    " << line << "\n";
    }
    if (rMeta.mHasBBox) {
        std::cout << "  Bounding box: [" << rMeta.mBBoxMin[0] << ", " << rMeta.mBBoxMin[1] << ", "
                  << rMeta.mBBoxMin[2] << "] - [" << rMeta.mBBoxMax[0] << ", " << rMeta.mBBoxMax[1]
                  << ", " << rMeta.mBBoxMax[2] << "]\n";
    }
    // Say plainly when "fast" was not, rather than implying a saving that did
    // not happen.
    if (rMeta.mFellBackToFullRead)
        std::cout << "  (no header-only path for this format; the file was read in full)\n";
}

/// `detect INFILE [--json]`: the ranked format report (roadmap 2.4.9); exit 1 when
/// nothing matches. The twin of the Python CLI's `detect`.
int cmd_detect(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({{{"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("detect requires exactly INFILE");
    const auto found = meshioplusplus::detect_format(p.positionals[0]);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("path", p.positionals[0]);
        json.Key("candidates");
        json.BeginArray();
        for (const auto& c : found) {
            json.BeginObject();
            json.Field("format", c.mFormat);
            json.Field("confidence", c.mConfidence);
            json.Field("reason", c.mReason);
            json.EndObject();
        }
        json.EndArray();
        json.EndObject();
    } else if (found.empty()) {
        std::cout << "no format matches " << p.positionals[0] << "\n";
    } else {
        for (const auto& c : found)
            std::cout << c.mFormat << "  " << c.mConfidence << "  (" << c.mReason << ")\n";
    }
    return found.empty() ? 1 : 0;
}

int cmd_info(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs,
                       cli_specs({input_flag_specs(), {{"fast", {}, false}, {"json", {}, false}}}));
    if (has_flag(p, "fast")) {
        if (p.positionals.size() != 1)
            throw std::runtime_error("info requires exactly one INFILE");
        std::string fmt;
        try {
            fmt = meshioplusplus::resolve_format(p.positionals[0], opt_value(p, "input-format"));
        } catch (const ReadError&) {
            fmt = meshioplusplus::sniff_format(p.positionals[0]);
            if (fmt.empty())
                throw;
        }
        const auto meta = meshioplusplus::registry_read_metadata(p.positionals[0], fmt, {});
        if (has_flag(p, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            cli_metadata_json(json, meta);
        } else {
            print_metadata_summary(meta);
        }
        return 0;
    }
    if (p.positionals.size() != 1)
        throw std::runtime_error("info requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_mesh_summary_json(json, mesh);
        return 0;
    }

    // Mirror Mesh.__repr__, named regions included (doc/regions.md).
    std::cout << "<meshio++ mesh object>\n";
    std::cout << "  Number of points: " << mesh.NumPoints() << "\n";
    if (mesh.NumCellBlocks() > 0) {
        std::cout << "  Number of cells:\n";
        for (const auto cb : mesh.CellRange()) {
            std::string type = cb.Type();
            if ((type == "polygon" || type == "polyhedron") && !cb.IsRagged())
                type += "(" + std::to_string(cb.NodesPerCell()) + ")";
            std::cout << "    " << type << ": " << cb.NumCells() << "\n";
        }
    } else {
        std::cout << "  No cells.\n";
    }
    // Named groups, one line per kind, matching Mesh.__repr__'s order.
    {
        std::vector<std::string> point_sets, cell_sets, side_sets;
        for (std::size_t i = 0; i < mesh.NumRegions(); ++i) {
            const meshioplusplus::Region& r = mesh.Region(i);
            switch (r.mKind) {
                case meshioplusplus::RegionKind::Point:
                    point_sets.push_back(r.mName);
                    break;
                case meshioplusplus::RegionKind::Cell:
                    cell_sets.push_back(r.mName);
                    break;
                case meshioplusplus::RegionKind::Side:
                    side_sets.push_back(r.mName);
                    break;
            }
        }
        if (!point_sets.empty())
            std::cout << "  Point sets: " << join(point_sets) << "\n";
        if (!cell_sets.empty())
            std::cout << "  Cell sets: " << join(cell_sets) << "\n";
        if (!side_sets.empty())
            std::cout << "  Side sets: " << join(side_sets) << "\n";
    }
    if (mesh.NumPointData() > 0)
        std::cout << "  Point data: " << join(mesh.PointDataNames()) << "\n";
    if (mesh.NumCellData() > 0)
        std::cout << "  Cell data: " << join(mesh.CellDataNames()) << "\n";
    if (mesh.NumFieldData() > 0)
        std::cout << "  Field data: " << join(mesh.FieldDataNames()) << "\n";

    // Consistency checks (Python _info.py).
    const std::int64_t num_points = static_cast<std::int64_t>(mesh.NumPoints());
    bool is_consistent = true;
    for (const auto cb : mesh.CellRange()) {
        bool bad = false;
        each_block_index(cb, [&](std::int64_t v) {
            if (v > num_points)
                bad = true;
        });
        if (bad) {
            std::cerr << "Warning: Inconsistent mesh. Cells refer to nonexistent points.\n";
            is_consistent = false;
            break;
        }
    }
    if (is_consistent && num_points > 0) {
        std::vector<char> used(static_cast<std::size_t>(num_points), 0);
        for (const auto cb : mesh.CellRange())
            each_block_index(cb, [&](std::int64_t v) {
                if (v >= 0 && v < num_points)
                    used[static_cast<std::size_t>(v)] = 1;
            });
        bool any_unused = false;
        for (char u : used)
            if (!u) {
                any_unused = true;
                break;
            }
        if (any_unused)
            std::cerr << "Warning: Some points are not part of any cell.\n";
    }
    return 0;
}

// One region edit from the CLI spelling (the Python CLI's `parse_edit`):
// union/intersection/difference OUT=A,B[,...]; rename OLD=NEW; retag
// NAME=TAG[:DIM]; delete NAME. A name may be prefixed point:/cell:/side:.
meshioplusplus::RegionEdit cli_region_edit(const std::string& rOp, const std::string& rText,
                                           bool KeepInputs) {
    auto selector = [](const std::string& rSpec) {
        meshioplusplus::RegionSelector sel;
        const auto colon = rSpec.find(':');
        const std::string kind = colon == std::string::npos ? "" : rSpec.substr(0, colon);
        if (kind == "point" || kind == "cell" || kind == "side") {
            sel.mKind = static_cast<std::int32_t>(meshioplusplus::region_kind_from_name(kind));
            sel.mName = rSpec.substr(colon + 1);
        } else {
            sel.mName = rSpec;
        }
        return sel;
    };
    meshioplusplus::RegionEdit e;
    e.mOp = meshioplusplus::region_op_from_name(rOp);
    if (e.mOp == meshioplusplus::RegionOp::Delete) {
        e.mInputs.push_back(selector(rText));
        return e;
    }
    const auto eq = rText.find('=');
    if (eq == std::string::npos || eq == 0 || eq + 1 == rText.size())
        throw std::runtime_error("regions: --" + rOp + " expects NAME=VALUE, got '" + rText + "'");
    const std::string left = rText.substr(0, eq);
    const std::string right = rText.substr(eq + 1);
    switch (e.mOp) {
        case meshioplusplus::RegionOp::Union:
        case meshioplusplus::RegionOp::Intersection:
        case meshioplusplus::RegionOp::Difference: {
            std::size_t start = 0;
            while (start <= right.size()) {
                const auto comma = right.find(',', start);
                const std::string name = right.substr(start, comma - start);
                if (!name.empty())
                    e.mInputs.push_back(selector(name));
                if (comma == std::string::npos)
                    break;
                start = comma + 1;
            }
            e.mOutputName = left;
            e.mKeepInputs = KeepInputs;
            break;
        }
        case meshioplusplus::RegionOp::Rename:
            e.mInputs.push_back(selector(left));
            e.mOutputName = right;
            break;
        default: {
            e.mInputs.push_back(selector(left));
            const auto colon = right.find(':');
            const std::string tag = right.substr(0, colon);
            try {
                if (!tag.empty())
                    e.mOutputTag = std::stoll(tag);
                if (colon != std::string::npos)
                    e.mOutputDim = std::stoll(right.substr(colon + 1));
            } catch (const std::exception&) {
                throw std::runtime_error("regions: --retag expects NAME=TAG[:DIM], got '" + rText +
                                         "'");
            }
        }
    }
    return e;
}

void cli_print_regions_json(meshioplusplus::cli::JsonOut& rJson, const Mesh& rMesh) {
    rJson.BeginArray();
    for (std::size_t i = 0; i < rMesh.NumRegions(); ++i) {
        const meshioplusplus::Region& r = rMesh.Region(i);
        rJson.BeginObject();
        rJson.Field("name", r.mName);
        rJson.Field("kind", meshioplusplus::region_kind_name(r.mKind));
        rJson.Field("dim", r.mDim);
        rJson.Field("tag", r.mTag);
        rJson.Field("num_entries", r.NumEntries());
        rJson.EndObject();
    }
    rJson.EndArray();
}

int cmd_regions(const std::vector<std::string>& rArgs) {
    static const char* const edits[] = {"union",  "intersection", "difference",
                                        "rename", "retag",        "delete"};
    std::vector<CliOptSpec> specs =
        cli_specs({io_flag_specs(), {{"json", {}, false}, {"drop-inputs", {}, false}}});
    for (const char* e : edits)
        specs.push_back({e, {}, true});
    auto p = cli_parse(rArgs, specs);
    if (!p.ordered.empty() && std::any_of(p.ordered.begin(), p.ordered.end(), [](const auto& rKv) {
            return rKv.first != "input-format" && rKv.first != "output-format";
        })) {
        if (p.positionals.size() != 2)
            throw std::runtime_error("regions: edits need exactly INFILE and OUTFILE");
        std::vector<meshioplusplus::RegionEdit> requested;
        for (const auto& [name, value] : p.ordered)
            if (name != "input-format" && name != "output-format")
                requested.push_back(cli_region_edit(name, value, !has_flag(p, "drop-inputs")));
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        Mesh out = meshioplusplus::edit_regions(mesh, requested);
        write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
        if (has_flag(p, "json")) {
            meshioplusplus::cli::JsonOut json(std::cout);
            cli_print_regions_json(json, out);
            return 0;
        }
        std::cout << "<meshio++ mesh regions> (" << out.NumRegions() << ") after "
                  << requested.size() << " edit(s)\n";
        for (std::size_t i = 0; i < out.NumRegions(); ++i) {
            const meshioplusplus::Region& r = out.Region(i);
            std::cout << "  " << r.mName << " (" << meshioplusplus::region_kind_name(r.mKind)
                      << ", " << r.NumEntries() << " entries";
            if (r.mDim >= 0)
                std::cout << ", dim=" << r.mDim;
            if (r.mTag >= 0)
                std::cout << ", tag=" << r.mTag;
            std::cout << ")\n";
        }
        return 0;
    }
    if (p.positionals.size() != 1)
        throw std::runtime_error("regions requires exactly INFILE (and OUTFILE with edits)");

    // Goes through registry_read_metadata rather than a full read: a native
    // metadata path costs nothing extra to report regions from an
    // already-read mesh (Exodus, and every fallback path), and this stays
    // cheap on any format -- nothing here needs the connectivity.
    std::string fmt;
    try {
        fmt = meshioplusplus::resolve_format(p.positionals[0], opt_value(p, "input-format"));
    } catch (const ReadError&) {
        fmt = meshioplusplus::sniff_format(p.positionals[0]);
        if (fmt.empty())
            throw;
    }
    const meshioplusplus::MeshMetadata meta =
        meshioplusplus::registry_read_metadata(p.positionals[0], fmt, {});

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginArray();
        for (const auto& r : meta.mRegions) {
            json.BeginObject();
            json.Field("name", r.mName);
            json.Field("kind", meshioplusplus::region_kind_name(r.mKind));
            json.Field("dim", r.mDim);
            json.Field("tag", r.mTag);
            json.Field("num_entries", r.mNumEntries);
            json.EndObject();
        }
        json.EndArray();
        return 0;
    }

    if (meta.mRegions.empty()) {
        std::cout << "<meshio++ mesh regions>\n  No regions.\n";
        if (meta.mFellBackToFullRead)
            std::cout << "  (the full mesh was read; this format may simply carry none)\n";
        return 0;
    }
    std::cout << "<meshio++ mesh regions> (" << meta.mRegions.size() << ")\n";
    for (const auto& r : meta.mRegions) {
        std::cout << "  " << r.mName << " (" << meshioplusplus::region_kind_name(r.mKind) << ", "
                  << r.mNumEntries << " entries";
        if (r.mDim >= 0)
            std::cout << ", dim=" << r.mDim;
        if (r.mTag >= 0)
            std::cout << ", tag=" << r.mTag;
        std::cout << ")\n";
    }
    return 0;
}

int cmd_ascii_binary(const std::vector<std::string>& rArgs, bool binary) {
    auto p = cli_parse(rArgs, input_flag_specs());
    if (p.positionals.size() != 1)
        throw std::runtime_error(std::string(binary ? "binary" : "ascii") +
                                 " requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    std::cout << "File size before: " << file_size_mb(infile) << "\n";
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    std::string fmt = meshioplusplus::resolve_format(infile, opt_value(p, "input-format"));
    if (fmt == "pcd")
        write_pcd_in_place(
            infile, mesh,
            binary ? meshioplusplus::PcdData::Binary : meshioplusplus::PcdData::Ascii);
    else if (!write_binary_variant(infile, mesh, fmt, binary, ""))
        throw std::runtime_error("don't know how to write '" + fmt + "' as " +
                                 (binary ? "binary" : "ASCII"));
    std::cout << "File size after: " << file_size_mb(infile) << "\n";
    return 0;
}

/// `--codec` value -> VtkCodec, rejecting anything that is not a block codec.
meshioplusplus::detail::VtkCodec codec_from_name(const std::string& rName) {
    using meshioplusplus::detail::VtkCodec;
    if (rName == "zlib")
        return VtkCodec::Zlib;
    if (rName == "lz4")
        return VtkCodec::LZ4;
    if (rName == "zstd")
        return VtkCodec::ZSTD;
    throw std::runtime_error("unknown --codec '" + rName + "' (expected zlib, lz4 or zstd)");
}

int cmd_compress(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(), {{"max", {"-max"}, false}, {"codec", {}, true}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("compress requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    bool max = has_flag(p, "max");
    int gzip = max ? 9 : 4;
    std::cout << "File size before: " << file_size_mb(infile) << "\n";
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    std::string fmt = meshioplusplus::resolve_format(infile, opt_value(p, "input-format"));

    // --codec only means something where a block codec is actually chosen.
    // Accepting and ignoring it elsewhere would be the worst outcome: the user
    // would believe they got zstd and silently get gzip (or plain binary).
    const bool has_codec = has_opt(p, "codec");
    if (has_codec && fmt != "vti" && fmt != "vtu" && fmt != "vtp")
        throw std::runtime_error("--codec is not applicable to '" + fmt +
                                 "'; it selects the VTK XML block codec and only "
                                 "vti/vtu/vtp have one");

    if (fmt == "ansys" || fmt == "gmsh" || fmt == "ply" || fmt == "stl" || fmt == "vtk") {
        write_binary_variant(infile, mesh, fmt, /*binary=*/true, "");
    } else if (fmt == "pcd") {
        // LZF over the struct-of-arrays layout: the one compression PCD defines.
        write_pcd_in_place(infile, mesh, meshioplusplus::PcdData::BinaryCompressed);
    } else if (fmt == "vtu" || fmt == "vtp") {
        meshioplusplus::detail::VtkCodec codec = meshioplusplus::detail::VtkCodec::Zlib;
        if (has_codec)
            codec = codec_from_name(opt_value(p, "codec"));
        else if (max)
            std::cerr << "note: the native CLI has no lzma variant; using zlib\n";
        if (fmt == "vtu")
            meshioplusplus::write_vtu_codec(infile, mesh, /*binary=*/true, codec);
        else
            meshioplusplus::write_vtp_codec(infile, mesh, /*binary=*/true, codec);
    } else if (fmt == "xdmf") {
        meshioplusplus::write_xdmf(infile, mesh, "HDF", gzip);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    } else if (fmt == "cgns") {
        meshioplusplus::write_cgns(infile, mesh, gzip);
    } else if (fmt == "h5m") {
        meshioplusplus::write_h5m(infile, mesh, /*add_global_ids=*/true, gzip);
#endif
    } else {
        throw std::runtime_error("don't know how to compress '" + fmt + "'" +
                                 compiled_out_hint(fmt));
    }
    std::cout << "File size after: " << file_size_mb(infile) << "\n";
    return 0;
}

int cmd_decompress(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, input_flag_specs());
    if (p.positionals.size() != 1)
        throw std::runtime_error("decompress requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    std::cout << "File size before: " << file_size_mb(infile) << "\n";
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    std::string fmt = meshioplusplus::resolve_format(infile, opt_value(p, "input-format"));

    if (fmt == "pcd") {
        write_pcd_in_place(infile, mesh, meshioplusplus::PcdData::Binary);
    } else if (fmt == "vtu") {
        meshioplusplus::write_vtu(infile, mesh, /*binary=*/true, /*zlib=*/false);
    } else if (fmt == "xdmf") {
        meshioplusplus::write_xdmf(infile, mesh, "HDF", /*gzip_level=*/-1);
#ifdef MESHIOPLUSPLUS_HAS_HDF5
    } else if (fmt == "cgns") {
        meshioplusplus::write_cgns(infile, mesh, /*gzip_level=*/-1);
    } else if (fmt == "h5m") {
        meshioplusplus::write_h5m(infile, mesh, /*add_global_ids=*/true, /*gzip_level=*/-1);
#endif
    } else {
        throw std::runtime_error("don't know how to decompress '" + fmt + "'" +
                                 compiled_out_hint(fmt));
    }
    std::cout << "File size after: " << file_size_mb(infile) << "\n";
    return 0;
}

std::string quality_value(double v) {
    if (v != v)  // NaN
        return "  n/a ";
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%8.4f", v);
    return buf;
}
std::string right(const std::string& rS, int w) {
    if (static_cast<int>(rS.size()) >= w)
        return rS;
    return std::string(static_cast<std::size_t>(w) - rS.size(), ' ') + rS;
}
std::string left(const std::string& rS, int w) {
    if (static_cast<int>(rS.size()) >= w)
        return rS;
    return rS + std::string(static_cast<std::size_t>(w) - rS.size(), ' ');
}

int cmd_quality(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({input_flag_specs(), {{"output", {"-o"}, true}, {"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("quality requires exactly INFILE");
    const std::string& infile = p.positionals[0];
    Mesh mesh = read_mesh_cli(infile, opt_value(p, "input-format"));
    auto report = meshioplusplus::compute_quality(mesh);
    if (has_flag(p, "json")) {
        const std::string output = opt_value(p, "output");
        if (!output.empty())
            write_mesh_cli(output, meshioplusplus::attach_quality(mesh), "");
        // compute_quality's Python dict, without the per-cell arrays.
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", report.mNumCells);
        json.Field("num_inverted", report.mNumInverted);
        json.Field("num_degenerate", report.mNumDegenerate);
        json.Key("metrics");
        json.BeginObject();
        for (const auto& [name, m] : report.mMetrics) {
            json.Key(name);
            json.BeginObject();
            json.Field("min", m.mMin);
            json.Field("max", m.mMax);
            json.Field("mean", m.mMean);
            json.Field("count", m.mCount);
            json.Key("histogram");
            json.BeginArray();
            for (auto h : m.mHistogram)
                json.Int(h);
            json.EndArray();
            json.EndObject();
        }
        json.EndObject();
        json.EndObject();
        return 0;
    }

    std::cout << "Mesh quality report for " << infile << "\n";
    std::cout << "  cells: " << report.mNumCells << "   inverted: " << report.mNumInverted
              << "   degenerate: " << report.mNumDegenerate << "\n";
    std::cout << "  " << left("metric", 24) << right("min", 10) << right("mean", 10)
              << right("max", 10) << right("count", 10) << "\n";
    for (const auto& [name, s] : report.mMetrics) {
        if (s.mCount == 0)
            continue;
        std::cout << "  " << left(name, 24) << right(quality_value(s.mMin), 10)
                  << right(quality_value(s.mMean), 10) << right(quality_value(s.mMax), 10)
                  << right(std::to_string(s.mCount), 10) << "\n";
    }

    std::string output = opt_value(p, "output");
    if (!output.empty())
        write_mesh_cli(output, meshioplusplus::attach_quality(mesh), "");
    return 0;
}

int cmd_curvature(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"no-mean", {}, false},
                                          {"no-gaussian", {}, false},
                                          {"dual-area", {}, true},
                                          {"include-boundary", {}, false},
                                          {"record-area", {}, false},
                                          {"record-principal", {}, false},
                                          {"region", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("curvature requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::CurvatureOptions options;
    options.mMean = !has_flag(p, "no-mean");
    options.mGaussian = !has_flag(p, "no-gaussian");
    const std::string dual = opt_value(p, "dual-area");
    options.mDualArea =
        meshioplusplus::curvature_dual_area_from_name(dual.empty() ? "mixed-voronoi" : dual);
    options.mIncludeBoundary = has_flag(p, "include-boundary");
    options.mRecordArea = has_flag(p, "record-area");
    options.mRecordPrincipal = has_flag(p, "record-principal");
    options.mRegion = opt_value(p, "region");

    meshioplusplus::CurvatureResult r = meshioplusplus::compute_curvature(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "curvature (" << meshioplusplus::curvature_dual_area_name(options.mDualArea)
                  << ")\n";
        // The Gauss-Bonnet oracle, printed beside its expected value: on a
        // closed surface the defects sum to 2*pi*chi whatever the
        // tessellation, so a reader can check the result without knowing the
        // estimator.
        std::cout << "  total angle defect:       " << std::fixed << std::setprecision(6)
                  << r.mTotalAngleDefect << "   (4*pi = " << (4.0 * std::numbers::pi)
                  << " for a closed genus-0 surface)\n";
        std::cout << "  boundary vertices (NaN):  " << r.mNumBoundary << "\n";
        std::cout << "  isolated vertices (NaN):  " << r.mNumIsolated << "\n";
        std::cout << "  degenerate triangles:     " << r.mNumDegenerate << "\n";
        std::cout << "  surface: ";
        if (r.mQuality.mWatertight)
            std::cout << "watertight\n";
        else
            std::cout << r.mQuality.mBoundaryEdges << " boundary / " << r.mQuality.mNonManifoldEdges
                      << " non-manifold / " << r.mQuality.mInconsistentPairs
                      << " inconsistent edge(s)\n";
        std::cout.unsetf(std::ios::floatfield);
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_normals(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"cell", {}, false},
                                          {"no-point", {}, false},
                                          {"weight", {}, true},
                                          {"split-angle", {}, true},
                                          {"record-parent-ids", {}, false},
                                          {"region", {}, true},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("normals requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::NormalsOptions options;
    options.mPointNormals = !has_flag(p, "no-point");
    options.mCellNormals = has_flag(p, "cell");
    const std::string weight = opt_value(p, "weight");
    options.mWeight = meshioplusplus::sdf_weight_from_name(weight.empty() ? "angle" : weight);
    if (has_opt(p, "split-angle")) {
        options.mSplit = true;
        options.mSplitAngle = meshioplusplus::detail::stod_c(opt_value(p, "split-angle"));
    }
    options.mRecordParentIds = has_flag(p, "record-parent-ids");
    options.mRegion = opt_value(p, "region");

    meshioplusplus::NormalsResult r = meshioplusplus::compute_normals(mesh, options);

    if (!has_flag(p, "quiet")) {
        std::cout << "normals (" << (weight.empty() ? "angle" : weight) << ")\n";
        std::cout << "  points added by the split: " << r.mNumAddedPoints << "\n";
        std::cout << "  points split:              " << r.mNumSplitPoints << "\n";
        std::cout << "  isolated points (NaN):     " << r.mNumIsolated << "\n";
        std::cout << "  undefined points (NaN):    " << r.mNumUndefined << "\n";
        std::cout << "  degenerate triangles:      " << r.mNumDegenerate << "\n";
        std::cout << "  surface: ";
        if (r.mQuality.mWatertight)
            std::cout << "watertight\n";
        else
            std::cout << r.mQuality.mBoundaryEdges << " boundary / " << r.mQuality.mNonManifoldEdges
                      << " non-manifold / " << r.mQuality.mInconsistentPairs
                      << " inconsistent edge(s)\n";
    }

    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

void cli_quality_gate_json(meshioplusplus::cli::JsonOut& rJson,
                           const meshioplusplus::QualityGateResult& rR) {
    rJson.BeginObject();
    rJson.Field("passed", rR.mPassed);
    rJson.Field("num_cells", rR.mReport.mNumCells);
    rJson.Field("num_inverted", rR.mReport.mNumInverted);
    rJson.Field("num_degenerate", rR.mReport.mNumDegenerate);
    rJson.Key("checks");
    rJson.BeginArray();
    for (const meshioplusplus::QualityCheck& c : rR.mChecks) {
        rJson.BeginObject();
        rJson.Field("name", c.mName);
        rJson.Field("metric", c.mMetric);
        rJson.Field("min", c.mMin);
        rJson.Field("max", c.mMax);
        rJson.Field("max_fraction", c.mMaxFraction);
        rJson.Field("evaluated", c.mEvaluated);
        rJson.Field("violations", c.mViolations);
        rJson.Field("fraction", c.mFraction);
        rJson.Field("worst", c.mWorst);
        rJson.Field("worst_cell", c.mWorstCell);
        rJson.Field("passed", c.mPassed);
        rJson.EndObject();
    }
    rJson.EndArray();
    rJson.EndObject();
}

int cmd_check(const std::vector<std::string>& rArgs) {
    // 0 pass, 1 fail, 2 could not check (unreadable file, bad specification):
    // a CI job must tell "the mesh is bad" from "the check did not run".
    meshioplusplus::QualityGateResult r;
    bool json = false;
    try {
        auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                             {{"require", {"-r"}, true},
                                              {"gate", {}, true},
                                              {"max-inverted", {}, true},
                                              {"max-degenerate", {}, true},
                                              {"json", {}, false}}}));
        if (p.positionals.size() != 1)
            throw std::runtime_error("check requires exactly INFILE");
        json = has_flag(p, "json");
        meshioplusplus::QualityGateOptions options;
        std::vector<std::string> specs = opt_values(p, "require");
        if (has_opt(p, "gate")) {
            auto in = meshioplusplus::detail::make_classic_ifstream(opt_value(p, "gate"));
            if (!in)
                throw std::runtime_error("check: cannot open '" + opt_value(p, "gate") + "'");
            specs.emplace_back(std::istreambuf_iterator<char>(in),
                               std::istreambuf_iterator<char>());
        }
        for (const std::string& spec : specs) {
            const auto t = meshioplusplus::parse_quality_thresholds(spec);
            options.mThresholds.insert(options.mThresholds.end(), t.begin(), t.end());
        }
        cli_opt_int64(p, "max-inverted", options.mMaxInverted);
        cli_opt_int64(p, "max-degenerate", options.mMaxDegenerate);
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        r = meshioplusplus::check_quality(mesh, options);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        cli_quality_gate_json(out, r);
    } else {
        std::cout << meshioplusplus::quality_gate_summary(r);
    }
    return r.mPassed ? 0 : 1;
}

int cmd_check_conformity(const std::vector<std::string>& rArgs) {
    // 0 conforming, 1 not, 2 could not check -- the `check` verb's convention.
    meshioplusplus::ConformityResult r;
    bool json = false;
    try {
        auto p = cli_parse(
            rArgs, cli_specs({io_flag_specs(), {{"tolerance", {}, true}, {"json", {}, false}}}));
        if (p.positionals.empty() || p.positionals.size() > 2)
            throw std::runtime_error("check-conformity requires INFILE and an optional OUTFILE");
        json = has_flag(p, "json");
        meshioplusplus::ConformityOptions options;
        cli_opt_double(p, "tolerance", options.mTolerance);
        options.mAttachFlags = p.positionals.size() == 2;
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        r = meshioplusplus::check_conformity(mesh, options);
        if (p.positionals.size() == 2)
            write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        out.BeginObject();
        out.Field("dimension", r.mDimension);
        out.Field("num_hanging_nodes", r.mNumHangingNodes);
        out.Field("num_t_junctions", r.mNumTJunctions);
        out.Field("num_partial_overlaps", r.mNumPartialOverlaps);
        out.Field("num_unwelded_facets", r.mNumUnweldedFacets);
        out.Field("num_boundary_facets", r.mNumBoundaryFacets);
        out.Field("num_non_manifold_facets", r.mNumNonManifoldFacets);
        out.Field("conforming", r.mConforming);
        out.Field("interface_mode", r.mInterfaceMode);
        cli_names_json(out, "warnings", r.mWarnings);
        out.EndObject();
    } else {
        std::cout << (r.mConforming ? "conforming" : "NOT conforming") << " (" << r.mDimension
                  << "-D cells examined)\n";
        std::cout << "  hanging nodes:       " << r.mNumHangingNodes << "\n";
        std::cout << "  T-junctions:         " << r.mNumTJunctions << "\n";
        std::cout << "  partial overlaps:    " << r.mNumPartialOverlaps << "\n";
        std::cout << "  unwelded facets:     " << r.mNumUnweldedFacets << "\n";
        std::cout << "  boundary facets:     " << r.mNumBoundaryFacets << "\n";
        std::cout << "  non-manifold facets: " << r.mNumNonManifoldFacets << "\n";
        std::cout << "  interface mode:      " << r.mInterfaceMode << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return r.mConforming ? 0 : 1;
}

int cmd_diagnose(const std::vector<std::string>& rArgs) {
    // 0 clean, 1 not, 2 could not examine -- the `check` verb's convention.
    meshioplusplus::DiagnoseReport r;
    std::vector<std::string> failed;
    bool json = false;
    try {
        auto p = cli_parse(rArgs, cli_specs({input_flag_specs(),
                                             {{"tolerance", {}, true},
                                              {"absolute", {}, false},
                                              {"no-intersections", {}, false},
                                              {"no-quality", {}, false},
                                              {"needle-ratio", {}, true},
                                              {"cap-angle", {}, true},
                                              {"max-listed", {}, true},
                                              {"fail-on", {}, true},
                                              {"json", {}, false}}}));
        if (p.positionals.size() != 1)
            throw std::runtime_error("diagnose requires INFILE");
        json = has_flag(p, "json");
        meshioplusplus::DiagnoseOptions options;
        cli_opt_double(p, "tolerance", options.mTolerance);
        options.mRelative = !has_flag(p, "absolute");
        options.mCheckIntersections = !has_flag(p, "no-intersections");
        options.mQuality = !has_flag(p, "no-quality");
        cli_opt_double(p, "needle-ratio", options.mNeedleRatio);
        cli_opt_double(p, "cap-angle", options.mCapAngle);
        cli_opt_int64(p, "max-listed", options.mMaxListed);
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        r = meshioplusplus::diagnose(mesh, options);
        failed = meshioplusplus::diagnose_failures(r, data_split_names(opt_value(p, "fail-on")));
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json)
        std::cout << meshioplusplus::diagnose_report_json(r) << "\n";
    else
        std::cout << meshioplusplus::diagnose_summary(r);
    return failed.empty() ? 0 : 1;
}

int cmd_check_tetrahedra(const std::vector<std::string>& rArgs) {
    // 0 valid, 1 not, 2 could not check -- the `check` verb's convention.
    meshioplusplus::TetrahedraCheckResult r;
    bool json = false;
    try {
        auto p =
            cli_parse(rArgs, cli_specs({input_flag_specs(),
                                        {{"zero-volume-factor", {}, true}, {"json", {}, false}}}));
        if (p.positionals.size() != 1)
            throw std::runtime_error("check-tetrahedra requires INFILE");
        json = has_flag(p, "json");
        meshioplusplus::TetrahedraCheckOptions options;
        cli_opt_double(p, "zero-volume-factor", options.mZeroVolumeFactor);
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        r = meshioplusplus::check_tetrahedra(mesh, options);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        out.BeginObject();
        out.Field("num_tetrahedra", r.mNumTetrahedra);
        out.Field("num_inverted", r.mNumInverted);
        out.Field("num_degenerate", r.mNumDegenerate);
        out.Field("num_overlaps", r.mNumOverlaps);
        out.Field("min_volume", r.mMinVolume);
        out.Field("max_volume", r.mMaxVolume);
        out.Field("valid", r.mValid);
        cli_names_json(out, "warnings", r.mWarnings);
        out.EndObject();
    } else {
        std::cout << (r.mValid ? "valid" : "NOT valid") << " (" << r.mNumTetrahedra
                  << " tetrahedra examined)\n";
        std::cout << "  inverted:    " << r.mNumInverted << "\n";
        std::cout << "  degenerate:  " << r.mNumDegenerate << "\n";
        std::cout << "  overlaps:    " << r.mNumOverlaps << "\n";
        char volume[64];
        meshioplusplus::detail::snprintf_c(volume, sizeof(volume), "%.6g", r.mMinVolume);
        std::cout << "  min volume:  " << volume << "\n";
        meshioplusplus::detail::snprintf_c(volume, sizeof(volume), "%.6g", r.mMaxVolume);
        std::cout << "  max volume:  " << volume << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return r.mValid ? 0 : 1;
}

int cmd_find_intersections(const std::vector<std::string>& rArgs) {
    // 0 clean, 1 intersections found, 2 could not check -- the `check` verb's convention.
    meshioplusplus::FindIntersectionsResult r;
    bool json = false, two = false;
    try {
        auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                             {{"other", {}, true},
                                              {"other-format", {}, true},
                                              {"segments", {}, true},
                                              {"region", {}, true},
                                              {"region-other", {}, true},
                                              {"max-pairs", {}, true},
                                              {"json", {}, false}}}));
        if (p.positionals.empty() || p.positionals.size() > 2)
            throw std::runtime_error("find-intersections requires INFILE and an optional OUTFILE");
        json = has_flag(p, "json");
        meshioplusplus::FindIntersectionsOptions options;
        options.mRegion = opt_value(p, "region");
        options.mRegionB = opt_value(p, "region-other");
        cli_opt_int64(p, "max-pairs", options.mMaxPairs);
        options.mAttachFlags = p.positionals.size() == 2;
        options.mSegments = has_opt(p, "segments");
        Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
        two = has_opt(p, "other");
        if (two) {
            Mesh other = read_mesh_cli(opt_value(p, "other"), opt_value(p, "other-format"));
            r = meshioplusplus::find_intersections(mesh, other, options);
        } else {
            r = meshioplusplus::find_intersections(mesh, options);
        }
        if (p.positionals.size() == 2)
            write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
        if (options.mSegments)
            write_mesh_cli(opt_value(p, "segments"), r.mSegments, "");
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
    if (json) {
        meshioplusplus::cli::JsonOut out(std::cout);
        out.BeginObject();
        out.Field("num_pairs", r.mNumPairs);
        out.Field("num_triangle_pairs", r.mNumTrianglePairs);
        out.Field("num_coplanar", r.mNumCoplanar);
        out.Field("num_segments", r.mNumSegments);
        out.Field("num_cells_a", r.mNumCellsA);
        out.Field("num_cells_b", r.mNumCellsB);
        out.Field("truncated", r.mTruncated);
        out.Field("clean", r.mClean);
        out.Key("pairs");
        out.BeginArray();
        for (const auto& r_pair : r.mPairs) {
            out.BeginArray();
            out.Int(r_pair[0]);
            out.Int(r_pair[1]);
            out.EndArray();
        }
        out.EndArray();
        cli_names_json(out, "warnings", r.mWarnings);
        out.EndObject();
    } else {
        if (r.mClean)
            std::cout << (two ? "no contacts between the two surfaces\n" : "no intersections\n");
        else
            std::cout << r.mNumPairs << " intersecting cell pairs (" << r.mNumTrianglePairs
                      << " triangle pairs, " << r.mNumCoplanar << " coplanar), " << r.mNumSegments
                      << " segments\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return r.mClean ? 0 : 1;
}

int cmd_thickness(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"other", {}, true},
                                          {"other-format", {}, true},
                                          {"direction", {}, true},
                                          {"max-distance", {}, true},
                                          {"min", {}, true},
                                          {"region", {}, true},
                                          {"region-other", {}, true},
                                          {"method", {}, true},
                                          {"cone-angle", {}, true},
                                          {"cone-rays", {}, true},
                                          {"two-sided", {}, false},
                                          {"max-normal-deviation", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.empty() || p.positionals.size() > 2)
        throw std::runtime_error("thickness requires INFILE and an optional OUTFILE");
    meshioplusplus::ThicknessOptions o;
    const std::string direction = has_opt(p, "direction") ? opt_value(p, "direction") : "auto";
    if (direction == "inward")
        o.mDirection = meshioplusplus::ThicknessDirection::Inward;
    else if (direction == "outward")
        o.mDirection = meshioplusplus::ThicknessDirection::Outward;
    else if (direction != "auto")
        throw std::runtime_error("thickness: --direction must be auto, inward or outward");
    cli_opt_double(p, "max-distance", o.mMaxDistance);
    const bool has_min = has_opt(p, "min");
    if (has_min)
        o.mThreshold = meshioplusplus::detail::stod_c(opt_value(p, "min"));
    o.mRegion = opt_value(p, "region");
    o.mRegionTarget = opt_value(p, "region-other");
    if (has_opt(p, "method"))
        o.mMethod = meshioplusplus::thickness_method_from_name(opt_value(p, "method"));
    cli_opt_double(p, "cone-angle", o.mConeAngleDeg);
    cli_opt_int64(p, "cone-rays", o.mConeRays);
    o.mTwoSided = has_flag(p, "two-sided");
    cli_opt_double(p, "max-normal-deviation", o.mMaxNormalDeviationDeg);
    o.mAttach = p.positionals.size() == 2;
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ThicknessResult r;
    if (has_opt(p, "other")) {
        Mesh other = read_mesh_cli(opt_value(p, "other"), opt_value(p, "other-format"));
        r = meshioplusplus::thickness(mesh, other, o);
    } else {
        r = meshioplusplus::thickness(mesh, o);
    }
    if (p.positionals.size() == 2)
        write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    const bool failed = has_min && r.mNumBelow > 0;
    const char* dir =
        r.mDirection == meshioplusplus::ThicknessDirection::Outward ? "outward" : "inward";
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("direction", std::string(dir));
        json.Field("num_cells", r.mNumCells);
        json.Field("num_hit", r.mNumHit);
        json.Field("num_missed", r.mNumMissed);
        json.Field("num_below", r.mNumBelow);
        json.Field("min_cell", r.mMinCell);
        json.Field("min", r.mMin);
        json.Field("max", r.mMax);
        json.Field("mean", r.mMean);
        json.Field("max_distance", r.mMaxDistance);
        json.Field("method",
                   std::string(r.mMethod == meshioplusplus::ThicknessMethod::Sphere ? "sphere"
                               : r.mMethod == meshioplusplus::ThicknessMethod::Cone ? "cone"
                                                                                    : "ray"));
        json.Field("p2", r.mP2);
        json.Field("p95", r.mP95);
        json.Key("min_point");
        json.BeginArray();
        for (double v : r.mMinPoint)
            json.Number(v);
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        if (has_min) {
            json.Field("threshold", o.mThreshold);
            json.Field("passed", !failed);
        }
        json.EndObject();
    } else {
        auto g = [](double v) {
            char buf[32];
            meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.9g", v);
            return std::string(buf);
        };
        const char* meth = r.mMethod == meshioplusplus::ThicknessMethod::Sphere ? "sphere"
                           : r.mMethod == meshioplusplus::ThicknessMethod::Cone ? "cone"
                                                                                : "ray";
        std::cout << dir << " " << meth << " from " << r.mNumCells << " cells: " << r.mNumHit
                  << " hit, " << r.mNumMissed << " missed\n";
        if (r.mNumHit > 0) {
            char pct[64];
            meshioplusplus::detail::snprintf_c(pct, sizeof(pct), ", p2 %.6g, p95 %.6g", r.mP2,
                                               r.mP95);
            std::cout << "  min " << g(r.mMin) << " (cell " << r.mMinCell << "), max " << g(r.mMax)
                      << ", mean " << g(r.mMean) << pct << "\n";
        }
        if (has_min) {
            char lim[32];
            meshioplusplus::detail::snprintf_c(lim, sizeof(lim), "%g", o.mThreshold);
            std::cout << "  " << (failed ? "FAIL" : "pass") << ": " << r.mNumBelow
                      << " cells below " << lim << "\n";
        }
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return failed ? 1 : 0;
}

// The fitted primitive of patch label @p Patch in a mesh fit-primitives wrote.
void cli_fitted_primitive(const Mesh& rMesh, std::int64_t Patch, std::int64_t& rType,
                          std::array<double, 10>& rParams) {
    if (!rMesh.HasFieldData("fit:patch_params") || !rMesh.HasFieldData("fit:patch_id") ||
        !rMesh.HasFieldData("fit:patch_type"))
        throw std::runtime_error(
            "deviation: the reference carries no fit:patch_params (run fit-primitives first)");
    const NDArray& ids = rMesh.FieldData("fit:patch_id");
    for (std::size_t r = 0; r < ids.Size(); ++r) {
        if (meshioplusplus::detail::read_int(ids, r) != Patch)
            continue;
        rType = meshioplusplus::detail::read_int(rMesh.FieldData("fit:patch_type"), r);
        const NDArray& prm = rMesh.FieldData("fit:patch_params");
        for (std::size_t k = 0; k < 10; ++k)
            rParams[k] = meshioplusplus::detail::read_double(prm, r * 10 + k);
        return;
    }
    throw std::runtime_error("deviation: no fitted patch " + std::to_string(Patch));
}

int cmd_deviation(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"reference-format", {}, true},
                                          {"patch", {}, true},
                                          {"element", {}, true},
                                          {"tolerance", {}, true},
                                          {"min-share", {}, true},
                                          {"bins", {}, true},
                                          {"range", {}, true},
                                          {"max-normal-angle", {}, true},
                                          {"reference-region", {}, true},
                                          {"register", {}, false},
                                          {"json", {}, false}}}));
    if (p.positionals.size() < 2 || p.positionals.size() > 3)
        throw std::runtime_error("deviation requires SCAN REFERENCE and an optional OUTFILE");
    meshioplusplus::DeviationOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    cli_opt_int64(p, "bins", o.mBins);
    cli_opt_double(p, "max-normal-angle", o.mMaxNormalAngleDeg);
    o.mReferenceRegion = opt_value(p, "reference-region");
    o.mRegister = has_flag(p, "register");
    if (has_opt(p, "range")) {
        const std::string text = opt_value(p, "range");
        const std::size_t comma = text.find(',');
        if (comma == std::string::npos)
            throw std::runtime_error("deviation: --range takes LO,HI");
        o.mRangeMin = meshioplusplus::detail::stod_c(text.substr(0, comma));
        o.mRangeMax = meshioplusplus::detail::stod_c(text.substr(comma + 1));
        if (!(o.mRangeMin < o.mRangeMax))
            throw std::runtime_error("deviation: range must be (lo, hi) with lo < hi");
    }
    const bool has_share = has_opt(p, "min-share");
    const double min_share =
        has_share ? meshioplusplus::detail::stod_c(opt_value(p, "min-share")) : 0.0;
    o.mAttach = p.positionals.size() == 3;
    Mesh scan = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    Mesh ref = read_mesh_cli(p.positionals[1], opt_value(p, "reference-format"));
    meshioplusplus::DeviationResult r;
    if (has_opt(p, "element")) {
        const auto [type, params] = meshioplusplus::measure_element_primitive(
            meshioplusplus::measure_element(ref, opt_value(p, "element")));
        r = meshioplusplus::deviation_to_primitive(scan, type, params, o);
    } else if (has_opt(p, "patch")) {
        std::int64_t patch = 0, type = 0;
        cli_opt_int64(p, "patch", patch);
        std::array<double, 10> params{};
        cli_fitted_primitive(ref, patch, type, params);
        r = meshioplusplus::deviation_to_primitive(scan, type, params, o);
    } else {
        r = meshioplusplus::deviation(scan, ref, o);
    }
    if (p.positionals.size() == 3)
        write_mesh_cli(p.positionals[2], r.mMesh, opt_value(p, "output-format"));
    const bool failed = has_share && o.mTolerance > 0.0 && !(r.mShareWithin >= min_share);
    const char* levels[5] = {"p1", "p5", "p50", "p95", "p99"};
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_points", r.mNumPoints);
        json.Field("num_measured", r.mNumMeasured);
        json.Field("num_outside_range", r.mNumOutsideRange);
        json.Field("num_without_normal", r.mNumWithoutNormal);
        json.Field("min", r.mMin);
        json.Field("max", r.mMax);
        json.Field("mean", r.mMean);
        json.Field("rms", r.mRms);
        json.Field("sigma", r.mSigma);
        json.Field("share_within", r.mShareWithin);
        json.Field("suggested_range", r.mSuggestedRange);
        json.Key("percentiles");
        json.BeginObject();
        for (std::size_t k = 0; k < 5; ++k)
            json.Field(levels[k], r.mPercentiles[k]);
        json.EndObject();
        json.Key("histogram_edges");
        json.BeginArray();
        for (double v : r.mHistogramEdges)
            json.Number(v);
        json.EndArray();
        json.Key("histogram_counts");
        json.BeginArray();
        for (std::int64_t v : r.mHistogramCounts)
            json.Int(v);
        json.EndArray();
        cli_names_json(json, "warnings", r.mWarnings);
        if (r.mRegistered) {
            json.Field("registered", true);
            cli_matrix_json(json, "matrix", r.mMatrix);
            json.Field("registration_rms", r.mRegistrationRms);
        }
        if (has_share) {
            json.Field("min_share", min_share);
            json.Field("passed", !failed);
        }
        json.EndObject();
    } else {
        auto g = [](double v, const char* pFmt) {
            char buf[32];
            meshioplusplus::detail::snprintf_c(buf, sizeof(buf), pFmt, v);
            return std::string(buf);
        };
        std::cout << r.mNumMeasured << " of " << r.mNumPoints << " points measured\n";
        if (r.mNumMeasured > 0) {
            std::cout << "  min " << g(r.mMin, "%.9g") << ", max " << g(r.mMax, "%.9g") << ", mean "
                      << g(r.mMean, "%.9g") << ", rms " << g(r.mRms, "%.9g") << ", sigma "
                      << g(r.mSigma, "%.9g") << "\n";
            std::cout << "  ";
            for (std::size_t k = 0; k < 5; ++k)
                std::cout << (k ? ", " : "") << levels[k] << " " << g(r.mPercentiles[k], "%.6g");
            std::cout << "; suggested range +-" << g(r.mSuggestedRange, "%.6g") << "\n";
        }
        if (o.mTolerance > 0.0)
            std::cout << "  " << g(100.0 * r.mShareWithin, "%.2f") << "% within +-"
                      << g(o.mTolerance, "%g") << "\n";
        if (has_share)
            std::cout << "  " << (failed ? "FAIL" : "pass") << ": share >= " << g(min_share, "%g")
                      << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return failed ? 1 : 0;
}

int cmd_deviation_regions(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"tolerance", {}, true},
                                          {"field", {}, true},
                                          {"prefix", {}, true},
                                          {"min-area", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("deviation-regions requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "tolerance"))
        throw std::runtime_error("deviation-regions: --tolerance is required");
    meshioplusplus::DeviationRegionsOptions o;
    cli_opt_double(p, "tolerance", o.mTolerance);
    if (has_opt(p, "field"))
        o.mField = opt_value(p, "field");
    if (has_opt(p, "prefix"))
        o.mPrefix = opt_value(p, "prefix");
    cli_opt_double(p, "min-area", o.mMinArea);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::DeviationRegionsResult r = meshioplusplus::deviation_regions(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("regions");
        json.BeginArray();
        for (const meshioplusplus::DeviationRegionRecord& g : r.mRegions) {
            json.BeginObject();
            json.Field("name", g.mName);
            json.Field("sign", g.mSign);
            json.Field("num_cells", g.mNumCells);
            json.Field("area", g.mArea);
            json.Field("extreme", g.mExtreme);
            json.Field("mean", g.mMean);
            json.Field("volume", g.mVolume);
            json.Key("centroid");
            json.BeginArray();
            for (double v : g.mCentroid)
                json.Number(v);
            json.EndArray();
            json.Key("bounds");
            json.BeginArray();
            for (double v : g.mBounds)
                json.Number(v);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        json.Field("num_excess", r.mNumExcess);
        json.Field("num_missing", r.mNumMissing);
        json.Field("num_dropped", r.mNumDropped);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
    } else {
        auto g6 = [](double v) {
            char buf[32];
            meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", v);
            return std::string(buf);
        };
        std::cout << r.mNumExcess << " excess and " << r.mNumMissing
                  << " missing region(s) beyond +-" << g6(o.mTolerance) << "\n";
        for (const meshioplusplus::DeviationRegionRecord& g : r.mRegions)
            std::cout << "  " << g.mName << ": " << g.mNumCells << " cells, area " << g6(g.mArea)
                      << ", extreme " << g6(g.mExtreme) << ", volume " << g6(g.mVolume)
                      << ", centroid (" << g6(g.mCentroid[0]) << ", " << g6(g.mCentroid[1]) << ", "
                      << g6(g.mCentroid[2]) << ")\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

int cmd_exaggerate(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"field", {}, true},
                                          {"scale", {}, true},
                                          {"clamp", {}, true},
                                          {"smooth-fraction", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("exaggerate requires exactly INFILE and OUTFILE");
    meshioplusplus::ExaggerateOptions o;
    if (has_opt(p, "field"))
        o.mField = opt_value(p, "field");
    cli_opt_double(p, "scale", o.mScale);
    cli_opt_double(p, "clamp", o.mClamp);
    cli_opt_double(p, "smooth-fraction", o.mSmoothFraction);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ExaggerateResult r = meshioplusplus::exaggerate(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("clamp", r.mClamp);
        json.Field("radius", r.mRadius);
        json.Field("num_moved", r.mNumMoved);
        cli_names_json(json, "warnings", r.mWarnings);
        json.EndObject();
    } else {
        char a[32], b[32];
        meshioplusplus::detail::snprintf_c(a, sizeof(a), "%.6g", r.mClamp);
        meshioplusplus::detail::snprintf_c(b, sizeof(b), "%.6g", r.mRadius);
        std::cout << r.mNumMoved << " points moved; clamp +-" << a << ", smoothing radius " << b
                  << "\n";
        cli_print_warnings(std::cout, "  warning: ", r.mWarnings);
    }
    return 0;
}

int cmd_colorize(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"field", {}, true},
                                          {"cmap", {}, true},
                                          {"vmin", {}, true},
                                          {"vmax", {}, true},
                                          {"symmetric", {}, false},
                                          {"steps", {}, true},
                                          {"nan-color", {}, true},
                                          {"component", {}, true},
                                          {"json", {}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("colorize requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "field"))
        throw std::runtime_error("colorize: --field is required");
    meshioplusplus::ColorizeOptions o;
    o.mField = opt_value(p, "field");
    if (has_opt(p, "cmap"))
        o.mCmap = opt_value(p, "cmap");
    if (has_opt(p, "vmin") != has_opt(p, "vmax"))
        throw std::runtime_error("meshio++: colorize: give both vmin and vmax, or neither");
    cli_opt_double(p, "vmin", o.mVMin);
    cli_opt_double(p, "vmax", o.mVMax);
    if (has_opt(p, "vmin") && !(o.mVMin < o.mVMax))
        throw std::runtime_error("meshio++: colorize: vmin must be below vmax");
    o.mSymmetric = has_flag(p, "symmetric");
    cli_opt_int64(p, "steps", o.mSteps);
    if (has_opt(p, "nan-color"))
        o.mNanColor = opt_value(p, "nan-color");
    cli_opt_int64(p, "component", o.mComponent);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::ColorizeResult r = meshioplusplus::colorize(mesh, o);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("vmin", r.mVMin);
        json.Field("vmax", r.mVMax);
        json.Field("location", r.mLocation);
        json.EndObject();
    } else {
        char a[32], b[32];
        meshioplusplus::detail::snprintf_c(a, sizeof(a), "%.6g", r.mVMin);
        meshioplusplus::detail::snprintf_c(b, sizeof(b), "%.6g", r.mVMax);
        std::cout << o.mField << " coloured on the " << r.mLocation << "s over [" << a << ", " << b
                  << "]\n";
    }
    return 0;
}

int cmd_feature_edges(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"angle", {}, true},
                                          {"no-feature", {}, false},
                                          {"no-boundary", {}, false},
                                          {"no-non-manifold", {}, false},
                                          {"no-inconsistent", {}, false},
                                          {"region", {}, true}},
                                         report_flag_specs()}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("feature-edges requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::FeatureEdgeOptions options;
    cli_opt_double(p, "angle", options.mFeatureAngleDeg);
    options.mFeature = !has_flag(p, "no-feature");
    options.mBoundary = !has_flag(p, "no-boundary");
    options.mNonManifold = !has_flag(p, "no-non-manifold");
    options.mInconsistent = !has_flag(p, "no-inconsistent");
    options.mRegion = opt_value(p, "region");
    meshioplusplus::FeatureEdgeResult r = meshioplusplus::feature_edges(mesh, options);
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    const std::size_t edges = r.mMesh.NumCellBlocks() ? r.mMesh.Cells(0).NumCells() : 0;
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("edges", edges);
        json.Field("num_feature", r.mNumFeature);
        json.Field("num_boundary", r.mNumBoundary);
        json.Field("num_non_manifold", r.mNumNonManifold);
        json.Field("num_inconsistent", r.mNumInconsistent);
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        char deg[32];
        meshioplusplus::detail::snprintf_c(deg, sizeof(deg), "%g", options.mFeatureAngleDeg);
        std::cout << "feature edges (" << deg << " degrees): " << edges << " written\n";
        std::cout << "  sharp:        " << r.mNumFeature << "\n";
        std::cout << "  boundary:     " << r.mNumBoundary << "\n";
        std::cout << "  non-manifold: " << r.mNumNonManifold << "\n";
        std::cout << "  inconsistent: " << r.mNumInconsistent << "\n";
    }
    return 0;
}

// A segment method by name.
meshioplusplus::SegmentMethod cli_segment_method(const std::string& rName, const char* pCommand) {
    if (rName == "angle")
        return meshioplusplus::SegmentMethod::Angle;
    if (rName == "primitive")
        return meshioplusplus::SegmentMethod::Primitive;
    throw std::runtime_error(std::string(pCommand) + ": the method must be 'angle' or 'primitive'");
}

}  // namespace meshioplusplus::cli_verbs
