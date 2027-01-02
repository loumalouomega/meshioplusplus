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

int cmd_stats(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({input_flag_specs(), {{"json", {}, false}}}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("stats requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::StatsReport s = meshioplusplus::compute_stats(mesh);

    auto vec3 = [&](const double* pV) {
        return "[" + stats_g6(pV[0]) + ", " + stats_g6(pV[1]) + ", " + stats_g6(pV[2]) + "]";
    };

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        auto vec = [&](const char* pKey, const double* pV) {
            json.Key(pKey);
            json.BeginArray();
            for (int k = 0; k < 3; ++k)
                json.Number(pV[k]);
            json.EndArray();
        };
        json.BeginObject();
        json.Field("num_points", static_cast<std::int64_t>(s.mNumPoints));
        json.Field("num_cells", static_cast<std::int64_t>(s.mNumCells));
        vec("bbox_min", s.mBBoxMin);
        vec("bbox_max", s.mBBoxMax);
        vec("extent", s.mExtent);
        vec("centroid", s.mCentroid);
        json.Key("cell_type_counts");
        json.BeginObject();
        for (const auto& kv : s.mCellTypeCounts)
            json.Field(kv.first, static_cast<std::int64_t>(kv.second));
        json.EndObject();
        json.Field("total_area", s.mTotalArea);
        json.Field("signed_volume", s.mSignedVolume);
        json.Field("unsigned_volume", s.mUnsignedVolume);
        json.Field("num_inverted", static_cast<std::int64_t>(s.mNumInverted));
        json.EndObject();
        return 0;
    }

    std::cout << "<meshio++ geometric stats>\n";
    std::cout << "  points:          " << s.mNumPoints << "\n";
    std::cout << "  cells:           " << s.mNumCells << "\n";
    std::cout << "  bbox min:        " << vec3(s.mBBoxMin) << "\n";
    std::cout << "  bbox max:        " << vec3(s.mBBoxMax) << "\n";
    std::cout << "  extent:          " << vec3(s.mExtent) << "\n";
    std::cout << "  centroid:        " << vec3(s.mCentroid) << "\n";
    std::cout << "  cell types:\n";
    for (const auto& kv : s.mCellTypeCounts)
        std::cout << "    " << kv.first << ": " << kv.second << "\n";
    std::cout << "  total area:      " << stats_g6(s.mTotalArea) << "\n";
    std::cout << "  signed volume:   " << stats_g6(s.mSignedVolume) << "\n";
    std::cout << "  unsigned volume: " << stats_g6(s.mUnsignedVolume) << "\n";
    std::cout << "  inverted cells:  " << s.mNumInverted << "\n";
    return 0;
}

// --------------------------------------------------------------------------
// `data` — the nested verb group over the data operations
//
// These act on the mesh's point/cell/field data arrays; the geometry is never
// modified. Mirrors the Python CLI's nine verbs one-for-one, including the
// colon-splitting rules, so the two surfaces stay interchangeable.
// --------------------------------------------------------------------------

/// The three location flags every data verb accepts, in report order.
const char* const DATA_LOCATION_FLAGS[3] = {"point", "cell", "field"};

meshioplusplus::DataLocation data_location_of_flag(int i) {
    switch (i) {
        case 0:
            return meshioplusplus::DataLocation::Point;
        case 1:
            return meshioplusplus::DataLocation::Cell;
        default:
            return meshioplusplus::DataLocation::Field;
    }
}

/// "OLD:NEW" split on the LAST colon, because data names routinely contain
/// colons (`gmsh:physical`). Identical rule to the Python CLI and doc/cli.md.
std::pair<std::string, std::string> data_split_rename(const std::string& rValue) {
    const std::size_t pos = rValue.rfind(':');
    if (pos == std::string::npos || pos == 0 || pos + 1 >= rValue.size())
        throw std::runtime_error("data rename: expected OLD:NEW, got '" + rValue + "'");
    return {rValue.substr(0, pos), rValue.substr(pos + 1)};
}

/// "NAME = EXPR" split on the FIRST '='.
std::pair<std::string, std::string> data_split_assignment(const std::string& rValue) {
    const std::size_t pos = rValue.find('=');
    if (pos == std::string::npos)
        throw std::runtime_error("data calc: expected 'NAME = EXPRESSION', got '" + rValue + "'");
    auto trim = [](const std::string& s) {
        const std::size_t b = s.find_first_not_of(" \t");
        const std::size_t e = s.find_last_not_of(" \t");
        return b == std::string::npos ? std::string() : s.substr(b, e - b + 1);
    };
    const std::string name = trim(rValue.substr(0, pos));
    const std::string expr = trim(rValue.substr(pos + 1));
    if (name.empty() || expr.empty())
        throw std::runtime_error("data calc: expected 'NAME = EXPRESSION', got '" + rValue + "'");
    return {name, expr};
}

/// The IO options every data verb shares.
std::vector<CliOptSpec> data_io_specs(bool with_output) {
    return with_output ? io_flag_specs() : input_flag_specs();
}

std::string data_g6(double v) {
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.6g", v);
    return buf;
}

int cmd_data_info(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(false);
    specs.push_back({"json", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 1)
        throw std::runtime_error("data info requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    meshioplusplus::DataInfoReport r = meshioplusplus::data_info(mesh);

    if (has_flag(p, "json")) {
        // The keys of the Python `data_info` report, in its order.
        meshioplusplus::cli::JsonOut json(std::cout);
        auto numbers = [&](const char* pKey, const std::vector<double>& rV) {
            json.Key(pKey);
            json.BeginArray();
            for (double v : rV)
                json.Number(v);
            json.EndArray();
        };
        json.BeginArray();
        for (const auto& a : r.mArrays) {
            json.BeginObject();
            json.Field("location", meshioplusplus::data_location_name(a.mLocation));
            json.Field("name", a.mName);
            json.Field("dtype", meshioplusplus::dtype_numpy_str(a.mDtype));
            json.Key("shape");
            json.BeginArray();
            for (auto d : a.mShape)
                json.Int(static_cast<std::int64_t>(d));
            json.EndArray();
            json.Field("num_blocks", static_cast<std::int64_t>(a.mNumBlocks));
            json.Field("num_entries", static_cast<std::int64_t>(a.mNumEntries));
            json.Field("num_components", static_cast<std::int64_t>(a.mNumComponents));
            json.Field("num_values", static_cast<std::int64_t>(a.mNumValues));
            json.Field("min", a.mMin);
            json.Field("max", a.mMax);
            json.Field("mean", a.mMean);
            numbers("min_per_component", a.mMinPerComponent);
            numbers("max_per_component", a.mMaxPerComponent);
            numbers("mean_per_component", a.mMeanPerComponent);
            json.Field("num_nan", static_cast<std::int64_t>(a.mNumNan));
            json.Field("num_inf", static_cast<std::int64_t>(a.mNumInf));
            json.Field("num_finite", static_cast<std::int64_t>(a.mNumFinite));
            json.Field("inconsistent_blocks", a.mInconsistentBlocks);
            json.EndObject();
        }
        json.EndArray();
        return 0;
    }

    std::cout << "<meshio++ data summary>\n";
    if (r.mArrays.empty()) {
        std::cout << "  (the mesh carries no data arrays)\n";
        return 0;
    }
    std::cout << "  location    name                 dtype  comp  entries          min"
                 "          max         mean   nan   inf\n";
    std::cout << "  " << std::string(104, '-') << "\n";
    for (const auto& a : r.mArrays) {
        char line[512];
        (void)std::snprintf(
            line, sizeof(line), "  %-11s %-20s %-6s %4lld %8lld %12s %12s %12s %5lld %5lld",
            meshioplusplus::data_location_name(a.mLocation), a.mName.c_str(),
            meshioplusplus::dtype_numpy_str(a.mDtype), static_cast<long long>(a.mNumComponents),
            static_cast<long long>(a.mNumEntries), data_g6(a.mMin).c_str(), data_g6(a.mMax).c_str(),
            data_g6(a.mMean).c_str(), static_cast<long long>(a.mNumNan),
            static_cast<long long>(a.mNumInf));
        std::cout << line << "\n";
        if (a.mInconsistentBlocks)
            std::cout << "              (warning: cell blocks disagree in components)\n";
    }
    return 0;
}

int cmd_data_rename(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data rename requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    int total = 0;
    for (int i = 0; i < 3; ++i) {
        for (const std::string& spec : opt_values(p, DATA_LOCATION_FLAGS[i])) {
            auto [old_name, new_name] = data_split_rename(spec);
            mesh = meshioplusplus::data_rename(mesh, data_location_of_flag(i), old_name, new_name);
            std::cout << "renamed " << meshioplusplus::data_location_name(data_location_of_flag(i))
                      << " '" << old_name << "' -> '" << new_name << "'\n";
            ++total;
        }
    }
    if (total == 0)
        std::cout << "data rename: nothing to do (pass --point/--cell/--field OLD:NEW)\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_drop(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"ignore-missing", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data drop requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const bool ignore = has_flag(p, "ignore-missing");

    for (int i = 0; i < 3; ++i) {
        if (!has_opt(p, DATA_LOCATION_FLAGS[i]))
            continue;
        const std::vector<std::string> names =
            data_split_names(opt_value(p, DATA_LOCATION_FLAGS[i]));
        if (names.empty())
            continue;
        mesh = meshioplusplus::data_drop(mesh, data_location_of_flag(i), names, ignore);
        std::cout << "dropped " << meshioplusplus::data_location_name(data_location_of_flag(i))
                  << ": ";
        for (std::size_t k = 0; k < names.size(); ++k)
            std::cout << (k ? ", " : "") << names[k];
        std::cout << "\n";
    }
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_keep(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"ignore-missing", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data keep requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));
    const bool ignore = has_flag(p, "ignore-missing");

    for (int i = 0; i < 3; ++i) {
        // A location the user did not name is left alone; naming it with an
        // empty list means "keep nothing there".
        if (!has_opt(p, DATA_LOCATION_FLAGS[i]))
            continue;
        const std::vector<std::string> names =
            data_split_names(opt_value(p, DATA_LOCATION_FLAGS[i]));
        mesh = meshioplusplus::data_keep(mesh, data_location_of_flag(i), names, ignore);
        std::cout << "kept " << meshioplusplus::data_location_name(data_location_of_flag(i))
                  << ": ";
        if (names.empty()) {
            std::cout << "(nothing)";
        } else {
            for (std::size_t k = 0; k < names.size(); ++k)
                std::cout << (k ? ", " : "") << names[k];
        }
        std::cout << "\n";
    }
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_to_cell(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"keys", {}, true});
    specs.push_back({"target-suffix", {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data to-cell requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::DataAverageOptions opts;
    opts.names = data_split_names(opt_value(p, "keys"));
    opts.suffix = opt_value(p, "target-suffix");
    const std::size_t n = opts.names.empty() ? mesh.NumPointData() : opts.names.size();
    Mesh out = meshioplusplus::point_data_to_cell_data(mesh, opts);
    std::cout << "averaged " << n << " point_data array(s) onto the cells\n";
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_to_point(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"keys", {}, true});
    specs.push_back({"weighted", {}, false});
    specs.push_back({"target-suffix", {}, true});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data to-point requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::DataAverageOptions opts;
    opts.names = data_split_names(opt_value(p, "keys"));
    opts.weight = has_flag(p, "weighted") ? meshioplusplus::CellPointWeight::Measure
                                          : meshioplusplus::CellPointWeight::Uniform;
    opts.suffix = opt_value(p, "target-suffix");
    const std::size_t n = opts.names.empty() ? mesh.NumCellData() : opts.names.size();
    Mesh out = meshioplusplus::cell_data_to_point_data(mesh, opts);
    std::cout << "averaged " << n << " cell_data array(s) onto the points ("
              << (has_flag(p, "weighted") ? "measure-weighted" : "unweighted") << ")\n";
    write_mesh_cli(p.positionals[1], out, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_calc(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"overwrite", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data calc requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    int total = 0;
    for (int i = 0; i < 3; ++i) {
        for (const std::string& spec : opt_values(p, DATA_LOCATION_FLAGS[i])) {
            auto [name, expr] = data_split_assignment(spec);
            meshioplusplus::DataCalcOptions opts;
            opts.location = data_location_of_flag(i);
            opts.output = name;
            opts.overwrite = has_flag(p, "overwrite");
            mesh = meshioplusplus::data_calc(mesh, expr, opts);
            std::cout << "computed " << meshioplusplus::data_location_name(opts.location) << " '"
                      << name << "' = " << expr << "\n";
            ++total;
        }
    }
    if (total == 0)
        std::cout << "data calc: nothing to do (pass --point/--cell/--field 'NAME = EXPR')\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

/// Shared body of `data clamp` and `data normalize`.
int cmd_data_condition_impl(const std::vector<std::string>& rArgs, bool clamp) {
    auto specs = data_io_specs(true);
    for (const char* loc : DATA_LOCATION_FLAGS)
        specs.push_back({loc, {}, true});
    specs.push_back({"magnitude", {}, false});
    specs.push_back({"nan", {}, true});
    specs.push_back({"nan-value", {}, true});
    specs.push_back({"suffix", {}, true});
    if (clamp) {
        specs.push_back({"min", {}, true});
        specs.push_back({"max", {}, true});
    } else {
        specs.push_back({"to", {}, true});
        specs.push_back({"zero-mean", {}, false});
    }
    auto p = cli_parse(rArgs, specs);
    const char* verb = clamp ? "data clamp" : "data normalize";
    if (p.positionals.size() != 2)
        throw std::runtime_error(std::string(verb) + " requires exactly INFILE and OUTFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    const bool zero_mean = !clamp && has_flag(p, "zero-mean");
    double lo = 0.0;
    double hi = 1.0;
    if (clamp) {
        if (!has_opt(p, "min") || !has_opt(p, "max"))
            throw std::runtime_error("data clamp requires --min and --max");
        lo = meshioplusplus::detail::stod_c(opt_value(p, "min"));
        hi = meshioplusplus::detail::stod_c(opt_value(p, "max"));
    } else if (!zero_mean) {
        const std::vector<std::string> parts = data_split_names(opt_value(p, "to", "0,1"));
        if (parts.size() != 2)
            throw std::runtime_error("data normalize: --to expects LO,HI");
        lo = meshioplusplus::detail::stod_c(parts[0]);
        hi = meshioplusplus::detail::stod_c(parts[1]);
    }

    int touched = 0;
    for (int i = 0; i < 3; ++i) {
        if (!has_opt(p, DATA_LOCATION_FLAGS[i]))
            continue;
        meshioplusplus::DataConditionOptions opts;
        opts.location = data_location_of_flag(i);
        opts.names = data_split_names(opt_value(p, DATA_LOCATION_FLAGS[i]));
        opts.mode = clamp ? meshioplusplus::ConditionMode::Clamp
                          : (zero_mean ? meshioplusplus::ConditionMode::Standardize
                                       : meshioplusplus::ConditionMode::Normalize);
        opts.scope = has_flag(p, "magnitude") ? meshioplusplus::ConditionScope::Magnitude
                                              : meshioplusplus::ConditionScope::Component;
        opts.lo = lo;
        opts.hi = hi;
        opts.nan_policy = meshioplusplus::nan_policy_from_name(opt_value(p, "nan", "ignore"));
        opts.nan_replacement = meshioplusplus::detail::stod_c(opt_value(p, "nan-value", "0"));
        opts.suffix = opt_value(p, "suffix");
        mesh = meshioplusplus::data_condition(mesh, opts);
        std::cout << (clamp ? "clamped " : "normalized ")
                  << meshioplusplus::data_location_name(opts.location) << " ";
        if (opts.names.empty()) {
            std::cout << "(all)";
        } else {
            for (std::size_t k = 0; k < opts.names.size(); ++k)
                std::cout << (k ? ", " : "") << opts.names[k];
        }
        if (zero_mean && !clamp)
            std::cout << " to zero mean / unit std\n";
        else
            std::cout << " to [" << data_g6(lo) << ", " << data_g6(hi) << "]\n";
        ++touched;
    }
    if (touched == 0)
        std::cout << verb << ": nothing to do (pass --point/--cell/--field NAME)\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

// `data invariants` derives von Mises / principal / hydrostatic / deviatoric
// fields from a symmetric (6-component) or general 3x3 (9-component) tensor
// array. See doc/tensor_invariants.md.
int cmd_data_invariants(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"point", {}, true});
    specs.push_back({"cell", {}, true});
    specs.push_back({"outputs", {}, true});
    specs.push_back({"prefix", {}, true});
    specs.push_back({"suffix", {}, true});
    specs.push_back({"no-overwrite", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data invariants requires exactly INFILE and OUTFILE");
    if (has_opt(p, "point") == has_opt(p, "cell"))
        throw std::runtime_error(
            "data invariants requires exactly one of --point NAMES or --cell NAMES");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::TensorInvariantsOptions opts;
    const bool cell = has_opt(p, "cell");
    opts.location = cell ? meshioplusplus::DataLocation::Cell : meshioplusplus::DataLocation::Point;
    opts.names = data_split_names(opt_value(p, cell ? "cell" : "point"));
    opts.outputs = has_opt(p, "outputs")
                       ? meshioplusplus::tensor_invariant_from_name(opt_value(p, "outputs"))
                       : meshioplusplus::TensorInvariant::All;
    opts.prefix = opt_value(p, "prefix");
    opts.suffix = opt_value(p, "suffix");
    opts.overwrite = !has_flag(p, "no-overwrite");

    mesh = meshioplusplus::tensor_invariants(mesh, opts);
    std::cout << "computed invariants for " << meshioplusplus::data_location_name(opts.location)
              << " ";
    if (opts.names.empty()) {
        std::cout << "(all tensor-shaped)";
    } else {
        for (std::size_t k = 0; k < opts.names.size(); ++k)
            std::cout << (k ? ", " : "") << opts.names[k];
    }
    std::cout << "\n";
    write_mesh_cli(p.positionals[1], mesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_data_clamp(const std::vector<std::string>& rArgs) {
    return cmd_data_condition_impl(rArgs, /*clamp=*/true);
}

int cmd_data_normalize(const std::vector<std::string>& rArgs) {
    return cmd_data_condition_impl(rArgs, /*clamp=*/false);
}

// `data gradient` is a slight departure from the rest of this group: it is a
// mesh operation (it reads geometry and topology), not one of the data_* family.
// It lives here because it consumes and produces data arrays, which is where a
// user looks for it. See doc/gradient.md.
int cmd_data_gradient(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"op", {}, true});
    specs.push_back({"method", {}, true});
    specs.push_back({"location", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"component", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data gradient requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("data gradient requires --array NAME");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::GradientOptions opts;
    opts.mArrayName = opt_value(p, "array");
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mOperator = meshioplusplus::gradient_operator_from_name(opt_value(p, "op", "gradient"));
    opts.mMethod = meshioplusplus::gradient_method_from_name(opt_value(p, "method", "green-gauss"));
    opts.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location", "cell"));
    opts.mOutputName = opt_value(p, "output");
    cli_opt_int(p, "component", opts.mComponent);
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::GradientResult r = meshioplusplus::gradient(mesh, opts);
    if (!has_flag(p, "quiet")) {
        const std::string name =
            opts.mOutputName.empty()
                ? opts.mArrayName + meshioplusplus::gradient_suffix(opts.mOperator)
                : opts.mOutputName;
        std::cout << "wrote " << meshioplusplus::data_location_name(opts.mLocation) << " '" << name
                  << "' (" << opt_value(p, "method", "green-gauss") << ")\n";
        std::cout << "  cells skipped (NaN):      " << r.mNumSkipped << "\n";
        std::cout << "  cells fell back to GG:    " << r.mNumFallback << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `data hessian` is `data gradient`'s companion one order further: a
// composition of TWO gradient() calls, not a new kernel. See
// doc/hessian.md.
int cmd_data_hessian(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"method", {}, true});
    specs.push_back({"location", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data hessian requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("data hessian requires --array NAME");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::HessianOptions opts;
    opts.mArrayName = opt_value(p, "array");
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mMethod = meshioplusplus::gradient_method_from_name(opt_value(p, "method", "green-gauss"));
    opts.mLocation = meshioplusplus::data_location_from_name(opt_value(p, "location", "cell"));
    opts.mOutputName = opt_value(p, "output");
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::HessianResult r = meshioplusplus::hessian(mesh, opts);
    if (!has_flag(p, "quiet")) {
        const std::string name = opts.mOutputName.empty()
                                     ? opts.mArrayName + std::string(meshioplusplus::kHessianSuffix)
                                     : opts.mOutputName;
        std::cout << "wrote " << meshioplusplus::data_location_name(opts.mLocation) << " '" << name
                  << "' (" << opt_value(p, "method", "green-gauss") << ")\n";
        std::cout << "  cells skipped (NaN):      " << r.mNumSkipped << "\n";
        std::cout << "  cells fell back to GG:    " << r.mNumFallback << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `data integrate` is `data gradient`'s companion the other direction: a
// **mesh** operation (it reads cell measures), living here because it reduces
// data arrays, not because it belongs to the no-geometry data_* bundle. See
// doc/field_integration.md.
int cmd_data_integrate(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(false);
    specs.push_back({"array", {}, true});
    specs.push_back({"json", {}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 1)
        throw std::runtime_error("data integrate requires exactly INFILE");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::DataIntegrateOptions opts;
    opts.mArrayNames = opt_values(p, "array");
    meshioplusplus::DataIntegrateReport r = meshioplusplus::data_integrate(mesh, opts);

    auto print_region = [](const meshioplusplus::FieldIntegralRegion& reg) {
        const std::string label = reg.mName.empty() ? "(whole mesh)" : reg.mName;
        char line[128];
        (void)std::snprintf(line, sizeof(line), "    %-20s cells=%-6lld skipped=%-4lld",
                            label.c_str(), static_cast<long long>(reg.mNumCells),
                            static_cast<long long>(reg.mNumSkipped));
        std::cout << line << " total=[";
        for (std::size_t k = 0; k < reg.mTotalPerComponent.size(); ++k)
            std::cout << (k ? ", " : "") << data_g6(reg.mTotalPerComponent[k]);
        std::cout << "] mean=[";
        for (std::size_t k = 0; k < reg.mMeanPerComponent.size(); ++k)
            std::cout << (k ? ", " : "") << data_g6(reg.mMeanPerComponent[k]);
        std::cout << "]\n";
    };

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        auto region = [&](const meshioplusplus::FieldIntegralRegion& reg) {
            auto numbers = [&](const char* pKey, const std::vector<double>& rV) {
                json.Key(pKey);
                json.BeginArray();
                for (double v : rV)
                    json.Number(v);
                json.EndArray();
            };
            json.BeginObject();
            json.Field("name", reg.mName);
            json.Field("num_cells", static_cast<std::int64_t>(reg.mNumCells));
            json.Field("num_skipped", static_cast<std::int64_t>(reg.mNumSkipped));
            numbers("domain_measure_per_component", reg.mDomainMeasurePerComponent);
            numbers("total_per_component", reg.mTotalPerComponent);
            numbers("mean_per_component", reg.mMeanPerComponent);
            json.Key("num_nan_per_component");
            json.BeginArray();
            for (auto v : reg.mNumNanPerComponent)
                json.Int(static_cast<std::int64_t>(v));
            json.EndArray();
            json.EndObject();
        };
        json.BeginArray();
        for (const auto& a : r.mArrays) {
            json.BeginObject();
            json.Field("name", a.mName);
            json.Field("num_components", static_cast<std::int64_t>(a.mNumComponents));
            json.Key("domain");
            region(a.mDomain);
            json.Key("regions");
            json.BeginArray();
            for (const auto& reg : a.mRegions)
                region(reg);
            json.EndArray();
            json.EndObject();
        }
        json.EndArray();
        return 0;
    }

    std::cout << "<meshio++ field integration>\n";
    if (r.mArrays.empty()) {
        std::cout << "  (the mesh carries no cell_data arrays)\n";
        return 0;
    }
    for (const auto& a : r.mArrays) {
        std::cout << "  " << a.mName << " (" << a.mNumComponents << " component(s))\n";
        print_region(a.mDomain);
        for (const auto& reg : a.mRegions)
            print_region(reg);
    }
    return 0;
}

// `data estimate-error` is a slight departure from the rest of this group too,
// for the same reason `data gradient` is: a mesh operation (it reads geometry
// and topology), living here because it consumes and produces data arrays. It
// composes `gradient` with the point<->cell averaging round trip to produce
// the ZZ recovery-based error indicator `refine`'s own `--where` consumes. See
// doc/error.md.
int cmd_data_estimate_error(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"method", {}, true});
    specs.push_back({"marking", {}, true});
    specs.push_back({"marking-value", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"marked", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data estimate-error requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "array"))
        throw std::runtime_error("data estimate-error requires --array NAME");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::ErrorOptions opts;
    opts.mArrayName = opt_value(p, "array");
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mMethod = meshioplusplus::error_method_from_name(opt_value(p, "method", "zz"));
    opts.mMarking = meshioplusplus::error_marking_from_name(opt_value(p, "marking", "none"));
    cli_opt_double(p, "marking-value", opts.mMarkingValue);
    opts.mOutputName = opt_value(p, "output");
    opts.mMarkedName = opt_value(p, "marked");
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::ErrorResult r = meshioplusplus::estimate_error(mesh, opts);
    if (!has_flag(p, "quiet")) {
        const std::string name =
            opts.mOutputName.empty() ? "error:" + opt_value(p, "method", "zz") : opts.mOutputName;
        std::cout << "wrote cell_data '" << name << "' (" << opt_value(p, "method", "zz") << ")\n";
        std::cout << "  global error:             " << r.mGlobalError << "\n";
        std::cout << "  cells skipped (NaN):      " << r.mNumSkipped << "\n";
        const std::string marking = opt_value(p, "marking", "none");
        if (marking != "none") {
            const std::string marked_name =
                opts.mMarkedName.empty() ? "error:marked" : opts.mMarkedName;
            std::cout << "  wrote cell_data '" << marked_name << "' (" << marking << ")\n";
            std::cout << "  cells marked:             " << r.mNumMarked << "\n";
        }
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

// `data error-size` follows `data estimate-error`: it turns the per-cell
// indicator that command writes into the per-point size field
// `mesh-cad-surface --background` reads (Zienkiewicz and Zhu 1987, roadmap
// 6.10.2). See doc/error.md.
int cmd_data_error_size(const std::vector<std::string>& rArgs) {
    auto specs = data_io_specs(true);
    specs.push_back({"array", {}, true});
    specs.push_back({"target-error", {}, true});
    specs.push_back({"order", {}, true});
    specs.push_back({"min-size", {}, true});
    specs.push_back({"max-size", {}, true});
    specs.push_back({"output", {}, true});
    specs.push_back({"overwrite", {}, false});
    specs.push_back({"json", {}, false});
    specs.push_back({"quiet", {"-q"}, false});
    auto p = cli_parse(rArgs, specs);
    if (p.positionals.size() != 2)
        throw std::runtime_error("data error-size requires exactly INFILE and OUTFILE");
    if (!has_opt(p, "target-error"))
        throw std::runtime_error("data error-size requires --target-error E");
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    meshioplusplus::ErrorSizeOptions opts;
    // The defaults here must stay string-identical to the Python CLI's.
    opts.mErrorArray = opt_value(p, "array", "error:zz");
    opts.mTargetError = meshioplusplus::detail::stod_c(opt_value(p, "target-error"));
    cli_opt_double(p, "order", opts.mOrder);
    cli_opt_double(p, "min-size", opts.mMinSize);
    cli_opt_double(p, "max-size", opts.mMaxSize);
    opts.mOutputName = opt_value(p, "output", meshioplusplus::kErrorSizeName);
    opts.mOverwrite = has_flag(p, "overwrite");

    meshioplusplus::ErrorSizeResult r = meshioplusplus::error_size(mesh, opts);
    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Field("num_cells", r.mNumCells);
        json.Field("num_skipped", r.mNumSkipped);
        json.Field("num_clamped", r.mNumClamped);
        json.Field("min_size", r.mMinSize);
        json.Field("max_size", r.mMaxSize);
        json.EndObject();
        std::cout << "\n";
    } else if (!has_flag(p, "quiet")) {
        char lo[32];
        char hi[32];
        meshioplusplus::detail::snprintf_c(lo, sizeof(lo), "%.6g", r.mMinSize);
        meshioplusplus::detail::snprintf_c(hi, sizeof(hi), "%.6g", r.mMaxSize);
        std::cout << "wrote point_data '" << opts.mOutputName << "' (from '" << opts.mErrorArray
                  << "')\n";
        std::cout << "  sizes:                    " << lo << " to " << hi << "\n";
        std::cout << "  cells evaluated:          " << r.mNumCells << "\n";
        std::cout << "  cells skipped:            " << r.mNumSkipped << "\n";
        std::cout << "  sizes clamped:            " << r.mNumClamped << "\n";
    }
    write_mesh_cli(p.positionals[1], r.mMesh, opt_value(p, "output-format"));
    return 0;
}

/// One report counter, printed as an integer when it is one (most are counts;
/// only e.g. Smooth's MaxDisplacement is genuinely fractional).
void pipeline_print_counter(std::ostream& rOut, double value) {
    if (value == std::floor(value) && std::abs(value) < 1e15)
        rOut << static_cast<long long>(value);
    else
        rOut << value;
}

int cmd_pipeline(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({{{"input", {}, true}, {"output", {}, true}}, report_flag_specs()}));
    if (p.positionals.size() != 1)
        throw std::runtime_error("pipeline requires exactly SETTINGS.json");
    // One parse for both document shapes: a sequence document (a glob/list
    // Input, a {step} Output, Mode/Parallel/Workers) runs through the sequence
    // driver, and a plain single-file one takes the physically unchanged
    // v9.11.0 path -- so nobody has to know which kind of document they hold.
    meshioplusplus::SequencePipeline pipeline =
        meshioplusplus::parse_sequence_file(p.positionals[0]);
    if (has_opt(p, "input")) {
        pipeline.mInput.mPaths = {opt_value(p, "input")};
        pipeline.mInput.mPattern.clear();
    }
    cli_opt_string(p, "output", pipeline.mOutput.mPath);
    meshioplusplus::PipelineReport report;
    if (pipeline.mVersion == 2) {
        // Spatial v2 has one current mesh, not an implicit time/branch cross-product.
        auto spatial = meshioplusplus::parse_pipeline_file(p.positionals[0]);
        cli_opt_string(p, "input", spatial.mInput.mPath);
        cli_opt_string(p, "output", spatial.mOutput.mPath);
        report = meshioplusplus::run_pipeline(spatial);
    } else {
        report = meshioplusplus::run_sequence_pipeline(pipeline);
    }

    if (has_flag(p, "json")) {
        meshioplusplus::cli::JsonOut json(std::cout);
        json.BeginObject();
        json.Key("steps");
        json.BeginArray();
        for (const auto& step : report.mSteps) {
            json.BeginObject();
            json.Field("op", step.mOp);
            for (const auto& counter : step.mCounters) {
                // A counter is a count unless it has a fractional part.
                const double v = counter.second;
                json.Key(counter.first);
                if (std::isfinite(v) && v == std::floor(v) && std::fabs(v) < 9.0e15)
                    json.Int(static_cast<std::int64_t>(v));
                else
                    json.Number(v);
            }
            json.EndObject();
        }
        json.EndArray();
        json.Key("warnings");
        json.BeginArray();
        for (const auto& warning : report.mWarnings)
            json.String(warning);
        json.EndArray();
        json.EndObject();
    } else if (!has_flag(p, "quiet")) {
        for (std::size_t i = 0; i < report.mSteps.size(); ++i) {
            const auto& step = report.mSteps[i];
            std::cout << "step " << (i + 1) << ": " << step.mOp;
            for (std::size_t c = 0; c < step.mCounters.size(); ++c) {
                std::cout << (c ? ", " : " (") << step.mCounters[c].first << "=";
                pipeline_print_counter(std::cout, step.mCounters[c].second);
                if (c + 1 == step.mCounters.size())
                    std::cout << ")";
            }
            std::cout << "\n";
        }
        for (const auto& warning : report.mWarnings)
            std::cout << "warning: " << warning << "\n";
        std::cout << "wrote " << pipeline.mOutput.mPath << "\n";
    }
    return 0;
}

int cmd_mcp(const std::vector<std::string>& rArgs) {
    const auto p = cli_parse(rArgs, {{"root", {}, true},
                                     {"tools", {}, true},
                                     {"cache-mb", {}, true},
                                     {"list-tools", {}, false}});
    if (!p.positionals.empty())
        throw std::runtime_error("mcp takes no positional arguments");
    meshioplusplus::McpOptions options;
    if (const char* p_root = std::getenv("MESHIOPLUSPLUS_MCP_ROOT"))
        options.mRoot = p_root;
    if (has_opt(p, "root")) {
        options.mRoot = opt_value(p, "root");
        // An unset variable in the client's settings must not lift the limit.
        if (options.mRoot.empty())
            throw std::runtime_error("mcp: --root needs a directory");
    }
    if (has_opt(p, "tools"))
        options.mTools = data_split_names(opt_value(p, "tools"));
    if (has_opt(p, "cache-mb")) {
        std::int64_t mib = 0;
        cli_opt_int64(p, "cache-mb", mib);
        options.mCacheBytes = std::max<std::int64_t>(mib, 0) * (std::int64_t{1} << 20);
    }
    meshioplusplus::McpServer server(std::move(options));
    if (has_flag(p, "list-tools")) {
        for (const std::string& r_name : server.ToolNames())
            std::cout << r_name << "\n";
        return 0;
    }
    server.ServeStdio();
    return 0;
}

void print_data_usage(std::ostream& rOut) {
    rOut << "usage: meshioplusplus data <subcommand> [options]\n\n"
            "Operations on a mesh's data arrays (the geometry is never modified).\n\n"
            "subcommands:\n"
            "  info        Summarize every data array (dtype/shape/min/max/mean/NaN)\n"
            "  rename      Rename data arrays (--point OLD:NEW, split on the last ':')\n"
            "  drop        Drop data arrays by name (--point A,B)\n"
            "  keep        Keep only the named data arrays (--point T,p)\n"
            "  to-cell     Average point_data onto the cells\n"
            "  to-point    Average cell_data onto the points (--weighted)\n"
            "  calc        Derive an array from an expression (--point 'n = norm(v)')\n"
            "  clamp       Clamp values into [--min, --max]\n"
            "  normalize   Rescale to --to LO,HI (or --zero-mean)\n"
            "  gradient    Differentiate a point_data field (--array NAME --op "
            "gradient|divergence|curl|vorticity_magnitude|q_criterion|lambda2|strain_rate|"
            "green_lagrange|helicity)\n"
            "  hessian     Second derivative of a scalar point_data field "
            "(--array NAME), gradient's companion one order further\n"
            "  integrate   Cell-measure-weighted total/mean of a cell_data field, "
            "whole mesh and per named Cell region (--array NAME, repeatable)\n"
            "  estimate-error  Recovery-based error indicator (--array NAME "
            "--marking none|absolute|fraction|dorfler)\n"
            "  error-size  Per-point size field from a per-cell error indicator "
            "(--target-error E [--array error:zz] [--order P] [--min-size H] "
            "[--max-size H] [--output size] [--json])\n\n";
}

int cmd_data(const std::vector<std::string>& rArgs) {
    if (rArgs.empty()) {
        print_data_usage(std::cerr);
        return 2;
    }
    const std::string& sub = rArgs[0];
    const std::vector<std::string> rest(rArgs.begin() + 1, rArgs.end());
    if (sub == "-h" || sub == "--help") {
        print_data_usage(std::cout);
        return 0;
    }
    if (sub == "info")
        return cmd_data_info(rest);
    if (sub == "rename")
        return cmd_data_rename(rest);
    if (sub == "drop")
        return cmd_data_drop(rest);
    if (sub == "keep")
        return cmd_data_keep(rest);
    if (sub == "to-cell")
        return cmd_data_to_cell(rest);
    if (sub == "to-point")
        return cmd_data_to_point(rest);
    if (sub == "calc")
        return cmd_data_calc(rest);
    if (sub == "clamp")
        return cmd_data_clamp(rest);
    if (sub == "normalize")
        return cmd_data_normalize(rest);
    if (sub == "invariants")
        return cmd_data_invariants(rest);
    if (sub == "gradient")
        return cmd_data_gradient(rest);
    if (sub == "hessian")
        return cmd_data_hessian(rest);
    if (sub == "integrate")
        return cmd_data_integrate(rest);
    if (sub == "estimate-error")
        return cmd_data_estimate_error(rest);
    if (sub == "error-size")
        return cmd_data_error_size(rest);
    std::cerr << "error: unknown data subcommand '" << sub << "'\n\n";
    print_data_usage(std::cerr);
    return 2;
}

int cmd_reorder(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(
        rArgs, cli_specs({io_flag_specs(), {{"method", {"-m"}, true}, {"report", {"-r"}, false}}}));
    if (p.positionals.size() != 2)
        throw std::runtime_error("reorder requires exactly INFILE and OUTFILE");
    std::string method_name = opt_value(p, "method", "rcm");
    auto method = meshioplusplus::reorder_method_from_name(method_name);
    Mesh mesh = read_mesh_cli(p.positionals[0], opt_value(p, "input-format"));

    std::int64_t before = 0;
    bool report = has_flag(p, "report");
    if (report)
        before = meshioplusplus::compute_bandwidth(mesh);
    auto result = meshioplusplus::reorder(mesh, method);
    if (report) {
        std::int64_t after = meshioplusplus::compute_bandwidth(result.mMesh);
        std::cout << "bandwidth (" << method_name << "): " << before << " -> " << after << "\n";
    }
    write_mesh_cli(p.positionals[1], result.mMesh, opt_value(p, "output-format"));
    return 0;
}

std::string sci3(double v) {
    char buf[32];
    meshioplusplus::detail::snprintf_c(buf, sizeof(buf), "%.3e", v);
    return buf;
}

void print_data_diff(const std::string& rSection, const meshioplusplus::DataDiff& rDd) {
    if (!rDd.mOnlyInA.empty())
        std::cout << rSection << ": only in A: " << join(rDd.mOnlyInA) << "\n";
    if (!rDd.mOnlyInB.empty())
        std::cout << rSection << ": only in B: " << join(rDd.mOnlyInB) << "\n";
    for (const auto& ad : rDd.mShared) {
        if (ad.mShapeMismatch)
            std::cout << rSection << "['" << ad.mName << "']: shape mismatch\n";
        else if (!ad.mExact)
            std::cout << rSection << "['" << ad.mName << "']: max_abs=" << sci3(ad.mMaxAbsError)
                      << " max_rel=" << sci3(ad.mMaxRelError) << " exceeding=" << ad.mNumExceeding
                      << "\n";
    }
}

// `diff --json`: the Python `diff` report (the pybind dict), with `regions`;
// the object is left open so the caller can add `equal`.
void cli_diff_json(meshioplusplus::cli::JsonOut& rJson, const meshioplusplus::DiffReport& rRep) {
    auto array_diff = [&](const meshioplusplus::ArrayDiff& rAd) {
        rJson.BeginObject();
        rJson.Field("name", rAd.mName);
        rJson.Field("shape_mismatch", rAd.mShapeMismatch);
        rJson.Field("size_a", static_cast<std::int64_t>(rAd.mSizeA));
        rJson.Field("size_b", static_cast<std::int64_t>(rAd.mSizeB));
        rJson.Field("max_abs_error", rAd.mMaxAbsError);
        rJson.Field("max_rel_error", rAd.mMaxRelError);
        rJson.Field("worst_index", static_cast<std::int64_t>(rAd.mWorstIndex));
        rJson.Field("num_exceeding", static_cast<std::int64_t>(rAd.mNumExceeding));
        rJson.Field("exact", rAd.mExact);
        rJson.EndObject();
    };
    auto data_diff = [&](const char* pKey, const meshioplusplus::DataDiff& rDd) {
        rJson.Key(pKey);
        rJson.BeginObject();
        cli_names_json(rJson, "only_in_a", rDd.mOnlyInA);
        cli_names_json(rJson, "only_in_b", rDd.mOnlyInB);
        rJson.Key("shared");
        rJson.BeginArray();
        for (const auto& ad : rDd.mShared)
            array_diff(ad);
        rJson.EndArray();
        rJson.EndObject();
    };
    rJson.BeginObject();
    rJson.Field("verdict", meshioplusplus::diff_verdict_name(rRep.mVerdict));
    rJson.Field("unordered", rRep.mUnordered);
    rJson.Field("correspondence_failed", rRep.mCorrespondenceFailed);
    rJson.Field("point_count_mismatch", rRep.mPointCountMismatch);
    rJson.Field("num_points_a", static_cast<std::int64_t>(rRep.mNumPointsA));
    rJson.Field("num_points_b", static_cast<std::int64_t>(rRep.mNumPointsB));
    rJson.Key("points");
    array_diff(rRep.mPoints);
    rJson.Field("block_count_mismatch", rRep.mBlockCountMismatch);
    rJson.Field("num_blocks_a", static_cast<std::int64_t>(rRep.mNumBlocksA));
    rJson.Field("num_blocks_b", static_cast<std::int64_t>(rRep.mNumBlocksB));
    rJson.Key("blocks");
    rJson.BeginArray();
    for (const auto& bd : rRep.mBlocks) {
        rJson.BeginObject();
        rJson.Field("block", static_cast<std::int64_t>(bd.mBlock));
        rJson.Field("type_a", bd.mTypeA);
        rJson.Field("type_b", bd.mTypeB);
        rJson.Field("count_a", static_cast<std::int64_t>(bd.mCountA));
        rJson.Field("count_b", static_cast<std::int64_t>(bd.mCountB));
        rJson.Field("type_mismatch", bd.mTypeMismatch);
        rJson.Field("count_mismatch", bd.mCountMismatch);
        rJson.Field("conn_mismatch_count", static_cast<std::int64_t>(bd.mConnMismatchCount));
        rJson.Key("first_mismatches");
        rJson.BeginArray();
        for (auto f : bd.mFirstMismatches)
            rJson.Int(static_cast<std::int64_t>(f));
        rJson.EndArray();
        rJson.EndObject();
    }
    rJson.EndArray();
    data_diff("point_data", rRep.mPointData);
    data_diff("cell_data", rRep.mCellData);
    data_diff("field_data", rRep.mFieldData);
    rJson.Key("regions");
    rJson.BeginObject();
    cli_names_json(rJson, "only_in_a", rRep.mRegions.mOnlyInA);
    cli_names_json(rJson, "only_in_b", rRep.mRegions.mOnlyInB);
    cli_names_json(rJson, "changed", rRep.mRegions.mChanged);
    rJson.EndObject();
    cli_names_json(rJson, "messages", rRep.mMessages);
}

int cmd_diff(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, {
                                  {"input-format-a", {}, true},
                                  {"input-format-b", {}, true},
                                  {"atol", {}, true},
                                  {"rtol", {}, true},
                                  {"unordered", {}, false},
                                  {"exact", {}, false},
                                  {"quiet", {"-q"}, false},
                                  {"json", {}, false},
                              });
    if (p.positionals.size() != 2)
        throw std::runtime_error("diff requires exactly two mesh files A and B");
    Mesh a = read_mesh_cli(p.positionals[0], opt_value(p, "input-format-a"));
    Mesh b = read_mesh_cli(p.positionals[1], opt_value(p, "input-format-b"));

    meshioplusplus::DiffOptions opts;
    cli_opt_double(p, "atol", opts.atol);
    cli_opt_double(p, "rtol", opts.rtol);
    opts.unordered = has_flag(p, "unordered");
    auto report = meshioplusplus::diff(a, b, opts);
    if (has_flag(p, "json")) {
        const bool equal = report.mVerdict == meshioplusplus::DiffVerdict::Identical ||
                           (report.mVerdict == meshioplusplus::DiffVerdict::EqualWithinTolerance &&
                            !has_flag(p, "exact"));
        meshioplusplus::cli::JsonOut json(std::cout);
        cli_diff_json(json, report);
        // cli_diff_json leaves the object open for the CLI's own key.
        json.Field("equal", equal);
        json.EndObject();
        return equal ? 0 : 1;
    }

    if (!has_flag(p, "quiet")) {
        std::cout << "verdict: " << meshioplusplus::diff_verdict_name(report.mVerdict) << "\n";
        for (const auto& msg : report.mMessages)
            std::cout << "  note: " << msg << "\n";
        if (report.mPointCountMismatch) {
            std::cout << "points: count/dim differ (" << report.mNumPointsA << " vs "
                      << report.mNumPointsB << ")\n";
        } else if (report.mPoints.mShapeMismatch) {
            std::cout << "points: shape mismatch\n";
        } else if (!report.mPoints.mExact) {
            std::cout << "points: max_abs=" << sci3(report.mPoints.mMaxAbsError)
                      << " max_rel=" << sci3(report.mPoints.mMaxRelError)
                      << " exceeding=" << report.mPoints.mNumExceeding
                      << " worst_index=" << report.mPoints.mWorstIndex << "\n";
        }
        if (report.mBlockCountMismatch)
            std::cout << "cells: block count differs (" << report.mNumBlocksA << " vs "
                      << report.mNumBlocksB << ")\n";
        for (const auto& bd : report.mBlocks) {
            if (bd.mTypeMismatch)
                std::cout << "cells[" << bd.mBlock << "]: type " << bd.mTypeA << " vs " << bd.mTypeB
                          << "\n";
            else if (bd.mCountMismatch)
                std::cout << "cells[" << bd.mBlock << "] (" << bd.mTypeA << "): count "
                          << bd.mCountA << " vs " << bd.mCountB << "\n";
            else if (bd.mConnMismatchCount > 0) {
                std::cout << "cells[" << bd.mBlock << "] (" << bd.mTypeA
                          << "): " << bd.mConnMismatchCount << " connectivity mismatch(es)";
                if (!bd.mFirstMismatches.empty()) {
                    std::cout << " [first: ";
                    for (std::size_t i = 0; i < bd.mFirstMismatches.size(); ++i)
                        std::cout << (i ? ", " : "") << bd.mFirstMismatches[i];
                    std::cout << "]";
                }
                std::cout << "\n";
            }
        }
        print_data_diff("point_data", report.mPointData);
        print_data_diff("cell_data", report.mCellData);
        print_data_diff("field_data", report.mFieldData);

        // Named regions (doc/regions.md). This used to be the Python shim's
        // job alone -- sets never reached the C++ core, so the native CLI's
        // diff simply omitted them.
        const meshioplusplus::RegionDiff& rd = report.mRegions;
        if (rd.Differs()) {
            std::cout << "regions:\n";
            if (!rd.mOnlyInA.empty())
                std::cout << "  only in A: " << join(rd.mOnlyInA) << "\n";
            if (!rd.mOnlyInB.empty())
                std::cout << "  only in B: " << join(rd.mOnlyInB) << "\n";
            if (!rd.mChanged.empty())
                std::cout << "  differing membership: " << join(rd.mChanged) << "\n";
        }
    }

    bool exact = has_flag(p, "exact");
    bool equal = report.mVerdict == meshioplusplus::DiffVerdict::Identical ||
                 (report.mVerdict == meshioplusplus::DiffVerdict::EqualWithinTolerance && !exact);
    return equal ? 0 : 1;
}

// `merge-partitions PIECE... OUTFILE` (roadmap 10.4): the pieces of one
// decomposition, halos dropped, merged back by global ids.
int cmd_merge_partitions(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"keep-ghosts", {}, false}, {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() < 2)
        throw std::runtime_error(
            "merge-partitions: need at least one piece and an output file "
            "(e.g. `meshioplusplus merge-partitions p0.vtu p1.vtu out.vtu`)");
    const std::string in_fmt = opt_value(p, "input-format");
    std::vector<Mesh> pieces;
    pieces.reserve(p.positionals.size() - 1);
    for (std::size_t i = 0; i + 1 < p.positionals.size(); ++i)
        pieces.push_back(read_mesh_cli(p.positionals[i], in_fmt));
    std::vector<const Mesh*> ptrs;
    ptrs.reserve(pieces.size());
    for (const Mesh& m : pieces)
        ptrs.push_back(&m);
    meshioplusplus::MergePartitionsOptions options;
    options.mDropGhosts = !has_flag(p, "keep-ghosts");
    meshioplusplus::MergePartitionsResult result = meshioplusplus::merge_partitions(ptrs, options);
    if (!has_flag(p, "quiet")) {
        std::cout << "merged " << result.mNumPieces << " piece(s), dropping "
                  << result.mNumGhostCells << " ghost cell(s)\n";
        std::cout << "  points out: " << result.mMesh.NumPoints() << "\n";
        std::cout << "  cells out:  " << total_cells(result.mMesh) << "\n";
    }
    write_mesh_cli(p.positionals.back(), result.mMesh, opt_value(p, "output-format"));
    return 0;
}

int cmd_merge(const std::vector<std::string>& rArgs) {
    auto p = cli_parse(rArgs, cli_specs({io_flag_specs(),
                                         {{"atol", {}, true},
                                          {"data-policy", {}, true},
                                          {"weld", {}, false},
                                          {"drop-duplicate-cells", {}, false},
                                          {"no-source-tag", {}, false},
                                          {"quiet", {"-q"}, false}}}));
    if (p.positionals.size() < 2)
        throw std::runtime_error(
            "merge: need at least one input mesh and an output file "
            "(e.g. `meshioplusplus merge a.vtu b.vtu out.vtu`)");
    std::string in_fmt = opt_value(p, "input-format");
    std::string out_fmt = opt_value(p, "output-format");
    std::string out_path = p.positionals.back();

    std::vector<Mesh> meshes;
    meshes.reserve(p.positionals.size() - 1);
    for (std::size_t i = 0; i + 1 < p.positionals.size(); ++i)
        meshes.push_back(read_mesh_cli(p.positionals[i], in_fmt));

    std::int64_t total_in_points = 0, total_in_cells = 0;
    for (const auto& m : meshes) {
        total_in_points += static_cast<std::int64_t>(m.NumPoints());
        total_in_cells += total_cells(m);
    }

    meshioplusplus::MergeOptions opts;
    opts.weld = has_flag(p, "weld");
    cli_opt_double(p, "atol", opts.atol);
    opts.source_tag = !has_flag(p, "no-source-tag");
    opts.drop_duplicate_cells = has_flag(p, "drop-duplicate-cells");
    std::string policy = opt_value(p, "data-policy", "intersection");
    if (policy == "fill")
        opts.data_policy = meshioplusplus::MergeDataPolicy::Fill;
    else if (policy == "intersection")
        opts.data_policy = meshioplusplus::MergeDataPolicy::Intersection;
    else
        throw std::runtime_error("merge: --data-policy must be 'intersection' or 'fill'");

    std::vector<const Mesh*> ptrs;
    ptrs.reserve(meshes.size());
    for (const auto& m : meshes)
        ptrs.push_back(&m);
    auto result = meshioplusplus::merge(ptrs, opts);

    std::int64_t out_points = static_cast<std::int64_t>(result.mMesh.NumPoints());
    std::int64_t out_cells = total_cells(result.mMesh);
    if (!has_flag(p, "quiet")) {
        std::cout << "merged " << meshes.size() << " meshes\n";
        std::cout << "  points in:  " << total_in_points << "\n";
        std::cout << "  cells in:   " << total_in_cells << "\n";
        if (opts.weld)
            std::cout << "  points welded: " << (total_in_points - out_points) << "\n";
        std::cout << "  points out: " << out_points << "\n";
        std::cout << "  cells out:  " << out_cells << "\n";
    }
    write_mesh_cli(out_path, result.mMesh, out_fmt);
    return 0;
}

}  // namespace meshioplusplus::cli_verbs
