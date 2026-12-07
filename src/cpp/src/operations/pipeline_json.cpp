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
#include <cstdint>
#include <fstream>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// External includes
#ifdef MESHIOPLUSPLUS_HAS_JSON
#include <nlohmann/json.hpp>  // IWYU pragma: keep
#endif

// Project includes
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "pipeline_internal.hpp"

namespace meshioplusplus {

// --------------------------------------------------------------------------
// JSON front-end. Everything below is a thin, strict mapping from a
// settings.json document onto the typed model above; the vendored
// nlohmann/json never appears outside this section (or this file).
// --------------------------------------------------------------------------

bool pipeline_has_json() noexcept {
#ifdef MESHIOPLUSPLUS_HAS_JSON
    return true;
#else
    return false;
#endif
}

#ifndef MESHIOPLUSPLUS_HAS_JSON

namespace {
[[noreturn]] void pipe_no_json() {
    throw std::runtime_error(
        "meshio++: pipeline: this build has no JSON parser; rebuild with "
        "-DMESHIOPLUSPLUS_WITH_JSON=ON (after `git submodule update --init "
        "src/cpp/third_party/json`)");
}
}  // namespace

Pipeline parse_pipeline_json(const std::string&) {
    pipe_no_json();
}
Pipeline parse_pipeline_file(const std::string&) {
    pipe_no_json();
}
PipelineReport run_pipeline_json(const std::string&) {
    pipe_no_json();
}
PipelineReport run_pipeline_file(const std::string&) {
    pipe_no_json();
}

std::string pipeline_report_json(const PipelineReport&) {
    pipe_no_json();
}

// The sequence document shares this parser, and therefore this guard: the
// typed sequence driver in operations/sequence.cpp compiles either way, but a
// settings document cannot be read without a JSON parser.
SequencePipeline parse_sequence_json(const std::string&) {
    pipe_no_json();
}
SequencePipeline parse_sequence_file(const std::string&) {
    pipe_no_json();
}
PipelineReport run_sequence_json(const std::string&) {
    pipe_no_json();
}
PipelineReport run_sequence_file(const std::string&) {
    pipe_no_json();
}

#else  // MESHIOPLUSPLUS_HAS_JSON

std::string pipeline_report_json(const PipelineReport& rReport) {
    auto steps = nlohmann::json::array();
    for (const auto& entry : rReport.mSteps) {
        nlohmann::json step = {{"op", entry.mOp}};
        for (const auto& [name, value] : entry.mCounters)
            step[name] = std::isfinite(value) ? nlohmann::json(value) : nlohmann::json(nullptr);
        steps.push_back(std::move(step));
    }
    return nlohmann::json{{"steps", std::move(steps)}, {"warnings", rReport.mWarnings}}.dump();
}

namespace {

using pipe_json = nlohmann::json;

[[noreturn]] void pipe_schema_error(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: pipeline: " + rWhat);
}

/// Strict object-key check: every present key must be in `rAllowed`.
void pipe_check_keys(const pipe_json& rObject, const char* pWhere,
                     std::initializer_list<const char*> rAllowed) {
    for (const auto& item : rObject.items()) {
        const bool known = std::any_of(rAllowed.begin(), rAllowed.end(),
                                       [&](const char* pKey) { return item.key() == pKey; });
        if (!known) {
            std::string keys;
            for (const char* k : rAllowed) {
                if (!keys.empty())
                    keys += ", ";
                keys += k;
            }
            pipe_schema_error("unknown key '" + item.key() + "' in " + pWhere + " (known: " + keys +
                              ")");
        }
    }
}

const pipe_json* pipe_get(const pipe_json& rObject, const char* pKey) {
    auto it = rObject.find(pKey);
    return it == rObject.end() ? nullptr : &*it;
}

std::string pipe_get_string(const pipe_json& rObject, const char* pKey, const char* pWhere,
                            bool required = false) {
    const pipe_json* v = pipe_get(rObject, pKey);
    if (!v) {
        if (required)
            pipe_schema_error(std::string(pWhere) + "." + pKey + " is required");
        return "";
    }
    if (!v->is_string())
        pipe_schema_error(std::string(pWhere) + "." + pKey + " must be a string");
    return v->get<std::string>();
}

bool pipe_get_bool(const pipe_json& rObject, const char* pKey, const char* pWhere, bool fallback) {
    const pipe_json* v = pipe_get(rObject, pKey);
    if (!v)
        return fallback;
    if (!v->is_boolean())
        pipe_schema_error(std::string(pWhere) + "." + pKey + " must be a boolean");
    return v->get<bool>();
}

/// One step-parameter value. Arrays must be homogeneous; nested objects have
/// no place in the flat step vocabulary.
PipelineValue pipe_value_from_json(const pipe_json& rValue, const std::string& rContext) {
    if (rValue.is_boolean())
        return rValue.get<bool>();
    if (rValue.is_number_integer() || rValue.is_number_unsigned())
        return rValue.get<std::int64_t>();
    if (rValue.is_number_float())
        return rValue.get<double>();
    if (rValue.is_string())
        return rValue.get<std::string>();
    if (rValue.is_array()) {
        bool all_int = true, all_num = true, all_str = true;
        for (const auto& e : rValue) {
            all_int = all_int && (e.is_number_integer() || e.is_number_unsigned());
            all_num = all_num && e.is_number();
            all_str = all_str && e.is_string();
        }
        // An empty array carries no element type; the typed getters accept any
        // empty vector alternative as "empty of my type".
        if (rValue.empty())
            return std::vector<std::string>{};
        if (all_int)
            return rValue.get<std::vector<std::int64_t> >();
        if (all_num)
            return rValue.get<std::vector<double> >();
        if (all_str)
            return rValue.get<std::vector<std::string> >();
        pipe_schema_error(rContext + " must be a homogeneous array of numbers or strings");
    }
    pipe_schema_error(rContext +
                      " has an unsupported value type (objects and null are "
                      "not step parameters)");
}

/// A parsed document, plus whether it used any of the sequence-only keys.
///
/// There is ONE parser: it always builds a `SequencePipeline`, and
/// `parse_pipeline_json` projects that down to the single-file `Pipeline`,
/// refusing by name if a sequence key was present. Two parsers would drift on
/// the shared two thirds (Version/Operations/Output), and a
/// `parse_pipeline_json` that merely *ignored* `Mode` would silently truncate a
/// transient run to its first step -- exactly the failure this feature exists
/// to prevent.
struct PipeDocument {
    SequencePipeline mSeq;
    bool mSequenceKeys = false;
};

SequenceInput pipe_sequence_input_from_json(const pipe_json& rInput, bool& rSequenceKeys) {
    if (!rInput.is_object())
        pipe_schema_error("Input must be an object");
    pipe_check_keys(rInput, "Input",
                    {"Path", "Format", "Options", "Pattern", "Paths", "Times", "TimeFrom"});
    SequenceInput input;

    const pipe_json* path = pipe_get(rInput, "Path");
    const pipe_json* pattern = pipe_get(rInput, "Pattern");
    const pipe_json* paths = pipe_get(rInput, "Paths");
    const int given = (path ? 1 : 0) + (pattern ? 1 : 0) + (paths ? 1 : 0);
    if (given == 0)
        pipe_schema_error("Input.Path is required (or Input.Pattern / Input.Paths)");
    if (given > 1)
        pipe_schema_error(
            "Input names more than one source; set exactly one of Path, Pattern or Paths");
    if (path) {
        input.mPaths = {pipe_get_string(rInput, "Path", "Input", /*required=*/true)};
    } else if (pattern) {
        rSequenceKeys = true;
        input.mPattern = pipe_get_string(rInput, "Pattern", "Input", /*required=*/true);
        if (input.mPattern.empty())
            pipe_schema_error("Input.Pattern must not be empty");
    } else {
        rSequenceKeys = true;
        if (!paths->is_array() || paths->empty())
            pipe_schema_error("Input.Paths must be a non-empty array of strings");
        for (const auto& e : *paths) {
            if (!e.is_string())
                pipe_schema_error("Input.Paths must be a non-empty array of strings");
            input.mPaths.push_back(e.get<std::string>());
        }
        // An explicit list is a stated order, so it is not re-sorted; the
        // caller asked for these files in this order.
        input.mSortExplicit = false;
    }

    if (const pipe_json* times = pipe_get(rInput, "Times")) {
        rSequenceKeys = true;
        if (!times->is_array())
            pipe_schema_error("Input.Times must be an array of numbers");
        for (const auto& e : *times) {
            if (!e.is_number())
                pipe_schema_error("Input.Times must be an array of numbers");
            input.mTimes.push_back(e.get<double>());
        }
    }
    if (pipe_get(rInput, "TimeFrom")) {
        rSequenceKeys = true;
        input.mTimeFrom = sequence_time_from_name(pipe_get_string(rInput, "TimeFrom", "Input"));
    }

    input.mFormat = pipe_get_string(rInput, "Format", "Input");
    if (const pipe_json* opts = pipe_get(rInput, "Options")) {
        if (!opts->is_object())
            pipe_schema_error("Input.Options must be an object");
        pipe_check_keys(*opts, "Input.Options",
                        {"PointsOnly", "DataArrays", "TimeStep", "Lenient", "Mmap"});
        input.mOptions.mPointsOnly = pipe_get_bool(*opts, "PointsOnly", "Input.Options", false);
        input.mOptions.mLenient = pipe_get_bool(*opts, "Lenient", "Input.Options", false);
        if (const pipe_json* v = pipe_get(*opts, "TimeStep")) {
            if (!v->is_number_integer() && !v->is_number_unsigned())
                pipe_schema_error("Input.Options.TimeStep must be an integer");
            input.mOptions.mTimeStep = v->get<int>();
        }
        if (const pipe_json* v = pipe_get(*opts, "DataArrays")) {
            if (!v->is_array())
                pipe_schema_error("Input.Options.DataArrays must be an array of strings");
            std::vector<std::string> names;
            for (const auto& e : *v) {
                if (!e.is_string())
                    pipe_schema_error("Input.Options.DataArrays must be an array of strings");
                names.push_back(e.get<std::string>());
            }
            input.mOptions.mDataArrays = std::move(names);
        }
        input.mOptions.mMmap =
            pipeline_mmap_from_name(pipe_get_string(*opts, "Mmap", "Input.Options"));
    }
    return input;
}

SequenceOutput pipe_sequence_output_from_json(const pipe_json& rOutput, int Version) {
    if (!rOutput.is_object())
        pipe_schema_error("Output must be an object");
    if (Version == 2)
        pipe_check_keys(rOutput, "Output",
                        {"Path", "Pattern", "Format", "Encoding", "Codec", "FloatFormat"});
    else
        pipe_check_keys(rOutput, "Output", {"Path", "Format", "Encoding", "Codec", "FloatFormat"});
    SequenceOutput output;
    const bool pattern = pipe_get(rOutput, "Pattern") != nullptr;
    if (pattern && pipe_get(rOutput, "Path"))
        pipe_schema_error("Output.Path and Output.Pattern are mutually exclusive");
    output.mPath =
        pipe_get_string(rOutput, pattern ? "Pattern" : "Path", "Output", /*required=*/true);
    if (pattern && output.mPath.find("{key}") == std::string::npos &&
        output.mPath.find("{part}") == std::string::npos)
        pipe_schema_error("Output.Pattern requires {key} or {part}");
    output.mFormat = pipe_get_string(rOutput, "Format", "Output");
    output.mOptions.mEncoding =
        pipeline_encoding_from_name(pipe_get_string(rOutput, "Encoding", "Output"));
    const std::string codec = pipe_get_string(rOutput, "Codec", "Output");
    if (!codec.empty()) {
        output.mOptions.mCodec = pipeline_codec_from_name(codec);
        output.mOptions.mCodecSet = true;
    }
    output.mOptions.mFloatFormat = pipe_get_string(rOutput, "FloatFormat", "Output");
    return output;
}

PipeDocument pipe_document_from_json(const std::string& rText) {
    pipe_json doc;
    try {
        doc = pipe_json::parse(rText);
    } catch (const pipe_json::parse_error& e) {
        throw std::invalid_argument(std::string("meshio++: pipeline: invalid JSON: ") + e.what());
    }
    if (!doc.is_object())
        pipe_schema_error("the settings document must be a JSON object");
    pipe_check_keys(doc, "the settings document",
                    {"Version", "Input", "Operations", "Output", "Mode", "Parallel", "Prefetch",
                     "Workers", "Resample"});

    PipeDocument parsed;
    SequencePipeline& pipeline = parsed.mSeq;
    if (const pipe_json* v = pipe_get(doc, "Version")) {
        if (!v->is_number_integer() && !v->is_number_unsigned())
            pipe_schema_error("Version must be an integer");
        pipeline.mVersion = v->get<int>();
        if (pipeline.mVersion != 1 && pipeline.mVersion != 2)
            pipe_schema_error("unsupported Version " + std::to_string(pipeline.mVersion) +
                              " (this build knows 1 and 2)");
    }

    if (pipe_get(doc, "Mode")) {
        parsed.mSequenceKeys = true;
        pipeline.mMode =
            sequence_mode_from_name(pipe_get_string(doc, "Mode", "the settings document"));
    }
    if (pipe_get(doc, "Parallel")) {
        parsed.mSequenceKeys = true;
        pipeline.mParallel = pipe_get_bool(doc, "Parallel", "the settings document", false);
    }
    if (const pipe_json* v = pipe_get(doc, "Prefetch")) {
        parsed.mSequenceKeys = true;
        // True or false, or the integers 1 and 0 (`"Prefetch": 1`).
        if (v->is_boolean())
            pipeline.mPrefetch = v->get<bool>();
        else if ((v->is_number_integer() || v->is_number_unsigned()) &&
                 (v->get<std::int64_t>() == 0 || v->get<std::int64_t>() == 1))
            pipeline.mPrefetch = v->get<std::int64_t>() == 1;
        else
            pipe_schema_error("the settings document.Prefetch must be true, false, 1 or 0");
    }
    if (const pipe_json* v = pipe_get(doc, "Workers")) {
        parsed.mSequenceKeys = true;
        if (!v->is_number_integer() && !v->is_number_unsigned())
            pipe_schema_error("Workers must be an integer");
        pipeline.mWorkers = v->get<int>();
        if (pipeline.mWorkers < 0)
            pipe_schema_error("Workers must not be negative (0 means one per core)");
    }

    if (const pipe_json* r = pipe_get(doc, "Resample")) {
        parsed.mSequenceKeys = true;
        if (!r->is_object())
            pipe_schema_error("Resample must be an object");
        pipe_check_keys(*r, "Resample",
                        {"Times", "TimesFrom", "Method", "Extrapolate", "BlendPoints"});
        SequenceResample rs;
        if (const pipe_json* t = pipe_get(*r, "Times")) {
            if (t->is_array()) {
                for (const pipe_json& v : *t) {
                    if (!v.is_number())
                        pipe_schema_error("Resample.Times must be numbers");
                    rs.mTimes.push_back(v.get<double>());
                }
            } else if (t->is_object()) {
                pipe_check_keys(*t, "Resample.Times", {"Start", "Stop", "Step"});
                auto num = [&](const char* pKey) {
                    const pipe_json* v = pipe_get(*t, pKey);
                    if (!v || !v->is_number())
                        pipe_schema_error(std::string("Resample.Times.") + pKey +
                                          " must be a number");
                    return v->get<double>();
                };
                rs.mTimes = resample_times_range(num("Start"), num("Stop"), num("Step"));
            } else {
                pipe_schema_error("Resample.Times must be an array or {Start, Stop, Step}");
            }
        }
        rs.mTimesFrom = pipe_get_string(*r, "TimesFrom", "Resample");
        if (rs.mTimes.empty() == rs.mTimesFrom.empty())
            pipe_schema_error("Resample needs exactly one of Times and TimesFrom");
        const std::string method = pipe_get_string(*r, "Method", "Resample");
        if (!method.empty())
            rs.mMethod = resample_method_from_name(method);
        const std::string extrap = pipe_get_string(*r, "Extrapolate", "Resample");
        if (extrap == "clamp")
            rs.mExtrapolate = ResampleExtrapolate::Clamp;
        else if (!extrap.empty() && extrap != "error")
            pipe_schema_error(R"(Resample.Extrapolate must be "error" or "clamp")");
        rs.mBlendPoints = pipe_get_bool(*r, "BlendPoints", "Resample", false);
        pipeline.mResample = rs;
    }

    const pipe_json* input = pipe_get(doc, "Input");
    if (input) {
        pipeline.mInput = pipe_sequence_input_from_json(*input, parsed.mSequenceKeys);
    } else {
        // A document whose first step is Generate builds its mesh from
        // parameters and needs no Input.
        const pipe_json* first_ops = pipe_get(doc, "Operations");
        const bool generated = first_ops && first_ops->is_array() && !first_ops->empty() &&
                               (*first_ops)[0].is_object() && (*first_ops)[0].contains("Op") &&
                               (*first_ops)[0]["Op"].is_string() &&
                               (*first_ops)[0]["Op"].get<std::string>() == "Generate";
        if (!generated)
            pipe_schema_error("Input is required");
    }

    const pipe_json* output = pipe_get(doc, "Output");
    if (!output)
        pipe_schema_error("Output is required");
    pipeline.mOutput = pipe_sequence_output_from_json(*output, pipeline.mVersion);

    if (const pipe_json* ops = pipe_get(doc, "Operations")) {
        if (!ops->is_array())
            pipe_schema_error("Operations must be an array of steps");
        for (std::size_t i = 0; i < ops->size(); ++i) {
            const pipe_json& spec = (*ops)[i];
            const std::string where = "Operations[" + std::to_string(i) + "]";
            if (!spec.is_object())
                pipe_schema_error(where + " must be an object");
            PipelineStep step;
            step.mOp = pipe_get_string(spec, "Op", where.c_str(), /*required=*/true);
            for (const auto& item : spec.items()) {
                if (item.key() == "Op")
                    continue;
                step.mParams.emplace(item.key(),
                                     pipe_value_from_json(item.value(), where + "." + item.key()));
            }
            if (pipeline.mVersion == 2)
                detail::pipe_validate_v2(step);
            else
                validate_pipeline_step(step);
            pipeline.mSteps.push_back(std::move(step));
        }
    }
    return parsed;
}

std::string pipe_read_file(const std::string& rPath) {
    auto in = detail::make_classic_ifstream(rPath, std::ios::binary);
    if (!in)
        throw ReadError("meshio++: pipeline: cannot open settings file '" + rPath + "'");
    auto buffer = detail::make_classic_ostringstream();
    buffer << in.rdbuf();
    return buffer.str();
}

/// Project a parsed document down to the single-file model, refusing by name
/// if it used a sequence key. Ignoring one instead would quietly run a
/// transient document as its first step.
Pipeline pipe_project_single(const PipeDocument& rParsed) {
    if (rParsed.mSequenceKeys)
        pipe_schema_error(
            "this document uses sequence keys (Mode / Input.Pattern / Input.Paths / "
            "Input.Times / Input.TimeFrom / Parallel / Workers); run it with "
            "run_sequence_file / run_sequence_json (the CLI's `pipeline` verb and Python's "
            "run_pipeline route there automatically)");
    Pipeline out;
    out.mVersion = rParsed.mSeq.mVersion;
    out.mInput.mPath = rParsed.mSeq.mInput.mPaths.empty() ? "" : rParsed.mSeq.mInput.mPaths[0];
    out.mInput.mFormat = rParsed.mSeq.mInput.mFormat;
    out.mInput.mOptions = rParsed.mSeq.mInput.mOptions;
    out.mSteps = rParsed.mSeq.mSteps;
    out.mOutput.mPath = rParsed.mSeq.mOutput.mPath;
    out.mOutput.mFormat = rParsed.mSeq.mOutput.mFormat;
    out.mOutput.mOptions = rParsed.mSeq.mOutput.mOptions;
    return out;
}

}  // namespace

Pipeline parse_pipeline_json(const std::string& rText) {
    return pipe_project_single(pipe_document_from_json(rText));
}

Pipeline parse_pipeline_file(const std::string& rPath) {
    return parse_pipeline_json(pipe_read_file(rPath));
}

PipelineReport run_pipeline_json(const std::string& rText) {
    return run_pipeline(parse_pipeline_json(rText));
}

PipelineReport run_pipeline_file(const std::string& rPath) {
    return run_pipeline(parse_pipeline_file(rPath));
}

SequencePipeline parse_sequence_json(const std::string& rText) {
    return pipe_document_from_json(rText).mSeq;
}

SequencePipeline parse_sequence_file(const std::string& rPath) {
    return parse_sequence_json(pipe_read_file(rPath));
}

PipelineReport run_sequence_json(const std::string& rText) {
    const PipeDocument parsed = pipe_document_from_json(rText);
    // A document using no sequence key, naming a plain output path AND a
    // single-step input IS a single-file run, and takes the physically
    // unchanged v9.11.0 path -- so every existing settings.json still produces
    // byte-identical output, right down to which function wrote it. A
    // multi-step input is routed to the driver even without a sequence key, so
    // it refuses by name rather than quietly writing step 0.
    if (!parsed.mSequenceKeys &&
        !sequence_input_needs_driver(parsed.mSeq.mInput, parsed.mSeq.mOutput))
        return run_pipeline(pipe_project_single(parsed));
    if (parsed.mSeq.mVersion == 2)
        throw std::invalid_argument(
            "meshio++: pipeline: Version 2 spatial steps cannot be combined with transient "
            "sequence input/output");
    return run_sequence_pipeline(parsed.mSeq);
}

PipelineReport run_sequence_file(const std::string& rPath) {
    return run_sequence_json(pipe_read_file(rPath));
}

#endif  // MESHIOPLUSPLUS_HAS_JSON

}  // namespace meshioplusplus
