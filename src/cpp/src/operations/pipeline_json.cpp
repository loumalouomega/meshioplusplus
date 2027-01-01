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
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/sequence.hpp"
#include "pipeline_internal.hpp"
#include "../detail/json_value.hpp"

namespace meshioplusplus {

namespace {
using pipe_json = detail::JsonValue;
}  // namespace

// --------------------------------------------------------------------------
// JSON front-end. Everything below is a thin, strict mapping from a
// settings.json document onto the typed model above, over the core's own
// parser (detail/json_value.hpp).
// --------------------------------------------------------------------------

// Every build has the parser; the query stays for the callers that ask.
bool pipeline_has_json() noexcept {
    return true;
}

std::string pipeline_report_json(const PipelineReport& rReport) {
    pipe_json document = pipe_json::Object();
    pipe_json& r_steps = document.Add("steps", pipe_json::Array());
    for (const auto& entry : rReport.mSteps) {
        pipe_json& r_step = r_steps.Push(pipe_json::Object());
        r_step.Add("op", pipe_json::String(entry.mOp));
        for (const auto& [name, value] : entry.mCounters)
            r_step.Add(name, pipe_json::Number(value));  // a non-finite one is written as null
    }
    pipe_json& r_warnings = document.Add("warnings", pipe_json::Array());
    for (const std::string& r_warning : rReport.mWarnings)
        r_warnings.Push(pipe_json::String(r_warning));
    return detail::write_json(document, 0);
}

namespace {

[[noreturn]] void pipe_schema_error(const std::string& rWhat) {
    throw std::invalid_argument("meshio++: pipeline: " + rWhat);
}

/// Strict object-key check: every present key must be in `rAllowed`.
void pipe_check_keys(const pipe_json& rObject, const char* pWhere,
                     std::initializer_list<const char*> rAllowed) {
    for (const detail::JsonMember& r_item : rObject.mMembers) {
        const bool known = std::any_of(rAllowed.begin(), rAllowed.end(),
                                       [&](const char* pKey) { return r_item.mKey == pKey; });
        if (!known) {
            std::string keys;
            for (const char* k : rAllowed) {
                if (!keys.empty())
                    keys += ", ";
                keys += k;
            }
            pipe_schema_error("unknown key '" + r_item.mKey + "' in " + pWhere +
                              " (known: " + keys + ")");
        }
    }
}

/// The member named @p pKey, the last one of a repeated key (as Python's json), or null.
const pipe_json* pipe_get(const pipe_json& rObject, const char* pKey) {
    const auto it =
        std::find_if(rObject.mMembers.rbegin(), rObject.mMembers.rend(),
                     [&](const detail::JsonMember& rItem) { return rItem.mKey == pKey; });
    return it == rObject.mMembers.rend() ? nullptr : &it->mValue;
}

std::string pipe_get_string(const pipe_json& rObject, const char* pKey, const char* pWhere,
                            bool required = false) {
    const pipe_json* v = pipe_get(rObject, pKey);
    if (!v) {
        if (required)
            pipe_schema_error(std::string(pWhere) + "." + pKey + " is required");
        return "";
    }
    if (!v->IsString())
        pipe_schema_error(std::string(pWhere) + "." + pKey + " must be a string");
    return v->mString;
}

bool pipe_get_bool(const pipe_json& rObject, const char* pKey, const char* pWhere, bool fallback) {
    const pipe_json* v = pipe_get(rObject, pKey);
    if (!v)
        return fallback;
    if (!v->IsBool())
        pipe_schema_error(std::string(pWhere) + "." + pKey + " must be a boolean");
    return v->mBool;
}

}  // namespace

/// One step-parameter value. Arrays must be homogeneous; nested objects have
/// no place in the flat step vocabulary.
PipelineValue detail::pipe_value_from_json(const JsonValue& rValue, const std::string& rContext) {
    if (rValue.IsBool())
        return rValue.mBool;
    if (rValue.IsNumber())
        return rValue.mIsInteger ? PipelineValue(rValue.mInteger) : PipelineValue(rValue.mNumber);
    if (rValue.IsString())
        return rValue.mString;
    if (!rValue.IsArray())
        pipe_schema_error(rContext +
                          " has an unsupported value type (objects and null are "
                          "not step parameters)");
    // An empty array carries no element type; the typed getters accept any
    // empty vector alternative as "empty of my type".
    const auto all = [&](bool (*pTest)(const pipe_json&)) {
        return std::all_of(rValue.mItems.begin(), rValue.mItems.end(), pTest);
    };
    if (all([](const pipe_json& rItem) { return rItem.IsString(); })) {
        std::vector<std::string> out;
        out.reserve(rValue.mItems.size());
        for (const pipe_json& r_item : rValue.mItems)
            out.push_back(r_item.mString);
        return out;
    }
    if (all([](const pipe_json& rItem) { return rItem.IsNumber() && rItem.mIsInteger; })) {
        std::vector<std::int64_t> out;
        out.reserve(rValue.mItems.size());
        for (const pipe_json& r_item : rValue.mItems)
            out.push_back(r_item.mInteger);
        return out;
    }
    if (all([](const pipe_json& rItem) { return rItem.IsNumber(); })) {
        std::vector<double> out;
        out.reserve(rValue.mItems.size());
        for (const pipe_json& r_item : rValue.mItems)
            out.push_back(r_item.mNumber);
        return out;
    }
    pipe_schema_error(rContext + " must be a homogeneous array of numbers or strings");
}

namespace {

/// An integer that fits an `int`, or @p rWhat as a schema error.
int pipe_int(const pipe_json& rValue, const std::string& rWhat) {
    if (!rValue.IsNumber() || !rValue.mIsInteger ||
        rValue.mInteger < std::numeric_limits<int>::min() ||
        rValue.mInteger > std::numeric_limits<int>::max())
        pipe_schema_error(rWhat);
    return static_cast<int>(rValue.mInteger);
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
    if (!rInput.IsObject())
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
        if (!paths->IsArray() || paths->mItems.empty())
            pipe_schema_error("Input.Paths must be a non-empty array of strings");
        for (const pipe_json& e : paths->mItems) {
            if (!e.IsString())
                pipe_schema_error("Input.Paths must be a non-empty array of strings");
            input.mPaths.push_back(e.mString);
        }
        // An explicit list is a stated order, so it is not re-sorted; the
        // caller asked for these files in this order.
        input.mSortExplicit = false;
    }

    if (const pipe_json* times = pipe_get(rInput, "Times")) {
        rSequenceKeys = true;
        if (!times->IsArray())
            pipe_schema_error("Input.Times must be an array of numbers");
        for (const pipe_json& e : times->mItems) {
            if (!e.IsNumber())
                pipe_schema_error("Input.Times must be an array of numbers");
            input.mTimes.push_back(e.mNumber);
        }
    }
    if (pipe_get(rInput, "TimeFrom")) {
        rSequenceKeys = true;
        input.mTimeFrom = sequence_time_from_name(pipe_get_string(rInput, "TimeFrom", "Input"));
    }

    input.mFormat = pipe_get_string(rInput, "Format", "Input");
    if (const pipe_json* opts = pipe_get(rInput, "Options")) {
        if (!opts->IsObject())
            pipe_schema_error("Input.Options must be an object");
        pipe_check_keys(*opts, "Input.Options",
                        {"PointsOnly", "DataArrays", "TimeStep", "Lenient", "Mmap"});
        input.mOptions.mPointsOnly = pipe_get_bool(*opts, "PointsOnly", "Input.Options", false);
        input.mOptions.mLenient = pipe_get_bool(*opts, "Lenient", "Input.Options", false);
        if (const pipe_json* v = pipe_get(*opts, "TimeStep")) {
            input.mOptions.mTimeStep = pipe_int(*v, "Input.Options.TimeStep must be an integer");
        }
        if (const pipe_json* v = pipe_get(*opts, "DataArrays")) {
            if (!v->IsArray())
                pipe_schema_error("Input.Options.DataArrays must be an array of strings");
            std::vector<std::string> names;
            for (const pipe_json& e : v->mItems) {
                if (!e.IsString())
                    pipe_schema_error("Input.Options.DataArrays must be an array of strings");
                names.push_back(e.mString);
            }
            input.mOptions.mDataArrays = std::move(names);
        }
        input.mOptions.mMmap =
            pipeline_mmap_from_name(pipe_get_string(*opts, "Mmap", "Input.Options"));
    }
    return input;
}

SequenceOutput pipe_sequence_output_from_json(const pipe_json& rOutput, int Version) {
    if (!rOutput.IsObject())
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
        // Strict JSON, comments refused, as Python's engine reads it.
        doc = detail::parse_json(rText, "pipeline", /*Comments=*/false);
    } catch (const ReadError& e) {
        throw std::invalid_argument(std::string("meshio++: pipeline: invalid JSON: ") + e.what());
    }
    if (!doc.IsObject())
        pipe_schema_error("the settings document must be a JSON object");
    pipe_check_keys(doc, "the settings document",
                    {"Version", "Input", "Operations", "Output", "Mode", "Parallel", "Prefetch",
                     "Workers", "Resample"});

    PipeDocument parsed;
    SequencePipeline& pipeline = parsed.mSeq;
    if (const pipe_json* v = pipe_get(doc, "Version")) {
        pipeline.mVersion = pipe_int(*v, "Version must be an integer");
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
        if (v->IsBool())
            pipeline.mPrefetch = v->mBool;
        else if (v->IsNumber() && v->mIsInteger && (v->mInteger == 0 || v->mInteger == 1))
            pipeline.mPrefetch = v->mInteger == 1;
        else
            pipe_schema_error("the settings document.Prefetch must be true, false, 1 or 0");
    }
    if (const pipe_json* v = pipe_get(doc, "Workers")) {
        parsed.mSequenceKeys = true;
        pipeline.mWorkers = pipe_int(*v, "Workers must be an integer");
        if (pipeline.mWorkers < 0)
            pipe_schema_error("Workers must not be negative (0 means one per core)");
    }

    if (const pipe_json* r = pipe_get(doc, "Resample")) {
        parsed.mSequenceKeys = true;
        if (!r->IsObject())
            pipe_schema_error("Resample must be an object");
        pipe_check_keys(*r, "Resample",
                        {"Times", "TimesFrom", "Method", "Extrapolate", "BlendPoints"});
        SequenceResample rs;
        if (const pipe_json* t = pipe_get(*r, "Times")) {
            if (t->IsArray()) {
                for (const pipe_json& v : t->mItems) {
                    if (!v.IsNumber())
                        pipe_schema_error("Resample.Times must be numbers");
                    rs.mTimes.push_back(v.mNumber);
                }
            } else if (t->IsObject()) {
                pipe_check_keys(*t, "Resample.Times", {"Start", "Stop", "Step"});
                auto num = [&](const char* pKey) {
                    const pipe_json* v = pipe_get(*t, pKey);
                    if (!v || !v->IsNumber())
                        pipe_schema_error(std::string("Resample.Times.") + pKey +
                                          " must be a number");
                    return v->mNumber;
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
        const pipe_json* p_op = first_ops && first_ops->IsArray() && !first_ops->mItems.empty()
                                    ? pipe_get(first_ops->mItems.front(), "Op")
                                    : nullptr;
        const bool generated = p_op && p_op->IsString() && p_op->mString == "Generate";
        if (!generated)
            pipe_schema_error("Input is required");
    }

    const pipe_json* output = pipe_get(doc, "Output");
    if (!output)
        pipe_schema_error("Output is required");
    pipeline.mOutput = pipe_sequence_output_from_json(*output, pipeline.mVersion);

    if (const pipe_json* ops = pipe_get(doc, "Operations")) {
        if (!ops->IsArray())
            pipe_schema_error("Operations must be an array of steps");
        for (std::size_t i = 0; i < ops->mItems.size(); ++i) {
            const pipe_json& spec = ops->mItems[i];
            const std::string where = "Operations[" + std::to_string(i) + "]";
            if (!spec.IsObject())
                pipe_schema_error(where + " must be an object");
            PipelineStep step;
            step.mOp = pipe_get_string(spec, "Op", where.c_str(), /*required=*/true);
            for (const detail::JsonMember& r_item : spec.mMembers)
                if (r_item.mKey != "Op")
                    step.mParams.insert_or_assign(
                        r_item.mKey,
                        detail::pipe_value_from_json(r_item.mValue, where + "." + r_item.mKey));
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

}  // namespace meshioplusplus
