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
// The report of one repair operation. See operations/repair_step.hpp.

// System includes
#include <cstddef>
#include <string>
#include <utility>

// Project includes
#include "meshioplusplus/operations/repair_step.hpp"

// Project includes (private, not installed)
#include "../detail/json_value.hpp"

namespace meshioplusplus {

std::string repair_step_report_json(const RepairStepReport& rReport, int Indent) {
    using detail::JsonValue;
    JsonValue out = JsonValue::Object();
    for (const auto& [name, value] : rReport.mCounts)
        out.Add(name, JsonValue::Integer(value));
    out.Add("defects_remain", JsonValue::Boolean(rReport.mDefectsRemain));
    JsonValue examples = JsonValue::Object();
    for (const RepairExamples& r_e : rReport.mExamples) {
        JsonValue list = JsonValue::Array();
        const auto width = static_cast<std::size_t>(r_e.mWidth);
        for (std::size_t i = 0; i + width <= r_e.mIds.size(); i += width) {
            if (width == 1) {
                list.Push(JsonValue::Integer(r_e.mIds[i]));
                continue;
            }
            JsonValue entry = JsonValue::Array();
            for (std::size_t k = 0; k < width; ++k)
                entry.Push(JsonValue::Integer(r_e.mIds[i + k]));
            list.Push(std::move(entry));
        }
        examples.Add(r_e.mName, std::move(list));
    }
    out.Add("examples", std::move(examples));
    JsonValue skipped = JsonValue::Array();
    for (const RepairSkipped& r_s : rReport.mSkipped) {
        JsonValue entry = JsonValue::Object();
        entry.Add("what", JsonValue::String(r_s.mWhat));
        entry.Add("reason", JsonValue::String(r_s.mReason));
        skipped.Push(std::move(entry));
    }
    out.Add("skipped", std::move(skipped));
    JsonValue warnings = JsonValue::Array();
    for (const std::string& r_w : rReport.mWarnings)
        warnings.Push(JsonValue::String(r_w));
    out.Add("warnings", std::move(warnings));
    return detail::write_json(out, Indent);
}

std::string repair_step_summary(const RepairStepReport& rReport) {
    std::string out;
    for (const auto& [name, value] : rReport.mCounts)
        if (value != 0)
            out += "  " + name + ": " + std::to_string(value) + "\n";
    if (out.empty())
        out = "  nothing to do\n";
    for (const RepairSkipped& r_s : rReport.mSkipped)
        out += "  skipped: " + r_s.mWhat + " (" + r_s.mReason + ")\n";
    for (const std::string& r_w : rReport.mWarnings)
        out += "  warning: " + r_w + "\n";
    return out;
}

}  // namespace meshioplusplus
