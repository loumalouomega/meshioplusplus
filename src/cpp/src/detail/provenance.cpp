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
#include <atomic>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <string_view>
#include <system_error>

// Project includes
#include "meshioplusplus/detail/provenance.hpp"

#include "meshioplusplus/exceptions.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "json_value.hpp"
#include "simplex_store.hpp"
#include "text_utils.hpp"

namespace meshioplusplus::detail {

namespace {

/// Thread-local active state. A raw pointer (never owning) so `ProvenanceScope`
/// -- which does own the record -- can point it at its own storage while it is
/// alive and null it on destruction; that is what makes "no scope open" free
/// to check from every writer without touching a mutex.
thread_local ProvenanceRecord* g_active_record = nullptr;
thread_local ProvenanceMode g_active_mode = ProvenanceMode::Off;

/// The record notes land in when no scope is open.
///
/// Provenance is **on by default**, so a writer-side `provenance_note` fires
/// during an ordinary `write()` with nothing scoped. Those notes need somewhere
/// to go, and that somewhere must be per-thread (concurrent writes must not mix)
/// and must not outlive the write that produced them -- `provenance_lines`
/// clears it once it has rendered, so one file's assumptions can never surface
/// in the next one's header.
thread_local ProvenanceRecord g_ambient_record;

/// The mode used when no scope is open. Process-wide, since it is
/// configuration rather than per-write state.
std::atomic<ProvenanceMode>& default_mode_storage() {
    static std::atomic<ProvenanceMode> m{[] {
        // Memoized like `log::threshold()`, and for the same reason: this is
        // read once per write and an env lookup per file is pointless. A
        // programmatic `set_default_provenance_mode` overrides it.
        if (const char* env = std::getenv("MESHIOPLUSPLUS_PROVENANCE")) {
            std::string_view s(env);
            if (s == "off" || s == "none" || s == "0")
                return ProvenanceMode::Off;
            if (s == "required")
                return ProvenanceMode::Required;
        }
        return ProvenanceMode::BestEffort;
    }()};
    return m;
}

}  // namespace

ProvenanceMode default_provenance_mode() {
    return default_mode_storage().load();
}

void set_default_provenance_mode(ProvenanceMode mode) {
    default_mode_storage().store(mode);
}

void provenance_begin_write() {
    if (g_active_record)
        return;  // a caller's scope owns the lifetime; do not disturb it
    g_ambient_record = ProvenanceRecord{};
}

ProvenanceMode current_provenance_mode() {
    return g_active_mode;
}

const ProvenanceRecord& current_provenance() {
    return g_active_record ? *g_active_record : g_ambient_record;
}

ProvenanceScope::ProvenanceScope(ProvenanceMode mode, ProvenanceRecord record)
    : mHadPrevious(g_active_record != nullptr),
      mPrevious(mHadPrevious ? *g_active_record : ProvenanceRecord{}),
      mPreviousMode(g_active_mode) {
    // Stamp the timestamp now, once, rather than lazily at render time: a
    // caller reading Get() mid-write should see the same instant the file
    // will (if it records one at all), and a lazy stamp taken once per
    // render call would let a single write's block disagree with itself
    // across formats sharing one scope (never happens today, but "the
    // timestamp is fixed for the life of the scope" is the simpler contract
    // to keep, and it costs one clock read).
    if (record.mTimestamp.empty())
        record.mTimestamp = provenance_timestamp();
    // The record this scope owns lives for the scope's lifetime, heap-backed
    // so the thread-local pointer stays valid across the constructor's
    // return; every note()/set_* call afterwards mutates it in place rather
    // than copying.
    // The enclosing scope's record was copied into mPrevious above and is
    // re-created from it on exit, so the heap copy it owned is released here
    // (a nested scope leaked it before).
    delete g_active_record;
    g_active_record = new ProvenanceRecord(std::move(record));
    g_active_mode = mode;
}

ProvenanceScope::~ProvenanceScope() {
    delete g_active_record;
    if (mHadPrevious) {
        // NOLINTNEXTLINE(bugprone-unhandled-exception-at-new): out of memory ends it
        g_active_record = new ProvenanceRecord(std::move(mPrevious));
    } else {
        g_active_record = nullptr;
    }
    g_active_mode = mPreviousMode;
}

const ProvenanceRecord& ProvenanceScope::Get() const {
    return current_provenance();
}

void provenance_note(std::string_view category, std::string_view detail) {
    ProvenanceRecord& rec = g_active_record ? *g_active_record : g_ambient_record;
    for (const auto& n : rec.mNotes)
        if (n.mCategory == category && n.mDetail == detail)
            return;  // collapse duplicates -- a per-cell warning must not
                     // produce a per-cell record.
    rec.mNotes.push_back(ProvenanceNote{std::string(category), std::string(detail)});
}

void provenance_set_source(std::string_view path, std::string_view format) {
    ProvenanceRecord& rec = g_active_record ? *g_active_record : g_ambient_record;
    rec.mSourcePath = std::string(path);
    rec.mSourceFormat = std::string(format);
}

void provenance_set_target(std::string_view format, std::string_view encoding,
                           std::string_view codec, std::string_view float_format) {
    ProvenanceRecord& rec = g_active_record ? *g_active_record : g_ambient_record;
    rec.mTargetFormat = std::string(format);
    rec.mEncoding = std::string(encoding);
    rec.mCodec = std::string(codec);
    rec.mFloatFormat = std::string(float_format);
}

void provenance_add_operation(std::string_view rendered) {
    ProvenanceRecord& rec = g_active_record ? *g_active_record : g_ambient_record;
    rec.mOperations.emplace_back(rendered);
}

namespace {

std::string render_block(const ProvenanceRecord& rRecord) {
    std::vector<std::string> lines;
    if (!rRecord.mSourcePath.empty() || !rRecord.mSourceFormat.empty()) {
        std::string line = "Converted from ";
        line += rRecord.mSourcePath.empty() ? "(in-memory)" : rRecord.mSourcePath;
        if (!rRecord.mSourceFormat.empty())
            line += " (" + rRecord.mSourceFormat + ")";
        lines.push_back(std::move(line));
    }
    if (!rRecord.mTargetFormat.empty()) {
        std::string line = "Written as " + rRecord.mTargetFormat;
        std::vector<std::string> extras;
        if (!rRecord.mEncoding.empty())
            extras.push_back(rRecord.mEncoding);
        if (!rRecord.mCodec.empty())
            extras.push_back("codec=" + rRecord.mCodec);
        if (!rRecord.mFloatFormat.empty())
            extras.push_back("float_format=" + rRecord.mFloatFormat);
        if (!extras.empty()) {
            line += " (";
            for (std::size_t i = 0; i < extras.size(); ++i) {
                if (i)
                    line += ", ";
                line += extras[i];
            }
            line += ")";
        }
        lines.push_back(std::move(line));
    }
    for (const auto& op : rRecord.mOperations)
        lines.push_back("Operation: " + op);
    for (const auto& note : rRecord.mNotes)
        lines.push_back("Note [" + note.mCategory + "]: " + note.mDetail);
    if (!rRecord.mTimestamp.empty())
        lines.push_back("Timestamp: " + rRecord.mTimestamp);

    std::string out;
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (i)
            out += '\n';
        out += lines[i];
    }
    return out;
}

}  // namespace

std::vector<std::string> provenance_lines(SlotTier tier) {
    std::vector<std::string> out{kProvenanceTag};

    // With a scope open its mode wins; otherwise the process default, which is
    // BestEffort unless a caller or MESHIOPLUSPLUS_PROVENANCE turned it off.
    const ProvenanceMode mode = g_active_record ? g_active_mode : default_provenance_mode();

    if (mode == ProvenanceMode::Off)
        return out;

    if (tier == SlotTier::None) {
        if (mode == ProvenanceMode::Required)
            throw WriteError(
                "meshio++: provenance: this format's header slot cannot hold any "
                "provenance -- Mode::Required cannot be honoured here");
        return out;  // BestEffort on a slot-less format: nothing to add.
    }

    if (tier != SlotTier::Block)
        return out;  // SingleLine/Bounded: the tag is the honest maximum, and
                     // Required does not treat that as a failure (see the
                     // header doc comment).

    const ProvenanceRecord& record = current_provenance();
    std::string block = render_block(record);
    if (block.empty())
        return out;  // nothing was ever recorded beyond the tag itself
    // Split render_block's newline-joined text back into individual lines so
    // each one can be comment-prefixed independently by the caller.
    std::size_t start = 0;
    while (start <= block.size()) {
        std::size_t nl = block.find('\n', start);
        if (nl == std::string::npos) {
            out.push_back(block.substr(start));
            break;
        }
        out.push_back(block.substr(start, nl - start));
        start = nl + 1;
    }
    return out;
}

std::string provenance_render_lines(SlotTier tier, std::string_view prefix) {
    std::string out;
    for (const auto& line : provenance_lines(tier)) {
        out += prefix;
        out += line;
        out += '\n';
    }
    return out;
}

std::string provenance_render_xml_comment(SlotTier tier) {
    auto lines = provenance_lines(tier);
    // An XML comment may not contain "--", nor end in '-' (the "-->" would
    // then read "--->"): a note such as "... dropped -- a facet is ..." made
    // the whole VTK XML file unparseable. Break every "--" apart.
    for (std::string& line : lines) {
        for (std::size_t at = line.find("--"); at != std::string::npos; at = line.find("--", at))
            line.insert(at + 1, 1, ' ');
    }
    if (lines.size() == 1) {
        if (!lines[0].empty() && lines[0].back() == '-')
            lines[0] += ' ';
        return "<!--" + lines[0] + "-->";
    }
    std::string out = "<!--\n";
    for (const auto& line : lines) {
        out += line;
        out += '\n';
    }
    out += "-->";
    return out;
}

std::string provenance_timestamp() {
    if (const char* off = std::getenv("MESHIOPLUSPLUS_PROVENANCE_TIMESTAMP");
        off != nullptr && std::string_view(off) == "off") {
        // SOURCE_DATE_EPOCH, when also set, is a more specific ask than the
        // blanket off switch and wins -- a reproducible-build pipeline that
        // exports both wants the pinned epoch, not silence.
        if (std::getenv("SOURCE_DATE_EPOCH") == nullptr)
            return {};
    }

    std::time_t t = 0;
    if (const char* epoch = std::getenv("SOURCE_DATE_EPOCH")) {
        char* end = nullptr;
        long long v = std::strtoll(epoch, &end, 10);
        t = (end != epoch) ? static_cast<std::time_t>(v) : std::time(nullptr);
    } else {
        t = std::time(nullptr);
    }

    std::tm tm_utc{};
#if defined(_WIN32)
    gmtime_s(&tm_utc, &t);
#else
    gmtime_r(&t, &tm_utc);
#endif
    char buf[32];
    std::size_t n = std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &tm_utc);
    return std::string(buf, n);
}

namespace {

/// The line shapes `render_block` emits, plus the tag itself. A line counts as
/// provenance iff it starts with one of these once its comment punctuation is
/// stripped -- which is what makes one scanner serve every format.
constexpr const char* kProvenancePrefixes[] = {
    "Written by meshio++ v", "Converted from ", "Written as ",
    "Operation: ",           "Note [",          "Timestamp: ",
};

bool prov_starts_with(std::string_view s, std::string_view prefix) {
    return std::string_view(s).starts_with(prefix);
}

/// Trims ASCII whitespace from both ends.
std::string_view prov_trim(std::string_view s) {
    return meshioplusplus::detail::TextUtils::TrimView(s, meshioplusplus::detail::TextUtils::kSpaceTabCr);
}

bool prov_is_provenance_line(std::string_view s) {
    for (const char* p : kProvenancePrefixes)
        if (prov_starts_with(s, p))
            return true;
    return false;
}

/// Strips one leading comment marker, if present.
///
/// Deliberately tolerant rather than per-format: the marker sets across the 44
/// formats are small and none of them collides with the content prefixes
/// above, so stripping any of them can only expose a real provenance line or
/// leave a non-matching one to be rejected by the prefix test anyway.
std::string_view prov_strip_marker(std::string_view line) {
    line = prov_trim(line);
    if (prov_starts_with(line, "<!--"))
        line.remove_prefix(4);
    else if (prov_starts_with(line, "//"))
        line.remove_prefix(2);
    else if (prov_starts_with(line, "comment "))
        line.remove_prefix(8);
    else if (!line.empty() && (line.front() == '#' || line.front() == '!' || line.front() == '*' ||
                               line.front() == '$' || line.front() == '%'))
        line.remove_prefix(1);
    return prov_trim(line);
}

/// Yields every substring of @p rRaw that could be a provenance line, best
/// candidate first, and calls @p rFn with each until one is accepted.
///
/// Three shapes have to be tried rather than one, and each earns its place:
/// the plain comment-stripped line (almost every format); the body of a
/// keyword slot that *wraps* the text in a quote or paren (Tecplot's
/// `TITLE = "..."`, Ansys's `(1 "...")`) -- where the closing punctuation must
/// be removed only because this opener put it there, never unconditionally,
/// since `Converted from x (fmt)` and `Operation: Clean(Weld=true)` both end
/// in a legitimate `)`; and each `|`-delimited cell of a box-drawn banner
/// (OpenFOAM), whose credit sits in an interior cell rather than at the start
/// of the line.
template <class F>
void prov_for_each_candidate(std::string_view rRaw, F&& rFn) {
    std::string_view stripped = prov_strip_marker(rRaw);
    if (rFn(stripped))
        return;

    for (std::string_view lead : {std::string_view("TITLE = \""), std::string_view("TITLE=\""),
                                  std::string_view("(1 \"")}) {
        if (!prov_starts_with(stripped, lead))
            continue;
        std::string_view body = stripped.substr(lead.size());
        // Drop exactly the closer this opener implies, nothing more.
        while (!body.empty() && (body.back() == ')' || body.back() == '"'))
            body.remove_suffix(1);
        if (rFn(prov_trim(body)))
            return;
    }

    if (rRaw.find('|') == std::string_view::npos)
        return;
    std::size_t pos = 0;
    while (pos <= rRaw.size()) {
        std::size_t bar = rRaw.find('|', pos);
        std::string_view cell =
            rRaw.substr(pos, bar == std::string_view::npos ? std::string_view::npos : bar - pos);
        if (rFn(prov_trim(cell)))
            return;
        if (bar == std::string_view::npos)
            break;
        pos = bar + 1;
    }
}

}  // namespace

ProvenanceReadResult scan_provenance_text(std::string_view text) {
    ProvenanceReadResult out;
    std::size_t pos = 0;
    while (pos <= text.size()) {
        std::size_t nl = text.find('\n', pos);
        std::string_view raw =
            text.substr(pos, nl == std::string_view::npos ? std::string_view::npos : nl - pos);

        prov_for_each_candidate(raw, [&](std::string_view candidate) {
            if (!prov_is_provenance_line(candidate))
                return false;
            // An XML block's closing "-->" can share the last content line.
            while (candidate.size() >= 3 && candidate.compare(candidate.size() - 3, 3, "-->") == 0)
                candidate = prov_trim(candidate.substr(0, candidate.size() - 3));
            out.mLines.emplace_back(candidate);
            return true;
        });

        if (nl == std::string_view::npos)
            break;
        pos = nl + 1;
    }
    out.mRecognised =
        !out.mLines.empty() && prov_starts_with(out.mLines[0], "Written by meshio++ v");
    return out;
}

namespace {

/// The block in the `meshioplusplus:provenance` attribute of a Zarr store's root.
ProvenanceReadResult prov_scan_zarr(const std::filesystem::path& rMeta) {
    std::string text;
    try {
        const JsonValue root = store_read_json(rMeta, "zarr");
        const JsonValue* p_attributes = root.IsObject() ? root.Find("attributes") : nullptr;
        const JsonValue* p_lines = p_attributes && p_attributes->IsObject()
                                       ? p_attributes->Find("meshioplusplus:provenance")
                                       : nullptr;
        if (p_lines && p_lines->IsArray())
            for (const JsonValue& r_line : p_lines->mItems)
                text += r_line.mString + "\n";
    } catch (const ReadError&) {
        // Ignored: this enriches a summary, and must not be able to fail one.
        return {};
    }
    return scan_provenance_text(text);
}

}  // namespace

ProvenanceReadResult read_provenance_lines(const std::string& rPath, std::size_t max_bytes) {
    // An Elmer mesh directory keeps its block in `mesh.names` (a `mesh.header`
    // path stands for its directory); any other directory has no head bytes.
    {
        namespace fs = std::filesystem;
        std::error_code ec;
        fs::path dir(rPath);
        if (dir.filename() == "mesh.header" && fs::is_regular_file(dir, ec))
            dir = dir.has_parent_path() ? dir.parent_path() : fs::path(".");
        if (fs::is_directory(dir, ec)) {
            // A Zarr store keeps it in the attributes of its root, which are JSON.
            if (fs::is_regular_file(dir / "zarr.json", ec))
                return prov_scan_zarr(dir / "zarr.json");
            const fs::path names = dir / "mesh.names";
            return fs::is_regular_file(names, ec) ? read_provenance_lines(names.string(), max_bytes)
                                                  : ProvenanceReadResult{};
        }
    }
    // Best-effort: an unopenable path is "nothing found", never a throw. This
    // enriches a summary; it must not be able to fail one.
    auto in = detail::make_classic_ifstream(rPath, std::ios::binary);
    if (!in)
        return {};
    std::string head(max_bytes, '\0');
    in.read(head.data(), static_cast<std::streamsize>(max_bytes));
    head.resize(static_cast<std::size_t>(in.gcount()));

    // Binary slots (STL's 80-byte header, EnSight's str80 records) NUL-pad
    // their text. Treating NUL as a line break is what lets the same
    // line-oriented scan find those without a separate code path.
    for (char& c : head)
        if (c == '\0')
            c = '\n';

    return scan_provenance_text(head);
}

}  // namespace meshioplusplus::detail
