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
// Pure C++ OpenSCAD `.csg` parser and stderr diagnostic helper.
// Anonymous-namespace helpers are prefixed `csgp_` for amalgamation safety.

#include "csg_parser.hpp"

// System includes
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

// Project includes
#include "meshioplusplus/detail/fast_number.hpp"
#include "meshioplusplus/exceptions.hpp"

namespace meshioplusplus::detail {

namespace {

constexpr int kCsgpMaxDepth = 256;
constexpr double kCsgpTwoPi = 6.283185307179586476925286766559;
constexpr std::size_t kCsgpMaxDiagLen = 400;

enum class CsgpTokKind : std::uint8_t { Ident, Num, Str, Punc };

struct CsgpTok {
    CsgpTokKind mKind = CsgpTokKind::Punc;
    std::string mText;
    double mNum = 0.0;
};

bool csgp_is_ident_start(char C) noexcept {
    const unsigned char u = static_cast<unsigned char>(C);
    return std::isalpha(u) != 0 || C == '_' || C == '$';
}

bool csgp_is_ident_char(char C) noexcept {
    const unsigned char u = static_cast<unsigned char>(C);
    return std::isalnum(u) != 0 || C == '_' || C == '$' || C == '-';
}

bool csgp_is_digit(char C) noexcept {
    return C >= '0' && C <= '9';
}

bool csgp_is_modifier(char C) noexcept {
    return C == '%' || C == '#' || C == '!' || C == '*';
}

bool csgp_is_punc(char C) noexcept {
    return C == '{' || C == '}' || C == '(' || C == ')' || C == '[' || C == ']' || C == ',' ||
           C == ';' || C == '=';
}

std::vector<CsgpTok> csgp_tokenize(std::string_view rText, std::vector<std::string>& rWarnings) {
    std::vector<CsgpTok> toks;
    const std::size_t n = rText.size();
    std::size_t i = 0;
    while (i < n) {
        const char c = rText[i];
        if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
            ++i;
            continue;
        }
        // Line comment
        if (c == '/' && i + 1 < n && rText[i + 1] == '/') {
            while (i < n && rText[i] != '\n')
                ++i;
            continue;
        }
        // Block comment
        if (c == '/' && i + 1 < n && rText[i + 1] == '*') {
            i += 2;
            while (i + 1 < n && !(rText[i] == '*' && rText[i + 1] == '/'))
                ++i;
            i = std::min(i + 2, n);
            continue;
        }
        // Debug modifier prefix before identifier
        if (csgp_is_modifier(c) && i + 1 < n && csgp_is_ident_start(rText[i + 1])) {
            toks.push_back({CsgpTokKind::Punc, std::string(1, c), 0.0});
            ++i;
            continue;
        }
        // Identifier
        if (csgp_is_ident_start(c)) {
            std::size_t j = i + 1;
            while (j < n && csgp_is_ident_char(rText[j]))
                ++j;
            toks.push_back({CsgpTokKind::Ident, std::string(rText.substr(i, j - i)), 0.0});
            i = j;
            continue;
        }
        // Number (locale-independent via fast_number::parse_double)
        const bool signed_num = (c == '+' || c == '-') && i + 1 < n &&
                                (csgp_is_digit(rText[i + 1]) || rText[i + 1] == '.');
        if (csgp_is_digit(c) || (c == '.' && i + 1 < n && csgp_is_digit(rText[i + 1])) ||
            signed_num) {
            std::size_t j = i;
            if (rText[j] == '+' || rText[j] == '-')
                ++j;
            while (j < n && csgp_is_digit(rText[j]))
                ++j;
            if (j < n && rText[j] == '.') {
                ++j;
                while (j < n && csgp_is_digit(rText[j]))
                    ++j;
            }
            if (j < n && (rText[j] == 'e' || rText[j] == 'E')) {
                std::size_t k = j + 1;
                if (k < n && (rText[k] == '+' || rText[k] == '-'))
                    ++k;
                if (k < n && csgp_is_digit(rText[k])) {
                    j = k + 1;
                    while (j < n && csgp_is_digit(rText[j]))
                        ++j;
                }
            }
            const std::string num_str(rText.substr(i, j - i));
            const char* p_next = nullptr;
            const double val = parse_double(num_str.c_str(), p_next);
            if (p_next > num_str.c_str()) {
                toks.push_back({CsgpTokKind::Num, {}, val});
                i += static_cast<std::size_t>(p_next - num_str.c_str());
                continue;
            }
        }
        // Unary minus punctuation (e.g. before non-number)
        if (c == '-') {
            toks.push_back({CsgpTokKind::Punc, "-", 0.0});
            ++i;
            continue;
        }
        // String literal
        if (c == '"') {
            std::size_t j = i + 1;
            std::string out;
            while (j < n && rText[j] != '"') {
                if (rText[j] == '\\' && j + 1 < n) {
                    out.push_back(rText[j + 1]);
                    j += 2;
                } else {
                    out.push_back(rText[j]);
                    ++j;
                }
            }
            toks.push_back({CsgpTokKind::Str, std::move(out), 0.0});
            i = std::min(j + 1, n);
            continue;
        }
        // Punctuation
        if (csgp_is_punc(c)) {
            toks.push_back({CsgpTokKind::Punc, std::string(1, c), 0.0});
            ++i;
            continue;
        }
        rWarnings.push_back(std::string("skipping unexpected character '") + c + "'");
        ++i;
    }
    return toks;
}

class CsgpParser {
public:
    CsgpParser(const std::vector<CsgpTok>& rToks, std::vector<std::string>& rWarnings)
        : mrToks(rToks), mrWarnings(rWarnings) {}

    std::vector<CsgNode> ParseFile() {
        std::vector<CsgNode> out;
        while (Peek() != nullptr) {
            if (auto node = ParseStatement(0))
                out.push_back(std::move(*node));
            else if (Next() == nullptr)
                break;
        }
        return out;
    }

private:
    const std::vector<CsgpTok>& mrToks;
    std::vector<std::string>& mrWarnings;
    std::size_t mPos = 0;

    const CsgpTok* Peek(std::size_t Offset = 0) const noexcept {
        return (mPos + Offset < mrToks.size()) ? &mrToks[mPos + Offset] : nullptr;
    }
    const CsgpTok* Next() noexcept { return (mPos < mrToks.size()) ? &mrToks[mPos++] : nullptr; }
    bool ExpectPunc(char C) noexcept {
        const CsgpTok* p = Peek();
        if (p != nullptr && p->mKind == CsgpTokKind::Punc && p->mText.size() == 1 &&
            p->mText[0] == C) {
            ++mPos;
            return true;
        }
        return false;
    }

    std::optional<CsgNode> ParseStatement(int Depth) {
        if (Depth > kCsgpMaxDepth)
            throw ReadError("meshio++: openscad: .csg nesting depth exceeds limit");
        CsgNode node;
        if (const CsgpTok* p_first = Peek()) {
            if (p_first->mKind == CsgpTokKind::Punc && p_first->mText.size() == 1 &&
                csgp_is_modifier(p_first->mText[0])) {
                node.mModifier = p_first->mText[0];
                ++mPos;
            }
        }
        const CsgpTok* p_head = Next();
        if (p_head == nullptr || p_head->mKind != CsgpTokKind::Ident)
            return std::nullopt;
        node.mName = p_head->mText;

        if (ExpectPunc('(')) {
            ParseParams(node);
            if (!ExpectPunc(')')) {
                mrWarnings.push_back("unbalanced params on " + node.mName +
                                     " -- skipping statement");
                return std::nullopt;
            }
        }
        if (ExpectPunc('{')) {
            while (true) {
                const CsgpTok* p_c = Peek();
                if (p_c == nullptr) {
                    mrWarnings.push_back("unbalanced block on " + node.mName);
                    break;
                }
                if (p_c->mKind == CsgpTokKind::Punc && p_c->mText == "}") {
                    ++mPos;
                    break;
                }
                if (auto child = ParseStatement(Depth + 1))
                    node.mChildren.push_back(std::move(*child));
                else
                    Next();
            }
        } else {
            ExpectPunc(';');
        }
        return node;
    }

    void ParseParams(CsgNode& rNode) {
        int positional = 0;
        while (const CsgpTok* p = Peek()) {
            if (p->mKind == CsgpTokKind::Punc && (p->mText == ")" || p->mText == ";"))
                break;
            if (p->mKind == CsgpTokKind::Punc && p->mText == ",") {
                ++mPos;
                continue;
            }
            const CsgpTok* p_next = Peek(1);
            if (p->mKind == CsgpTokKind::Ident && p_next != nullptr &&
                p_next->mKind == CsgpTokKind::Punc && p_next->mText == "=") {
                const std::string key = p->mText;
                mPos += 2;
                if (rNode.mName == "polyhedron" &&
                    (key == "faces" || key == "triangles" || key == "polygons")) {
                    rNode.mFaces = ParseFaceRows();
                    rNode.mParams[key] = CsgValue{true};
                } else {
                    rNode.mParams[key] = ParseValue(0);
                }
            } else {
                rNode.mParams["#" + std::to_string(positional++)] = ParseValue(0);
            }
        }
    }

    std::vector<std::vector<std::int64_t>> ParseFaceRows() {
        std::vector<std::vector<std::int64_t>> faces;
        if (!ExpectPunc('[')) {
            (void)ParseValue(0);
            return faces;
        }
        while (const CsgpTok* p = Peek()) {
            if (p->mKind == CsgpTokKind::Punc && p->mText == "]") {
                ++mPos;
                break;
            }
            if (p->mKind == CsgpTokKind::Punc && p->mText == ",") {
                ++mPos;
                continue;
            }
            if (ExpectPunc('[')) {
                std::vector<std::int64_t> row;
                while (const CsgpTok* q = Peek()) {
                    if (q->mKind == CsgpTokKind::Punc && q->mText == "]") {
                        ++mPos;
                        break;
                    }
                    if (q->mKind == CsgpTokKind::Punc && q->mText == ",") {
                        ++mPos;
                        continue;
                    }
                    if (q->mKind == CsgpTokKind::Num && std::isfinite(q->mNum)) {
                        row.push_back(static_cast<std::int64_t>(std::llround(q->mNum)));
                        ++mPos;
                        continue;
                    }
                    ++mPos;
                }
                if (row.size() >= 3)
                    faces.push_back(std::move(row));
            } else {
                ++mPos;
            }
        }
        return faces;
    }

    CsgValue ParseValue(int Depth) {
        if (Depth > kCsgpMaxDepth)
            throw ReadError("meshio++: openscad: .csg value nesting exceeds limit");
        const CsgpTok* p = Next();
        if (p == nullptr)
            return {};
        if (p->mKind == CsgpTokKind::Num)
            return CsgValue{p->mNum};
        if (p->mKind == CsgpTokKind::Str)
            return CsgValue{p->mText};
        if (p->mKind == CsgpTokKind::Ident) {
            if (p->mText == "true")
                return CsgValue{true};
            if (p->mText == "false")
                return CsgValue{false};
            if (p->mText == "undef")
                return {};
            return CsgValue{p->mText};
        }
        if (p->mKind == CsgpTokKind::Punc && p->mText == "[") {
            std::vector<double> flat;
            int depth = 1;
            while (depth > 0) {
                const CsgpTok* c = Peek();
                if (c == nullptr)
                    break;
                if (c->mKind == CsgpTokKind::Punc && c->mText == "[") {
                    ++depth;
                    if (depth > kCsgpMaxDepth)
                        throw ReadError("meshio++: openscad: .csg vector nesting exceeds limit");
                    ++mPos;
                    continue;
                }
                if (c->mKind == CsgpTokKind::Punc && c->mText == "]") {
                    --depth;
                    ++mPos;
                    continue;
                }
                if (c->mKind == CsgpTokKind::Punc && c->mText == ",") {
                    ++mPos;
                    continue;
                }
                if (c->mKind == CsgpTokKind::Num) {
                    flat.push_back(c->mNum);
                    ++mPos;
                    continue;
                }
                if (c->mKind == CsgpTokKind::Ident && (c->mText == "true" || c->mText == "false")) {
                    flat.push_back(c->mText == "true" ? 1.0 : 0.0);
                    ++mPos;
                    continue;
                }
                if (c->mKind == CsgpTokKind::Punc && c->mText == "-") {
                    ++mPos;
                    const CsgpTok* d = Peek();
                    if (d != nullptr && d->mKind == CsgpTokKind::Num) {
                        flat.push_back(-d->mNum);
                        ++mPos;
                    }
                    continue;
                }
                mrWarnings.emplace_back("unexpected vector entry -- skipping");
                ++mPos;
            }
            return CsgValue{std::move(flat)};
        }
        if (p->mKind == CsgpTokKind::Punc && p->mText == "-") {
            CsgValue v = ParseValue(Depth + 1);
            if (const auto num = v.AsNumber())
                return CsgValue{-*num};
            return v;
        }
        return {};
    }
};

std::string_view csgp_trim(std::string_view rS) noexcept {
    while (!rS.empty() &&
           (rS.front() == ' ' || rS.front() == '\t' || rS.front() == '\r' || rS.front() == '\n'))
        rS.remove_prefix(1);
    while (!rS.empty() &&
           (rS.back() == ' ' || rS.back() == '\t' || rS.back() == '\r' || rS.back() == '\n'))
        rS.remove_suffix(1);
    return rS;
}

bool csgp_starts_with_ci(std::string_view rS, std::string_view rPrefix) noexcept {
    if (rS.size() < rPrefix.size())
        return false;
    for (std::size_t i = 0; i < rPrefix.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(rS[i])) !=
            std::tolower(static_cast<unsigned char>(rPrefix[i])))
            return false;
    }
    return true;
}

}  // namespace

std::int32_t csg_resolve_segments(double Radius, std::optional<double> Fn, std::optional<double> Fa,
                                  std::optional<double> Fs) noexcept {
    if (Fn.has_value() && std::isfinite(*Fn) && *Fn > 0.0)
        return std::max<std::int32_t>(3, static_cast<std::int32_t>(std::floor(*Fn)));
    const double fa_v =
        (Fa.has_value() && std::isfinite(*Fa) && *Fa > 0.0) ? *Fa : kCsgDefaultFaDeg;
    const double fs_v = (Fs.has_value() && std::isfinite(*Fs) && *Fs > 0.0) ? *Fs : kCsgDefaultFs;
    if (!(Radius > 0.0) || !std::isfinite(Radius))
        return 5;
    const double by_fa = std::ceil(360.0 / fa_v);
    const double by_fs = std::ceil((kCsgpTwoPi * Radius) / fs_v);
    const double n = std::max({5.0, by_fa, by_fs});
    if (!std::isfinite(n) || n > 1e6)
        return 1000000;
    return static_cast<std::int32_t>(n);
}

CsgParseResult parse_csg(std::string_view rText) {
    if (rText.size() > kCsgMaxBytes)
        throw ReadError("meshio++: openscad: refusing .csg larger than 10 MiB");
    if (csgp_trim(rText).empty())
        throw ReadError("meshio++: openscad: empty .csg input");
    CsgParseResult res;
    const std::vector<CsgpTok> toks = csgp_tokenize(rText, res.mWarnings);
    CsgpParser parser(toks, res.mWarnings);
    res.mRoots = parser.ParseFile();
    if (res.mRoots.empty())
        throw ReadError("meshio++: openscad: no CSG statements parsed");
    return res;
}

bool scad_is_valid_name(std::string_view rName) noexcept {
    if (rName.empty())
        return false;
    const unsigned char c0 = static_cast<unsigned char>(rName[0]);
    if (std::isalpha(c0) == 0 && rName[0] != '_' && rName[0] != '$')
        return false;
    for (std::size_t i = 1; i < rName.size(); ++i) {
        const unsigned char ci = static_cast<unsigned char>(rName[i]);
        if (std::isalnum(ci) == 0 && rName[i] != '_' && rName[i] != '$')
            return false;
    }
    return true;
}

std::vector<ScadDiagnostic> scad_parse_stderr(std::string_view rStderr, std::size_t Cap,
                                              std::size_t& rDroppedCount) {
    std::vector<ScadDiagnostic> all;
    std::size_t pos = 0;
    while (pos < rStderr.size()) {
        std::size_t nl = rStderr.find('\n', pos);
        if (nl == std::string_view::npos)
            nl = rStderr.size();
        std::string_view line = csgp_trim(rStderr.substr(pos, nl - pos));
        pos = nl + 1;
        if (line.empty())
            continue;
        ScadDiagnostic d;
        if (csgp_starts_with_ci(line, "ERROR:")) {
            d.mSeverity = 0;
            d.mSeverityName = "error";
            line = csgp_trim(line.substr(6));
        } else if (csgp_starts_with_ci(line, "WARNING:")) {
            d.mSeverity = 1;
            d.mSeverityName = "warning";
            line = csgp_trim(line.substr(8));
        } else if (csgp_starts_with_ci(line, "DEPRECATED:")) {
            d.mSeverity = 2;
            d.mSeverityName = "deprecated";
            line = csgp_trim(line.substr(11));
        } else if (csgp_starts_with_ci(line, "ECHO:")) {
            d.mSeverity = 3;
            d.mSeverityName = "echo";
            line = csgp_trim(line.substr(5));
        } else {
            d.mSeverity = 1;
            d.mSeverityName = "warning";
        }
        if (line.size() > kCsgpMaxDiagLen)
            line = line.substr(0, kCsgpMaxDiagLen);
        d.mMessage = std::string(line);
        all.push_back(std::move(d));
    }
    if (all.size() <= Cap) {
        rDroppedCount = 0;
        return all;
    }
    std::vector<std::size_t> order(all.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t A, std::size_t B) {
        return all[A].mSeverity < all[B].mSeverity;
    });
    std::vector<bool> keep(all.size(), false);
    for (std::size_t i = 0; i < Cap; ++i)
        keep[order[i]] = true;
    std::vector<ScadDiagnostic> out;
    out.reserve(Cap);
    for (std::size_t i = 0; i < all.size(); ++i) {
        if (keep[i])
            out.push_back(std::move(all[i]));
    }
    rDroppedCount = all.size() - out.size();
    return out;
}

}  // namespace meshioplusplus::detail
