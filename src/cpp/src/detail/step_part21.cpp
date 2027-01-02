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

// The exchange structure of STEP files: see detail/step_part21.hpp.

// System includes
#include <algorithm>
#include <charconv>
#include <cstring>
#include <system_error>

// Project includes
#include "meshioplusplus/exceptions.hpp"

// Project includes (private, not installed)
#include "step_part21.hpp"
#include "text_cursor.hpp"
#include "utf8.hpp"

namespace meshioplusplus::detail {

namespace {

[[noreturn]] void p21_fail(const std::string& rWhat) {
    throw ReadError("meshio++: step: " + rWhat);
}

bool p21_keyword_char(char C) {
    return (C >= 'A' && C <= 'Z') || (C >= 'a' && C <= 'z') || (C >= '0' && C <= '9') || C == '_' ||
           C == '!';
}

bool p21_digit(char C) {
    return C >= '0' && C <= '9';
}

/// The position after the string, comment or single character at @p Pos.
std::size_t p21_step(std::string_view Text, std::size_t Pos) {
    const char c = Text[Pos];
    if (c == '\'' || c == '"') {
        const std::size_t end = Text.find(c, Pos + 1);
        if (end == std::string_view::npos)
            p21_fail("a string is not closed");
        return end + 1;  // a doubled apostrophe starts the next string
    }
    if (c == '/' && Pos + 1 < Text.size() && Text[Pos + 1] == '*') {
        const std::size_t end = Text.find("*/", Pos + 2);
        if (end == std::string_view::npos)
            p21_fail("a comment is not closed");
        return end + 2;
    }
    return Pos + 1;
}

std::size_t p21_blanks(std::string_view Text, std::size_t Pos) {
    while (Pos < Text.size() &&
           (text_is_blank(Text[Pos]) ||
            (Text[Pos] == '/' && Pos + 1 < Text.size() && Text[Pos + 1] == '*')))
        Pos = p21_step(Text, Pos);
    return Pos;
}

/// The position after the parenthesis that closes the one at @p Pos.
std::size_t p21_close(std::string_view Text, std::size_t Pos) {
    std::size_t depth = 0;
    while (Pos < Text.size()) {
        const char c = Text[Pos];
        depth += c == '(' ? 1 : 0;
        if (c == ')' && --depth == 0)
            return Pos + 1;
        Pos = p21_step(Text, Pos);
    }
    p21_fail("a parenthesis is not closed");
}

std::string_view p21_word(std::string_view Text, std::size_t Pos) {
    std::size_t end = Pos;
    while (end < Text.size() && p21_keyword_char(Text[end]))
        ++end;
    return Text.substr(Pos, end - Pos);
}

/// Calls `Visit(name, position of its parenthesis)` for the parts of a complex
/// instance, `( A(...) B(...) )`, until it returns false.
template <class F>
void p21_parts(std::string_view Body, F&& rVisit) {
    std::size_t pos = p21_blanks(Body, 1);
    while (pos < Body.size() && Body[pos] != ')') {
        const std::string_view name = p21_word(Body, pos);
        pos = p21_blanks(Body, pos + name.size());
        if (name.empty() || pos >= Body.size() || Body[pos] != '(' || !rVisit(name, pos))
            return;
        pos = p21_blanks(Body, p21_close(Body, pos));
    }
}

int p21_hex(char C) {
    if (p21_digit(C))
        return C - '0';
    if (C >= 'A' && C <= 'F')
        return C - 'A' + 10;
    return C >= 'a' && C <= 'f' ? C - 'a' + 10 : -1;
}

/// Reads @p Digits hexadecimal digits at @p rPos; -1 when they are not there.
std::int64_t p21_code(std::string_view Text, std::size_t& rPos, int Digits) {
    if (rPos + static_cast<std::size_t>(Digits) > Text.size())
        return -1;
    std::int64_t code = 0;
    for (int k = 0; k < Digits; ++k) {
        const int h = p21_hex(Text[rPos + static_cast<std::size_t>(k)]);
        if (h < 0)
            return -1;
        code = code * 16 + h;
    }
    rPos += static_cast<std::size_t>(Digits);
    return code;
}

/// Decodes the control directives of clause 6.4.3: `\X\hh`, `\X2\...\X0\`,
/// `\X4\...\X0\` and `\S\c`; any other backslash stays.
std::string p21_decode(std::string_view Text) {
    std::string out;
    std::size_t pos = 0;
    while (pos < Text.size()) {
        const std::string_view rest = Text.substr(pos);
        if (rest.starts_with("\'\'")) {
            out += '\'';
            pos += 2;
        } else if (rest.starts_with("\\\\")) {
            out += '\\';
            pos += 2;
        } else if (rest.starts_with("\\X2\\") || rest.starts_with("\\X4\\")) {
            const int digits = rest[2] == '2' ? 4 : 8;
            pos += 4;
            while (true) {
                std::int64_t code = p21_code(Text, pos, digits);
                if (code < 0)
                    break;
                if (digits == 4 && code >= 0xD800 && code < 0xDC00) {  // a surrogate pair
                    const std::int64_t low = p21_code(Text, pos, digits);
                    code = low < 0xDC00 || low > 0xDFFF
                               ? 0xFFFD
                               : 0x10000 + ((code - 0xD800) << 10) + (low - 0xDC00);
                }
                utf8_append(out, code > 0x10FFFF ? 0xFFFDu : static_cast<std::uint32_t>(code));
            }
            if (Text.substr(pos).starts_with("\\X0\\"))
                pos += 4;
        } else if (rest.starts_with("\\X\\") && rest.size() >= 5 && p21_hex(rest[3]) >= 0 &&
                   p21_hex(rest[4]) >= 0) {
            utf8_append(out, static_cast<std::uint32_t>(p21_hex(rest[3]) * 16 + p21_hex(rest[4])));
            pos += 5;
        } else if (rest.starts_with("\\S\\") && rest.size() >= 4) {
            utf8_append(out,
                        static_cast<std::uint32_t>(static_cast<unsigned char>(rest[3])) + 128u);
            pos += 4;
        } else {
            out += Text[pos++];
        }
    }
    return out;
}

}  // namespace

void StepCursor::Blanks() {
    mPos = p21_blanks(mText, mPos);
}

bool StepCursor::Accept(char C) {
    Blanks();
    if (mPos >= mText.size() || mText[mPos] != C)
        return false;
    ++mPos;
    if (C == '(')
        mFirst = true;
    return true;
}

bool StepCursor::Item() {
    if (Accept(')')) {
        mFirst = false;
        return false;
    }
    if (mFirst) {
        mFirst = false;
        return true;
    }
    if (!Accept(','))
        p21_fail("a list has neither a comma nor its end after an item");
    return true;
}

bool StepCursor::Ref(std::int64_t& rId) {
    Blanks();
    if (mPos >= mText.size() || mText[mPos] != '#')
        return false;
    std::int64_t id = 0;
    const char* first = mText.data() + mPos + 1;
    const auto r = std::from_chars(first, mText.data() + mText.size(), id);
    if (r.ec != std::errc{} || r.ptr == first || id < 0)
        return false;
    mPos = static_cast<std::size_t>(r.ptr - mText.data());
    rId = id;
    return true;
}

bool StepCursor::Real(double& rValue) {
    Blanks();
    const std::size_t start = mPos;
    std::string_view name;
    const bool typed = Keyword(name) && Accept('(');
    if (!typed)
        mPos = start;
    Blanks();
    const bool number = mPos < mText.size() && (p21_digit(mText[mPos]) || mText[mPos] == '-' ||
                                                mText[mPos] == '+' || mText[mPos] == '.');
    TextCursor text(mText);
    text.Seek(mPos);
    double value = 0.0;
    if (!number || !text.DoublePrefix(value)) {
        mPos = start;
        return false;
    }
    mPos = text.Pos();
    if (typed && !Accept(')')) {
        mPos = start;
        return false;
    }
    mFirst = false;
    rValue = value;
    return true;
}

bool StepCursor::Integer(std::int64_t& rValue) {
    Blanks();
    const char* first = mText.data() + mPos;
    const char* last = mText.data() + mText.size();
    if (first != last && *first == '+')
        ++first;
    std::int64_t value = 0;
    const auto r = std::from_chars(first, last, value);
    if (r.ec != std::errc{})
        return false;
    mPos = static_cast<std::size_t>(r.ptr - mText.data());
    rValue = value;
    return true;
}

bool StepCursor::String(std::string& rValue) {
    Blanks();
    if (mPos >= mText.size() || mText[mPos] != '\'')
        return false;
    std::size_t end = p21_step(mText, mPos);
    while (end < mText.size() && mText[end] == '\'')
        end = p21_step(mText, end);
    rValue = utf8_or_latin1(p21_decode(mText.substr(mPos + 1, end - mPos - 2)));
    mPos = end;
    return true;
}

bool StepCursor::Enum(std::string_view& rName) {
    Blanks();
    if (mPos >= mText.size() || mText[mPos] != '.')
        return false;
    const std::string_view word = p21_word(mText, mPos + 1);
    const std::size_t end = mPos + 1 + word.size();
    if (word.empty() || end >= mText.size() || mText[end] != '.')
        return false;
    rName = word;
    mPos = end + 1;
    return true;
}

bool StepCursor::Unset() {
    return Accept('$') || Accept('*');
}

bool StepCursor::Keyword(std::string_view& rName) {
    Blanks();
    const std::string_view word = p21_word(mText, mPos);
    if (word.empty() || p21_digit(word[0]))
        return false;
    rName = word;
    mPos += word.size();
    return true;
}

void StepCursor::Skip() {
    Blanks();
    while (mPos < mText.size() && mText[mPos] != ',' && mText[mPos] != ')')
        mPos = mText[mPos] == '(' ? p21_close(mText, mPos) : p21_step(mText, mPos);
}

bool StepCursor::SkipItems(int Count) {
    for (int k = 0; k < Count; ++k) {
        if (!Item())
            return false;
        Skip();
    }
    return true;
}

std::vector<std::int64_t> StepCursor::Refs() {
    std::vector<std::int64_t> out;
    const std::size_t start = mPos;
    std::string_view name;
    if (!Keyword(name))  // a typed list: COMMON_DATUM_LIST((#1,#2))
        mPos = start;
    if (!Open()) {
        mPos = start;
        return out;
    }
    while (Item()) {
        std::int64_t id = 0;
        if (Ref(id)) {
            out.push_back(id);
        } else if (Accept('(')) {
            --mPos;
            const std::vector<std::int64_t> inner = Refs();
            out.insert(out.end(), inner.begin(), inner.end());
        } else {
            Skip();
        }
    }
    mFirst = false;
    return out;
}

StepFile::StepFile(const std::string& rPath) : mSource(rPath) {
    const std::string_view text = mSource.View();
    std::size_t pos = p21_blanks(text, 0);
    if (text.substr(pos).starts_with("\xEF\xBB\xBF"))
        pos = p21_blanks(text, pos + 3);
    if (!text.substr(pos).starts_with("ISO-10303-21"))
        p21_fail("the file does not start with ISO-10303-21");
    // Statements end at a semicolon; an instance is `#id = ...;`.
    while (true) {
        pos = p21_blanks(text, pos);
        if (pos >= text.size())
            break;
        const std::size_t start = pos;
        while (pos < text.size() && text[pos] != ';')
            pos = p21_step(text, pos);
        const std::string_view statement = text.substr(start, pos - start);
        ++pos;
        if (statement.empty() || statement[0] != '#')
            continue;
        StepCursor cursor(statement);
        Instance instance;
        if (!cursor.Ref(instance.mId) || !cursor.Accept('='))
            continue;  // a reference section's `#id = <...>` has no body to read
        std::size_t body = p21_blanks(statement, statement.find('=') + 1);
        instance.mKeyword = p21_word(statement, body);
        body = p21_blanks(statement, body + instance.mKeyword.size());
        if (body >= statement.size() || statement[body] != '(')
            continue;
        instance.mBody = statement.substr(body, p21_close(statement, body) - body);
        mInstances.push_back(instance);
    }
    mById.resize(mInstances.size());
    for (std::size_t i = 0; i < mById.size(); ++i)
        mById[i] = i;
    std::stable_sort(mById.begin(), mById.end(), [this](std::size_t A, std::size_t B) {
        return mInstances[A].mId < mInstances[B].mId;
    });
}

const StepFile::Instance* StepFile::Find(std::int64_t Id) const {
    const auto it = std::lower_bound(
        mById.begin(), mById.end(), Id,
        [this](std::size_t I, std::int64_t Value) { return mInstances[I].mId < Value; });
    return it == mById.end() || mInstances[*it].mId != Id ? nullptr : &mInstances[*it];
}

std::vector<std::string_view> StepFile::Keywords(const Instance& rInstance) {
    if (!rInstance.mKeyword.empty())
        return {rInstance.mKeyword};
    std::vector<std::string_view> out;
    p21_parts(rInstance.mBody, [&](std::string_view Name, std::size_t) {
        out.push_back(Name);
        return true;
    });
    return out;
}

std::optional<StepCursor> StepFile::Args(const Instance& rInstance, std::string_view Keyword) {
    if (!rInstance.mKeyword.empty()) {
        if (rInstance.mKeyword != Keyword)
            return std::nullopt;
        StepCursor cursor(rInstance.mBody);
        cursor.Open();
        return cursor;
    }
    std::optional<StepCursor> out;
    p21_parts(rInstance.mBody, [&](std::string_view Name, std::size_t Pos) {
        if (Name != Keyword)
            return true;
        out.emplace(rInstance.mBody.substr(Pos));
        out->Open();
        return false;
    });
    return out;
}

std::optional<StepCursor> StepFile::Args(std::int64_t Id, std::string_view Keyword) const {
    const Instance* p_instance = Find(Id);
    return p_instance ? Args(*p_instance, Keyword) : std::nullopt;
}

bool StepFile::Is(const Instance& rInstance, std::string_view Keyword) {
    return rInstance.mKeyword.empty() ? Args(rInstance, Keyword).has_value()
                                      : rInstance.mKeyword == Keyword;
}

bool StepFile::Is(std::int64_t Id, std::string_view Keyword) const {
    const Instance* p_instance = Find(Id);
    return p_instance && Is(*p_instance, Keyword);
}

}  // namespace meshioplusplus::detail
