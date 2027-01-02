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

#pragma once

/**
 * @file detail/step_part21.hpp
 * @brief The instances of a STEP file (ISO 10303-21) and a cursor over their
 * parameters: what the kernel-free readers of tessellated geometry and of
 * tolerances (`detail/step_ap242.hpp`) are written on. It knows the exchange
 * structure's grammar and no schema.
 *
 * A **core-private** header: no installed header names it, and it adds nothing
 * to the API or the ABI.
 */

// System includes
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

// Project includes
#include "meshioplusplus/detail/file_source.hpp"

namespace meshioplusplus::detail {

/**
 * @brief Reads the parameters of one instance from left to right.
 *
 * Every reading member skips blanks and comments first, and leaves the cursor
 * where it was when what follows is something else, so a caller tries one kind
 * after the other. `Item` steps through a list.
 */
class StepCursor {
public:
    explicit StepCursor(std::string_view Text) : mText(Text) {}

    /// Consumes @p C when it is next.
    bool Accept(char C);
    /// `(`: enters a list.
    bool Open() { return Accept('('); }
    /// Whether the list the cursor is in has another item: consumes the comma
    /// before it, or the closing parenthesis when there is none. Call it before
    /// every item, the first included.
    /// @throws ReadError when neither follows.
    bool Item();
    /// `#123`.
    bool Ref(std::int64_t& rId);
    /// A number, REAL or INTEGER, also inside a type name: `LENGTH_MEASURE(2.)`.
    bool Real(double& rValue);
    bool Integer(std::int64_t& rValue);
    /// A string, its escapes decoded to UTF-8.
    bool String(std::string& rValue);
    /// `.NAME.`, without the dots.
    bool Enum(std::string_view& rName);
    /// `$` or `*`.
    bool Unset();
    /// A keyword.
    bool Keyword(std::string_view& rName);
    /// Passes over one parameter of any kind, or over an empty place.
    void Skip();
    /// Passes over @p Count items of the list the cursor is in.
    /// @return false when the list ends before.
    bool SkipItems(int Count);
    /// The references of a list, other members passed over; none when the
    /// parameter is no list.
    std::vector<std::int64_t> Refs();

private:
    void Blanks();
    std::string_view mText;
    std::size_t mPos = 0;
    bool mFirst = true;  // nothing of the current list was read yet
};

/// The instances of the data sections of a file, by number.
class StepFile {
public:
    /// One instance: `#mId = KEYWORD(...)`, or `#mId = (A(...) B(...))` when
    /// `mKeyword` is empty.
    struct Instance {
        std::int64_t mId = 0;
        std::string_view mKeyword;
        std::string_view mBody;  ///< from the opening parenthesis on
    };

    /// @throws ReadError when the file is no STEP file or an instance is malformed.
    explicit StepFile(const std::string& rPath);

    /// In file order.
    const std::vector<Instance>& Instances() const { return mInstances; }
    /// Null when no instance has the number.
    const Instance* Find(std::int64_t Id) const;
    /// Whether the instance is a @p Keyword, or a complex one with that part.
    bool Is(std::int64_t Id, std::string_view Keyword) const;
    static bool Is(const Instance& rInstance, std::string_view Keyword);
    /// A cursor in front of the first parameter of @p Keyword, or nothing when
    /// the instance is none.
    static std::optional<StepCursor> Args(const Instance& rInstance, std::string_view Keyword);
    std::optional<StepCursor> Args(std::int64_t Id, std::string_view Keyword) const;
    /// The keywords of a complex instance, or the one of a simple one.
    static std::vector<std::string_view> Keywords(const Instance& rInstance);
    std::size_t Size() const { return mSource.Size(); }

private:
    FileSource mSource;
    std::vector<Instance> mInstances;
    std::vector<std::size_t> mById;  // indices into mInstances, ascending ids
};

}  // namespace meshioplusplus::detail
