"""tools/gen_cpp_module.py: the names that a header declares, and the committed files."""

from __future__ import annotations

import importlib.util
import pathlib
import shutil

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]


def _load():
    path = ROOT / "tools" / "gen_cpp_module.py"
    spec = importlib.util.spec_from_file_location("gen_cpp_module", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


gen = _load()

HEADER = """
namespace std { struct string; }
namespace meshioplusplus {
struct Later;
struct Options { int mA = 1; std::vector<int> f() { return {}; } };
class Mesh final : public Base<int> { enum class Inner { A }; };
enum class Kind : unsigned char { One, Two };
enum class [[nodiscard]] Status { Ok };
using Ids = std::vector<std::int64_t>;
using detail::shared;
typedef void (*Hook)(int);
[[nodiscard]] Mesh read(const std::string& rPath, const Options& = {});
std::array<std::vector<int>, 3> triple(int a[3]);
inline constexpr std::int64_t kLimit = std::int64_t{64} * 1024;
extern const char* const kNames[];
template <class T, class = std::enable_if_t<(sizeof(T) > 1)>>
inline T twice(T x) { return x + x; }
template <class T> concept MeshLike = requires(const T& r) { r.NumPoints(); };
template <> struct Traits<int> {};
bool operator==(const Options&, const Options&);
Ids& operator+=(Ids&, int);
static_assert(sizeof(Kind) == 1, "one; byte");
namespace detail { int hidden(); }
namespace log { void warn(const char* pText); }
inline namespace abi_v1 { int counted(); }
}  // namespace meshioplusplus
int outside();
"""


def test_the_names_of_a_header():
    assert gen.names(HEADER) == {
        f"meshioplusplus::{name}"
        for name in (
            "Later",
            "Options",
            "Mesh",
            "Kind",
            "Status",
            "Ids",
            "shared",
            "Hook",
            "read",
            "triple",
            "kLimit",
            "kNames",
            "twice",
            "MeshLike",
            "operator==",
            "operator+=",
            "log::warn",
            "abi_v1::counted",
        )
    }


def test_the_umbrella_includes_every_public_header():
    text = gen.UMBRELLA.read_text(encoding="utf-8")
    assert text == gen.umbrella(gen.public_headers())
    assert '#include "meshioplusplus/registry.hpp"' in text
    assert "/detail/" not in text


@pytest.mark.skipif(shutil.which("c++") is None, reason="needs a C++ compiler")
def test_the_module_is_up_to_date():
    try:
        assert gen.main(["--check"]) == 0
    except SystemExit as exc:
        pytest.skip(f"the compiler cannot preprocess C++20: {exc}")
