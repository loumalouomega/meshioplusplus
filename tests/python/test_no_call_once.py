"""The single header has to run on xeus-cpp, the kernel of the C++ notebooks.

libstdc++ builds ``std::call_once``, and ``std::promise`` and ``std::async`` on top of it,
on thread-locals of its shared library that clang-repl cannot resolve: a header with one of
them in its compiled part does not load at all (``example/cpp/README.md``). A function-local
static or a mutex does the same job.
"""

import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2] / "src" / "cpp"
_USE = re.compile(r"\bstd::(call_once|once_flag|promise|async|packaged_task|future)\b")
# The Kokkos backend is not part of what the notebooks compile.
_ALLOWED = {"include/meshioplusplus/parallel.hpp"}


def test_no_call_once_in_the_core():
    found = []
    for path in sorted([*ROOT.glob("src/**/*.?pp"), *ROOT.glob("include/**/*.hpp")]):
        name = path.relative_to(ROOT).as_posix()
        for number, line in enumerate(path.read_text("utf-8").splitlines(), 1):
            if _USE.search(line.split("//")[0]) and name not in _ALLOWED:
                found.append(f"{name}:{number}: {line.strip()}")
    assert not found, "xeus-cpp cannot run these:\n" + "\n".join(found)
