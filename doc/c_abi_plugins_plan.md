# Provider plugins over a C contract: design

Why [provider plugins](./c_plugins.md) speak C, what the contract leaves out, and what was measured before and after.

## The problem

Since v18.0.0 a shared library can register a provider with the native CLI or the C API. Its contract was the C++ one of `providers.hpp`: `std::string`, `std::vector`, `std::function` and exceptions cross the boundary, and the plugin borrows the core's functions from its host. That ties a plugin to its host's compiler, C++ library, C runtime and release, and it cannot exist on Windows, where a DLL binds its imports when it is linked. No release shipped a plugin.

## What was measured first

The worry was the release CLI on Linux, which has `libstdc++` linked in: would a C++ plugin work in it, and would an exception cross? With GCC 13 on Ubuntu 24.04 (`-DMESHIOPLUSPLUS_STATIC_RUNTIME=ON`, so that `ldd` shows no `libstdc++`), the test suite's C++ plugin loads, registers, and its `ReadError` is caught and printed by the CLI. So on Linux the C++ contract did not fail outright. But it needs the executable to export its copy of `libstdc++`, and a plugin's own library, such as Netgen's, loads the system's copy beside it: the mixture that already crashed Python ([#306](https://github.com/loumalouomega/meshioplusplus/issues/306)). With the C contract nothing has to be exported, so the static CLI on Linux no longer does, and takes C plugins only.

## Decisions

1. **One header, one entry point with its version in the name.** `mio_plugin_init_v1(host, error, error_size)` gets a table of functions. The host looks for it first and for the C++ pair second. An incompatible change would be another symbol beside this one, not a flag.
2. **Structs that grow at the end.** Every struct starts with its `struct_size`, both sides check it, and padding is explicit, so a layout is the same for every compiler of a 64-bit platform; `tests/cpp/test_abi_layout.cpp` pins each one.
3. **The host's allocator for results.** A result's memory comes from `host->alloc` and is freed by the host. Two C runtimes in one process, `/MT` and `/MD`, then never free each other's memory, and a plugin has no second callback to forget.
4. **Meshes as arrays, not as handles.** The roadmap proposed the C API's `mio_mesh` and its accessors in the table. Plain arrays are fewer functions, need no lifetime rules beyond "during the call", and are what a plugin passes to its library anyway.
5. **Status and message, never an exception.** The numbers are the C API's; the host throws the exception that each stands for.
6. **The host trusts nothing it gets back.** Indices, part numbers, shapes and regions are checked before use.
7. **The C++ providers stay as they are.** A monolithic build and the Python add-on wheels keep `providers.hpp` in process. One adapter on each side, `detail/c_plugin_host.cpp` and `providers/c_plugin.cpp`, translates, so every plugin of this repository is its provider and a one-line entry file.
8. **A plugin carries its own copy of what it uses of the core,** from a static archive with everything hidden but the entry point. It costs 0.3 MB for a mesher or a partitioner and 1.3 MB for MMG, and it is what makes the plugin independent of the host.
9. **Viewers are in the contract, though the core has none.** `view` and `screenshot` are the CLI's. Polyscope needs OpenGL, GLFW and X11, which the release executables leave out on purpose; as a plugin, which opens OpenGL and EGL at run time, it comes back for who wants it. The mapping of a mesh to what Polyscope takes stays in one place (`cli/view_payload.cpp`), compiled into the plugin and into a CLI that links Polyscope.
10. **No CAD kernel.** Its provider hands over B-rep models that are C++ objects with a dozen of methods each. The release executables already link OpenCASCADE, so a contract for it would serve nobody today. Its plugin keeps the C++ contract.

## What it showed

- The Netgen, MMG (with ELAS), METIS, Scotch, PROJ and OpenVDB providers, built as plugins, load into a statically linked CLI, and the existing C++ and Python suites of those backends pass with them: 16 C++ and 27 Python tests that skip without a backend run.
- A pure C99 plugin and a Rust `cdylib` load into it too, and their errors come out as the CLI's ([the tests](https://github.com/loumalouomega/meshioplusplus/blob/master/tests/python/test_c_plugins.py) compile the two of the [author's page](./c_plugins.md)).
- Two builds of one library in a process are a hazard that no contract removes: with MMG linked to a 64-bit Scotch, a Scotch plugin built for the 32-bit one got the other library, because the system's loader goes by name, and crashed. The Scotch provider now compares the integer widths and refuses.
- A partitioner chosen by name whose plugin refused a request made Python return the Hilbert curve's partition instead, without a word. It is an error now.
