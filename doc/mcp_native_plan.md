# Native MCP server: design

The [MCP server](mcp.md) began as a Python process over the Python API. `McpServer` in the C++ core is a second one, for programs that embed meshio++ and for the command line without Python. This page records what was decided before it was written and why; how to use it is in [embedding the server](mcp.md#embedding-the-server).

## The tool set

A native tool is a Python tool of the same name, arguments and description. There are three kinds:

- **The registry's:** `read`, `info`, `convert`, `formats`, `sniff`, `diff` and a few more, written by hand in `src/cpp/src/mcp_tools.cpp`, since each has a report of its own.
- **One per pipeline step:** the arguments are translated to a `PipelineStep` and run by `apply_pipeline_step`, the same dispatch `settings.json` uses. There is no second dispatch to keep in step with the first, and an operation that gains a pipeline step gains a native tool with one line of configuration.
- **The host's own,** added with `AddTool`.

What has no native tool is recorded with a reason under `exempt` in `tools/mcp_native_tools.json`: the training, job and dataset tools (they drive Python frameworks), renders and viewers, the exports written in Python, the `sequence` family, and the operations with no pipeline step. `tests/python/test_mcp_native.py` fails when a Python tool is neither native nor listed there.

## One source for the schemas

The Python server's signatures are the source. `tools/gen_mcp_tools.py` imports it, takes each tool's schema and description, joins them with `tools/pipeline_steps.json` and the configuration above, and writes `src/cpp/src/detail/mcp_tools_table.hpp`: one JSON document with, for each tool, its schema and how each argument becomes a step key. `--check` runs in the tests, so a changed Python signature that was not carried over fails there.

Three things the generator decides for itself, because the two sides differ:

- a default the pipeline step spells differently from the Python tool is sent explicitly;
- a step key that names a file is a path argument, and is confined to the root (`path` in `pipeline_steps.json`);
- a counter that is 0 or 1 for false or true is reported as a boolean.

## The JSON layer

`detail/json_value.hpp` reads and writes everything. The pipeline's JSON front end moved onto it first, which removed the nlohmann/json submodule and the build option with it, so the server needs no library and works in the single header and in WebAssembly. Reports follow the Python server's [strict JSON](mcp.md#reports-are-strict-json): non-finite numbers become `null` with a count, and arrays longer than 1,000 elements are cut with a note.

## Transport

`HandleMessage(text) -> text` is the whole contract. A host owns its transport; the newline-delimited loop that MCP clients start a process for is `Serve(input, output)`, and `ServeStdio()` adds the one thing a library cannot leave to its caller: while it runs, whatever another library prints to standard output goes to standard error, because the protocol owns that stream. HTTP, tokens and the dashboard stay with the Python server.

## The C entry points

`mio_mcp_server_handle` hands out a pointer borrowed until the server's next message, rather than filling a caller's buffer: a reply's size is not known before the tool has run, and running it twice to find out would write its files twice. The callback type is the header's first. It gets the arguments, the host's pointer and a reply object it fills with `mio_mcp_reply_json` or `mio_mcp_reply_error`; a binding whose language raises errors by jumping (R, Octave) catches them before they reach the server's frames.

## The Python server keeps its own code

The sandbox, the cache and the report sanitizer now exist twice, and stay so. The Python server's tools work on Python `Mesh` objects, which its cache holds; the core's cache holds C++ meshes, so sharing one would copy every mesh on every call. Without the cache, what is left to share is the path check and the sanitizer, a page of Python each. `tests/python/test_mcp_native.py` holds the two equal: it runs every shared tool through both servers and compares the reports and the meshes written, and gives both the same paths to refuse.
