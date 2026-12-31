# Chat

`meshioplusplus chat` answers questions about mesh files in words, from the terminal. A Claude model picks among the same tools the [MCP server](./mcp.md) offers, meshio++ runs them on this machine, and the reports go back until the model has an answer:

```bash
pip install "meshioplusplus[chat]"
ant auth login   # or set ANTHROPIC_API_KEY, ant CLI: https://platform.claude.com/docs/en/cli-sdks-libraries/cli/quickstart
meshioplusplus chat --root example/data "what cell types does hook.mdpa hold?"
```

```
> info(input_path="hook.mdpa")
hook.mdpa holds 197,541 tetrahedra and 16,081 triangles, the triangles in two blocks.
```

It is for someone without an MCP host. Inside Claude Code, Claude Desktop or any other MCP client, use the server instead: it needs no API key of its own.

## Installation

| Extra | Brings | For |
|---|---|---|
| `meshioplusplus[chat]` | the official [Anthropic Python SDK](https://github.com/anthropics/anthropic-sdk-python) (MIT) | `meshioplusplus chat` |

The extra is not part of `[all]`, and it does not bring the MCP SDK. Without it the verb fails by name:

```
$ meshioplusplus chat "what is in case.msh?"
meshio++: chat: anthropic is not installed; install it with `pip install meshioplusplus[chat]`
```

The SDK finds the credentials itself: `ANTHROPIC_API_KEY`, or the sign-in `ant auth login` stored. meshio++ neither reads nor stores them. Usage is billed to that account.

## Running

With a question, `chat` answers it and exits; the exit code is 1 when there is no answer. Without one it reads questions from standard input, one a line, until `quit` or the end of the input, and each question builds on the ones before it. The conversation is kept only while the command runs: nothing is saved.

Answers go to standard output. Each tool call is printed on standard error, as `> tool(arguments)`, before it runs.

| Flag | Meaning |
|---|---|
| `--root DIR` | the only directory whose files can be read or written (default: the working directory) |
| `--read-only` | offer no tool, or parameter, that writes a file |
| `--allow TOOL[,TOOL...]` | offer only these tools (repeatable), by the names of the [tool table](./mcp.md#tools) |
| `--model ID` | the Claude model that answers (default: `claude-opus-5-6`) |
| `--effort LEVEL` | `low`, `medium` (default), `high`, `xhigh` or `max`: how much the model works on an answer |

`--model` takes any model that accepts an effort level and tool search, which the Claude 5 models do. The default model needs an organization with 30-day data retention; under zero data retention, name another one.

## What leaves the machine

The mesh files are read here and are never uploaded. What the model receives is the conversation: your questions, the tools' names and descriptions, and the tools' JSON reports. A report holds counts, statistics, array and region names and absolute file paths, and some tools return values (`data_preview`, `iga_evaluate`, a text `render_mesh`). Keep a file whose names or statistics are confidential out of `--root`.

## The sandbox

`chat` always runs inside a root, unlike the MCP server, whose `--root` is optional. Every path a tool takes is resolved against it, symlinks included, and one outside it is refused; see [the sandbox](./mcp.md#path-sandbox). Within the root the model can create files, and can replace one if it names it as an output. Use `--read-only` for questions alone: it withholds the tools that must write a file, start or change a training run or edit a dataset manifest, and removes the output parameters of those that may write one. A call to a tool or parameter that was not offered is refused before anything runs.

Text inside a mesh file, such as a region's name or a comment, reaches the model through the reports, so a file from someone you do not trust is a reason for `--read-only` too.

## What it can call

Every tool of the [MCP server](./mcp.md#tools), through the same `call_tool`, path sandbox and strict-JSON reports. Eight common ones are described to the model up front and it searches for the others when a question needs them, so a question does not carry all the descriptions. A tool that fails returns its error to the model, which can correct the call or tell you what went wrong.

When the model declines a question, the API lets another model answer it where one is available; if that fails too, `chat` says so and the conversation goes on without that question.

## Limitations

- One provider, Anthropic. The loop itself (`meshioplusplus._chat.Chat`) takes any object with a `reply(tools, messages, on_text)` method, which is how its tests run without a network; it is not a public API.
- The conversation is not saved, and a very long one ends with an error when it no longer fits the model.
- Pictures are not shown to the model: `render_mesh` returns its text form or writes a file.
