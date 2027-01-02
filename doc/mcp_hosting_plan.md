# Hosted MCP server: design

The [MCP server](mcp.md) runs beside the files it works on: every tool takes paths. Someone who reaches it over the internet has no files there, and may not be a friend. `meshioplusplus-mcp --http --hosted` is the server for that case. This page records what was decided and why; how to run it is in [serving strangers](mcp.md#serving-strangers-hosted). What is left, where a public one runs and who pays for it, is [roadmap 4.18.7](roadmap_details/04_ecosystem_reach.md#hosted-mcp).

## A workspace, not a session

The first idea was a directory per MCP session. The protocol revision of 2026-07-28 has no sessions: each request stands alone, and the SDK serves it so. State a server keeps has to have a name the client passes, so a caller opens a **workspace** and every tool takes its id as an argument.

- The id is 144 random bits and is the right to the files. There is no list of workspaces to ask for, and an unknown id and one whose time has passed get the same answer.
- The other tools keep their names, arguments and reports; `workspace` is added before them when the server is built, so a tool written later needs nothing for it. Paths are relative to the workspace, and so are those in reports and error messages.
- A workspace is deleted at a time fixed when it is opened, an hour later by default, rather than an hour after its last use: that is what the caller can be told at the start.

## Bytes in and out

| Tool | Small | Large |
| --- | --- | --- |
| `upload` | base64 in the call, up to 1 MiB | an `upload_url` that takes one HTTP `PUT` after another until the workspace ends |
| `fetch_url` | | from the hosts the operator named, over HTTPS |
| `download` | base64 in the report, up to 1 MiB, when asked | a `download_url`; a directory comes as a zip archive |

A mesh of any size costs a model tokens if it passes through the conversation, so links are the normal way and base64 the exception. A link is a secret of its own, for one path and one direction: it can be handed to someone else without handing over the workspace. Outputs are not offered as MCP resources as well, as the roadmap first had it: reading a resource sends the same base64 through the client, and listing them needs the session that no longer exists.

`fetch_url` exists only when the operator names hosts with `--fetch-host`. Each address, redirects included, must be `https` on port 443 at one of those names, every address the name resolves to must be on the public internet, and the connection goes to the address that was checked.

## What confines a tool

The path check of `--root` covers the paths in a tool's arguments. It does not see those inside a file: an Abaqus deck that includes `/proc/1/environ`, an XDMF document whose heavy data is in someone else's workspace, a `.pvd` of pieces anywhere. Locally that is how those formats work. For strangers it is a way out, and with about 120 readers it cannot be closed one reader at a time.

So each workspace's tools run in a **process of their own**, and the kernel does the confining. Before it imports anything, the process uses Landlock to give up every file but its workspace, a scratch directory and, for reading, the interpreter and the installed libraries; it gives up TCP (from kernel 6.7) and signals to other processes (from 6.12) as well. It starts with a clean environment, so the server's token is not in it. The same process gives the limits somewhere to apply:

| Limit | How |
| --- | --- |
| time per call | the process is ended and the next call starts another |
| memory per call | `RLIMIT_AS`; an operation that needs more fails or ends its process, and nothing else |
| threads | `OMP_NUM_THREADS` |
| disk and number of files | measured before each call and each second during it |
| calls at a time | as many processes as `workers`; the idle one used longest ago makes room |
| one client's share | requests per minute, requests at a time and open workspaces, by address (an IPv6 /64 counts as one) |

A crash in a native reader, which would take a shared server down, ends one caller's call. A parsed mesh stays cached between calls as in the local server, because the process stays.

The server refuses to start where Landlock is missing (kernels before 6.2, macOS, Windows, gVisor and containers whose seccomp profile forbids it) rather than run without it.

## Which tools

`TOOLS` in `mcp/_hosted.py` lists what is served, and `NOT_HOSTED` gives the reason for the rest: training and prediction run longer than a call, dataset tools keep many files that the workspace does not outlive, and `screenshot` opens a viewer. A new tool fails `tests/python/test_mcp_hosted.py` until it is in one of them. The dashboard's JSON API is not served at all.

## Who may call

`--token` gates the server as it does locally. `--no-token` is allowed with `--hosted`, where it is otherwise refused on a public address: the token protects the operator's computer time, and what protects the files is the workspace id and the kernel. So a public server without accounts is possible, held by the limits per client, and one behind a token too. OAuth 2.1, which some directories ask for, belongs in the proxy in front or in the SDK's own authentication settings, and is added when a directory that needs it is chosen.

The server speaks plain HTTP. TLS, and a second rate limit that counts bytes, are the platform's or a proxy's; `FORWARDED_ALLOW_IPS` tells uvicorn whose `X-Forwarded-For` to believe, without which every caller behind the proxy counts as one client.

## Privacy and licences

Uploaded files are the caller's. They are in the workspace's directory and nowhere else, are deleted with it or when the server stops, and are not written to any log; the output of the tools' process is discarded. A public server says so where people find it, with a contact.

The image that serves is the one of `Dockerfile`, which has none of the add-ons. Netgen and MMG are under the LGPL and OpenCASCADE under the LGPL with an exception: none of them forbids offering the program as a service, but each would be one more parser of hostile files, so they stay out until someone needs them.

## Where it can run

It needs a Linux kernel with Landlock, one process that lives for an hour or more, and a disk that may be temporary. Because a workspace lives on one machine, several machines need a proxy that sends one client to one of them; one machine with a few cores serves `workers` calls at a time, and that is the place to start.

- **A virtual machine, or a platform that runs containers in one,** fits without changes. This is the recommendation.
- **Platforms that run containers under gVisor** have no Landlock, and the server says so at its start.
- **A Cloudflare Worker** cannot load the native module. The [embedded server](mcp.md#embedding-the-server) compiled to WebAssembly could run there, each request in its own sandbox, and is the later option for the tools it has.

What a month costs follows from `workers` and `memory_mb`, which bound the machine, not from the number of callers: when they are busy, a call waits up to its own time limit and is then refused. The endpoint therefore has a fixed price, and the choice is its size.
