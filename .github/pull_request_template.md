## Summary

<!-- What changes and why. Cover the whole branch, not just the last commit: group by theme (behaviour changes, benchmarks and tooling, decisions and docs). -->

## Related issues

<!-- Link related issues or roadmap items (e.g., Fixes #123, Closes roadmap 3.34). -->

## Type of change

- [ ] Bug fix
- [ ] New feature / format / operation
- [ ] Refactor / cleanup
- [ ] Performance improvement
- [ ] CI / tooling / packaging
- [ ] Documentation

## Changes

<!-- Group every change by theme; read `git log --oneline <base>..HEAD` and `git diff --stat <base>..HEAD` first. -->

## Breaking changes

<!-- Removed or renamed public API, or a changed default? Say so here and add a `**Breaking:**` line to CHANGELOG.md. Otherwise write "None". -->

## Checklist

- [ ] `README.md` and the relevant `doc/` pages are updated (format changes in `doc/formats.md` and `doc/formats/<format>.md`; one line per paragraph, no hard wrapping).
- [ ] `CHANGELOG.md` has an Unreleased entry; `doc/roadmap.md` is updated when a roadmap gap is closed or narrowed (and `tools/roadmap_retired.txt` for a closed number).
- [ ] The Python API dump is regenerated (`python tools/gen_api_dump.py`) when a public Python name, parameter or default changed.
- [ ] The MCP server (`mcp/_tools.py`, `_server.py`, `tests/python/test_mcp.py`, `doc/mcp.md`) and the C, Fortran, Julia, R, Octave/MATLAB, Rust and WASM bindings are updated when the public API or a registry changed.
- [ ] The single header is regenerated (`tools/amalgamate.sh`) after any `src/cpp/` change; installed C++ header changes follow `doc/abi.md`.
- [ ] Tests cover the new behaviour (C++ and Python); a reader crash fix commits its input under `tests/fuzz/regressions/<format>/`.
- [ ] Python lint (`isort`, `black`, `flake8`) and C++ checks (`tools/tidy-diff.sh --base origin/master`) pass locally.
- [ ] Performance changes: output digests agree across backends, thread counts and the baseline (`tools/bench_ops.sh`); instruction and allocation gates are re-recorded on purpose only, with the reason stated.

## Verified locally

<!-- Commands run and their results. -->

## Not verified

<!-- Anything skipped (a backend, a tier, Python tests, CI-only jobs) and why. -->
