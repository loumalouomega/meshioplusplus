<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 12. Provenance, remote data and dataset interop {#provenance-remote}

*Admission: where a mesh and its data come from and where they are kept, beyond the formats themselves. Added in November 2026 from the same proposed revision; the parts that already exist (fsspec URLs in Python, dataset manifests, the PyG `Dataset`, ghost layers, Zarr v3 in Python) are not re-listed.*

### 12.4 A resource-limit audit of every reader {#resource-limits}

`max_cells`-style caps exist (`detail/parse_guard.hpp`, the windowed-sparse bound of `ansys_rst.cpp`, the HDF5 dense-link patch of commit `67d76d5`, and the per-reader limits [fuzzing](../fuzzing.md) lists); what is not audited end-to-end is whether every single registered reader enforces all six untrusted-input resource caps in both engines. **M**

- **State today.** `include/meshioplusplus/detail/parse_guard.hpp` checks header counts against file byte length (`require_count_within_bytes`), `detail/compressed_input.hpp` and `detail/vtu_binary.hpp` inflate `.gz`/`.bz2`/`.xz`/`.zst`/`.zip` and VTK XML compressed blocks, `pugixml` parses XML formats (`vtu`, `vtp`, `vts`, `vtr`, `vti`, `vtm`, `pvtu`, `xdmf`, `3mf`, `gifti`, `dolfin`, `dae`), and `detail/hdf5_util.hpp` opens HDF5 formats (`vtkhdf`, `xdmf`, `cgns`, `med`, `h5m`, `hmf`, `nastran_h5`, `pyfr`).
- **Steps.**
  - **12.4.1 Shared guard primitives (`detail/parse_guard.hpp` & `_common.py`).** Add `guard_single_alloc_bytes(bytes, limit = 2 GiB)` (overridable via environment `MESHIOPLUSPLUS_MAX_READ_ALLOC_MB` for HPC runs without changing `ReadOptions` ABI layout) and `guard_inflate_stream(compressed_bytes, max_expanded_bytes, max_ratio = 256)` wired into `compressed_input.hpp`, `zlib_inflate.hpp`, `zip_archive.hpp`, `vtu_binary.hpp`, and Python's `_compressed.py` / `_zip.py` so a 10 KB zip/zstd/zlib bomb aborts during streaming inflate *before* allocating a multi-gigabyte output vector.
  - **12.4.2 XML and HDF5 external-reference lockdown.** Audit every `pugi::xml_document::load_*` call to confirm `pugi::parse_minimal` / `parse_default` never expands external DTD entities or deep recursive entity chains, and configure `detail::h5::open_file` / dataset access property lists (`detail/hdf5_util.hpp`) to refuse unresolved external file links (`H5L_TYPE_EXTERNAL` traversal outside the parent directory) and unbounded HDF5 virtual-dataset (`H5D_VIRTUAL`) mappings by default (`ReadError` naming the external target).
  - **12.4.3 Per-reader matrix and regression corpus.** Publish a complete 84-row audit table in [fuzzing](../fuzzing.md) (`Format | Header count cap | Single-alloc cap | Decompression-ratio cap | XML entity cap | External-link refusal`), patch any reader or Python twin with an unguarded `resize`/`reserve`, commit one minimized bomb/overflow seed per codec family under `tests/fuzz/regressions/`, and cross-check `mcp/_tools.py` (`_resolve`, `tempfile.NamedTemporaryFile` `0o600` permissions inside `_ROOT`) against 4.9.
- **Done when.** Every row and column of the [fuzzing](../fuzzing.md) resource-limit table is filled and verified by `tests/cpp/test_reader_resource_limits.cpp` and `tests/python/test_reader_resource_limits.py` (testing a 1000:1 zlib/zstd/zip bomb and an external-link `.h5` across every codec- and HDF5-bearing reader under a 64 MB RLIMIT/cap with `ReadError` in both engines).

### 12.5 A checksummed read cache for remote URLs {#remote-read-cache}

`read` accepts fsspec URLs (`src/python/meshioplusplus/_remote.py`), and a chained `simplecache::https://…` URL keeps a local copy. fsspec's cache is keyed on the URL only: a file that changed behind the same URL is served stale, and a truncated download is served as if it were whole. For a dataset read repeatedly in training or CI, the copy should be verified. **S–M**

- **State today.** `_remote.py` resolves URLs and documents the `simplecache::` chain; `grep -n "sha\|hash\|checksum" src/python/meshioplusplus/_remote.py` finds nothing. The dataset manifests ([datasets](../datasets.md)) already carry file hashes.
- **Steps.**
  - **12.5.1 A cache layer.** `read(url, cache=dir)` stores the download under `<dir>/<sha256 of the bytes>` with a sidecar of the URL, `ETag`, `Last-Modified` and size, and revalidates with a conditional request.
  - **12.5.2 Verify against a manifest.** When the URL belongs to a dataset manifest entry, compare the SHA-256 and raise a named error on a mismatch instead of reading.
  - **12.5.3 Tests.** A local HTTP server fixture (`http.server` in a thread): a changed body is refetched, a truncated body is rejected, an unchanged one is served from the cache with no body transferred.
- **Done when.** `pytest tests/python/test_remote_input.py -k cache` passes the three cases without network access, and [provenance](../provenance.md) records the hash of a remotely read file.

---

[← Back to Roadmap overview](../roadmap.md)
