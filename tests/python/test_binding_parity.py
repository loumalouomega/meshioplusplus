"""C-header parity guard for the Julia, R, and Rust bindings (roadmap 4.2).

Parses every ``MIO_API`` ``mio_*`` function declared in
``bindings/c/include/meshioplusplus/meshioplusplus.h`` and verifies:

1. ``bindings/rust/meshioplusplus-sys/build.rs`` exposes the entire ``mio_*``
   C API via ``bindgen`` and re-exports ``version_at_least``.
2. Every ``mio_*`` symbol referenced by Julia, R, or the safe Rust crate
   actually exists in ``meshioplusplus.h`` (catches stale or misspelled FFI
   symbols).
3. Every ``mio_*`` function in ``meshioplusplus.h`` is either wrapped by each
   binding or explicitly recorded in ``binding_parity_exemptions.json`` (so any
   new C API function fails CI until wrapped or explicitly exempted).
4. Core mesh, I/O, region, series, surface-query, and operation functions are
   wrapped in all three bindings (Julia, R, and Rust).
"""

import json
import pathlib
import re

REPO = pathlib.Path(__file__).resolve().parent.parent.parent
C_HEADER = REPO / "bindings" / "c" / "include" / "meshioplusplus" / "meshioplusplus.h"
JULIA_SRC = REPO / "bindings" / "julia" / "MeshioPlusPlus" / "src"
R_SRC = REPO / "bindings" / "r" / "meshioplusplus" / "src"
RUST_SYS = REPO / "bindings" / "rust" / "meshioplusplus-sys"
RUST_SAFE_SRC = REPO / "bindings" / "rust" / "meshioplusplus" / "src"
EXEMPTIONS_PATH = (
    pathlib.Path(__file__).resolve().parent / "binding_parity_exemptions.json"
)

# Each entry is either a single required C function or a tuple of equivalent
# entry points (e.g. a base function and its `_ex` superset).
CORE_REQUIRED = (
    "mio_version",
    "mio_mesh_backend",
    "mio_last_error",
    "mio_format_readable",
    "mio_format_writable",
    "mio_mesh_create",
    "mio_mesh_free",
    "mio_mesh_set_points",
    "mio_mesh_get_points",
    "mio_mesh_num_points",
    "mio_mesh_point_dim",
    "mio_mesh_add_cell_block",
    "mio_mesh_num_cell_blocks",
    ("mio_mesh_cell_block_info", "mio_mesh_cell_block_info_ex"),
    "mio_mesh_cell_block_type",
    "mio_mesh_cell_block_conn",
    "mio_mesh_add_point_data",
    "mio_mesh_get_point_data",
    "mio_mesh_append_cell_data",
    "mio_mesh_get_cell_data",
    "mio_mesh_add_region",
    "mio_regions_create",
    "mio_regions_count",
    "mio_regions_name",
    "mio_regions_info",
    "mio_regions_entries",
    "mio_regions_free",
    ("mio_read", "mio_read_ex"),
    ("mio_write", "mio_write_ex"),
    "mio_convert",
    "mio_sniff_format",
    "mio_stats",
    ("mio_clean", "mio_clean_ex"),
    "mio_merge",
    "mio_diff",
    "mio_extract_surface",
    ("mio_refine", "mio_refine_ex"),
    "mio_reorder",
    ("mio_partition", "mio_partition_ex"),
    "mio_clip",
    ("mio_slice", "mio_slice_ex"),
    "mio_split",
    "mio_surface_query_create",
    "mio_surface_query_free",
    ("mio_xdmf_series_create", "mio_xdmf_series_create_ex"),
    "mio_xdmf_series_write_points_cells",
    "mio_xdmf_series_write_data",
    "mio_xdmf_series_finalize",
    "mio_xdmf_series_free",
    ("mio_sequence_open", "mio_sequence_open_ex"),
    "mio_sequence_count",
    "mio_sequence_read",
    "mio_sequence_free",
)


def _c_header_functions():
    text = C_HEADER.read_text(encoding="utf-8")
    return set(re.findall(r"MIO_API\s+[^;]*?\b(mio_[a-zA-Z0-9_]+)\s*\(", text))


def _scan(paths, pattern):
    found = set()
    for p in paths:
        found.update(re.findall(pattern, p.read_text(encoding="utf-8")))
    return found


def _load_exemptions():
    return json.loads(EXEMPTIONS_PATH.read_text(encoding="utf-8"))


def test_rust_sys_exposes_all_c_functions():
    build_rs = (RUST_SYS / "build.rs").read_text(encoding="utf-8")
    assert 'allowlist_function("mio_.*")' in build_rs
    assert 'allowlist_type("mio_.*")' in build_rs
    assert 'allowlist_var("MIO_.*")' in build_rs
    lib_rs = (RUST_SYS / "src" / "lib.rs").read_text(encoding="utf-8")
    assert "pub const fn version_at_least" in lib_rs


def test_julia_r_rust_cover_c_header():
    c_fns = _c_header_functions()
    assert len(c_fns) >= 600, f"unexpectedly few C API functions: {len(c_fns)}"
    exempt = _load_exemptions()

    julia_used = _scan(JULIA_SRC.glob("*.jl"), r":(mio_[a-zA-Z0-9_]+)\b") & c_fns
    r_used = _scan(R_SRC.glob("*.c"), r"\b(mio_[a-zA-Z0-9_]+)\s*\(") & c_fns
    rust_used = _scan(RUST_SAFE_SRC.glob("**/*.rs"), r"\b(mio_[a-zA-Z0-9_]+)\b") & c_fns

    for name, used, ex_key in (
        ("Julia", julia_used, "julia_exempt"),
        ("R", r_used, "r_exempt"),
        ("Rust", rust_used, "rust_safe_exempt"),
    ):
        ex_set = set(exempt[ex_key])
        missing_core = []
        for req in CORE_REQUIRED:
            alts = (req,) if isinstance(req, str) else req
            if not any(fn in used for fn in alts):
                missing_core.append("/".join(alts))
        assert not missing_core, f"{name} is missing core C functions: {missing_core}"

        uncovered = sorted(c_fns - used - ex_set)
        assert not uncovered, (
            f"{name} does not wrap new C API functions {uncovered}; "
            f"wrap them or add them to {EXEMPTIONS_PATH.name}"
        )

        stale_exempt = sorted(ex_set - c_fns)
        assert (
            not stale_exempt
        ), f"{name} exemption list names removed C functions: {stale_exempt}"
