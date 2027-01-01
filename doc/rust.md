# Rust

meshio++ ships a Rust workspace under [`bindings/rust/`](https://github.com/loumalouomega/meshioplusplus/tree/master/bindings/rust) layered on the [C API](/c_api), consisting of two MIT-licensed crates: `meshioplusplus-sys` (raw FFI bindings generated with `bindgen` from `meshioplusplus.h`) and `meshioplusplus` (safe, idiomatic Rust wrappers).

```rust
use meshioplusplus::{ops, read, write, Result};

fn main() -> Result<()> {
    let mesh = read("bracket.msh", None)?;
    let surface = ops::extract_surface(&mesh, true)?;
    write("bracket_surface.vtu", &surface, None)?;
    Ok(())
}
```

## Building and installing

By default, `meshioplusplus-sys` links against an **installed** C library (`libmeshioplusplus`); no C++ is compiled during `cargo build`:

A [release archive](./download.md#c-library-for-the-language-bindings) has the C library ready for four platforms, without HDF5, netCDF and threads (`MESHIOPLUSPLUS_DIR` names its folder). To build it:

```sh
./build/configure.sh --c-api --build
cmake --install build/cpp-release --prefix /opt/meshioplusplus
```

`meshioplusplus-sys`'s `build.rs` locates the headers and library in this order:

1. `MESHIOPLUSPLUS_DIR` or `MESHIOPLUSPLUS_HOME` pointing at the CMake install prefix (`<prefix>/include/meshioplusplus/meshioplusplus.h` and `<prefix>/lib`).
2. `pkg-config` (`meshioplusplus.pc`, installed under `<prefix>/lib/pkgconfig`).
3. If neither is found, `build.rs` panics with a message naming the `build/configure.sh --c-api --build` and `cmake --install` commands.

At runtime, ensure the dynamic loader can find `libmeshioplusplus` (for example `LD_LIBRARY_PATH=/opt/meshioplusplus/lib` on Linux, `DYLD_LIBRARY_PATH` on macOS, or `PATH` on Windows):

```sh
MESHIOPLUSPLUS_DIR=/opt/meshioplusplus \
LD_LIBRARY_PATH=/opt/meshioplusplus/lib \
cargo test --manifest-path bindings/rust/Cargo.toml
```

`bindgen` requires `libclang` (`libclang-dev` on Debian/Ubuntu, Xcode Command Line Tools on macOS, or LLVM on Windows). On Windows, `build.rs` passes `-DMIO_SHARED` to `bindgen` automatically so `MIO_API` expands to `__declspec(dllimport)`.

### Crate features

- `arrow` — exchanges arrays with [arrow-rs](https://github.com/apache/arrow-rs) (`arrow-array` 60) through the [Arrow C Data Interface](/interop#arrow-c-data): `Mesh::points_arrow`, `cell_block_arrow`, `point_data_arrow`, `cell_data_arrow` and the `RecordBatch`es `point_data_batch` and `cell_data_batch` copy nothing and may outlive the mesh; `add_point_data_arrow` and `append_cell_data_arrow` copy.
- `ndarray` — enables zero-copy `ndarray::ArrayView2` accessors (`Mesh::points_array`, `Mesh::cell_block_array`) on `meshioplusplus`.
- `vendored` — builds `libmeshioplusplus` from the repository tree with the `cmake` crate (C API only, with optional HDF5, netCDF, and OpenCASCADE disabled).

## Array layout and 0-based indexing

Rust slices and `ndarray` arrays are **row-major** and **0-based**, matching the C API directly with no transposition or index shifting:

- `Mesh::points_f64(&self)` returns a flat `&[f64]` of length `num_points * point_dim` (row `i`, coordinate `d` at `i * dim + d`); with `--features ndarray`, `Mesh::points_array(&self)` returns `ArrayView2<'_, f64>` of shape `(num_points, point_dim)`.
- `Mesh::cell_block_conn_i64(&self, block)` returns a flat `&[i64]` of length `num_cells * nodes_per_cell` with 0-based point indices; `Mesh::cell_block_array(&self, block)` returns `ArrayView2<'_, i64>`.
- `Mesh::point_data(&self, name)` and `Mesh::cell_data(&self, name, block)` return an `ArrayRef<'_>` carrying the C dtype, shape, and typed zero-copy slice accessors (`as_f64`, `as_f32`, `as_i64`, `as_i32`, `as_u8`, etc.).

## The borrow window

The C API guarantees that pointers returned by `mio_mesh_get_*` stay valid until the next **mutating** `mio_mesh_*` call on that mesh, or until the mesh is freed; read-only getters never invalidate them. In Rust, this contract is enforced at **compile time** by the borrow checker:

```rust
let mut mesh = Mesh::new()?;
mesh.set_points_f64(&[0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0], 3)?;

{
    let pts: &[f64] = mesh.points_f64()?; // borrows `&mesh`
    assert_eq!(pts[3], 1.0);
} // borrow ends here

mesh.set_field_string("note", "ok")?; // takes `&mut mesh`
```

Holding a borrowed slice or `ArrayRef<'_>` across any `&mut self` call is a compile error rather than a dangling pointer at runtime.

## Memory management

Every owning handle (`Mesh`, `ReadMetadata`, `FormatInfo`, `SurfaceQuery`, `XdmfSeriesWriter`, `ExodusSeriesWriter`, `Sequence`, `ProvenanceScope`) wraps its opaque C pointer and releases it automatically in `Drop`. Option structs (`ReadOptions`, `WriteOptions`, and operation option builders) are always initialized through the C API's `*_opts_init` functions so reserved ABI tails stay zeroed.

`read_with_info(path, format, options)` returns the format's side channel as a `FormatInfo`, which `write_with_info` writes back. Its `exodus()` copies an Exodus file's information and QA records and its assemblies into an `ExodusInfo`; the accessors of the other formats are reached through `sys`. `read_cad(path, format, &CadReadOptions)` is the same with the STEP and IGES options (`deflection`, `angular_deflection`, `heal`, `sew_tolerance`, and `geometry`, a `CadGeometry`: `Auto`, `Brep` or `Tessellated`, [the triangles an AP242 file stores](formats/step.md#ap242-triangles)).

## Error handling

Fallible functions return `meshioplusplus::Result<T>`, where `Error` carries both the numeric `mio_status` code and the thread-local diagnostic message from `mio_last_error()` (implementing `std::fmt::Display` and `std::error::Error`):

```rust
let err = meshioplusplus::read("/nonexistent.vtu", None).unwrap_err();
eprintln!("{err}"); // includes status code and mio_last_error() detail
```

## Named regions, series, and queries

- **Regions:** `Mesh::add_region`, `Mesh::regions`, and `Mesh::remove_region` wrap point, cell, and side regions with their dimension, tag, and 0-based entries.
- **Selective reads and metadata:** `ReadMetadata::open` inspects counts, bounds, and arrays without loading coordinates; `ReadOptions` and `WriteOptions` configure binary encoding, compression, time steps, and selective array/block reads via `read_ex` and `write_ex`. `write_gltf` takes `GltfOptions`, the options of the [glTF export](formats/gltf.md).
- **One mesh in slices:** `BlockWriterBuilder` declares the points, blocks and arrays (`cell_block::<i64>`, `point_data::<f64>`, ...) and `open()` gives a `BlockWriter`, whose `write_*` methods check each slice against the declared type and row length ([streaming writer](./streaming_writer.md)). Dropping an unfinished writer removes the file.
- **Transient series:** `XdmfSeriesWriter` and `ExodusSeriesWriter` write fixed-grid time series (`write_points_cells`, `write_data`, `finalize`), and `Sequence::open` reads multi-file or multi-step sequences.
- **Spatial queries:** `SurfaceQuery::new` builds a reusable BVH over a triangulated surface for `closest_points` and `cast_rays`.
- **Operations:** the `meshioplusplus::ops` module wraps core mesh generation and operations (`grid`, `stats`, `extract_surface`, `attach_quality`, `clean`, `merge`, `diff`, `refine`, `reorder`, `partition`, `clip`, `slice`, `split`, `mesh_operator`, `geodesic_distance`, `intrinsic_delaunay`, [`diagnose`](./diagnose.md), the repair operations [`split_non_manifold`](./split_non_manifold.md), [`fill_holes`](./fill_holes.md), [`fix_cell_orientation`](./fix_cell_orientation.md), [`stitch`](./stitch.md), [`remove_degenerate_faces`](./remove_degenerate_faces.md), [`resolve_self_intersections`](./resolve_self_intersections.md), [`wrap`](./wrap.md), [`repair_ladder`](./repair.md#the-repair-ladder) (each with a closure that sets the options, returning the mesh and the report as JSON text), `clean_ex`, `segment`, `fit_primitives`, [`recognize_holes`](./recognize_holes.md)). See [intrinsic Delaunay](./intrinsic_delaunay.md) for the option these operators take. `multiscale_graph` (in `meshioplusplus::graph`) returns a mesh's [multiscale graph](./proximity_graphs.md#a-mesh-s-whole-hierarchy-multiscale-graph), whose arrays `ints(level, name)` and `reals(level, name)` lend with their shape.

## Documented gaps and raw FFI escape hatch

`meshioplusplus-sys` exposes the **entire** `mio_*` C API (`allowlist_function("mio_.*")`, `allowlist_type("mio_.*")`, `allowlist_var("MIO_.*")`, plus `pub const fn version_at_least` for the `MIO_VERSION_AT_LEAST` macro). Any C API function not yet given a high-level wrapper in `meshioplusplus` can be called directly through `meshioplusplus::sys::*`.

`tests/python/test_binding_parity.py` parses `bindings/c/include/meshioplusplus/meshioplusplus.h` and checks that every `MIO_API` `mio_*` function is either wrapped or explicitly recorded in `tests/python/binding_parity_exemptions.json` across Julia, R, and Rust.

## Tests

With the C API installed into `<prefix>`:

```sh
export MESHIOPLUSPLUS_DIR=<prefix>
export LD_LIBRARY_PATH=<prefix>/lib
cargo test --manifest-path bindings/rust/Cargo.toml
cargo test --manifest-path bindings/rust/Cargo.toml --features ndarray,arrow
cargo run --manifest-path bindings/rust/Cargo.toml --example basic
```

## Math on meshes

The operations of [metric from an error](/error_metric), [vortex criteria](/vortex_criteria), [vector field topology](/vector_field_topology), [exterior calculus](/dec_operators), [mortar interfaces](/mortar_interface) and [modal decomposition](/modal_decomposition); each page has the options, the report and the arrays written. `estimate_error` takes the method `spr` ([patch recovery](/error#patch-recovery-spr)).

Options are structs with a `Default`: `ops::vortex_criteria(&mesh, &ops::VortexCriteriaOptions { velocity: "U", ..Default::default() })?` returns the mesh and the report. `ops::error_metric`, `ops::vector_field_topology`, `ops::helmholtz_hodge`, `ops::mortar_interface` follow it, `Sequence::pod` and `Sequence::dmd` take `SequencePodOptions` and `SequenceDmdOptions`, and `ops::dec_operators(&mesh, "cotan", false)?` returns `DecOperators` (`edges`, `faces`, `derivatives`, `stars`).

## Curved cells, sweeps and clean-up

The operations of [curved cells](/untangle_curved), [sweeps along a rail and lofts](/sweep_path), [swept hexahedra](/sweep_hex), [quad clean-up](/clean_quads) and [pillowing](/pillow_hex); each page has the options, the report and the arrays written.

Options are structs with a `Default`, and each call returns the mesh, the report and the warnings:

```rust
let (solid, report, warnings) = ops::sweep_hex(&skin, &ops::SweepHexOptions { record_layers: true, ..Default::default() })?;
let (pipe, _, _) = ops::sweep_path(&profile, &ops::SweepPathOptions { rail: Some(&rail), closed: true, ..Default::default() })?;
let (duct, _, _) = ops::loft(&[&a, &b], &ops::LoftOptions::default())?;
```

`ops::check_curved_jacobian`, `ops::untangle_curved` (`frozen: &[bool]`, one entry per point), `ops::clean_quads` and `ops::pillow_hex` follow the first. A rail that is not a mesh goes in `rail_points`, three numbers a point.

## 3D Tiles

`tile` writes a surface, or a volume's skin, as an [OGC 3D Tiles](/tile) directory: a level-of-detail pyramid that viewers stream. It returns a report, not a mesh.

```rust
let options = ops::TileOptions { scale: 0.001, arrays: &["pressure"], ..Default::default() };
let (report, warnings) = ops::tile(&mesh, "wing_tiles", &options)?;
```

`compression: ops::GltfCompression::Meshopt` compresses the tiles.

## Reconstruction, deformation and UV methods

[As-rigid-as-possible deformation](/deform_arap), [cage deformation](/deform_cage), the screened Poisson and ball-pivoting methods of [surface reconstruction](/reconstruct_surface) and the `slim` and `skyline` options of [UV parameterization](/parameterize); each page has the options and the report.

```rust
let options = ops::DeformArapOptions { handle_points: &ids, handle_positions: &xyz, fixed_region: "clamp", ..Default::default() };
let (bent, report) = ops::deform_arap(&mesh, &options)?;
let (carried, report) = ops::deform_cage(&mesh, &cage, &moved, ops::CageCoordinates::Green)?;
```

`mio_reconstruct_surface` and `mio_parameterize` are reached through [`meshioplusplus-sys`](#documented-gaps-and-raw-ffi-escape-hatch), whose option structs carry the new methods.

## Embedded MCP server

```rust
use meshioplusplus::{McpOptions, McpServer};

let mut server = McpServer::new(&McpOptions { root: Some("work"), ..Default::default() })?;
server.add_tool("residual", "The residual of the last step.", "", |_arguments| {
    Ok(r#"{"residual": 1e-6}"#.to_string())
})?;
if let Some(reply) = server.handle(message)? {
    send(&reply);
}
```

`serve_stdio` runs the loop over standard input and output instead.

See [embedding the server](mcp.md#embedding-the-server) for the tools it offers, the sandbox and the rules for a tool of your own.
