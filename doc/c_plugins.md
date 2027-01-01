# Writing a provider plugin

A provider plugin is a shared library that gives meshio++ a backend it was not built with: a tetrahedral mesher, a quad remesher, a remesher, a graph partitioner, a surface boolean, a coordinate transformation or the OpenVDB format. The native CLI, the C API library and Python load it at run time, on Linux, macOS and Windows.

The contract is one C99 header, [`meshioplusplus/plugin_api.h`](https://github.com/loumalouomega/meshioplusplus/blob/master/src/cpp/include/meshioplusplus/plugin_api.h), which the C API and the C++ API install. Only C types cross the boundary, so a plugin can be written in C, C++, Rust, Fortran or anything else that makes a shared library, with any compiler and C++ runtime; it does not link meshio++, and one built for this contract keeps working with later releases.

This page is for authors of plugins. [Using plugins](./cli.md#provider-plugins) is in the CLI's page, a new *format* written in Python is [another mechanism](./extending.md), and the reasons behind the design are in [its plan](./c_abi_plugins_plan.md).

## A complete plugin in C

A graph partitioner that cuts the cells into stripes, in the order they are in the file:

```c
/* stripes.c */
#include "meshioplusplus/plugin_api.h"

static int32_t stripes(void* user_data, const mio_plugin_graph_request* request, int64_t* parts,
                       char* error, size_t error_size) {
    (void)user_data;
    if (request->weights != NULL)
        return mio_plugin_set_error(error, error_size, MIO_PLUGIN_ERR_UNSUPPORTED,
                                    "stripes: weights are not taken into account");
    for (int64_t i = 0; i < request->num_vertices; ++i)
        parts[i] = i * request->num_parts / request->num_vertices;
    return MIO_PLUGIN_OK;
}

MIO_PLUGIN_EXPORT int32_t mio_plugin_init_v1(const mio_plugin_host* host, char* error,
                                             size_t error_size) {
    (void)error;
    (void)error_size;
    mio_plugin_graph_partitioner provider = {0};
    provider.struct_size = sizeof(provider);
    provider.name = "stripes";
    provider.version = "1.0";
    provider.partition = stripes;
    return host->register_graph_partitioner(&provider);
}
```

The file name must start with `meshioplusplus_plugin_` for a directory search to find it:

```bash
cc -std=c99 -shared -fPIC -I<prefix>/include stripes.c -o plugins/meshioplusplus_plugin_stripes.so
export MESHIOPLUSPLUS_PLUGIN_PATH=$PWD/plugins
meshioplusplus partition mesh.vtu parts.vtu --labels-only -n 4 --method stripes
python -c "import meshioplusplus as m; m.partition(m.read('mesh.vtu'), 4, method='stripes')"
```

On Windows it is `cl /LD /I<prefix>\include stripes.c /Fe:plugins\meshioplusplus_plugin_stripes.dll`, with either C runtime (`/MT` or `/MD`), and on macOS the suffix is `.dylib`.

## The rules

1. **Nothing is thrown.** No C++ exception, unwinding panic or `longjmp` may leave a callback. One that fails returns a status and writes a message; `mio_plugin_set_error` does both. The host raises the exception the status stands for, with that message:

   | Status | C++ | Python |
   | --- | --- | --- |
   | `MIO_PLUGIN_ERR_READ` | `ReadError` | `ReadError` |
   | `MIO_PLUGIN_ERR_WRITE` | `WriteError` | `WriteError` |
   | `MIO_PLUGIN_ERR_INVALID_ARG` | `std::invalid_argument` | `ValueError` |
   | `MIO_PLUGIN_ERR_UNSUPPORTED` | `Unsupported` | `NotImplementedError`, or the operation's Python implementation where it has one |
   | any other | `std::runtime_error` | `RuntimeError` |

2. **Requests are borrowed.** What a request points to is the host's, for the duration of the call.
3. **Results are allocated with `host->alloc`**, and the host frees them whether the call succeeded or not. It zeroes the result first, so an early return leaks nothing. Never put memory in a result that `host->alloc` did not return.
4. **Providers stay.** The host copies the provider's struct, name and version; the functions and `user_data` must live until the process ends, as a plugin is never unloaded.
5. **Threads.** A callback can be called from any thread, and from several at once.
6. **Indices** are 0-based and arrays row-major and contiguous.
7. **Sizes.** Every struct starts with its own `struct_size`. Later releases append fields, so set it, read a field added after the first version only when `MIO_PLUGIN_HAS(ptr, field)` says it is there, and step through an array of structs in a mesh with `MIO_PLUGIN_AT`.

The host checks every result before it uses it: point indices, part numbers, array shapes and region entries. A result that names what it does not have is an error, not a crash.

A plugin never replaces a provider that is already there. For the kinds of which there is one (boolean, coordinates, remesher, OpenVDB) the first one stays; for the named ones (tetrahedral meshers, quad remeshers, graph partitioners) the first of a name does.

## The kinds

| Register with | Used by | Callback |
| --- | --- | --- |
| `register_tet_mesher` | [`tetrahedralize`](./tetrahedralize.md), `backend="<name>"` | `mesh_region`: one closed region's triangles in, tetrahedra out |
| `register_quad_remesher` | [`remesh_quads`](./remesh_quads.md), by name | `remesh`: triangles in, quads (and triangles) out |
| `register_graph_partitioner` | [`partition`](./partition.md), `method="<name>"` | `partition`: a graph in compressed rows in, a part per vertex out |
| `register_boolean` | [`mesh_boolean`](./mesh_boolean.md) | `compute`: two closed surfaces in, one out |
| `register_crs` | [`convert_coordinates`](./coordinates.md) with `system="crs"` | `transform`: points moved in place between two `EPSG:<code>` systems |
| `register_remesher` | [`adapt`, `discretize_levelset`, `mesh_domain`, `move`](./mmg.md) | one callback each; `NULL` for one it does not do |
| `register_openvdb` | [`.vdb` files](./formats/openvdb.md) | `read` and `write` |
| `register_viewer` | the native CLI's [`view` and `screenshot`](./viewer.md#from-the-native-cli), `--backend <name>` | `view`: shows a mesh until its window is closed; `screenshot`: draws a PNG file, or `NULL` |

`tetrahedralize`'s `backend="auto"` uses the mesher whose `is_default` is set, when no other holds that slot. A mesher that fits its own boundary, rather than keeping the triangles it is given, sets `keeps_boundary` to 0.

The remesher, the OpenVDB format and the viewer exchange whole meshes, as `mio_plugin_mesh`: points, one block per cell type, data arrays of any of the ten numeric types, and regions. Blocks of polygons and polyhedra with different numbers of nodes do not cross; the host refuses them by name, except for a viewer, which gets them as triangles and tetrahedra.

The CAD kernel is not among the kinds, because its interface hands over B-rep models that are C++ objects. The OpenCASCADE plugin keeps [the C++ contract](./cpp_api.md#providers-and-plugins), and must match its host.

## The same plugin in Rust

`rustc --crate-type cdylib` (or a `cdylib` crate) makes a plugin. This one declares the structs it uses by hand; `bindgen` on `plugin_api.h` makes them all. A panic must not leave the callback, so its body runs in `catch_unwind`.

```rust
// stripes.rs
use std::ffi::{c_char, c_void};

#[repr(C)]
pub struct GraphRequest {
    struct_size: usize,
    num_vertices: i64,
    row_offsets: *const i64,
    neighbours: *const i64,
    weights: *const i64,
    num_parts: i32,
    mode: i32,
    imbalance: f64,
    seed: i32,
    reserved: i32,
}

type Partition =
    unsafe extern "C" fn(*mut c_void, *const GraphRequest, *mut i64, *mut c_char, usize) -> i32;

#[repr(C)]
pub struct GraphPartitioner {
    struct_size: usize,
    name: *const c_char,
    version: *const c_char,
    user_data: *mut c_void,
    partition: Partition,
}

#[repr(C)]
pub struct Host {
    struct_size: usize,
    api_version: i32,
    reserved: i32,
    host_version: *const c_char,
    alloc: unsafe extern "C" fn(usize) -> *mut c_void,
    free: unsafe extern "C" fn(*mut c_void),
    log: unsafe extern "C" fn(i32, *const c_char),
    register_tet_mesher: *const c_void,
    register_quad_remesher: *const c_void,
    register_graph_partitioner: unsafe extern "C" fn(*const GraphPartitioner) -> i32,
}

const OK: i32 = 0;
const UNSUPPORTED: i32 = 5;
const INTERNAL: i32 = 6;

unsafe fn fail(status: i32, message: &str, error: *mut c_char, size: usize) -> i32 {
    if !error.is_null() && size > 0 {
        let count = message.len().min(size - 1);
        std::ptr::copy_nonoverlapping(message.as_ptr() as *const c_char, error, count);
        *error.add(count) = 0;
    }
    status
}

fn stripes(parts: &mut [i64], num_parts: i64) {
    let count = parts.len() as i64;
    for (i, part) in parts.iter_mut().enumerate() {
        *part = i as i64 * num_parts / count;
    }
}

unsafe extern "C" fn partition(
    _user: *mut c_void,
    request: *const GraphRequest,
    parts: *mut i64,
    error: *mut c_char,
    size: usize,
) -> i32 {
    let request = &*request;
    if !request.weights.is_null() {
        return fail(UNSUPPORTED, "rust-stripes: no weights", error, size);
    }
    let parts = std::slice::from_raw_parts_mut(parts, request.num_vertices as usize);
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        stripes(parts, request.num_parts as i64)
    }));
    match result {
        Ok(()) => OK,
        Err(_) => fail(INTERNAL, "rust-stripes: panicked", error, size),
    }
}

/// # Safety
/// Called by meshio++ with a valid host table.
#[no_mangle]
pub unsafe extern "C" fn mio_plugin_init_v1(
    host: *const Host,
    _error: *mut c_char,
    _size: usize,
) -> i32 {
    let provider = GraphPartitioner {
        struct_size: std::mem::size_of::<GraphPartitioner>(),
        name: b"rust-stripes\0".as_ptr() as *const c_char,
        version: b"1.0\0".as_ptr() as *const c_char,
        user_data: std::ptr::null_mut(),
        partition,
    };
    ((*host).register_graph_partitioner)(&provider)
}
```

```bash
rustc --edition 2021 --crate-type cdylib -O stripes.rs -o plugins/meshioplusplus_plugin_rust.so
```

Both plugins of this page are compiled, loaded and called by `tests/python/test_c_plugins.py`.

## Dependencies of a plugin

A plugin's own libraries are found as any shared library's are: next to it when it has an `$ORIGIN` (`@loader_path`) run path, or on the system's search path. One process has one library of each name: when two plugins bring *different builds* of a library under the same name, such as Scotch with 32-bit and with 64-bit integers, the second plugin gets the first one's. Link such a library statically with hidden symbols, or rename it.

Export the entry point alone (`-fvisibility=hidden`, or a version script): with everything else hidden, neither the host's symbols nor another plugin's can take the place of the plugin's own.

## The plugins of this repository

`-DMESHIOPLUSPLUS_BUILD_PLUGINS=ON` builds one plugin for each library that is found: Netgen, MMG, METIS, Scotch, PROJ, Manifold and OpenVDB (`METIS_ROOT`, `PROJ_ROOT` and so on name where), Polyscope when its submodule is checked out, and OpenCASCADE on the C++ contract. They are the providers of a monolithic build and of the add-on wheels behind `src/cpp/providers/c_plugin.cpp`, which turns a C++ provider into a C one, and they carry the few parts of the core they use.
