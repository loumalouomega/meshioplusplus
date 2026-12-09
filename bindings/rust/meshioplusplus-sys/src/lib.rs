//! Raw FFI bindings to the meshio++ C99 API (`libmeshioplusplus`).
//!
//! Prefer the safe [`meshioplusplus`](https://crates.io/crates/meshioplusplus) crate
//! unless you need direct access to the C ABI.

#![allow(non_upper_case_globals)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]
#![allow(dead_code)]
#![allow(clippy::all)]

include!(concat!(env!("OUT_DIR"), "/bindings.rs"));

/// Rust equivalent of the C function-like macro `MIO_VERSION_AT_LEAST(maj, min, pat)`
/// (which `bindgen` skips).
pub const fn version_at_least(major: u32, minor: u32, patch: u32) -> bool {
    (MIO_VERSION_MAJOR > major)
        || (MIO_VERSION_MAJOR == major && MIO_VERSION_MINOR > minor)
        || (MIO_VERSION_MAJOR == major
            && MIO_VERSION_MINOR == minor
            && MIO_VERSION_PATCH >= patch)
}
