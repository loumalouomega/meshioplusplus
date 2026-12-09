//! Provenance scope guard and annotation helpers.

use meshioplusplus_sys as sys;

use crate::error::{check_status, opt_cstring, opt_ptr, to_cstring, Result};

/// RAII guard for a meshio++ provenance scope (`mio_provenance_scope_begin` / `_end`).
pub struct ProvenanceScope {
    _private: (),
}

impl ProvenanceScope {
    /// Begin a provenance scope with `mode` (`0` = off, `1` = minimal, `2` = full).
    pub fn begin(mode: i32) -> Result<Self> {
        check_status(unsafe { sys::mio_provenance_scope_begin(mode) })?;
        Ok(Self { _private: () })
    }
}

impl Drop for ProvenanceScope {
    fn drop(&mut self) {
        unsafe { sys::mio_provenance_scope_end() };
    }
}

/// Record a provenance note in the active scope.
pub fn note(category: &str, detail: &str) -> Result<()> {
    let ccat = to_cstring(category)?;
    let cdet = to_cstring(detail)?;
    unsafe { sys::mio_provenance_note(ccat.as_ptr(), cdet.as_ptr()) };
    Ok(())
}

/// Record source file metadata in the active provenance scope.
pub fn set_source(path: &str, format: Option<&str>) -> Result<()> {
    let cpath = to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    unsafe { sys::mio_provenance_set_source(cpath.as_ptr(), opt_ptr(&cfmt)) };
    Ok(())
}

/// Record target format metadata in the active provenance scope.
pub fn set_target(
    format: &str,
    encoding: Option<&str>,
    codec: Option<&str>,
    float_format: Option<&str>,
) -> Result<()> {
    let cfmt = to_cstring(format)?;
    let cenc = opt_cstring(encoding)?;
    let ccod = opt_cstring(codec)?;
    let cflt = opt_cstring(float_format)?;
    unsafe {
        sys::mio_provenance_set_target(
            cfmt.as_ptr(),
            opt_ptr(&cenc),
            opt_ptr(&ccod),
            opt_ptr(&cflt),
        );
    }
    Ok(())
}
