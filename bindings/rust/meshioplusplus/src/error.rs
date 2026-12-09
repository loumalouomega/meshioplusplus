//! Error handling and C string helpers over `mio_status` and `mio_last_error()`.

use std::ffi::{CStr, CString};
use std::fmt;
use std::os::raw::c_char;
use std::ptr::NonNull;

use meshioplusplus_sys as sys;

/// Error returned by fallible `meshioplusplus` calls.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Error {
    /// Underlying `mio_status` code (e.g. `MIO_ERR_IO`, `MIO_ERR_INVALID_ARG`).
    pub status: i32,
    /// Message retrieved from the thread-local `mio_last_error()`.
    pub message: String,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.message.is_empty() {
            write!(f, "meshio++ error (status {})", self.status)
        } else {
            write!(f, "{}", self.message)
        }
    }
}

impl std::error::Error for Error {}

/// Result alias for `meshioplusplus` operations.
pub type Result<T> = std::result::Result<T, Error>;

/// Read the thread-local last error message from `libmeshioplusplus`.
pub fn last_error() -> String {
    unsafe {
        let p = sys::mio_last_error();
        if p.is_null() {
            String::new()
        } else {
            CStr::from_ptr(p).to_string_lossy().into_owned()
        }
    }
}

pub(crate) fn err_from_status(status: sys::mio_status) -> Error {
    Error {
        status: status.0 as i32,
        message: last_error(),
    }
}

pub(crate) fn check_status(status: sys::mio_status) -> Result<()> {
    if status == sys::mio_status::MIO_OK {
        Ok(())
    } else {
        Err(err_from_status(status))
    }
}

pub(crate) fn check_ptr<T>(ptr: *mut T) -> Result<NonNull<T>> {
    NonNull::new(ptr).ok_or_else(|| Error {
        status: sys::mio_status::MIO_ERR_INTERNAL.0 as i32,
        message: last_error(),
    })
}

pub(crate) fn check_nonneg(val: i64) -> Result<usize> {
    if val < 0 {
        Err(Error {
            status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
            message: last_error(),
        })
    } else {
        Ok(val as usize)
    }
}

pub(crate) fn to_cstring(s: &str) -> Result<CString> {
    CString::new(s).map_err(|_| Error {
        status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
        message: format!("string contains an interior NUL byte: {s:?}"),
    })
}

pub(crate) fn opt_cstring(s: Option<&str>) -> Result<Option<CString>> {
    match s {
        Some(v) if !v.is_empty() => Ok(Some(to_cstring(v)?)),
        _ => Ok(None),
    }
}

pub(crate) fn opt_ptr(c: &Option<CString>) -> *const c_char {
    c.as_ref().map_or(std::ptr::null(), |s| s.as_ptr())
}

/// Call a C string getter that follows the `snprintf` convention:
/// returns the full length (excluding NUL) or `-1` on error.
pub(crate) fn read_c_string<F>(mut f: F) -> Result<String>
where
    F: FnMut(*mut c_char, i64) -> i64,
{
    let len = f(std::ptr::null_mut(), 0);
    if len < 0 {
        return Err(Error {
            status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
            message: last_error(),
        });
    }
    let len_usize = len as usize;
    let mut buf = vec![0u8; len_usize + 1];
    let written = f(buf.as_mut_ptr() as *mut c_char, (len_usize + 1) as i64);
    if written < 0 {
        return Err(Error {
            status: sys::mio_status::MIO_ERR_INTERNAL.0 as i32,
            message: last_error(),
        });
    }
    buf.truncate(len_usize);
    Ok(String::from_utf8_lossy(&buf).into_owned())
}
