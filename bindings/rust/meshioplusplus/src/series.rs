//! Multi-step sequence reader and XDMF / Exodus time-series writers.

use std::path::Path;
use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{
    check_nonneg, check_ptr, check_status, opt_cstring, opt_ptr, read_c_string, to_cstring, Result,
};
use crate::io::WriteOptions;
use crate::mesh::Mesh;

/// Owned multi-step mesh sequence handle (`*mut mio_sequence`).
pub struct Sequence {
    ptr: NonNull<sys::mio_sequence>,
}

unsafe impl Send for Sequence {}

impl Drop for Sequence {
    fn drop(&mut self) {
        unsafe { sys::mio_sequence_free(self.ptr.as_ptr()) };
    }
}

impl Sequence {
    /// Open a sequence from a glob pattern, directory, or series file.
    pub fn open(pattern: &str) -> Result<Self> {
        let cpat = to_cstring(pattern)?;
        let ptr = check_ptr(unsafe { sys::mio_sequence_open(cpat.as_ptr()) })?;
        Ok(Self { ptr })
    }

    /// Number of steps in the sequence.
    pub fn len(&self) -> usize {
        unsafe { sys::mio_sequence_count(self.ptr.as_ptr()).max(0) as usize }
    }

    /// Returns `true` if the sequence has zero steps.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Path of step `index`.
    pub fn path(&self, index: usize) -> Result<String> {
        read_c_string(|buf, len| unsafe {
            sys::mio_sequence_path(self.ptr.as_ptr(), index as i64, buf, len)
        })
    }

    /// Step number of entry `index`.
    pub fn step(&self, index: usize) -> i64 {
        unsafe { sys::mio_sequence_step(self.ptr.as_ptr(), index as i64) }
    }

    /// Simulation time of entry `index`.
    pub fn time(&self, index: usize) -> Result<f64> {
        let mut t = 0.0;
        check_status(unsafe { sys::mio_sequence_time(self.ptr.as_ptr(), index as i64, &mut t) })?;
        Ok(t)
    }

    /// Read step `index` as an owned [`Mesh`].
    pub fn read(&mut self, index: usize) -> Result<Mesh> {
        unsafe { Mesh::from_raw(sys::mio_sequence_read(self.ptr.as_ptr(), index as i64)) }
    }

    /// Export the sequence to a time-series container (`xdmf`, `vtkhdf`, `exodus`, ...).
    pub fn to_timeseries(
        &self,
        out_path: impl AsRef<Path>,
        out_format: Option<&str>,
        opts: Option<&WriteOptions>,
    ) -> Result<()> {
        let cout = to_cstring(&out_path.as_ref().to_string_lossy())?;
        let cfmt = opt_cstring(out_format)?;
        check_status(unsafe {
            match opts {
                Some(o) => sys::mio_sequence_to_timeseries_ex(
                    self.ptr.as_ptr(),
                    cout.as_ptr(),
                    opt_ptr(&cfmt),
                    o.as_raw(),
                ),
                None => sys::mio_sequence_to_timeseries(
                    self.ptr.as_ptr(),
                    cout.as_ptr(),
                    opt_ptr(&cfmt),
                ),
            }
        })
    }
}

/// Owned transient XDMF time-series writer (`*mut mio_xdmf_series`).
pub struct XdmfSeriesWriter {
    ptr: NonNull<sys::mio_xdmf_series>,
}

unsafe impl Send for XdmfSeriesWriter {}

impl Drop for XdmfSeriesWriter {
    fn drop(&mut self) {
        unsafe { sys::mio_xdmf_series_free(self.ptr.as_ptr()) };
    }
}

impl XdmfSeriesWriter {
    /// Create a new XDMF time-series writer (`data_format`: `"XML"`, `"Binary"`, or `"HDF"`).
    pub fn create(
        path: impl AsRef<Path>,
        data_format: Option<&str>,
        gzip_level: i32,
    ) -> Result<Self> {
        let cpath = to_cstring(&path.as_ref().to_string_lossy())?;
        let cfmt = opt_cstring(data_format)?;
        let ptr = check_ptr(unsafe {
            sys::mio_xdmf_series_create(cpath.as_ptr(), opt_ptr(&cfmt), gzip_level)
        })?;
        Ok(Self { ptr })
    }

    /// Write the shared geometry and topology from `mesh`.
    pub fn write_points_cells(&mut self, mesh: &Mesh) -> Result<()> {
        check_status(unsafe {
            sys::mio_xdmf_series_write_points_cells(self.ptr.as_ptr(), mesh.as_ptr())
        })
    }

    /// Append one time step's point and cell data at `time`.
    pub fn write_data(&mut self, time: f64, mesh: &Mesh) -> Result<()> {
        check_status(unsafe {
            sys::mio_xdmf_series_write_data(self.ptr.as_ptr(), time, mesh.as_ptr())
        })
    }

    /// Flush buffered steps to disk.
    pub fn flush(&mut self) -> Result<()> {
        check_status(unsafe { sys::mio_xdmf_series_flush(self.ptr.as_ptr()) })
    }

    /// Finalize the XDMF series file.
    pub fn finalize(&mut self) -> Result<()> {
        check_status(unsafe { sys::mio_xdmf_series_finalize(self.ptr.as_ptr()) })
    }

    /// Number of steps written so far.
    pub fn num_steps(&self) -> Result<usize> {
        check_nonneg(unsafe { sys::mio_xdmf_series_num_steps(self.ptr.as_ptr()) })
    }

    /// Whether [`Self::finalize`] has been called.
    pub fn is_finalized(&self) -> bool {
        unsafe { sys::mio_xdmf_series_finalized(self.ptr.as_ptr()) != 0 }
    }
}

/// Owned transient Exodus II time-series writer (`*mut mio_exodus_series`).
pub struct ExodusSeriesWriter {
    ptr: NonNull<sys::mio_exodus_series>,
}

unsafe impl Send for ExodusSeriesWriter {}

impl Drop for ExodusSeriesWriter {
    fn drop(&mut self) {
        unsafe { sys::mio_exodus_series_free(self.ptr.as_ptr()) };
    }
}

impl ExodusSeriesWriter {
    /// Create a new Exodus II time-series writer (requires netCDF build).
    pub fn create(path: impl AsRef<Path>) -> Result<Self> {
        let cpath = to_cstring(&path.as_ref().to_string_lossy())?;
        let ptr = check_ptr(unsafe { sys::mio_exodus_series_create(cpath.as_ptr()) })?;
        Ok(Self { ptr })
    }

    pub fn write_points_cells(&mut self, mesh: &Mesh) -> Result<()> {
        check_status(unsafe {
            sys::mio_exodus_series_write_points_cells(self.ptr.as_ptr(), mesh.as_ptr())
        })
    }

    pub fn write_data(&mut self, time: f64, mesh: &Mesh) -> Result<()> {
        check_status(unsafe {
            sys::mio_exodus_series_write_data(self.ptr.as_ptr(), time, mesh.as_ptr())
        })
    }

    pub fn flush(&mut self) -> Result<()> {
        check_status(unsafe { sys::mio_exodus_series_flush(self.ptr.as_ptr()) })
    }

    pub fn finalize(&mut self) -> Result<()> {
        check_status(unsafe { sys::mio_exodus_series_finalize(self.ptr.as_ptr()) })
    }

    pub fn num_steps(&self) -> Result<usize> {
        check_nonneg(unsafe { sys::mio_exodus_series_num_steps(self.ptr.as_ptr()) })
    }

    pub fn is_finalized(&self) -> bool {
        unsafe { sys::mio_exodus_series_finalized(self.ptr.as_ptr()) != 0 }
    }
}
