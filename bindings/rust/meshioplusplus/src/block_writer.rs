//! Writing one mesh a slice at a time, without ever holding it whole.

use std::collections::HashMap;
use std::ffi::c_void;
use std::path::Path;
use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{check_ptr, check_status, opt_cstring, opt_ptr, to_cstring, Error, Result};
use crate::mesh::Region;

mod sealed {
    pub trait Sealed {}
}

/// A value type a slice can hold.
pub trait Scalar: sealed::Sealed + Copy {
    /// The C dtype of the type.
    const DTYPE: sys::mio_dtype;
}

macro_rules! scalars {
    ($($t:ty => $d:ident),*) => {$(
        impl sealed::Sealed for $t {}
        impl Scalar for $t { const DTYPE: sys::mio_dtype = sys::mio_dtype::$d; }
    )*};
}
scalars!(f32 => MIO_FLOAT32, f64 => MIO_FLOAT64, i8 => MIO_INT8, i16 => MIO_INT16,
         i32 => MIO_INT32, i64 => MIO_INT64, u8 => MIO_UINT8, u16 => MIO_UINT16,
         u32 => MIO_UINT32, u64 => MIO_UINT64);

/// The declared dtype and values per row of an array.
#[derive(Clone, Copy)]
struct RowSpec {
    dtype: sys::mio_dtype,
    len: usize,
}

fn invalid(message: String) -> Error {
    Error {
        status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
        message,
    }
}

impl RowSpec {
    fn new<T: Scalar>(row_shape: &[i64]) -> Self {
        let len = row_shape.iter().map(|&n| n.max(0) as usize).product();
        Self {
            dtype: T::DTYPE,
            len,
        }
    }

    /// The rows a slice holds, once its type and length are what was declared.
    fn rows<T: Scalar>(&self, what: &str, data: &[T]) -> Result<i64> {
        if T::DTYPE != self.dtype {
            return Err(invalid(format!(
                "block writer: a slice of {what} is not of the declared dtype"
            )));
        }
        if self.len == 0 || data.len() % self.len != 0 {
            return Err(invalid(format!(
                "block writer: {} values of {what} are not whole rows of {}",
                data.len(),
                self.len
            )));
        }
        Ok((data.len() / self.len) as i64)
    }
}

/// The declaration of a file a [`BlockWriter`] will write.
///
/// The formats are `vtkhdf`, `vtu`, `xdmf` and `exodus`.
///
/// ```no_run
/// # use meshioplusplus::BlockWriterBuilder;
/// # fn main() -> meshioplusplus::Result<()> {
/// let mut w = BlockWriterBuilder::new::<f64>("big.vtkhdf", None, 1_000_000, 3)?
///     .cell_block::<i64>("tetra", 5_000_000)?
///     .point_data::<f64>("T", &[])?
///     .open()?;
/// # let (xyz, conn, t): (Vec<f64>, Vec<i64>, Vec<f64>) = Default::default();
/// w.write_points(&xyz)?; // as many slices as it takes
/// w.write_cells(0, &conn)?;
/// w.write_point_data("T", &t)?;
/// w.finish()
/// # }
/// ```
pub struct BlockWriterBuilder {
    writer: BlockWriter,
}

impl BlockWriterBuilder {
    /// Start declaring a file of `num_points` points of `dim` coordinates of
    /// type `T` (`f32` or `f64`). `format` is `None` for the extension's.
    pub fn new<T: Scalar>(
        path: impl AsRef<Path>,
        format: Option<&str>,
        num_points: usize,
        dim: usize,
    ) -> Result<Self> {
        let cpath = to_cstring(&path.as_ref().to_string_lossy())?;
        let cfmt = opt_cstring(format)?;
        let ptr = check_ptr(unsafe {
            sys::mio_block_writer_create(
                cpath.as_ptr(),
                opt_ptr(&cfmt),
                num_points as i64,
                dim as i64,
                T::DTYPE,
            )
        })?;
        Ok(Self {
            writer: BlockWriter {
                ptr,
                points: RowSpec {
                    dtype: T::DTYPE,
                    len: dim,
                },
                blocks: Vec::new(),
                point_data: HashMap::new(),
                cell_data: HashMap::new(),
            },
        })
    }

    /// Declare the next cell block, its connectivity of the integer type `T`.
    pub fn cell_block<T: Scalar>(mut self, cell_type: &str, num_cells: usize) -> Result<Self> {
        let ctype = to_cstring(cell_type)?;
        check_status(unsafe {
            sys::mio_block_writer_add_cell_block(
                self.writer.ptr.as_ptr(),
                ctype.as_ptr(),
                num_cells as i64,
                T::DTYPE,
            )
        })?;
        let nodes =
            unsafe { sys::mio_cell_type_num_nodes(sys::mio_cell_type_from_name(ctype.as_ptr())) };
        self.writer.blocks.push(RowSpec {
            dtype: T::DTYPE,
            len: nodes.max(0) as usize,
        });
        Ok(self)
    }

    /// Declare a point data array; `row_shape` is empty for a scalar.
    pub fn point_data<T: Scalar>(mut self, name: &str, row_shape: &[i64]) -> Result<Self> {
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_block_writer_add_point_data(
                self.writer.ptr.as_ptr(),
                cname.as_ptr(),
                T::DTYPE,
                row_shape.len() as i32,
                row_shape.as_ptr(),
            )
        })?;
        self.writer
            .point_data
            .insert(name.to_owned(), RowSpec::new::<T>(row_shape));
        Ok(self)
    }

    /// Declare a cell data array, which covers every block.
    pub fn cell_data<T: Scalar>(mut self, name: &str, row_shape: &[i64]) -> Result<Self> {
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_block_writer_add_cell_data(
                self.writer.ptr.as_ptr(),
                cname.as_ptr(),
                T::DTYPE,
                row_shape.len() as i32,
                row_shape.as_ptr(),
            )
        })?;
        self.writer
            .cell_data
            .insert(name.to_owned(), RowSpec::new::<T>(row_shape));
        Ok(self)
    }

    /// Add a region (copied).
    pub fn region(self, region: &Region) -> Result<Self> {
        let cname = to_cstring(&region.name)?;
        check_status(unsafe {
            sys::mio_block_writer_add_region(
                self.writer.ptr.as_ptr(),
                cname.as_ptr(),
                region.kind,
                region.dim,
                region.tag,
                region.entries.as_ptr(),
                region.entries.len() as i64,
            )
        })?;
        Ok(self)
    }

    /// Add a mesh-level array (copied).
    pub fn field_data<T: Scalar>(self, name: &str, data: &[T], shape: &[i64]) -> Result<Self> {
        if shape.iter().map(|&n| n.max(0) as usize).product::<usize>() != data.len() {
            return Err(invalid(format!(
                "block writer: field data '{name}' does not have its shape's size"
            )));
        }
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_block_writer_add_field_data(
                self.writer.ptr.as_ptr(),
                cname.as_ptr(),
                T::DTYPE,
                shape.len() as i32,
                shape.as_ptr(),
                data.as_ptr() as *const c_void,
            )
        })?;
        Ok(self)
    }

    /// How the values are stored: a `vtu` block codec, a gzip level (0 to 9, -1
    /// for none, -2 for the format's default) and an `xdmf` data format.
    pub fn options(
        self,
        codec: sys::mio_write_codec,
        gzip_level: i32,
        data_format: Option<&str>,
    ) -> Result<Self> {
        let cfmt = opt_cstring(data_format)?;
        check_status(unsafe {
            sys::mio_block_writer_set_options(
                self.writer.ptr.as_ptr(),
                codec.0 as i32,
                gzip_level,
                opt_ptr(&cfmt),
            )
        })?;
        Ok(self)
    }

    /// Check the declaration and create the file.
    pub fn open(self) -> Result<BlockWriter> {
        check_status(unsafe { sys::mio_block_writer_open(self.writer.ptr.as_ptr()) })?;
        Ok(self.writer)
    }
}

/// Writes a mesh whose arrays arrive in slices (`*mut mio_block_writer`), made by
/// a [`BlockWriterBuilder`].
///
/// The rows come in the file's order: the points, the cells block by block, the
/// point data by name in sorted order, then the cell data by name in sorted order
/// and, within a name, block by block. Dropping a writer that was not finished
/// removes the partial file.
pub struct BlockWriter {
    ptr: NonNull<sys::mio_block_writer>,
    points: RowSpec,
    blocks: Vec<RowSpec>,
    point_data: HashMap<String, RowSpec>,
    cell_data: HashMap<String, RowSpec>,
}

unsafe impl Send for BlockWriter {}

impl Drop for BlockWriter {
    fn drop(&mut self) {
        unsafe { sys::mio_block_writer_free(self.ptr.as_ptr()) };
    }
}

fn declared(arrays: &HashMap<String, RowSpec>, name: &str) -> Result<RowSpec> {
    arrays
        .get(name)
        .copied()
        .ok_or_else(|| invalid(format!("block writer: no array '{name}' is declared")))
}

impl BlockWriter {
    /// The next points, row-major.
    pub fn write_points<T: Scalar>(&mut self, xyz: &[T]) -> Result<()> {
        let rows = self.points.rows("the points", xyz)?;
        check_status(unsafe {
            sys::mio_block_writer_write_points(
                self.ptr.as_ptr(),
                rows,
                xyz.as_ptr() as *const c_void,
            )
        })
    }

    /// The next cells of a block: row-major 0-based point indices.
    pub fn write_cells<T: Scalar>(&mut self, block: usize, connectivity: &[T]) -> Result<()> {
        let spec =
            self.blocks.get(block).copied().ok_or_else(|| {
                invalid(format!("block writer: no cell block {block} is declared"))
            })?;
        let rows = spec.rows("the cells", connectivity)?;
        check_status(unsafe {
            sys::mio_block_writer_write_cells(
                self.ptr.as_ptr(),
                block as i64,
                rows,
                connectivity.as_ptr() as *const c_void,
            )
        })
    }

    /// The next rows of a point data array.
    pub fn write_point_data<T: Scalar>(&mut self, name: &str, values: &[T]) -> Result<()> {
        let rows = declared(&self.point_data, name)?.rows(name, values)?;
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_block_writer_write_point_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                rows,
                values.as_ptr() as *const c_void,
            )
        })
    }

    /// The next rows of a cell data array on one block.
    pub fn write_cell_data<T: Scalar>(
        &mut self,
        name: &str,
        block: usize,
        values: &[T],
    ) -> Result<()> {
        let rows = declared(&self.cell_data, name)?.rows(name, values)?;
        let cname = to_cstring(name)?;
        check_status(unsafe {
            sys::mio_block_writer_write_cell_data(
                self.ptr.as_ptr(),
                cname.as_ptr(),
                block as i64,
                rows,
                values.as_ptr() as *const c_void,
            )
        })
    }

    /// Complete the file. Fails, naming what is missing, while rows are.
    pub fn finish(&mut self) -> Result<()> {
        check_status(unsafe { sys::mio_block_writer_finish(self.ptr.as_ptr()) })
    }
}
