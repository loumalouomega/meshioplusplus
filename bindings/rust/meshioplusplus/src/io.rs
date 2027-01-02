//! File I/O, format detection, selective reads, metadata, and side-channel info.

use std::ffi::CString;
use std::path::Path;
use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{
    check_nonneg, check_ptr, check_status, opt_cstring, opt_ptr, read_c_string, to_cstring, Result,
};
use crate::mesh::Mesh;

fn path_to_cstring(path: impl AsRef<Path>) -> Result<CString> {
    to_cstring(&path.as_ref().to_string_lossy())
}

/// Builder for `mio_read_opts` (always initialized via `mio_read_opts_init`).
#[derive(Debug, Clone)]
pub struct ReadOptions {
    raw: sys::mio_read_opts,
}

impl Default for ReadOptions {
    fn default() -> Self {
        let mut raw = sys::mio_read_opts::default();
        unsafe { sys::mio_read_opts_init(&mut raw) };
        Self { raw }
    }
}

impl ReadOptions {
    /// Create default read options via `mio_read_opts_init`.
    pub fn new() -> Self {
        Self::default()
    }

    /// Select a specific time step (0-based; negative counts from the end).
    pub fn time_step(mut self, step: i64) -> Self {
        self.raw.time_step = step;
        self
    }

    /// Read geometry only, skipping point and cell data arrays when `true`.
    pub fn points_only(mut self, points_only: bool) -> Self {
        self.raw.points_only = if points_only { 1 } else { 0 };
        self
    }

    /// Downgrade recoverable unsupported-construct errors to warnings when `true`.
    pub fn lenient(mut self, lenient: bool) -> Self {
        self.raw.lenient = if lenient { 1 } else { 0 };
        self
    }

    /// Select a single piece of a partitioned file, or a base of a CGNS one.
    pub fn piece(mut self, piece: i64) -> Self {
        self.raw.piece = piece;
        self.raw.piece_set = 1;
        self
    }

    /// Raw pointer to the initialized C struct.
    pub fn as_raw(&self) -> &sys::mio_read_opts {
        &self.raw
    }
}

/// Builder for `mio_write_opts` (always initialized via `mio_write_opts_init`).
#[derive(Debug)]
pub struct WriteOptions {
    raw: sys::mio_write_opts,
    float_format_buf: Option<CString>,
}

impl Default for WriteOptions {
    fn default() -> Self {
        let mut raw = sys::mio_write_opts::default();
        unsafe { sys::mio_write_opts_init(&mut raw) };
        Self {
            raw,
            float_format_buf: None,
        }
    }
}

impl WriteOptions {
    /// Create default write options via `mio_write_opts_init`.
    pub fn new() -> Self {
        Self::default()
    }

    /// Request binary (`true`) or ASCII (`false`) encoding.
    pub fn binary(mut self, binary: bool) -> Self {
        self.raw.encoding = if binary {
            sys::mio_write_encoding::MIO_ENCODING_BINARY.0 as i32
        } else {
            sys::mio_write_encoding::MIO_ENCODING_ASCII.0 as i32
        };
        self
    }

    /// Set explicit write encoding (`MIO_ENCODING_*`).
    pub fn encoding(mut self, encoding: sys::mio_write_encoding) -> Self {
        self.raw.encoding = encoding.0 as i32;
        self
    }

    /// Set compression codec (`MIO_CODEC_*`).
    pub fn codec(mut self, codec: sys::mio_write_codec) -> Self {
        self.raw.codec = codec.0 as i32;
        self
    }

    /// Set printf-style float format for ASCII writers that support it (e.g. `".16e"`).
    pub fn float_format(mut self, fmt: &str) -> Result<Self> {
        let c = to_cstring(fmt)?;
        self.raw.float_format = c.as_ptr();
        self.float_format_buf = Some(c);
        Ok(self)
    }

    /// Store a polyhedron face shared by two cells once (`vtu` and `vtkhdf`).
    pub fn share_faces(mut self, share: bool) -> Self {
        self.raw.share_faces = i64::from(share);
        self
    }

    /// Raw pointer to the initialized C struct (keeps owned strings alive).
    pub fn as_raw(&self) -> &sys::mio_write_opts {
        let _ = &self.float_format_buf;
        &self.raw
    }
}

/// Which file [`write_gltf`] makes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GltfContainer {
    /// By the suffix: `.glb` is binary.
    Auto = 0,
    /// One binary `.glb`.
    Glb = 1,
    /// JSON and a `.bin` beside it.
    Gltf = 2,
}

/// The axis of the mesh that points up in the glTF scene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GltfUpAxis {
    Auto = 0,
    Z = 1,
    Y = 2,
    X = 3,
}

/// Builder for `mio_gltf_opts` (always initialized via `mio_gltf_opts_init`).
#[derive(Debug)]
pub struct GltfOptions {
    raw: sys::mio_gltf_opts,
    color_by: Option<CString>,
    cmap: Option<CString>,
    nan_color: Option<CString>,
}

impl Default for GltfOptions {
    fn default() -> Self {
        let mut raw = sys::mio_gltf_opts::default();
        unsafe { sys::mio_gltf_opts_init(&mut raw) };
        Self {
            raw,
            color_by: None,
            cmap: None,
            nan_color: None,
        }
    }
}

impl GltfOptions {
    /// Create default options via `mio_gltf_opts_init`.
    pub fn new() -> Self {
        Self::default()
    }

    /// Choose between `.glb` and `.gltf` whatever the suffix.
    pub fn container(mut self, container: GltfContainer) -> Self {
        self.raw.container = container as i32;
        self
    }

    /// The axis of the mesh that points up.
    pub fn up_axis(mut self, axis: GltfUpAxis) -> Self {
        self.raw.up_axis = axis as i32;
        self
    }

    /// Write normals; faces meeting at more than `split_angle` degrees keep their edge.
    pub fn normals(mut self, normals: bool, split_angle: f64) -> Self {
        self.raw.normals = i32::from(normals);
        self.raw.split_angle = split_angle;
        self
    }

    /// Weight the faces of a normal by area rather than by angle.
    pub fn area_weighted_normals(mut self, by_area: bool) -> Self {
        self.raw.normal_weight = i32::from(by_area);
        self
    }

    /// Write the point data as `_NAME` attributes.
    pub fn fields(mut self, fields: bool) -> Self {
        self.raw.fields = i32::from(fields);
        self
    }

    /// Move the origin to the centre of the mesh.
    pub fn recenter(mut self, recenter: bool) -> Self {
        self.raw.recenter = i32::from(recenter);
        self
    }

    /// One node per cell region.
    pub fn by_region(mut self, by_region: bool) -> Self {
        self.raw.by_region = i32::from(by_region);
        self
    }

    /// Materials that no light shades.
    pub fn unlit(mut self, unlit: bool) -> Self {
        self.raw.unlit = i32::from(unlit);
        self
    }

    /// Source units to metres.
    pub fn scale(mut self, scale: f64) -> Self {
        self.raw.scale = scale;
        self
    }

    /// Colour by a data array: a 0-based component of it, or its magnitude.
    pub fn color_by(mut self, name: &str, component: Option<usize>) -> Result<Self> {
        let c = to_cstring(name)?;
        self.raw.color_by = c.as_ptr();
        self.color_by = Some(c);
        self.raw.component_set = i32::from(component.is_some());
        self.raw.component = i32::try_from(component.unwrap_or(0)).unwrap_or(i32::MAX);
        Ok(self)
    }

    /// The colour map (default `viridis`).
    pub fn cmap(mut self, name: &str) -> Result<Self> {
        let c = to_cstring(name)?;
        self.raw.cmap = c.as_ptr();
        self.cmap = Some(c);
        Ok(self)
    }

    /// The colour of missing values, `#rrggbb`.
    pub fn nan_color(mut self, color: &str) -> Result<Self> {
        let c = to_cstring(color)?;
        self.raw.nan_color = c.as_ptr();
        self.nan_color = Some(c);
        Ok(self)
    }

    /// The ends of the colour range; `None` takes the data's.
    pub fn range(mut self, vmin: Option<f64>, vmax: Option<f64>) -> Self {
        self.raw.vmin_set = i32::from(vmin.is_some());
        self.raw.vmin = vmin.unwrap_or(0.0);
        self.raw.vmax_set = i32::from(vmax.is_some());
        self.raw.vmax = vmax.unwrap_or(0.0);
        self
    }

    /// Compress the buffers with meshopt (`EXT_meshopt_compression`, lossless).
    pub fn meshopt(mut self, compress: bool) -> Self {
        self.raw.compression = i64::from(compress);
        self
    }

    /// Raw pointer to the initialized C struct (keeps owned strings alive).
    pub fn as_raw(&self) -> &sys::mio_gltf_opts {
        let _ = (&self.color_by, &self.cmap, &self.nan_color);
        &self.raw
    }
}

/// Write the skin of `mesh` as glTF with explicit [`GltfOptions`].
pub fn write_gltf(path: impl AsRef<Path>, mesh: &Mesh, opts: &GltfOptions) -> Result<()> {
    let cpath = path_to_cstring(path)?;
    check_status(unsafe { sys::mio_write_gltf(cpath.as_ptr(), mesh.as_ptr(), opts.as_raw()) })
}

/// Read a mesh from `path`, inferring the format from the extension when `format` is `None`.
pub fn read(path: impl AsRef<Path>, format: Option<&str>) -> Result<Mesh> {
    let cpath = path_to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    unsafe { Mesh::from_raw(sys::mio_read(cpath.as_ptr(), opt_ptr(&cfmt))) }
}

/// Read a mesh from `path` with explicit [`ReadOptions`].
pub fn read_ex(path: impl AsRef<Path>, format: Option<&str>, opts: &ReadOptions) -> Result<Mesh> {
    let cpath = path_to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    unsafe {
        Mesh::from_raw(sys::mio_read_ex(
            cpath.as_ptr(),
            opt_ptr(&cfmt),
            opts.as_raw(),
        ))
    }
}

/// Write `mesh` to `path`, inferring the format from the extension when `format` is `None`.
pub fn write(path: impl AsRef<Path>, mesh: &Mesh, format: Option<&str>) -> Result<()> {
    let cpath = path_to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    check_status(unsafe { sys::mio_write(cpath.as_ptr(), mesh.as_ptr(), opt_ptr(&cfmt)) })
}

/// Write `mesh` to `path` with explicit [`WriteOptions`].
pub fn write_ex(
    path: impl AsRef<Path>,
    mesh: &Mesh,
    format: Option<&str>,
    opts: &WriteOptions,
) -> Result<()> {
    let cpath = path_to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    check_status(unsafe {
        sys::mio_write_ex(cpath.as_ptr(), mesh.as_ptr(), opt_ptr(&cfmt), opts.as_raw())
    })
}

/// Convert a mesh file directly from `in_path` to `out_path`.
pub fn convert(
    in_path: impl AsRef<Path>,
    in_format: Option<&str>,
    out_path: impl AsRef<Path>,
    out_format: Option<&str>,
) -> Result<()> {
    let cin = path_to_cstring(in_path)?;
    let cin_fmt = opt_cstring(in_format)?;
    let cout = path_to_cstring(out_path)?;
    let cout_fmt = opt_cstring(out_format)?;
    check_status(unsafe {
        sys::mio_convert(
            cin.as_ptr(),
            opt_ptr(&cin_fmt),
            cout.as_ptr(),
            opt_ptr(&cout_fmt),
        )
    })
}

/// Sniff the format of `path` by inspecting its contents/header.
pub fn sniff_format(path: impl AsRef<Path>) -> Result<String> {
    let cpath = path_to_cstring(path)?;
    read_c_string(|buf, len| unsafe { sys::mio_sniff_format(cpath.as_ptr(), buf, len) })
}

/// Return whether `format` is readable in this build of `libmeshioplusplus`.
pub fn format_readable(format: &str) -> bool {
    to_cstring(format)
        .map(|c| unsafe { sys::mio_format_readable(c.as_ptr()) != 0 })
        .unwrap_or(false)
}

/// Return whether `format` is writable in this build of `libmeshioplusplus`.
pub fn format_writable(format: &str) -> bool {
    to_cstring(format)
        .map(|c| unsafe { sys::mio_format_writable(c.as_ptr()) != 0 })
        .unwrap_or(false)
}

const EXODUS_INFO_RECORDS: i32 = sys::mio_exodus_section::MIO_EXODUS_INFO_RECORDS.0 as i32;
const EXODUS_QA_RECORDS: i32 = sys::mio_exodus_section::MIO_EXODUS_QA_RECORDS.0 as i32;
const EXODUS_ASSEMBLIES: i32 = sys::mio_exodus_section::MIO_EXODUS_ASSEMBLIES.0 as i32;

/// A named group of an Exodus file's blocks or sets ([`ExodusInfo::assemblies`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExodusAssembly {
    /// The assembly's name.
    pub name: String,
    /// Its id in the file.
    pub id: i64,
    /// What the members are, as Exodus codes it: 1 element blocks, 2 node sets,
    /// 3 side sets, 16 assemblies.
    pub kind: i64,
    /// The members' names.
    pub members: Vec<String>,
}

/// What an Exodus file says beside its mesh, copied by [`FormatInfo::exodus`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ExodusInfo {
    /// The free-form information records.
    pub info_records: Vec<String>,
    /// Name, version, date and time of every code that produced the file.
    pub qa_records: Vec<[String; 4]>,
    /// The assemblies (Exodus 8).
    pub assemblies: Vec<ExodusAssembly>,
}

/// Owned format side-channel handle (`*mut mio_format_info`).
pub struct FormatInfo {
    ptr: NonNull<sys::mio_format_info>,
}

unsafe impl Send for FormatInfo {}

impl Drop for FormatInfo {
    fn drop(&mut self) {
        unsafe { sys::mio_format_info_free(self.ptr.as_ptr()) };
    }
}

impl FormatInfo {
    /// Name of the format that populated this side channel.
    pub fn format(&self) -> Result<String> {
        read_c_string(|buf, len| unsafe {
            sys::mio_format_info_format(self.ptr.as_ptr(), buf, len)
        })
    }

    /// Copy an Exodus side channel: information and QA records, assemblies.
    ///
    /// An error when the handle comes from another format. [`write_with_info`]
    /// writes all of it back from the handle itself.
    pub fn exodus(&self) -> Result<ExodusInfo> {
        let count = |section: i32| -> Result<i64> {
            let n = unsafe { sys::mio_exodus_info_count(self.ptr.as_ptr(), section) };
            check_nonneg(n).map(|n| n as i64)
        };
        let text = |section: i32, index: i64, field: i64| {
            read_c_string(|buf, len| unsafe {
                sys::mio_exodus_info_string(self.ptr.as_ptr(), section, index, field, buf, len)
            })
        };
        let int = |index: i64, field: i32| -> Result<i64> {
            let mut value = 0;
            check_status(unsafe {
                sys::mio_exodus_info_int(
                    self.ptr.as_ptr(),
                    EXODUS_ASSEMBLIES,
                    index,
                    field,
                    &mut value,
                )
            })?;
            Ok(value)
        };
        let mut out = ExodusInfo::default();
        for i in 0..count(EXODUS_INFO_RECORDS)? {
            out.info_records.push(text(EXODUS_INFO_RECORDS, i, 0)?);
        }
        for i in 0..count(EXODUS_QA_RECORDS)? {
            let part = |field| text(EXODUS_QA_RECORDS, i, field);
            out.qa_records
                .push([part(0)?, part(1)?, part(2)?, part(3)?]);
        }
        for i in 0..count(EXODUS_ASSEMBLIES)? {
            out.assemblies.push(ExodusAssembly {
                name: text(EXODUS_ASSEMBLIES, i, 0)?,
                id: int(i, 0)?,
                kind: int(i, 1)?,
                members: (1..=int(i, 2)?)
                    .map(|field| text(EXODUS_ASSEMBLIES, i, field))
                    .collect::<Result<_>>()?,
            });
        }
        Ok(out)
    }

    /// Raw pointer for interop with `meshioplusplus-sys`.
    pub fn as_ptr(&self) -> *const sys::mio_format_info {
        self.ptr.as_ptr()
    }
}

/// Read a mesh together with its format-specific [`FormatInfo`] side channel.
pub fn read_with_info(
    path: impl AsRef<Path>,
    format: Option<&str>,
    opts: Option<&ReadOptions>,
) -> Result<(Mesh, Option<FormatInfo>)> {
    let cpath = path_to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    let mut info_ptr: *mut sys::mio_format_info = std::ptr::null_mut();
    let opts_ptr = opts.map_or(std::ptr::null(), |o| o.as_raw() as *const _);
    let mesh = unsafe {
        Mesh::from_raw(sys::mio_read_with_info(
            cpath.as_ptr(),
            opt_ptr(&cfmt),
            opts_ptr,
            &mut info_ptr,
        ))?
    };
    let info = NonNull::new(info_ptr).map(|ptr| FormatInfo { ptr });
    Ok((mesh, info))
}

/// Which geometry of a STEP file [`read_cad`] takes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum CadGeometry {
    /// The B-rep when the file holds one and the build has OpenCASCADE, else the
    /// triangles the file stores.
    #[default]
    Auto,
    /// The B-rep, which needs OpenCASCADE.
    Brep,
    /// The triangles an AP242 file stores, which need no CAD kernel.
    Tessellated,
}

/// How [`read_cad`] reads a STEP or IGES file.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CadReadOptions {
    /// The chordal deflection, a length; at most 0 is automatic.
    pub deflection: f64,
    /// The angular deflection, in radians.
    pub angular_deflection: f64,
    /// Heal the shape before it is extracted.
    pub heal: bool,
    /// The sewing tolerance, a length; 0 is automatic when healing, and a
    /// positive value sews without `heal`.
    pub sew_tolerance: f64,
    /// STEP only: the B-rep, or the triangles the file stores.
    pub geometry: CadGeometry,
}

impl Default for CadReadOptions {
    fn default() -> Self {
        Self {
            deflection: 0.0,
            angular_deflection: 0.5,
            heal: false,
            sew_tolerance: 0.0,
            geometry: CadGeometry::Auto,
        }
    }
}

/// [`read_with_info`] with the STEP and IGES read options.
pub fn read_cad(
    path: impl AsRef<Path>,
    format: Option<&str>,
    cad: &CadReadOptions,
) -> Result<(Mesh, Option<FormatInfo>)> {
    let cpath = path_to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    let mut info_ptr: *mut sys::mio_format_info = std::ptr::null_mut();
    let mesh = unsafe {
        let mut raw: sys::mio_cad_read_opts = std::mem::zeroed();
        sys::mio_cad_read_opts_init(&mut raw);
        raw.deflection = cad.deflection;
        raw.angular_deflection = cad.angular_deflection;
        raw.heal = i32::from(cad.heal);
        raw.sew_tolerance = cad.sew_tolerance;
        raw.geometry = cad.geometry as i32;
        Mesh::from_raw(sys::mio_read_with_info2(
            cpath.as_ptr(),
            opt_ptr(&cfmt),
            std::ptr::null(),
            &raw,
            &mut info_ptr,
        ))?
    };
    let info = NonNull::new(info_ptr).map(|ptr| FormatInfo { ptr });
    Ok((mesh, info))
}

/// Write a mesh together with its [`FormatInfo`] side channel.
pub fn write_with_info(
    path: impl AsRef<Path>,
    mesh: &Mesh,
    format: Option<&str>,
    info: Option<&FormatInfo>,
) -> Result<()> {
    let cpath = path_to_cstring(path)?;
    let cfmt = opt_cstring(format)?;
    let info_ptr = info.map_or(std::ptr::null(), |i| i.as_ptr());
    check_status(unsafe {
        sys::mio_write_with_info(cpath.as_ptr(), mesh.as_ptr(), opt_ptr(&cfmt), info_ptr)
    })
}

/// Owned file-metadata handle (`*mut mio_read_metadata`) for header-only inspection.
pub struct ReadMetadata {
    ptr: NonNull<sys::mio_read_metadata>,
}

unsafe impl Send for ReadMetadata {}

impl Drop for ReadMetadata {
    fn drop(&mut self) {
        unsafe { sys::mio_read_metadata_free(self.ptr.as_ptr()) };
    }
}

impl ReadMetadata {
    /// Inspect `path` without loading full arrays when the format supports it.
    pub fn open(path: impl AsRef<Path>, format: Option<&str>) -> Result<Self> {
        let cpath = path_to_cstring(path)?;
        let cfmt = opt_cstring(format)?;
        let ptr =
            check_ptr(unsafe { sys::mio_read_metadata_create(cpath.as_ptr(), opt_ptr(&cfmt)) })?;
        Ok(Self { ptr })
    }

    pub fn num_points(&self) -> usize {
        unsafe { sys::mio_read_metadata_num_points(self.ptr.as_ptr()).max(0) as usize }
    }

    pub fn point_dim(&self) -> usize {
        unsafe { sys::mio_read_metadata_point_dim(self.ptr.as_ptr()).max(0) as usize }
    }

    pub fn num_cells(&self) -> usize {
        unsafe { sys::mio_read_metadata_num_cells(self.ptr.as_ptr()).max(0) as usize }
    }

    pub fn num_cell_blocks(&self) -> usize {
        unsafe { sys::mio_read_metadata_num_cell_blocks(self.ptr.as_ptr()).max(0) as usize }
    }

    pub fn time_values(&self) -> Result<Vec<f64>> {
        let n = check_nonneg(unsafe { sys::mio_read_metadata_num_time_values(self.ptr.as_ptr()) })?;
        let mut out = vec![0.0f64; n];
        if n > 0 {
            check_nonneg(unsafe {
                sys::mio_read_metadata_time_values(self.ptr.as_ptr(), out.as_mut_ptr(), n as i64)
            })?;
        }
        Ok(out)
    }

    pub fn fell_back(&self) -> bool {
        unsafe { sys::mio_read_metadata_fell_back(self.ptr.as_ptr()) != 0 }
    }
}
