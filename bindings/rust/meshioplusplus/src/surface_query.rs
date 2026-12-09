//! Reusable BVH surface query handle (`SurfaceQuery`).

use std::ptr::NonNull;

use meshioplusplus_sys as sys;

use crate::error::{check_ptr, check_status, opt_cstring, opt_ptr, Error, Result};
use crate::mesh::Mesh;

/// Result of [`SurfaceQuery::closest_points`].
#[derive(Debug, Clone)]
pub struct ClosestPointsResult {
    /// Closest point on the surface per query point (`3 * num_points`, row-major).
    pub points: Vec<f64>,
    /// Unsigned Euclidean distance per query point.
    pub distances: Vec<f64>,
    /// Global triangle cell index per query point.
    pub cells: Vec<i64>,
}

/// Result of [`SurfaceQuery::cast_rays`].
#[derive(Debug, Clone)]
pub struct RayCastResult {
    /// Non-zero when ray `i` hit the surface.
    pub hit: Vec<i32>,
    /// Hit distance per ray.
    pub distance: Vec<f64>,
    /// Hit point (`3 * num_rays`, row-major).
    pub point: Vec<f64>,
    /// Hit normal (`3 * num_rays`, row-major).
    pub normal: Vec<f64>,
    /// Hit triangle index per ray (`-1` on miss).
    pub cell: Vec<i64>,
    /// Total number of hits.
    pub num_hits: usize,
}

/// Owned BVH acceleration structure built over a surface mesh (`*mut mio_surface_query`).
pub struct SurfaceQuery {
    ptr: NonNull<sys::mio_surface_query>,
}

unsafe impl Send for SurfaceQuery {}

impl Drop for SurfaceQuery {
    fn drop(&mut self) {
        unsafe { sys::mio_surface_query_free(self.ptr.as_ptr()) };
    }
}

impl SurfaceQuery {
    /// Build a BVH over `mesh` (optionally restricted to `region`).
    pub fn new(mesh: &Mesh, region: Option<&str>) -> Result<Self> {
        let creg = opt_cstring(region)?;
        let ptr = check_ptr(unsafe {
            sys::mio_surface_query_create(mesh.as_ptr(), opt_ptr(&creg))
        })?;
        Ok(Self { ptr })
    }

    /// Number of triangles indexed in the BVH.
    pub fn num_triangles(&self) -> usize {
        unsafe { sys::mio_surface_query_num_triangles(self.ptr.as_ptr()).max(0) as usize }
    }

    /// Query closest points on the surface for `query_points` (`3 * n`, row-major).
    pub fn closest_points(&self, query_points: &[f64]) -> Result<ClosestPointsResult> {
        if query_points.len() % 3 != 0 {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: "query_points length must be a multiple of 3".into(),
            });
        }
        let n = query_points.len() / 3;
        let mut points = vec![0.0f64; n * 3];
        let mut distances = vec![0.0f64; n];
        let mut cells = vec![0i64; n];
        check_status(unsafe {
            sys::mio_surface_query_closest_points(
                self.ptr.as_ptr(),
                query_points.as_ptr(),
                n as i64,
                points.as_mut_ptr(),
                distances.as_mut_ptr(),
                cells.as_mut_ptr(),
            )
        })?;
        Ok(ClosestPointsResult {
            points,
            distances,
            cells,
        })
    }

    /// Cast rays from `origins` (`3 * n`) along `directions` (`3 * m`, where `m == 1` or `m == n`).
    pub fn cast_rays(
        &self,
        origins: &[f64],
        directions: &[f64],
        max_distance: f64,
    ) -> Result<RayCastResult> {
        if origins.len() % 3 != 0 || directions.len() % 3 != 0 {
            return Err(Error {
                status: sys::mio_status::MIO_ERR_INVALID_ARG.0 as i32,
                message: "origins and directions lengths must be multiples of 3".into(),
            });
        }
        let nr = origins.len() / 3;
        let nd = directions.len() / 3;
        let mut hit = vec![0i32; nr];
        let mut distance = vec![0.0f64; nr];
        let mut point = vec![0.0f64; nr * 3];
        let mut normal = vec![0.0f64; nr * 3];
        let mut cell = vec![-1i64; nr];
        let mut num_hits = 0i64;
        check_status(unsafe {
            sys::mio_surface_query_cast_rays(
                self.ptr.as_ptr(),
                origins.as_ptr(),
                nr as i64,
                directions.as_ptr(),
                nd as i64,
                max_distance,
                hit.as_mut_ptr(),
                distance.as_mut_ptr(),
                point.as_mut_ptr(),
                normal.as_mut_ptr(),
                cell.as_mut_ptr(),
                &mut num_hits,
            )
        })?;
        Ok(RayCastResult {
            hit,
            distance,
            point,
            normal,
            cell,
            num_hits: num_hits.max(0) as usize,
        })
    }
}
