function r = intrinsic_delaunay(mesh, varargin)
%INTRINSIC_DELAUNAY  Laplacian and mass over a surface's intrinsic Delaunay triangulation.
%   Edges are flipped in the metric of their lengths alone, so every interior
%   edge gets a non-negative cotangent weight and no point moves. Option:
%   'max_flips' (0 picks a cap). Returns a struct: laplacian and mass (each as
%   mio.mesh_operator returns it), num_flips, num_interior_edges,
%   num_boundary_edges, num_fixed_edges, num_negative_before,
%   num_negative_after, min_cotan_weight_before, min_cotan_weight_after,
%   num_degenerate and converged.

    o = mio.internal.opts(varargin, {'max_flips', 0}, 'mio.intrinsic_delaunay');
    r = meshioplusplus_mex('mio_intrinsic_delaunay', mesh, double(o.max_flips));
end
