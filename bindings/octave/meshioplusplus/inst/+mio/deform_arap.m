function r = deform_arap(mesh, varargin)
%DEFORM_ARAP  As-rigid-as-possible deformation.
%   Moves some points and lets the rest follow by turning rather than by
%   shearing. Options: 'handle_points' (1-based ids) with 'handle_positions'
%   (a row of x, y, z for each), 'handle_array' (point data of displacements:
%   a point whose row holds a NaN is free), 'fixed_region' ([]: a region
%   whose points stay), 'fixed_points' (1-based ids), 'max_iterations' (25),
%   'tolerance' (1e-5) and 'spokes_and_rims' (true: the consistent energy of
%   triangles). Returns a struct: mesh, num_nodes_moved, max_displacement,
%   num_inverted, num_handles, num_fixed, num_free, iterations, energy and
%   converged. See doc/deform_arap.md.

    o = mio.internal.opts(varargin, {'handle_points', zeros(0, 1), ...
        'handle_positions', zeros(0, 3), 'handle_array', [], 'fixed_region', [], ...
        'fixed_points', zeros(0, 1), 'max_iterations', 25, 'tolerance', 1e-5, ...
        'spokes_and_rims', true}, 'mio.deform_arap');
    r = meshioplusplus_mex('mio_deform_arap', mesh, double(o.handle_points(:)), ...
        double(o.handle_positions), mio.internal.str(o.handle_array, 'handle_array'), ...
        mio.internal.str(o.fixed_region, 'fixed_region'), double(o.fixed_points(:)), ...
        double(o.max_iterations), double(o.tolerance), logical(o.spokes_and_rims));
end
