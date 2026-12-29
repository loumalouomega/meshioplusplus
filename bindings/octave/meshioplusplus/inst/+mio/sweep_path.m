function r = sweep_path(mesh, rail, varargin)
%SWEEP_PATH  Sweep a surface or a curve along a curved rail.
%   Carry a profile of triangles and quads (or of lines) along a rail in frames
%   that do not twist, into wedges and hexahedra (or quads).
%   RAIL: a mesh with one chain of line cells, or a matrix of points, one per row.
%   Options:
%   - 'smooth_rail' (false): run the cubic spline through the rail's points
%     instead of the polyline
%   - 'subdivisions' (0): levels added inside every rail segment
%   - 'scale_start' (1): the profile's scale at the rail's start
%   - 'scale_end' (1): the profile's scale at the rail's end
%   - 'twist' (0): the profile's turn about the rail from start to end, in
%     degrees
%   - 'closed' (false): join the rail's end to its start
%   - 'cap_ends' (true): close the ends of a swept closed loop of lines with
%     triangles
%   - 'up' ([0 0 0]): the direction the profile's x axis starts out nearest to;
%     zero picks an axis
%   - 'in_place' (false): the profile already stands at the rail's first point
%   - 'allow_folded' (false): return folded cells, counted, instead of refusing
%     them
%   - 'record_layers' (false): attach sweep_path:layer cell data
%   - 'max_cells' (20000000): refuse more profile cells times layers; 0 or less
%     has no limit
%   Returns a struct: mesh, num_layers, num_cells, num_hexahedra, num_wedges,
%   num_quads, num_cap_triangles, num_flipped, num_folded, length, holonomy,
%   min_scaled_jacobian and warnings (n x 1 cellstr). See doc/sweep_path.md.

    o = mio.internal.opts(varargin, {'smooth_rail', false, 'subdivisions', 0, ...
        'scale_start', 1, 'scale_end', 1, 'twist', 0, 'closed', false, 'cap_ends', true, ...
        'up', [0 0 0], 'in_place', false, 'allow_folded', false, 'record_layers', false, ...
        'max_cells', 20000000}, 'mio.sweep_path');
    r = meshioplusplus_mex('mio_sweep_path', mesh, rail, logical(o.smooth_rail), ...
        double(o.subdivisions), double(o.scale_start), double(o.scale_end), ...
        double(o.twist), logical(o.closed), logical(o.cap_ends), double(o.up), ...
        logical(o.in_place), logical(o.allow_folded), logical(o.record_layers), ...
        double(o.max_cells));
    r = mio.internal.split_warnings(r);
end
