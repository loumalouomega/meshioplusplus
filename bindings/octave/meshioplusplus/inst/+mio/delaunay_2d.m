function r = delaunay_2d(mesh, varargin)
%DELAUNAY_2D  Delaunay triangulation of MESH's points in the x, y plane.
%   Every point is kept under one counter-clockwise triangle block. Options:
%   'constraints' (false) keeps the mesh's line cells as edges, 'alpha' (0)
%   drops the triangles whose circumradius exceeds it, 'max_size' (0) and
%   'min_angle' (0, in degrees) add points, at most 'max_points' (1e6) of
%   them. Returns a struct: mesh, num_triangles, num_duplicates,
%   num_boundary, num_trimmed, num_unused, num_constraint_edges, num_added,
%   num_forced, num_unresolved, least_angle and longest_edge. See doc/hull.md.

    o = mio.internal.opts(varargin, {'max_size', 0, 'min_angle', 0, 'alpha', 0, ...
        'constraints', false, 'max_points', 1e6}, 'mio.delaunay_2d');
    r = meshioplusplus_mex('mio_delaunay_2d', mesh, double(o.max_size), ...
        double(o.min_angle), double(o.alpha), logical(o.constraints), double(o.max_points));
end
