function r = delaunay_3d(mesh, varargin)
%DELAUNAY_3D  Delaunay tetrahedra of MESH's points.
%   Every point is kept (with its point data) under one tetra block covering
%   the convex hull. Option: 'alpha' (0: keep all) drops the tetrahedra whose
%   circumradius exceeds it. Returns a struct: mesh, num_tetrahedra,
%   num_duplicates, num_trimmed, num_unused, num_hull_facets,
%   num_boundary_facets, num_open_edges, num_non_manifold_edges and volume.
%   See doc/hull.md.

    o = mio.internal.opts(varargin, {'alpha', 0}, 'mio.delaunay_3d');
    r = meshioplusplus_mex('mio_delaunay_3d', mesh, double(o.alpha));
end
