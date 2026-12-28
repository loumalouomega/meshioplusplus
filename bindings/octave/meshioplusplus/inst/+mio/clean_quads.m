function r = clean_quads(mesh, varargin)
%CLEAN_QUADS  Mend the connectivity of a quad surface.
%   Remove doublets and flat boundary corners and lower the irregular points of
%   a quad surface by local moves, with creases, borders and regions held.
%   Options:
%   - 'doublets' (true): merge pairs of quads that share two edges
%   - 'flat_corners' (true): fold away quads with a flat boundary corner
%   - 'valence' (true): collapse, open and swap to lower the valence defect
%   - 'feature_angle' (30): the dihedral angle, in degrees, above which an edge
%     is a crease
%   - 'flat_corner_angle' (165): a boundary corner of at least this many degrees
%     is flat
%   - 'min_quality' (0.2): the least corner scaled Jacobian a move may leave, or
%     the worst there before; in [0, 1)
%   - 'max_iterations' (20): passes at most
%   Returns a struct: mesh, num_doublets, num_flat_corners, num_collapsed,
%   num_opened, num_swapped, num_doublets_left, num_irregular_before,
%   num_irregular_after, defect_before, defect_after, iterations,
%   min_quality_before, min_quality_after and warnings (n x 1 cellstr). See
%   doc/clean_quads.md.

    o = mio.internal.opts(varargin, {'doublets', true, 'flat_corners', true, ...
        'valence', true, 'feature_angle', 30, 'flat_corner_angle', 165, 'min_quality', 0.2, ...
        'max_iterations', 20}, 'mio.clean_quads');
    r = meshioplusplus_mex('mio_clean_quads', mesh, logical(o.doublets), ...
        logical(o.flat_corners), logical(o.valence), double(o.feature_angle), ...
        double(o.flat_corner_angle), double(o.min_quality), double(o.max_iterations));
    r = mio.internal.split_warnings(r);
end
