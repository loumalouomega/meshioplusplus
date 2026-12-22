function r = clean(mesh, varargin)
%CLEAN  Weld points, drop orphans, degenerate and duplicate cells.
%   R = mio.clean(MESH, ...) with options 'weld' (false: fuse coincident
%   points within 'atol'), 'atol' (1e-12), 'remove_orphans' (true),
%   'drop_degenerate' (true), 'drop_duplicate_cells' (true), 'rtol' (0: above 0,
%   weld within this fraction of the bounding-box diagonal instead of 'atol'),
%   'degenerate_area' (-1: drop cells of at most this area or volume, negative
%   for the built-in threshold) and 'point_data_merge' ('first' or 'mean': the
%   floating-point data of a welded point). Returns a struct: mesh,
%   points_welded, points_removed_orphan, cells_dropped_degenerate,
%   cells_dropped_duplicate and weld_tolerance, the distance the weld used.

    o = mio.internal.opts(varargin, {'weld', false, 'atol', 1e-12, 'remove_orphans', true, ...
        'drop_degenerate', true, 'drop_duplicate_cells', true, 'rtol', 0, ...
        'degenerate_area', -1, 'point_data_merge', 'first'}, 'mio.clean');
    merge = mio.internal.choice(o.point_data_merge, {'first', 'mean'}, 'point_data_merge');
    r = meshioplusplus_mex('mio_clean', mesh, logical(o.weld), double(o.atol), ...
        logical(o.remove_orphans), logical(o.drop_degenerate), logical(o.drop_duplicate_cells), ...
        double(o.rtol), double(o.degenerate_area), logical(merge));
end
