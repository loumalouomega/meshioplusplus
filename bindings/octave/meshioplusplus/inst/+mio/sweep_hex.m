function r = sweep_hex(mesh, varargin)
%SWEEP_HEX  Fill a sweepable solid with hexahedra and wedges.
%   Sweep the cells of the source cap to the target cap inside a skin whose wall
%   is layers of quads.
%   Options:
%   - 'source' ('source'): the cell region of the source cap
%   - 'target' ('target'): the cell region of the target cap; empty when the
%     target is open
%   - 'wall' (''): the cell region of the wall; empty takes every other surface
%     cell
%   - 'copy_target' (false): put the source's cells on the target even where its
%     own match
%   - 'untangle' (true): move the inner points when a cell comes out with a
%     corner that is not positive
%   - 'record_layers' (false): attach sweep_hex:layer cell data
%   - 'max_cells' (20000000): refuse more cells than this; 0 or less has no
%     limit
%   Returns a struct: mesh, num_layers, num_loops, num_hexahedra, num_wedges,
%   num_new_points, num_inverted_placed, num_inverted, min_scaled_jacobian,
%   target_copied and warnings (n x 1 cellstr). See doc/sweep_hex.md.

    o = mio.internal.opts(varargin, {'source', 'source', 'target', 'target', 'wall', '', ...
        'copy_target', false, 'untangle', true, 'record_layers', false, ...
        'max_cells', 20000000}, 'mio.sweep_hex');
    r = meshioplusplus_mex('mio_sweep_hex', mesh, mio.internal.str(o.source, 'source'), ...
        mio.internal.str(o.target, 'target'), mio.internal.str(o.wall, 'wall'), ...
        logical(o.copy_target), logical(o.untangle), logical(o.record_layers), ...
        double(o.max_cells));
    r = mio.internal.split_warnings(r);
end
